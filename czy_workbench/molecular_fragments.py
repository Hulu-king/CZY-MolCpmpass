"""Typed selection transfer over the existing canonical molecular graph.

Clipboard v1 retains its canonical parent. Reusable v2 retains selected
nuclei and explicit boundary directions only. Both stage the same final union;
unresolved aromatic ports never masquerade as standalone chemical inputs.
"""
import copy
import hashlib
import json
import math
import base64
import gzip
import io
from dataclasses import dataclass

try:
    from .molecular_backend import _molecule, _id, _ids, describe, geometry_edit, atom_metadata, apply_atom_metadata, remap_new_serials, replacement_hydrogen, ATOM_LABEL_FIELDS, _has_periodic_metadata
    from .molecular_bonds import sanitize_connections, bond_records, input_bond_type
    from .molecular_geometry import rigid_selection, rigid_edit, layout_edit, normalize_constraints, constraint_observations
    from .molecular_coordination import normalize_centers, port_descriptors
    from .molecular_stereo import validate_preferences
except ImportError:
    from molecular_backend import _molecule, _id, _ids, describe, geometry_edit, atom_metadata, apply_atom_metadata, remap_new_serials, replacement_hydrogen, ATOM_LABEL_FIELDS, _has_periodic_metadata
    from molecular_bonds import sanitize_connections, bond_records, input_bond_type
    from molecular_geometry import rigid_selection, rigid_edit, layout_edit, normalize_constraints, constraint_observations
    from molecular_coordination import normalize_centers, port_descriptors
    from molecular_stereo import validate_preferences


KIND = 'molcpmpass_selection'
MIME = 'application/x-molcpmpass-selection+json'
MAX_BYTES = 16 * 1024 * 1024
HISTORY_BYTES = 32 * 1024 * 1024
GRAFT_POSITION_TOLERANCE = 1e-5
GRAFT_DIRECTION_TOLERANCE = 1e-3
SOURCE_KEYS = ('molblock', 'atom_ids', 'coordinates', 'layout2d', 'frozen_ids',
               'protected_ids', 'internal_constraints', 'geometry_centers',
               'stereo_bond_preferences', 'coordinate_provenance', 'preparation_state', 'atom_metadata',
               'no_implicit_hydrogens')


def _encoded(value):
    try:
        encoded = json.dumps(value, ensure_ascii=False, allow_nan=False, sort_keys=True).encode('utf-8')
    except (TypeError, ValueError, RecursionError) as exc:
        raise ValueError('选区数据包含无效或非有限值') from exc
    if len(encoded) > MAX_BYTES:
        raise ValueError('选区数据超过 16 MiB')
    return encoded


def validate_transfer_metadata(value, atom_ids):
    """Bound passive construction lineage to the retained document identities."""
    _encoded(value)
    required = {'id_map','caps','selection_report','discarded_external_constraints'}
    if not isinstance(value,dict) or not required <= set(value) or set(value)-required-{'connections','lineage_kind','parent_lineage_sha256'}:
        raise ValueError('片段传递记录字段无效')
    derived='lineage_kind'in value or 'parent_lineage_sha256'in value
    if derived:
        parent=value.get('parent_lineage_sha256')
        if (value.get('lineage_kind')!='crop_subset_v1' or not isinstance(parent,str)or len(parent)!=64
                or any(c not in '0123456789abcdef'for c in parent)):
            raise ValueError('裁切继承的片段来源记录无效')
    mapping, caps, report = value['id_map'],value['caps'],value['selection_report']
    if (not isinstance(mapping,dict) or not mapping and not derived or any(not isinstance(i,str) or not i for i in mapping)
            or not isinstance(report,dict) or not isinstance(report.get('atom_ids'),list)
            or any(not isinstance(i,str) for i in report['atom_ids'])
            or len(report['atom_ids'])!=len(mapping) or set(report['atom_ids'])!=set(mapping)
            or type(report.get('atom_count')) is not int or report['atom_count']!=len(mapping)
            or not isinstance(caps,list) or len(caps)>500):
        raise ValueError('片段传递记录与来源身份不匹配')
    _references(list(mapping.values()),atom_ids,'片段新原子')
    cap_ids = []
    for cap in caps:
        if (not isinstance(cap,dict) or set(cap)!={'port','atom_id','length_angstrom','isotope'}
                or type(cap['port']) is not int or cap['port']<0 or type(cap['isotope']) is not int or cap['isotope']!=0
                or type(cap['length_angstrom']) not in {float,int} or not .2<=cap['length_angstrom']<=3.):
            raise ValueError('封端来源记录无效')
        cap_ids.append(cap['atom_id'])
    _references(cap_ids,atom_ids,'封端原子')
    if derived and not mapping and not caps:raise ValueError('裁切继承的片段来源记录没有当前原子绑定')
    if set(cap_ids)&set(mapping.values()):raise ValueError('封端身份与原复制原子重复')
    connections=value.get('connections',[])
    if not isinstance(connections,list) or len(connections)>500:
        raise ValueError('端口连接记录无效')
    for connection in connections:
        if (not isinstance(connection,dict) or connection.get('incoming_id') not in mapping.values()
                or connection.get('target_id') not in atom_ids):
            raise ValueError('端口记录引用未知的当前原子')
    if not isinstance(value['discarded_external_constraints'],list):raise ValueError('边界约束记录无效')
    return copy.deepcopy(value)


def _references(values, ids, label):
    if (not isinstance(values, list) or any(not isinstance(i, str) or i not in ids for i in values)
            or len(set(values)) != len(values)):
        raise ValueError(label+'身份无效或重复')
    return list(values)


def _source(request):
    if (not isinstance(request, dict) or not isinstance(request.get('atom_ids'), list)
            or not 1 <= len(request['atom_ids']) <= 500):
        raise ValueError('选区来源缺少稳定原子身份')
    coordinates = request.get('coordinates')
    if (not isinstance(coordinates, list) or len(coordinates) != len(request['atom_ids'])
            or any(not isinstance(point, list) or len(point) != 3
                   or any(type(v) not in {int, float} or not math.isfinite(v) or abs(v) > 10000 for v in point)
                   for point in coordinates)):
        raise ValueError('选区来源须含逐原子的全精度有限 Å 坐标')
    molecule = _molecule(request)
    graph = describe(molecule)
    if 'atom_metadata' in request:
        apply_atom_metadata(graph, request['atom_metadata'])
    ids = graph['atom_ids']
    layout = request.get('layout2d')
    graph['layout2d'] = layout_edit(layout, ids, graph['bonds'], dict(scope='all'))
    graph['frozen_atom_ids'] = _references(request.get('frozen_ids', []), ids, '冻结原子')
    protected = _references(request.get('protected_ids', []), ids, 'QM 原子')
    for atom, identity in zip(graph['atoms'], ids):
        atom['qm'] = identity in protected
    graph['internal_constraints'] = normalize_constraints(request.get('internal_constraints', []), ids)
    graph['geometry_centers'] = normalize_centers(request.get('geometry_centers', []), graph)
    graph['stereo_bond_preferences'] = validate_preferences(request.get('stereo_bond_preferences', []), ids, graph['bonds'])
    graph['coordinate_provenance'] = copy.deepcopy(request.get('coordinate_provenance'))
    return molecule, graph


def encode_crop_history(history):
    """Preserve the complete bounded history with a checked transport envelope."""
    try:raw=json.dumps(history,ensure_ascii=False,allow_nan=False,sort_keys=True,separators=(',',':')).encode('utf-8')
    except (ValueError,TypeError,RecursionError)as exc:raise ValueError('裁切历史无法编码为有限 JSON 数据')from exc
    if len(raw)>HISTORY_BYTES:raise ValueError('裁切历史超过 32 MiB')
    return dict(schema_version=2,encoding='gzip-base64-json',sha256=hashlib.sha256(raw).hexdigest(),
        uncompressed_bytes=len(raw),data=base64.b64encode(gzip.compress(raw,mtime=0)).decode('ascii'))


def decode_crop_history(value):
    if isinstance(value,dict)and type(value.get('schema_version'))is int and value['schema_version']==1:return value
    keys={'schema_version','encoding','sha256','uncompressed_bytes','data'}
    if (not isinstance(value,dict)or set(value)!=keys or type(value['schema_version'])is not int or value['schema_version']!=2
            or value['encoding']!='gzip-base64-json' or type(value['uncompressed_bytes'])is not int
            or not 0<value['uncompressed_bytes']<=HISTORY_BYTES or not isinstance(value['data'],str)or len(value['data'])>MAX_BYTES
            or not isinstance(value['sha256'],str)or len(value['sha256'])!=64
            or any(c not in '0123456789abcdef'for c in value['sha256'])):
        raise ValueError('裁切历史压缩凭据无效或超出容量')
    try:
        packed=base64.b64decode(value['data'],validate=True)
        with gzip.GzipFile(fileobj=io.BytesIO(packed))as stream:raw=stream.read(HISTORY_BYTES+1)
        if len(raw)>HISTORY_BYTES:raise ValueError('裁切历史超过 32 MiB')
        if len(raw)!=value['uncompressed_bytes']or hashlib.sha256(raw).hexdigest()!=value['sha256']:
            raise ValueError('裁切历史解压大小或摘要不一致')
        def reject_number(_):raise ValueError('裁切历史含非有限数值')
        result=json.loads(raw,parse_constant=reject_number)
    except (ValueError,OSError,EOFError,RecursionError,UnicodeError)as exc:
        raise ValueError('裁切历史无法完整解码或验证')from exc
    if not isinstance(result,dict)or type(result.get('schema_version'))is not int or result['schema_version']!=1:
        raise ValueError('裁切历史状态字段无效或不完整')
    return result


def history_state_request(state):
    """Project an existing history snapshot through the same explicit source protocol."""
    required={'atoms','source','molblock','chemical_graph','smiles'}
    if (not isinstance(state,dict)or not required<=set(state)
            or set(state)-required-{'quantum_draft','crop_receipt'}):
        raise ValueError('裁切历史状态字段无效或不完整')
    if (state['source']is not None and(not isinstance(state['source'],str)or len(state['source'])>4096 or '\0'in state['source'])
            or not isinstance(state['smiles'],str)or len(state['smiles'])>32767 or not isinstance(state['atoms'],list)):
        raise ValueError('裁切历史的来源或文本无效')
    atoms=state['atoms'];graph=state['chemical_graph']
    if not atoms:
        if graph is not None or state['molblock']is not None or 'crop_receipt'in state:
            raise ValueError('空白历史状态不能含分子或裁切凭据')
        return None
    keys={'index','serial','name','element','residue','chain','resid','x','y','z','qm'}
    if isinstance(graph,dict)and _has_periodic_metadata(graph):raise ValueError('裁切历史尚不支持周期结构')
    if (not isinstance(graph,dict)or not isinstance(state['molblock'],str)or not state['molblock']
            or state['molblock']!=graph.get('molblock')or not 1<=len(atoms)<=500
            or any(not isinstance(a,dict)or set(a)!=keys or type(a['index'])is not int or a['index']!=n+1
                   or type(a['qm'])is not bool for n,a in enumerate(atoms))):
        raise ValueError('裁切历史的原子或分子图不完整')
    original_atoms=graph.get('atoms')
    if (not isinstance(original_atoms,list)or len(original_atoms)!=len(atoms)
            or any(not isinstance(a,dict)or set(a)!=keys or type(a['qm'])is not bool
                   or type(a['index'])is not int or a['index']!=n+1 for n,a in enumerate(original_atoms))
            or 'geometry_edit'in graph and not isinstance(graph['geometry_edit'],dict)):
        raise ValueError('裁切历史的原子或分子图不完整')
    ids=graph.get('atom_ids');props=graph.get('atom_properties')
    if not isinstance(ids,list)or len(ids)!=len(atoms)or not isinstance(props,list)or len(props)!=len(atoms):
        raise ValueError('裁切历史的原子身份不匹配')
    return dict(operation='model_info',molblock=state['molblock'],atom_ids=copy.deepcopy(ids),
        coordinates=[[a[k]for k in ('x','y','z')]for a in atoms],layout2d=copy.deepcopy(graph.get('layout2d')),
        frozen_ids=copy.deepcopy(graph.get('frozen_atom_ids',[])),
        no_implicit_hydrogens=[p.get('no_implicit')if isinstance(p,dict)else None for p in props],
        atom_metadata=[dict(atom_id=i,**{k:a[k]for k in ATOM_LABEL_FIELDS})for i,a in zip(ids,atoms)],
        protected_ids=[i for i,a in zip(ids,atoms)if a['qm']],
        internal_constraints=copy.deepcopy(graph.get('internal_constraints',[])),
        geometry_centers=copy.deepcopy(graph.get('geometry_centers',[])),
        stereo_bond_preferences=copy.deepcopy(graph.get('stereo_bond_preferences',[])),
        coordinate_provenance=copy.deepcopy(graph.get('coordinate_provenance')),
        preparation_state=graph.get('preparation_state'),
        **({'fragment_transfer':copy.deepcopy(graph['fragment_transfer'])}if 'fragment_transfer'in graph else {}))


def _document_source(request):
    if (not isinstance(request,dict)or request.get('operation')!='model_info'
            or set(request)-set(SOURCE_KEYS)-{'operation','fragment_transfer'}):
        raise ValueError('裁切档案含未支持的分子来源字段')
    ids=request.get('atom_ids')
    if (not isinstance(ids,list)or not 1<=len(ids)<=500 or any(not isinstance(i,str)or not i for i in ids)
            or len(set(ids))!=len(ids)):
        raise ValueError('裁切历史的原子身份不匹配')
    if (request.get('coordinate_provenance')is not None and not isinstance(request['coordinate_provenance'],dict)
            or request.get('preparation_state')is not None and(not isinstance(request['preparation_state'],str)or len(request['preparation_state'])>128)):
        raise ValueError('裁切历史的来源或文本无效')
    _,graph=_source(request)
    for key in ('internal_constraints','geometry_centers','stereo_bond_preferences'):
        if key in request and graph[key]!=request[key]:raise ValueError('裁切档案不能丢弃源定义字段')
    if 'fragment_transfer'in request:graph['fragment_transfer']=validate_transfer_metadata(request['fragment_transfer'],graph['atom_ids'])
    graph['preparation_state']=request.get('preparation_state')
    return graph


def _check_crop_context(provenance):
    try:from .molecular_quantum import validate_quantum_draft
    except ImportError:from molecular_quantum import validate_quantum_draft
    pending=[provenance]
    while pending:
        row=pending.pop()
        if not isinstance(row,dict):continue
        if row.get('kind')=='cartesian_crop':
            source=row.get('source')
            if (not isinstance(source,dict)
                    or hashlib.sha256(_encoded(source)).hexdigest()!=row.get('source_sha256')):
                raise ValueError('裁切来源与摘要不一致')
            if 'source_quantum_context'in row:
                ctx=row['source_quantum_context']
                if (not isinstance(ctx,dict)or set(ctx)!={'schema_version','source_sha256','quantum'}
                        or type(ctx['schema_version'])is not int or ctx['schema_version']!=1
                        or ctx['source_sha256']!=row.get('source_sha256')):
                    raise ValueError('裁切前计算设置与来源凭据不一致')
                validate_quantum_draft(ctx['quantum'],complete=True)
        pending.append(row.get('geometry_source'))
        source=row.get('source')
        if isinstance(source,dict):pending.append(source.get('coordinate_provenance'))


def read_document(document):
    """Check a portable crop history in one existing chemical worker; no calculation."""
    try:from .molecular_quantum import validate_quantum_draft
    except ImportError:from molecular_quantum import validate_quantum_draft
    _encoded(document)
    required={'kind','schema_version','coordinate_unit','molecule','qm_atom_ids','quantum','crop_history'}
    if (not isinstance(document,dict)or not required<=set(document)or set(document)-required-{'source'}
            or document['kind']!='molcpmpass_molecule'or type(document['schema_version'])is not int
            or document['schema_version']!=1 or document['coordinate_unit']!='angstrom'):
        raise ValueError('裁切工作档案格式无效')
    quantum=validate_quantum_draft(document['quantum'],complete=True)
    current_request=document['molecule'];current=_document_source(current_request)
    if document['qm_atom_ids']!=current_request.get('protected_ids',[]):raise ValueError('当前 QM 标记与档案来源不一致')
    history=decode_crop_history(document['crop_history'])
    if (not isinstance(history,dict)or set(history)!={'schema_version','position','states'}
            or type(history['schema_version'])is not int or history['schema_version']!=1
            or not isinstance(history['states'],list)or not 2<=len(history['states'])<=50
            or type(history['position'])is not int or not 0<=history['position']<len(history['states'])):
        raise ValueError('裁切历史的数量或当前位置无效')
    if sum(len(json.dumps(s,sort_keys=True,allow_nan=False).encode())for s in history['states'])>32*1024*1024:
        raise ValueError('裁切历史超过 32 MiB')
    requests=[];receipts=0;restorable=0
    properties=('graph_fingerprint','formal_charges','isotope_numbers','implicit_hydrogens_by_atom','atom_properties',
        'atomic_masses_amu','mass_convention','properties','stereocenters','double_bond_stereo','potential_stereochemistry','bonds')
    for n,state in enumerate(history['states']):
        request=history_state_request(state);requests.append(request)
        if 'quantum_draft'in state:validate_quantum_draft(state['quantum_draft'],complete=True)
        if request is None:continue
        parsed=_document_source(request);graph=state['chemical_graph']
        if (any(_encoded(graph.get(k))!=_encoded(parsed[k])for k in properties)
                or [a['element']for a in state['atoms']]!=[a['element']for a in parsed['atoms']]
                or _encoded([[a[k]for k in ('element','x','y','z')]for a in graph['atoms']])
                    !=_encoded([[a[k]for k in ('element','x','y','z')]for a in parsed['atoms']])):
            raise ValueError('裁切历史的分子图与实际来源不一致')
        apply_atom_metadata(dict(atom_ids=parsed['atom_ids'],atoms=[{}for _ in parsed['atoms']]),atom_metadata(graph))
        _check_crop_context(graph.get('coordinate_provenance'))
        if 'crop_receipt'not in state:continue
        receipts+=1;receipt=state['crop_receipt'];provenance=graph.get('coordinate_provenance',{});edit=graph.get('geometry_edit',{})
        if (not isinstance(receipt,dict)or set(receipt)!={'source_sha256','preview_digest','source_quantum_sha256'}
                or not isinstance(provenance,dict)or not isinstance(edit,dict)
                or 'quantum_draft'not in state
                or edit.get('kind')!='crop'or provenance.get('kind')!='cartesian_crop'):
            raise ValueError('裁切历史缺少完整的前后状态或凭据')
        preview=edit.get('preview',{});ctx=provenance.get('source_quantum_context',{})
        original=provenance.get('source')
        if (not isinstance(preview,dict)or not isinstance(original,dict)or receipt['source_sha256']!=hashlib.sha256(_encoded(original)).hexdigest()
                or receipt['source_sha256']!=preview.get('source_sha256')
                or receipt['preview_digest']!=preview.get('preview_digest')or preview.get('ready')is not True
                or not isinstance(ctx,dict)or 'quantum'not in ctx
                or receipt['source_quantum_sha256']!=hashlib.sha256(_encoded(ctx['quantum'])).hexdigest()
                or {k:v for k,v in graph.items()if k not in ('geometry_edit','coordinate_provenance')}!=preview.get('candidate')):
            raise ValueError('裁切历史凭据与原始来源或候选结构不一致')
        if n:
            if requests[n-1]!=original or 'quantum_draft'not in history['states'][n-1]:
                raise ValueError('裁切历史缺少完整的前后状态或凭据')
            restorable+=1
        submitted=copy.deepcopy(original);submitted['operation']='model_geometry'
        submitted['structure_transform']=dict(mode='crop',phase='apply',
            **{k:copy.deepcopy(preview[k])for k in ('minimum','maximum','boundary_actions','atom_states','preview_digest')})
        checked=crop_structure(submitted)
        if (checked['geometry_edit']['no_change']or checked['geometry_edit']['preview']!=preview
                or {k:v for k,v in checked.items()if k not in ('geometry_edit','coordinate_provenance')}!=preview['candidate']):
            raise ValueError('裁切历史不能重现原有处理方案')
    if not receipts:raise ValueError('裁切历史没有可恢复的真实裁切事务')
    at=history['position'];state=history['states'][at]
    if _encoded(requests[at])!=_encoded(current_request)or state.get('quantum_draft')!=quantum:
        raise ValueError('档案当前结构或计算设置与历史位置不一致')
    return dict(molecule=current,crop_history=copy.deepcopy(history),restorable_crop_origins=restorable,historical_crop_origins=receipts)


def _report(graph, selected):
    ids = graph['atom_ids']
    chosen = set(selected)
    cuts = []
    for bond in graph['bonds']:
        a, b = ids[bond['a']-1], ids[bond['b']-1]
        if (a in chosen) != (b in chosen):
            details = {}
            for label, identity in [('inside', a if a in chosen else b), ('outside', b if a in chosen else a)]:
                index = ids.index(identity)
                details[label+'_atom'] = dict(element=graph['atoms'][index]['element'],
                    isotope=graph['isotope_numbers'][index], formal_charge=graph['formal_charges'][index],
                    frozen=identity in graph['frozen_atom_ids'], qm=graph['atoms'][index]['qm'])
            cuts.append(dict(port=len(cuts), inside_id=a if a in chosen else b,
                             outside_id=b if a in chosen else a, a_id=a, b_id=b,
                             connection=copy.deepcopy(bond), **details))
            inside, outside = [ids.index(cuts[-1][key]) for key in ('inside_id', 'outside_id')]
            cuts[-1]['direction3d'] = [graph['atoms'][outside][k]-graph['atoms'][inside][k] for k in ('x','y','z')]
            cuts[-1]['direction2d'] = [v-u for u,v in zip(graph['layout2d'][inside],graph['layout2d'][outside])]
    internal = [r for r in graph['internal_constraints'] if set(r['atom_ids']) <= chosen]
    external = [r for r in graph['internal_constraints'] if set(r['atom_ids']) & chosen
                and not set(r['atom_ids']) <= chosen]
    return dict(atom_ids=list(selected), atom_count=len(selected), cut_bonds=cuts,
                retained_constraints=copy.deepcopy(internal), external_constraints=copy.deepcopy(external),
                retained_frozen_ids=[i for i in graph['frozen_atom_ids'] if i in chosen])


def selection_packet(request):
    _encoded({key: request.get(key) for key in SOURCE_KEYS})
    _, graph = _source(request)
    expand = request.get('include_terminal_hydrogens', True)
    if type(expand) is not bool:
        raise ValueError('末端氢选区标记须为布尔值')
    indices = rigid_selection(graph['atom_ids'], graph['bonds'],
                              dict(selected_ids=request.get('selected_ids'), include_terminal_hydrogens=expand),
                              [a['element'] for a in graph['atoms']])
    selected = [graph['atom_ids'][i] for i in indices]
    source = {key: copy.deepcopy(request[key]) for key in SOURCE_KEYS if key in request}
    packet = dict(kind=KIND, schema_version=1, coordinate_unit='angstrom', source=source, selected_ids=selected)
    _encoded(packet)
    report = _report(graph, selected)
    return dict(packet=packet, **_inspection(graph, report))


def _protection(graph):
    return dict(atom_ids=graph['atom_ids'], frozen_ids=graph['frozen_atom_ids'],
                protected_ids=[i for i,a in zip(graph['atom_ids'],graph['atoms']) if a['qm']],
                internal_constraints=graph['internal_constraints'], geometry_centers=graph['geometry_centers'])


def _inspection(graph, report, molecule=None):
    indices = [graph['atom_ids'].index(i) for i in report['atom_ids']]
    request = _protection(graph)
    if molecule is None:
        molecule = _molecule(_request(graph))
    port_hosts = {cut['inside_id'] for cut in report['cut_bonds']}
    hydrogens = []
    for identity in report['atom_ids']:
        if graph['atoms'][graph['atom_ids'].index(identity)]['element'] != 'H' or identity in port_hosts:
            continue
        try:
            index, host = replacement_hydrogen(molecule, identity, request)
        except ValueError:
            continue
        if graph['atom_ids'][host] in report['atom_ids']:
            hydrogens.append(dict(atom_id=identity, host_id=graph['atom_ids'][host], index=index+1,
                                  name=graph['atoms'][index]['name'], host_index=host+1, host_name=graph['atoms'][host]['name']))
    return dict(selection_report=report,
                coordinates=[[graph['atoms'][i][k] for k in ('x','y','z')] for i in indices],
                layout2d=[graph['layout2d'][i] for i in indices], source_hydrogens=hydrogens,
                source_sites=_vacant_source_sites(graph, report))


def _vacant_source_sites(graph, report):
    represented = {(cut['inside_id'], cut.get('source_slot')) for cut in report['cut_bonds']}
    declared = {row['atom_id']: row for row in graph.get('construction_states', [])}
    result = []
    for descriptor in port_descriptors(graph):
        identity = descriptor['center_id']
        if (identity not in report['atom_ids'] or descriptor['occupant_id'] is not None
                or (identity, descriptor['site']) in represented):
            continue
        index = graph['atom_ids'].index(identity)
        properties = graph['atom_properties'][index]
        state = declared.get(identity, properties)
        result.append(dict(descriptor, name=graph['atoms'][index]['name'],
            radical_electrons=properties['radical_electrons'],
            final_state={key: state[key] for key in ('radical_electrons', 'aromatic')}))
    return result


def _unpack(packet):
    _encoded(packet)
    if isinstance(packet,dict) and type(packet.get('schema_version')) is int and packet['schema_version'] == 2:
        return _unpack_template(packet)
    if (not isinstance(packet, dict) or set(packet) != {'kind', 'schema_version', 'coordinate_unit', 'source', 'selected_ids'}
            or packet.get('kind') != KIND or type(packet.get('schema_version')) is not int
            or packet['schema_version'] != 1 or packet.get('coordinate_unit') != 'angstrom'):
        raise ValueError('无法识别的选区数据版本或坐标单位')
    molecule, graph = _source(packet['source'])
    if set(packet['source'])-set(SOURCE_KEYS):
        raise ValueError('选区来源包含未知字段')
    selected = _references(packet.get('selected_ids'), graph['atom_ids'], '选区原子')
    if not selected:
        raise ValueError('选区不能为空')
    # Normalize order to the canonical parent, independently of clipboard order.
    chosen = set(selected)
    selected = [i for i in graph['atom_ids'] if i in chosen]
    return molecule, graph, _report(graph, selected)


def _fields(value, keys, label):
    if not isinstance(value, dict) or set(value) != set(keys):
        raise ValueError(label+'字段不完整或包含未知字段')


def _vector(value, size, bound=10000):
    if (not isinstance(value, list) or len(value) != size
            or any(type(x) not in {int,float} or not math.isfinite(x) or abs(x)>bound for x in value)):
        raise ValueError('片段坐标或端口方向无效')
    return list(value)


def _raw_packet(source, report):
    """Capture only selected nuclei; a boundary descriptor is never an atom."""
    selected = report['atom_ids']; old_ids = source['atom_ids']
    mapping = {identity:'a'+str(i) for i,identity in enumerate(selected)}
    rows = []
    for identity in selected:
        i = old_ids.index(identity); atom = source['atoms'][i]
        rows.append(dict(element=atom['element'], formal_charge=source['formal_charges'][i],
            properties=copy.deepcopy(source['atom_properties'][i]),
            implicit_hydrogens=source['implicit_hydrogens_by_atom'][i],
            coordinates=[atom[k] for k in ('x','y','z')],
            labels={k:atom[k] for k in ATOM_LABEL_FIELDS}, qm=atom['qm']))
    bonds = [dict(edge,a=selected.index(old_ids[edge['a']-1])+1,b=selected.index(old_ids[edge['b']-1])+1)
             for edge in source['bonds'] if old_ids[edge['a']-1] in mapping and old_ids[edge['b']-1] in mapping]
    centers = []
    for center in source['geometry_centers']:
        if center['center_id'] not in mapping:continue
        row = copy.deepcopy(center); row['center_id'] = mapping[center['center_id']]
        for slot in row['slots']:slot['occupant_id'] = mapping.get(slot['occupant_id'])
        centers.append(row)
    preferences = [dict(center_id=mapping[row['center_id']],neighbor_id=mapping[row['neighbor_id']])
        for row in source['stereo_bond_preferences'] if row['center_id'] in mapping and row['neighbor_id'] in mapping]
    ports = []
    for cut in report['cut_bonds']:
        direction = cut['direction3d']; norm = math.sqrt(sum(x*x for x in direction))
        if norm < 1e-8:raise ValueError('切边来源坐标重合，不能保存端口方向')
        site = cut.get('source_slot')
        if site is None:
            site = next((i for center in source['geometry_centers'] if center['center_id']==cut['inside_id']
                         for i,slot in enumerate(center['slots']) if slot['occupant_id']==cut['outside_id']),None)
        preferred = cut.get('stereo_preference',False) or any(
            row==dict(center_id=cut['inside_id'],neighbor_id=cut['outside_id']) for row in source['stereo_bond_preferences'])
        ports.append(dict(id='p'+str(len(ports)),inside_id=mapping[cut['inside_id']],
            begin_inside=cut['inside_id']==cut['a_id'],
            connection={k:v for k,v in cut['connection'].items() if k not in {'a','b'}},
            direction3d=[x/norm for x in direction], direction2d=list(cut['direction2d']),
            source_slot=site, stereo_preference=bool(preferred)))
        if cut.get('construction_site'):
            ports[-1]['construction_site'] = True
    raw = dict(atom_ids=list(mapping.values()), atoms=rows, bonds=bonds,
        layout2d=[list(source['layout2d'][old_ids.index(i)]) for i in selected],
        frozen_ids=[mapping[i] for i in report['retained_frozen_ids']],
        internal_constraints=[dict(row,atom_ids=[mapping[i] for i in row['atom_ids']]) for row in report['retained_constraints']],
        geometry_centers=centers, stereo_bond_preferences=preferences)
    states = [dict(row, atom_id=mapping[row['atom_id']])
              for row in source.get('construction_states', []) if row['atom_id'] in mapping]
    if states:
        raw['construction_states'] = states
    return dict(kind=KIND,schema_version=2,coordinate_unit='angstrom',source=raw,ports=ports)


def _construction_states(value, graph, cuts):
    """Validate explicitly declared final states without changing source atoms."""
    if not isinstance(value, list) or len(value) > len(graph['atom_ids']):
        raise ValueError('来源构建状态数量无效')
    seen = set()
    for state in value:
        _fields(state, {'atom_id', 'radical_electrons', 'aromatic'}, '来源构建状态')
        identity = state['atom_id']
        if (not isinstance(identity, str) or identity not in graph['atom_ids'] or identity in seen
                or type(state['radical_electrons']) is not int or type(state['aromatic']) is not bool):
            raise ValueError('来源构建状态身份、未配对电子或芳香标记无效')
        seen.add(identity)
        before = graph['atom_properties'][graph['atom_ids'].index(identity)]
        ports = [cut for cut in cuts if cut['inside_id'] == identity and cut.get('construction_site')]
        if not ports or not 0 <= state['radical_electrons'] <= before['radical_electrons']:
            raise ValueError('来源构建状态须绑定命名端口，且不能增加未配对电子')
        if (state['radical_electrons'] != before['radical_electrons']
                and not any(cut['connection']['kind'] in {'covalent', 'aromatic'} for cut in ports)):
            raise ValueError('配位端口不能改变来源未配对电子状态')
        if state['aromatic'] != before['aromatic']:
            if before['aromatic'] or not any(cut['connection']['kind'] == 'aromatic' for cut in ports):
                raise ValueError('来源芳香状态变化须明确绑定芳香闭环端口')
    return copy.deepcopy(value)


def _add_named_source_sites(source, report, selections, states):
    if not isinstance(selections, list) or len(selections) > 500:
        raise ValueError('来源命名端口选择无效')
    graph, result = copy.deepcopy(source), copy.deepcopy(report)
    available = {(row['center_id'], row['site']): row for row in _vacant_source_sites(source, report)}
    for selection in selections:
        _fields(selection, {'center_id', 'site'}, '来源命名端口')
        identity, site = selection['center_id'], selection['site']
        if not isinstance(identity, str) or type(site) is not int:
            raise ValueError('来源命名端口身份或位点序号无效')
        descriptor = available.pop((identity, site), None)
        if descriptor is None:
            raise ValueError('来源须为尚未表示为端口的实际命名空位，不能重复选择')
        role = descriptor['bond']
        connection = (dict(kind='dative', order=None, rdkit_type='DATIVE', direction='donor_to_acceptor')
                      if role in {'in', 'out'} else
                      dict(kind='aromatic' if role == '1.5' else 'covalent', order=role,
                           rdkit_type={'1': 'SINGLE', '2': 'DOUBLE', '3': 'TRIPLE', '1.5': 'AROMATIC'}[role]))
        index = source['atom_ids'].index(identity)
        ordinal = len(result['cut_bonds'])
        outside = 'site/'+identity+'/'+str(site)
        begin_inside = role != 'in'
        a, b = (identity, outside) if begin_inside else (outside, identity)
        direction = descriptor['direction']
        result['cut_bonds'].append(dict(port=ordinal, inside_id=identity, outside_id=outside,
            a_id=a, b_id=b, connection=dict(connection,
                a=index+1 if begin_inside else len(source['atom_ids'])+ordinal+1,
                b=len(source['atom_ids'])+ordinal+1 if begin_inside else index+1),
            inside_atom=dict(element=source['atoms'][index]['element'], isotope=source['isotope_numbers'][index],
                formal_charge=source['formal_charges'][index], frozen=identity in source['frozen_atom_ids'],
                qm=source['atoms'][index]['qm']), outside_atom=None,
            direction3d=list(direction), direction2d=[v*descriptor['length'] for v in direction[:2]],
            source_slot=site, stereo_preference=False, construction_site=True))
    if not isinstance(states, list):
        raise ValueError('来源构建状态须为列表')
    existing = {row['atom_id']: row for row in graph.get('construction_states', [])}
    added_hosts = {row['center_id'] for row in selections}
    seen = set()
    for state in states:
        _fields(state, {'atom_id', 'radical_electrons', 'aromatic'}, '来源构建状态')
        identity = state['atom_id']
        if not isinstance(identity, str) or identity not in added_hosts or identity in seen:
            raise ValueError('来源构建状态须对应本次明确选择的中心，且不能重复')
        seen.add(identity)
        if identity in existing and existing[identity] != state:
            raise ValueError('已有来源构建状态不同，请保留原声明后再创建端口')
        existing[identity] = copy.deepcopy(state)
    graph['construction_states'] = _construction_states(list(existing.values()), graph, result['cut_bonds'])
    return graph, result


def _unpack_template(packet):
    """Read a bounded raw template without sanitizing its incomplete chemistry."""
    from rdkit import Chem
    try:from .electronic_masses import nuclide_mass
    except ImportError:from electronic_masses import nuclide_mass
    _fields(packet,{'kind','schema_version','coordinate_unit','source','ports'},'片段模板')
    if packet['kind']!=KIND or packet['coordinate_unit']!='angstrom':
        raise ValueError('无法识别的片段模板或坐标单位')
    raw = packet['source']
    _fields(raw,{'atom_ids','atoms','bonds','layout2d','frozen_ids','internal_constraints',
                 'geometry_centers','stereo_bond_preferences'} |
                 ({'construction_states'} if 'construction_states' in raw else set()),'片段模板来源')
    ids = raw['atom_ids']; rows = raw['atoms']
    if (not isinstance(ids,list) or not 1<=len(ids)<=500 or ids!=['a'+str(i) for i in range(len(ids))]
            or not isinstance(rows,list) or len(rows)!=len(ids)):
        raise ValueError('片段模板须使用有界且唯一的本地原子身份')
    rw = Chem.RWMol(); atoms = []; properties = []; charges = []; hydrogens = []
    for i,row in enumerate(rows):
        _fields(row,{'element','formal_charge','properties','implicit_hydrogens','coordinates','labels','qm'},'片段原子')
        _fields(row['labels'],set(ATOM_LABEL_FIELDS),'片段原子标签')
        symbol = row['element']; charge = row['formal_charge']; props = row['properties']; implicit = row['implicit_hydrogens']
        _fields(props,{'isotope','radical_electrons','explicit_hydrogens','no_implicit','aromatic'},'片段原子状态')
        if (not isinstance(symbol,str) or symbol not in {Chem.GetPeriodicTable().GetElementSymbol(n) for n in range(1,119)}
                or type(charge) is not int or not -20<=charge<=20
                or type(implicit) is not int or not 0<=implicit<=20 or type(row['qm']) is not bool
                or any(type(props[k]) is not int or not 0<=props[k]<=20 for k in ('radical_electrons','explicit_hydrogens'))
                or any(type(props[k]) is not bool for k in ('no_implicit','aromatic'))):
            raise ValueError('片段元素、电荷、氢或自由基状态无效')
        nuclide_mass(symbol,props['isotope'])
        point = _vector(row['coordinates'],3)
        atom = Chem.Atom(symbol);atom.SetFormalCharge(charge);atom.SetIsotope(props['isotope'])
        atom.SetNumRadicalElectrons(props['radical_electrons']);atom.SetNumExplicitHs(props['explicit_hydrogens'])
        atom.SetNoImplicit(props['no_implicit']);atom.SetIsAromatic(props['aromatic']);atom.SetProp('_MolCpmpassId',ids[i])
        rw.AddAtom(atom)
        atoms.append(dict(index=i+1,element=symbol,x=point[0],y=point[1],z=point[2],qm=row['qm']))
        properties.append(copy.deepcopy(props));charges.append(charge);hydrogens.append(implicit)
    bonds = raw['bonds']; seen = set()
    if not isinstance(bonds,list) or len(bonds)>4000:raise ValueError('片段内部连接数量无效')
    for edge in bonds:
        if not isinstance(edge,dict):raise ValueError('片段内部连接格式无效')
        _fields(edge,{'a','b','kind','order','rdkit_type'}|({'direction'} if edge.get('kind')=='dative' else set()),'片段内部连接')
        a,b = edge['a'],edge['b']
        if any(type(x) is not int or not 1<=x<=len(ids) for x in (a,b)) or a==b or tuple(sorted((a,b))) in seen:
            raise ValueError('片段内部连接的身份无效或重复')
        seen.add(tuple(sorted((a,b))));rw.AddBond(a-1,b-1,input_bond_type(edge))
    conf = Chem.Conformer(len(ids));conf.Set3D(True)
    for i,row in enumerate(rows):conf.SetAtomPosition(i,row['coordinates'])
    rw.AddConformer(conf)
    graph = dict(atom_ids=ids,atoms=atoms,formal_charges=charges,atom_properties=properties,
        isotope_numbers=[p['isotope'] for p in properties],implicit_hydrogens_by_atom=hydrogens,bonds=copy.deepcopy(bonds),
        graph_fingerprint=hashlib.sha256(_encoded(raw)).hexdigest(),coordinate_provenance=None)
    apply_atom_metadata(graph,[dict(atom_id=identity,**row['labels']) if isinstance(row['labels'],dict) else {}
                               for identity,row in zip(ids,rows)])
    if not isinstance(raw['layout2d'],list) or len(raw['layout2d'])!=len(ids):raise ValueError('片段绘图坐标数量无效')
    graph['layout2d'] = [_vector(point,2) for point in raw['layout2d']]
    graph['frozen_atom_ids'] = _references(raw['frozen_ids'],ids,'片段冻结原子')
    for field,keys in [('internal_constraints',{'kind','atom_ids','target'}),
                       ('stereo_bond_preferences',{'center_id','neighbor_id'})]:
        if not isinstance(raw[field],list):raise ValueError('片段约束或立体偏好格式无效')
        for row in raw[field]:_fields(row,keys,'片段约束或立体偏好')
    graph['internal_constraints'] = normalize_constraints(raw['internal_constraints'],ids)
    if not isinstance(raw['geometry_centers'],list):raise ValueError('片段几何中心格式无效')
    for center in raw['geometry_centers']:
        _fields(center,{'center_id','geometry','frame','slots'},'片段几何中心')
        if not isinstance(center['slots'],list):raise ValueError('片段几何位点格式无效')
        for slot in center['slots']:_fields(slot,{'bond','length','occupant_id'},'片段几何位点')
    graph['geometry_centers'] = normalize_centers(raw['geometry_centers'],graph)
    graph['stereo_bond_preferences'] = validate_preferences(raw['stereo_bond_preferences'],ids,bonds)
    ports = packet['ports'];cuts = [];slots = set();preferred_centers = {r['center_id'] for r in graph['stereo_bond_preferences']}
    if not isinstance(ports,list) or len(ports)>500:raise ValueError('片段端口数量无效')
    for i,port in enumerate(ports):
        _fields(port,{'id','inside_id','begin_inside','connection','direction3d','direction2d','source_slot','stereo_preference'} |
                    ({'construction_site'} if 'construction_site' in port else set()),'片段端口')
        identity = port['inside_id']; connection = port['connection'];slot = port['source_slot']
        if (port['id']!='p'+str(i) or not isinstance(identity,str) or identity not in ids
                or type(port['begin_inside']) is not bool or type(port['stereo_preference']) is not bool):
            raise ValueError('片段端口身份或方向无效')
        if not isinstance(connection,dict):raise ValueError('片段端口连接格式无效')
        _fields(connection,{'kind','order','rdkit_type'}|({'direction'} if connection.get('kind')=='dative' else set()),'片段端口连接')
        input_bond_type(connection)
        direction = _vector(port['direction3d'],3,1.)
        if abs(math.sqrt(sum(x*x for x in direction))-1.)>1e-7:raise ValueError('片段端口方向须为单位向量')
        drawing = _vector(port['direction2d'],2,20000)
        if slot is not None:
            center = next((c for c in graph['geometry_centers'] if c['center_id']==identity),None)
            role = ('out' if port['begin_inside'] else 'in') if connection['kind']=='dative' else str(connection['order'])
            if (type(slot) is not int or center is None or not 0<=slot<len(center['slots'])
                    or center['slots'][slot]['occupant_id'] is not None or center['slots'][slot]['bond']!=role
                    or (identity,slot) in slots):raise ValueError('片段端口与命名位点不匹配或重复')
            slots.add((identity,slot))
        if port['stereo_preference']:
            if identity in preferred_centers:raise ValueError('片段中心的立体绘图端口重复')
            preferred_centers.add(identity)
        index = ids.index(identity);outside = port['id'];a,b = (identity,outside) if port['begin_inside'] else (outside,identity)
        cuts.append(dict(port=i,inside_id=identity,outside_id=outside,a_id=a,b_id=b,
            connection=dict(connection,a=index+1 if port['begin_inside'] else len(ids)+i+1,
                            b=len(ids)+i+1 if port['begin_inside'] else index+1),
            inside_atom=dict(element=atoms[index]['element'],isotope=properties[index]['isotope'],formal_charge=charges[index],
                             frozen=identity in graph['frozen_atom_ids'],qm=atoms[index]['qm']),outside_atom=None,
            direction3d=direction,direction2d=drawing,source_slot=slot,stereo_preference=port['stereo_preference']))
        if 'construction_site' in port:
            if port['construction_site'] is not True or slot is None:
                raise ValueError('来源构建端口须绑定实际命名空位')
            cuts[-1]['construction_site'] = True
    graph['construction_states'] = _construction_states(raw.get('construction_states', []), graph, cuts)
    report = _report(graph,ids);report['cut_bonds'] = cuts
    return rw,graph,report


def capture_template(request):
    original = request.get('packet')
    removed = request.get('source_hydrogen_ids',[])
    packet = _hydrogen_ports(original,removed)
    _,source,report = _unpack(packet)
    discard = request.get('discard_external_constraints',False)
    if type(discard) is not bool:raise ValueError('跨边界约束处理标记须为布尔值')
    if report['external_constraints'] and not discard:
        raise ValueError('选区含跨边界约束，须明确同意不把这些约束保存到个人片段')
    omitted = len(report['external_constraints'])
    old_ids = ([i for i in original['source']['atom_ids'] if i not in removed]
               if original['schema_version']==2 else report['atom_ids'])
    intermediate = dict(zip(old_ids, report['atom_ids']))
    selections, states = request.get('source_sites', []), request.get('source_states', [])
    if not isinstance(selections, list) or not isinstance(states, list):
        raise ValueError('来源端口和构建状态须为列表')
    for row, keys, label in [(row, {'center_id', 'site'}, '来源命名端口') for row in selections] + [
            (row, {'atom_id', 'radical_electrons', 'aromatic'}, '来源构建状态') for row in states]:
        _fields(row, keys, label)
        identity_key = 'center_id' if 'center_id' in keys else 'atom_id'
        if not isinstance(row[identity_key], str):
            raise ValueError('来源端口和构建状态须引用明确原子身份')
    selections = [dict(row, center_id=intermediate.get(row['center_id'])) for row in selections]
    states = [dict(row, atom_id=intermediate.get(row['atom_id'])) for row in states]
    source, report = _add_named_source_sites(source, report, selections, states)
    result = _raw_packet(source,report);_encoded(result)
    source_id_map = dict(zip(old_ids,result['source']['atom_ids']))
    molecule,source,report = _unpack(result)
    return dict(packet=result,source_id_map=source_id_map,omitted_external_constraint_count=omitted,
                **_inspection(source,report,molecule))


@dataclass
class _Selection:
    molecule: object
    source: dict
    report: dict
    mapping: dict
    layout: list
    caps: list
    replacements: dict
    connections: list
    provenance: dict
    preserve_ids: bool = False
    declared_states: dict | None = None


def _active_report(packet,report,identity):
    if identity is None:return report
    if (packet['schema_version']!=2 or not isinstance(identity,str)
            or not any(cut['outside_id']==identity for cut in report['cut_bonds'])):
        raise ValueError('活动端口与当前独立片段不匹配，请重新选择')
    result=copy.deepcopy(report)
    result['cut_bonds'].sort(key=lambda cut:cut['outside_id']!=identity)
    return result


def _stage_selection(packet, actions, discard_external, *, allow_connections=False,active_port_id=None,
                     preserve_ids=False,cap_identities=None,declared_states=None):
    from rdkit import Chem
    molecule, source, report = _unpack(packet)
    report = _active_report(packet,report,active_port_id)
    selected = report['atom_ids']
    if type(discard_external) is not bool:
        raise ValueError('跨边界约束处理标记须为布尔值')
    if report['external_constraints'] and not discard_external:
        raise ValueError('选区含跨边界约束，须明确同意不把这些约束带入新片段')
    cuts = report['cut_bonds']
    if not isinstance(actions, list) or len(actions) != len(cuts):
        raise ValueError('每条切边都须明确选择封端、解除连接或后续端口接入；未自动补氢')
    policies = {}
    for action in actions:
        if not isinstance(action, dict) or type(action.get('port')) is not int or action['port'] in policies:
            raise ValueError('切边处理格式无效或重复')
        if not 0 <= action['port'] < len(cuts):
            raise ValueError('切边端口身份无效')
        policies[action['port']] = action
    original_ids = source['atom_ids']
    retained = set(selected)
    rw = Chem.RWMol(molecule)
    for index in reversed(range(len(original_ids))):
        if original_ids[index] not in retained:
            rw.RemoveAtom(index)
    # Clipboard copies receive new IDs. In-place crop explicitly preserves them.
    mapping = {identity: identity if preserve_ids else _id() for identity in selected}
    if len(set(mapping.values())) != len(selected) or not preserve_ids and set(mapping.values()) & set(original_ids):
        raise ValueError('复制片段的新身份无效或重复')
    if cap_identities is not None:
        if (not preserve_ids or not isinstance(cap_identities,dict)
                or set(cap_identities)!={a['port']for a in actions if a.get('action')=='cap_hydrogen'}
                or any(not isinstance(i,str)or not i for i in cap_identities.values())
                or len(set(cap_identities.values()))!=len(cap_identities)or set(cap_identities.values())&set(original_ids)):
            raise ValueError('裁切封端原子身份无效或与来源重复')
    for atom, identity in zip(rw.GetAtoms(), selected):
        atom.SetProp('_MolCpmpassId', mapping[identity])
    layout = [list(source['layout2d'][original_ids.index(i)]) for i in selected]
    cap_ids = {}
    caps = []
    connections = []
    for cut in cuts:
        policy = policies[cut['port']]
        kind, order = cut['connection']['kind'], cut['connection']['order']
        if policy.get('action') == 'detach' and kind in {'dative', 'zero'} and set(policy) == {'port', 'action'}:
            continue
        if (preserve_ids and policy.get('action')=='open'and kind=='covalent'and str(order)in {'1','2','3'}
                and set(policy)=={'port','action'}):
            continue
        if policy.get('action') == 'connect' and allow_connections:
            if set(policy) != {'port', 'action', 'target', 'length_angstrom'}:
                raise ValueError('接入端口须明确指定目标与 Å 键长')
            connections.append(dict(cut=cut, policy=copy.deepcopy(policy)))
            continue
        if policy.get('action') != 'cap_hydrogen' or kind != 'covalent' or str(order) != '1':
            raise ValueError('此切边需要明确的多端口或芳香闭环处理；不能替换成普通单键或猜测电子态')
        if set(policy) != {'port', 'action', 'length_angstrom'}:
            raise ValueError('普通氢封端须明确给出 Å 键长')
        length = policy['length_angstrom']
        if isinstance(length, bool) or not isinstance(length, (int, float)) or not math.isfinite(length) or not .2 <= length <= 3:
            raise ValueError('封端键长须为 0.2–3 Å 的有限数值')
        inside = selected.index(cut['inside_id'])
        a = original_ids.index(cut['inside_id'])
        origin = [source['atoms'][a][k] for k in ('x', 'y', 'z')]
        outward = cut['direction3d']
        norm = math.sqrt(sum(v*v for v in outward))
        if norm < 1e-8:
            raise ValueError('切边来源坐标重合，不能猜测封端方向')
        position = [v+length*d/norm for v,d in zip(origin, outward)]
        atom = Chem.Atom('H')
        atom.SetNoImplicit(True)
        identity = cap_identities[cut['port']]if cap_identities is not None else _id()
        atom.SetProp('_MolCpmpassId', identity)
        index = rw.AddAtom(atom)
        rw.GetConformer().SetAtomPosition(index, position)
        rw.AddBond(inside, index, Chem.BondType.SINGLE)
        delta = cut['direction2d']
        norm2d = math.hypot(*delta)
        layout.append([v+1.0*d/norm2d for v,d in zip(layout[inside],delta)] if norm2d > 1e-8
                      else [layout[inside][0]+1., layout[inside][1]])
        cap_ids[cut['inside_id'], cut['outside_id']] = dict(atom_id=identity, length=length)
        caps.append(dict(port=cut['port'], atom_id=identity, length_angstrom=length, isotope=0))
    provenance = dict(kind='fragment_transfer', optimized=False,
        source_packet_sha256=hashlib.sha256(_encoded(packet)).hexdigest(), source_graph_fingerprint=source['graph_fingerprint'],
        id_map=mapping, boundary_actions=copy.deepcopy(actions),
        discarded_external_constraints=copy.deepcopy(report['external_constraints']))
    state_changes = []
    for state in source.get('construction_states', []):
        identity = state['atom_id']
        before = source['atom_properties'][original_ids.index(identity)]
        after = {key: state[key] for key in ('radical_electrons', 'aromatic')}
        atom = rw.GetAtomWithIdx(selected.index(identity))
        atom.SetNumRadicalElectrons(after['radical_electrons'])
        atom.SetIsAromatic(after['aromatic'])
        state_changes.append(dict(source_id=identity, atom_id=mapping[identity],
            before={key: before[key] for key in after}, after=after))
    if state_changes:
        provenance['source_construction_states'] = state_changes
    for identity,state in (declared_states or {}).items():
        if not preserve_ids or identity not in selected:raise ValueError('裁切未封端原子的化学状态无效')
        old=original_ids.index(identity);atom=rw.GetAtomWithIdx(selected.index(identity))
        atom.SetFormalCharge(state['formal_charge']);atom.SetNumRadicalElectrons(state['radical_electrons'])
        atom.SetNumExplicitHs(source['implicit_hydrogens_by_atom'][old]);atom.SetNoImplicit(True)
    if active_port_id is not None:provenance['active_port_id']=active_port_id
    return _Selection(rw, source, report, mapping, layout, caps, cap_ids, connections, provenance,preserve_ids,declared_states)


def _connection_map(ids, bonds):
    result = {}
    for edge in bonds:
        endpoints = (ids[edge['a']-1], ids[edge['b']-1])
        key = endpoints if edge['kind'] == 'dative' else tuple(sorted(endpoints))
        result[key] = {k:v for k,v in edge.items() if k not in {'a','b'}}
    return result


def reorder_structure(request):
    """Permute the actual graph; current indices change, source evidence does not."""
    from rdkit import Chem
    _encoded(request)
    if set(request)-set(SOURCE_KEYS)-{'operation','structure_transform','fragment_transfer'}:
        raise ValueError('结构重排来源含未支持的字段')
    edit=request.get('structure_transform')
    if not isinstance(edit,dict) or set(edit)!={'mode','atom_ids'} or edit.get('mode')!='reorder':
        raise ValueError('原子重排须明确指定全部稳定身份的完整排列')
    original=request.get('atom_ids');ordered=edit.get('atom_ids')
    if (not isinstance(original,list) or not 1<=len(original)<=500
            or any(not isinstance(i,str) or not i for i in original) or len(set(original))!=len(original)
            or not isinstance(ordered,list) or len(ordered)!=len(original)
            or any(not isinstance(i,str) or not i for i in ordered)
            or len(set(ordered))!=len(ordered) or set(ordered)!=set(original)):
        raise ValueError('原子重排须明确指定全部稳定身份的完整排列')
    molecule,source=_source(request)
    for key in ('internal_constraints','geometry_centers','stereo_bond_preferences'):
        if key in request and source[key]!=request[key]:
            raise ValueError('原子重排不能删改源约束、位点或立体偏好定义')
    indices={identity:index for index,identity in enumerate(original)}
    new_to_old=[indices[identity] for identity in ordered]
    old_to_new=[0]*len(original)
    for new,old in enumerate(new_to_old):old_to_new[old]=new
    candidate=Chem.RenumberAtoms(molecule,new_to_old)
    result=describe(candidate)
    if result['atom_ids']!=ordered:
        raise ValueError('原子重排改变了稳定身份，未采用结果')
    if _connection_map(original,source['bonds'])!=_connection_map(ordered,result['bonds']):
        raise ValueError('原子重排改变了原连接或配位方向，未采用结果')
    atom_fields=('formal_charges','isotope_numbers','implicit_hydrogens_by_atom','atom_properties','atomic_masses_amu')
    for new,old in enumerate(new_to_old):
        first,last=source['atoms'][old],result['atoms'][new]
        if (any(first[k]!=last[k] for k in ('element','x','y','z'))
                or any(source[k][old]!=result[k][new] for k in atom_fields)):
            raise ValueError('原子重排改变了源原子状态或坐标，未采用结果')
        last.update({key:first[key] for key in (*ATOM_LABEL_FIELDS,'qm')})
    def stereo(graph):
        ids=graph['atom_ids']
        atoms={ids[row['atom']-1]:row['CIP'] for row in graph['stereocenters']}
        bonds={tuple(sorted((ids[row['a']-1],ids[row['b']-1]))):row['CIP'] for row in graph['double_bond_stereo']}
        return atoms,bonds
    if stereo(source)!=stereo(result):
        raise ValueError('原子重排改变了源立体构型，未采用结果')
    result['layout2d']=[copy.deepcopy(source['layout2d'][old]) for old in new_to_old]
    for key in ('frozen_atom_ids','internal_constraints','stereo_bond_preferences'):
        result[key]=copy.deepcopy(source[key])
    result['geometry_centers']=normalize_centers(source['geometry_centers'],result)
    if result['geometry_centers']!=source['geometry_centers']:
        raise ValueError('原子重排改变了原几何位点定义，未采用结果')
    if 'fragment_transfer' in request:
        result['fragment_transfer']=validate_transfer_metadata(request['fragment_transfer'],ordered)
    unchanged=original==ordered
    details=dict(kind='reorder',index_base=0,source_order_atom_ids=list(original),result_order_atom_ids=list(ordered),
                 old_to_new_index=old_to_new,new_to_old_index=new_to_old,coordinates_changed=False,
                 topology_changed=False,no_change=unchanged)
    result['geometry_edit']=details
    prior=copy.deepcopy(request.get('coordinate_provenance'))
    result['coordinate_provenance']=(prior if unchanged else dict(kind='atom_reorder',
        coordinates_changed=False,topology_changed=False,last_change=copy.deepcopy(details),geometry_source=prior))
    result['preparation_state']=request.get('preparation_state','existing_geometry')
    return result


def _crop_lineage(value,retained):
    """Current subset bindings are derived; the full parent lives in crop provenance."""
    mapping={old:value['id_map'][old]for old in value['selection_report']['atom_ids']if value['id_map'][old]in retained}
    caps=[copy.deepcopy(c)for c in value['caps']if c['atom_id']in retained]
    if not mapping and not caps:return None
    result=dict(lineage_kind='crop_subset_v1',parent_lineage_sha256=hashlib.sha256(_encoded(value)).hexdigest(),
        id_map=mapping,caps=caps,selection_report=dict(atom_ids=list(mapping),atom_count=len(mapping),
            source_report_sha256=hashlib.sha256(_encoded(value['selection_report'])).hexdigest()),
        discarded_external_constraints=copy.deepcopy(value['discarded_external_constraints']),
        connections=[copy.deepcopy(c)for c in value.get('connections',[])if c['incoming_id']in mapping.values()and c['target_id']in retained])
    return validate_transfer_metadata(result,list(retained))


def _crop_changes(source,candidate):
    old_ids=source['atom_ids'];new_ids=candidate['atom_ids'];retained=set(old_ids)&set(new_ids)
    old_atoms=dict(zip(old_ids,source['atoms']));new_atoms=dict(zip(new_ids,candidate['atoms']))
    def labels(graph):
        ids=graph['atom_ids']
        return ({ids[r['atom']-1]:r['CIP']for r in graph['stereocenters']},
            {tuple(sorted((ids[r['a']-1],ids[r['b']-1]))):r['CIP']for r in graph['double_bond_stereo']})
    before,old_bonds=labels(source);after,new_bonds=labels(candidate)
    state_changes=[]
    for identity in old_ids:
        if identity not in retained:continue
        i,j=old_ids.index(identity),new_ids.index(identity)
        first=dict(properties=source['atom_properties'][i],formal_charge=source['formal_charges'][i])
        last=dict(properties=candidate['atom_properties'][j],formal_charge=candidate['formal_charges'][j])
        if first!=last:state_changes.append(dict(atom_id=identity,before=first,after=last))
    centers={c['center_id']:c for c in candidate['geometry_centers']}
    return dict(atom_state_changes=state_changes,
        atom_CIP_changes=[dict(atom_id=i,before=before.get(i),after=after.get(i))for i in old_ids if i in retained and before.get(i)!=after.get(i)],
        double_bond_stereo_changes=[dict(atom_ids=list(edge),before=old_bonds.get(edge),after=new_bonds.get(edge))
            for edge in sorted(set(old_bonds)|set(new_bonds))if set(edge)<=retained and old_bonds.get(edge)!=new_bonds.get(edge)],
        geometry_center_changes=[dict(center_id=c['center_id'],before=c,after=centers.get(c['center_id']))
            for c in source['geometry_centers']if c!=centers.get(c['center_id'])],
        stereo_preferences_before=copy.deepcopy(source['stereo_bond_preferences']),
        stereo_preferences_after=copy.deepcopy(candidate['stereo_bond_preferences']),
        original_to_current_index=[new_ids.index(i)if i in retained else None for i in old_ids],index_base=0,
        retained_coordinates_unchanged=all([old_atoms[i][k]for k in ('x','y','z')]==[new_atoms[i][k]for k in ('x','y','z')]for i in retained))


def crop_structure(request):
    """Two-phase Cartesian subset; exact source/policies bind the ready preview."""
    _encoded(request)
    if set(request)-set(SOURCE_KEYS)-{'operation','structure_transform','fragment_transfer'}:
        raise ValueError('裁切来源含未支持的字段')
    edit=request.get('structure_transform');required={'mode','phase','minimum','maximum'}
    if (not isinstance(edit,dict)or not required<=set(edit)or set(edit)-required-{'boundary_actions','atom_states','preview_digest'}
            or edit.get('mode')!='crop'or edit.get('phase')not in ('preview','apply')):
        raise ValueError('裁切需要明确的预览或应用阶段及笛卡尔边界')
    try:minimum,maximum=_vector(edit['minimum'],3),_vector(edit['maximum'],3)
    except ValueError as exc:raise ValueError('裁切边界须为三个有限的 Å 坐标，范围为 ±10000 Å')from exc
    if any(a>b for a,b in zip(minimum,maximum)):raise ValueError('裁切下界不能大于上界')
    phase=edit['phase'];submitted=edit.get('preview_digest')
    if phase=='preview'and 'preview_digest'in edit:raise ValueError('预览阶段不能提交应用凭据')
    if phase=='apply'and(not isinstance(submitted,str)or len(submitted)!=64 or any(c not in '0123456789abcdef'for c in submitted)):
        raise ValueError('请先取得就绪的裁切预览，再明确应用')
    ids=request.get('atom_ids')
    if (not isinstance(ids,list)or not 1<=len(ids)<=500 or any(not isinstance(i,str)or not i for i in ids)or len(set(ids))!=len(ids)):
        raise ValueError('裁切来源缺少完整稳定原子身份')
    molecule,source=_source(request)
    for key in ('internal_constraints','geometry_centers','stereo_bond_preferences'):
        if key in request and source[key]!=request[key]:raise ValueError('裁切不能忽略源约束、位点或立体偏好字段')
    if 'fragment_transfer'in request:source['fragment_transfer']=validate_transfer_metadata(request['fragment_transfer'],ids)
    source['preparation_state']=request.get('preparation_state','existing_geometry')
    original={key:copy.deepcopy(request[key])for key in SOURCE_KEYS if key in request}
    if 'fragment_transfer'in request:original['fragment_transfer']=copy.deepcopy(request['fragment_transfer'])
    original['operation']='model_info';source_digest=hashlib.sha256(_encoded(original)).hexdigest()
    source_observations={k:copy.deepcopy(source[k])for k in ('rdkit_version','graph_fingerprint','atomic_masses_amu',
        'mass_convention','properties','atom_properties','stereocenters','double_bond_stereo','potential_stereochemistry')}
    selected=[identity for identity,atom in zip(ids,source['atoms'])if all(a<=atom[k]<=b for a,k,b in zip(minimum,('x','y','z'),maximum))]
    chosen=set(selected);removed=[i for i in ids if i not in chosen];report=_report(source,selected)
    actions=edit.get('boundary_actions',[]);states=edit.get('atom_states',[]);cuts=report['cut_bonds']
    if not isinstance(actions,list)or len(actions)>len(cuts)or not isinstance(states,list)or len(states)>len(selected):
        raise ValueError('裁切切边处理与未封端原子状态须为有界列表')
    policies={};open_hosts=set();state_hosts=set()
    for action in actions:
        if not isinstance(action,dict)or type(action.get('port'))is not int or not 0<=action['port']<len(cuts)or action['port']in policies:
            raise ValueError('裁切切边端口无效或重复')
        kind=action.get('action');keys={'port','action','length_angstrom','qm'}if kind=='cap_hydrogen'else {'port','action'}
        if kind not in ('cap_hydrogen','detach','open')or set(action)!=keys:raise ValueError('裁切切边处理字段无效')
        if kind=='cap_hydrogen':
            length=action['length_angstrom']
            if type(action['qm'])is not bool or type(length)not in {int,float}or not math.isfinite(length)or not .2<=length<=3.:
                raise ValueError('裁切封端须明确指定 0.2–3 Å 键长和 QM 标记')
        if kind=='open':open_hosts.add(cuts[action['port']]['inside_id'])
        if kind in ('open','detach'):state_hosts.add(cuts[action['port']]['inside_id'])
        policies[action['port']]=copy.deepcopy(action)
    declared={}
    for state in states:
        if (not isinstance(state,dict)or set(state)!={'atom_id','formal_charge','radical_electrons'}
                or not isinstance(state['atom_id'],str)or state['atom_id']not in state_hosts or state['atom_id']in declared
                or type(state['formal_charge'])is not int or not -8<=state['formal_charge']<=8
                or type(state['radical_electrons'])is not int or not 0<=state['radical_electrons']<=8):
            raise ValueError('裁切未封端原子须逐一明确电荷与自由基电子数')
        declared[state['atom_id']]=copy.deepcopy(state)
    canonical_actions=[policies[i]for i in sorted(policies)];canonical_states=[declared[i]for i in sorted(declared)]
    controls=dict(minimum=minimum,maximum=maximum,boundary_actions=canonical_actions,atom_states=canonical_states)
    preview=dict(source_sha256=source_digest,source_observations=source_observations,minimum=minimum,maximum=maximum,source_atom_ids=list(ids),
        kept_atom_ids=selected,removed_atom_ids=removed,cut_bonds=cuts,
        lost_constraints=[copy.deepcopy(r)for r in source['internal_constraints']if not set(r['atom_ids'])<=chosen],
        retained_constraints=copy.deepcopy(report['retained_constraints']),
        removed_frozen_atom_ids=[i for i in source['frozen_atom_ids']if i not in chosen],
        removed_qm_atom_ids=[i for i,a in zip(ids,source['atoms'])if a['qm']and i not in chosen],
        affected_geometry_centers=[copy.deepcopy(c)for c in source['geometry_centers']if c['center_id']not in chosen or any(s['occupant_id']is not None and s['occupant_id']not in chosen for s in c['slots'])],
        affected_stereo_preferences=[copy.deepcopy(r)for r in source['stereo_bond_preferences']if not {r['center_id'],r['neighbor_id']}<=chosen],
        removed_stereocenters=[dict(atom_id=ids[r['atom']-1],CIP=r['CIP'])for r in source['stereocenters']if ids[r['atom']-1]not in chosen],
        removed_double_bond_stereo=[dict(atom_ids=[ids[r['a']-1],ids[r['b']-1]],CIP=r['CIP'])for r in source['double_bond_stereo']
            if not {ids[r['a']-1],ids[r['b']-1]}<=chosen],
        lineage_before=copy.deepcopy(source.get('fragment_transfer')),
        boundary_actions=canonical_actions,atom_states=canonical_states,
        unresolved_cut_ports=[c['port']for c in cuts if c['port']not in policies],unresolved_open_atom_ids=sorted(open_hosts-set(declared)),
        source_conformer_is_3d=bool(molecule.GetConformer().Is3D()),ready=False,preview_digest=None,candidate_error=None)
    candidate=None;staged=None
    if not selected:preview['candidate_error']='裁切范围内没有原子，未删除整个结构'
    elif preview['unresolved_cut_ports']or preview['unresolved_open_atom_ids']:
        preview['candidate_error']='请明确每条切边及未封端原子的化学状态'
    else:
        try:
            if not removed:candidate=copy.deepcopy(source)
            else:
                caps={a['port']:'crop-h-'+hashlib.sha256(_encoded([source_digest,controls,a['port']])).hexdigest()[:32]
                      for a in canonical_actions if a['action']=='cap_hydrogen'}
                if len(selected)+len(caps)>500:raise ValueError('裁切封端后的原子数超过 500')
                packet=dict(kind=KIND,schema_version=1,coordinate_unit='angstrom',source={k:original[k]for k in SOURCE_KEYS if k in original},selected_ids=selected)
                raw_actions=[{k:v for k,v in a.items()if k!='qm'}for a in canonical_actions]
                staged=_stage_selection(packet,raw_actions,True,preserve_ids=True,cap_identities=caps,declared_states=declared)
                candidate=_finish_selection(staged,staged.molecule)
                for cap in staged.caps:
                    identity=cap['atom_id'];qm=policies[cap['port']]['qm'];candidate['atoms'][candidate['atom_ids'].index(identity)]['qm']=qm
                candidate.pop('fragment_transfer',None)
                if 'fragment_transfer'in source:
                    lineage=_crop_lineage(source['fragment_transfer'],chosen)
                    if lineage is not None:candidate['fragment_transfer']=lineage
                preview['caps']=[dict(c,element='H',qm=policies[c['port']]['qm'],frozen=False,
                    inside_id=cuts[c['port']]['inside_id'],
                    position_angstrom=[candidate['atoms'][candidate['atom_ids'].index(c['atom_id'])][k]for k in ('x','y','z')])
                    for c in staged.caps]
                candidate['preparation_state']='cropped_not_optimized'
            preview.setdefault('caps',[]);preview.update(_crop_changes(source,candidate));preview['lineage_after']=copy.deepcopy(candidate.get('fragment_transfer'))
            observations=[]
            for row in candidate['internal_constraints']:
                try:observations+=constraint_observations([[a[k]for k in ('x','y','z')]for a in candidate['atoms']],candidate['atom_ids'],[row])
                except ValueError as exc:observations.append(dict(row,defined=False,reason=str(exc),satisfied=None))
            preview['retained_constraint_observations']=observations
            preview['ready']=True
            candidate_data={k:copy.deepcopy(v)for k,v in candidate.items()if k not in ('coordinate_provenance','geometry_edit')}
            preview['candidate']=candidate_data
            preview['candidate_sha256']=hashlib.sha256(_encoded(candidate_data)).hexdigest()
            preview['preview_digest']=hashlib.sha256(_encoded([source_digest,controls,{k:v for k,v in preview.items()if k!='preview_digest'}])).hexdigest()
            details=dict(kind='crop',no_change=not removed,coordinates_changed=bool(removed),topology_changed=bool(removed),preview=preview)
            candidate['geometry_edit']=details
            if removed:
                candidate['coordinate_provenance']=dict(kind='cartesian_crop',optimized=False,source=original,
                    source_observations=source_observations,source_sha256=source_digest,last_change=copy.deepcopy(details))
            _encoded(candidate)
        except (ValueError,RuntimeError)as exc:
            candidate=None;preview['ready']=False;preview['preview_digest']=None;preview['candidate_error']=str(exc)
            if staged is not None:
                preview['unadopted_atom_states']=[dict(atom_id=a.GetProp('_MolCpmpassId'),formal_charge=a.GetFormalCharge(),
                    radical_electrons=a.GetNumRadicalElectrons(),no_implicit=bool(a.GetNoImplicit()),
                    explicit_hydrogens=a.GetNumExplicitHs(),aromatic=bool(a.GetIsAromatic()))for a in staged.molecule.GetAtoms()]
    if phase=='preview':
        result=copy.deepcopy(source);result['crop_preview']=preview
        result['geometry_edit']=dict(kind='crop_preview',no_change=True,coordinates_changed=False,topology_changed=False)
        _encoded(result)
        return result
    if not preview['ready']:raise ValueError(preview['candidate_error']or '裁切预览未就绪')
    if submitted!=preview['preview_digest']:raise ValueError('裁切来源或处理方案已变化，请重新预览')
    return candidate


def _finish_selection(selection, molecule, *, target=None, consumed=(), pose=None):
    """Perceive chemistry only after every cut has its real final connection."""
    s = selection
    if s.preserve_ids and (target is not None or pose is not None):raise ValueError('保留原子身份的裁切不能用于复制或接枝')
    source, report, mapping = s.source, s.report, s.mapping
    selected, original_ids = report['atom_ids'], source['atom_ids']
    retained = set(selected)
    surviving = [i for i, identity in enumerate(target['atom_ids']) if identity not in consumed] if target else []
    target_ids = [target['atom_ids'][i] for i in surviving] if target else []
    offset = len(target_ids)
    incoming_ids, incoming_bonds = _ids(s.molecule), bond_records(s.molecule)
    sanitize_connections(molecule)
    result = describe(molecule)
    if result['atom_ids'] != target_ids+incoming_ids:
        raise ValueError('最终接枝图的稳定身份或原子顺序不匹配')
    expected = _connection_map(incoming_ids, incoming_bonds)
    if target:
        expected.update(_connection_map(target['atom_ids'],[b for b in target['bonds']
            if target['atom_ids'][b['a']-1] not in consumed and target['atom_ids'][b['b']-1] not in consumed]))
    for connection in s.connections:
        cut = connection['cut'];a,b = connection['incoming_id'],connection['target_id']
        if cut['inside_id'] != cut['a_id']:a,b = b,a
        edge = dict(cut['connection'],a=1,b=2)
        expected.update(_connection_map([a,b],[edge]))
    if expected != _connection_map(result['atom_ids'],result['bonds']):
        raise ValueError('最终化学检查改变了声明的键型、键级或配位方向，未采用结果')
    for index, old in enumerate(surviving):
        for key in ATOM_LABEL_FIELDS:
            result['atoms'][index][key] = target['atoms'][old][key]
    for index, identity in enumerate(selected):
        original = source['atoms'][original_ids.index(identity)]
        for key in ATOM_LABEL_FIELDS:
            result['atoms'][offset+index][key] = original[key]
    for index in range(offset+len(selected), len(result['atoms'])):
        atom = result['atoms'][index]
        bond = next(b for b in result['bonds'] if index+1 in (b['a'], b['b']))
        anchor = result['atoms'][(bond['b'] if bond['a'] == index+1 else bond['a'])-1]
        for key in ('chain', 'residue', 'resid'):
            atom[key] = anchor[key]
    serial_map = remap_new_serials(result, target_ids if target else mapping.values())
    # Sanitization may infer radicals/H on a detached acceptor. That would be
    # an undeclared chemical edit, not a faithful selection transfer.
    for ordinal, identity in enumerate(selected):
        old = original_ids.index(identity)
        properties = copy.deepcopy(source['atom_properties'][old])
        state = next((row for row in source.get('construction_states', []) if row['atom_id'] == identity), None)
        if state:
            properties.update({key: state[key] for key in ('radical_electrons', 'aromatic')})
        declared=(s.declared_states or {}).get(identity)
        charge=source['formal_charges'][old]
        if declared:
            properties.update(radical_electrons=declared['radical_electrons'],no_implicit=True,
                              explicit_hydrogens=source['implicit_hydrogens_by_atom'][old])
            charge=declared['formal_charge']
        if (properties != result['atom_properties'][offset+ordinal]
                or charge!=result['formal_charges'][offset+ordinal]
                or source['implicit_hydrogens_by_atom'][old]!=result['implicit_hydrogens_by_atom'][offset+ordinal]):
            raise ValueError('拆分会改变未声明的价态、氢或自由基；请先明确片段的化学状态')
    if target:
        for ordinal, old in enumerate(surviving):
            properties=copy.deepcopy(target['atom_properties'][old])
            consumption=sum(c.get('radical_consumption',0) for c in s.connections if c['target_id']==target['atom_ids'][old])
            properties['radical_electrons']-=consumption
            if (properties['radical_electrons']<0 or properties!=result['atom_properties'][ordinal]
                    or any(target[key][old] != result[key][ordinal] for key in ('formal_charges','implicit_hydrogens_by_atom'))):
                raise ValueError('接枝会改变目标中未声明的价态、氢或自由基，未采用结果')
    result['layout2d'] = ([target['layout2d'][i] for i in surviving] if target else [])+s.layout
    result['frozen_atom_ids'] = (list(target['frozen_atom_ids']) if target else [])+[mapping[i] for i in report['retained_frozen_ids']]
    for atom, old in zip(result['atoms'], surviving):
        atom['qm'] = target['atoms'][old]['qm']
    for atom, old in zip(result['atoms'][offset:], selected):
        atom['qm'] = source['atoms'][original_ids.index(old)]['qm']
    constraints = [dict(row, atom_ids=[mapping[i] for i in row['atom_ids']]) for row in report['retained_constraints']]
    if target:
        constraints = copy.deepcopy(target['internal_constraints'])+constraints
    result['internal_constraints'] = normalize_constraints(constraints, result['atom_ids'])
    centers = []
    for center in source['geometry_centers']:
        if center['center_id'] not in retained:
            continue
        row = copy.deepcopy(center)
        row['center_id'] = mapping[center['center_id']]
        if pose:
            import numpy as np
            row['frame'] = (np.asarray(pose['rotation'])@np.asarray(row['frame'])).tolist()
        for index,slot in enumerate(row['slots']):
            old = slot['occupant_id']
            replacement = s.replacements.get((center['center_id'], old))
            if old is None:
                cut = next((c for c in report['cut_bonds'] if c['inside_id']==center['center_id']
                            and c.get('source_slot')==index),None)
                if cut:replacement = s.replacements.get((center['center_id'],cut['outside_id']))
            slot['occupant_id'] = mapping.get(old, replacement['atom_id'] if replacement else None)
            if replacement:
                slot['length'] = replacement['length']
        centers.append(row)
    target_replacements = {c['consumed_id']: c for c in s.connections if c.get('consumed_id')}
    if target:
        for center in target['geometry_centers']:
            row = copy.deepcopy(center)
            for index, slot in enumerate(row['slots']):
                connection = target_replacements.get(slot['occupant_id']) or next((c for c in s.connections
                    if c['target_id'] == row['center_id'] and c.get('target_site') == index), None)
                if connection:
                    slot.update(occupant_id=connection['incoming_id'], length=connection['length_angstrom'])
            centers.append(row)
    result['geometry_centers'] = normalize_centers(centers, result)
    preferences = []
    for preference in source['stereo_bond_preferences']:
        center, neighbor = preference['center_id'], preference['neighbor_id']
        replacement = s.replacements.get((center, neighbor))
        if center in retained and (neighbor in retained or replacement):
            preferences.append(dict(center_id=mapping[center], neighbor_id=mapping.get(neighbor,
                replacement['atom_id'] if replacement else None)))
    for cut in report['cut_bonds']:
        replacement = s.replacements.get((cut['inside_id'],cut['outside_id']))
        if cut.get('stereo_preference') and replacement:
            preferences.append(dict(center_id=mapping[cut['inside_id']],neighbor_id=replacement['atom_id']))
    if target:
        for preference in target['stereo_bond_preferences']:
            row = copy.deepcopy(preference)
            if row['neighbor_id'] in target_replacements:
                row['neighbor_id'] = target_replacements[row['neighbor_id']]['incoming_id']
            preferences.append(row)
    result['stereo_bond_preferences'] = validate_preferences(preferences, result['atom_ids'], result['bonds'])
    positions = [[a[k] for k in ('x','y','z')] for a in result['atoms']]
    for index in range(offset+len(selected), len(positions)):
        if any(math.dist(positions[index], point) < .15 for point in positions[:index]):
            raise ValueError('新封端原子造成小于 0.15 Å 的严重重合，未采用片段')
    if target and any(math.dist(positions[i], positions[j]) < .15
                      for i in range(offset, len(positions)) for j in range(offset)):
        raise ValueError('接枝会造成小于 0.15 Å 的严重重合，未采用结果')
    if s.preserve_ids:
        if any(positions[n]!=[source['atoms'][original_ids.index(identity)][k]for k in ('x','y','z')]
               for n,identity in enumerate(selected)):
            raise ValueError('裁切改变了保留原子的坐标，未采用结果')
    elif any(not row['satisfied'] for row in constraint_observations(positions, result['atom_ids'], result['internal_constraints'])):
        raise ValueError('片段传递后的内部约束不满足原有数值门槛')
    result['fragment_transfer'] = dict(id_map=mapping, caps=s.caps, selection_report=report,
        discarded_external_constraints=report['external_constraints'], connections=copy.deepcopy(s.connections))
    result['coordinate_provenance'] = copy.deepcopy(s.provenance)
    if target:
        result['coordinate_provenance'].update(kind='fragment_graft', target_graph_fingerprint=target['graph_fingerprint'],
            serial_map=serial_map, placement=pose, consumed_target_ids=list(consumed), connections=copy.deepcopy(s.connections))
    result['preparation_state'] = 'fragment_transferred'
    return result


def _materialize(packet, actions, discard_external,active_port_id=None):
    selection = _stage_selection(packet, actions, discard_external,active_port_id=active_port_id)
    return _finish_selection(selection, selection.molecule)


def _hydrogen_ports(packet, identities):
    """Derive explicit leaving-H cuts without editing the parent or clipboard."""
    molecule, source, report = _unpack(packet)
    removed = set(_references(identities, report['atom_ids'], '来源氢'))
    port_hosts = {cut['inside_id'] for cut in report['cut_bonds']}
    for identity in removed:
        if identity in port_hosts:raise ValueError('已有未连接端口的原子不能作为来源离去氢')
        _, host = replacement_hydrogen(molecule, identity, _protection(source))
        host_id = source['atom_ids'][host]
        if host_id not in report['atom_ids'] or host_id in removed:
            raise ValueError('来源氢的连接原子须保留在复制选区中')
    selected = [i for i in report['atom_ids'] if i not in removed]
    if not selected:
        raise ValueError('接枝后来源选区不能为空')
    if packet['schema_version']==2:
        if not removed:return copy.deepcopy(packet)
        derived = _report(source,selected)
        derived['cut_bonds'] = copy.deepcopy(report['cut_bonds'])+derived['cut_bonds']
        return _raw_packet(source,derived)
    result = copy.deepcopy(packet)
    result['selected_ids'] = selected
    return result


def _graft_targets(request):
    try:
        from .molecular_coordination import port_descriptors
    except ImportError:
        from molecular_coordination import port_descriptors
    if not isinstance(request, dict) or set(request)-set(SOURCE_KEYS):
        raise ValueError('接枝目标检查包含无效字段')
    _, graph = _source(request)
    candidates = _inspection(graph,_report(graph,graph['atom_ids']))['source_hydrogens']
    result = [dict(target=dict(kind='hydrogen',atom_id=c['atom_id']),role='1',
                   label='%s · %s → %s · %s'%(c['index'],c['name'],c['host_index'],c['host_name'])) for c in candidates]
    for port in port_descriptors(graph):
        if port['occupant_id'] is not None:continue
        index = graph['atom_ids'].index(port['center_id'])
        candidate=dict(target=dict(kind='site',center_id=port['center_id'],site=port['site']),role=port['bond'],
            label='%s · %s / %s · %s'%(index+1,graph['atoms'][index]['name'],port['site']+1,port['bond']),
            length_angstrom=port['length'])
        radicals=graph['atom_properties'][index]['radical_electrons']
        if port['bond'] in {'1','2','3'} and radicals:
            if radicals<int(port['bond']):continue
            candidate['target']['complete_valence']=True
            candidate['radical_consumption']=int(port['bond'])
        result.append(candidate)
    return result


def _unit_direction(values):
    import numpy as np
    vector = np.asarray(values, dtype=float)
    norm = float(np.linalg.norm(vector))
    if norm < 1e-8:
        raise ValueError('接枝端口方向退化，不能猜测接入方向')
    return vector/norm


def _target_connection(connection, molecule, graph, request):
    """Bind an explicit cut to one actual removable H or named vacant site."""
    try:
        from .molecular_coordination import port_descriptors
    except ImportError:
        from molecular_coordination import port_descriptors
    import numpy as np
    cut, policy = connection['cut'], connection['policy']
    target = policy['target']
    length = policy['length_angstrom']
    if (type(length) not in {int, float} or not math.isfinite(length) or not .2 <= length <= 10.):
        raise ValueError('接枝键长须为 0.2–10 Å 的有限数值')
    if not isinstance(target, dict):
        raise ValueError('接枝目标须明确为普通氢或命名空位')
    kind, order = cut['connection']['kind'], str(cut['connection']['order'])
    role = ('in' if cut['inside_id'] == cut['a_id'] else 'out') if kind == 'dative' else order
    ids = graph['atom_ids']
    positions = np.asarray([[a[k] for k in ('x','y','z')] for a in graph['atoms']])
    if target.get('kind') == 'hydrogen' and set(target) == {'kind', 'atom_id'}:
        if not (kind == 'covalent' and order == '1' or kind == 'aromatic' and order == '1.5'):
            raise ValueError('普通氢替换只接受单键或实际芳香闭环端口；多重键和配位连接须使用兼容空位')
        index, host = replacement_hydrogen(molecule, target['atom_id'], request)
        direction = _unit_direction(positions[index]-positions[host])
        connection.update(consumed_id=target['atom_id'], target_id=ids[host])
        center = next((c for c in graph['geometry_centers'] if c['center_id'] == ids[host]), None)
        if center and any(s['occupant_id'] == target['atom_id'] and s['bond'] != role for s in center['slots']):
            raise ValueError('目标几何位点的连接类型与来源切边不匹配')
    elif (target.get('kind') == 'site' and {'kind','center_id','site'}<=set(target)
          and not set(target)-{'kind','center_id','site','complete_valence'}):
        site = target['site']
        if type(site) is not int:
            raise ValueError('目标位点序号须为整数')
        descriptor = next((p for p in port_descriptors(graph)
                           if p['center_id'] == target['center_id'] and p['site'] == site), None)
        if descriptor is None or descriptor['occupant_id'] is not None or descriptor['bond'] != role:
            raise ValueError('目标须为类型和方向兼容的命名空位')
        host = ids.index(target['center_id'])
        direction = _unit_direction(descriptor['direction'])
        connection.update(target_id=ids[host], target_site=site)
        complete=target.get('complete_valence',False)
        if type(complete) is not bool:raise ValueError('构建价态补全须明确选择')
        if complete:
            if kind!='covalent' or order not in {'1','2','3'} or graph['atom_properties'][host]['radical_electrons']<int(order):
                raise ValueError('所选空位不能按声明的键级补全构建价态')
            connection['radical_consumption']=int(order)
    else:
        raise ValueError('接枝目标字段无效；须选择普通氢或明确命名空位')
    connection['length_angstrom'] = float(length)
    return positions[host]+length*direction, -direction, positions[host]


def _graft(request):
    from rdkit import Chem
    import numpy as np
    try:
        from .molecular_stereo import _rotation
        from .molecular_geometry import proper_rotation
    except ImportError:
        from molecular_stereo import _rotation
        from molecular_geometry import proper_rotation
    original_packet = request.get('packet')
    packet = _hydrogen_ports(original_packet, request.get('source_hydrogen_ids', []))
    s = _stage_selection(packet, request.get('boundary_actions', []),
                         request.get('discard_external_constraints', False), allow_connections=True,
                         active_port_id=request.get('active_port_id'))
    if not s.connections:
        raise ValueError('接枝须明确连接至少一个来源端口')
    target_molecule, target = _source(request)
    twist = request.get('twist_degrees', 0.)
    if type(twist) not in {int, float} or not math.isfinite(twist) or not -180. <= twist <= 180.:
        raise ValueError('接枝轴向转角须为 −180–180° 的有限数值')
    if len(s.connections) > 1 and twist != 0:
        raise ValueError('多端口接入由全部端口共同定向，不能再绕单端额外旋转')
    points = np.asarray([[a[k] for k in ('x','y','z')] for a in s.source['atoms']])
    anchors, leaving, destinations, directions, hosts = [], [], [], [], []
    target_keys, edge_keys, consumed = set(), set(), []
    for connection in s.connections:
        cut = connection['cut']
        inside = s.source['atom_ids'].index(cut['inside_id'])
        anchors.append(points[inside]);leaving.append(_unit_direction(cut['direction3d']))
        destination, direction, host = _target_connection(connection, target_molecule, target, request)
        destinations.append(destination);directions.append(direction);hosts.append(host)
        key = ('hydrogen', connection['consumed_id']) if connection.get('consumed_id') else (
            'site', connection['target_id'], connection['target_site'])
        edge = (s.mapping[cut['inside_id']], connection['target_id'])
        if key in target_keys or edge in edge_keys:
            raise ValueError('目标端口或接入连接重复，未采用接枝')
        target_keys.add(key);edge_keys.add(edge)
        if connection.get('consumed_id'):
            consumed.append(connection['consumed_id'])
        connection['incoming_id'] = edge[0]
        s.replacements[cut['inside_id'],cut['outside_id']] = dict(atom_id=edge[1], length=connection['length_angstrom'])
    if set(consumed) & {c['target_id'] for c in s.connections}:
        raise ValueError('接入宿主不能同时作为另一端口的离去氢')
    incoming_ids = _ids(s.molecule)
    if (len(set(incoming_ids)) != len(incoming_ids) or set(incoming_ids) & set(target['atom_ids'])
            or set(incoming_ids) & set(s.source['atom_ids'])):
        raise ValueError('片段新身份无效、重复或与原始分子冲突')
    if len(target['atom_ids'])-len(consumed)+len(incoming_ids) > 500:
        raise ValueError('接枝后的分子超过 500 个显式原子')
    anchors, leaving, destinations, directions = map(np.asarray, (anchors, leaving, destinations, directions))
    if len(s.connections) == 1:
        rotation = _rotation(leaving, directions)
        rotation = np.asarray(proper_rotation(dict(axis=(-directions[0]).tolist(), degrees=twist)))@rotation
        origin, destination = anchors[0], destinations[0]
    else:
        # Unit-length direction landmarks give positions and directions a
        # declared equal angstrom weight. Only a proper rigid fit is allowed.
        source_markers = np.concatenate((anchors, anchors+leaving))
        target_markers = np.concatenate((destinations, destinations+directions))
        origin, destination = source_markers.mean(axis=0), target_markers.mean(axis=0)
        left, _, right = np.linalg.svd((source_markers-origin).T@(target_markers-destination))
        rotation = right.T@np.diag([1.,1.,np.linalg.det(right.T@left.T)])@left.T
    positioned = (anchors-origin)@rotation.T+destination
    errors = np.linalg.norm(positioned-destinations, axis=1)
    angles = np.degrees(np.arccos(np.clip(np.sum((leaving@rotation.T)*directions, axis=1), -1., 1.)))
    if max(errors) > GRAFT_POSITION_TOLERANCE or max(angles) > GRAFT_DIRECTION_TOLERANCE:
        raise ValueError('多端口刚体接入不兼容：位置残差 %.8g Å，方向偏差 %.8g°；未拉伸片段'%
                         (max(errors), max(angles)))
    raw_positions = s.molecule.GetConformer().GetPositions().tolist()
    placed, pose = rigid_edit(raw_positions, incoming_ids, bond_records(s.molecule),
        dict(scope='all', matrix=rotation.tolist(), origin=origin.tolist(), translation=(destination-origin).tolist()))
    for index, point in enumerate(placed):
        s.molecule.GetConformer().SetAtomPosition(index, point)
    pose.update(max_anchor_residual_angstrom=float(max(errors)), max_direction_error_degrees=float(max(angles)),
                anchor_tolerance_angstrom=GRAFT_POSITION_TOLERANCE, direction_tolerance_degrees=GRAFT_DIRECTION_TOLERANCE,
                twist_degrees=twist, direction_landmark_length_angstrom=1.)
    # Depiction follows the first mapped cut; target layout stays exact.
    first = s.connections[0];cut = first['cut'];host = target['atom_ids'].index(first['target_id'])
    delta = np.asarray(cut['direction2d'])
    host_layout = np.asarray(target['layout2d'][host])
    if first.get('consumed_id'):
        target_delta = np.asarray(target['layout2d'][target['atom_ids'].index(first['consumed_id'])])-host_layout
    else:
        target_delta = -directions[0,:2]
    if np.linalg.norm(delta) < 1e-8:delta = np.array([1.,0.])
    if np.linalg.norm(target_delta) < 1e-8:target_delta = np.array([1.,0.])
    target_delta = target_delta/np.linalg.norm(target_delta)
    angle = (math.degrees(math.atan2(-target_delta[1],-target_delta[0])-math.atan2(delta[1],delta[0]))+180)%360-180
    rotated = layout_edit(s.layout, incoming_ids, bond_records(s.molecule), dict(scope='all',degrees=angle))
    active = incoming_ids.index(first['incoming_id']);translation = host_layout+1.5*target_delta-np.asarray(rotated[active])
    s.layout = layout_edit(rotated,incoming_ids,bond_records(s.molecule),dict(scope='all',translation=translation.tolist()))
    pose['depiction'] = dict(policy='first_connection_only', degrees=angle,translation=translation.tolist())
    rw = Chem.RWMol(target_molecule)
    for index in reversed(range(len(target['atom_ids']))):
        if target['atom_ids'][index] in consumed:rw.RemoveAtom(index)
    combined = Chem.RWMol(Chem.CombineMols(rw,s.molecule));ids = _ids(combined)
    for index, connection in enumerate(s.connections):
        a, b = [ids.index(connection[key]) for key in ('incoming_id','target_id')]
        cut = connection['cut']
        if cut['inside_id'] != cut['a_id']:a,b = b,a
        combined.AddBond(a,b,input_bond_type(cut['connection']))
        connection.update(actual_length_angstrom=math.dist(placed[incoming_ids.index(connection['incoming_id'])],hosts[index]),
            anchor_residual_angstrom=float(errors[index]),direction_error_degrees=float(angles[index]))
    for identity in {c['target_id'] for c in s.connections if c.get('radical_consumption')}:
        old=target['atom_properties'][target['atom_ids'].index(identity)]['radical_electrons']
        remaining=old-sum(c.get('radical_consumption',0) for c in s.connections if c['target_id']==identity)
        if remaining<0:raise ValueError('全部接入端口超过目标声明的构建价态')
        combined.GetAtomWithIdx(ids.index(identity)).SetNumRadicalElectrons(remaining)
    s.provenance.update(original_packet_sha256=hashlib.sha256(_encoded(original_packet)).hexdigest(),
                        consumed_source_hydrogen_ids=list(request.get('source_hydrogen_ids',[])))
    if original_packet['schema_version']==2:
        retained=[i for i in original_packet['source']['atom_ids'] if i not in request.get('source_hydrogen_ids',[])]
        s.provenance['original_id_map']={old:s.mapping['a'+str(i)] for i,old in enumerate(retained)}
    return _finish_selection(s,combined,target=target,consumed=consumed,pose=pose)


def _request(graph):
    return dict(molblock=graph['molblock'], atom_ids=graph['atom_ids'],
                no_implicit_hydrogens=[row['no_implicit'] for row in graph['atom_properties']],
                coordinates=[[a[k] for k in ('x','y','z')] for a in graph['atoms']],
                layout2d=graph['layout2d'], geometry_centers=graph.get('geometry_centers', []),
                internal_constraints=graph.get('internal_constraints', []),
                coordinate_provenance=graph.get('coordinate_provenance'), preparation_state=graph.get('preparation_state'))


def execute(request):
    action = request.get('action')
    common = {'operation', 'action'}
    if action == 'copy':
        allowed = common | set(SOURCE_KEYS) | {'selected_ids', 'include_terminal_hydrogens'}
    elif action == 'capture_selection':
        allowed = common | set(SOURCE_KEYS) | {'selected_ids','include_terminal_hydrogens','discard_external_constraints',
                                              'source_sites','source_states'}
    elif action == 'inspect':
        allowed = common | {'packet','source_hydrogen_ids','target','active_port_id'}
    elif action == 'capture':
        allowed = common | {'packet','source_hydrogen_ids','discard_external_constraints','source_sites','source_states'}
    elif action == 'validate_library':
        allowed = common | {'library'}
    elif action == 'graft':
        allowed = common | set(SOURCE_KEYS) | {'packet','boundary_actions','discard_external_constraints',
                                             'source_hydrogen_ids','twist_degrees','active_port_id'}
    else:
        allowed = common | {'packet', 'boundary_actions', 'discard_external_constraints', 'transform', 'layout_translation','active_port_id'}
        if action == 'paste':
            allowed |= set(SOURCE_KEYS)
    if set(request)-allowed:
        raise ValueError('选区传递包含未知参数，未采用默认放置代替指定操作')
    if action == 'copy':
        return selection_packet(request)
    if action == 'capture_selection':
        packet=selection_packet(request)['packet']
        return capture_template(dict(packet=packet,discard_external_constraints=request.get('discard_external_constraints',False),
                                     source_sites=request.get('source_sites', []), source_states=request.get('source_states', [])))
    if action == 'capture':
        return capture_template(request)
    if action == 'validate_library':
        try:from .molecular_fragment_library import validate_metadata
        except ImportError:from molecular_fragment_library import validate_metadata
        library=validate_metadata(request.get('library'))
        for entry in library['fragments']:
            _,_,report=_unpack(entry['packet'])
            # Open typed ports deliberately await their actual final union.
            # A closed template must already pass that same real graph gate.
            if not report['cut_bonds']:_materialize(entry['packet'],[],False)
        return dict(library=library)
    if action == 'inspect':
        packet = _hydrogen_ports(request.get('packet'),request.get('source_hydrogen_ids',[]))
        molecule, graph, report = _unpack(packet)
        report = _active_report(packet,report,request.get('active_port_id'))
        result = _inspection(graph, report,molecule)
        if 'target' in request:result['graft_targets'] = _graft_targets(request['target'])
        return result
    if action == 'graft':
        return _graft(request)
    if action not in {'extract', 'paste'}:
        raise ValueError('未知选区传递操作')
    if action == 'paste' and not request.get('molblock') and any(key in request for key in SOURCE_KEYS):
        raise ValueError('目标缺少明确化学连接，不能把现有坐标当作空白分子覆盖')
    fragment = _materialize(request.get('packet'), request.get('boundary_actions', []),
                            request.get('discard_external_constraints', False),request.get('active_port_id'))
    marks = {i: a['qm'] for i,a in zip(fragment['atom_ids'], fragment['atoms'])}
    frozen = fragment['frozen_atom_ids']
    preferences = fragment['stereo_bond_preferences']
    transfer = fragment['fragment_transfer']
    transform = request.get('transform', {})
    if not isinstance(transform, dict) or set(transform)-{'translation','axis','degrees','matrix','origin'}:
        raise ValueError('片段放置只接受明确的刚体旋转与 Å 平移')
    placed = geometry_edit(dict(_request(fragment), rigid_transform=dict(scope='all', **transform)))
    placed['layout2d'] = layout_edit(placed['layout2d'], placed['atom_ids'], placed['bonds'],
                                    dict(scope='all', translation=request.get('layout_translation', [0.,0.])))
    placed['stereo_bond_preferences'] = preferences
    placed['frozen_atom_ids'] = frozen
    placed['fragment_transfer'] = transfer
    placed['coordinate_provenance'] = copy.deepcopy(fragment['coordinate_provenance'])
    placed['coordinate_provenance']['placement'] = copy.deepcopy(placed['geometry_edit'])
    placed['preparation_state'] = 'fragment_transferred'
    apply_atom_metadata(placed, atom_metadata(fragment))
    for atom, identity in zip(placed['atoms'], placed['atom_ids']):
        atom['qm'] = marks.get(identity, False)
    if action == 'extract' or not request.get('molblock'):
        return placed
    from rdkit import Chem
    target_molecule, target = _source(request)
    if len(target['atoms'])+len(placed['atoms']) > 500:
        raise ValueError('粘贴后的分子超过 500 个显式原子')
    if set(target['atom_ids']) & set(placed['atom_ids']):
        raise ValueError('片段新身份与目标冲突')
    incoming = _molecule(_request(placed))
    for a in target['atoms']:
        origin = [a[k] for k in ('x','y','z')]
        if any(math.dist(origin, [b[k] for k in ('x','y','z')]) < .15 for b in placed['atoms']):
            raise ValueError('粘贴会造成小于 0.15 Å 的严重重合，请明确调整片段位置')
    combined = Chem.CombineMols(target_molecule, incoming)
    sanitize_connections(combined)
    result = describe(combined)
    metadata = atom_metadata(target)+atom_metadata(placed)
    apply_atom_metadata(result, metadata)
    serial_map = remap_new_serials(result, target['atom_ids'])
    for key in ('layout2d','internal_constraints','geometry_centers','stereo_bond_preferences','frozen_atom_ids'):
        result[key] = copy.deepcopy(target.get(key, [])+placed.get(key, []))
    result['internal_constraints'] = normalize_constraints(result['internal_constraints'], result['atom_ids'])
    result['geometry_centers'] = normalize_centers(result['geometry_centers'], result)
    validate_preferences(result['stereo_bond_preferences'], result['atom_ids'], result['bonds'])
    positions = [[a[k] for k in ('x','y','z')] for a in result['atoms']]
    if any(not r['satisfied'] for r in constraint_observations(positions, result['atom_ids'], result['internal_constraints'])):
        raise ValueError('粘贴后的内部约束不满足原有数值门槛')
    for atom, original in zip(result['atoms'], target['atoms']+placed['atoms']):
        atom['qm'] = original['qm']
    result['fragment_transfer'] = transfer
    result['coordinate_provenance'] = copy.deepcopy(placed['coordinate_provenance'])
    result['coordinate_provenance']['target_graph_fingerprint'] = target['graph_fingerprint']
    result['coordinate_provenance']['serial_map'] = serial_map
    result['preparation_state'] = 'fragment_transferred'
    return result
