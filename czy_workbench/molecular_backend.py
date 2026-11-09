"""Molecular graph, depiction, constrained force fields and conformer preparation.

Requests describe explicit molecules. Results are candidates: only the current
document owner can publish them. This module has no Qt or project-write access.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import sys
import uuid

try:from .molecular_geometry import branch_edit,rigid_edit,displace_atom,normalize_constraints,constraint_observations,optimization_scope
except ImportError:from molecular_geometry import branch_edit,rigid_edit,displace_atom,normalize_constraints,constraint_observations,optimization_scope
try:from .molecular_bonds import bond_records,input_bond_type,viewer_projection,require_covalent_model,sanitize_connections
except ImportError:from molecular_bonds import bond_records,input_bond_type,viewer_projection,require_covalent_model,sanitize_connections


GENERATION_POLICY_METRIC = 'etkdgv3-distance-matrix-v1'
GENERATION_POLICY_DIRECT = 'etkdgv3-direct-coordinates-v1'
GENERATION_POLICY_JOINT = 'etkdgv3-direct-coordinates-joint-v1'
GENERATION_POLICY_SCHEMAS = {GENERATION_POLICY_METRIC: 1, GENERATION_POLICY_DIRECT: 2, GENERATION_POLICY_JOINT: 3}
GEOMETRY_REFERENCE_NATIVE = 'rdkit-topology-v1'
GEOMETRY_REFERENCE_COMPLETE_ROLES = 'rdkit-native-complete-hbond-roles-v1'
GEOMETRY_REFERENCE_DECLARED_INTERNAL = 'rdkit-declared-internal-bounds-v1'


def _geometry_reference_policy(request):
    policy = request.get('geometry_reference_policy', GEOMETRY_REFERENCE_NATIVE)
    if type(policy) is not str or policy not in (GEOMETRY_REFERENCE_NATIVE, GEOMETRY_REFERENCE_COMPLETE_ROLES,
                                                GEOMETRY_REFERENCE_DECLARED_INTERNAL):
        raise ValueError('几何参考规则无效')
    return policy


def _geometry_reference_options(request):
    policy = _geometry_reference_policy(request)
    return dict(geometry_reference_policy=policy) if 'geometry_reference_policy' in request else {}


def _hydrogen_inference_options(request, atom_count):
    if 'no_implicit_hydrogens' not in request:
        return {}
    values = request['no_implicit_hydrogens']
    if not isinstance(values, list) or len(values) != atom_count or any(type(v) is not bool for v in values):
        raise ValueError('原子补氢标记须与当前原子逐一对应，并使用布尔值')
    return dict(no_implicit_hydrogens=list(values))


def _expanded_hydrogen_options(request, graph):
    if 'no_implicit_hydrogens' not in request:
        return {}
    values = [row['no_implicit'] for row in graph['atom_properties']]
    return _hydrogen_inference_options(dict(no_implicit_hydrogens=values), len(graph['atom_ids']))


def _generation_policy(request):
    # Unversioned jobs retain their recorded, pre-existing interpretation.
    policy = request.get('generation_policy', GENERATION_POLICY_METRIC)
    if type(policy) is not str or policy not in GENERATION_POLICY_SCHEMAS:
        raise ValueError('三维生成方式记录无效')
    return policy


def _id():
    return uuid.uuid4().hex


def replacement_hydrogen(mol, identity, request):
    """An explicit graft may consume only an unprotected ordinary terminal H."""
    from rdkit import Chem
    ids = _ids(mol)
    if identity not in ids:
        raise ValueError('目标氢原子已变化，请重新选择')
    protected = set()
    for key in ('frozen_ids', 'protected_ids'):
        values = request.get(key, [])
        if (not isinstance(values, list) or any(not isinstance(i, str) or i not in ids for i in values)
                or len(set(values)) != len(values)):
            raise ValueError('保护原子身份无效或重复')
        protected.update(values)
    for row in normalize_constraints(request.get('internal_constraints', []), ids):
        protected.update(row['atom_ids'])
    atom = mol.GetAtomWithIdx(ids.index(identity))
    if (atom.GetSymbol() != 'H' or atom.GetDegree() != 1 or atom.GetIsotope()
            or atom.GetFormalCharge() or atom.GetNumRadicalElectrons() or identity in protected
            or atom.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE
            or any(center.get('center_id') == identity for center in request.get('geometry_centers', []))):
        raise ValueError('仅可替换未冻结、未作 QM 或约束标记的普通中性末端氢；同位素氢和几何中心保持不变')
    return atom.GetIdx(), atom.GetNeighbors()[0].GetIdx()


def _finite(value):
    value = float(value)
    if not math.isfinite(value) or abs(value) > 10000:
        raise ValueError('原子坐标必须是有限值，且在允许的坐标范围内')
    return value


def _molecule(request):
    from rdkit import Chem
    mol = Chem.MolFromMolBlock(request.get('molblock', ''), removeHs=False, sanitize=False)
    if mol is None or not 1 <= mol.GetNumAtoms() <= 500:
        raise ValueError('请先载入明确化学连接的分子；此建模入口接受 1–500 个原子')
    hydrogen_options = _hydrogen_inference_options(request, mol.GetNumAtoms())
    if hydrogen_options:
        for atom, value in zip(mol.GetAtoms(), hydrogen_options['no_implicit_hydrogens']):
            atom.SetNoImplicit(value)
    sanitize_connections(mol)
    ids = list(request.get('atom_ids') or [_id() for _ in mol.GetAtoms()])
    if len(ids) != mol.GetNumAtoms() or len(set(ids)) != len(ids) or not all(isinstance(i,str) and i for i in ids):
        raise ValueError('原子身份与连接表不匹配')
    for atom, identity in zip(mol.GetAtoms(), ids):
        atom.SetProp('_MolCpmpassId', identity)
    original_stereo=_stereo_key(mol) if request.get('require_same_stereo') else None
    xyz = request.get('coordinates')
    if xyz is not None:
        if len(xyz) != mol.GetNumAtoms() or any(len(p) != 3 for p in xyz):
            raise ValueError('原子坐标与连接表不匹配')
        for i, point in enumerate(xyz):
            mol.GetConformer().SetAtomPosition(i, [_finite(v) for v in point])
    if original_stereo is not None and original_stereo!=_stereo_key(mol):raise ValueError('结果改变了源分子的已定义立体构型，未自动采用')
    return mol


def _ids(mol):
    ids = []
    for atom in mol.GetAtoms():
        if not atom.HasProp('_MolCpmpassId'):
            atom.SetProp('_MolCpmpassId', _id())
        ids.append(atom.GetProp('_MolCpmpassId'))
    return ids


def _graph_key(mol):
    atoms = [(a.GetProp('_MolCpmpassId'), a.GetSymbol(), a.GetFormalCharge(), a.GetIsotope()) for a in mol.GetAtoms()]
    bonds = [(b.GetBeginAtomIdx(),b.GetEndAtomIdx(),b.GetBondTypeAsDouble(),b.GetIsAromatic()) for b in mol.GetBonds()]
    for row,bond in enumerate(mol.GetBonds()):
        if str(bond.GetBondType()) not in {'SINGLE','DOUBLE','TRIPLE','AROMATIC'}:
            bonds[row] += (str(bond.GetBondType()),)
    return hashlib.sha256(json.dumps([atoms,bonds],sort_keys=True).encode()).hexdigest()


def electronic_settings_identity(graph):
    """Live settings identity only; archived graph/source fingerprints stay unchanged."""
    ids=graph.get('atom_ids',[]);atoms=graph.get('atoms',[])
    fields=('formal_charges','isotope_numbers','atom_properties')
    if (not isinstance(ids,list) or len(ids)!=len(atoms)
            or any(not isinstance(i,str) for i in ids)
            or any(not isinstance(graph.get(k),list) or len(graph[k])!=len(ids) for k in fields)):
        return ('untyped',tuple(ids),graph.get('graph_fingerprint'))
    nodes=sorted((identity,atom['element'],*[graph[k][n] for k in fields])for n,(identity,atom) in enumerate(zip(ids,atoms)))
    edges=[]
    for bond in graph.get('bonds',[]):
        a,b=ids[bond['a']-1],ids[bond['b']-1]
        if bond.get('kind')!='dative':a,b=sorted((a,b))
        edges.append([a,b,{k:v for k,v in bond.items()if k not in ('a','b')}])
    encoded_edges=sorted(json.dumps(v,sort_keys=True)for v in edges)
    return ('typed',hashlib.sha256(json.dumps([nodes,encoded_edges],sort_keys=True).encode()).hexdigest())


def _stereo_key(mol):
    """Measure the current geometry on a copy; never relabel the source."""
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    probe=Chem.Mol(mol)
    for item in list(probe.GetAtoms())+list(probe.GetBonds()):
        if item.HasProp('_CIPCode'):item.ClearProp('_CIPCode')
    Chem.AssignStereochemistryFrom3D(probe,replaceExistingTags=True)
    rdCIPLabeler.AssignCIPLabels(probe)
    return {'centers':{a.GetProp('_MolCpmpassId'):a.GetProp('_CIPCode') for a in probe.GetAtoms() if a.HasProp('_CIPCode')},
        'double_bonds':sorted((min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),str(b.GetStereo()))
            for b in probe.GetBonds() if b.GetStereo()!=Chem.BondStereo.STEREONONE)}


def _rotate(vector,axis,angle):
    cosine,sine=math.cos(angle),math.sin(angle)
    dot=sum(a*b for a,b in zip(axis,vector))
    cross=[axis[1]*vector[2]-axis[2]*vector[1],axis[2]*vector[0]-axis[0]*vector[2],axis[0]*vector[1]-axis[1]*vector[0]]
    return [v*cosine+c*sine+a*dot*(1-cosine) for v,c,a in zip(vector,cross,axis)]


def _fragment_positions(mol,fragment,site,anchor,dummy):
    """Align the new bond and choose an azimuth with fewer local overlaps."""
    from rdkit import Chem
    host=mol.GetAtomWithIdx(site).GetNeighbors()[0].GetIdx()
    conf=mol.GetConformer();fc=fragment.GetConformer()
    origin=list(conf.GetAtomPosition(host));hydrogen=list(conf.GetAtomPosition(site))
    u=[b-a for a,b in zip(origin,hydrogen)];length=math.sqrt(sum(v*v for v in u))
    if length<.1:raise ValueError('取代位置的氢与骨架重合，无法确定接枝方向')
    u=[v/length for v in u];target=[-v for v in u]
    a=list(fc.GetAtomPosition(anchor));d=list(fc.GetAtomPosition(dummy))
    v=[q-p for p,q in zip(a,d)];norm=math.sqrt(sum(x*x for x in v));v=[x/norm for x in v]
    cross=[v[1]*target[2]-v[2]*target[1],v[2]*target[0]-v[0]*target[2],v[0]*target[1]-v[1]*target[0]]
    sine=math.sqrt(sum(x*x for x in cross));cosine=max(-1.,min(1.,sum(x*y for x,y in zip(v,target))))
    if sine>1e-9:axis=[x/sine for x in cross];angle=math.atan2(sine,cosine)
    elif cosine<0:
        basis=[1.,0.,0.] if abs(v[0])<.8 else [0.,1.,0.]
        axis=[v[1]*basis[2]-v[2]*basis[1],v[2]*basis[0]-v[0]*basis[2],v[0]*basis[1]-v[1]*basis[0]]
        norm=math.sqrt(sum(x*x for x in axis));axis=[x/norm for x in axis];angle=math.pi
    else:axis=[1.,0.,0.];angle=0.
    table=Chem.GetPeriodicTable()
    bond_length=table.GetRcovalent(mol.GetAtomWithIdx(host).GetAtomicNum())+table.GetRcovalent(fragment.GetAtomWithIdx(anchor).GetAtomicNum())
    target_point=[p+bond_length*x for p,x in zip(origin,u)]
    relative=[_rotate([p-q for p,q in zip(fc.GetAtomPosition(i),a)],axis,angle) for i in range(fragment.GetNumAtoms())]
    best=None
    for step in range(12):
        points=[[q+r for q,r in zip(target_point,_rotate(p,u,step*math.pi/6))] for p in relative]
        score=0.
        for i,point in enumerate(points):
            if i==dummy:continue
            for j,atom in enumerate(mol.GetAtoms()):
                if j in (site,host):continue
                distance=math.dist(point,list(conf.GetAtomPosition(j)))
                threshold=.65*(table.GetRvdw(atom.GetAtomicNum())+table.GetRvdw(fragment.GetAtomWithIdx(i).GetAtomicNum()))
                score+=max(0.,threshold-distance)**2
        if best is None or score<best[0]:best=(score,points)
    return best[1]


ATOM_LABEL_FIELDS = ('name', 'chain', 'residue', 'resid', 'serial')


def atom_metadata(graph):
    return [dict(atom_id=identity, **{key: atom[key] for key in ATOM_LABEL_FIELDS})
            for identity, atom in zip(graph['atom_ids'], graph['atoms'])]


def remap_new_serials(graph, protected_ids):
    """Keep existing serials exact; allocate only colliding new atom labels."""
    protected = set(protected_ids)
    rows = list(zip(graph['atom_ids'], graph['atoms']))
    used = {atom['serial'] for identity, atom in rows if identity in protected}
    changes = []
    next_serial = 1
    for identity, atom in rows:
        if identity in protected:
            continue
        original = atom['serial']
        if original in used:
            while next_serial in used:
                next_serial += 1
            atom['serial'] = next_serial
            changes.append(dict(atom_id=identity, source_serial=original, target_serial=next_serial))
        used.add(atom['serial'])
    return changes


def apply_atom_metadata(graph, rows):
    """Validate complete identity-bound table labels before changing any row."""
    ids = graph['atom_ids']
    if not isinstance(rows, list) or len(rows) != len(ids):
        raise ValueError('原子标签与稳定身份数量不匹配')
    known = set(ids)
    mapping = {}
    for row in rows:
        if not isinstance(row, dict) or set(row) != {'atom_id', *ATOM_LABEL_FIELDS}:
            raise ValueError('原子标签字段不完整或包含未知字段')
        identity = row['atom_id']
        if not isinstance(identity, str) or identity not in known or identity in mapping:
            raise ValueError('原子标签身份无效或重复')
        for key in ('name', 'chain', 'residue', 'resid'):
            value = row[key]
            if (not isinstance(value, str) or len(value) > 128
                    or any(ord(character) < 32 for character in value)):
                raise ValueError('原子名称、链或残基标签无效')
        if type(row['serial']) is not int or not -2**31 <= row['serial'] < 2**31:
            raise ValueError('原子序号须为有界整数')
        mapping[identity] = row
    for identity, atom in zip(ids, graph['atoms']):
        atom.update({key: mapping[identity][key] for key in ATOM_LABEL_FIELDS})
    return graph


def _atomic_mass_values(mol):
    """Use the same registered neutral-mass policy for display and geometry."""
    try:from .electronic_masses import nuclide_mass
    except ImportError:from electronic_masses import nuclide_mass
    masses = []
    for atom in mol.GetAtoms():
        try:
            mass = (nuclide_mass(atom.GetSymbol(), atom.GetIsotope()) if atom.GetIsotope()
                    else float(atom.GetMass()))
            masses.append(mass if mass is not None and math.isfinite(mass) and mass > 0 else None)
        except ValueError:
            masses.append(None)
    return masses


def describe(mol, **extra):
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdDepictor, rdMolDescriptors, Descriptors, rdCIPLabeler
    ids = _ids(mol)
    if not mol.GetNumConformers():
        raise ValueError('分子没有坐标')
    positions = mol.GetConformer()
    for item in list(mol.GetAtoms())+list(mol.GetBonds()):
        if item.HasProp('_CIPCode'):item.ClearProp('_CIPCode')
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    plane = Chem.Mol(mol)
    rdDepictor.Compute2DCoords(plane)
    atoms = []
    for i, atom in enumerate(mol.GetAtoms()):
        p = positions.GetAtomPosition(i)
        atoms.append(dict(index=i+1,serial=i+1,name=atom.GetSymbol()+str(i+1),element=atom.GetSymbol(),
            residue='MOL',chain='',resid='1',x=_finite(p.x),y=_finite(p.y),z=_finite(p.z),qm=False))
    conf2d = plane.GetConformer()
    result = {'schema_version':1,'atoms':atoms,'atom_ids':ids,'molblock':Chem.MolToMolBlock(mol),
        'formal_charges':[a.GetFormalCharge() for a in mol.GetAtoms()],
        'isotope_numbers':[a.GetIsotope() for a in mol.GetAtoms()],
        'implicit_hydrogens_by_atom':[a.GetNumImplicitHs()+a.GetNumExplicitHs() for a in mol.GetAtoms()],
        'bonds':bond_records(mol),
        'atom_properties':[dict(isotope=a.GetIsotope(),radical_electrons=a.GetNumRadicalElectrons(),
            explicit_hydrogens=a.GetNumExplicitHs(),no_implicit=a.GetNoImplicit(),aromatic=a.GetIsAromatic()) for a in mol.GetAtoms()],
        'layout2d':[[conf2d.GetAtomPosition(i).x,conf2d.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())],
        'smiles':Chem.MolToSmiles(Chem.RemoveHs(mol),isomericSmiles=True),
        'stereocenters':[dict(atom=a.GetIdx()+1,CIP=a.GetProp('_CIPCode')) for a in mol.GetAtoms() if a.HasProp('_CIPCode')],
        'double_bond_stereo':[dict(a=b.GetBeginAtomIdx()+1,b=b.GetEndAtomIdx()+1,CIP=b.GetProp('_CIPCode'))
            for b in mol.GetBonds() if b.HasProp('_CIPCode') and b.GetProp('_CIPCode') in {'E','Z'}],
        'properties':dict(formula=rdMolDescriptors.CalcMolFormula(mol),molecular_weight=Descriptors.MolWt(mol),
            formal_charge=sum(a.GetFormalCharge() for a in mol.GetAtoms()),
            radical_electrons=sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms()),
            implicit_hydrogens=sum(a.GetNumImplicitHs()+a.GetNumExplicitHs() for a in mol.GetAtoms()),
            fragments=len(Chem.GetMolFrags(mol))),
        'rdkit_version':rdBase.rdkitVersion,'graph_fingerprint':_graph_key(mol),
        'optimization_method':None,'optimization_returncode':None,'scope':'Molecular preparation; not an experimental or electronic-state validation'}
    projection=viewer_projection(mol)
    if projection is not None:result['viewer_molblock']=projection
    masses = _atomic_mass_values(mol)
    result['atomic_masses_amu']=masses
    result['mass_convention']='RDKit tabulated neutral nuclide mass for explicit labels; element-table default (average or conventional) for unspecified atoms; unregistered masses are null.'
    if any(mass is None for mass in masses):result['properties']['molecular_weight']=None
    result['potential_stereochemistry']=[]
    for item in Chem.FindPotentialStereo(mol,cleanIt=False,flagPossible=True):
        if str(item.type)=='Atom_Tetrahedral':indices=[item.centeredOn];kind='atom'
        elif str(item.type)=='Bond_Double':
            bond=mol.GetBondWithIdx(item.centeredOn);indices=[bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()];kind='double'
        else:continue
        result['potential_stereochemistry'].append(dict(kind=kind,atom_ids=[ids[i] for i in indices],
            atom_indices=[i+1 for i in indices],specified=str(item.specified)))
    result.update(extra)
    return result


def enrich(result):
    """Add shared metadata to an existing load/build result, without new geometry."""
    mol = _molecule(result)
    shared = describe(mol)
    for key in ('atom_ids','layout2d','properties','rdkit_version','graph_fingerprint','implicit_hydrogens_by_atom','isotope_numbers','double_bond_stereo','bonds','atom_properties','potential_stereochemistry','atomic_masses_amu','mass_convention'):
        result[key] = shared[key]
    if 'viewer_molblock' in shared:result['viewer_molblock']=shared['viewer_molblock']
    return result


FRAGMENTS = {
    'methyl': ('甲基', '[*]C'), 'hydroxyl': ('羟基', '[*]O'),
    'amino': ('氨基', '[*]N'), 'carbonyl': ('醛基', '[*]C=O'),
    'carboxyl': ('羧基', '[*]C(=O)O'), 'amide': ('酰胺基', '[*]C(=O)N'),
    'phenyl': ('苯基', '[*]c1ccccc1'), 'pyridyl': ('吡啶基', '[*]c1ccncc1'),
    'cyclohexyl': ('环己基', '[*]C1CCCCC1'), 'ethyl': ('乙基', '[*]CC'),
    'fluoro': ('氟', '[*]F'), 'chloro': ('氯', '[*]Cl'),
}


def edit(request):
    from rdkit import Chem
    mol = _molecule(request)
    action = request.get('action')
    selected = list(dict.fromkeys(request.get('selected_ids', [])))
    mapping = {identity:i for i,identity in enumerate(_ids(mol))}
    if any(i not in mapping for i in selected):
        raise ValueError('所选原子已变化，请重新选择')
    indices = [mapping[i] for i in selected]
    rw = Chem.RWMol(mol)
    if action == 'add_atom':
        atom = Chem.Atom(str(request.get('element','C')))
        atom.SetProp('_MolCpmpassId', _id())
        index = rw.AddAtom(atom)
        point = request.get('position',[0,0,0])
        rw.GetConformer().SetAtomPosition(index,[_finite(v) for v in point])
    elif action == 'delete_atoms':
        if not indices or len(indices) == mol.GetNumAtoms():
            raise ValueError('请选择部分原子；新建空白文档请使用新建按钮')
        for index in sorted(indices,reverse=True):
            rw.RemoveAtom(index)
    elif action in {'element','charge','isotope'}:
        if len(indices) != 1:
            raise ValueError('请选择一个原子')
        atom = rw.GetAtomWithIdx(indices[0])
        if action == 'element':
            atom.SetAtomicNum(Chem.Atom(str(request['element'])).GetAtomicNum())
        elif action=='charge':
            charge = request.get('charge')
            if type(charge) is not int or not -8 <= charge <= 8:
                raise ValueError('形式电荷须为 -8 到 8 的整数')
            atom.SetFormalCharge(charge)
        else:
            try:from .electronic_masses import nuclide_mass
            except ImportError:from electronic_masses import nuclide_mass
            isotope=request.get('isotope');nuclide_mass(atom.GetSymbol(),isotope)
            atom.SetIsotope(isotope)
    elif action == 'bond':
        if len(indices) != 2:
            raise ValueError('请按顺序选择两个原子')
        a,b = indices
        bond = rw.GetBondBetweenAtoms(a,b)
        order = str(request.get('order','1'))
        types = {'1':Chem.BondType.SINGLE,'2':Chem.BondType.DOUBLE,'3':Chem.BondType.TRIPLE}
        if bond:
            if bond.GetIsAromatic():
                Chem.Kekulize(rw,clearAromaticFlags=True)
            rw.RemoveBond(a,b)
        if order != '0':
            if order not in types and order not in {'->','dative','zero'}:
                raise ValueError('此交互编辑入口使用明确的单/双/三键，芳香环请使用片段模板')
            rw.AddBond(a,b,input_bond_type(dict(order=order)))
    elif action == 'attach_fragment':
        if len(indices) != 1:
            raise ValueError('选择一个要被片段取代的末端氢原子')
        index, host_index = replacement_hydrogen(mol, selected[0], request)
        host_id = mol.GetAtomWithIdx(host_index).GetProp('_MolCpmpassId')
        if request.get('fragment') not in FRAGMENTS:
            raise ValueError('未知片段')
        fragment = Chem.MolFromSmiles(FRAGMENTS[request['fragment']][1])
        fragment = Chem.AddHs(fragment)
        # Generate the new fragment independently; existing coordinates stay fixed.
        from rdkit.Chem import AllChem
        params = AllChem.ETKDGv3(); params.randomSeed=20261104
        if AllChem.EmbedMolecule(fragment,params) != 0:
            raise ValueError('片段三维构建失败')
        for atom in fragment.GetAtoms():
            atom.SetProp('_MolCpmpassId',_id())
        dummy = next(a.GetIdx() for a in fragment.GetAtoms() if a.GetAtomicNum()==0)
        anchor = fragment.GetAtomWithIdx(dummy).GetNeighbors()[0].GetIdx()
        points=_fragment_positions(mol,fragment,index,anchor,dummy)
        rw.RemoveAtom(index)
        base = rw.GetMol(); offset=base.GetNumAtoms()
        joined=Chem.RWMol(Chem.CombineMols(base,fragment))
        host=next(a.GetIdx() for a in joined.GetAtoms() if a.GetProp('_MolCpmpassId')==host_id)
        conf=joined.GetConformer()
        for i in range(fragment.GetNumAtoms()):
            conf.SetAtomPosition(offset+i,points[i])
        joined.AddBond(host,offset+anchor,Chem.BondType.SINGLE)
        joined.RemoveAtom(offset+dummy)
        rw=joined
    else:
        raise ValueError('未知建模操作')
    candidate=rw.GetMol()
    candidate.UpdatePropertyCache(strict=False)
    sanitize_connections(candidate)
    result=describe(candidate,preparation_state='graph_edited',
        removed_atom_ids=[i for i in mapping if i not in _ids(candidate)])
    if action=='isotope':
        layout=request.get('layout2d')
        if layout is not None:
            if not isinstance(layout,list) or len(layout)!=len(mapping) or any(not isinstance(p,(list,tuple)) or len(p)!=2 for p in layout):
                raise ValueError('二维绘图坐标无效')
            result['layout2d']=[[_finite(v) for v in p] for p in layout]
        before=mol.GetAtomWithIdx(indices[0]).GetIsotope()
        result['isotope_edit']=dict(atom_id=selected[0],before=before,after=isotope,coordinates_changed=False)
        prior=copy.deepcopy(request.get('coordinate_provenance'))
        if isinstance(prior,dict) and prior.get('kind')=='isotope_assignment':prior=prior.get('geometry_source')
        result['coordinate_provenance']=dict(kind='isotope_assignment',geometry_source=prior,
            coordinates_changed=False,last_change=result['isotope_edit'])
    return result


def embed(request):
    return _generate_3d_candidate(request)


def _has_periodic_metadata(request):
    keys={'lattice_angstrom','fractional_coordinates','cell','cell_angstrom','cell_vectors',
          'pbc','periodic','periodic_axes','bond_images','image_shifts'}
    return bool(keys&request.keys()) or any(isinstance(row,dict)
        and {'image','image_shift','image_shifts'}&row.keys() for row in request.get('bonds',[]))


def _generation_input(request, result_ids=None):
    """Expand only explicit H, with the existing full-regeneration contract."""
    from rdkit import Chem
    _generation_policy(request)
    _geometry_reference_policy(request)
    try:from .molecular_coordination import require_complete
    except ImportError:from molecular_coordination import require_complete
    require_complete(request)
    if _has_periodic_metadata(request):
        raise ValueError('三维生成尚未核验晶胞或周期镜像，不能按孤立分子处理')
    if request.get('coordinates') is not None and any(type(v) not in {int,float}
            for point in request['coordinates'] for v in point):
        raise ValueError('三维生成坐标维度或数值无效')
    source=_molecule(request)
    if not request.get('atom_ids') and result_ids is not None:
        if (not isinstance(result_ids,list) or len(result_ids)<source.GetNumAtoms()
                or any(not isinstance(i,str) or not i for i in result_ids)):
            raise ValueError('三维生成改变了原有原子身份或补氢身份记录')
        for atom,identity in zip(source.GetAtoms(),result_ids):atom.SetProp('_MolCpmpassId',identity)
    original_ids=_ids(source)
    protected=request.get('protected_ids',[])
    if (not isinstance(protected,list) or any(not isinstance(i,str) or i not in original_ids for i in protected)
            or len(set(protected))!=len(protected)):
        raise ValueError('三维生成的QM原子标记与源原子不一致')
    scope=optimization_scope(original_ids,request.get('frozen_ids',[]))
    if scope['permanent_frozen_atom_ids']:
        raise ValueError('重新生成三维会改变全部坐标，请先明确解除冻结')
    if request.get('movable_atom_ids') is not None:
        raise ValueError('重新生成三维作用于全部原子，不能作为选区整理')
    seed=request.get('seed',20261104);steps=request.get('max_steps',500)
    if type(seed) is not int or not 0<=seed<=2147483647:
        raise ValueError('三维生成随机种子须为0–2147483647的整数')
    if type(steps) is not int or not 1<=steps<=5000:raise ValueError('整理步数须为 1–5000')
    rows=normalize_constraints(request.get('internal_constraints',[]),original_ids)
    require_covalent_model(source)
    mol=Chem.AddHs(source)
    if mol.GetNumAtoms()>500:raise ValueError('补氢后超过 500 个原子，请缩小分子再编辑')
    if result_ids is not None:
        if (not isinstance(result_ids,list) or len(result_ids)!=mol.GetNumAtoms()
                or result_ids[:len(original_ids)]!=original_ids or len(set(result_ids))!=len(result_ids)
                or any(not isinstance(i,str) or not i for i in result_ids)):
            raise ValueError('三维生成改变了原有原子身份或补氢身份记录')
        for atom,identity in zip(mol.GetAtoms(),result_ids):atom.SetProp('_MolCpmpassId',identity)
    return source,mol,seed,steps,rows


def _generation_parameters(seed, policy=GENERATION_POLICY_METRIC):
    from rdkit.Chem import AllChem
    _generation_policy(dict(generation_policy=policy))
    params=AllChem.ETKDGv3();params.randomSeed=seed;params.enforceChirality=True;params.trackFailures=True
    params.useRandomCoords = policy != GENERATION_POLICY_METRIC
    params.embedFragmentsSeparately = policy != GENERATION_POLICY_JOINT
    keys=('randomSeed','numThreads','maxIterations','enforceChirality','useRandomCoords','clearConfs',
          'enableSequentialRandomSeeds','useBasicKnowledge','useExpTorsionAnglePrefs','embedFragmentsSeparately','trackFailures')
    return params,{key:getattr(params,key) for key in keys}


def _generation_reference(mol, request):
    """Canonical file representation; exact native coordinates stay unchanged."""
    initial=describe(mol)
    values=dict(molblock=initial['molblock'],atom_ids=initial['atom_ids'],
                coordinates=[[a[k] for k in ('x','y','z')] for a in initial['atoms']],
                **_expanded_hydrogen_options(request, initial))
    reference=describe(_molecule(values),preparation_state='embedded_not_optimized')
    if request.get('geometry_centers'):
        try:from .molecular_coordination import normalize_centers
        except ImportError:from molecular_coordination import normalize_centers
        reference['geometry_centers']=normalize_centers(request['geometry_centers'],reference)
    return reference


def _generation_known_stereo(source, request):
    encoded=dict(request,atom_ids=_ids(source));encoded.pop('coordinates',None)
    original=_stereo_key(_molecule(encoded));measured=_stereo_key(source)
    centers=dict(measured['centers']);centers.update(original['centers'])
    bonds={(a,b):label for a,b,label in measured['double_bonds']}
    bonds.update({(a,b):label for a,b,label in original['double_bonds']})
    return dict(centers=centers,double_bonds=[(a,b,label) for (a,b),label in sorted(bonds.items()) if label!='STEREOANY'])


def _generation_report(result, request, source_graph=None):
    """Reconstruct generation gates; never rerun embedding or optimization."""
    from rdkit import Chem,rdBase
    import numpy as np
    try:from .molecular_geometry import geometry_cleanup_source,_same_geometry_values,generation_constraint_review
    except ImportError:from molecular_geometry import geometry_cleanup_source,_same_geometry_values,generation_constraint_review
    source,expanded,seed,steps,rows=_generation_input(request,result['atom_ids'])
    source_ids=_ids(source);ids=_ids(expanded);proof=result['coordinate_provenance']
    original=describe(Chem.Mol(source))
    if source_graph is not None:
        supplied=geometry_cleanup_source(source_graph);expected=geometry_cleanup_source(original)
        keys=set(expected)-{'stereocenters','double_bond_stereo'}
        if any(not _same_geometry_values(supplied[k],expected[k]) for k in keys):
            raise ValueError('三维生成的原始分子记录与提交结构不一致')
    source_body=dict(molblock=request['molblock'],atom_ids=source_ids,
        coordinates=source.GetConformer().GetPositions().tolist(),layout2d=request.get('layout2d'),
        geometry_centers=copy.deepcopy(request.get('geometry_centers',[])),internal_constraints=rows,
        protected_ids=request.get('protected_ids',[]),**_geometry_reference_options(request),
        **_hydrogen_inference_options(request, len(source_ids)))
    prior=request.get('coordinate_provenance')
    if isinstance(prior,dict) and prior.get('kind')=='3d_generation':prior=prior.get('geometry_source')
    policy = _generation_policy(request)
    _,parameters=_generation_parameters(seed, policy)
    from rdkit.Chem import rdDistGeom
    causes={name:int(value) for name,value in rdDistGeom.EmbedFailureCauses.names.items()}
    failures=proof.get('native_failure_counts')
    if (not _same_geometry_values(proof.get('native_failure_cause_indices'),causes) or not isinstance(failures,list)
            or len(failures)>max(causes.values())+1 or any(type(v) is not int or v<0 for v in failures)
            or 'native_attempt_count' not in proof or proof['native_attempt_count'] is not None):
        raise ValueError('三维生成的原生失败计数记录无效')
    exact=lambda a,b:json.dumps(a,sort_keys=True,separators=(',',':'),allow_nan=False)==json.dumps(b,sort_keys=True,separators=(',',':'),allow_nan=False)
    if (proof.get('kind')!='3d_generation' or type(proof.get('schema_version')) is not int
            or proof['schema_version']!=GENERATION_POLICY_SCHEMAS[policy]
            or (policy!=GENERATION_POLICY_METRIC and proof.get('generation_policy')!=policy)
            or (policy==GENERATION_POLICY_METRIC and 'generation_policy' in proof)
            or proof.get('optimized') is not False or proof.get('physical_potential') is not False
            or not exact(proof.get('source_molecule'),source_body) or not exact(proof.get('geometry_source'),prior)
            or proof.get('source_molblock_sha256')!=hashlib.sha256(request['molblock'].encode()).hexdigest()
            or proof.get('rdkit_version')!=rdBase.rdkitVersion or not _same_geometry_values(proof.get('embedding_parameters'),parameters)
            or type(proof.get('embedding_invocations')) is not int or proof['embedding_invocations']!=1
            or type(proof.get('embedding_status')) is not int or proof['embedding_status']!=0):
        raise ValueError('三维生成来源、原生参数或调用记录与提交作业不一致')
    reference=proof['embedding_reference']
    def checked_graph(blob):
        points=[[a[k] for k in ('x','y','z')] for a in blob['atoms']]
        if (len(points)!=len(ids) or any(type(v) not in {int,float} or not math.isfinite(v)
                or abs(v)>10000 for p in points for v in p)):
            raise ValueError('三维生成坐标维度或数值无效')
        candidate=Chem.Mol(expanded)
        for i,point in enumerate(points):candidate.GetConformer().SetAtomPosition(i,point)
        expected=_generation_reference(candidate,request)
        for key in ('atoms','atom_ids','molblock','bonds','graph_fingerprint','formal_charges','isotope_numbers',
                    'atom_properties','implicit_hydrogens_by_atom','stereocenters','double_bond_stereo',
                    'potential_stereochemistry','atomic_masses_amu','mass_convention','rdkit_version','properties','smiles'):
            if not _same_geometry_values(blob.get(key),expected.get(key)):
                raise ValueError('三维生成改变了化学状态、原子顺序或实际立体信息')
        return expected,points
    reference_expected,reference_points=checked_graph(reference)
    if not _same_geometry_values(reference,reference_expected):
        raise ValueError('三维生成的实际构象参考不完整或被改写')
    final_expected,points=checked_graph(result)
    known=_generation_known_stereo(source,request)
    final=_stereo_key(_molecule(dict(molblock=result['molblock'],atom_ids=ids,coordinates=points)))
    stereo_ok=(all(final['centers'].get(i)==label for i,label in known['centers'].items())
        and all((a,b,label) in final['double_bonds'] for a,b,label in known['double_bonds']))
    if source_graph is not None:
        encoded=dict(request,atom_ids=source_ids);encoded.pop('coordinates',None)
        encoded_graph=describe(_molecule(encoded))
        expected_bonds={(min(r['a'],r['b']),max(r['a'],r['b'])):r['CIP']
                        for r in original['double_bond_stereo']}
        expected_bonds.update({(min(r['a'],r['b']),max(r['a'],r['b'])):r['CIP']
                               for r in encoded_graph['double_bond_stereo']})
        if (any(known['centers'].get(source_ids[r['atom']-1])!=r['CIP'] for r in source_graph['stereocenters'])
                or any(expected_bonds.get((min(r['a'],r['b']),max(r['a'],r['b'])))!=r['CIP']
                       for r in source_graph['double_bond_stereo'])):
            raise ValueError('三维生成的已定义源立体构型与原始记录不一致')
    if (result.get('frozen_atom_ids')!=[] or result.get('internal_constraints')!=rows
            or result.get('stereo_bond_preferences',[])!=request.get('stereo_bond_preferences',[])
            or 'optimization' in result):
        raise ValueError('三维生成改变了原始约束、冻结或绘图记录')
    refinement=None;error=proof.get('refinement_error')
    if error is not None and (not isinstance(error,str) or not error or not rows):
        raise ValueError('三维生成的约束调整错误记录无效')
    if rows and error is None:
        if (not _same_geometry_values(proof.get('refinement_metadata'),result.get('geometry_cleanup'))
                or proof.get('refinement_targets')!=result.get('geometry_targets')):
            raise ValueError('三维生成的便携约束记录与实际调整结果不一致')
        submitted=dict(operation='model_geometry_clean',molblock=reference['molblock'],atom_ids=ids,
            coordinates=reference_points,layout2d=reference['layout2d'],internal_constraints=rows,
            geometry_centers=reference.get('geometry_centers',[]),max_steps=steps,coordinate_provenance=None,
            **_geometry_reference_options(request),**_expanded_hydrogen_options(request, reference))
        stage=dict(result,coordinate_provenance=proof.get('refinement_provenance'))
        refinement=generation_constraint_review(stage,submitted,geometry_cleanup_source(reference))
    else:
        if (proof.get('refinement_provenance') is not None or proof.get('refinement_metadata') is not None
                or proof.get('refinement_targets') is not None or 'geometry_cleanup' in result
                or 'geometry_targets' in result or points!=reference_points):
            raise ValueError('三维生成存在未声明的约束调整或坐标变化')
    observations=constraint_observations(points,ids,rows)
    constraints_ok=all(r['satisfied'] for r in observations)
    positions=np.asarray(points)
    minimum=min((float(np.linalg.norm(positions[i]-positions[j]))
                for i in range(len(ids)) for j in range(i+1,len(ids))),default=None)
    center_observations=[];center_error=None
    if request.get('geometry_centers'):
        try:
            try:from .molecular_coordination import geometry_center_observations
            except ImportError:from molecular_coordination import geometry_center_observations
            center_observations=geometry_center_observations(request['geometry_centers'],original,final_expected)
        except ValueError as exc:center_error=str(exc)
    reasons=[]
    if not stereo_ok:reasons.append('defined_stereochemistry')
    if not constraints_ok:reasons.append('hard_constraints')
    if error is not None:reasons.append('refinement_error')
    if minimum is not None and minimum<.15:reasons.append('atomic_overlap')
    if refinement is not None and not refinement['eligible']:
        reasons.append('native_convergence' if refinement['cleanup_status']=='not_converged' else 'geometric_reference')
    if center_error is not None or any(not c['targets_satisfied'] for c in center_observations):
        reasons.append('declared_geometry')
    parents={}
    for i,atom in enumerate(expanded.GetAtoms()):
        if i>=len(source_ids):
            neighbors=list(atom.GetNeighbors())
            if (atom.GetSymbol()!='H' or atom.GetIsotope() or atom.GetFormalCharge() or atom.GetNumRadicalElectrons()
                    or len(neighbors)!=1 or neighbors[0].GetIdx()>=len(source_ids)):
                raise ValueError('三维生成新增了未声明的原子或氢连接')
            parents[ids[i]]=ids[neighbors[0].GetIdx()]
    complete=not reasons
    changed=(ids!=source_ids or points!=source_body['coordinates'])
    return dict(method='ETKDGv3',complete=complete,incomplete_reasons=reasons,physical_potential=False,optimized=False,
        coordinates_changed=changed,source_atom_ids=source_ids,added_hydrogen_atom_ids=ids[len(source_ids):],
        added_hydrogen_parent_ids=parents,
        added_qm_hydrogen_atom_ids=[i for i,p in parents.items() if p in request.get('protected_ids',[])],
        source_stereochemistry=known,source_stereochemistry_preserved=stereo_ok,
        newly_defined_stereocenter_atom_ids=[i for i in final['centers'] if i not in known['centers']],
        newly_defined_double_bond_atom_ids=[[ids[a],ids[b]] for a,b,label in final['double_bonds']
            if label!='STEREOANY' and (a,b) not in {(i,j) for i,j,_ in known['double_bonds']}],
        unassigned_stereochemistry=[row for row in final_expected['potential_stereochemistry']
                                  if row['specified'] in {'Unspecified','Unknown'}],
        constraint_observations=observations,constraints_satisfied=constraints_ok,
        refinement_invoked=bool(rows),refinement_error=error,refinement_review=refinement,
        minimum_pair_distance_angstrom=minimum,minimum_pair_tolerance_angstrom=.15,
        source_center_observations=center_observations,source_center_error=center_error)


def validate_generation_result(result, request, source_graph):
    """Strict reconstruction of an explicit generation candidate, not adoption."""
    try:
        try:from .molecular_geometry import _same_geometry_values
        except ImportError:from molecular_geometry import _same_geometry_values
        if request.get('operation')!='model_embed':raise ValueError('三维生成结果与提交任务不一致')
        expected=_generation_report(result,request,source_graph)
        if (not _same_geometry_values(result.get('geometry_generation'),expected)
                or not _same_geometry_values(result['coordinate_provenance'].get('generation_summary'),expected)
                or result.get('preparation_state')!=('embedded_not_optimized' if expected['complete'] else 'embedding_incomplete')):
            raise ValueError('三维生成完成标记、约束或来源记录与复算不一致')
        return expected
    except (KeyError,TypeError,IndexError,AttributeError,OverflowError,RecursionError) as exc:
        raise ValueError('三维生成结果的格式或来源记录不完整') from exc


def read_generation_result(path, record, request, source_graph):
    try:from .molecular_geometry import read_completed_molecule_result
    except ImportError:from molecular_geometry import read_completed_molecule_result
    result,identity=read_completed_molecule_result(path,record,kind='molecular_embed')
    validation=validate_generation_result(result,request,source_graph)
    validation.update(identity)
    return result,validation


def _generate_3d_candidate(request):
    """One explicit native conformer and a separately retained constraint stage."""
    from rdkit import rdBase
    from rdkit.Chem import AllChem,rdDistGeom
    source,mol,seed,steps,rows=_generation_input(request)
    policy = _generation_policy(request)
    params,parameters=_generation_parameters(seed, policy)
    print(json.dumps(dict(progress='3d_embedding_start',method='ETKDGv3',rdkit_version=rdBase.rdkitVersion,
        generation_policy=policy,parameters=parameters,embedding_invocations=1,native_attempt_count=None)),file=sys.stderr,flush=True)
    status=int(AllChem.EmbedMolecule(mol,params))
    failures=[int(v) for v in params.GetFailureCounts()]
    causes={name:int(value) for name,value in rdDistGeom.EmbedFailureCauses.names.items()}
    print(json.dumps(dict(progress='3d_embedding',method='ETKDGv3',rdkit_version=rdBase.rdkitVersion,
        generation_policy=policy,parameters=parameters,native_status=status,embedding_invocations=1,
        native_failure_counts=failures,native_failure_cause_indices=causes)),file=sys.stderr,flush=True)
    if status!=0:raise ValueError('三维构象生成失败，原结构未改变')
    reference=_generation_reference(mol,request);result=copy.deepcopy(reference)
    refinement_provenance=None;refinement_error=None;refinement_metadata=None;refinement_targets=None
    if rows:
        submitted=dict(operation='model_geometry_clean',molblock=reference['molblock'],
            atom_ids=reference['atom_ids'],coordinates=[[a[k] for k in ('x','y','z')] for a in reference['atoms']],
            layout2d=reference['layout2d'],geometry_centers=reference.get('geometry_centers',[]),
            internal_constraints=rows,max_steps=steps,coordinate_provenance=None,
            **_geometry_reference_options(request),**_expanded_hydrogen_options(request, reference))
        try:
            result=geometry_clean(submitted);refinement_provenance=result.get('coordinate_provenance')
            refinement_metadata=copy.deepcopy(result['geometry_cleanup'])
            refinement_targets=copy.deepcopy(result.get('geometry_targets'))
        except (ValueError,RuntimeError) as exc:refinement_error=str(exc)
    prior=copy.deepcopy(request.get('coordinate_provenance'))
    if isinstance(prior,dict) and prior.get('kind')=='3d_generation':prior=prior.get('geometry_source')
    result['coordinate_provenance']=dict(kind='3d_generation',schema_version=GENERATION_POLICY_SCHEMAS[policy],
        optimized=False,physical_potential=False,
        source_molecule=dict(molblock=request['molblock'],atom_ids=_ids(source),
            coordinates=source.GetConformer().GetPositions().tolist(),layout2d=request.get('layout2d'),
            geometry_centers=copy.deepcopy(request.get('geometry_centers',[])),internal_constraints=rows,
            protected_ids=request.get('protected_ids',[]),**_geometry_reference_options(request),
            **_hydrogen_inference_options(request, source.GetNumAtoms())),
        source_molblock_sha256=hashlib.sha256(request['molblock'].encode()).hexdigest(),geometry_source=prior,
        rdkit_version=rdBase.rdkitVersion,embedding_parameters=parameters,embedding_invocations=1,embedding_status=status,
        native_failure_counts=failures,native_failure_cause_indices=causes,native_attempt_count=None,
        embedding_reference=reference,refinement_provenance=refinement_provenance,refinement_error=refinement_error)
    result['coordinate_provenance'].update(refinement_metadata=refinement_metadata,refinement_targets=refinement_targets)
    if policy != GENERATION_POLICY_METRIC:
        result['coordinate_provenance']['generation_policy'] = policy
    result['internal_constraints']=rows;result['frozen_atom_ids']=[]
    result['stereo_bond_preferences']=copy.deepcopy(request.get('stereo_bond_preferences',[]))
    result['geometry_generation']=_generation_report(result,request)
    result['coordinate_provenance']['generation_summary']=copy.deepcopy(result['geometry_generation'])
    result['preparation_state']='embedded_not_optimized' if result['geometry_generation']['complete'] else 'embedding_incomplete'
    return result


def _forcefield(mol,choice,conf_id=-1):
    from rdkit.Chem import AllChem
    require_covalent_model(mol)
    if choice not in {'auto','MMFF94','MMFF94s','UFF'}:
        raise ValueError('未知力场')
    if choice in {'auto','MMFF94','MMFF94s'}:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            actual='MMFF94s' if choice=='MMFF94s' else 'MMFF94'
            prop=AllChem.MMFFGetMoleculeProperties(mol,mmffVariant=actual)
            ff=AllChem.MMFFGetMoleculeForceField(mol,prop,confId=conf_id,ignoreInterfragInteractions=False)
            if ff is None:
                raise ValueError('MMFF 初始化失败')
            return ff,actual
        if choice != 'auto':
            raise ValueError('当前分子缺少所选 MMFF 参数，请明确选择其他方法')
    if not AllChem.UFFHasAllMoleculeParams(mol):
        raise ValueError('当前分子缺少 UFF 参数')
    return AllChem.UFFGetMoleculeForceField(mol,confId=conf_id,ignoreInterfragInteractions=False),'UFF'


def _complete_native_hbond_roles(mol, parameters):
    """Recover only the native atom-zero role omission, before smoothing.

    A second native ordering exposes the same pair with both role bits
    initialized. No coordinates, radii, topology templates or weights change.
    Only the exact published VDW-to-H-bond branch pattern is accepted.
    """
    from rdkit import Chem, DistanceGeometry
    from rdkit.Chem import rdDistGeom
    import numpy as np

    ids = _ids(mol)
    raw_parameters = dict(parameters, doTriangleSmoothing=False)
    raw = rdDistGeom.GetMoleculeBoundsMatrix(Chem.Mol(mol), **raw_parameters)
    bounds = np.array(raw, copy=True)
    digest = lambda value: hashlib.sha256(np.asarray(value, dtype='<f8').tobytes(order='C')).hexdigest()
    review = dict(policy='rdkit-native-complete-hbond-roles-v1', raw_parameters=raw_parameters,
                  original_raw_sha256=digest(raw), auxiliary_queries=[], corrections=[],
                  triangle_smoothing_tolerance=0.)

    def acceptor(atom):
        return atom.GetAtomicNum() in (7, 8)

    def donor_hydrogen(atom):
        return atom.GetAtomicNum() == 1 and any(acceptor(n) for n in atom.GetNeighbors())

    def hydrogen_bond_roles(a, b):
        return (acceptor(a) and donor_hydrogen(b)) or (donor_hydrogen(a) and acceptor(b))

    atom0 = mol.GetAtomWithIdx(0)
    paths = Chem.GetDistanceMatrix(Chem.Mol(mol), force=True)
    remaining = {j for j in range(1, len(ids))
                 if paths[0, j] >= 4 and hydrogen_bond_roles(atom0, mol.GetAtomWithIdx(j))}
    table = Chem.GetPeriodicTable()
    for auxiliary in range(1, min(len(ids), 3)):
        batch = sorted(remaining - {auxiliary})
        if not batch:
            continue
        order = [auxiliary] + [i for i in range(len(ids)) if i != auxiliary]
        alternate = rdDistGeom.GetMoleculeBoundsMatrix(Chem.RenumberAtoms(mol, order), **raw_parameters)
        inverse = {original: current for current, original in enumerate(order)}
        review['auxiliary_queries'].append(dict(atom_order=order, raw_sha256=digest(alternate)))
        for j in batch:
            a, b = sorted((inverse[0], inverse[j]))
            lower, upper = float(raw[j, 0]), float(raw[0, j])
            expected_lower, expected_upper = float(alternate[b, a]), float(alternate[a, b])
            tolerance = 64*np.finfo(float).eps*max(1., lower, upper, expected_lower, expected_upper)
            if abs(upper - expected_upper) > tolerance:
                raise ValueError('原生氢键距离参考出现未核验差异，未自动修改')
            if abs(lower - expected_lower) <= tolerance:
                continue
            radius_sum = table.GetRvdw(atom0.GetAtomicNum()) + table.GetRvdw(mol.GetAtomWithIdx(j).GetAtomicNum())
            scale = .7 if paths[0, j] == 4 else (.7 + .5*(1. - .7)) if paths[0, j] == 5 else 1.
            if abs(lower - scale*radius_sum) > tolerance or abs(expected_lower - 1.8) > tolerance:
                raise ValueError('原生氢键距离参考出现未核验差异，未自动修改')
            bounds[j, 0] = expected_lower
            review['corrections'].append(dict(atom_ids=[ids[0], ids[j]],
                original_lower_angstrom=lower, corrected_lower_angstrom=expected_lower,
                upper_angstrom=upper, auxiliary_query=len(review['auxiliary_queries']) - 1))
        remaining.difference_update(batch)
    if remaining:
        raise ValueError('原生氢键距离参考缺少可核对的原子顺序')
    review['corrected_raw_sha256'] = digest(bounds)
    if not DistanceGeometry.DoTriangleSmoothing(bounds, tol=0.):
        raise ValueError('氢键角色修正后的距离参考未通过三角约束检查')
    return bounds, review


def _geometry_distance_targets(mol, request, *, _return_native_objective=False):
    """Query native covalent/ring-aware bounds without changing the source.

    This first target provider is deliberately separate from force-field
    selection. Its intervals describe a construction reference, not molecular
    parameters, stereochemical validity or a physical minimum. Declared centers
    supply explicit references; periodic images remain separately unsupported.
    """
    from rdkit import Chem, rdBase, DistanceGeometry
    from rdkit.Chem import rdDistGeom
    import numpy as np
    try:from .molecular_geometry import DistanceIntervalObjective, _declared_coordinate_reference, CONSTRUCTION_MINIMUM_DISTANCE_ANGSTROM
    except ImportError:from molecular_geometry import DistanceIntervalObjective, _declared_coordinate_reference, CONSTRUCTION_MINIMUM_DISTANCE_ANGSTROM
    if _has_periodic_metadata(request):
        raise ValueError('几何距离整理尚未核验晶胞或周期镜像，不能按孤立分子处理')
    policy = _geometry_reference_policy(request)
    parameters = dict(set15bounds=True, scaleVDW=False,
                      doTriangleSmoothing=policy == GEOMETRY_REFERENCE_NATIVE,
                      useMacrocycle14config=False, forceTransAmides=False)
    ids = _ids(mol)
    center_data = None
    if request.get('geometry_centers'):
        try:from .molecular_coordination import geometry_distance_references
        except ImportError:from molecular_coordination import geometry_distance_references
        graph = dict(atom_ids=ids, bonds=bond_records(mol), geometry_centers=request['geometry_centers'],
                     atoms=[dict(zip(('x','y','z'), p)) for p in mol.GetConformer().GetPositions()])
        center_data = geometry_distance_references(graph)
    center_ids = {c['center_id'] for c in center_data['centers']} if center_data else set()
    # Exclude only declared centers incident to directed links from the native
    # covalent query. Ordinary covalent centers stay in the query so that native
    # ring-angle references do not turn into generic open-chain angles.
    excluded = set()
    if center_data:
        for bond in mol.GetBonds():
            if str(bond.GetBondType()) == 'DATIVE':
                excluded.update({ids[bond.GetBeginAtomIdx()], ids[bond.GetEndAtomIdx()]} & center_ids)
            elif str(bond.GetBondType()) not in {'SINGLE','DOUBLE','TRIPLE','AROMATIC'}:
                raise ValueError('此距离整理尚未核验零阶或未知连接，未用普通共价参考替代')
    probe = Chem.RWMol(Chem.Mol(mol))
    for i in reversed(range(len(ids))):
        if ids[i] in excluded:probe.RemoveAtom(i)
    probe = probe.GetMol()
    require_covalent_model(probe)
    query_ids = _ids(probe)
    role_review = None
    if query_ids and policy != GEOMETRY_REFERENCE_NATIVE:
        native, role_review = _complete_native_hbond_roles(probe, parameters)
    else:
        native = rdDistGeom.GetMoleculeBoundsMatrix(probe, **parameters) if query_ids else np.zeros((0,0))
    if native.shape != (len(query_ids), len(query_ids)):
        raise ValueError('原生几何距离区间维度与源原子身份不一致')
    if query_ids:
        DistanceIntervalObjective(query_ids, [[i,j,float(native[j,i]),float(native[i,j])]
            for i in range(len(query_ids)) for j in range(i+1,len(query_ids))])
    bounds = np.zeros((len(ids),len(ids)))
    bounds[np.triu_indices(len(ids), 1)] = np.inf
    source_distances = Chem.GetDistanceMatrix(Chem.Mol(mol), force=True) if center_data else None
    remaining_index = {};remaining_distances = None
    if center_data:
        remaining = Chem.RWMol(Chem.Mol(mol))
        for i in reversed(range(len(ids))):
            if ids[i] in center_ids:remaining.RemoveAtom(i)
        remaining_ids = _ids(remaining)
        remaining_index = {identity:i for i,identity in enumerate(remaining_ids)}
        remaining_distances = Chem.GetDistanceMatrix(remaining.GetMol(), force=True) if remaining_ids else None
    index = {identity:i for i,identity in enumerate(ids)}
    native_pairs = set()
    for a in range(len(query_ids)):
        for b in range(a+1,len(query_ids)):
            i, j = sorted([index[query_ids[a]], index[query_ids[b]]])
            if ids[i] in center_ids or ids[j] in center_ids:continue
            lower, upper = float(native[b,a]), float(native[a,b])
            if center_data:
                old_path = source_distances[i,j]
                independent_path = remaining_distances[remaining_index[ids[i]],remaining_index[ids[j]]]
                if independent_path > old_path:
                    # These short native intervals assumed the removed/changed
                    # center geometry. Derive replacements from declared sites.
                    if old_path <= 4:continue
                    upper = np.inf
            bounds[j,i], bounds[i,j] = lower, upper
            native_pairs.add((i,j))
    explicit_pairs = {}
    roundoff_relative = 64*np.finfo(float).eps
    if center_data:
        for row in center_data['pair_references']:
            i,j = sorted(index[v] for v in row['atom_ids'])
            target = row['target_angstrom']
            if ((i,j) in explicit_pairs and not math.isclose(target, explicit_pairs[i,j], rel_tol=8e-15, abs_tol=8e-15)):
                raise ValueError('多个几何位点对同一原子对给出了互相冲突的距离，未平均或自动修改参考')
            target = explicit_pairs.setdefault((i,j), target)
            # Exact point seeds can violate a saturated triangle by a few ulps
            # even for a known catalog embedding. Enclose arithmetic roundoff;
            # nominal lengths and the independent B/A quality gates stay exact.
            roundoff = roundoff_relative*max(1.,target)
            lower, upper = target-roundoff, target+roundoff
            if upper < bounds[j,i] or lower > bounds[i,j]:
                raise ValueError('已声明位点距离与保留的共价连接或闭环参考冲突，未自动拉断或改变连接')
            bounds[j,i] = max(bounds[j,i],lower);bounds[i,j] = min(bounds[i,j],upper)
        if not DistanceGeometry.DoTriangleSmoothing(bounds, tol=0.):
            raise ValueError('已声明几何位点与保留的距离区间不相容，三角约束检查未通过')
    # RDKit stores lower endpoints below the diagonal and upper endpoints above
    # it. The explicit i<j map is portable and never uses display serial numbers.
    pairs = []
    missing = []
    for i in range(len(ids)):
        for j in range(i+1,len(ids)):
            lower = float(bounds[j,i]);upper = float(bounds[i,j]) if np.isfinite(bounds[i,j]) else 0.
            if lower == upper == 0:missing.append([ids[i],ids[j]])
            else:pairs.append([i,j,lower,upper])
    shape_terms = [dict(center_atom_id=c['center_id'],atom_ids=[s['occupant_id'] for s in c['slots']],
        lengths_angstrom=[s['length'] for s in c['slots']],
        directions=center_data['catalog_references'][c['geometry']]['directions'])
        for c in center_data['centers']] if center_data else []
    objective = DistanceIntervalObjective(ids, pairs, shape_terms=shape_terms)
    reference = dict(
        provider='declared_geometry_and_native_distance_bounds' if center_data else 'RDKit rdDistGeom.GetMoleculeBoundsMatrix',
        rdkit_version=rdBase.rdkitVersion,
        parameters=parameters, source_graph_fingerprint=_graph_key(mol),
        source_molblock_sha256=hashlib.sha256(request['molblock'].encode('utf-8')).hexdigest(),
        topology_scope='original_graph_with_declared_center_reference_projection' if center_data else 'complete_original_covalent_graph',
        coverage=dict(pair_count=len(pairs), native_seed_pairs=len(native_pairs), explicit_pairs=len(explicit_pairs),
            triangle_only_pairs=sum((r[0],r[1]) not in native_pairs and (r[0],r[1]) not in explicit_pairs for r in pairs),
            undefined_pairs=len(missing), first_undefined_pairs=missing[:32], complete=not missing,
            physical_parameter_or_stereo_validation=False),
        native_query_atom_ids=query_ids, native_excluded_center_ids=[i for i in ids if i in excluded],
        declared_geometry=center_data,
        triangle_smoothing_tolerance=0. if center_data or policy != GEOMETRY_REFERENCE_NATIVE else None,
        explicit_distance_roundoff_relative=float(roundoff_relative) if center_data else None,
        scaleVDW_ignored_by_native_API=True,
        stereo_protection='required_separately_from_distance_intervals',
        implicit_hydrogens_added=False, forcefield_constructed=False)
    reference.update(_geometry_reference_options(request))
    reference.update(_hydrogen_inference_options(request, len(ids)))
    if policy != GEOMETRY_REFERENCE_NATIVE:
        reference['native_hbond_roles'] = role_review
    native_objective=objective
    if policy == GEOMETRY_REFERENCE_DECLARED_INTERNAL:
        base_reference=copy.deepcopy(reference)
        base_reference['geometry_reference_policy']=GEOMETRY_REFERENCE_COMPLETE_ROLES
        base_payload=native_objective.to_payload(base_reference)
        constraints=normalize_constraints(request.get('internal_constraints',[]),ids)
        protected=sorted({tuple(sorted((ids[b.GetBeginAtomIdx()],ids[b.GetEndAtomIdx()])))
            for b in mol.GetBonds() if str(b.GetBondType()) in {'SINGLE','DOUBLE','TRIPLE','AROMATIC'}})
        fixed=sorted({tuple(sorted(row['atom_ids'])) for row in center_data['pair_references']}) if center_data else []
        try:
            objective,implications=_declared_coordinate_reference(ids,pairs,constraints,protected,
                fixed_pairs=fixed,shape_terms=shape_terms)
        except ValueError as exc:
            errors={
                'Negative squared-distance domain':'指定约束给出了不相容的距离范围',
                'Finite positive arms and a nonreflex angle required':'该角度参考需要明确的正距离和非反角范围',
                'A finite nonzero angle domain is not established':'现有距离参考不足以确定该角度范围',
                'Distance context has no triangle':'保留的距离参考不能组成所需三角形',
                'This candidate requires bounded finite source pairs':'该约束组合需要完整且有界的距离参考',
                'Protected pair is absent from the source reference':'参考中缺少需要保留的成键或位点原子对',
                'Declared endpoint lies below the construction separation floor':'指定目标会使原子间距低于构建底线',
                'Declared implications conflict with another declared or protected reference':'指定约束与其他约束、保留键长或已声明位点参考不相容',
                'Declared dependency cycle has no bounded source anchor':'该约束组合循环依赖，尚无可确定的距离参考'}
            raise ValueError(errors.get(str(exc),str(exc))) from exc
        original={(i,j):(lo,hi) for i,j,lo,hi in native_objective.pairs}
        changed=[dict(atom_ids=sorted((ids[i],ids[j])),default_interval_angstrom=list(original[i,j]),
                      declared_interval_angstrom=[lo,hi]) for i,j,lo,hi in objective.pairs
                 if (lo,hi)!=original[i,j]]
        changed.sort(key=lambda row:row['atom_ids'])
        endpoints={tuple(sorted((index[row['atom_ids'][0]],index[row['atom_ids'][-1]]))) for row in constraints}
        retained=native_pairs-endpoints;declared_pairs=set(explicit_pairs)|endpoints
        reference['provider']='declared_internal_and_native_distance_bounds'
        reference['topology_scope']='original_graph_with_declared_internal_coordinate_reference'
        reference['coverage'].update(native_seed_pairs=len(retained),explicit_pairs=len(declared_pairs),
            triangle_only_pairs=sum((i,j) not in retained and (i,j) not in declared_pairs for i,j,_,_ in objective.pairs))
        reference['declared_internal_coordinates']=dict(base_reference_policy=GEOMETRY_REFERENCE_COMPLETE_ROLES,
            base_pairs_sha256=base_payload['pairs_sha256'],base_content_sha256=base_payload['content_sha256'],
            constraints=constraints,covalent_protected_pair_ids=[list(p) for p in protected],
            declared_fixed_pair_ids=[list(p) for p in fixed],implications=implications,changed_pairs=changed,
            minimum_pair_distance_angstrom=CONSTRUCTION_MINIMUM_DISTANCE_ANGSTROM,
            triangle_smoothing_scope='base_native_and_declared_centers_before_internal_implications',
            compiled_reference_triangle_smoothing=False,actual_coordinate_witness_required=True)
    payload=objective.to_payload(reference)
    return (payload,native_objective) if _return_native_objective else payload


def geometry_clean(request):
    """Return a geometry-only candidate in the existing model worker contract."""
    try:
        from .molecular_geometry import DistanceIntervalObjective, _construction_separation
        from .molecular_constraints import minimize_equalities
    except ImportError:
        from molecular_geometry import DistanceIntervalObjective, _construction_separation
        from molecular_constraints import minimize_equalities
    mol = _molecule(request)
    ids = _ids(mol)
    scope = optimization_scope(ids, request.get('frozen_ids', []), request.get('movable_atom_ids'))
    constraints = normalize_constraints(request.get('internal_constraints', []), ids)
    steps = request.get('max_steps', 500)
    if type(steps) is not int or not 1 <= steps <= 5000:
        raise ValueError('整理步数须为 1–5000')
    before = mol.GetConformer().GetPositions().tolist()
    graph_before, stereo_before = _graph_key(mol), _stereo_key(mol)
    declared_internal=_geometry_reference_policy(request)==GEOMETRY_REFERENCE_DECLARED_INTERNAL
    native_objective=None
    if declared_internal:
        targets,native_objective=_geometry_distance_targets(mol,request,_return_native_objective=True)
    else:targets = _geometry_distance_targets(mol, request)
    objective = DistanceIntervalObjective.from_payload(targets)
    initial_cost, _ = objective.value_gradient(before)
    initial_observations = objective.observations(before, scope['fixed_atom_ids'])
    original_constraints = constraint_observations(before, ids, constraints)
    native = None
    positions = before
    center_data = targets['reference']['declared_geometry']
    initially_satisfied = initial_observations['targets_satisfied']
    if center_data:initially_satisfied &= all(row['targets_satisfied'] for row in center_data['source_center_observations'])
    if objective.pairs and (not initially_satisfied or any(not row['satisfied'] for row in original_constraints)):
        positions, native = minimize_equalities(objective, before, ids, constraints,
            scope['fixed_atom_ids'], steps, energy_unit='dimensionless', gradient_tolerance=1e-6,
            solver_ftol=1e-12, method='SLSQP' if constraints else 'L-BFGS-B')
    final_cost, _ = objective.value_gradient(positions)
    observations = objective.observations(positions, scope['fixed_atom_ids'])
    final_constraints = constraint_observations(positions, ids, constraints)
    fixed_indices = [ids.index(i) for i in scope['fixed_atom_ids']]
    fixed_preserved = all(positions[i] == before[i] for i in fixed_indices)
    for i, point in enumerate(positions):mol.GetConformer().SetAtomPosition(i, point)
    graph_preserved = _graph_key(mol) == graph_before
    stereo_after = _stereo_key(mol)
    stereo_preserved = stereo_after == stereo_before
    centers = [];center_observations = [];center_error = None
    if center_data:
        try:from .molecular_coordination import geometry_center_observations,effective_frame,normalize_centers
        except ImportError:from molecular_coordination import geometry_center_observations,effective_frame,normalize_centers
        source_graph = dict(atom_ids=ids,bonds=bond_records(mol),
            atoms=[dict(zip(('x','y','z'),p)) for p in before])
        candidate_graph = dict(atom_ids=ids,bonds=bond_records(mol),
            atoms=[dict(zip(('x','y','z'),p)) for p in positions])
        centers = copy.deepcopy(center_data['centers'])
        try:
            center_observations = geometry_center_observations(centers,source_graph,candidate_graph)
            if positions != before:
                for center in centers:center['frame'] = effective_frame(center,candidate_graph).tolist()
            centers = normalize_centers(centers,candidate_graph)
        except ValueError as exc:
            # Retain the actual native result and failed candidate for review;
            # the owner must reject this integrity failure before adoption.
            center_error = str(exc)
    changed = positions != before
    separation=_construction_separation(positions) if declared_internal else None
    integrity = (fixed_preserved and graph_preserved and stereo_preserved and center_error is None
                 and (separation is None or separation['satisfied']))
    complete = bool(objective.pairs and observations['targets_satisfied']
                    and targets['reference']['coverage']['complete'] and integrity
                    and all(row['targets_satisfied'] for row in center_observations)
                    and all(row['satisfied'] for row in final_constraints)
                    and (native is None or native['converged']))
    status = ('invalid_geometry' if not integrity else 'partial_reference' if not targets['reference']['coverage']['complete']
              else 'no_targets' if not objective.pairs else 'already_satisfied' if native is None and complete
              else 'complete' if complete else 'not_converged' if native is not None and not native['converged'] else 'partial_targets')
    # Keep one portable target, in provenance. The result summary refers to its
    # digest rather than duplicating every native pair in each nested record.
    metadata = dict(method='distance_intervals_and_declared_shapes' if objective.shape_terms else 'distance_intervals', physical_potential=False, optimized=False,
        status=status, complete=complete, coordinates_changed=changed, no_change=not changed,
        cost_before=initial_cost, cost_after=final_cost, cost_unit='dimensionless',
        gradient_unit='1/angstrom', optimization_scope=scope, interaction_scope='complete_molecule',
        reference_pairs_sha256=targets['pairs_sha256'],reference_content_sha256=targets['content_sha256'], initial_observations=initial_observations,
        observations=observations, constraint_observations=final_constraints,
        constraints_satisfied=all(row['satisfied'] for row in final_constraints),
        numerically_converged=native['converged'] if native else None,
        solver_invoked=native is not None, native_result=native,
        iteration_budget=steps, stereochemistry_preserved=stereo_preserved,graph_preserved=graph_preserved,
        source_stereochemistry=stereo_before,result_stereochemistry=stereo_after,
        fixed_coordinates_preserved=fixed_preserved,center_integrity_error=center_error,
        reference_coverage=copy.deepcopy(targets['reference']['coverage']),center_observations=center_observations)
    if declared_internal:
        metadata['default_reference_observations']=dict(
            before=native_objective.observations(before,scope['fixed_atom_ids']),
            after=native_objective.observations(positions,scope['fixed_atom_ids']))
        metadata['construction_separation']=separation
    prior = copy.deepcopy(request.get('coordinate_provenance'))
    if not changed:
        provenance = prior
    else:
        if isinstance(prior, dict) and prior.get('kind') == 'geometry_cleanup':prior = prior.get('geometry_source')
        provenance = dict(kind='geometry_cleanup', optimized=False, physical_potential=False,
            method=metadata['method'],
            optimization_scope=copy.deepcopy(scope), source_coordinates_angstrom=before,
            cost_before=initial_cost, cost_after=final_cost, cost_unit='dimensionless',
            geometry_targets=targets, geometry_source=prior)
        if declared_internal:
            provenance['default_reference_observations']=copy.deepcopy(metadata['default_reference_observations'])
            provenance['construction_separation']=copy.deepcopy(separation)
    result = describe(mol, geometry_cleanup=metadata, coordinate_provenance=provenance,
        internal_constraints=constraints, frozen_atom_ids=scope['permanent_frozen_atom_ids'],
        preparation_state=('geometry_cleaned' if complete and changed else request.get('preparation_state')
                           or 'existing_geometry') if complete else 'geometry_cleanup_incomplete')
    # Even a no-change/failed candidate retains its exact reference in the raw
    # job result; publishing an unchanged document must not replace provenance.
    if not changed:result['geometry_targets'] = targets
    if center_data:result['geometry_centers'] = centers
    if request.get('layout2d') is not None:result['layout2d'] = request['layout2d']
    return result


def geometry_edit(request):
    if _has_periodic_metadata(request):
        raise ValueError('当前分子含晶胞或周期镜像信息，此建模操作尚未支持，未改变结构')
    if 'structure_transform' in request:
        if any(key in request for key in ('geometry_edit','rigid_transform','atom_displacement','coordinate_updates')):
            raise ValueError('结构裁切或重排不能与坐标编辑同时指定')
        try:from .molecular_fragments import reorder_structure,crop_structure
        except ImportError:from molecular_fragments import reorder_structure,crop_structure
        edit=request['structure_transform']
        if isinstance(edit,dict)and edit.get('mode')=='crop':return crop_structure(request)
        return reorder_structure(request)
    mol=_molecule(request);ids=_ids(mol);before=_stereo_key(mol)
    positions=[list(mol.GetConformer().GetAtomPosition(i)) for i in range(len(ids))]
    bonds=bond_records(mol)
    constraints=normalize_constraints(request.get('internal_constraints',[]),ids)
    if sum(key in request for key in ('geometry_edit','rigid_transform','atom_displacement','coordinate_updates'))>1:
        raise ValueError('单侧分支、刚体变换、原子位移和坐标输入不能同时指定')
    if 'rigid_transform' in request:
        candidate,details=rigid_edit(positions,ids,bonds,request['rigid_transform'],
            request.get('frozen_ids',[]),[a.GetSymbol() for a in mol.GetAtoms()],
            masses=_atomic_mass_values(mol))
    elif 'atom_displacement' in request:
        candidate,details=displace_atom(positions,ids,request['atom_displacement'],request.get('frozen_ids',[]))
    elif 'coordinate_updates' in request:
        try:from .molecular_geometry import coordinate_update
        except ImportError:from molecular_geometry import coordinate_update
        candidate,details=coordinate_update(positions,ids,request['coordinate_updates'],request.get('frozen_ids',[]))
    else:
        candidate,details=branch_edit(positions,ids,bonds,request.get('geometry_edit',{}),request.get('frozen_ids',[]))
    improper = details['kind']=='improper'
    source_probe = None
    if improper:
        from rdkit import Chem
        try:from .molecular_stereo import _assign
        except ImportError:from molecular_stereo import _assign
        source_probe = Chem.Mol(mol)
        protected = request.get('protected_ids',[])
        if (not isinstance(protected,list)
                or any(not isinstance(identity,str) or identity not in ids for identity in protected)
                or len(set(protected))!=len(protected)):
            raise ValueError('反射源结构的 QM 原子身份无效或重复')
        details.update(source_protected_atom_ids=list(protected),
                       source_frozen_atom_ids=list(request.get('frozen_ids',[])))
        details['source_conformer_is_3d'] = source_probe.GetConformer().Is3D()
        source_probe.GetConformer().Set3D(True)
        encoded = dict(request, atom_ids=ids);encoded.pop('coordinates',None)
        declared_atoms, declared_bonds = _assign(_molecule(encoded))
        measured_atoms, measured_bonds = _assign(Chem.Mol(source_probe))
        if (any(measured_atoms.get(i)!=label for i,label in declared_atoms.items())
                or any(measured_bonds.get(pair)!=label for pair,label in declared_bonds.items())):
            raise ValueError('源结构的已知立体构型与当前三维坐标不一致，请先生成或修复三维结构')
        before = _stereo_key(source_probe)
    observations=constraint_observations(candidate,ids,constraints)
    if any(not row['satisfied'] for row in observations):
        raise ValueError('几何操作不满足已有内坐标约束，未采用结果')
    for i,point in enumerate(candidate):mol.GetConformer().SetAtomPosition(i,point)
    if improper:mol.GetConformer().Set3D(True)
    after_stereo = _stereo_key(mol)
    if before!=after_stereo and (not improper or request.get('require_same_stereo')):
        raise ValueError('此几何操作改变了已定义的立体构型，未采用结果')
    if improper:
        try:from .molecular_stereo import improper_stereo_observations
        except ImportError:from molecular_stereo import improper_stereo_observations
        details['stereochemistry'] = improper_stereo_observations(source_probe,mol,ids,before,after_stereo)
        details['whole_molecule_transform'] = set(details['selected_atom_ids'])==set(ids)
    result=describe(mol,geometry_edit=details,preparation_state='geometry_edited')
    details['constraint_observations']=observations
    details['coordinates_changed']=candidate!=positions
    if 'geometry_centers' in request:
        try:from .molecular_coordination import normalize_centers,effective_frame,reflect_geometry_center,geometry_center_observations
        except ImportError:from molecular_coordination import normalize_centers,effective_frame,reflect_geometry_center,geometry_center_observations
        original=dict(atom_ids=ids,bonds=bonds,atoms=[dict(zip(('x','y','z'),point)) for point in positions])
        centers=normalize_centers(request['geometry_centers'],original)
        if improper:geometry_center_observations(centers,original)
        changed=set(details['moved_atom_ids']);reoriented=[]
        reassigned=[];reflections=[]
        import numpy as np
        for center in centers:
            local={center['center_id']}|{s['occupant_id'] for s in center['slots'] if s['occupant_id'] is not None}
            frame=np.array(center['frame'])
            if 'rigid_transform' in request:
                selected=set(details['selected_atom_ids'])
                if not local&selected:continue
                rotation=np.array(details['orthogonal_matrix'] if improper else details['rotation'])
                origin=np.array(details['origin']);offset=np.array(details['translation'])
                covariance=all(identity in selected or np.linalg.norm(
                    origin+rotation@(np.array(positions[ids.index(identity)])-origin)+offset
                    -np.array(positions[ids.index(identity)]))<=1e-10 for identity in local)
                if improper:
                    if not covariance:
                        if not local&changed and center['center_id'] not in selected:continue
                        raise ValueError('局部反射不能完整保持当前几何位点定义，请选择整个中心及其配体，或先明确调整位点定义')
                    reflected,proof=reflect_geometry_center(center,rotation)
                    if reflected['slots']!=center['slots']:reassigned.append(center['center_id'])
                    reflections.append(dict(center_id=center['center_id'],frame_before=center['frame'],
                        frame_after=reflected['frame'],**proof))
                    center['slots']=reflected['slots'];updated=np.array(reflected['frame'])
                else:updated=rotation@frame if covariance else effective_frame(center,result)
            elif local&changed:
                updated=effective_frame(center,result)
            else:continue
            if np.max(np.abs(updated-frame))>1e-12:
                center['frame']=updated.tolist();reoriented.append(center['center_id'])
        result['geometry_centers']=normalize_centers(centers,result)
        details['reoriented_center_ids']=reoriented
        if improper:
            geometry_center_observations(result['geometry_centers'],result)
            details.update(reassigned_center_ids=reassigned,geometry_center_reflections=reflections)
    details['no_change']=(not details['coordinates_changed'] and not details.get('reoriented_center_ids')
                          and not details.get('reassigned_center_ids'))
    prior=copy.deepcopy(request.get('coordinate_provenance'))
    if details['no_change']:
        result['coordinate_provenance']=prior
        result['preparation_state']=request.get('preparation_state') or 'existing_geometry'
    else:
        if isinstance(prior,dict) and prior.get('kind') in {'rigid_transform','improper_transform','branch_geometry_edit','atom_displacement','coordinate_update'}:
            prior=prior.get('geometry_source')
        result['coordinate_provenance']=dict(kind={'rigid':'rigid_transform','improper':'improper_transform','atom_displacement':'atom_displacement',
            'coordinate_update':'coordinate_update'}.get(details['kind'],'branch_geometry_edit'),
            optimized=False,geometry_source=prior,last_change=copy.deepcopy(details))
    result['internal_constraints']=constraints
    if improper:
        result['frozen_atom_ids']=list(request.get('frozen_ids',[]))
        for identity,atom in zip(ids,result['atoms']):atom['qm']=identity in protected
        if 'atom_metadata' in request:apply_atom_metadata(result,request['atom_metadata'])
    if request.get('layout2d') is not None:result['layout2d']=request['layout2d']
    return result


def optimize(request):
    try:from .molecular_coordination import require_complete
    except ImportError:from molecular_coordination import require_complete
    require_complete(request)
    mol=_molecule(request)
    if any(a.GetNumImplicitHs()+a.GetNumExplicitHs() for a in mol.GetAtoms()):
        raise ValueError('分子仍有未显式表示的氢，请先执行“生成三维并补氢”')
    ids=_ids(mol)
    scope=optimization_scope(ids,request.get('frozen_ids',[]),request.get('movable_atom_ids'))
    frozen=scope['permanent_frozen_atom_ids'];fixed=scope['fixed_atom_ids']
    before=[list(mol.GetConformer().GetAtomPosition(i)) for i in range(len(ids))]
    graph_before=_graph_key(mol)
    stereo_before=_stereo_key(mol)
    ff,method=_forcefield(mol,request.get('method','auto'))
    for identity in fixed:
        ff.AddFixedPoint(ids.index(identity))
    ff.Initialize();energy_before=ff.CalcEnergy()
    steps=request.get('max_steps',500)
    if type(steps) is not int or not 1<=steps<=5000:
        raise ValueError('优化步数须为 1–5000')
    constraints=normalize_constraints(request.get('internal_constraints',[]),ids)
    constrained={}
    if constraints:
        try:from .molecular_constraints import minimize_equalities
        except ImportError:from molecular_constraints import minimize_equalities
        positions,constrained=minimize_equalities(ff,before,ids,constraints,fixed,steps)
        for i,point in enumerate(positions):mol.GetConformer().SetAtomPosition(i,point)
        status=0 if constrained['converged'] else 1
        attempted=constrained['iterations']
    else:
        status=1;attempted=0
        while status and attempted<steps:
            count=min(50,steps-attempted)
            status=ff.Minimize(maxIts=count,forceTol=1e-4,energyTol=1e-6)
            attempted+=count
            print(json.dumps({'progress':'forcefield','iteration_budget_used':attempted,'energy_kcal_mol':ff.CalcEnergy()}),file=sys.stderr,flush=True)
    energy_after=ff.CalcEnergy()
    if not all(math.isfinite(v) for v in (energy_before,energy_after,*ff.CalcGrad())):
        raise ValueError('优化输出包含非有限数值')
    for identity in fixed:
        index=ids.index(identity)
        if list(mol.GetConformer().GetAtomPosition(index))!=before[index]:
            raise ValueError('整理范围外或永久冻结的原子发生位移，结果已拒绝')
    if _graph_key(mol)!=graph_before:
        raise ValueError('优化改变了化学连接，结果已拒绝')
    if _stereo_key(mol)!=stereo_before:
        raise ValueError('优化改变了原有立体中心的构型，结果已拒绝，请检查起始几何')
    metadata=dict(method=method,energy_before=energy_before,energy_after=energy_after,energy_unit='kcal/mol',
        converged=status==0,iteration_budget_used=attempted,frozen_atom_ids=frozen,
        optimization_scope=scope,interaction_scope='complete_molecule',
        max_gradient_component=max(abs(v) for i,v in enumerate(ff.CalcGrad()) if ids[i//3] not in fixed),
        gradient_scope='movable Cartesian components',stereochemistry_preserved=True,
        internal_constraints=constraints)
    metadata.update(constrained)
    prior=copy.deepcopy(request.get('coordinate_provenance'))
    if isinstance(prior,dict) and prior.get('kind')=='forcefield_optimization':prior=prior.get('geometry_source')
    provenance=dict(kind='forcefield_optimization',optimized=status==0,method=method,
        optimization_scope=copy.deepcopy(scope),interaction_scope='complete_molecule',
        source_coordinates_angstrom=before,energy_unit='kcal/mol',
        energy_before=energy_before,energy_after=energy_after,geometry_source=prior)
    return describe(mol,optimization_method=method,optimization_returncode=status,optimization=metadata,
        coordinate_provenance=provenance,
        internal_constraints=constraints,frozen_atom_ids=frozen,
        preparation_state='forcefield_converged' if status==0 else 'constraint_not_converged' if constraints else 'iteration_limit')


def conformers(request):
    try:from .molecular_coordination import require_complete
    except ImportError:from molecular_coordination import require_complete
    require_complete(request)
    from rdkit import Chem
    from rdkit.Chem import AllChem,rdMolAlign
    mol=_molecule(request)
    require_covalent_model(mol)
    if request.get('frozen_ids'):
        raise ValueError('当前构象生成入口不接受冻结原子；请解除冻结或使用单构象约束优化')
    if request.get('internal_constraints'):
        raise ValueError('当前随机构象搜索不接受内坐标约束；请使用当前分子的约束优化，或明确删除约束后搜索')
    mol=Chem.AddHs(mol);ids=_ids(mol)
    count=request.get('count',20)
    if type(count) is not int or not 1<=count<=100:
        raise ValueError('构象数量须为 1–100')
    params=AllChem.ETKDGv3();params.randomSeed=int(request.get('seed',20261104));params.enforceChirality=True
    params.pruneRmsThresh=.25;params.numThreads=1
    cids=list(AllChem.EmbedMultipleConfs(mol,numConfs=count,params=params))
    if not cids:
        raise ValueError('没有生成有效构象')
    steps=request.get('max_steps',500)
    if type(steps) is not int or not 1<=steps<=5000:raise ValueError('构象优化步数须为 1–5000')
    frames=[];expected_stereo=None
    for ordinal,cid in enumerate(cids):
        current=Chem.Mol(mol);current.RemoveAllConformers();current.AddConformer(Chem.Conformer(mol.GetConformer(cid)),assignId=True)
        before_stereo=_stereo_key(current)
        if expected_stereo is None:expected_stereo=before_stereo
        if before_stereo!=expected_stereo:raise ValueError('候选构象的立体构型不一致，未混合比较')
        ff,method=_forcefield(mol,request.get('method','auto'),cid)
        ff.Initialize();before=ff.CalcEnergy();status=ff.Minimize(maxIts=steps);energy=ff.CalcEnergy()
        if not math.isfinite(energy):
            raise ValueError('构象能量非有限')
        candidate=Chem.Mol(mol);coords=Chem.Conformer(mol.GetConformer(cid));candidate.RemoveAllConformers();candidate.AddConformer(coords,assignId=True)
        if _stereo_key(candidate)!=before_stereo:raise ValueError('优化改变了候选构象的立体构型，未混合比较')
        frame=describe(candidate,optimization_method=method,optimization_returncode=status,
            optimization=dict(method=method,energy_before=before,energy_after=energy,energy_unit='kcal/mol',converged=status==0))
        frames.append(dict(id=ordinal+1,energy=energy,unit='kcal/mol',method=method,converged=status==0,result=frame))
        print(json.dumps({'progress':'conformer','done':ordinal+1,'total':len(cids),'energy_kcal_mol':energy}),file=sys.stderr,flush=True)
    frames=rank_conformers(frames)
    # Pruning before minimization is insufficient: different seeds may relax
    # into the same minimum. Compare copies so alignment cannot move results.
    representatives=[];retained=[]
    for frame in frames:
        probe=Chem.RemoveHs(Chem.MolFromMolBlock(frame['result']['molblock'],removeHs=False))
        if not probe.GetNumAtoms():probe=Chem.MolFromMolBlock(frame['result']['molblock'],removeHs=False)
        duplicate=any(frame['converged']==other['converged'] and rdMolAlign.GetBestRMS(Chem.Mol(probe),reference,maxMatches=1000)<.35 for reference,other in representatives)
        if not duplicate:representatives.append((probe,frame));retained.append(frame)
    optimized_count=len(frames);frames=retained
    frames=rank_conformers(frames)
    return dict(schema_version=1,operation='conformers',requested=count,optimized_candidates=optimized_count,generated=len(frames),frames=frames,
        atom_ids=ids,seed=params.randomSeed,embedding='ETKDGv3',prune_rms_threshold_angstrom=.25,
        post_optimization_heavy_atom_rms_threshold_angstrom=.35,symmetry_match_limit=1000,
        comparison_scope='Same molecular graph and selected molecular force field; not quantum energies or experimental populations')


def rank_conformers(frames):
    """Only comparable converged minima can define relative energies."""
    frames=list(frames)
    methods={f['method'] for f in frames}
    if len(methods)>1:raise ValueError('不同力场的绝对能量不可直接混合排序或计算相对能量')
    if any(not math.isfinite(f['energy']) for f in frames):raise ValueError('构象能量非有限')
    frames.sort(key=lambda f:(not f['converged'],f['energy']))
    converged=[f for f in frames if f['converged']]
    reference=converged[0] if converged else None
    for frame in frames:
        frame['relative_energy']=frame['energy']-reference['energy'] if reference and frame['converged'] else None
        frame['relative_energy_reference_id']=reference['id'] if reference and frame['converged'] else None
        frame['comparison_eligible']=bool(reference and frame['converged'])
    return frames


def _execute_model(request):
    operation=request.get('operation')
    if operation=='model_stereo':
        try:from .molecular_stereo import execute as stereo_execute
        except ImportError:from molecular_stereo import execute as stereo_execute
        return stereo_execute(request)
    if operation=='model_draw':
        try:from .molecular_drawing import execute as draw
        except ImportError:from molecular_drawing import execute as draw
        return draw(request)
    if operation=='model_edit':return edit(request)
    if operation=='model_geometry':return geometry_edit(request)
    if operation=='model_geometry_clean':return geometry_clean(request)
    if operation=='model_embed':return embed(request)
    if operation=='model_optimize':return optimize(request)
    if operation=='model_conformers':return conformers(request)
    if operation=='model_info':
        result=describe(_molecule(request))
        if 'atom_metadata' in request:apply_atom_metadata(result,request['atom_metadata'])
        if 'fragment_transfer' in request:
            try:from .molecular_fragments import validate_transfer_metadata
            except ImportError:from molecular_fragments import validate_transfer_metadata
            result['fragment_transfer']=validate_transfer_metadata(request['fragment_transfer'],result['atom_ids'])
        if 'stereo_bond_preferences' in request:
            try:from .molecular_stereo import validate_preferences
            except ImportError:from molecular_stereo import validate_preferences
            result['stereo_bond_preferences']=validate_preferences(request['stereo_bond_preferences'],result['atom_ids'],result['bonds'])
        result['internal_constraints']=normalize_constraints(request.get('internal_constraints',[]),result['atom_ids'])
        layout=request.get('layout2d')
        if layout is not None:
            if len(layout)!=len(result['atoms']) or any(len(p)!=2 for p in layout):raise ValueError('二维坐标不完整')
            result['layout2d']=[[_finite(v) for v in p] for p in layout]
        return result
    raise ValueError('未知分子工作台操作')


def execute(request):
    if request.get('operation')=='model_document':
        try:from .molecular_fragments import read_document
        except ImportError:from molecular_fragments import read_document
        if set(request)!={'operation','document'}:raise ValueError('裁切工作档案读取请求含未支持字段')
        return read_document(request['document'])
    if request.get('operation')=='model_generation_validate':
        candidate,validation=read_generation_result(request['result_path'],request['record'],
            request['submitted_request'],request['source_graph'])
        return dict(candidate=candidate,validation=validation)
    if request.get('operation')=='model_geometry_validate':
        try:from .molecular_geometry import read_geometry_cleanup_result
        except ImportError:from molecular_geometry import read_geometry_cleanup_result
        candidate,validation = read_geometry_cleanup_result(request['result_path'],request['record'],
            request['submitted_request'],request['source_graph'])
        return dict(candidate=candidate,validation=validation)
    if request.get('operation')=='model_fragment':
        try:from .molecular_fragments import execute as transfer
        except ImportError:from molecular_fragments import execute as transfer
        return transfer(request)
    if request.get('operation')=='model_coordination':
        try:from .molecular_coordination import execute as construct
        except ImportError:from molecular_coordination import execute as construct
        return construct(request)
    result=_execute_model(request)
    if 'geometry_centers' in request:
        try:from .molecular_coordination import normalize_centers
        except ImportError:from molecular_coordination import normalize_centers
        centers=(result['geometry_centers'] if request.get('operation') in {'model_geometry','model_geometry_clean','model_embed'} and 'geometry_centers' in result
                 else request['geometry_centers'])
        result['geometry_centers']=normalize_centers(centers,result,
            prune=request.get('operation')!='model_info')
    return result
