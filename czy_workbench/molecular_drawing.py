"""Atomic graph edits for mouse-based drawing. No GUI or file writes."""
from __future__ import annotations
import math
try:from .molecular_backend import _molecule,_ids,_id,_finite,describe
except ImportError:from molecular_backend import _molecule,_ids,_id,_finite,describe
try:from .research import ELEMENTS
except ImportError:from research import ELEMENTS
try:from .molecular_bonds import sanitize_connections
except ImportError:from molecular_bonds import sanitize_connections


# The ordered atoms are also the selectable template ports in the interface.
# Each entry is one cycle; an H on an aromatic N is explicit in the graph.
RING_TEMPLATES = {
    'benzene': dict(label='苯环', elements='CCCCCC', aromatic=True),
    'cyclopentadiene': dict(label='1,3-环戊二烯', elements='CCCCC', orders=[2, 1, 2, 1, 1]),
    'cyclohexane': dict(label='环己烷', elements='CCCCCC'),
    'cyclopentane': dict(label='环戊烷', elements='CCCCC'),
    'cyclopropane': dict(label='环丙烷', elements='CCC'),
    'cyclobutane': dict(label='环丁烷', elements='CCCC'),
    'cycloheptane': dict(label='环庚烷', elements='CCCCCCC'),
    'cyclooctane': dict(label='环辛烷', elements='CCCCCCCC'),
    'pyridine': dict(label='吡啶', elements='CCCNCC', aromatic=True),
    'pyrimidine': dict(label='嘧啶', elements='CNCNCC', aromatic=True),
    'pyrazine': dict(label='吡嗪', elements='CNCCNC', aromatic=True),
    'pyridazine': dict(label='哒嗪', elements='CCCNNC', aromatic=True),
    'pyrrole': dict(label='吡咯', elements='CCCNC', aromatic=True, hydrogen=3),
    'furan': dict(label='呋喃', elements='CCCOC', aromatic=True),
    'thiophene': dict(label='噻吩', elements='CCCSC', aromatic=True),
    'imidazole': dict(label='咪唑', elements='CNCNC', aromatic=True, hydrogen=3),
    'pyrazole': dict(label='吡唑', elements='CCCNN', aromatic=True, hydrogen=3),
    'oxazole': dict(label='噁唑', elements='CNCOC', aromatic=True),
    'thiazole': dict(label='噻唑', elements='CNCSC', aromatic=True),
    'piperidine': dict(label='哌啶', elements='CCCNCC'),
    'pyrrolidine': dict(label='吡咯烷', elements='CCCNC'),
    'tetrahydrofuran': dict(label='四氢呋喃', elements='CCCOC'),
    'tetrahydropyran': dict(label='四氢吡喃', elements='CCCOCC'),
    'morpholine': dict(label='吗啉', elements='CCNCCO'),
    'piperazine': dict(label='哌嗪', elements='CCNCCN'),
}


def _ring_template(name):
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    if name not in RING_TEMPLATES:
        raise ValueError('请选择环模板')
    spec = RING_TEMPLATES[name]
    ring = Chem.RWMol()
    aromatic = spec.get('aromatic', False)
    for index, element in enumerate(spec['elements']):
        atom = Chem.Atom(element)
        atom.SetIsAromatic(aromatic)
        if spec.get('hydrogen') == index:
            atom.SetNumExplicitHs(1)
        ring.AddAtom(atom)
    orders = spec.get('orders', [1] * ring.GetNumAtoms())
    if (len(orders) != ring.GetNumAtoms()
            or any(type(order) is not int or order not in {1, 2, 3} for order in orders)
            or aromatic and 'orders' in spec):
        raise ValueError('环模板的键级定义无效')
    types = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
    for index in range(ring.GetNumAtoms()):
        ring.AddBond(index, (index + 1) % ring.GetNumAtoms(),
                     Chem.BondType.AROMATIC if aromatic else types[orders[index]])
    mol = ring.GetMol()
    Chem.SanitizeMol(mol)
    rdDepictor.Compute2DCoords(mol)
    return mol


def _unit(vector):
    import numpy as np
    length = float(np.linalg.norm(vector))
    if length < 1e-8:
        raise ValueError('接入位置的坐标重合，无法确定环的方向；请先调整绘图或生成三维')
    return np.asarray(vector, dtype=float) / length


def _perpendicular(axis):
    import numpy as np
    basis = np.eye(3)[int(np.argmin(np.abs(axis)))]
    return _unit(np.cross(axis, basis))


def _ring_layout(relative, positions, shared, origin, direction=None):
    """Choose a clear depiction; this never transforms existing coordinates."""
    import numpy as np
    centroid = relative.mean(axis=0)
    angle = math.atan2(centroid[1], centroid[0])
    if direction is not None:
        angles = [math.atan2(direction[1], direction[0])]
    else:
        angles = [step * math.pi / 12 for step in range(24)]
    existing = [p for identity, p in positions.items() if identity not in shared]
    candidates = []
    for orientation in angles:
        cs, sn = math.cos(orientation-angle), math.sin(orientation-angle)
        rotation = np.array([[cs, -sn], [sn, cs]])
        axis = np.array([math.cos(orientation), math.sin(orientation)])
        offset = origin + (1.5 * axis if not shared else 0)
        points = relative @ rotation.T + offset
        score = sum(max(0., 1.1 - math.dist(p, q))**2
                    for i, p in enumerate(points) if i not in shared.values() for q in existing)
        candidates.append((score, points))
    return min(candidates, key=lambda candidate: candidate[0])[1]


def _ring_coordinates(mol, template, port, shared, mode, origin):
    """Initial local construction, not a conformer or an energy minimum."""
    import numpy as np
    xy = np.array([list(p)[:2] for p in template.GetConformer().GetPositions()])
    if not shared:
        return np.column_stack((xy-xy[port], np.zeros(len(xy)))) + origin
    conf = mol.GetConformer()
    indices = list(shared)
    points = np.array(conf.GetPositions())
    if mode == 'fused':
        first, second = indices
        a, b = shared[first], shared[second]
        vector = points[second] - points[first]
        length = float(np.linalg.norm(vector))
        if length < .15:
            raise ValueError('共用键的三维坐标重合，请先生成三维或调整结构')
        axis = _unit(vector)
        neighbors = {n.GetIdx() for i in indices for n in mol.GetAtomWithIdx(i).GetNeighbors()
                     if n.GetIdx() not in indices and n.GetSymbol() != 'H'}
        radial = np.zeros(3)
        for index in neighbors:
            displacement = points[index] - (points[first]+points[second])/2
            projected = displacement - np.dot(displacement, axis)*axis
            if np.linalg.norm(projected) > 1e-8:
                radial -= _unit(projected)
        radial = _unit(radial) if np.linalg.norm(radial) > 1e-8 else _perpendicular(axis)
        local_axis = _unit(xy[b]-xy[a])
        local_perp = np.array([-local_axis[1], local_axis[0]])
        relative = xy-xy[a]
        transverse = relative @ local_perp
        if transverse.mean() < 0:
            radial = -radial
        scale = length / np.linalg.norm(xy[b]-xy[a])
        return points[first] + scale * ((relative @ local_axis)[:, None]*axis + transverse[:, None]*radial)
    index = indices[0]
    heavy = [n.GetIdx() for n in mol.GetAtomWithIdx(index).GetNeighbors() if n.GetSymbol() != 'H']
    vectors = [_unit(points[n]-points[index]) for n in heavy]
    outward = -sum(vectors, np.zeros(3))
    if np.linalg.norm(outward) < 1e-8:
        outward = _perpendicular(vectors[0]) if vectors else np.array([1., 0., 0.])
    outward = _unit(outward)
    normal = np.cross(vectors[0], vectors[1]) if len(vectors) >= 2 else _perpendicular(outward)
    normal -= np.dot(normal, outward)*outward
    normal = _unit(normal) if np.linalg.norm(normal) > 1e-8 else _perpendicular(outward)
    transverse = normal if mode == 'spiro' else _unit(np.cross(normal, outward))
    relative = xy-xy[port]
    local_axis = _unit(relative.mean(axis=0))
    local_perp = np.array([-local_axis[1], local_axis[0]])
    origin = points[index].copy()
    if mode == 'attach':
        from rdkit import Chem
        table = Chem.GetPeriodicTable()
        distance = table.GetRcovalent(mol.GetAtomWithIdx(index).GetAtomicNum()) + table.GetRcovalent(template.GetAtomWithIdx(port).GetAtomicNum())
        origin += distance*outward
    return origin + (relative @ local_axis)[:, None]*outward + (relative @ local_perp)[:, None]*transverse


def _shared_ring_order(source, template):
    """Union one covalent edge without losing explicit source unsaturation."""
    from rdkit import Chem
    allowed = {Chem.BondType.SINGLE, Chem.BondType.DOUBLE,
               Chem.BondType.TRIPLE, Chem.BondType.AROMATIC}
    current, requested = source.GetBondType(), template.GetBondType()
    if current not in allowed:
        raise ValueError('共用键需要真实共价键，配位或零级连接不能作为稠合共享边')
    if current == Chem.BondType.AROMATIC and requested == Chem.BondType.TRIPLE:
        raise ValueError('环模板三键与原芳香键冲突；请先明确修改原键级，再进行稠合')
    if requested == Chem.BondType.SINGLE or current == Chem.BondType.AROMATIC:
        return current
    if current == Chem.BondType.TRIPLE and requested != current:
        raise ValueError('环模板与原三键冲突；请先明确修改原键级，再进行稠合')
    return requested


def _insert_ring(rw, positions, request, protected):
    from rdkit import Chem
    import numpy as np
    template = _ring_template(request.get('ring', 'benzene'))
    count = template.GetNumAtoms()
    port = request.get('ring_port', 0)
    if type(port) is not int or not 0 <= port < count:
        raise ValueError('请选择模板中的接入位置')
    mode = request.get('ring_connection', 'attach')
    if mode not in {'attach', 'spiro', 'fused'}:
        raise ValueError('请选择单键接入、共用原子或共用键')
    if type(request.get('ring_reverse', False)) is not bool:
        raise ValueError('环接入方向无效')
    anchor = request.get('atom_id')
    shared = {}
    shared_order = None
    shared_bond_edit = None
    if mode == 'fused':
        edge = request.get('edge_ids', [])
        if not isinstance(edge, (list, tuple)) or len(edge) != 2 or edge[0] == edge[1]:
            raise ValueError('共用键：请点击要稠合的现有键，也可从该键拖向放置的一侧')
        first, second = (_find(rw, identity) for identity in edge)
        if first is None or second is None or rw.GetBondBetweenAtoms(first, second) is None:
            raise ValueError('所选共用键已变化，请重新选择')
        ports = [port, (port+1) % count]
        if request.get('ring_reverse', False):
            ports.reverse()
        shared = dict(zip((first, second), ports))
        source_bond = rw.GetBondBetweenAtoms(first, second)
        template_bond = template.GetBondBetweenAtoms(*ports)
        shared_order = _shared_ring_order(source_bond, template_bond)
        shared_bond_edit = dict(atom_ids=list(edge), before=source_bond.GetBondTypeAsDouble(),
                                template=template_bond.GetBondTypeAsDouble(),
                                after={Chem.BondType.SINGLE: 1., Chem.BondType.DOUBLE: 2.,
                                       Chem.BondType.TRIPLE: 3., Chem.BondType.AROMATIC: 1.5}[shared_order])
    elif anchor:
        index = _find(rw, anchor)
        if index is None:
            raise ValueError('所选原子已变化')
        atom = rw.GetAtomWithIdx(index)
        if atom.GetSymbol() == 'H':
            if (mode != 'attach' or atom.GetDegree() != 1 or anchor in protected
                    or atom.GetIsotope() or atom.GetFormalCharge() or atom.GetNumRadicalElectrons()):
                raise ValueError('请选择骨架原子；冻结、标记或同位素氢不会自动删除')
            anchor = atom.GetNeighbors()[0].GetProp('_MolCpmpassId')
            rw.RemoveAtom(index)
            index = _find(rw, anchor)
        shared = {index: port}
    elif mode == 'spiro':
        raise ValueError('共用原子：请点击要接入环的骨架原子，也可向放置方向拖动')
    if mode == 'spiro' and template.GetAtomWithIdx(port).GetIsAromatic():
        raise ValueError('芳香环不能在芳香原子上形成螺环，请选择饱和环模板')
    if mode != 'attach':
        for source, target in shared.items():
            a, b = rw.GetAtomWithIdx(source), template.GetAtomWithIdx(target)
            if a.GetAtomicNum() != b.GetAtomicNum() or a.GetFormalCharge() != b.GetFormalCharge():
                raise ValueError('共用原子的元素或形式电荷与模板不符，请选择对应的模板接入位置')
    new_count = count - (len(shared) if mode != 'attach' else 0)
    if rw.GetNumAtoms() + new_count > 500:
        raise ValueError('此编辑器最多支持 500 个原子')
    xy = np.asarray(template.GetConformer().GetPositions())[:, :2]
    point = np.array(_position(request.get('position', [0, 0]), 2))
    origin = np.array(_position(request.get('position3d', [*point, 0]), 3))
    if mode == 'fused':
        first, second = shared
        a, b = shared.values()
        source_a, source_b = (np.asarray(positions[rw.GetAtomWithIdx(i).GetProp('_MolCpmpassId')]) for i in shared)
        vector = source_b-source_a
        axis = _unit(vector)
        perp = np.array([-axis[1], axis[0]])
        local_axis = _unit(xy[b]-xy[a])
        local_perp = np.array([-local_axis[1], local_axis[0]])
        relative = xy-xy[a]
        scale = np.linalg.norm(vector)/np.linalg.norm(xy[b]-xy[a])
        candidates = []
        side = float(np.dot(point-source_a, perp))
        existing = [p for identity, p in positions.items() if identity not in request['edge_ids']]
        for sign in (1, -1):
            coords = source_a + scale*((relative @ local_axis)[:, None]*axis + sign*(relative @ local_perp)[:, None]*perp)
            if request.get('ring_directed') and abs(side) > .15 and side*sign*float((relative @ local_perp).mean()) < 0:
                continue
            score = sum(max(0., 1.1-math.dist(p, q))**2 for i, p in enumerate(coords) if i not in shared.values() for q in existing)
            candidates.append((score, coords))
        layout = min(candidates, key=lambda candidate: candidate[0])[1]
    else:
        source_id = rw.GetAtomWithIdx(next(iter(shared))).GetProp('_MolCpmpassId') if shared else None
        center = np.asarray(positions[source_id]) if source_id else point
        direction = point-center if request.get('ring_directed') and np.linalg.norm(point-center) > .15 else None
        depiction_shared = {source_id: port} if mode == 'spiro' else {}
        layout = _ring_layout(xy-xy[port], positions, depiction_shared, center, direction)
        if not shared:
            # Empty-space placement uses the click as the selected template atom.
            layout -= layout[port]-point
    xyz = _ring_coordinates(rw, template, port, shared, mode, origin)
    mapping = {target: source for source, target in shared.items()} if mode != 'attach' else {}
    changed = {rw.GetAtomWithIdx(i).GetProp('_MolCpmpassId') for i in shared}
    new_ids = []
    for atom in template.GetAtoms():
        target = atom.GetIdx()
        if target in mapping:
            if atom.GetIsAromatic():
                rw.GetAtomWithIdx(mapping[target]).SetIsAromatic(True)
            continue
        copy = Chem.Atom(atom)
        identity = _id()
        copy.SetProp('_MolCpmpassId', identity)
        index = rw.AddAtom(copy)
        mapping[target] = index
        rw.GetConformer().SetAtomPosition(index, xyz[target].tolist())
        positions[identity] = layout[target].tolist()
        changed.add(identity)
        new_ids.append(identity)
    for bond in template.GetBonds():
        a, b = mapping[bond.GetBeginAtomIdx()], mapping[bond.GetEndAtomIdx()]
        existing = rw.GetBondBetweenAtoms(a, b)
        if existing is None:
            rw.AddBond(a, b, bond.GetBondType())
        else:
            # One shared edge belongs to both cycles. A template single edge
            # inherits existing unsaturation; explicit multiple/aromatic edges
            # may promote, but never silently reduce, the selected source edge.
            if existing.GetBondType() != shared_order:
                existing.SetBondType(shared_order)
                existing.SetIsAromatic(shared_order == Chem.BondType.AROMATIC)
                existing.SetStereo(Chem.BondStereo.STEREONONE)
                existing.SetBondDir(Chem.BondDir.NONE)
    active = rw.GetAtomWithIdx(mapping[port]).GetProp('_MolCpmpassId')
    if mode == 'attach' and shared:
        _bond(rw, anchor, active, 1)
    rw.GetConformer().Set3D(True)
    metadata = dict(template=request.get('ring', 'benzene'), connection=mode,
                    template_port=port, reversed=request.get('ring_reverse', False),
                    shared_atom_ids=[rw.GetAtomWithIdx(i).GetProp('_MolCpmpassId') for i in shared] if mode != 'attach' else [],
                    new_atom_ids=new_ids, optimized=False)
    if shared_bond_edit is not None:
        metadata['shared_bond_edit'] = shared_bond_edit
    return rw, changed, active, metadata


def empty_result():
    return dict(empty=True,atoms=[],atom_ids=[],molblock=None,bonds=[],formal_charges=[],
                layout2d=[],smiles='',stereocenters=[],preparation_state='drawn')


def _source(request):
    from rdkit import Chem
    if request.get('molblock'):
        mol=_molecule(request)
    else:
        mol=Chem.Mol();mol.AddConformer(Chem.Conformer(0))
    return mol


def _layout(mol,request):
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    points=request.get('layout2d')
    if not isinstance(points,list) or len(points)!=mol.GetNumAtoms():
        if not mol.GetNumAtoms():return {}
        copy=Chem.Mol(mol);rdDepictor.Compute2DCoords(copy)
        points=[[copy.GetConformer().GetAtomPosition(i).x,copy.GetConformer().GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())]
    if any(len(p)!=2 for p in points):raise ValueError('二维坐标不完整')
    return {identity:[_finite(v) for v in p] for identity,p in zip(_ids(mol),points)}


def _find(mol,identity):
    return next((a.GetIdx() for a in mol.GetAtoms() if a.HasProp('_MolCpmpassId') and a.GetProp('_MolCpmpassId')==identity),None)


def _position(values,dimension):
    if not isinstance(values,(list,tuple)) or len(values)!=dimension:raise ValueError('绘图位置无效')
    return [_finite(v) for v in values]


def _add(rw,element,point):
    from rdkit import Chem
    if element not in ELEMENTS:raise ValueError('请选择有效元素')
    if rw.GetNumAtoms()>=500:raise ValueError('此编辑器最多支持 500 个原子')
    atom=Chem.Atom(element);identity=_id();atom.SetProp('_MolCpmpassId',identity)
    # Keep the established organic implicit-H convention. New metals/noble
    # gases are explicit atoms, not a guessed hydride or protonation state.
    atom.SetNoImplicit(element not in {'H','B','C','N','O','F','Si','P','S','Cl','Br','I'})
    index=rw.AddAtom(atom);rw.GetConformer().SetAtomPosition(index,_position(point,3))
    return identity


def _sanitize(rw,protected,changed):
    """Consume only excess terminal H at edited atoms. Preserve charge/spin."""
    from rdkit import Chem,rdBase
    removed=[]
    for _ in range(9):
        candidate=rw.GetMol();candidate.UpdatePropertyCache(strict=False)
        with rdBase.BlockLogs():
            problems=Chem.DetectChemistryProblems(candidate)
        if not problems:
            sanitize_connections(candidate)
            return candidate,removed
        problem=problems[0]
        if problem.GetType()!='AtomValenceException':
            raise ValueError('此修改无法形成有效的连接，请检查芳香环和键级')
        atom=candidate.GetAtomWithIdx(problem.GetAtomIdx())
        identity=atom.GetProp('_MolCpmpassId')
        # [nH] stores its ordinary H as an atom count, not a separate H row.
        # Substitution at that N consumes the H count, just as graph H is consumed.
        if identity in changed and atom.GetAtomicNum()==7 and atom.GetIsAromatic() and atom.GetNumExplicitHs():
            rw.GetAtomWithIdx(atom.GetIdx()).SetNumExplicitHs(atom.GetNumExplicitHs()-1)
            continue
        choices=[a for a in atom.GetNeighbors() if a.GetSymbol()=='H' and a.GetDegree()==1
                 and not a.GetIsotope() and not a.GetFormalCharge() and not a.GetNumRadicalElectrons()
                 and a.GetProp('_MolCpmpassId') not in protected]
        if identity not in changed or not choices:
            raise ValueError('此原子的化学价已满，请减少键级或先删除相连的氢；冻结、标记、约束及同位素氢不会自动删除')
        hydrogen=choices[-1];removed.append(hydrogen.GetProp('_MolCpmpassId'));rw.RemoveAtom(hydrogen.GetIdx())
    raise ValueError('需要移除的氢过多，请先检查结构')


def _bond(rw,a,b,order):
    from rdkit import Chem
    if a==b:raise ValueError('请选择两个不同的原子')
    i,j=_find(rw,a),_find(rw,b)
    if i is None or j is None:raise ValueError('所选原子已删除，请重新选择')
    current=rw.GetBondBetweenAtoms(i,j)
    if current and current.GetIsAromatic():Chem.Kekulize(rw,clearAromaticFlags=True)
    if current:rw.RemoveBond(i,j)
    types={1:Chem.BondType.SINGLE,2:Chem.BondType.DOUBLE,3:Chem.BondType.TRIPLE,'dative':Chem.BondType.DATIVE}
    if order:
        if order not in types:raise ValueError('请选择单键、双键、三键或明确方向的配位键')
        rw.AddBond(i,j,types[order])


def _extension(mol,index,protected=()):
    """Initial construction direction; geometry generation remains explicit."""
    point=list(mol.GetConformer().GetAtomPosition(index))
    hydrogens=[a for a in mol.GetAtomWithIdx(index).GetNeighbors() if a.GetSymbol()=='H'
               and a.GetDegree()==1 and a.GetProp('_MolCpmpassId')not in protected]
    if hydrogens:
        other=list(mol.GetConformer().GetAtomPosition(hydrogens[-1].GetIdx()))
        vector=[a-b for a,b in zip(other,point)];length=math.sqrt(sum(v*v for v in vector))
        if length>.1:return [v/length for v in vector]
    neighbors=[list(mol.GetConformer().GetAtomPosition(a.GetIdx())) for a in mol.GetAtomWithIdx(index).GetNeighbors()]
    directions=[]
    for other in neighbors:
        v=[a-b for a,b in zip(other,point)];length=math.sqrt(sum(x*x for x in v))
        if length>.1:directions.append([x/length for x in v])
    if not directions:return [1.,0.,0.]
    if len(directions)==1:
        u=directions[0];basis=[0.,0.,1.] if abs(u[2])<.8 else [0.,1.,0.]
        v=[basis[1]*u[2]-basis[2]*u[1],basis[2]*u[0]-basis[0]*u[2],basis[0]*u[1]-basis[1]*u[0]]
        norm=math.sqrt(sum(x*x for x in v))
        return [-x/3+math.sqrt(8/9)*y/norm for x,y in zip(u,v)]
    summed=[-sum(v[k] for v in directions) for k in range(3)];length=math.sqrt(sum(v*v for v in summed))
    return [v/length for v in summed] if length>.1 else [0.,0.,1.]


def execute(request):
    from rdkit import Chem
    mol=_source(request);ids=_ids(mol);positions=_layout(mol,request);rw=Chem.RWMol(mol)
    protected=set(request.get('frozen_ids',[]))|set(request.get('protected_ids',[]))
    if any(identity not in ids for identity in protected):raise ValueError('原子标记已变化，请重新选择')
    action=request.get('action','stroke');order=request.get('order',1)
    if not (type(order)is int and order in (0,1,2,3) or order=='dative'):raise ValueError('键级无效')
    changed=set();active=None;ring_edit=None
    if action in {'bond','erase_bond'}:
        a,b=request.get('start_id'),request.get('end_id')
        _bond(rw,a,b,0 if action=='erase_bond' else order);changed.update([a,b]);active=b
    elif action in {'erase_atom','erase_atoms'}:
        identities=request.get('selected_ids',[]) if action=='erase_atoms' else [request.get('atom_id')]
        indices=[_find(rw,identity) for identity in identities]
        if not identities or any(i is None for i in indices):raise ValueError('请选择要删除的原子')
        for index in list(indices):
            if rw.GetAtomWithIdx(index).GetSymbol()=='H':continue
            for neighbor in rw.GetAtomWithIdx(index).GetNeighbors():
                if neighbor.GetSymbol()=='H' and neighbor.GetDegree()==1:
                    if neighbor.GetProp('_MolCpmpassId')in protected and neighbor.GetIdx()not in indices:
                        raise ValueError('请先解除相连氢的冻结或 QM 标记，再删除该原子')
                    indices.append(neighbor.GetIdx())
        if any(rw.GetAtomWithIdx(i).GetIsAromatic() for i in indices):Chem.Kekulize(rw,clearAromaticFlags=True)
        for index in sorted(set(indices),reverse=True):rw.RemoveAtom(index)
    elif action=='replace':
        identity=request.get('atom_id');index=_find(rw,identity)
        if index is None:raise ValueError('请选择要替换的原子')
        element=request.get('element','C')
        if element not in ELEMENTS:raise ValueError('请选择有效元素')
        atom=rw.GetAtomWithIdx(index)
        if atom.GetIsAromatic():Chem.Kekulize(rw,clearAromaticFlags=True)
        atom.SetAtomicNum(Chem.Atom(element).GetAtomicNum());atom.SetNumExplicitHs(0);atom.SetIsotope(0)
        atom.SetNoImplicit(element not in {'H','B','C','N','O','F','Si','P','S','Cl','Br','I'})
        changed.add(identity);active=identity
    elif action=='extend':
        identity=request.get('atom_id');index=_find(rw,identity)
        if index is None:raise ValueError('请选择接入位置')
        if mol.GetAtomWithIdx(index).GetSymbol()=='H':
            if identity in protected:raise ValueError('请先解除该氢原子的冻结或 QM 标记')
            atom=rw.GetAtomWithIdx(index);atom.SetAtomicNum(Chem.Atom(request.get('element','C')).GetAtomicNum())
            atom.SetNumExplicitHs(0);atom.SetNoImplicit(False);atom.SetIsotope(0);changed.add(identity);active=identity
            if atom.GetDegree()==1:
                host=atom.GetNeighbors()[0];origin=list(rw.GetConformer().GetAtomPosition(host.GetIdx()));point=list(rw.GetConformer().GetAtomPosition(index))
                vector=[a-b for a,b in zip(point,origin)];length=math.sqrt(sum(v*v for v in vector))
                bond_length=Chem.GetPeriodicTable().GetRcovalent(host.GetAtomicNum())+Chem.GetPeriodicTable().GetRcovalent(atom.GetAtomicNum())
                if length>.1:rw.GetConformer().SetAtomPosition(index,[v+u*bond_length/length for v,u in zip(origin,vector)])
        else:
            point=list(mol.GetConformer().GetAtomPosition(index));direction=_extension(mol,index,protected)
            element=request.get('element','C');length=Chem.GetPeriodicTable().GetRcovalent(mol.GetAtomWithIdx(index).GetAtomicNum())+Chem.GetPeriodicTable().GetRcovalent(Chem.Atom(element).GetAtomicNum())
            active=_add(rw,element,[v+length*u for v,u in zip(point,direction)])
            source=positions[identity];positions[active]=[source[0]+1.5,source[1]]
            _bond(rw,identity,active,order);changed.update([identity,active])
    elif action=='ring':
        try:
            from .molecular_geometry import normalize_constraints
        except ImportError:
            from molecular_geometry import normalize_constraints
        constraints=normalize_constraints(request.get('internal_constraints',[]),ids)
        protected.update(identity for row in constraints for identity in row['atom_ids'])
        rw,changed,active,ring_edit=_insert_ring(rw,positions,request,protected)
    elif action=='stroke':
        a,b=request.get('start_id'),request.get('end_id')
        start=_position(request.get('start_position',[0,0]),2)
        end=_position(request.get('end_position',start),2)
        stroke=bool(request.get('dragged'))
        if a and _find(rw,a) is None or b and _find(rw,b) is None:raise ValueError('所选原子已变化，请重画')
        if not stroke:
            if a:
                point=request.get('position3d')
                if point is None:
                    source=list(rw.GetConformer().GetAtomPosition(_find(rw,a)));v=[end[k]-positions[a][k] for k in (0,1)];length=math.hypot(*v)
                    if length<.15:raise ValueError('新原子太近，请拉开一些')
                    distance=Chem.GetPeriodicTable().GetRcovalent(rw.GetAtomWithIdx(_find(rw,a)).GetAtomicNum())+Chem.GetPeriodicTable().GetRcovalent(Chem.Atom(request.get('element','C')).GetAtomicNum())
                    point=[source[0]+v[0]*distance/length,source[1]+v[1]*distance/length,source[2]]
                b=_add(rw,request.get('element','C'),point);positions[b]=end
                _bond(rw,a,b,order);changed.update([a,b]);active=b
            else:
                active=_add(rw,request.get('element','C'),request.get('position3d',[end[0],end[1],0]));positions[active]=end
        else:
            if not a:a=_add(rw,request.get('element','C'),[start[0],start[1],0]);positions[a]=start
            if not b:b=_add(rw,request.get('element','C'),[end[0],end[1],0]);positions[b]=end
            if math.dist(positions[a],positions[b])<.15:raise ValueError('两个原子太近，请拉开一些再连键')
            _bond(rw,a,b,order);changed.update([a,b]);active=b
    else:raise ValueError('无法识别的绘图操作')
    if not rw.GetNumAtoms():return empty_result()
    if rw.GetNumAtoms()>500:raise ValueError('此编辑器最多支持 500 个原子')
    candidate,removed=_sanitize(rw,protected,changed)
    if request.get('add_hydrogens'):
        candidate=Chem.AddHs(candidate,addCoords=True)
        if candidate.GetNumAtoms()>500:raise ValueError('补氢后超过 500 个原子，请缩小分子再编辑')
    result=describe(candidate,preparation_state='drawn',active_atom_id=active,
        removed_atom_ids=[identity for identity in ids if _find(candidate,identity) is None])
    if ring_edit is not None:
        if 'shared_bond_edit' in ring_edit:
            edit = ring_edit['shared_bond_edit']
            a, b = (_find(candidate, identity) for identity in edit['atom_ids'])
            edit['after'] = candidate.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble()
        result['ring_edit']=ring_edit
        result['coordinate_provenance']=dict(kind='ring_construction',optimized=False,
            template=ring_edit['template'],connection=ring_edit['connection'],ring_edit=ring_edit)
    for index,(identity,point) in enumerate(zip(result['atom_ids'],result['layout2d'])):
        if identity not in positions:
            atom=candidate.GetAtomWithIdx(index)
            host=atom.GetNeighbors()[0].GetIdx() if atom.GetSymbol()=='H' and atom.GetDegree()==1 else None
            host_id=result['atom_ids'][host] if host is not None else None
            if host_id in positions:
                reference=result['layout2d'][host]
                positions[identity]=[positions[host_id][k]+point[k]-reference[k] for k in (0,1)]
            else:positions[identity]=point
    result['layout2d']=[positions[identity] for identity in result['atom_ids']]
    return result
