"""Explicit geometric sites and rigid ligand construction, in angstrom.

Sites are editing metadata, not atoms or an electronic hybridization model.
No force field, oxidation state, protonation or spin is inferred here.
"""
import copy
from itertools import combinations, permutations
import json
import math
from pathlib import Path

import numpy as np

try:
    from .molecular_stereo import _rotation, _component
    from .molecular_geometry import constraint_observations, TOLERANCES, proper_rotation_fit
    from .molecular_bonds import bond_records, sanitize_connections
except ImportError:
    from molecular_stereo import _rotation, _component
    from molecular_geometry import constraint_observations, TOLERANCES, proper_rotation_fit
    from molecular_bonds import bond_records, sanitize_connections

CATALOG = json.loads(Path(__file__).with_name('coordination_geometries.json').read_text())['geometries']
BONDS = {'1', '1.5', '2', '3', 'in', 'out'}
LIGANDS = {'ammonia': ('氨', 'N', 0), 'water': ('水', 'O', 0),
           'fluoride': ('氟离子', '[F-]', 0), 'chloride': ('氯离子', '[Cl-]', 0),
           'bromide': ('溴离子', '[Br-]', 0), 'iodide': ('碘离子', '[I-]', 0),
           'pyridine': ('吡啶', 'n1ccccc1', 0), 'carbon_monoxide': ('一氧化碳', '[C-]#[O+]', 0)}


_IMPROPER_SLOT_ROUNDOFF = 1024 * np.finfo(float).eps


def _improper_slot_symmetry(directions):
    """Prove an improper slot automorphism; never guess a chiral template."""
    points = np.asarray(directions, dtype=float)
    if (points.ndim != 2 or points.shape[1] != 3 or not 1 <= len(points) <= 10
            or not np.isfinite(points).all()
            or np.max(np.abs(np.linalg.norm(points, axis=1)-1)) > _IMPROPER_SLOT_ROUNDOFF):
        raise ValueError('位点目录方向须为有限单位向量')
    if any(np.linalg.norm(points[i]-points[j]) <= _IMPROPER_SLOT_ROUNDOFF
           for i in range(len(points)) for j in range(i)):
        raise ValueError('位点目录方向不能重复')
    _, singular, right = np.linalg.svd(points, full_matrices=True)
    rank = int(np.count_nonzero(singular > _IMPROPER_SLOT_ROUNDOFF))
    if rank < 3:
        normal = right[-1]
        candidates = [np.eye(3)-2*np.outer(normal, normal)]
    else:
        triple = max(combinations(range(len(points)), 3),
                     key=lambda indices: abs(float(np.linalg.det(points[list(indices)].T))))
        source = points[list(triple)].T
        gram = source.T @ source
        inverse = np.linalg.inv(source)
        candidates = []
        for indices in permutations(range(len(points)), 3):
            target = points[list(indices)].T
            if np.max(np.abs(target.T@target-gram)) > _IMPROPER_SLOT_ROUNDOFF:
                continue
            raw = target @ inverse
            if np.linalg.det(raw) >= 0:
                continue
            left, _, right = np.linalg.svd(raw)
            candidates.append(left @ right)
    fallback = None
    for matrix in candidates:
        transformed = points @ matrix.T
        distances = np.linalg.norm(transformed[:, None, :] - points[None, :, :], axis=2)
        mapping = np.argmin(distances, axis=1).tolist()
        error = max(float(distances[i, j]) for i, j in enumerate(mapping))
        orthogonal_error = float(np.max(np.abs(matrix.T@matrix-np.eye(3))))
        determinant = float(np.linalg.det(matrix))
        if (len(set(mapping)) == len(points) and error <= _IMPROPER_SLOT_ROUNDOFF
                and orthogonal_error <= _IMPROPER_SLOT_ROUNDOFF and abs(determinant+1) <= _IMPROPER_SLOT_ROUNDOFF):
            proof = dict(matrix=matrix.tolist(), old_to_new_slot=mapping, direction_rank=rank,
                        max_direction_error=error, orthogonality_error=orthogonal_error,
                        determinant=determinant, roundoff_tolerance=_IMPROPER_SLOT_ROUNDOFF,
                        symmetry_involutive=bool(all(mapping[mapping[i]]==i for i in range(len(points)))
                            and np.max(np.abs(matrix@matrix-np.eye(3)))<=_IMPROPER_SLOT_ROUNDOFF))
            if proof['symmetry_involutive']:
                return proof
            if fallback is None:
                fallback = proof
    if fallback is not None:
        return fallback
    raise ValueError('当前位点几何尚无可核验的镜像重排规则')

def reflect_geometry_center(center, matrix):
    """Every old slot follows its physical ray into a proper new frame."""
    directions = CATALOG[center['geometry']]['directions']
    proof = _improper_slot_symmetry(directions)
    symmetry = np.array(proof['matrix'])
    frame = np.array(center['frame'])
    output = copy.deepcopy(center)
    output['frame'] = (matrix @ frame @ symmetry.T).tolist()
    for old, new in enumerate(proof['old_to_new_slot']):
        output['slots'][new] = copy.deepcopy(center['slots'][old])
    return output, proof


def _number(value, lower, upper, message):
    if isinstance(value, bool):
        raise ValueError(message)
    try:
        value = float(value)
    except (ValueError, TypeError):
        raise ValueError(message) from None
    if not math.isfinite(value) or not lower <= value <= upper:
        raise ValueError(message)
    return value


def _unit(vector):
    length = float(np.linalg.norm(vector))
    if length < 1e-9:
        raise ValueError('位点方向或中心与配体坐标退化，未修改结构')
    return np.asarray(vector, dtype=float)/length


def _graph(mol):
    try:
        from .molecular_backend import _ids
    except ImportError:
        from molecular_backend import _ids
    return dict(atom_ids=_ids(mol), atoms=[dict(x=p[0], y=p[1], z=p[2])
                for p in mol.GetConformer().GetPositions()], bonds=bond_records(mol))


def _site_role(edge, center, ids):
    """Read an actual typed edge; aromaticity is never a single-bond alias."""
    if edge.get('kind') == 'dative':
        return 'out' if ids[edge['a']-1] == center else 'in'
    order = str(edge.get('order'))
    if edge.get('kind') == 'aromatic' and order == '1.5':
        return order
    if edge.get('kind', 'covalent') == 'covalent' and order in {'1', '2', '3'}:
        return order
    return None


def read_connections(graph, center, slots):
    """Prepare compatible rows from real neighbors without changing a molecule.

    Existing valid assignments stay in their rows. Unassigned neighbors fill
    the first unused row with the same typed role, in graph order. This is not
    a geometric isomer assignment or a movement to ideal coordinates.
    """
    ids = graph.get('atom_ids', [])
    if not isinstance(center, str) or center not in ids or not isinstance(slots, list) or not 1 <= len(slots) <= 10:
        raise ValueError('请选择已有中心及明确的几何位点')
    neighbors = {}
    for edge in graph.get('bonds', []):
        a, b = ids[edge['a']-1], ids[edge['b']-1]
        if center in {a, b}:
            other = b if a == center else a
            role = _site_role(edge, center, ids)
            if role is None:
                raise ValueError('中心含位点不支持的真实连接类型，请先核对连接表')
            neighbors[other] = role
    result = copy.deepcopy(slots)
    used = set()
    for slot in result:
        if not isinstance(slot, dict) or not isinstance(slot.get('bond'), str) or slot['bond'] not in BONDS:
            raise ValueError('请先选择明确的位点连接类型')
        occupant = slot.get('occupant_id')
        if occupant is not None:
            if not isinstance(occupant, str) or occupant in used or neighbors.get(occupant) != slot['bond']:
                raise ValueError('已有位点占用与真实连接不符或重复，请先清除该行占用')
            used.add(occupant)
    origin = [graph['atoms'][ids.index(center)][k] for k in ('x', 'y', 'z')]
    for identity, role in neighbors.items():
        if identity not in used:
            row = next((s for s in result if s.get('occupant_id') is None and s['bond'] == role), None)
            if row is None:
                raise ValueError('位点数或连接类型不足以读取全部现有连接，请先核对几何和连接预设')
            row['occupant_id'] = identity
            used.add(identity)
        else:
            row = next(s for s in result if s.get('occupant_id') == identity)
        point = [graph['atoms'][ids.index(identity)][k] for k in ('x', 'y', 'z')]
        row['length'] = _number(math.dist(origin, point), .2, 10., '现有连接距离须为 0.2–10 Å')
    return result


def normalize_centers(centers, graph, *, prune=False):
    """Validate portable site definitions against actual directed connections.

    Pruning is only for an explicit graph edit: deleted atoms/edges free the
    corresponding site. Opening an archive uses strict validation instead.
    """
    ids = graph.get('atom_ids', [])
    if not isinstance(centers, list) or len(centers) > 128:
        raise ValueError('几何中心定义须为列表，最多 128 个中心')
    edges = {(ids[b['a']-1], ids[b['b']-1]): b for b in graph.get('bonds', [])}
    result = []
    seen = set()
    for item in centers:
        if not isinstance(item, dict):
            raise ValueError('几何中心格式无效')
        center = item.get('center_id')
        if center not in ids:
            if prune:
                continue
            raise ValueError('几何中心的原子身份无效')
        geometry = item.get('geometry')
        if center in seen or geometry not in CATALOG:
            raise ValueError('几何中心重复或几何类型无效')
        seen.add(center)
        frame = np.asarray(item.get('frame'), dtype=float)
        if (frame.shape != (3, 3) or not np.isfinite(frame).all()
                or np.max(np.abs(frame.T@frame-np.eye(3))) > 1e-7
                or abs(float(np.linalg.det(frame))-1.) > 1e-7):
            raise ValueError('几何位点的局部坐标系须为正交、保持手性的旋转')
        supplied = item.get('slots')
        if not isinstance(supplied, list) or len(supplied) != len(CATALOG[geometry]['directions']):
            raise ValueError('位点数与所选几何不匹配')
        occupants = set()
        slots = []
        for slot in supplied:
            if not isinstance(slot, dict) or not isinstance(slot.get('bond'), str) or slot['bond'] not in BONDS:
                raise ValueError('位点连接须为单/双/三键、芳香键或明确方向的配位连接')
            length = _number(slot.get('length'), .2, 10., '构建键长须为 0.2–10 Å')
            occupant = slot.get('occupant_id')
            if occupant is not None:
                if not isinstance(occupant, str) or occupant == center or occupant in occupants:
                    raise ValueError('位点的配体原子重复或无效')
                edge = edges.get((center, occupant)) or edges.get((occupant, center))
                matches = edge is not None and _site_role(edge, center, ids) == slot['bond']
                if occupant not in ids or not matches:
                    if not prune:
                        raise ValueError('位点占用与当前原子、连接类型或配位方向不一致')
                    occupant = None
                else:
                    occupants.add(occupant)
            slots.append(dict(bond=slot['bond'], length=length, occupant_id=occupant))
        neighbors={pair[1] if pair[0]==center else pair[0] for pair in edges if center in pair}
        if neighbors!=occupants:
            raise ValueError('中心已有连接未分配至几何位点；请明确更新或移除位点定义后再编辑连接')
        result.append(dict(center_id=center, geometry=geometry, frame=frame.tolist(), slots=slots))
    return result


def require_complete(request):
    if any(slot.get('occupant_id') is None for center in request.get('geometry_centers', [])
           for slot in center.get('slots', [])):
        raise ValueError('还有未连接的几何位点；请完成构建或明确移除位点定义后再计算/导出结构。工作档案可保留这些位点。')


def effective_frame(center, graph):
    frame = np.asarray(center['frame'])
    ids = graph['atom_ids']
    xyz = np.array([[a[k] for k in ('x', 'y', 'z')] for a in graph['atoms']])
    origin = xyz[ids.index(center['center_id'])]
    directions = np.asarray(CATALOG[center['geometry']]['directions'])
    slots = [i for i, slot in enumerate(center['slots']) if slot['occupant_id'] is not None]
    if not slots:
        return frame
    source = directions[slots]@frame.T
    target = np.array([_unit(xyz[ids.index(center['slots'][i]['occupant_id'])]-origin) for i in slots])
    if len(slots) == 1 or np.linalg.matrix_rank(source, tol=1e-8) < 2:
        rotation = _rotation(source[:1], target[:1])
    else:
        rotation = proper_rotation_fit(source,target)
    return rotation@frame


def geometry_center_observations(centers, source, candidate=None):
    """Protect ordered nonplanar sites independently of distance intervals.

    A proper rotation preserves triple products; a reflection reverses them.
    Planar catalog shapes have no handed triple to preserve. Near-planar source
    triples remain explicitly undetermined rather than acquiring a guessed hand.
    This describes construction-site order, not an electronic/CIP assignment.
    """
    from itertools import combinations
    candidate = candidate or source
    source_points = dict(zip(source['atom_ids'], [[a[k] for k in ('x', 'y', 'z')] for a in source['atoms']]))
    final_points = dict(zip(candidate['atom_ids'], [[a[k] for k in ('x', 'y', 'z')] for a in candidate['atoms']]))
    observations = []
    for center in centers:
        identity = center['center_id']
        occupied = [i for i, slot in enumerate(center['slots']) if slot['occupant_id'] is not None]
        directions = np.asarray(CATALOG[center['geometry']]['directions'])
        before = {i: _unit(np.asarray(source_points[center['slots'][i]['occupant_id']])-source_points[identity])
                  for i in occupied}
        after = {i: _unit(np.asarray(final_points[center['slots'][i]['occupant_id']])-final_points[identity])
                 for i in occupied}
        radial_errors = [abs(float(np.linalg.norm(np.asarray(final_points[center['slots'][i]['occupant_id']])
                        -final_points[identity]))-center['slots'][i]['length']) for i in occupied]
        angular_errors = []
        for i,j in combinations(occupied,2):
            expected_angle = math.degrees(math.atan2(float(np.linalg.norm(np.cross(directions[i],directions[j]))),
                                                     float(directions[i]@directions[j])))
            angle = math.degrees(math.atan2(float(np.linalg.norm(np.cross(after[i],after[j]))),
                                            float(after[i]@after[j])))
            angular_errors.append(abs(angle-expected_angle))
        protected = undetermined = 0
        for triple in combinations(occupied, 3):
            expected = float(np.linalg.det(directions[list(triple)]))
            if abs(expected) <= 1e-8:continue
            old = float(np.linalg.det([before[i] for i in triple]))
            new = float(np.linalg.det([after[i] for i in triple]))
            if abs(old) <= 1e-8:
                undetermined += 1
            else:
                if old*expected < 0:
                    raise ValueError('位点顺序与源结构的空间手性不一致，请先明确重排位点，未自动反转结构')
                protected += 1
                if abs(new) <= 1e-8 or old*new <= 0:
                    raise ValueError('距离整理改变了源几何位点的空间手性，结果已拒绝')
            if abs(new) > 1e-8 and new*expected < 0:
                raise ValueError('距离整理结果与已声明位点的空间手性不一致，结果已拒绝')
        observations.append(dict(center_id=identity, geometry=center['geometry'],
            protected_triples=protected, source_undetermined_triples=undetermined,
            source_direction_rank=int(np.linalg.matrix_rank(list(before.values()), tol=1e-8)),
            handedness_preserved=True, source_hand_defined=protected>0, physical_stereo_assignment=False,
            max_radial_error_angstrom=max(radial_errors,default=0.),radial_tolerance_angstrom=TOLERANCES['B'],
            max_angle_error_degree=max(angular_errors,default=0.),angle_tolerance_degree=TOLERANCES['A'],
            targets_satisfied=all(e<=TOLERANCES['B'] for e in radial_errors)
                and all(e<=TOLERANCES['A'] for e in angular_errors)))
    return observations


def geometry_distance_references(graph):
    """Use declared lengths and catalog angles; infer no metal bond length."""
    from itertools import combinations
    centers = normalize_centers(graph.get('geometry_centers', []), graph)
    require_complete(dict(geometry_centers=centers))
    observations = geometry_center_observations(centers, graph)
    references = []
    for center in centers:
        directions = np.asarray(CATALOG[center['geometry']]['directions'])
        for i, slot in enumerate(center['slots']):
            references.append(dict(kind='center_distance', center_id=center['center_id'], sites=[i],
                atom_ids=[center['center_id'], slot['occupant_id']], target_angstrom=slot['length']))
        for i, j in combinations(range(len(center['slots'])), 2):
            a, b = center['slots'][i], center['slots'][j]
            distance = float(np.linalg.norm(a['length']*directions[i]-b['length']*directions[j]))
            if not math.isfinite(distance) or distance <= 1e-9:
                raise ValueError('已声明几何位点的距离参考退化，未进行整理')
            references.append(dict(kind='site_pair_distance', center_id=center['center_id'], sites=[i,j],
                atom_ids=[a['occupant_id'], b['occupant_id']], target_angstrom=distance))
    return dict(centers=centers, pair_references=references, source_center_observations=observations,
        catalog_references={c['geometry']:copy.deepcopy(CATALOG[c['geometry']]) for c in centers})


def port_descriptors(graph):
    result = []
    for center in normalize_centers(graph.get('geometry_centers', []), graph):
        frame = effective_frame(center, graph)
        atom = graph['atoms'][graph['atom_ids'].index(center['center_id'])]
        origin = np.array([atom[k] for k in ('x', 'y', 'z')])
        for index, (slot, vector) in enumerate(zip(center['slots'], CATALOG[center['geometry']]['directions'])):
            direction = frame@np.asarray(vector)
            result.append(dict(center_id=center['center_id'], site=index,
                port_id=center['center_id']+'/'+str(index), direction=direction.tolist(),
                position=(origin+slot['length']*direction).tolist(), **slot))
    return result


def _axis_rotation(axis, degrees):
    x, y, z = _unit(axis)
    skew = np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])
    angle = math.radians(degrees)
    return np.eye(3)+math.sin(angle)*skew+(1-math.cos(angle))*(skew@skew)


def _fragment(spec):
    """Independent complete ligand geometry; the host molecule is untouched."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    try:
        from .molecular_backend import FRAGMENTS
        from .research import ELEMENTS
    except ImportError:
        from molecular_backend import FRAGMENTS
        from research import ELEMENTS
    kind = spec.get('type')
    if kind == 'atom':
        element = spec.get('element')
        charge = spec.get('charge', 0)
        isotope = spec.get('isotope', 0)
        if element not in ELEMENTS or type(charge) is not int or not -8 <= charge <= 8:
            raise ValueError('请明确接入原子的元素和整数形式电荷')
        try:from .electronic_masses import nuclide_mass
        except ImportError:from electronic_masses import nuclide_mass
        nuclide_mass(element,isotope)
        atom = Chem.Atom(element)
        atom.SetFormalCharge(charge)
        atom.SetIsotope(isotope)
        atom.SetNoImplicit(not spec.get('add_hydrogens', False))
        rw = Chem.RWMol()
        rw.AddAtom(atom)
        rw.AddConformer(Chem.Conformer(1))
        return rw.GetMol(), 0, None
    if kind == 'ligand' and spec.get('name') in LIGANDS:
        _, smiles, root = LIGANDS[spec['name']]
        dummy = None
    elif kind == 'fragment' and spec.get('name') in FRAGMENTS:
        smiles = FRAGMENTS[spec['name']][1]
        root = None
        dummy = 0
    else:
        raise ValueError('请选择明确的原子、片段或配体')
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if mol.GetNumAtoms() == 1:
        mol.AddConformer(Chem.Conformer(1))
    else:
        params = AllChem.ETKDGv3()
        params.randomSeed = 20261105
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise ValueError('接入片段的独立三维构建失败')
    if dummy is not None:
        dummy = next(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0)
        root = mol.GetAtomWithIdx(dummy).GetNeighbors()[0].GetIdx()
    return mol, root, dummy


def _open_direction(mol, root, dummy=None):
    xyz = np.array(mol.GetConformer().GetPositions())
    if dummy is not None:
        return _unit(xyz[dummy]-xyz[root])
    vectors = [_unit(xyz[n.GetIdx()]-xyz[root]) for n in mol.GetAtomWithIdx(root).GetNeighbors()]
    if not vectors:
        return np.array([1., 0., 0.])
    direction = -np.sum(vectors, axis=0)
    if np.linalg.norm(direction) < 1e-8:
        raise ValueError('所选连接原子的空方向退化；请提供明确的接入片段或调整配体几何')
    return _unit(direction)


def _add_connection(rw, center, root, bond):
    from rdkit import Chem
    if bond in {'in', 'out'}:
        a, b = (root, center) if bond == 'in' else (center, root)
        rw.AddBond(a, b, Chem.BondType.DATIVE)
    else:
        rw.AddBond(center, root, {'1': Chem.BondType.SINGLE, '2': Chem.BondType.DOUBLE,
                                '3': Chem.BondType.TRIPLE}[bond])


def _protect(before, after, frozen, constraints):
    ids = before['atom_ids']
    old = {identity: np.array([a[k] for k in ('x', 'y', 'z')]) for identity, a in zip(ids, before['atoms'])}
    new_ids = after['atom_ids']
    xyz = [[a[k] for k in ('x', 'y', 'z')] for a in after['atoms']]
    for identity in frozen:
        if identity not in old or identity not in new_ids or np.linalg.norm(np.asarray(xyz[new_ids.index(identity)])-old[identity]) > 1e-10:
            raise ValueError('几何操作会移动或删除冻结原子，未采用结果')
    if any(not row['satisfied'] for row in constraint_observations(xyz, new_ids, constraints)):
        raise ValueError('几何操作不满足当前内坐标约束，未采用结果')


def execute(request):
    from rdkit import Chem
    try:
        from .molecular_backend import _molecule, _ids, _id, describe, _expanded_hydrogen_options
        from .molecular_geometry import normalize_constraints
        from .molecular_drawing import _layout
    except ImportError:
        from molecular_backend import _molecule, _ids, _id, describe, _expanded_hydrogen_options
        from molecular_geometry import normalize_constraints
        from molecular_drawing import _layout
    mol = _molecule(request) if request.get('molblock') else Chem.Mol()
    if not mol.GetNumConformers():
        mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()))
    before = _graph(mol)
    ids = before['atom_ids']
    centers = normalize_centers(request.get('geometry_centers', []), before)
    constraints = normalize_constraints(request.get('internal_constraints', []), ids)
    frozen = request.get('frozen_ids', [])
    protected = set(frozen) | set(request.get('protected_ids', []))
    protected.update(identity for row in constraints for identity in row['atom_ids'])
    if any(identity not in ids for identity in protected):
        raise ValueError('保护原子的身份与源结构不符')
    action = request.get('action')
    rw = Chem.RWMol(mol)
    selected_center = request.get('center_id')
    active = selected_center
    if action in {'create', 'bind'}:
        geometry = request.get('geometry')
        if geometry not in CATALOG:
            raise ValueError('请选择明确的初始几何')
        if action == 'create':
            fragment, _, _ = _fragment(dict(type='atom', element=request.get('element'),
                charge=request.get('charge'), isotope=request.get('isotope', 0)))
            point = request.get('position', [0., 0., 0.])
            if not isinstance(point, list) or len(point) != 3:
                raise ValueError('请明确中心的三维位置')
            point = [_number(v, -10000., 10000., '中心位置须为有限的 Å 坐标') for v in point]
            if any(math.dist(point, [a[k] for k in ('x', 'y', 'z')]) < .2 for a in before['atoms']):
                raise ValueError('新中心与已有原子重合，请指定其他位置')
            atom = Chem.Atom(fragment.GetAtomWithIdx(0))
            active = _id()
            atom.SetProp('_MolCpmpassId', active)
            index = rw.AddAtom(atom)
            rw.GetConformer().SetAtomPosition(index, point)
        else:
            if active not in ids:
                raise ValueError('请选择要定义几何的中心原子')
            atom = rw.GetAtomWithIdx(ids.index(active))
            if atom.GetNumImplicitHs()+atom.GetNumExplicitHs():
                raise ValueError('绑定几何位点前需明确显式氢；不能静默移除隐含的氢')
        new = dict(center_id=active, geometry=geometry,
                   frame=request.get('frame', np.eye(3).tolist()), slots=copy.deepcopy(request.get('slots')))
        centers = [c for c in centers if c['center_id'] != active]+[new]
        centers = normalize_centers(centers, _graph(rw))
    else:
        center = next((c for c in centers if c['center_id'] == selected_center), None)
        if center is None:
            raise ValueError('请先选择已定义几何的中心')
        index = ids.index(selected_center)
        frame = effective_frame(center, before)
        center['frame'] = frame.tolist()
        origin = np.array(rw.GetConformer().GetAtomPosition(index))
        directions = np.asarray(CATALOG[center['geometry']]['directions'])@frame.T
        if action == 'clear':
            centers.remove(center)
        elif action == 'fill_hydrogens':
            sites = [i for i,slot in enumerate(center['slots'])
                     if slot['occupant_id'] is None and slot['bond']=='1']
            if not sites:
                raise ValueError('没有可用氢封端的单键空位；多键和配位位点需明确接入原子或配体')
            result = None
            for site in sites:
                values = dict(request, action='attach', site=site,
                    length=request.get('length',center['slots'][site]['length']), attachment=dict(type='atom',element='H',charge=0))
                if result is not None:
                    values.update(molblock=result['molblock'],atom_ids=result['atom_ids'],
                        **_expanded_hydrogen_options(request,result),
                        coordinates=[[a[k] for k in ('x','y','z')] for a in result['atoms']],
                        layout2d=result['layout2d'],
                        geometry_centers=result['geometry_centers'])
                result = execute(values)
            result['geometry_edit']['action'] = 'fill_hydrogens'
            result['coordinate_provenance']['action'] = 'fill_hydrogens'
            return result
        elif action == 'attach':
            site = request.get('site')
            if type(site) is not int or not 0 <= site < len(center['slots']):
                raise ValueError('请选择一个几何位点')
            slot = center['slots'][site]
            if slot['bond'] == '1.5':
                raise ValueError('芳香位点需对应完整环内的真实芳香连接，不能用单端接入制造孤立芳香键；请先构建完整环再读取连接')
            length = _number(request.get('length'), .2, 10., '构建键长须为 0.2–10 Å')
            twist = _number(request.get('twist', 0.), -180., 180., '接入转角须为 −180–180°')
            old = slot['occupant_id']
            if old is not None:
                atom = rw.GetAtomWithIdx(ids.index(old))
                if (atom.GetSymbol() != 'H' or atom.GetDegree() != 1 or atom.GetIsotope()
                        or atom.GetFormalCharge() or atom.GetNumRadicalElectrons() or old in protected):
                    raise ValueError('位点已占用；仅可明确替换未保护、未标记的普通末端氢')
                rw.RemoveAtom(ids.index(old))
                ids = _ids(rw)
                index = ids.index(selected_center)
            target = origin+length*directions[site]
            spec = request.get('attachment', {})
            if spec.get('type') == 'selected':
                identity = spec.get('atom_id')
                if identity not in ids or identity == selected_center:
                    raise ValueError('请选择现有配体的连接原子')
                root = ids.index(identity)
                group = _component(rw, root)
                if index in group:
                    raise ValueError('该配体已与中心相连；不能单端拉扯闭环或螯合结构，需多端口配位编辑')
                vector = _open_direction(rw, root)
                rotation = _axis_rotation(directions[site], twist)@_rotation([vector], [-directions[site]])
                start = np.array(rw.GetConformer().GetAtomPosition(root))
                for i in group:
                    point = np.array(rw.GetConformer().GetAtomPosition(i))
                    rw.GetConformer().SetAtomPosition(i, (rotation@(point-start)+target).tolist())
                for other in centers:
                    if other['center_id'] in {ids[i] for i in group}:
                        other['frame'] = (rotation@np.asarray(other['frame'])).tolist()
            else:
                fragment, root, dummy = _fragment(spec)
                if dummy is not None and slot['bond'] != '1':
                    raise ValueError('此片段的单键端口不能静默改为多键或配位键；请选择相应原子或配体')
                vector = _open_direction(fragment, root, dummy)
                rotation = _axis_rotation(directions[site], twist)@_rotation([vector], [-directions[site]])
                xyz = np.asarray(fragment.GetConformer().GetPositions())
                points = (xyz-xyz[root])@rotation.T+target
                for atom in fragment.GetAtoms():
                    atom.SetProp('_MolCpmpassId', _id())
                identity = fragment.GetAtomWithIdx(root).GetProp('_MolCpmpassId')
                offset = rw.GetNumAtoms()
                rw = Chem.RWMol(Chem.CombineMols(rw.GetMol(), fragment))
                for i, point in enumerate(points):
                    rw.GetConformer().SetAtomPosition(offset+i, point.tolist())
                if dummy is not None:
                    rw.RemoveAtom(offset+dummy)
                root = _ids(rw).index(identity)
            _add_connection(rw, index, root, slot['bond'])
            rw.GetAtomWithIdx(index).SetNumRadicalElectrons(0)
            slot.update(occupant_id=identity, length=length)
        elif action == 'reorient':
            occupants = request.get('occupants')
            current = [s['occupant_id'] for s in center['slots']]
            if (not isinstance(occupants, list) or len(occupants) != len(current)
                    or sorted(i for i in occupants if i is not None) != sorted(i for i in current if i is not None)):
                raise ValueError('重新分配位点必须保留全部现有配体身份')
            groups = []
            targets = []
            lengths = request.get('lengths',[slot['length'] for slot in center['slots']])
            if not isinstance(lengths,list) or len(lengths)!=len(center['slots']):
                raise ValueError('重排键长与位点数不匹配')
            lengths = [_number(value,.2,10.,'构建键长须为 0.2–10 Å') for value in lengths]
            for site, identity in enumerate(occupants):
                if identity is None:
                    continue
                root = ids.index(identity)
                group = _component(rw, root, omitted_atom=index)
                neighbors = {a.GetIdx() for a in rw.GetAtomWithIdx(index).GetNeighbors()}
                if len(group & neighbors)>1 or any(group & previous for previous in groups):
                    raise ValueError('多个位点属于同一闭环或螯合配体，不能分别刚体重排')
                groups.append(group)
                start = np.array(mol.GetConformer().GetAtomPosition(root))-origin
                length = float(np.linalg.norm(start)) if request.get('preserve_lengths', True) else lengths[site]
                rotation = _rotation([start], [directions[site]])
                for i in group:
                    vector = np.array(mol.GetConformer().GetAtomPosition(i))-origin
                    point = rotation@(vector-start)+origin+length*directions[site]
                    rw.GetConformer().SetAtomPosition(i, point.tolist())
                targets.append((site, identity, length))
                for other in centers:
                    if other['center_id'] in {ids[i] for i in group}:
                        other['frame'] = (rotation@np.asarray(other['frame'])).tolist()
            for slot in center['slots']:
                slot['occupant_id'] = None
            for site, identity, length in targets:
                center['slots'][site].update(occupant_id=identity, length=length)
        else:
            raise ValueError('未知几何位点操作')
    if not 1 <= rw.GetNumAtoms() <= 500:
        raise ValueError('建模入口接受 1–500 个原子')
    candidate = rw.GetMol()
    sanitize_connections(candidate)
    if action == 'attach' and request.get('attachment', {}).get('add_hydrogens'):
        candidate = Chem.AddHs(candidate, addCoords=True)
    if candidate.GetNumAtoms() > 500:
        raise ValueError('补氢后超过 500 个原子')
    candidate_ids = _ids(candidate)
    for identity in frozen:
        if identity in candidate_ids:
            i, j = candidate_ids.index(identity), before['atom_ids'].index(identity)
            point = [before['atoms'][j][key] for key in ('x', 'y', 'z')]
            if np.linalg.norm(np.array(candidate.GetConformer().GetAtomPosition(i))-point) <= 1e-10:
                candidate.GetConformer().SetAtomPosition(i, point)
    old_points = {identity: [a[key] for key in ('x','y','z')] for identity,a in zip(before['atom_ids'],before['atoms'])}
    xyz = np.array(candidate.GetConformer().GetPositions())
    changed = {i for i,identity in enumerate(candidate_ids) if identity not in old_points
               or np.linalg.norm(xyz[i]-old_points[identity])>1e-10}
    for i in range(len(xyz)):
        if any((i in changed or j in changed) and np.linalg.norm(xyz[i]-xyz[j])<.15 for j in range(i)):
            raise ValueError('接入或重排造成原子坐标严重重合，请调整构建键长或接入转角')
    candidate.GetConformer().Set3D(True)
    metadata_only = action in {'bind', 'clear'}
    provenance = request.get('coordinate_provenance') if metadata_only else None
    if not isinstance(provenance, dict):
        provenance = (dict(kind='existing_geometry', coordinates_changed=False) if metadata_only
                      else dict(kind='geometry_sites', optimized=False, action=action))
    preparation = request.get('preparation_state') if metadata_only else 'geometric_construction_not_optimized'
    result = describe(candidate, preparation_state=preparation or 'existing_geometry',
        active_atom_id=active, coordinate_provenance=copy.deepcopy(provenance))
    if action!='reorient':
        # Keep the user's existing drawing fixed. New connected fragments use
        # the new depiction's local offsets from an already anchored atom.
        positions=_layout(mol,request)
        generated=dict(zip(result['atom_ids'],result['layout2d']))
        pending={identity for identity in result['atom_ids'] if identity not in positions}
        while pending:
            advanced=False
            for identity in list(pending):
                atom=candidate.GetAtomWithIdx(result['atom_ids'].index(identity))
                host=next((candidate_ids[n.GetIdx()] for n in atom.GetNeighbors()
                           if candidate_ids[n.GetIdx()] in positions),None)
                if host is not None:
                    positions[identity]=[positions[host][k]+generated[identity][k]-generated[host][k] for k in (0,1)]
                    pending.remove(identity);advanced=True
            if not advanced:
                identity=min(pending,key=result['atom_ids'].index)
                positions[identity]=generated[identity];pending.remove(identity)
        result['layout2d']=[positions[identity] for identity in result['atom_ids']]
    _protect(before, result, frozen, constraints)
    result['geometry_centers'] = normalize_centers(centers, result)
    result['internal_constraints'] = constraints
    result['removed_atom_ids'] = [identity for identity in before['atom_ids'] if identity not in result['atom_ids']]
    result['geometry_edit'] = dict(action=action, center_id=active,
        coordinates_changed=bool(changed or len(candidate_ids)!=len(before['atom_ids'])),
        open_sites=sum(s['occupant_id'] is None for c in result['geometry_centers'] for s in c['slots']))
    return result
