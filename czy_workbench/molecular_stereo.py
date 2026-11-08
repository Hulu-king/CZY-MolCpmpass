"""Explicit stereo construction with real coordinates and independent depiction.

Local edits use proper rigid branch rotations. Explicit ring/cage rebuilding
uses a separate non-rigid contract with real force-field convergence, frozen
coordinates and internal equalities; it is never a silent local-edit fallback.
Neither construction path establishes experimental configurational stability.
"""
from itertools import combinations
import math

import numpy as np
try:from .molecular_bonds import is_covalent_single
except ImportError:from molecular_bonds import is_covalent_single


def _volume(points, center):
    points = np.asarray(points, dtype=float)
    anchor = points[3] if len(points) == 4 else np.asarray(center, dtype=float)
    return float(np.linalg.det(points[:3] - anchor))


def improper_stereo_observations(source, candidate, identities, before, after):
    """Fresh label deltas and labelled local volumes are separate observations.

    A whole-body reflection reverses local orientation, but pseudoasymmetric
    CIP labels need not swap. A partial reflection can change a neighboring
    center or boundary double bond without moving its central atoms.
    """
    from rdkit import Chem
    first = source.GetConformer().GetPositions()
    last = candidate.GetConformer().GetPositions()
    atom_changes = [dict(atom_id=identity, atom_index=identities.index(identity)+1,
                         before=before['centers'].get(identity), after=after['centers'].get(identity))
                    for identity in sorted(set(before['centers']) | set(after['centers']))
                    if before['centers'].get(identity) != after['centers'].get(identity)]
    old_bonds = {(a,b):label for a,b,label in before['double_bonds']}
    new_bonds = {(a,b):label for a,b,label in after['double_bonds']}
    bond_changes = [dict(atom_ids=[identities[a],identities[b]], before=old_bonds.get((a,b)),
                         after=new_bonds.get((a,b))) for a,b in sorted(set(old_bonds) | set(new_bonds))
                    if old_bonds.get((a,b)) != new_bonds.get((a,b))]
    centers = {identities.index(identity) for identity in set(before['centers']) | set(after['centers'])}
    for mol in (source, candidate):
        centers.update(item.centeredOn for item in Chem.FindPotentialStereo(Chem.Mol(mol), cleanIt=False,
                       flagPossible=True) if str(item.type)=='Atom_Tetrahedral')
    observations = []
    for index in sorted(centers):
        neighbors = sorted((a.GetIdx() for a in source.GetAtomWithIdx(index).GetNeighbors()),
                           key=lambda i: identities[i])
        row = dict(atom_id=identities[index], neighbor_atom_ids=[identities[i] for i in neighbors],
                   CIP_before=before['centers'].get(identities[index]),
                   CIP_after=after['centers'].get(identities[index]))
        if len(neighbors) in (3,4):
            old, new = _volume(first[neighbors], first[index]), _volume(last[neighbors], last[index])
            old_hand = (1 if old>0 else -1) if abs(old)>1e-8 else None
            new_hand = (1 if new>0 else -1) if abs(new)>1e-8 else None
            row.update(volume_before_angstrom3=old, volume_after_angstrom3=new,
                       labelled_hand_before=old_hand, labelled_hand_after=new_hand,
                       hand_detection_tolerance_angstrom3=1e-8)
        else:
            row['local_geometry_scope'] = 'not_a_three_or_four_neighbor_tetrahedral_volume'
        observations.append(row)
    return dict(source_stereochemistry=before, result_stereochemistry=after,
                atom_CIP_changes=atom_changes, double_bond_stereo_changes=bond_changes,
                double_bond_label_representation='RDKit_3D_bond_stereo_enum',
                local_handedness=observations, physical_stereo_validation=False)


def depiction_wedges(result):
    """Derive wedge directions from the actual 3D parity in the current layout.

    Neighbor order is the same in both determinants; it does not use CIP rank
    as an orientation shortcut. Moving a 2D layout point never changes the
    underlying three-dimensional stereoisomer.
    """
    atoms = result.get('atoms', [])
    layout = result.get('layout2d', [])
    if len(layout) != len(atoms):
        return {}
    coordinates = np.array([[a[k] for k in ('x', 'y', 'z')] for a in atoms])
    projected = np.array([[p[0], p[1], 0.] for p in layout])
    identities = result.get('atom_ids', [])
    preferences = {p['center_id']: p['neighbor_id']
                   for p in result.get('stereo_bond_preferences', [])}
    adjacency = {i: [] for i in range(len(atoms))}
    single = set()
    for bond in result.get('bonds', []):
        a, b = bond['a'] - 1, bond['b'] - 1
        adjacency[a].append(b)
        adjacency[b].append(a)
        if is_covalent_single(bond):
            single.add(frozenset((a, b)))
    centers = {c['atom'] - 1 for c in result.get('stereocenters', [])
               if c.get('CIP') in {'R', 'S', 'r', 's'}}
    wedges = {}
    for center in sorted(centers):
        neighbors = sorted(adjacency.get(center, []))
        if len(neighbors) not in {3, 4}:
            continue
        actual = _volume(coordinates[neighbors], coordinates[center])
        preferred = preferences.get(identities[center]) if identities else None
        candidates = sorted(neighbors, key=lambda i: (
            identities[i] != preferred if identities else True,
            i in centers, atoms[i]['element'] == 'H', i))
        for neighbor in candidates:
            key = frozenset((center, neighbor))
            if key not in single or key in wedges:
                continue
            points = projected[neighbors].copy()
            points[neighbors.index(neighbor), 2] = 1.
            drawn = _volume(points, projected[center])
            if abs(drawn) < 1e-8 or abs(actual) < 1e-8:
                continue
            wedges[key] = dict(center=center, neighbor=neighbor,
                               style='wedge' if actual * drawn > 0 else 'dash')
            break
    return wedges


def validate_preferences(preferences, identities, bonds):
    if not isinstance(preferences, list) or len(preferences) > len(identities):
        raise ValueError('立体键绘图偏好格式无效')
    singles = {frozenset((identities[b['a'] - 1], identities[b['b'] - 1]))
               for b in bonds if is_covalent_single(b)}
    seen = set()
    for item in preferences:
        if not isinstance(item, dict) or set(item) != {'center_id', 'neighbor_id'}:
            raise ValueError('立体键绘图偏好格式无效')
        center, neighbor = item['center_id'], item['neighbor_id']
        if (not isinstance(center, str) or not isinstance(neighbor, str)
                or center in seen or frozenset((center, neighbor)) not in singles):
            raise ValueError('立体键与当前原子身份或单键不匹配')
        seen.add(center)
    return [dict(item) for item in preferences]


def _assign(mol):
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    for item in list(mol.GetAtoms()) + list(mol.GetBonds()):
        if item.HasProp('_CIPCode'):
            item.ClearProp('_CIPCode')
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    atoms = {a.GetIdx(): a.GetProp('_CIPCode') for a in mol.GetAtoms()
             if a.HasProp('_CIPCode')}
    bonds = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))): b.GetProp('_CIPCode')
             for b in mol.GetBonds() if b.HasProp('_CIPCode')}
    return atoms, bonds


def _component(mol, start, omitted_atom=None, omitted_bond=None):
    found, pending = set(), [start]
    while pending:
        index = pending.pop()
        if index in found or index == omitted_atom:
            continue
        found.add(index)
        for atom in mol.GetAtomWithIdx(index).GetNeighbors():
            other = atom.GetIdx()
            if omitted_bond is not None and frozenset((index, other)) == omitted_bond:
                continue
            if other not in found:
                pending.append(other)
    return found


def _rotation(source, target):
    """Proper rotation taking one or two rooted bond vectors to their targets."""
    source, target = np.asarray(source), np.asarray(target)
    if len(source) == 1:
        u, v = source[0], target[0]
        u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
        axis = np.cross(u, v)
        cosine = float(np.clip(u @ v, -1., 1.))
        if np.linalg.norm(axis) < 1e-10:
            if cosine > 0:
                return np.eye(3)
            basis = np.eye(3)[np.argmin(np.abs(u))]
            axis = np.cross(u, basis)
            axis /= np.linalg.norm(axis)
            return 2 * np.outer(axis, axis) - np.eye(3)
        sine = np.linalg.norm(axis)
        axis /= sine
        skew = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]],
                         [-axis[1], axis[0], 0]])
        return np.eye(3) + sine * skew + (1 - cosine) * (skew @ skew)
    u, _, vt = np.linalg.svd(source.T @ target)
    correction = np.diag([1., 1., np.linalg.det(vt.T @ u.T)])
    rotation = vt.T @ correction @ u.T
    if np.max(np.abs(source @ rotation.T - target)) > 1e-8:
        raise ValueError('当前支链不能通过刚体转动保持连接几何')
    return rotation


def _candidate(mol, coordinates, original, frozen, constraints, identities):
    from rdkit import Chem
    try:
        from .molecular_geometry import constraint_observations
    except ImportError:
        from molecular_geometry import constraint_observations
    for index in frozen:
        if np.linalg.norm(coordinates[index] - original[index]) > 1e-9:
            return None
        coordinates[index] = original[index]
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if abs(np.linalg.norm(coordinates[a] - coordinates[b])
               - np.linalg.norm(original[a] - original[b])) > 1e-8:
            return None
    if constraints and any(not r['satisfied'] for r in
                           constraint_observations(coordinates.tolist(), identities, constraints)):
        return None
    result = Chem.Mol(mol)
    for index, point in enumerate(coordinates):
        result.GetConformer().SetAtomPosition(index, point)
    return result


def _atom_candidates(mol, center, original):
    neighbors = sorted(a.GetIdx() for a in mol.GetAtomWithIdx(center).GetNeighbors())
    origin = original[center]
    vectors = original[neighbors] - origin
    if np.min(np.linalg.norm(vectors, axis=1)) < 1e-6:
        raise ValueError('手性中心有重合原子，请先调整几何')
    volume = _volume(original[neighbors], origin)
    if abs(volume) < 1e-7:
        # A planar drawing needs an out-of-plane construction, not a mirror
        # of the same plane. Rotate a detachable branch; do not optimize it.
        for neighbor in neighbors:
            group = _component(mol, neighbor, omitted_atom=center)
            if group.intersection(neighbors) != {neighbor}:
                continue
            others = [i for i in neighbors if i != neighbor]
            normal = np.cross(original[others[0]] - origin, original[others[1]] - origin)
            if np.linalg.norm(normal) < 1e-8:
                continue
            normal /= np.linalg.norm(normal)
            vector = original[neighbor] - origin
            for sign in [-1., 1.]:
                target = vector * math.cos(math.pi / 6) + sign * normal * np.linalg.norm(vector) * .5
                rotation = _rotation([vector], [target])
                points = original.copy()
                indices = sorted(group)
                points[indices] = (points[indices] - origin) @ rotation.T + origin
                yield points, 'out_of_plane_branch_rotation'
        return
    for fixed in combinations(neighbors, 2):
        normal = np.cross(original[fixed[0]] - origin, original[fixed[1]] - origin)
        if np.linalg.norm(normal) < 1e-8:
            continue
        normal /= np.linalg.norm(normal)
        moved = set(neighbors) - set(fixed)
        groups = {_group_key(_component(mol, n, omitted_atom=center)) for n in moved}
        if any(set(group).intersection(fixed) for group in groups):
            continue
        points = original.copy()
        for group in groups:
            roots = sorted(set(group).intersection(moved))
            vectors = original[roots] - origin
            targets = vectors - 2 * np.outer(vectors @ normal, normal)
            rotation = _rotation(vectors, targets)
            indices = list(group)
            points[indices] = (points[indices] - origin) @ rotation.T + origin
        yield points, 'proper_branch_rotations'


def _group_key(group):
    return tuple(sorted(group))


def execute(request):
    if request.get('action')=='rebuild':
        return rebuild(request)
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    try:
        from .molecular_backend import _molecule, _ids, describe
        from .molecular_geometry import normalize_constraints
    except ImportError:
        from molecular_backend import _molecule, _ids, describe
        from molecular_geometry import normalize_constraints
    mol = _molecule(request)
    identities = _ids(mol)
    selected = request.get('selected_ids', [])
    if (not isinstance(selected, list) or any(not isinstance(i, str) for i in selected)
            or len(set(selected)) != len(selected)
            or any(i not in identities for i in selected)):
        raise ValueError('请选择当前分子中的原子')
    frozen_ids = request.get('frozen_ids', [])
    if not isinstance(frozen_ids, list) or any(i not in identities for i in frozen_ids):
        raise ValueError('冻结原子身份无效')
    frozen = [identities.index(i) for i in frozen_ids]
    constraints = normalize_constraints(request.get('internal_constraints', []), identities)
    original = np.array(mol.GetConformer().GetPositions())
    before_atoms, before_bonds = _assign(mol)
    potential = Chem.FindPotentialStereo(mol, cleanIt=False, flagPossible=True)
    action = request.get('action')
    target = request.get('configuration')
    preferences = validate_preferences(request.get('stereo_bond_preferences', []), identities,
                                      describe(Chem.Mol(mol))['bonds'])
    layout = request.get('layout2d')
    if layout is not None:
        if (not isinstance(layout, list) or len(layout) != len(identities)
                or any(not isinstance(p, (list, tuple)) or len(p) != 2 for p in layout)
                or not np.isfinite(np.asarray(layout, dtype=float)).all()):
            raise ValueError('二维绘图坐标无效')
    center, edge = None, None
    if action == 'wedge':
        center_id, neighbor_id = request.get('center_id'), request.get('neighbor_id')
        if center_id not in identities or neighbor_id not in identities or center_id == neighbor_id:
            raise ValueError('请从手性中心拖向相邻原子')
        center, neighbor = identities.index(center_id), identities.index(neighbor_id)
        bond = mol.GetBondBetweenAtoms(center, neighbor)
        style = request.get('style')
        if bond is None or bond.GetBondTypeAsDouble() != 1. or style not in {'wedge', 'dash'}:
            raise ValueError('实楔或虚楔需要明确的相邻单键')
        if layout is None:
            raise ValueError('绘制立体键需要二维排布')
        plane = Chem.RWMol(mol)
        for atom in plane.GetAtoms():
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            if atom.HasProp('_CIPCode'):
                atom.ClearProp('_CIPCode')
        for item in plane.GetBonds():
            item.SetBondDir(Chem.BondDir.NONE)
        plane.RemoveBond(center, neighbor)
        plane.AddBond(center, neighbor, Chem.BondType.SINGLE)
        plane = plane.GetMol()
        conf = plane.GetConformer()
        conf.Set3D(False)
        for i, point in enumerate(layout):
            conf.SetAtomPosition(i, [float(point[0]), float(point[1]), 0.])
        plane.GetBondBetweenAtoms(center, neighbor).SetBondDir(
            Chem.BondDir.BEGINWEDGE if style == 'wedge' else Chem.BondDir.BEGINDASH)
        Chem.AssignChiralTypesFromBondDirs(plane, replaceExistingTags=True)
        Chem.AssignStereochemistry(plane, cleanIt=True, force=True)
        rdCIPLabeler.AssignCIPLabels(plane)
        atom = plane.GetAtomWithIdx(center)
        target = atom.GetProp('_CIPCode') if atom.HasProp('_CIPCode') else None
        selected = [center_id]
        preferences = [p for p in preferences if p['center_id'] != center_id]
        preferences.append(dict(center_id=center_id, neighbor_id=neighbor_id))
    if action in {'atom', 'wedge'}:
        if len(selected) != 1 or target not in {'R', 'S', 'r', 's'}:
            raise ValueError('请选择一个可指定 R/S 的四面体手性中心')
        center = identities.index(selected[0])
        if not any(s.centeredOn == center and str(s.type) == 'Atom_Tetrahedral' for s in potential):
            raise ValueError('此原子不是可指定 R/S 的四面体手性中心')
        if mol.GetAtomWithIdx(center).GetDegree() not in {3, 4}:
            raise ValueError('此手性中心的配位形式需要专门建模')
        candidates = [(original.copy(), 'already_requested_configuration')]
        if before_atoms.get(center) != target:
            candidates = _atom_candidates(mol, center, original)
    elif action == 'double':
        if len(selected) != 2 or target not in {'E', 'Z'}:
            raise ValueError('请选择双键的两个原子及 E/Z 构型')
        a, b = [identities.index(i) for i in selected]
        bond = mol.GetBondBetweenAtoms(a, b)
        if bond is None or not any(s.centeredOn == bond.GetIdx() and str(s.type) == 'Bond_Double' for s in potential):
            raise ValueError('此键没有可指定的 E/Z 构型')
        edge = tuple(sorted((a, b)))
        candidates = [(original.copy(), 'already_requested_configuration')]
        if before_bonds.get(edge) != target:
            candidates = []
            axis = original[b] - original[a]
            if np.linalg.norm(axis) < 1e-6:
                raise ValueError('双键原子重合，请先调整几何')
            axis /= np.linalg.norm(axis)
            rotation = 2 * np.outer(axis, axis) - np.eye(3)
            for start, other in [(a, b), (b, a)]:
                group = _component(mol, start, omitted_bond=frozenset(edge))
                if other in group:
                    continue
                points = original.copy()
                indices = sorted(group)
                points[indices] = (points[indices] - original[a]) @ rotation.T + original[a]
                candidates.append((points, 'double_bond_branch_rotation'))
    else:
        raise ValueError('未知立体构型编辑操作')
    accepted = []
    for points, method in candidates:
        candidate = _candidate(mol, points, original, frozen, constraints, identities)
        if candidate is None:
            continue
        atoms, bonds = _assign(candidate)
        expected_atoms, expected_bonds = dict(before_atoms), dict(before_bonds)
        if center is not None:
            expected_atoms[center] = target
        else:
            expected_bonds[edge] = target
        if atoms != expected_atoms or bonds != expected_bonds:
            continue
        accepted.append((float(np.sum((points - original)**2)), candidate, method))
    if not accepted:
        raise ValueError('无法在保留冻结原子、约束和其他立体构型的条件下完成编辑；环或退化几何需先调整')
    _, candidate, method = min(accepted, key=lambda row: row[0])
    result = describe(candidate, preparation_state='stereochemistry_edited_not_optimized',
                      stereo_edit=dict(action=action, configuration=target, method=method),
                      coordinate_provenance=dict(kind='manual_stereochemistry',
                                                 configuration=target, method=method,
                                                 optimized=False),
                      stereo_bond_preferences=preferences)
    if center is not None and layout is not None:
        result['layout2d'] = [[float(v) for v in point] for point in layout]
    return result


def _graph_labels(mol):
    """Perceive requested graph tags without replacing them from old coordinates."""
    from rdkit.Chem import rdCIPLabeler
    for item in list(mol.GetAtoms())+list(mol.GetBonds()):
        if item.HasProp('_CIPCode'):item.ClearProp('_CIPCode')
    rdCIPLabeler.AssignCIPLabels(mol)
    atoms={a.GetIdx():a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
    bonds={tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))):b.GetProp('_CIPCode')
           for b in mol.GetBonds() if b.HasProp('_CIPCode')}
    return atoms,bonds


def _requested_graph(mol,targets,identities):
    """Resolve explicit CIP targets while keeping unselected local graph tags.

    Pseudoasymmetric descriptors are coupled: changing one decalin junction
    can relabel the other without inverting its local orientation. Only
    explicitly selected r/s centers may participate in the bounded search.
    """
    from itertools import product
    from rdkit import Chem
    if not isinstance(targets,list) or not 1<=len(targets)<=64:
        raise ValueError('请明确指定 1–64 个立体目标')
    potential=Chem.FindPotentialStereo(mol,cleanIt=False,flagPossible=True)
    tetra={s.centeredOn for s in potential if str(s.type)=='Atom_Tetrahedral'}
    double={s.centeredOn for s in potential if str(s.type)=='Bond_Double'}
    expected_atoms,expected_bonds={},{}
    for row in targets:
        if not isinstance(row,dict):raise ValueError('立体目标格式无效')
        selected=row.get('atom_ids');kind=row.get('kind');target=row.get('configuration')
        count={'atom':1,'double':2}.get(kind)
        if (not isinstance(selected,list) or len(selected)!=count
                or any(not isinstance(i,str) or i not in identities for i in selected) or len(set(selected))!=count):
            raise ValueError('立体目标的原子身份或顺序无效')
        indices=[identities.index(i) for i in selected]
        if kind=='atom':
            center=indices[0]
            if target not in {'R','S','r','s'} or center not in tetra or center in expected_atoms:
                raise ValueError('目标重复、构型无效或此原子不是可指定的四面体中心')
            expected_atoms[center]=target
        else:
            bond=mol.GetBondBetweenAtoms(*indices);edge=tuple(sorted(indices))
            if target not in {'E','Z'} or bond is None or bond.GetIdx() not in double or edge in expected_bonds:
                raise ValueError('目标重复或此键没有可指定的 E/Z；小于八元环不在当前后端的 E/Z 感知范围')
            expected_bonds[edge]=target
    candidate=Chem.Mol(mol)
    for bond in candidate.GetBonds():bond.SetBondDir(Chem.BondDir.NONE)
    for index,target in expected_atoms.items():
        atom=candidate.GetAtomWithIdx(index)
        if atom.GetChiralTag()==Chem.ChiralType.CHI_UNSPECIFIED:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        labels,_=_graph_labels(candidate)
        if labels.get(index)!=target:atom.InvertChirality()
    for edge,target in expected_bonds.items():
        bond=candidate.GetBondBetweenAtoms(*edge)
        if len(bond.GetStereoAtoms())!=2:
            a,b=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
            bond.SetStereoAtoms(next(n.GetIdx() for n in candidate.GetAtomWithIdx(a).GetNeighbors() if n.GetIdx()!=b),
                                next(n.GetIdx() for n in candidate.GetAtomWithIdx(b).GetNeighbors() if n.GetIdx()!=a))
        bond.SetStereo(Chem.BondStereo.STEREOTRANS)
        _,labels=_graph_labels(candidate)
        if labels.get(edge)!=target:bond.SetStereo(Chem.BondStereo.STEREOCIS)
    ambiguous=[i for i,target in expected_atoms.items() if target in {'r','s'}]
    if len(ambiguous)>8:
        raise ValueError('本次同时选择的 r/s 耦合目标超过 8 个，请分开指定；未修改结构')
    for inversions in product([False,True],repeat=len(ambiguous)):
        trial=Chem.Mol(candidate)
        for index,invert in zip(ambiguous,inversions):
            if invert:trial.GetAtomWithIdx(index).InvertChirality()
        atoms,bonds=_graph_labels(trial)
        if all(atoms.get(i)==target for i,target in expected_atoms.items()) and all(bonds.get(edge)==target for edge,target in expected_bonds.items()):
            return trial,expected_atoms,expected_bonds
    raise ValueError('所选 R/S 或 r/s 目标与当前连接及其他立体定义不兼容；未修改结构')


def _align_component(points,reference,anchors):
    moving=points[anchors];fixed=reference[anchors]
    if len(anchors)==1:return points-moving[0]+fixed[0]
    left,right=moving.mean(axis=0),fixed.mean(axis=0)
    u,_,vt=np.linalg.svd((moving-left).T@(fixed-right))
    rotation=vt.T@np.diag([1.,1.,np.linalg.det(vt.T@u.T)])@u.T
    return (points-left)@rotation.T+right


class _ComponentField:
    """Project an existing RDKit field into full coordinates for B/A/D equalities.

    Spectator fragments have zero field gradient and remain exactly frozen;
    cross-fragment user constraints still see the actual full coordinates.
    """
    def __init__(self,field,indices,count):self.field,self.indices,self.count=field,indices,count
    def CalcEnergy(self,coordinates):
        points=np.asarray(coordinates).reshape((-1,3))[self.indices]
        return self.field.CalcEnergy(tuple(points.ravel()))
    def CalcGrad(self,coordinates):
        points=np.asarray(coordinates).reshape((-1,3))[self.indices]
        result=np.zeros((self.count,3));result[self.indices]=np.asarray(self.field.CalcGrad(tuple(points.ravel()))).reshape((-1,3))
        return tuple(result.ravel())


def rebuild(request):
    """Explicit non-rigid stereo reconstruction; never a fallback for local edits."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    try:
        from .molecular_backend import _molecule,_ids,describe,_forcefield
        from .molecular_bonds import require_covalent_model
        from .molecular_coordination import require_complete
        from .molecular_constraints import minimize_equalities
        from .molecular_geometry import normalize_constraints,constraint_observations
    except ImportError:
        from molecular_backend import _molecule,_ids,describe,_forcefield
        from molecular_bonds import require_covalent_model
        from molecular_coordination import require_complete
        from molecular_constraints import minimize_equalities
        from molecular_geometry import normalize_constraints,constraint_observations
    require_complete(request)
    mol=_molecule(request);ids=_ids(mol);original=np.array(mol.GetConformer().GetPositions())
    if any(a.GetNumImplicitHs()+a.GetNumExplicitHs() for a in mol.GetAtoms()):
        raise ValueError('环与笼立体重建需先生成三维并补显式氢；此入口不静默增删原子')
    before_atoms,before_bonds=_assign(mol)
    graph,atom_targets,bond_targets=_requested_graph(mol,request.get('targets'),ids)
    frozen=request.get('frozen_ids',[])
    if not isinstance(frozen,list) or any(not isinstance(i,str) or i not in ids for i in frozen) or len(set(frozen))!=len(frozen):
        raise ValueError('冻结原子身份无效')
    rows=normalize_constraints(request.get('internal_constraints',[]),ids)
    count=request.get('count',8);steps=request.get('max_steps',500);seed=request.get('seed',20261105)
    if type(count)is not int or not 1<=count<=32 or type(steps)is not int or not 1<=steps<=5000 or type(seed)is not int or not 1<=seed<2147483647:
        raise ValueError('重建构象数须为 1–32，优化步数 1–5000，随机种子须为正整数且小于 2147483647')
    selected=set(atom_targets)|{i for edge in bond_targets for i in edge}
    components=[set(fragment) for fragment in Chem.GetMolFrags(mol)]
    active=set().union(*(component for component in components if component&selected))
    if not active-set(ids.index(i) for i in frozen):raise ValueError('目标所在片段已全部冻结，不能改变构型')
    if sum(bool(component&selected) for component in components)!=1:
        raise ValueError('一次重建只接受一个相连片段内的立体目标；其他片段保持原坐标')
    mapping=[]
    fragments=Chem.GetMolFrags(graph,asMols=True,sanitizeFrags=False,fragsMolAtomMapping=mapping)
    local,component_indices=next((fragment,list(indices)) for fragment,indices in zip(fragments,mapping) if set(indices)==active)
    if local.GetNumAtoms()!=len(component_indices):raise ValueError('重建片段身份不一致')
    Chem.GetSymmSSSR(local)
    require_covalent_model(local)
    original_local=original[component_indices];fixed=[i for i,index in enumerate(component_indices) if ids[index] in frozen]
    local.RemoveAllConformers();params=AllChem.ETKDGv3();params.randomSeed=seed;params.numThreads=2
    params.enforceChirality=True;params.useSmallRingTorsions=True;params.maxIterations=300;params.timeout=30;params.trackFailures=True
    if fixed:
        from rdkit.Geometry import Point3D
        params.SetCoordMap({i:Point3D(*original_local[i]) for i in fixed})
    conformers=list(AllChem.EmbedMultipleConfs(local,count,params))
    if not conformers:raise ValueError('距离几何无法满足所选立体、闭环或冻结定义；原结构保留')
    outside=[ids[i] for i in range(len(ids)) if i not in active];all_frozen=list(dict.fromkeys(frozen+outside))
    before_tags={a.GetIdx():a.GetChiralTag() for a in mol.GetAtoms() if a.GetChiralTag() in
                 {Chem.ChiralType.CHI_TETRAHEDRAL_CW,Chem.ChiralType.CHI_TETRAHEDRAL_CCW}}
    accepted=[];trials=[]
    for conf_id in conformers:
        try:
            positions=np.array(local.GetConformer(conf_id).GetPositions())
            anchors=fixed or [i for i,a in enumerate(local.GetAtoms()) if a.GetAtomicNum()>1] or list(range(len(component_indices)))
            positions=_align_component(positions,original_local,anchors)
            for i in fixed:positions[i]=original_local[i]
            for i,point in enumerate(positions):local.GetConformer(conf_id).SetAtomPosition(i,point)
            field,method=_forcefield(local,request.get('method','auto'),conf_id);field.Initialize()
            complete=original.copy();complete[component_indices]=positions
            full_field=_ComponentField(field,component_indices,len(ids))
            points,optimization=minimize_equalities(full_field,complete.tolist(),ids,rows,all_frozen,steps)
            if not optimization['converged']:raise ValueError('力场或等式约束未收敛')
            points=np.array(points);candidate=Chem.Mol(mol)
            for i,point in enumerate(points):candidate.GetConformer().SetAtomPosition(i,point)
            atoms,bonds=_assign(candidate)
            if any(atoms.get(i)!=target for i,target in atom_targets.items()) or any(bonds.get(edge)!=target for edge,target in bond_targets.items()):
                raise ValueError('优化后的实际构型未匹配全部明确目标')
            if any(candidate.GetAtomWithIdx(i).GetChiralTag()!=tag for i,tag in before_tags.items() if i not in atom_targets):
                raise ValueError('未选择的四面体中心局部朝向发生变化')
            if any(bonds.get(edge)!=label for edge,label in before_bonds.items() if edge not in bond_targets):
                raise ValueError('未选择的双键构型发生变化')
            properties=AllChem.MMFFGetMoleculeProperties(local,mmffVariant=method) if method.startswith('MMFF') else None
            stretches=[]
            for bond in local.GetBonds():
                a,b=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
                parameters=(properties.GetMMFFBondStretchParams(local,a,b) if properties else AllChem.GetUFFBondStretchParams(local,a,b))
                if parameters is None:raise ValueError('缺少用于键长检查的力场参数')
                equilibrium=float(parameters[-1]);distance=float(np.linalg.norm(points[component_indices[a]]-points[component_indices[b]]))
                stretches.append(abs(distance-equilibrium))
            if max(stretches,default=0.)>.2:raise ValueError('重建键长偏离所选力场平衡参数超过 0.20 Å')
            if any(np.linalg.norm(points[i]-points[j])<.5 for i in active for j in range(len(ids)) if i!=j):
                raise ValueError('重建造成原子严重重合（间距小于 0.5 Å）')
            if any(points[ids.index(identity)].tolist()!=original[ids.index(identity)].tolist() for identity in all_frozen):
                raise ValueError('重建移动了冻结或旁观片段的原子')
            relabels=[dict(atom_id=ids[i],before=label,after=atoms.get(i),local_orientation_preserved=True)
                      for i,label in before_atoms.items() if i not in atom_targets and atoms.get(i)!=label]
            trial=dict(conformer_id=conf_id,passed=True,method=method,optimization=optimization,
                       max_equilibrium_bond_deviation_angstrom=max(stretches,default=0.))
            trials.append(trial);accepted.append((optimization['energy_value'],candidate,trial,relabels))
        except ValueError as exc:trials.append(dict(conformer_id=conf_id,passed=False,reason=str(exc)))
    if not accepted:
        reasons='；'.join(dict.fromkeys(row['reason'] for row in trials if not row['passed']))
        raise ValueError('环与笼立体重建未通过冻结、约束、构型或几何检查，原结构保留：'+reasons)
    energy,candidate,chosen,relabels=min(accepted,key=lambda item:item[0])
    final=np.array(candidate.GetConformer().GetPositions());angle_changes=[];degenerate=0
    for atom in mol.GetAtoms():
        center=atom.GetIdx();neighbors=[a.GetIdx() for a in atom.GetNeighbors()]
        for a,b in combinations(neighbors,2):
            u,v=original[[a,b]]-original[center];x,y=final[[a,b]]-final[center]
            before_norm=float(np.linalg.norm(u)*np.linalg.norm(v));after_norm=float(np.linalg.norm(x)*np.linalg.norm(y))
            if min(before_norm,after_norm)<1e-10:degenerate+=1;continue
            old=math.degrees(math.acos(float(np.clip(u@v/before_norm,-1.,1.))))
            new=math.degrees(math.acos(float(np.clip(x@y/after_norm,-1.,1.))))
            angle_changes.append(abs(new-old))
    changes=[abs(float(np.linalg.norm(np.array(candidate.GetConformer().GetAtomPosition(b.GetBeginAtomIdx()))-
                       np.array(candidate.GetConformer().GetAtomPosition(b.GetEndAtomIdx()))))-
                       float(np.linalg.norm(original[b.GetBeginAtomIdx()]-original[b.GetEndAtomIdx()]))) for b in mol.GetBonds()]
    metadata=dict(action='rebuild',method='ETKDGv3_and_equality_forcefield',targets=request['targets'],
        forcefield=chosen['method'],seed=seed,requested_conformers=count,generated_conformers=len(conformers),
        accepted_conformers=len(accepted),trials=trials,selected_conformer_id=chosen['conformer_id'],
        energy_kcal_mol=energy,optimization=chosen['optimization'],descriptor_relabels=relabels,
        max_original_bond_length_change_angstrom=max(changes,default=0.),
        max_original_bond_angle_change_degree=max(angle_changes,default=0.),degenerate_original_angles=degenerate,
        moved_atom_ids=[ids[i] for i in active if np.linalg.norm(np.array(candidate.GetConformer().GetAtomPosition(i))-original[i])>1e-10],
        changed_geometry='Non-rigid reconstruction: original bond lengths and angles may change; explicit frozen coordinates and user constraints retained.',
        energy_scope='Selected connected component only; no spectator interaction energy or global-minimum claim.')
    result=describe(candidate,stereo_edit=metadata,preparation_state='stereo_rebuilt_forcefield_not_quantum_optimized',
        coordinate_provenance=dict(kind='stereo_reconstruction',method=metadata['method'],quantum_optimized=False,
            targets=request['targets'],forcefield=chosen['method'],seed=seed,
            max_original_bond_length_change_angstrom=metadata['max_original_bond_length_change_angstrom']),
        internal_constraints=rows,frozen_atom_ids=frozen,
        stereo_bond_preferences=validate_preferences(request.get('stereo_bond_preferences',[]),ids,describe(candidate)['bonds']))
    if not bond_targets and request.get('layout2d') is not None:result['layout2d']=request['layout2d']
    return result
