"""Geometry, graph identity, frozen atoms and independent 2D stereo readback."""
import copy
from itertools import combinations
import json
import subprocess
import unittest

import numpy as np

from czy_workbench import core
from czy_workbench.molecular_stereo import depiction_wedges
from czy_workbench.molecular_geometry import constraint_observations


def request(source, **options):
    values = dict(molblock=source['molblock'], atom_ids=source['atom_ids'],
                  coordinates=[[a[k] for k in ('x', 'y', 'z')] for a in source['atoms']],
                  layout2d=source['layout2d'],
                  stereo_bond_preferences=source.get('stereo_bond_preferences', []))
    values.update(options)
    return core.chemical_request('model_stereo', **values)


def independent_2d_labels(source):
    # Use only RDKit's documented 2D bond-direction perception, independently
    # of our determinant and geometry-edit implementations.
    code = '''
import json,sys
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
d=json.load(sys.stdin);m=Chem.MolFromMolBlock(d['molblock'],removeHs=False)
rw=Chem.RWMol(m)
for a in rw.GetAtoms():
 a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
 if a.HasProp('_CIPCode'):a.ClearProp('_CIPCode')
for b in rw.GetBonds():b.SetBondDir(Chem.BondDir.NONE)
for w in d['wedges']:
 a,b=w['center'],w['neighbor'];rw.RemoveBond(a,b);rw.AddBond(a,b,Chem.BondType.SINGLE)
 rw.GetBondBetweenAtoms(a,b).SetBondDir(Chem.BondDir.BEGINWEDGE if w['style']=='wedge' else Chem.BondDir.BEGINDASH)
m=rw.GetMol();c=m.GetConformer();c.Set3D(False)
for i,p in enumerate(d['layout2d']):c.SetAtomPosition(i,[p[0],p[1],0.])
Chem.AssignChiralTypesFromBondDirs(m,replaceExistingTags=True)
Chem.AssignStereochemistry(m,cleanIt=True,force=True);rdCIPLabeler.AssignCIPLabels(m)
print(json.dumps({str(a.GetIdx()+1):a.GetProp('_CIPCode') for a in m.GetAtoms() if a.HasProp('_CIPCode')}))
'''
    data = dict(source, wedges=list(depiction_wedges(source).values()))
    program = core.configuration()['chemical_python']
    result = subprocess.run([program, '-B', '-c', code], input=json.dumps(data),
                            capture_output=True, text=True, timeout=30,
                            env=core.environment(program, threads=2))
    if result.returncode:
        raise AssertionError(result.stderr)
    return json.loads(result.stdout)


class StereoConstruction(unittest.TestCase):
    def source(self, smiles):
        return core.chemical_request('from_smiles', smiles=smiles)

    def assert_identity_and_lengths(self, old, new):
        self.assertEqual(old['atom_ids'], new['atom_ids'])
        # Ordinary chemical edges are undirected. Molfile wedging may reverse
        # their stored begin/end order without changing the connectivity.
        canonical = lambda rows: sorted((min(b['a'], b['b']), max(b['a'], b['b']), b['order']) for b in rows)
        self.assertEqual(canonical(old['bonds']), canonical(new['bonds']))
        self.assertEqual(old['properties']['formula'], new['properties']['formula'])
        old_xyz = np.array([[a[k] for k in ('x', 'y', 'z')] for a in old['atoms']])
        new_xyz = np.array([[a[k] for k in ('x', 'y', 'z')] for a in new['atoms']])
        for bond in old['bonds']:
            a, b = bond['a'] - 1, bond['b'] - 1
            self.assertLess(abs(np.linalg.norm(old_xyz[a] - old_xyz[b])
                                - np.linalg.norm(new_xyz[a] - new_xyz[b])), 1e-8)
        for center in range(len(old_xyz)):
            neighbors = [b['b']-1 if b['a']-1 == center else b['a']-1
                         for b in old['bonds'] if center in [b['a']-1, b['b']-1]]
            for a, b in combinations(neighbors, 2):
                before = old_xyz[[a,b]] - old_xyz[center]
                after = new_xyz[[a,b]] - new_xyz[center]
                before /= np.linalg.norm(before,axis=1)[:,None]
                after /= np.linalg.norm(after,axis=1)[:,None]
                self.assertLess(abs(before[0]@before[1] - after[0]@after[1]),1e-8)

    def test_absolute_configuration_changes_real_geometry_and_roundtrips(self):
        source = self.source('C[C@H](F)Cl')
        result = request(source, action='atom', configuration='S', selected_ids=[source['atom_ids'][1]])
        self.assertEqual(result['stereocenters'], [dict(atom=2, CIP='S')])
        self.assertEqual(independent_2d_labels(result), {'2': 'S'})
        self.assert_identity_and_lengths(source, result)
        self.assertNotEqual(source['atoms'], result['atoms'])
        reloaded = core.chemical_request('serialize', molblock=result['molblock'])
        self.assertEqual(reloaded['stereocenters'], result['stereocenters'])
        self.assertEqual(result['preparation_state'], 'stereochemistry_edited_not_optimized')
        self.assertIsNone(result['optimization_method'])

    def test_branch_rotation_does_not_mirror_another_stereocenter(self):
        source = self.source('C[C@H](O)[C@H](F)Cl')
        result = request(source, action='atom', configuration='R',
                         selected_ids=[source['atom_ids'][1]],
                         frozen_ids=[source['atom_ids'][i] for i in [0, 1, 2]])
        self.assertEqual(result['stereocenters'], [dict(atom=2, CIP='R'), dict(atom=4, CIP='R')])
        self.assertEqual(independent_2d_labels(result), {'2': 'R', '4': 'R'})
        self.assert_identity_and_lengths(source, result)
        for i in [0, 1, 2]:
            self.assertEqual(source['atoms'][i], result['atoms'][i])

    def test_all_frozen_or_nonstereogenic_atoms_refuse_without_a_result(self):
        source = self.source('C[C@H](F)Cl')
        with self.assertRaisesRegex(ValueError, '冻结'):
            request(source, action='atom', configuration='S', selected_ids=[source['atom_ids'][1]],
                    frozen_ids=source['atom_ids'])
        methane = self.source('C')
        with self.assertRaisesRegex(ValueError, '手性中心'):
            request(methane, action='atom', configuration='R', selected_ids=[methane['atom_ids'][0]])

    def test_double_bond_configuration_changes_only_by_a_proper_branch_rotation(self):
        source = self.source('F/C=C/Cl')
        result = request(source, action='double', configuration='Z',
                         selected_ids=[source['atom_ids'][i] for i in [1, 2]],
                         frozen_ids=[source['atom_ids'][0]])
        self.assertEqual(result['double_bond_stereo'], [dict(a=2, b=3, CIP='Z')])
        self.assert_identity_and_lengths(source, result)
        self.assertEqual(source['atoms'][0], result['atoms'][0])
        roundtrip = core.chemical_request('serialize', molblock=result['molblock'])
        self.assertEqual(roundtrip['double_bond_stereo'], result['double_bond_stereo'])
        with self.assertRaises(ValueError):
            request(source, action='double', configuration='Z',
                    selected_ids=[source['atom_ids'][i] for i in [1, 2]], frozen_ids=source['atom_ids'])

    def test_ring_double_bond_is_not_torn_apart(self):
        source = self.source('C1CCC/C=C\\CC1')
        edge = source['double_bond_stereo'][0]
        opposite = 'E' if edge['CIP'] == 'Z' else 'Z'
        with self.assertRaisesRegex(ValueError, '环'):
            request(source, action='double', configuration=opposite,
                    selected_ids=[source['atom_ids'][edge[k] - 1] for k in ['a', 'b']])

    def test_wedges_from_manual_planar_construction_are_real_and_survive_embedding(self):
        source = core.chemical_request('model_draw', action='stroke', element='C', end_position=[0., 0.])
        center = source['atom_ids'][0]
        for element, point in [('F', [-1.5, 0.]), ('Cl', [1., 1.]), ('Br', [1., -1.])]:
            source = core.chemical_request('model_draw', molblock=source['molblock'],
                atom_ids=source['atom_ids'], coordinates=[[a[k] for k in ('x', 'y', 'z')] for a in source['atoms']],
                layout2d=source['layout2d'], action='stroke', start_id=center,
                element=element, end_position=point)
        labels = []
        for style in ['wedge', 'dash']:
            result = request(source, action='wedge', style=style,
                             center_id=center, neighbor_id=source['atom_ids'][1])
            label = result['stereocenters'][0]['CIP']
            labels.append(label)
            self.assertEqual(independent_2d_labels(result), {'1': label})
            self.assertEqual(depiction_wedges(result)[frozenset((0, 1))]['style'], style)
            embedded = core.chemical_request('model_embed', molblock=result['molblock'], atom_ids=result['atom_ids'], seed=17)
            self.assertEqual(embedded['stereocenters'], result['stereocenters'])
        self.assertEqual(set(labels), {'R', 'S'})

    def test_mirroring_only_the_layout_keeps_the_same_stereoisomer(self):
        source = self.source('C[C@H](F)Cl')
        mirrored = copy.deepcopy(source)
        mirrored['layout2d'] = [[-p[0], p[1]] for p in source['layout2d']]
        self.assertEqual(independent_2d_labels(source), {'2': 'R'})
        self.assertEqual(independent_2d_labels(mirrored), {'2': 'R'})
        self.assertNotEqual(list(depiction_wedges(source).values())[0]['style'],
                            list(depiction_wedges(mirrored).values())[0]['style'])

    def test_isotope_defined_and_three_neighbor_sulfur_stereochemistry(self):
        for smiles in ['F[C@]([2H])([3H])Cl', 'C[S@](=O)c1ccccc1']:
            with self.subTest(smiles=smiles):
                source = self.source(smiles)
                stereo = source['stereocenters'][0]
                target = 'S' if stereo['CIP'] == 'R' else 'R'
                result = request(source, action='atom', configuration=target,
                                 selected_ids=[source['atom_ids'][stereo['atom']-1]])
                self.assertEqual(result['stereocenters'], [dict(atom=stereo['atom'], CIP=target)])
                self.assertEqual(result['isotope_numbers'], source['isotope_numbers'])
                self.assertEqual(independent_2d_labels(result), {str(stereo['atom']): target})
                self.assert_identity_and_lengths(source, result)

    def test_ring_stereocenter_can_change_without_moving_the_ring_scaffold(self):
        source = self.source('C1CC[C@H](F)[C@H](Cl)C1')
        center = 3
        neighbors = {b['b']-1 if b['a']-1 == center else b['a']-1
                     for b in source['bonds'] if center in [b['a']-1, b['b']-1]}
        movable = {i for i in neighbors if source['atoms'][i]['element'] in {'H','F'}}
        target = 'S' if next(s['CIP'] for s in source['stereocenters'] if s['atom']==center+1)=='R' else 'R'
        frozen = [identity for i,identity in enumerate(source['atom_ids']) if i not in movable]
        result = request(source, action='atom', configuration=target,
                         selected_ids=[source['atom_ids'][center]], frozen_ids=frozen)
        self.assert_identity_and_lengths(source, result)
        for i in range(len(source['atoms'])):
            if i not in movable:self.assertEqual(source['atoms'][i],result['atoms'][i])
        self.assertEqual(independent_2d_labels(result),
                         {str(s['atom']):s['CIP'] for s in result['stereocenters']})

    def test_nonstereogenic_edit_clears_a_previously_assigned_label(self):
        source = self.source('C[C@H](F)Cl')
        result = core.chemical_request('model_edit', action='element', element='Cl',
            selected_ids=[source['atom_ids'][2]], molblock=source['molblock'],
            atom_ids=source['atom_ids'], coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']])
        self.assertEqual(result['stereocenters'],[])
        self.assertEqual(depiction_wedges(result),{})

    def test_a_fixed_dihedral_cannot_be_silently_discarded_to_invert_a_center(self):
        source = self.source('C[C@H](F)Cl')
        xyz = [[a[k] for k in ('x','y','z')] for a in source['atoms']]
        constraint = dict(kind='D',atom_ids=source['atom_ids'][:4],target=0.)
        constraint['target'] = constraint_observations(xyz,source['atom_ids'],[constraint])[0]['value']
        self.assertTrue(constraint_observations(xyz,source['atom_ids'],[constraint])[0]['satisfied'])
        with self.assertRaisesRegex(ValueError,'约束'):
            request(source,action='atom',configuration='S',selected_ids=[source['atom_ids'][1]],
                    internal_constraints=[constraint])


class ConstrainedStereoConstruction(unittest.TestCase):
    """Closed-ring/cage rebuilding has its own explicit non-rigid contract."""
    @staticmethod
    def source(smiles):return core.chemical_request('from_smiles',smiles=smiles)

    @staticmethod
    def rebuild(source,definitions,**options):
        values=dict(action='rebuild',molblock=source['molblock'],atom_ids=source['atom_ids'],
            coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],layout2d=source['layout2d'],
            targets=[dict(kind=kind,atom_ids=[source['atom_ids'][i] for i in indices],configuration=configuration)
                     for kind,indices,configuration in definitions],count=4,seed=20261105,max_steps=500)
        values.update(options);return core.chemical_request('model_stereo',**values)

    @staticmethod
    def points(source):return np.array([[a[k] for k in ('x','y','z')] for a in source['atoms']])

    @staticmethod
    def orientation(source,center):
        neighbors=sorted(b['b']-1 if b['a']-1==center else b['a']-1 for b in source['bonds']
                         if center in (b['a']-1,b['b']-1))
        points=ConstrainedStereoConstruction.points(source)
        anchor=points[neighbors[3]] if len(neighbors)==4 else points[center]
        return float(np.linalg.det(points[neighbors[:3]]-anchor))

    def assert_graph(self,source,result):
        self.assertEqual(source['atom_ids'],result['atom_ids'])
        edges=lambda d:sorted((min(b['a'],b['b']),max(b['a'],b['b']),b['order'],b.get('kind')) for b in d['bonds'])
        self.assertEqual(edges(source),edges(result));self.assertEqual(source['isotope_numbers'],result['isotope_numbers'])
        self.assertEqual(source['formal_charges'],result['formal_charges'])
        self.assertEqual(source['properties']['formula'],result['properties']['formula'])
        metadata=result['stereo_edit'];self.assertGreater(metadata['accepted_conformers'],0)
        self.assertTrue(metadata['optimization']['converged'])
        self.assertLessEqual(metadata['optimization']['max_projected_gradient'],1e-3)
        self.assertLessEqual(max(t['max_equilibrium_bond_deviation_angstrom'] for t in metadata['trials'] if t['passed']),.2)

    def independent_identity(self,result):
        code='''
import json,sys
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
d=json.load(sys.stdin);m=Chem.MolFromMolBlock(d['molblock'],removeHs=False)
Chem.AssignStereochemistryFrom3D(m,replaceExistingTags=True);rdCIPLabeler.AssignCIPLabels(m)
print(json.dumps(dict(inchi_key=Chem.MolToInchiKey(m),atoms={str(a.GetIdx()+1):a.GetProp('_CIPCode') for a in m.GetAtoms() if a.HasProp('_CIPCode')},bonds=[b.GetProp('_CIPCode') for b in m.GetBonds() if b.HasProp('_CIPCode')])))
'''
        program=core.configuration()['chemical_python']
        run=subprocess.run([program,'-B','-c',code],input=json.dumps(result),text=True,capture_output=True,
                           timeout=30,env=core.environment(program,threads=2))
        self.assertEqual(0,run.returncode,run.stderr);return json.loads(run.stdout)

    def test_cyclic_ez_reconstruction_closes_real_ring_and_matches_public_identity(self):
        source=self.source('C1CCC/C=C\\CC1');snapshot=copy.deepcopy(source)
        result=self.rebuild(source,[('double',[4,5],'E')]);self.assert_graph(source,result)
        self.assertEqual([dict(a=5,b=6,CIP='E')],result['double_bond_stereo'])
        self.assertEqual('URYYVOIYTNXXBN-OWOJBTEDSA-N',self.independent_identity(result)['inchi_key'])
        self.assertGreater(result['stereo_edit']['max_original_bond_length_change_angstrom'],1e-3)
        self.assertGreater(result['stereo_edit']['max_original_bond_angle_change_degree'],1.)
        self.assertEqual(snapshot,source)
        back=self.rebuild(result,[('double',[4,5],'Z')]);self.assert_graph(result,back)
        self.assertEqual('URYYVOIYTNXXBN-UPHRSURJSA-N',self.independent_identity(back)['inchi_key'])

    def test_coupled_pseudoasymmetric_labels_do_not_imply_other_center_inversion(self):
        source=self.source('C1CC[C@H]2CCCC[C@H]2C1')
        result=self.rebuild(source,[('atom',[3],'r')]);self.assert_graph(source,result)
        self.assertEqual([dict(atom=4,CIP='r'),dict(atom=9,CIP='r')],result['stereocenters'])
        self.assertLess(self.orientation(source,3)*self.orientation(result,3),0)
        self.assertGreater(self.orientation(source,8)*self.orientation(result,8),0)
        self.assertEqual('NNBZCPXTIHJBJL-MGCOHNPYSA-N',self.independent_identity(result)['inchi_key'])
        self.assertEqual({'4':'r','9':'r'},independent_2d_labels(result))
        self.assertEqual(1,len(result['stereo_edit']['descriptor_relabels']))

    def test_coupled_target_list_resolves_pseudoasymmetric_descriptor_dependencies(self):
        source=self.source('C1CC[C@H]2CCCC[C@H]2C1')
        result=self.rebuild(source,[('atom',[3],'r'),('atom',[8],'r')]);self.assert_graph(source,result)
        self.assertEqual('NNBZCPXTIHJBJL-MGCOHNPYSA-N',self.independent_identity(result)['inchi_key'])

    def test_bicyclic_alcohol_epimer_and_cage_enantiomer_match_public_stereo(self):
        source=self.source('C[C@@]12CC[C@@H](C1(C)C)C[C@H]2O')
        epimer=self.rebuild(source,[('atom',[9],'S')]);self.assert_graph(source,epimer)
        self.assertEqual('DTGKSKDOIYIVQL-WEDXCCLWSA-N',self.independent_identity(epimer)['inchi_key'])
        for index in [1,4]:self.assertGreater(self.orientation(source,index)*self.orientation(epimer,index),0)
        targets=[('atom',[i],'S') for i in (1,4,9)]
        mirror=self.rebuild(source,targets);self.assert_graph(source,mirror)
        self.assertEqual('DTGKSKDOIYIVQL-OYNCUSHFSA-N',self.independent_identity(mirror)['inchi_key'])
        for index in [1,4,9]:self.assertLess(self.orientation(source,index)*self.orientation(mirror,index),0)
        self.assertEqual({'2':'S','5':'S','10':'S'},independent_2d_labels(mirror))

    def test_frozen_atoms_and_three_types_of_internal_constraint_are_actual_equalities(self):
        from czy_workbench.molecular_geometry import coordinate_value
        source=self.source('C1CCC/C=C\\CC1');xyz=self.points(source);ids=source['atom_ids']
        rows=[dict(kind=kind,atom_ids=[ids[i] for i in indices],target=coordinate_value(xyz,kind,indices))
              for kind,indices in [('B',[4,5]),('A',[3,4,5]),('D',[2,3,4,5])]]
        result=self.rebuild(source,[('double',[4,5],'E')],frozen_ids=[ids[4]],internal_constraints=rows)
        self.assert_graph(source,result);self.assertEqual(source['atoms'][4],result['atoms'][4])
        for observation in constraint_observations(self.points(result),ids,rows):
            self.assertTrue(observation['satisfied']);self.assertLessEqual(abs(observation['residual']),observation['tolerance'])
        self.assertFalse(result['stereo_edit']['optimization']['penalty_energy_used'])

    def test_substituted_fused_junction_keeps_unselected_absolute_centers(self):
        # Public CID 6427440 supplies this fully specified methyl-decalin graph.
        source=self.source('C[C@H]1CCC[C@H]2[C@@H]1CCCC2')
        labels={row['atom']-1:row['CIP'] for row in source['stereocenters']}
        target={'R':'S','S':'R'}[labels[5]]
        result=self.rebuild(source,[('atom',[5],target)]);self.assert_graph(source,result)
        expected=dict(labels);expected[5]=target
        self.assertEqual(expected,{row['atom']-1:row['CIP'] for row in result['stereocenters']})
        for index in (1,6):self.assertGreater(self.orientation(source,index)*self.orientation(result,index),0)

    def test_isotope_and_disconnected_spectator_keep_identity_and_exact_coordinates(self):
        source=self.source('[13CH3][C@@]12CC[C@@H](C1(C)C)C[C@H]2O.[Pt+2]')
        # The spectator has an explicit far-away position; no interfragment
        # force field or collision resolution is inferred by this constructor.
        spectator=next(i for i,a in enumerate(source['atoms']) if a['element']=='Pt')
        source['atoms'][spectator].update(x=20.,y=0.,z=0.)
        row=dict(kind='B',atom_ids=[source['atom_ids'][0],source['atom_ids'][spectator]],
                 target=float(np.linalg.norm(self.points(source)[0]-self.points(source)[spectator])))
        result=self.rebuild(source,[('atom',[9],'S')],internal_constraints=[row]);self.assert_graph(source,result)
        self.assertEqual(13,result['isotope_numbers'][0]);self.assertEqual(source['atoms'][spectator],result['atoms'][spectator])
        self.assertTrue(constraint_observations(self.points(result),result['atom_ids'],[row])[0]['satisfied'])

    def test_nonconvergence_conflicting_freezes_and_invalid_targets_are_not_accepted(self):
        source=self.source('C1CCC/C=C\\CC1');target=[('double',[4,5],'E')]
        with self.assertRaisesRegex(ValueError,'未收敛'):self.rebuild(source,target,count=1,max_steps=1)
        with self.assertRaisesRegex(ValueError,'全部冻结'):self.rebuild(source,target,frozen_ids=source['atom_ids'])
        for values in [dict(count=0),dict(seed=True),dict(count=33),dict(max_steps=0),dict(targets=[dict(kind='atom',atom_ids=[{}],configuration='R')])]:
            with self.subTest(values=values),self.assertRaises(ValueError):self.rebuild(source,target,**values)
        small=self.source('C1CC=CCC1')
        with self.assertRaisesRegex(ValueError,'小于八元环'):self.rebuild(small,[('double',[2,3],'E')])
        source=self.source('C[C@@]12CC[C@@H](C1(C)C)C[C@H]2O')
        with self.assertRaisesRegex(ValueError,'距离几何|未通过'):self.rebuild(source,[('atom',[1],'S')],count=1)
        with self.assertRaisesRegex(ValueError,'重复'):
            self.rebuild(source,[('atom',[9],'S'),('atom',[9],'S')])
        source=self.source('F[C@](Cl)(Br)I.F[C@](Cl)(Br)I')
        with self.assertRaisesRegex(ValueError,'一个相连片段'):
            self.rebuild(source,[('atom',[1],'S'),('atom',[6],'S')])


class IsotopeEditing(unittest.TestCase):
    @staticmethod
    def source(smiles):return core.chemical_request('from_smiles',smiles=smiles)

    @staticmethod
    def edit(source,index,isotope,**options):
        request=dict(action='isotope',molblock=source['molblock'],atom_ids=source['atom_ids'],
            coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],layout2d=source['layout2d'],
            coordinate_provenance=source.get('coordinate_provenance'),selected_ids=[source['atom_ids'][index]],isotope=isotope)
        request.update(options);return core.chemical_request('model_edit',**request)

    def assert_structure(self,old,new,index,isotope):
        self.assertEqual(old['atoms'],new['atoms']);self.assertEqual(old['atom_ids'],new['atom_ids'])
        self.assertEqual(old['layout2d'],new['layout2d']);self.assertEqual(old['bonds'],new['bonds'])
        self.assertEqual(old['formal_charges'],new['formal_charges'])
        expected=copy.deepcopy(old['atom_properties']);expected[index]['isotope']=isotope
        self.assertEqual(expected,new['atom_properties'])

    def test_isotope_priority_creates_relabels_and_removes_chirality_without_geometry_changes(self):
        source=self.source('FCCl');source['layout2d']=[[p[0]+2.75,-p[1]-4.] for p in source['layout2d']]
        self.assertEqual([],source['stereocenters'])
        previous=source
        for index,isotope,label in [(3,2,'R'),(4,3,'S'),(4,0,'R'),(3,0,None)]:
            result=self.edit(previous,index,isotope,frozen_ids=previous['atom_ids'])
            self.assert_structure(previous,result,index,isotope)
            self.assertEqual([dict(atom=2,CIP=label)] if label else [],result['stereocenters'])
            self.assertEqual({'2':label} if label else {},independent_2d_labels(result))
            self.assertFalse(result['coordinate_provenance']['coordinates_changed'])
            previous=result

    def test_hydrogen_labels_use_registered_atomic_masses_instead_of_integer_mass_numbers(self):
        source=self.source('[H][H]');first=self.edit(source,0,1);second=self.edit(first,1,2)
        self.assert_structure(first,second,1,2)
        self.assertEqual([1,2],second['isotope_numbers'])
        self.assertAlmostEqual(1.00782503223,second['atomic_masses_amu'][0],delta=1e-7)
        self.assertAlmostEqual(2.01410177812,second['atomic_masses_amu'][1],delta=1e-7)
        read=core.chemical_request('serialize',molblock=second['molblock'])
        self.assertEqual([1,2],read['isotope_numbers']);self.assertEqual(second['atomic_masses_amu'],read['atomic_masses_amu'])

    def test_unregistered_source_mass_is_unavailable_and_can_be_explicitly_cleared(self):
        source=self.source('[400CH4]')
        self.assertIsNone(source['atomic_masses_amu'][0]);self.assertIsNone(source['properties']['molecular_weight'])
        result=self.edit(source,0,0);self.assert_structure(source,result,0,0)
        self.assertAlmostEqual(12.011,result['atomic_masses_amu'][0],places=4)
        self.assertIsNotNone(result['properties']['molecular_weight'])

    def test_invalid_nuclides_and_selection_do_not_modify_source(self):
        source=self.source('[H][H]');snapshot=copy.deepcopy(source)
        for isotope in [True,-1,1.5,13,299,301]:
            with self.subTest(isotope=isotope),self.assertRaises(ValueError):self.edit(source,0,isotope)
            self.assertEqual(snapshot,source)
        for selected in [[],source['atom_ids'],['stale']]:
            with self.subTest(selected=selected),self.assertRaises(ValueError):self.edit(source,0,2,selected_ids=selected)
        with self.assertRaisesRegex(ValueError,'二维'):self.edit(source,0,2,layout2d=[[0.,0.]])

    def test_isotope_change_keeps_real_directed_coordination_and_v3000(self):
        from tests.workbench.test_bond_semantics import cisplatin,independent
        source=cisplatin();result=self.edit(source,0,196);self.assert_structure(source,result,0,196)
        self.assertIn('V3000',result['molblock'])
        check=independent(result);self.assertEqual(196,check['atoms'][0]['isotope'])
        self.assertEqual(15,check['atoms'][1]['isotope'])
        self.assertEqual(4,sum(b['type']=='DATIVE' for b in check['bonds']))

    def test_new_geometry_atoms_use_the_same_registered_mass_policy(self):
        from tests.workbench.test_geometry_sites import create,attach
        source=create();center=source['geometry_centers'][0]['center_id']
        with self.assertRaisesRegex(ValueError,'已登记'):
            core.chemical_request('model_coordination',action='create',element='H',charge=0,isotope=13,
                geometry='single',slots=[dict(bond='1',length=1.,occupant_id=None)])
        with self.assertRaisesRegex(ValueError,'已登记'):
            attach(source,0,dict(type='atom',element='H',charge=0,isotope=13),1.09)
        result=attach(source,0,dict(type='atom',element='H',charge=0,isotope=2),1.09)
        self.assertAlmostEqual(2.01410177812,result['atomic_masses_amu'][-1],delta=1e-7)
        self.assertEqual(center,result['geometry_centers'][0]['center_id'])


if __name__ == '__main__':
    unittest.main()
