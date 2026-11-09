"""Physical selection transforms, independent geometry and source protection."""
import copy
import json
import math
from pathlib import Path
from decimal import Decimal,localcontext
import unittest
import functools
import importlib.util
import subprocess

import numpy as np

from czy_workbench import core
from czy_workbench.molecular_geometry import (rigid_edit,rigid_selection,proper_rotation,layout_edit,
    coordinate_value,coordinate_update,coordinate_center,principal_coordinate_frame,improper_matrix)
from czy_workbench.molecular_coordination import port_descriptors,CATALOG,reflect_geometry_center,_improper_slot_symmetry
from tests.workbench.test_bond_semantics import cisplatin,independent
from tests.workbench.test_geometry_sites import create,request as site_request


def transform(source, **edit):
    return core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=source['atom_ids'],
        coordinates=coordinates(source),layout2d=source['layout2d'],
        no_implicit_hydrogens=[row['no_implicit'] for row in source['atom_properties']],
        geometry_centers=source.get('geometry_centers',[]),frozen_ids=source.get('frozen_atom_ids',[]),
        protected_ids=source.get('protected_ids',[]),
        internal_constraints=source.get('internal_constraints',[]),
        preparation_state=source.get('preparation_state'),coordinate_provenance=source.get('coordinate_provenance'),
        rigid_transform=edit)


def coordinates(source):return [[a[k] for k in ('x','y','z')] for a in source['atoms']]


class SelectionTransform(unittest.TestCase):
    def test_explicit_mirror_matrix_matches_80_digit_householder_and_keeps_proper_entry_strict(self):
        points=[[.125,-2.5,3.75],[4.,-1.,0.],[1.,2.,-3.]];origin=[1.125,-.5,.25]
        for mode in ('mirror','invert'):
            matrix=improper_matrix(mode,[1.,2.,3.]if mode=='mirror'else None)
            with localcontext()as context:
                context.prec=80
                n=list(map(Decimal,[1,2,3]));denominator=sum(x*x for x in n)
                exact=[[Decimal(i==j)-2*n[i]*n[j]/denominator for j in range(3)]for i in range(3)]if mode=='mirror'else[
                    [-Decimal(i==j)for j in range(3)]for i in range(3)]
                for point in points:
                    observed=np.array(origin)+matrix@(np.array(point)-origin)
                    expected=[Decimal.from_float(origin[i])+sum(exact[i][j]*(Decimal.from_float(point[j])-Decimal.from_float(origin[j]))
                              for j in range(3))for i in range(3)]
                    self.assertTrue(all(abs(Decimal.from_float(float(x))-y)<Decimal('1e-14')for x,y in zip(observed,expected)))
            self.assertAlmostEqual(-1.,np.linalg.det(matrix),places=14)
            with self.assertRaisesRegex(ValueError,'正交旋转'):proper_rotation(dict(matrix=matrix.tolist()))
        for scale in (1e-250,1e250):
            np.testing.assert_allclose(improper_matrix('mirror',[scale,2*scale,3*scale]),improper_matrix('mirror',[1.,2.,3.]),rtol=0,atol=1e-15)
        for mode,normal in [('mirror',None),('mirror',[0,0,0]),('mirror',[True,0,1]),('invert',[0,0,1])]:
            with self.subTest(mode=mode,normal=normal),self.assertRaises(ValueError):improper_matrix(mode,normal)

    def test_all_catalog_mirrors_preserve_semantic_slots_and_proper_frames(self):
        pose=np.array([[.36,-.48,.8],[.8,.6,0],[-.48,.64,.6]])
        for geometry,spec in CATALOG.items():
            directions=np.array(spec['directions'])
            center=dict(center_id='center',geometry=geometry,frame=pose.tolist(),slots=[
                dict(bond=('in','out','1')[i%3],length=2.+.03*i,occupant_id='ligand-'+str(i)if i%2 else None)
                for i in range(len(directions))]);saved=copy.deepcopy(center)
            for matrix in (np.diag([1.,1.,-1.]),-np.eye(3)):
                result,proof=reflect_geometry_center(center,matrix);self.assertEqual(saved,center)
                frame=np.array(result['frame']);self.assertAlmostEqual(1.,np.linalg.det(frame),places=14)
                self.assertIs(type(proof['symmetry_involutive']),bool);json.dumps(proof,allow_nan=False)
                for old,new in enumerate(proof['old_to_new_slot']):
                    self.assertEqual(center['slots'][old],result['slots'][new])
                    np.testing.assert_allclose(frame@directions[new],matrix@pose@directions[old],rtol=0,atol=3e-14)
        chiral=np.array([[1.,0,0],[0,1.,0],[0,0,1.],[1.,2.,3.]]);chiral[-1]/=np.linalg.norm(chiral[-1])
        with self.assertRaisesRegex(ValueError,'镜像重排规则'):_improper_slot_symmetry(chiral)

    def test_actual_explicit_improper_modes_preserve_source_state_and_update_absolute_CIP(self):
        source=core.chemical_request('from_smiles',smiles='[2H][13C@H](F)Cl');ids=source['atom_ids']
        source['protected_ids']=ids[:1];saved=copy.deepcopy(source)
        for mode in ('mirror','invert'):
            options=dict(mode=mode,scope='all',origin=[1.125,-.25,.5])
            if mode=='mirror':options['normal']=[1.,-2.,3.]
            result=transform(source,**options);details=result['geometry_edit']
            self.assertEqual('improper',details['kind']);self.assertNotIn('rotation',details)
            self.assertEqual('improper_transform',result['coordinate_provenance']['kind'])
            self.assertFalse(result['coordinate_provenance']['optimized'])
            for key in ('atom_ids','bonds','atom_properties','isotope_numbers','formal_charges','layout2d'):
                self.assertEqual(source[key],result[key])
            self.assertEqual([True]+[False]*(len(ids)-1),[a['qm']for a in result['atoms']])
            old={row['atom']:{'R':'S','S':'R'}[row['CIP']]for row in source['stereocenters']}
            self.assertEqual(old,{row['atom']:row['CIP']for row in result['stereocenters']})
            self.assertTrue(details['stereochemistry']['atom_CIP_changes'])
        self.assertEqual(saved,source)
        source['frozen_atom_ids']=ids[:1]
        with self.assertRaisesRegex(ValueError,'冻结'):transform(source,mode='invert',scope='all',origin=[2.,3.,4.])
        with self.assertRaisesRegex(ValueError,'已知立体构型'):
            core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=ids,coordinates=[[0.,0.,0.]]*len(ids),
                no_implicit_hydrogens=[a['no_implicit']for a in source['atom_properties']],
                rigid_transform=dict(mode='mirror',scope='all',normal=[0.,0.,1.]))

    def test_actual_pseudoasymmetric_CIP_is_not_naively_swapped(self):
        fixture=json.loads((Path(__file__).with_name('fixtures')/'mirror-pseudo-decalin.json').read_text())
        source=core.chemical_request('model_info',**fixture['request'])
        self.assertEqual(fixture['expected_CIP'],[row['CIP']for row in source['stereocenters']])
        for mode in ('mirror','invert'):
            options=dict(mode=mode,scope='all')
            if mode=='mirror':options['normal']=[1.,-2.,3.]
            result=transform(source,**options);self.assertEqual(source['stereocenters'],result['stereocenters'])
            rows=result['geometry_edit']['stereochemistry']['local_handedness'];self.assertEqual(2,len(rows))
            self.assertTrue(all(row['volume_before_angstrom3']*row['volume_after_angstrom3']<0 for row in rows))

    def test_actual_open_and_partial_centers_keep_virtual_ports_and_frozen_QM_center(self):
        empty=create('Fe','octahedral',['in']*6,charge=3)
        partial=create()
        for index in (1,3):
            partial=site_request(partial,action='attach',center_id=partial['atom_ids'][0],site=index,
                length=1.09,attachment=dict(type='atom',element='H',charge=0))
        for source in (empty,partial):
            source=transform(source,scope='all',axis=[1.,2.,3.],degrees=37.,origin=[0.,0.,0.])
            source['frozen_atom_ids']=source['atom_ids'][:1];source['protected_ids']=source['atom_ids'][:1]
            saved=copy.deepcopy(source);old_ports=port_descriptors(source)
            for mode,matrix in [('mirror',np.diag([1.,1.,-1.])),('invert',-np.eye(3))]:
                options=dict(scope='all',mode=mode,origin=[0.,0.,0.])
                if mode=='mirror':options['normal']=[0.,0.,1.]
                result=transform(source,**options);new_ports=port_descriptors(result)
                self.assertEqual(source['frozen_atom_ids'],result['frozen_atom_ids'])
                self.assertEqual(coordinates(source)[0],coordinates(result)[0]);self.assertTrue(result['atoms'][0]['qm'])
                self.assertEqual(len(source['atoms']),len(result['atoms']))
                self.assertEqual(source['atom_properties'],result['atom_properties'])
                mapping=result['geometry_edit']['geometry_center_reflections'][0]['old_to_new_slot']
                for old,new in enumerate(mapping):
                    self.assertEqual(source['geometry_centers'][0]['slots'][old],result['geometry_centers'][0]['slots'][new])
                    np.testing.assert_allclose(new_ports[new]['direction'],matrix@old_ports[old]['direction'],rtol=0,atol=3e-14)
            self.assertEqual(saved,source)

    def test_partial_mirror_updates_boundary_EZ_but_retained_dihedral_conflicts_refuse(self):
        source=core.chemical_request('from_smiles',smiles='F/C=C/Cl');ids=source['atom_ids']
        # Reflection of F in the plane through its C and perpendicular to the
        # F-to-C transverse direction preserves the boundary C-F bond length.
        points=np.array(coordinates(source));axis=points[2]-points[1];axis/=np.linalg.norm(axis)
        normal=points[0]-points[1];normal-=np.dot(normal,axis)*axis
        source['frozen_atom_ids']=ids[1:];before=copy.deepcopy(source)
        options=dict(mode='mirror',selected_ids=ids[:1],normal=normal.tolist(),origin=points[1].tolist())
        result=transform(source,**options)
        self.assertEqual(coordinates(source)[1:],coordinates(result)[1:]);self.assertEqual(ids[1:],result['frozen_atom_ids'])
        self.assertNotEqual(source['double_bond_stereo'],result['double_bond_stereo'])
        self.assertTrue(result['geometry_edit']['stereochemistry']['double_bond_stereo_changes'])
        self.assertEqual(before,source)
        source['internal_constraints']=[dict(kind='D',atom_ids=ids[:4],target=coordinate_value(points.tolist(),'D',[0,1,2,3]))]
        with self.assertRaisesRegex(ValueError,'已有内坐标约束'):transform(source,**options)

    def test_runtime_catalog_contains_all_translation_source_keys(self):
        catalog_path=Path(__file__).resolve().parents[2]/'czy_workbench'
        runtime=json.loads((catalog_path/'translations_en.json').read_text())
        source={line.split('\t',1)[0] for line in (catalog_path/'translations_en.tsv').read_text().splitlines() if line.strip()}
        self.assertFalse(source-set(runtime),'Translation source entries were omitted from the actual runtime asset')

    def test_geometric_and_mass_centers_have_independent_analytic_targets(self):
        xyz = [[1.,2.,3.],[5.,-2.,7.],[8.,1.,-1.],[40.,50.,60.]]
        ids = ['a','b','c','spectator']; selected = [0,1,2]
        masses = [1.,2.,3.,None]; snapshot = copy.deepcopy((xyz,masses))
        np.testing.assert_allclose(coordinate_center(xyz,selected),[14/3,1/3,3.],rtol=0,atol=1e-15)
        np.testing.assert_allclose(coordinate_center(xyz,selected,masses=masses),
                                   [35/6,1/6,14/6],rtol=0,atol=1e-15)
        for weighted, expected in [(False,[14/3,1/3,3.]),(True,[35/6,1/6,14/6])]:
            actual, details = rigid_edit(xyz,ids,[],dict(selected_ids=ids[:3],mode='center',
                mass_weighted=weighted,target=[-2.,3.,4.]),['spectator'],masses=masses)
            np.testing.assert_allclose(actual[:3],np.array(xyz[:3])+np.array([-2,3,4])-expected,
                                       rtol=0,atol=2e-15)
            self.assertEqual(xyz[3],actual[3]);self.assertEqual('center',details['mode'])
            self.assertEqual(weighted,details['coordinate_frame']['mass_weighted'])
            self.assertEqual([-2.,3.,4.],details['coordinate_frame']['target_angstrom'])
        self.assertEqual(snapshot,(xyz,masses))

    def test_center_requires_only_selected_registered_masses_and_strict_parameters(self):
        xyz = [[0.,0.,0.],[2.,0.,0.]]; ids = ['a','b']
        self.assertEqual([0.,0.,0.],coordinate_center(xyz,[0],masses=[1.,None]))
        for masses in ([1.,None],[True,2.],[0.,2.],[-1.,2.],[float('inf'),2.],[1.]):
            with self.subTest(masses=masses),self.assertRaises(ValueError):
                coordinate_center(xyz,[0,1],masses=masses)
        for indices in ([],[0,0],[True],[2]):
            with self.subTest(indices=indices),self.assertRaises(ValueError):coordinate_center(xyz,indices)
        for extra in (dict(mass_weighted=1),dict(target=[True,0,0]),dict(degrees=10),
                      dict(matrix=np.eye(3).tolist()),dict(origin=[0,0,0])):
            with self.subTest(extra=extra),self.assertRaises(ValueError):
                rigid_edit(xyz,ids,[],dict(scope='all',mode='center',**extra))
        with self.assertRaisesRegex(ValueError,'已登记正质量'):
            rigid_edit(xyz,ids,[],dict(scope='all',mode='center',mass_weighted=True))
        for mode in (True,[], 'unknown'):
            with self.subTest(mode=mode),self.assertRaisesRegex(ValueError,'未知三维'):
                rigid_edit(xyz,ids,[],dict(scope='all',mode=mode))
        for extra in (dict(mass_weighted=1),dict(translation=[0,0,0]),dict(axis=[0,0,1]),
                      dict(target=[0,0,0]),dict(matrix=np.eye(3).tolist())):
            with self.subTest(extra=extra),self.assertRaises(ValueError):
                rigid_edit(xyz,ids,[],dict(scope='all',mode='principal_axes',**extra))
        with self.assertRaisesRegex(ValueError,'二阶矩超出有限范围'):
            principal_coordinate_frame([[10000.,0,0],[-10000.,0,0]],ids,[0,1],masses=[1e300,1e300])

    def test_principal_frame_matches_analytic_inertia_and_active_rotation(self):
        points = np.array([[3.,0,0],[-3.,0,0],[0,2.,0],[0,-2.,0],[0,0,1.],[0,0,-1.]])
        ids = ['xp','xm','yp','ym','zp','zm']; indices = list(range(6))
        rotation = np.array([[.36,-.48,.8],[.8,.6,0],[-.48,.64,.6]])
        center = np.array([1.25,-2.5,3.75]); actual = points@rotation.T+center
        frame = principal_coordinate_frame(actual.tolist(),ids,indices)
        axes = np.array(frame['rotation']); expected = rotation@np.diag([18.,8.,2.])@rotation.T
        np.testing.assert_allclose(frame['center_angstrom'],center,rtol=0,atol=1e-15)
        np.testing.assert_allclose(frame['second_moment_tensor'],expected,rtol=0,atol=1e-14)
        np.testing.assert_allclose(frame['inertia_tensor'],28*np.eye(3)-expected,rtol=0,atol=1e-14)
        np.testing.assert_allclose(frame['principal_inertia_moments'],[10.,20.,26.],rtol=0,atol=1e-14)
        np.testing.assert_allclose(axes@expected@axes.T,np.diag([18.,8.,2.]),rtol=0,atol=1e-14)
        self.assertAlmostEqual(1.,np.linalg.det(axes),places=14)
        self.assertTrue(frame['axes_distinct']);self.assertFalse(frame['laboratory_gauge_used'])
        reference = principal_coordinate_frame(points.tolist(),ids,indices)
        np.testing.assert_allclose(axes@rotation,reference['rotation'],rtol=0,atol=1e-14)
        moved,details = rigid_edit(actual.tolist(),ids,[],dict(scope='all',mode='principal_axes'))
        np.testing.assert_allclose(moved,(actual-center)@axes.T+center,rtol=0,atol=1e-14)
        self.assertEqual(frame,details['coordinate_frame'])

    def test_principal_frame_reports_degeneracy_and_preserves_stable_id_gauge(self):
        ids = ['xp','xm','yp','ym','zp','zm']; indices = list(range(6))
        points = [[1.,0,0],[-1.,0,0],[0,1.,0],[0,-1.,0],[0,0,1.],[0,0,-1.]]
        frame = principal_coordinate_frame(points,ids,indices)
        self.assertFalse(frame['axes_distinct']);self.assertEqual([[0,1,2]],frame['eigenvalue_groups'])
        self.assertFalse(frame['laboratory_gauge_used'])
        rotation = np.array([[.36,-.48,.8],[.8,.6,0],[-.48,.64,.6]])
        moved = (np.array(points)@rotation.T+[1.,2.,3.]).tolist()
        covariant = principal_coordinate_frame(moved,ids,indices)
        np.testing.assert_allclose(np.array(covariant['rotation'])@rotation,frame['rotation'],rtol=0,atol=1e-14)
        order = [3,0,5,2,1,4]
        other = principal_coordinate_frame([points[i] for i in order],[ids[i] for i in order],indices)
        np.testing.assert_allclose(other['rotation'],frame['rotation'],rtol=0,atol=1e-14)
        for delta,distinct in [(1e-15,False),(1e-8,True)]:
            scaled = (np.array(points)*[3.,1.+delta,1.]).tolist()
            result = principal_coordinate_frame(scaled,ids,indices)
            self.assertEqual(distinct,result['axes_distinct'])
        for points in ([[1.,2.,3.]],[[1.,2.,3.],[-1.,-2.,-3.]]):
            result = principal_coordinate_frame(points,ids[:len(points)],list(range(len(points))))
            self.assertFalse(result['axes_distinct']);self.assertTrue(result['laboratory_gauge_used'])
            self.assertAlmostEqual(1.,np.linalg.det(result['rotation']),places=14)
            self.assertLessEqual(result['diagonalization_residual'],
                4096*np.finfo(float).eps*max(max(result['principal_second_moments']),np.finfo(float).tiny))

    def test_principal_mass_tensor_uses_the_same_center_and_physical_units(self):
        points = [[1.,0.,0.],[0.,2.,0.],[0.,0.,3.]]; masses = [1.,2.,4.]
        frame = principal_coordinate_frame(points,['a','b','c'],[0,1,2],masses=masses)
        center = np.array([1/7,4/7,12/7]); relative = np.array(points)-center
        # Independent particle inertia sum, without a covariance trace formula.
        inertia = sum(mass*(np.dot(r,r)*np.eye(3)-np.outer(r,r)) for mass,r in zip(masses,relative))
        np.testing.assert_allclose(frame['center_angstrom'],center,rtol=0,atol=1e-15)
        np.testing.assert_allclose(frame['inertia_tensor'],inertia,rtol=0,atol=1e-14)
        self.assertEqual('u*angstrom^2',frame['moment_unit']);self.assertEqual(7.,frame['total_mass_amu'])
        rotation = np.array(frame['rotation'])
        np.testing.assert_allclose(rotation@inertia@rotation.T,np.diag(frame['principal_inertia_moments']),
                                   rtol=0,atol=2e-14)

    def test_center_and_principal_modes_keep_frozen_boundary_and_noop_guards(self):
        xyz = [[1.,0.,0.],[3.,0.,0.],[20.,0.,0.]];ids = ['a','b','spectator']
        for mode in ('center','principal_axes'):
            edit = dict(selected_ids=ids[:2],mode=mode)
            if mode=='principal_axes':edit['origin']=[1.,1.,1.]
            with self.subTest(mode=mode),self.assertRaisesRegex(ValueError,'冻结'):
                rigid_edit(xyz,ids,[],edit,['a'])
        with self.assertRaisesRegex(ValueError,'边界'):
            rigid_edit(xyz,ids,[dict(a=1,b=2)],dict(selected_ids=['b'],mode='center'))
        centered = [[-1.,0.,0.],[1.,0.,0.]]
        same,details = rigid_edit(centered,ids[:2],[],dict(scope='all',mode='center'),ids[:2])
        self.assertEqual(centered,same);self.assertEqual([],details['moved_atom_ids'])

    def test_actual_registered_HD_mass_center_and_unknown_mass_refusal(self):
        def source(isotopes):
            block = 'mass center\n  CZY           3D\n\n  2  0  0  0  0  0  0  0  0  0999 V2000\n'
            block += '    0.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n'
            block += '    2.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n'
            block += 'M  ISO  2   1'+f'{isotopes[0]:4d}'+'   2'+f'{isotopes[1]:4d}'+'\nM  END\n'
            return core.chemical_request('model_info',molblock=block,atom_ids=['H1','H2'],
                coordinates=[[0.,0.,0.],[2.,0.,0.]],no_implicit_hydrogens=[True,True])
        for labels in ((1,1),(1,2),(2,2)):
            original = source(labels);m1,m2 = original['atomic_masses_amu']
            expected = 2*m2/(m1+m2)
            result = transform(original,scope='all',mode='center',mass_weighted=True)
            self.assertAlmostEqual(expected,result['geometry_edit']['origin'][0],places=14)
            np.testing.assert_allclose(coordinates(result),[[-expected,0,0],[2-expected,0,0]],rtol=0,atol=1e-14)
            self.assertEqual(labels,tuple(result['isotope_numbers']))
        unknown = source((1,299));self.assertIsNone(unknown['atomic_masses_amu'][1])
        with self.assertRaisesRegex(ValueError,'已登记正质量'):
            transform(unknown,scope='all',mode='center',mass_weighted=True)
        self.assertTrue(transform(unknown,scope='all',mode='center')['geometry_edit']['coordinates_changed'])

    def test_actual_principal_and_center_modes_preserve_source_stereo_constraints_and_frames(self):
        source = core.chemical_request('from_smiles',smiles='[13CH3][C@H](F)Cl.[Na+]')
        spectator = next(i for i,a in enumerate(source['atoms']) if a['element']=='Na')
        source['frozen_atom_ids']=[source['atom_ids'][spectator]];snapshot=copy.deepcopy(source)
        for mode in ('center','principal_axes'):
            result=transform(source,selected_ids=source['atom_ids'][:1],scope='components',mode=mode,mass_weighted=True)
            for key in ('atom_ids','bonds','atom_properties','formal_charges','isotope_numbers','stereocenters','layout2d'):
                self.assertEqual(source[key],result[key])
            self.assertEqual(coordinates(source)[spectator],coordinates(result)[spectator])
            self.assertFalse(result['coordinate_provenance']['optimized'])
            self.assertEqual(mode,result['coordinate_provenance']['last_change']['mode'])
        self.assertEqual(snapshot,source)
        source = core.chemical_request('from_smiles',smiles='CCCC');ids=source['atom_ids'];points=coordinates(source)
        source['internal_constraints']=[dict(kind=kind,atom_ids=ids[:count],
            target=coordinate_value(points,kind,list(range(count)))) for kind,count in [('B',2),('A',3),('D',4)]]
        for mode in ('center','principal_axes'):
            result=transform(source,scope='all',mode=mode)
            self.assertTrue(all(row['satisfied'] for row in result['geometry_edit']['constraint_observations']))
        source=create();source=site_request(source,action='fill_hydrogens',center_id=source['atom_ids'][0],length=1.09)
        source=transform(source,scope='all',axis=[1,2,3],degrees=71,translation=[2,-1,3])
        for mode in ('center','principal_axes'):
            result=transform(source,scope='all',mode=mode,mass_weighted=True)
            rotation=np.array(result['geometry_edit']['rotation'])
            for old,new in zip(port_descriptors(source),port_descriptors(result)):
                np.testing.assert_allclose(new['direction'],rotation@old['direction'],rtol=0,atol=1e-12)

    def test_raw_geometry_api_refuses_periodic_metadata_before_any_transform(self):
        source=core.chemical_request('from_smiles',smiles='O')
        periodic_keys = ['lattice_angstrom','fractional_coordinates','cell','cell_angstrom','cell_vectors',
                         'pbc','periodic','periodic_axes','bond_images','image_shifts']
        metadata = [{key:[]} for key in periodic_keys]
        metadata += [dict(bonds=[dict(a=1,b=2,**{key:[0,0,0]})])
                     for key in ('image','image_shift','image_shifts')]
        for extra in metadata:
            with self.subTest(extra=extra),self.assertRaisesRegex(ValueError,'周期镜像'):
                core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=source['atom_ids'],
                    coordinates=coordinates(source),rigid_transform=dict(scope='all',mode='center'),**extra)

    def test_absolute_coordinate_updates_are_atomic_and_do_not_round_source(self):
        xyz=[[.123456789012345,0.,0.],[2.,0.,0.],[0.,5.,0.]];ids=['a','b','fixed']
        # Swapping two disconnected points would collide if applied one at a
        # time; the final proposal is collision-free and preserves identity.
        updates=[dict(atom_id='a',position=xyz[1]),dict(atom_id='b',position=xyz[0])]
        before=copy.deepcopy((xyz,updates))
        actual,details=coordinate_update(xyz,ids,updates,['fixed'])
        self.assertEqual([xyz[1],xyz[0],xyz[2]],actual);self.assertEqual(['a','b'],details['moved_atom_ids'])
        self.assertEqual(before,(xyz,updates))
        same,details=coordinate_update(xyz,ids,[dict(atom_id='a',position=xyz[0])])
        self.assertEqual(xyz,same);self.assertEqual([],details['moved_atom_ids'])

    def test_absolute_coordinate_updates_reject_invalid_frozen_and_worsened_collisions(self):
        xyz=[[0.,0.,0.],[2.,0.,0.]];ids=['a','b']
        invalid=[[],[dict(atom_id='missing',position=[1,0,0])],
                 [dict(atom_id='a',position=[1,0,0])]*2,
                 [dict(atom_id='a',position=[True,0,0])],
                 [dict(atom_id='a',position=[float('nan'),0,0])],
                 [dict(atom_id='a',position=[10001,0,0])],
                 [dict(atom_id='a',position=[1,0,0],unit='bohr')],
                 [dict(atom_id='a',position=[2,0,0])]]
        for updates in invalid:
            with self.subTest(updates=updates),self.assertRaises(ValueError):coordinate_update(xyz,ids,updates)
        with self.assertRaisesRegex(ValueError,'冻结'):
            coordinate_update(xyz,ids,[dict(atom_id='a',position=[1,0,0])],['a'])
        self.assertEqual([[0.,0.,0.],[2.,0.,0.]],xyz)

    def test_absolute_coordinate_updates_use_the_existing_constraint_and_provenance_owner(self):
        source=core.chemical_request('from_smiles',smiles='[2H][13CH2]O');ids=source['atom_ids'];xyz=coordinates(source)
        constraint=dict(kind='B',atom_ids=ids[:2],target=math.dist(*xyz[:2]))
        updates=[dict(atom_id=identity,position=[v+d for v,d in zip(point,[.1234567890123,-.2,.31])]) for identity,point in zip(ids,xyz)]
        source['coordinate_provenance']=dict(kind='declared_initial_geometry',optimized=False)
        result=core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=ids,coordinates=xyz,
            layout2d=source['layout2d'],internal_constraints=[constraint],coordinate_provenance=source['coordinate_provenance'],
            coordinate_updates=updates)
        self.assertEqual([row['position'] for row in updates],coordinates(result))
        for key in ('atom_ids','bonds','formal_charges','isotope_numbers','layout2d'):self.assertEqual(source[key],result[key])
        self.assertEqual('coordinate_update',result['coordinate_provenance']['kind'])
        self.assertEqual(source['coordinate_provenance'],result['coordinate_provenance']['geometry_source'])
        self.assertEqual([constraint],result['internal_constraints']);self.assertFalse(result['coordinate_provenance']['optimized'])
        from tests.workbench.test_fragment_transfer import source_request
        next_updates=[dict(atom_id=identity,position=[v+.1 for v in point]) for identity,point in zip(ids,coordinates(result))]
        repeated=core.chemical_request('model_geometry',**source_request(result),coordinate_updates=next_updates)
        self.assertEqual(source['coordinate_provenance'],repeated['coordinate_provenance']['geometry_source'])
        self.assertEqual(next_updates,repeated['coordinate_provenance']['last_change']['updates'])
        with self.assertRaisesRegex(ValueError,'不能同时'):
            core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=ids,coordinates=xyz,
                coordinate_updates=updates,atom_displacement=dict(atom_id=ids[0],translation=[1,0,0]))

    def test_absolute_coordinate_updates_cannot_bypass_b_a_d_or_defined_stereo(self):
        for smiles,kind,count in [('O','B',2),('O','A',3),('CCCC','D',4)]:
            source=core.chemical_request('from_smiles',smiles=smiles);ids=source['atom_ids'];xyz=coordinates(source)
            target=[v+d for v,d in zip(xyz[count-1],[.17,-.12,.09])]
            with self.subTest(kind=kind),self.assertRaisesRegex(ValueError,'已有内坐标约束'):
                core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=ids,coordinates=xyz,
                    internal_constraints=[dict(kind=kind,atom_ids=ids[:count],target=coordinate_value(xyz,kind,list(range(count))))],
                    coordinate_updates=[dict(atom_id=ids[count-1],position=target)])
        for smiles in ('[C@H](F)(Cl)Br','F/C=C/Cl'):
            source=core.chemical_request('from_smiles',smiles=smiles);xyz=np.array(coordinates(source))
            if '@' in smiles:
                fixed=xyz[[2,3,4]];normal=np.cross(fixed[1]-fixed[0],fixed[2]-fixed[0]);normal/=np.linalg.norm(normal);index=1
                target=xyz[index]-2*np.dot(xyz[index]-fixed[0],normal)*normal
            else:
                index=0;axis=xyz[2]-xyz[1];axis/=np.linalg.norm(axis);vector=xyz[0]-xyz[1]
                target=xyz[1]+2*np.dot(vector,axis)*axis-vector
            with self.subTest(smiles=smiles),self.assertRaisesRegex(ValueError,'立体构型'):
                core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=source['atom_ids'],coordinates=xyz.tolist(),
                    coordinate_updates=[dict(atom_id=source['atom_ids'][index],position=target.tolist())])

    def test_point_displacement_updates_the_real_graph_with_full_source_precision(self):
        source=core.chemical_request('from_smiles',smiles='[2H]O');xyz=coordinates(source)
        delta=[.012345678901,-.023456789012,.005678901234]
        result=core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=source['atom_ids'],
            coordinates=xyz,layout2d=source['layout2d'],atom_displacement=dict(atom_id=source['atom_ids'][1],translation=delta))
        np.testing.assert_allclose(coordinates(result)[1],np.array(xyz[1])+delta,atol=1e-14,rtol=0)
        self.assertEqual(xyz[0],coordinates(result)[0]);self.assertEqual(xyz[2:],coordinates(result)[2:])
        for key in ['bonds','atom_ids','isotope_numbers','formal_charges','layout2d']:self.assertEqual(source[key],result[key])
        self.assertEqual('atom_displacement',result['coordinate_provenance']['kind'])
        self.assertEqual('atom_displacement',result['geometry_edit']['kind'])

    def test_point_displacement_enforces_existing_b_a_d_constraints(self):
        for smiles,kind,count in [('O','B',2),('O','A',3),('CCCC','D',4)]:
            source=core.chemical_request('from_smiles',smiles=smiles);ids=source['atom_ids'];xyz=coordinates(source)
            row=dict(kind=kind,atom_ids=ids[:count],target=coordinate_value(xyz,kind,list(range(count))))
            with self.subTest(kind=kind),self.assertRaisesRegex(ValueError,'已有内坐标约束'):
                core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=ids,coordinates=xyz,
                    internal_constraints=[row],atom_displacement=dict(atom_id=ids[count-1],translation=[.17,-.12,.09]))

    def test_point_displacement_refuses_frozen_invalid_colliding_and_mixed_operations(self):
        source=core.chemical_request('from_smiles',smiles='O');ids=source['atom_ids'];xyz=coordinates(source)
        base=dict(molblock=source['molblock'],atom_ids=ids,coordinates=xyz)
        for edit,extra in [(dict(atom_id=ids[0],translation=[1,0,0]),dict(frozen_ids=ids[:1])),
                           (dict(atom_id='missing',translation=[1,0,0]),{}),
                           (dict(atom_id=ids[0],translation=[True,0,0]),{}),
                           (dict(atom_id=ids[0],translation=[float('nan'),0,0]),{}),
                           (dict(atom_id=ids[0],translation=[b-a for a,b in zip(xyz[0],xyz[1])]),{}),
                           (dict(atom_id=ids[0],translation=[1,0,0]),dict(rigid_transform=dict(scope='all')))]:
            with self.subTest(edit=edit,extra=extra),self.assertRaises(ValueError):
                core.chemical_request('model_geometry',**base,atom_displacement=edit,**extra)
        self.assertEqual(xyz,coordinates(source))

    def test_point_displacement_cannot_invert_defined_tetrahedral_or_double_bond_stereo(self):
        for smiles in ('[C@H](F)(Cl)Br','F/C=C/Cl'):
            source=core.chemical_request('from_smiles',smiles=smiles);xyz=np.array(coordinates(source))
            if '@' in smiles:
                fixed=xyz[[2,3,4]];normal=np.cross(fixed[1]-fixed[0],fixed[2]-fixed[0])
                normal/=np.linalg.norm(normal);index=1
                target=xyz[index]-2*np.dot(xyz[index]-fixed[0],normal)*normal
            else:
                index=0;axis=xyz[2]-xyz[1];axis/=np.linalg.norm(axis);vector=xyz[0]-xyz[1]
                target=xyz[1]+2*np.dot(vector,axis)*axis-vector
            with self.subTest(smiles=smiles),self.assertRaisesRegex(ValueError,'立体构型'):
                core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=source['atom_ids'],
                    coordinates=xyz.tolist(),atom_displacement=dict(atom_id=source['atom_ids'][index],
                    translation=(target-xyz[index]).tolist()))
            self.assertEqual(xyz.tolist(),coordinates(source))

    def test_active_axis_rotation_has_an_independent_analytic_solution(self):
        xyz=[[1.,0.,0.],[0.,2.,0.],[-1.,0.,3.],[20.,20.,20.]];ids=['a','b','c','s']
        actual,details=rigid_edit(xyz,ids,[],dict(selected_ids=ids[:3],axis=[0,0,2],degrees=90,
            translation=[2,3,4],origin=[0,0,0]))
        np.testing.assert_allclose(actual[:3],[[2,4,4],[0,3,4],[2,2,7]],rtol=0,atol=1e-12)
        self.assertEqual(xyz[3],actual[3]);self.assertLess(details['max_selected_pair_error_angstrom'],1e-12)
        centroid,details=rigid_edit(xyz,ids,[],dict(selected_ids=ids[:3],axis=[1,2,3],degrees=137))
        np.testing.assert_allclose(np.mean(centroid[:3],axis=0),np.mean(xyz[:3],axis=0),rtol=0,atol=1e-12)

    def test_reflection_scale_shear_nonfinite_and_ambiguous_rotations_refuse(self):
        for edit in [dict(matrix=[[-1,0,0],[0,1,0],[0,0,1]]),dict(matrix=[[2,0,0],[0,1,0],[0,0,1]]),
            dict(matrix=[[1,.1,0],[0,1,0],[0,0,1]]),dict(matrix=[[1,0,0],[0,1,0],[0,0,float('nan')]]),
            dict(matrix=[[1,0,0],[0,1,0],[0,0,1]],axis=[1,0,0]),dict(axis=[0,0,0]),
            dict(degrees=True),dict(degrees=361)]:
            with self.subTest(edit=edit),self.assertRaises(ValueError):proper_rotation(edit)
        for edit in [dict(scope='all',scale=2),dict(scope='all',unit='bohr')]:
            with self.subTest(edit=edit),self.assertRaisesRegex(ValueError,'未知参数'):
                rigid_edit([[0.,0.,0.]],['a'],[],edit)

    def test_fixed_boundary_and_frozen_axis_are_preserved_without_tearing_a_branch(self):
        xyz=[[0.,0.,0.],[1.,0.,0.],[2.,1.,0.]];ids=['a','b','c'];edges=[dict(a=1,b=2),dict(a=2,b=3)]
        edit=dict(selected_ids=ids[1:],axis=[1,0,0],degrees=90,origin=[0,0,0])
        result,details=rigid_edit(xyz,ids,edges,edit,frozen_ids=['b'])
        self.assertEqual(xyz[0],result[0]);self.assertEqual(xyz[1],result[1])
        np.testing.assert_allclose(result[2],[2,0,1],rtol=0,atol=1e-12)
        self.assertLess(details['max_crossing_edge_error_angstrom'],1e-12)
        with self.assertRaisesRegex(ValueError,'边界'):rigid_edit(xyz,ids,edges,dict(edit,translation=[.2,0,0]))
        with self.assertRaisesRegex(ValueError,'冻结'):rigid_edit(xyz,ids,edges,edit,frozen_ids=['c'])

    def test_scope_and_terminal_h_expansion_are_explicit_and_identity_based(self):
        ids=['C','H','D','N','Hn'];elements=['C','H','H','N','H']
        bonds=[dict(a=1,b=2,order='1'),dict(a=1,b=3,order='1'),dict(a=4,b=5,order='1')]
        self.assertEqual([0],rigid_selection(ids,bonds,dict(selected_ids=['C']),elements))
        self.assertEqual([0,1,2],rigid_selection(ids,bonds,dict(selected_ids=['C'],include_terminal_hydrogens=True),elements))
        self.assertEqual([3,4],rigid_selection(ids,bonds,dict(selected_ids=['N'],scope='components'),elements))
        self.assertEqual(list(range(5)),rigid_selection(ids,bonds,dict(scope='all'),elements))
        for edit in [dict(selected_ids=[]),dict(selected_ids=['foreign']),dict(selected_ids=['C','C']),
                     dict(selected_ids=['C'],include_terminal_hydrogens='yes'),dict(selected_ids=['C'],scope=[])]:
            with self.subTest(edit=edit),self.assertRaises(ValueError):rigid_selection(ids,bonds,edit,elements)

    def test_terminal_h_expansion_keeps_real_nuclides_and_their_frozen_protection(self):
        source=core.chemical_request('from_smiles',smiles='[2H]C')
        carbon=next(i for i,a in enumerate(source['atoms']) if a['element']=='C')
        deuterium=source['isotope_numbers'].index(2)
        source['frozen_atom_ids']=[source['atom_ids'][deuterium]]
        snapshot=copy.deepcopy(source)
        with self.assertRaisesRegex(ValueError,'冻结'):
            transform(source,selected_ids=[source['atom_ids'][carbon]],include_terminal_hydrogens=True,translation=[1,0,0])
        self.assertEqual(snapshot,source)
        source['frozen_atom_ids']=[]
        result=transform(source,selected_ids=[source['atom_ids'][carbon]],include_terminal_hydrogens=True,translation=[1,0,0])
        self.assertEqual(source['isotope_numbers'],result['isotope_numbers'])
        self.assertEqual(set(source['atom_ids']),set(result['geometry_edit']['selected_atom_ids']))

    def test_partial_double_bond_rotation_cannot_silently_invert_defined_ez(self):
        source=core.chemical_request('from_smiles',smiles='F/C=C/F');xyz=coordinates(source)
        selected=[source['atom_ids'][2],source['atom_ids'][3]]
        selected.extend(source['atom_ids'][edge['b']-1] for edge in source['bonds']
                        if edge['a']==3 and source['atoms'][edge['b']-1]['element']=='H')
        axis=[b-a for a,b in zip(xyz[1],xyz[2])];snapshot=copy.deepcopy(source)
        with self.assertRaisesRegex(ValueError,'立体构型'):
            transform(source,selected_ids=selected,axis=axis,degrees=180,origin=xyz[1])
        self.assertEqual(snapshot,source)

    def test_real_chiral_nuclide_component_retains_graph_stereo_and_spectator_exactly(self):
        source=core.chemical_request('from_smiles',smiles='[13CH3][C@H](F)Cl.[Na+]')
        snapshot=copy.deepcopy(source)
        spectator=next(i for i,a in enumerate(source['atoms']) if a['element']=='Na')
        source['frozen_atom_ids']=[source['atom_ids'][spectator]]
        result=transform(source,selected_ids=source['atom_ids'][:1],scope='components',
            axis=[1,2,3],degrees=71,translation=[4,2,-3])
        for key in ['bonds','atom_ids','formal_charges','isotope_numbers','atom_properties','stereocenters','layout2d']:
            self.assertEqual(source[key],result[key])
        self.assertEqual(coordinates(source)[spectator],coordinates(result)[spectator])
        original=independent(source);reread=independent(result)
        self.assertEqual(original['smiles'],reread['smiles']);self.assertEqual(original['bonds'],reread['bonds'])
        self.assertEqual(snapshot,{k:v for k,v in source.items() if k!='frozen_atom_ids'})

    def test_original_branch_constraint_bypass_is_closed_at_the_shared_geometry_entrance(self):
        source=core.chemical_request('from_smiles',smiles='O');ids=source['atom_ids'];xyz=coordinates(source)
        row=dict(kind='B',atom_ids=ids[:2],target=math.dist(xyz[0],xyz[1]))
        with self.assertRaisesRegex(ValueError,'已有内坐标约束'):
            core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=ids,coordinates=xyz,
                internal_constraints=[row],geometry_edit=dict(kind='B',atom_ids=ids[:2],target=row['target']+.2))
        source['internal_constraints']=[row]
        result=transform(source,scope='all',translation=[1,2,3],axis=[0,1,0],degrees=37)
        self.assertTrue(result['geometry_edit']['constraint_observations'][0]['satisfied'])

    def test_angle_and_dihedral_constraints_also_apply_to_direct_branch_edits(self):
        source=core.chemical_request('from_smiles',smiles='CCCC');ids=source['atom_ids'];xyz=coordinates(source)
        for kind,count in [('A',3),('D',4)]:
            indices=list(range(count));value=coordinate_value(xyz,kind,indices)
            target=value-10 if value>160 else value+10
            row=dict(kind=kind,atom_ids=ids[:count],target=value)
            with self.subTest(kind=kind),self.assertRaisesRegex(ValueError,'已有内坐标约束'):
                core.chemical_request('model_geometry',molblock=source['molblock'],atom_ids=ids,coordinates=xyz,
                    internal_constraints=[row],geometry_edit=dict(kind=kind,atom_ids=ids[:count],target=target))

    def test_cross_fragment_constraint_conflicts_refuse_and_internal_rigid_constraints_pass(self):
        source=core.chemical_request('from_smiles',smiles='O.[Na+]');xyz=coordinates(source)
        oxygen=next(i for i,a in enumerate(source['atoms']) if a['element']=='O')
        sodium=next(i for i,a in enumerate(source['atoms']) if a['element']=='Na')
        source['internal_constraints']=[dict(kind='B',atom_ids=[source['atom_ids'][oxygen],source['atom_ids'][sodium]],
            target=math.dist(xyz[oxygen],xyz[sodium]))]
        # Separate components may overlap in an initial embedding; give the
        # spectator an explicit nondegenerate source separation for this test.
        if source['internal_constraints'][0]['target']<.2:
            source['atoms'][sodium]['x']+=5;xyz=coordinates(source)
            source['internal_constraints'][0]['target']=math.dist(xyz[oxygen],xyz[sodium])
        with self.assertRaisesRegex(ValueError,'内坐标约束'):
            transform(source,selected_ids=[source['atom_ids'][oxygen]],scope='components',translation=[0,0,2])
        result=transform(source,scope='all',translation=[2,3,4])
        self.assertTrue(result['geometry_edit']['constraint_observations'][0]['satisfied'])

    def test_directed_v3000_connections_are_not_retyped_by_rotation(self):
        source=cisplatin();result=transform(source,scope='all',axis=[1,1,0],degrees=113,translation=[2,-3,1])
        self.assertEqual(source['bonds'],result['bonds']);self.assertIn('V3000',result['molblock'])
        self.assertEqual(independent(source)['bonds'],independent(result)['bonds'])
        self.assertEqual(source['isotope_numbers'],result['isotope_numbers'])

    def test_open_geometry_frames_rotate_even_when_a_frozen_center_is_on_the_axis(self):
        source=create('Fe','octahedral',['in']*6,charge=3)
        source['frozen_atom_ids']=source['atom_ids']
        result=transform(source,scope='all',axis=[0,0,1],degrees=90,origin=[0,0,0])
        self.assertEqual(coordinates(source),coordinates(result));self.assertFalse(result['geometry_edit']['no_change'])
        np.testing.assert_allclose(result['geometry_centers'][0]['frame'],[[0,-1,0],[1,0,0],[0,0,1]],atol=1e-12,rtol=0)
        self.assertEqual(source['atom_ids'],result['geometry_edit']['reoriented_center_ids'])
        reread=site_request(result,operation='model_info');self.assertEqual(result['geometry_centers'],reread['geometry_centers'])

    def test_complete_site_frames_and_actual_ligand_positions_rotate_together(self):
        source=create();source=site_request(source,action='fill_hydrogens',center_id=source['atom_ids'][0],length=1.09)
        result=transform(source,scope='all',axis=[1,2,3],degrees=71,translation=[1,2,3])
        rotation=np.array(result['geometry_edit']['rotation']);points=np.array(coordinates(result))
        for old,new in zip(port_descriptors(source),port_descriptors(result)):
            np.testing.assert_allclose(new['direction'],rotation@old['direction'],atol=1e-12,rtol=0)
            root=result['atom_ids'].index(new['occupant_id']);vector=points[root]-points[0]
            np.testing.assert_allclose(vector/np.linalg.norm(vector),new['direction'],atol=1e-12,rtol=0)
        self.assertEqual(source['bonds'],result['bonds'])

    def test_noop_preserves_geometry_provenance_and_does_not_accumulate_parent_chains(self):
        source=core.chemical_request('from_smiles',smiles='CCO')
        source['coordinate_provenance']=dict(kind='embedded_geometry',seed=42)
        noop=transform(source,scope='all')
        self.assertTrue(noop['geometry_edit']['no_change']);self.assertEqual(source['coordinate_provenance'],noop['coordinate_provenance'])
        moved=transform(source,scope='all',translation=[1,0,0])
        moved=transform(moved,scope='all',translation=[0,1,0])
        self.assertEqual(source['coordinate_provenance'],moved['coordinate_provenance']['geometry_source'])

    def test_new_serious_collisions_refuse_without_modifying_the_input(self):
        xyz=[[0.,0.,0.],[2.,0.,0.]];snapshot=copy.deepcopy(xyz)
        with self.assertRaisesRegex(ValueError,'严重原子重合'):
            rigid_edit(xyz,['a','b'],[],dict(selected_ids=['a'],translation=[1.9,0,0]))
        self.assertEqual(snapshot,xyz)

    def test_drawing_translation_rotation_and_scale_are_separate_from_real_coordinates(self):
        source=core.chemical_request('from_smiles',smiles='[13CH3][C@H](F)Cl')
        snapshot=copy.deepcopy(source);ids=source['atom_ids'];points=source['layout2d']
        result=layout_edit(points,ids,source['bonds'],dict(scope='all',translation=[2,3],degrees=90,scale=2),
            [a['element'] for a in source['atoms']])
        np.testing.assert_allclose(np.mean(result,axis=0),np.mean(points,axis=0)+[2,3],rtol=0,atol=1e-12)
        self.assertAlmostEqual(2*math.dist(points[0],points[1]),math.dist(result[0],result[1]),places=10)
        self.assertEqual(snapshot,source)
        selected=layout_edit(points,ids,source['bonds'],dict(selected_ids=ids[:1],translation=[1,2]))
        self.assertEqual(points[1:],selected[1:])
        for scale in [0,-1,101,float('nan'),True]:
            with self.subTest(scale=scale),self.assertRaises(ValueError):
                layout_edit(points,ids,source['bonds'],dict(scope='all',scale=scale))


def chemical_runtime_test(method):
    """Keep RDKit checks in the configured engine when the Qt suite drives them."""
    @functools.wraps(method)
    def checked(self):
        if importlib.util.find_spec('rdkit') is not None:return method(self)
        program=core.configuration()['chemical_python']
        run=subprocess.run([program,'-B','-m','unittest',
            'tests.workbench.test_selection_transform.'+type(self).__name__+'.'+method.__name__],
            cwd=Path(__file__).resolve().parents[2],capture_output=True,text=True,timeout=240,
            env=core.environment(program,threads=2))
        self.assertEqual(0,run.returncode,run.stdout+'\n'+run.stderr)
    return checked


class StructureReorder(unittest.TestCase):
    @staticmethod
    def request(source,order):
        from czy_workbench.molecular_backend import atom_metadata
        return dict(operation='model_geometry',molblock=source['molblock'],atom_ids=list(source['atom_ids']),
            coordinates=coordinates(source),layout2d=copy.deepcopy(source['layout2d']),
            no_implicit_hydrogens=[r['no_implicit'] for r in source['atom_properties']],
            atom_metadata=atom_metadata(source),frozen_ids=source.get('frozen_atom_ids',[]),
            protected_ids=[i for i,a in zip(source['atom_ids'],source['atoms']) if a['qm']],
            internal_constraints=source.get('internal_constraints',[]),geometry_centers=source.get('geometry_centers',[]),
            stereo_bond_preferences=source.get('stereo_bond_preferences',[]),
            coordinate_provenance=copy.deepcopy(source.get('coordinate_provenance')),
            preparation_state=source.get('preparation_state','existing_geometry'),
            **({'fragment_transfer':source['fragment_transfer']} if 'fragment_transfer'in source else {}),
            structure_transform=dict(mode='reorder',atom_ids=list(order)))

    def apply(self,source,order):
        from czy_workbench.molecular_backend import execute
        request=self.request(source,order);saved=copy.deepcopy(request)
        result=execute(request);self.assertEqual(saved,request);return result

    def assert_preserved(self,source,result):
        def atoms(graph):
            return {i:(dict(a,index=0),*[graph[k][n] for k in ('layout2d','formal_charges','isotope_numbers',
                'implicit_hydrogens_by_atom','atom_properties','atomic_masses_amu')])
                for n,(i,a) in enumerate(zip(graph['atom_ids'],graph['atoms']))}
        def edges(graph):
            return {((graph['atom_ids'][b['a']-1],graph['atom_ids'][b['b']-1]) if b['kind']=='dative'
                else tuple(sorted((graph['atom_ids'][b['a']-1],graph['atom_ids'][b['b']-1])))):
                {k:v for k,v in b.items()if k not in ('a','b')}for b in graph['bonds']}
        self.assertEqual(atoms(source),atoms(result));self.assertEqual(edges(source),edges(result))
        for key in ('geometry_centers','internal_constraints','stereo_bond_preferences','frozen_atom_ids','fragment_transfer'):
            self.assertEqual(source.get(key,[]),result.get(key,[]))
        for graph in (source,result):
            self.assertEqual(list(range(1,len(graph['atoms'])+1)),[a['index']for a in graph['atoms']])
        before={source['atom_ids'][r['atom']-1]:r['CIP']for r in source['stereocenters']}
        after={result['atom_ids'][r['atom']-1]:r['CIP']for r in result['stereocenters']}
        self.assertEqual(before,after)
        def potential(graph):
            return {(r['kind'],tuple(sorted(r['atom_ids'])),r['specified'])for r in graph['potential_stereochemistry']}
        self.assertEqual(potential(source),potential(result))
        for row in result['potential_stereochemistry']:
            self.assertEqual(row['atom_ids'],[result['atom_ids'][i-1]for i in row['atom_indices']])

    @chemical_runtime_test
    def test_actual_graphs_inverse_composition_and_portable_molblock(self):
        fixture=json.loads((Path(__file__).with_name('fixtures')/'mirror-pseudo-decalin.json').read_text())
        sources=[core.chemical_request('from_smiles',smiles=s)for s in
                 ('[2H][13C@H](F)Cl','F/C=C/Cl','c1ccncc1','[CH2]C')]
        sources.extend((core.chemical_request('model_info',**fixture['request']),cisplatin()))
        for source in sources:
            ids=source['atom_ids'];source['frozen_atom_ids']=ids[::2];source['internal_constraints']=[]
            source['stereo_bond_preferences']=[];source['geometry_centers']=[]
            source['coordinate_provenance']=dict(kind='retained-source',source_order=list(ids),centers=[1,2])
            for n,a in enumerate(source['atoms']):
                a.update(name='label-'+str(n),chain='A',residue='保留',resid=str(20-n),serial=500-n,qm=n%3==1)
            saved=copy.deepcopy(source)
            for order in (ids[::-1],ids[::2]+ids[1::2],ids[1:]+ids[:1]):
                result=self.apply(source,order);self.assertEqual(order,result['atom_ids']);self.assert_preserved(source,result)
                inverse=self.apply(result,ids);self.assert_preserved(source,inverse)
                direct=self.apply(source,order[1:]+order[:1]);composed=self.apply(result,order[1:]+order[:1])
                self.assert_preserved(direct,composed)
                details=result['geometry_edit'];self.assertEqual(0,details['index_base'])
                self.assertEqual(order,[ids[i]for i in details['new_to_old_index']])
                self.assertEqual(ids,[order[i]for i in details['old_to_new_index']])
                self.assertEqual(source['coordinate_provenance'],result['coordinate_provenance']['geometry_source'])
            readback=independent(result)
            self.assertEqual([a['element']for a in result['atoms']],[a['element']for a in readback['atoms']])
            self.assertEqual([a['isotope']for a in readback['atoms']],result['isotope_numbers'])
            actual_edges={(result['atom_ids'][r['a']-1],result['atom_ids'][r['b']-1],r['type'])for r in readback['bonds']}
            expected_edges={(result['atom_ids'][r['a']-1],result['atom_ids'][r['b']-1],r['rdkit_type'])for r in result['bonds']}
            self.assertEqual(expected_edges,actual_edges)
            self.assertLessEqual(max(abs(a-b)for x,y in zip(coordinates(result),readback['xyz'])for a,b in zip(x,y)),5.1e-5)
            self.assertEqual(saved,source)

    @chemical_runtime_test
    def test_actual_constraint_freeze_QM_and_lineage_with_noop(self):
        source=core.chemical_request('from_smiles',smiles='[13CH3][C@H](F)Cl');ids=source['atom_ids']
        source.update(frozen_atom_ids=ids[:2],geometry_centers=[],stereo_bond_preferences=[],
            internal_constraints=[dict(kind=k,atom_ids=ids[:n],target=coordinate_value(coordinates(source),k,list(range(n))))
                for k,n in [('B',2),('A',3),('D',4)]],coordinate_provenance=dict(kind='original',current=[1,2,3]))
        source['atoms'][0]['qm']=True
        source['fragment_transfer']=dict(id_map={'historical-'+str(n):i for n,i in enumerate(ids)},caps=[],
            selection_report=dict(atom_ids=['historical-'+str(n)for n in range(len(ids))],atom_count=len(ids)),discarded_external_constraints=[])
        result=self.apply(source,ids[::-1]);self.assert_preserved(source,result)
        noop=self.apply(source,ids);self.assertTrue(noop['geometry_edit']['no_change']);self.assert_preserved(source,noop)
        self.assertEqual(source['coordinate_provenance'],noop['coordinate_provenance'])
        request=self.request(source,ids[::-1]);request.pop('operation');actual=core.chemical_request('model_geometry',**request)
        self.assert_preserved(source,actual)

    @chemical_runtime_test
    def test_all_actual_catalog_frames_open_sites_and_donor_roles(self):
        for name,spec in CATALOG.items():
            source=create('Fe',name,['in'if i%2 else 'out'for i in range(len(spec['directions']))],charge=3)
            # Retain open slots as well as an actual directed ligand.
            source=site_request(source,action='attach',center_id=source['atom_ids'][0],site=0,
                length=2.,attachment=dict(type='atom',element='N',charge=0))
            source.update(frozen_atom_ids=source['atom_ids'][:1],internal_constraints=[],stereo_bond_preferences=[])
            source['atoms'][0]['qm']=True;before=port_descriptors(source)
            result=self.apply(source,source['atom_ids'][::-1]);self.assert_preserved(source,result)
            self.assertEqual(before,port_descriptors(result))

    @chemical_runtime_test
    def test_2D_known_chirality_zero_connection_and_unknown_mass(self):
        from rdkit import Chem
        from rdkit.Chem import rdDepictor
        from czy_workbench.molecular_backend import describe
        mol=Chem.MolFromSmiles('[C@H](F)(Cl)Br');rdDepictor.Compute2DCoords(mol)
        chiral=describe(mol);self.assertTrue(chiral['stereocenters'])
        self.assert_preserved(chiral,self.apply(chiral,chiral['atom_ids'][::-1]))
        rw=Chem.RWMol()
        for isotope in (0,299):
            atom=Chem.Atom('H');atom.SetNoImplicit(True);atom.SetIsotope(isotope);rw.AddAtom(atom)
        rw.AddBond(0,1,Chem.BondType.ZERO);conf=Chem.Conformer(2);conf.SetAtomPosition(1,[2.,0.,0.]);rw.AddConformer(conf)
        Chem.SanitizeMol(rw);source=describe(rw.GetMol());self.assertIsNone(source['atomic_masses_amu'][1])
        result=self.apply(source,source['atom_ids'][::-1]);self.assert_preserved(source,result)
        self.assertEqual('zero',result['bonds'][0]['kind']);self.assertIsNone(result['atomic_masses_amu'][0])

    @chemical_runtime_test
    def test_500_actual_nuclei_without_generation_or_optimizer(self):
        from rdkit import Chem
        from rdkit.Chem import AllChem,rdDistGeom
        from unittest.mock import patch
        from czy_workbench.molecular_backend import describe
        rw=Chem.RWMol();conf=Chem.Conformer(500)
        for i in range(500):
            atom=Chem.Atom('He');atom.SetNoImplicit(True);rw.AddAtom(atom);conf.SetAtomPosition(i,[i%10,(i//10)%10,i//100])
        rw.AddConformer(conf);Chem.SanitizeMol(rw);source=describe(rw.GetMol())
        with patch.object(rdDistGeom,'EmbedMolecule',side_effect=AssertionError('Unexpected embedding')),\
             patch.object(rdDistGeom,'EmbedMultipleConfs',side_effect=AssertionError('Unexpected conformer generation')),\
             patch.object(AllChem,'MMFFOptimizeMolecule',side_effect=AssertionError('Unexpected optimization')),\
             patch.object(AllChem,'UFFOptimizeMolecule',side_effect=AssertionError('Unexpected optimization')):
            result=self.apply(source,source['atom_ids'][::-1]);self.assert_preserved(source,result)

    @chemical_runtime_test
    def test_malformed_permutations_mixed_operations_periodic_and_metadata_refuse(self):
        from czy_workbench.molecular_backend import execute
        source=core.chemical_request('from_smiles',smiles='O');ids=source['atom_ids'];request=self.request(source,ids)
        for value in (None,[],ids[:-1],ids+[ids[0]],[ids[0]]*len(ids),[True]*len(ids),[[]]*len(ids),['missing']*len(ids)):
            bad=copy.deepcopy(request);bad['structure_transform']['atom_ids']=value
            with self.subTest(value=value),self.assertRaises(ValueError):execute(bad)
        for key in ('geometry_edit','rigid_transform','atom_displacement','coordinate_updates','cell'):
            bad=dict(request,**{key:{}})
            with self.subTest(key=key),self.assertRaises(ValueError):execute(bad)
        for patch in ({'mode':'crop'},{'scope':'all'},{'atom_ids':ids[:-1]}):
            bad=copy.deepcopy(request);bad['structure_transform'].update(patch)
            with self.assertRaises(ValueError):execute(bad)
        bad=copy.deepcopy(request);bad['atom_metadata'][0]['serial']=True
        with self.assertRaises(ValueError):execute(bad)
        bad=copy.deepcopy(request);bad['internal_constraints']=[dict(kind='B',atom_ids=ids[:2],
            target=math.dist(*coordinates(source)[:2]),unit='bohr')]
        with self.assertRaisesRegex(ValueError,'不能删改'):execute(bad)
        center=create();center_request=self.request(center,center['atom_ids'])
        for location in ('center','slot'):
            bad=copy.deepcopy(center_request);row=bad['geometry_centers'][0]
            if location=='slot':row=row['slots'][0]
            row['scientific_reference']=dict(source_atom_indices=[1,2])
            with self.subTest(location=location),self.assertRaisesRegex(ValueError,'不能删改'):execute(bad)


class ReorderSettings(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.source=core.chemical_request('from_smiles',smiles='[2H][13C@H](F)Cl')

    def graph(self,order):
        result=copy.deepcopy(self.source);ids=result['atom_ids'];permutation=[ids.index(i)for i in order]
        for key in ('atoms','formal_charges','isotope_numbers','atom_properties'):
            result[key]=[result[key][i]for i in permutation]
        result['atom_ids']=list(order);return result

    def options(self):
        ids=self.source['atom_ids'];end=[dict(a,atom_id=i,isotope=m,x=a['x']+.125)
            for a,i,m in zip(self.source['atoms'],ids,self.source['isotope_numbers'])]
        axes=[dict(kind=k,atom_indices=list(range(n)),start=a,stop=b,points=2,**({'path':'shortest'}if k=='D'else {}))
              for k,n,a,b in [('B',2,1.,2.),('A',3,95.,105.),('D',4,179.,-179.)]]
        return dict(scan=dict(axes=axes,traversal='serpentine'),scan_atom_ids=[ids[:2],ids[:3],ids[:4]],
            neb=dict(end_atoms=end,endpoint_source='/retained/original.json',endpoint_sha256='a'*64,images=5,steps=77),
            fields=dict(kinds=['orbital'],orbital_indices=[2,3]),solvent=dict(model='C-PCM',epsilon=78.3553),run_time_limit_minutes=90)

    def test_live_identity_is_order_independent_without_rewriting_archived_graph_hash(self):
        from czy_workbench.molecular_backend import electronic_settings_identity
        source=copy.deepcopy(self.source);request=StructureReorder.request(source,source['atom_ids'][::-1]);request.pop('operation')
        result=core.chemical_request('model_geometry',**request);key=electronic_settings_identity(source)
        self.assertNotEqual(source['graph_fingerprint'],result['graph_fingerprint'])
        self.assertEqual(key,electronic_settings_identity(result))
        changed=copy.deepcopy(source);changed['atoms'][0].update(x=17.,name='new-label',qm=True);changed['frozen_atom_ids']=source['atom_ids']
        self.assertEqual(key,electronic_settings_identity(changed))
        for field in ('formal_charges','isotope_numbers'):
            changed=copy.deepcopy(source);changed[field][0]+=1
            self.assertNotEqual(key,electronic_settings_identity(changed))
        for field in ('no_implicit','radical_electrons'):
            changed=copy.deepcopy(source);changed['atom_properties'][0][field]=not changed['atom_properties'][0][field]if field=='no_implicit'else 1
            self.assertNotEqual(key,electronic_settings_identity(changed))
        changed=copy.deepcopy(source);changed['bonds'][0].update(kind='dative',order=None,rdkit_type='DATIVE',direction='donor_to_acceptor')
        self.assertNotEqual(key,electronic_settings_identity(changed));key=electronic_settings_identity(changed)
        changed['bonds'][0]['a'],changed['bonds'][0]['b']=changed['bonds'][0]['b'],changed['bonds'][0]['a']
        self.assertNotEqual(key,electronic_settings_identity(changed))

    def test_multiaxis_and_NEB_roundtrip_composition_preserve_source_and_all_other_options(self):
        from czy_workbench.molecular_quantum import remap_quantum_atom_order
        source=copy.deepcopy(self.source);ids=source['atom_ids'];options=self.options();saved=copy.deepcopy(options)
        for order in (ids[::-1],ids[::2]+ids[1::2],ids[1:]+ids[:1]):
            graph=self.graph(order);result=remap_quantum_atom_order(options,ids,graph)
            self.assertEqual(saved,options);self.assertEqual(saved,remap_quantum_atom_order(result,order,source))
            self.assertEqual(order,[a['atom_id']for a in result['neb']['end_atoms']])
            self.assertEqual({a['atom_id']:a for a in options['neb']['end_atoms']},{a['atom_id']:a for a in result['neb']['end_atoms']})
            for axis,group in zip(result['scan']['axes'],options['scan_atom_ids']):
                self.assertEqual(group,[order[i]for i in axis['atom_indices']])
            for key in ('fields','solvent','run_time_limit_minutes','scan_atom_ids'):self.assertEqual(options[key],result[key])
            next_order=order[1:]+order[:1]
            self.assertEqual(remap_quantum_atom_order(options,ids,self.graph(next_order)),
                remap_quantum_atom_order(result,order,self.graph(next_order)))

    def test_single_axis_and_identity_keep_the_original_option_representation(self):
        from czy_workbench.molecular_quantum import remap_quantum_atom_order
        ids=self.source['atom_ids'];options=self.options();options['scan']=options['scan']['axes'][0];options['scan_atom_ids']=ids[:2]
        result=remap_quantum_atom_order(options,ids,self.graph(ids[::-1]))
        self.assertNotIn('axes',result['scan']);self.assertEqual([len(ids)-1,len(ids)-2],result['scan']['atom_indices'])
        self.assertEqual(options,remap_quantum_atom_order(options,ids,self.source))

    def test_unmappable_scan_or_NEB_refuses_without_modifying_the_original_draft(self):
        from czy_workbench.molecular_quantum import remap_quantum_atom_order
        ids=self.source['atom_ids'];target=self.graph(ids[::-1]);base=self.options()
        variants=[]
        bad=copy.deepcopy(base);bad['scan_atom_ids'][0].reverse();variants.append(bad)
        bad=copy.deepcopy(base);bad['scan']['axes'][0]['atom_indices'][0]=True;variants.append(bad)
        bad=copy.deepcopy(base);bad.pop('scan_atom_ids');variants.append(bad)
        for key,value in [('atom_id',[]),('atom_id','unknown'),('element','He'),('isotope',True),('isotope',17),('x',float('nan')),('x',True)]:
            bad=copy.deepcopy(base);bad['neb']['end_atoms'][0][key]=value;variants.append(bad)
        bad=copy.deepcopy(base);bad['neb']['end_atoms'].pop();variants.append(bad)
        for bad in variants:
            saved=json.dumps(bad,sort_keys=True)
            with self.assertRaises(ValueError):remap_quantum_atom_order(bad,ids,target)
            self.assertEqual(saved,json.dumps(bad,sort_keys=True))


class QuantumDraftCustody(unittest.TestCase):
    def validate(self,value,**kw):
        from czy_workbench.molecular_quantum import validate_quantum_draft
        return validate_quantum_draft(value,engines=['pyscf','cp2k','orca'],tasks=['sp','scan','neb'],**kw)

    def test_unfinished_text_and_all_passive_options_are_lossless_independent_copies(self):
        value=dict(engine='cp2k',task='scan',charge_text='-',multiplicity_text=' ',method='自定义 '+('m'*257),
            basis='',threads=2,max_steps=1987,options=dict(scan=dict(values=[1.0,2.0]),run_time_limit_minutes=90))
        result=self.validate(value,complete=True);self.assertEqual(value,result)
        result['options']['scan']['values'][0]=99;self.assertEqual([1.,2.],value['options']['scan']['values'])
        self.assertEqual({},self.validate({}))
        with self.assertRaises(ValueError):self.validate({},complete=True)

    def test_malformed_or_nonfinite_drafts_refuse_without_scientific_normalization(self):
        values=[None,[],{'unknown':0},{'engine':'unknown'},{'task':'irc'},{'threads':True},
            {'threads':65},{'max_steps':2001},{'charge_text':0},{'basis':'x'*32768},{'options':[]},
            {'options':{'value':float('nan')}},{'options':{'value':(1,2)}},{'options':{1:'key'}}]
        for value in values:
            with self.subTest(value=str(value)[:80]):
                with self.assertRaises(ValueError):self.validate(value)


class CanvasZoom(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance()or QApplication([])

    def wheel(self,canvas,delta,point=None):
        from PySide6.QtCore import QPoint,QPointF,Qt
        from PySide6.QtGui import QWheelEvent
        if point is None:point=canvas.viewport().rect().center()
        event=QWheelEvent(QPointF(point),QPointF(canvas.viewport().mapToGlobal(point)),QPoint(),QPoint(0,delta),Qt.NoButton,Qt.NoModifier,Qt.ScrollUpdate,False)
        self.app.sendEvent(canvas.viewport(),event)

    def test_large_fitted_molecule_can_zoom_back_into_the_manual_range(self):
        for shape in ('horizontal','L'):
            with self.subTest(shape=shape):self.inspect_fitted_shape(shape)

    def inspect_fitted_shape(self,shape):
        from czy_workbench.molecular_canvas import MoleculeCanvas
        canvas=MoleculeCanvas();canvas.resize(500,240);canvas.show()
        layout=[[float(i),0.]for i in range(251)]if shape=='horizontal'else[[float(i//2),0.]if i%2 else[0.,float(i//2)]for i in range(251)]
        graph=dict(atom_ids=['zoom-'+str(i)for i in range(251)],atoms=[dict(element='He',x=float(i),y=0.,z=0.)for i in range(251)],layout2d=layout,bonds=[])
        canvas.show_molecule(graph);self.app.processEvents();canvas.fit_molecule();before=canvas.transform().m11()
        self.assertLess(before,.08)
        # A read-only embedded preview must keep the atom under the wheel,
        # including when no preceding mouse-move reached the viewport.
        from PySide6.QtWidgets import QGraphicsEllipseItem,QGraphicsSimpleTextItem
        canvas.setInteractive(False)
        center=canvas.viewport().rect().center()
        atoms=[item for item in canvas.scene().items()if isinstance(item,QGraphicsEllipseItem)]
        atom=min(atoms,key=lambda item:(canvas.mapFromScene(item.sceneBoundingRect().center())-center).manhattanLength())
        point=canvas.mapFromScene(atom.sceneBoundingRect().center())
        for _ in range(20):
            self.wheel(canvas,120,point);self.app.processEvents()
            actual=canvas.mapFromScene(atom.sceneBoundingRect().center())
            self.assertTrue(canvas.viewport().rect().contains(actual),'zoom lost the inspected atom')
            self.assertLessEqual((actual-point).manhattanLength(),2,'wheel position must anchor the inspected atom')
            point=actual
        labels=[item for item in canvas.scene().items()if isinstance(item,QGraphicsSimpleTextItem)and item.data(0)==atom.data(0)and item.text()=='He']
        self.assertEqual(len(labels),1)
        self.assertGreater(canvas.transform().m11()*labels[0].boundingRect().height(),12)
        self.assertGreater(canvas.transform().m11(),before)
        self.assertEqual(graph,canvas.draw_data[0]);canvas.close()

    def test_overlarge_fit_can_zoom_out_and_horizontal_scroll_does_not_zoom(self):
        from PySide6.QtGui import QTransform
        from czy_workbench.molecular_canvas import MoleculeCanvas
        canvas=MoleculeCanvas();canvas.setTransform(QTransform.fromScale(16.,16.));self.wheel(canvas,-120)
        self.assertLess(canvas.transform().m11(),16.);before=canvas.transform();canvas.press=dict(group_ids=['pending'])
        self.wheel(canvas,0)
        self.assertEqual(before,canvas.transform());self.assertIsNone(canvas.press);canvas.close()


class HistoryElectronicCustody(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance()or QApplication([])

    def history(self):
        from types import SimpleNamespace
        from PySide6.QtWidgets import QWidget,QLineEdit
        from czy_workbench.ui import AtomModel
        from czy_workbench.desktop import StructureHistory
        from czy_workbench.molecular_quantum import validate_quantum_draft
        page=QWidget();page.model=AtomModel(page)
        page.model.replace([core.Atom(1,1,'H1','H','UNIT','A','1',0.,0.,0.)])
        page.smiles=QLineEdit('[H]',page);page.source=None;page.molblock=None;page.chemical_graph=None
        page._document_token=0;page.render=lambda:None
        draft=dict(engine='pyscf',task='sp',charge_text='0',multiplicity_text='2',method='HF',basis='sto-3g',threads=2,max_steps=33,options={})
        current={'draft':copy.deepcopy(draft)};notices=[]
        def restore(value):current['draft']=validate_quantum_draft(value,complete=True)
        studio=SimpleNamespace(quantum_draft=lambda:copy.deepcopy(current['draft']),restore_quantum_draft=restore,
            check_quantum_draft=lambda value,complete=False:validate_quantum_draft(value,complete=complete),
            order_options_for=lambda graph:None,cancel_drawing=lambda:None,refresh=lambda:None)
        page.workbench=SimpleNamespace(molecular_workspace=studio,notice=notices.append)
        history=StructureHistory(page);page.history=history
        return page,history,current,draft,notices

    def test_later_edit_draft_survives_entering_a_quantum_checkpoint_and_redo(self):
        page,history,current,original,notices=self.history();history.record(quantum_draft=original)
        page.model.atoms[0].x=.5;page.model.geometryChanged.emit()
        checkpoint=copy.deepcopy(original);checkpoint['method']='PBE';current['draft']=checkpoint;history.record(quantum_draft=checkpoint)
        before=history.capture();page.model.atoms[0].name='later-label';page.model.geometryChanged.emit();later=history.capture()
        self.assertNotIn('quantum_draft',history.entries[history.position][1])
        edited=copy.deepcopy(checkpoint);edited.update(method='B3LYP',basis='def2-svp',charge_text='-',multiplicity_text=' ');edited['options']=dict(run_time_limit_minutes=92)
        current['draft']=copy.deepcopy(edited);history.move(-1)
        self.assertEqual(before,history.capture());self.assertEqual(checkpoint,current['draft'])
        history.move(1);self.assertEqual(later,history.capture());self.assertEqual(edited,current['draft']);self.assertEqual([],notices)
        page.close()

    def test_plain_history_keeps_legacy_live_draft_behavior(self):
        page,history,current,original,notices=self.history()
        page.model.atoms[0].x=1.;page.model.geometryChanged.emit();edited=copy.deepcopy(original);edited['method']='user-draft';current['draft']=edited
        history.move(-1);self.assertEqual(edited,current['draft']);history.move(1);self.assertEqual(edited,current['draft'])
        self.assertTrue(all('quantum_draft'not in state for _,state,_ in history.entries));self.assertEqual([],notices);page.close()

    def test_QM_only_edit_requires_a_real_unsaved_replacement_decision(self):
        from unittest.mock import patch
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QMessageBox
        page,history,_,_,_=self.history();geometry=history.geometry_signature();before=history.capture()
        self.assertFalse(history.dirty)
        self.assertTrue(page.model.setData(page.model.index(0,0),Qt.Checked,Qt.CheckStateRole))
        changed=history.capture()
        with patch('czy_workbench.desktop.QMessageBox.question',return_value=QMessageBox.Cancel)as question:
            self.assertFalse(history.confirm_replace(),'a changed saved QM region must require a replacement decision')
            question.assert_called_once();self.assertEqual(question.call_args.args[-1],QMessageBox.Cancel)
        with patch('czy_workbench.desktop.QMessageBox.question',return_value=QMessageBox.Discard)as question:
            self.assertTrue(history.confirm_replace());question.assert_called_once()
        self.assertTrue(history.dirty);self.assertEqual(changed,history.capture())
        self.assertEqual(geometry,history.geometry_signature(),'QM selection must stay separate from geometry/whole-molecule energy identity')
        self.assertNotEqual(before['atoms'][0]['qm'],changed['atoms'][0]['qm']);page.close()

    def test_saved_QM_mask_tracks_undo_redo_and_reverted_edits(self):
        from PySide6.QtCore import Qt
        page,history,_,_,_=self.history()
        self.assertTrue(page.model.setData(page.model.index(0,0),Qt.Checked,Qt.CheckStateRole));history.mark_saved()
        self.assertFalse(history.dirty);history.move(-1)
        self.assertFalse(page.model.atoms[0].qm);self.assertTrue(history.dirty)
        history.move(1);self.assertTrue(page.model.atoms[0].qm);self.assertFalse(history.dirty)
        self.assertTrue(page.model.setData(page.model.index(0,0),Qt.Unchecked,Qt.CheckStateRole));self.assertTrue(history.dirty)
        self.assertTrue(page.model.setData(page.model.index(0,0),Qt.Checked,Qt.CheckStateRole));self.assertFalse(history.dirty);page.close()

    def test_reset_accepts_a_loaded_QM_mask_and_empty_documents_stay_clean(self):
        from PySide6.QtCore import Qt
        from unittest.mock import patch
        page,history,_,_,_=self.history();page.model.atoms[0].qm=True;history.reset()
        self.assertFalse(history.dirty)
        self.assertTrue(page.model.setData(page.model.index(0,0),Qt.Unchecked,Qt.CheckStateRole));self.assertTrue(history.dirty)
        page.model.replace([]);history.reset()
        with patch('czy_workbench.desktop.QMessageBox.question')as question:
            self.assertFalse(history.dirty);self.assertTrue(history.confirm_replace());question.assert_not_called()
        page.close()

    def test_save_binding_does_not_acknowledge_coordinate_or_QM_edits(self):
        from PySide6.QtCore import Qt
        page,history,_,_,_=self.history()
        self.assertTrue(page.model.setData(page.model.index(0,0),Qt.Checked,Qt.CheckStateRole))
        self.assertTrue(page.model.setData(page.model.index(0,7),1.,Qt.EditRole))
        binding=history.save_binding();self.assertTrue(history.dirty)
        binding['quantum_draft']['basis']='owned copy'
        self.assertNotEqual(binding['quantum_draft'],history.save_binding()['quantum_draft'])
        self.assertTrue(page.model.setData(page.model.index(0,0),Qt.Unchecked,Qt.CheckStateRole))
        self.assertTrue(history.dirty,'reading a save binding must not acknowledge the changed coordinates')
        self.assertTrue(page.model.setData(page.model.index(0,0),Qt.Checked,Qt.CheckStateRole));history.mark_saved()
        self.assertFalse(history.dirty);page.close()


class HistoryTransport(unittest.TestCase):
    def test_checked_compression_preserves_the_complete_inner_history(self):
        from czy_workbench.molecular_fragments import encode_crop_history,decode_crop_history
        value=dict(schema_version=1,position=0,states=[dict(text='科研记录'*1000),dict(text='unchanged')])
        packed=encode_crop_history(value)
        self.assertLess(len(packed['data']),len(json.dumps(value)));self.assertEqual(value,decode_crop_history(packed));self.assertEqual(value,decode_crop_history(value))
        for key,changed in [('sha256','0'*64),('uncompressed_bytes',True),('data','bad%data'),('encoding','unknown'),('extra',1)]:
            bad=dict(packed);bad[key]=changed
            with self.subTest(key=key):
                with self.assertRaises(ValueError):decode_crop_history(bad)

    def test_nonfinite_compressed_data_and_decompression_bombs_refuse(self):
        import base64,gzip,hashlib
        from czy_workbench.molecular_fragments import decode_crop_history,encode_crop_history,HISTORY_BYTES
        for raw,size in [(b'{"schema_version":1,"x":NaN}',27),(b'x'*(HISTORY_BYTES+1),1)]:
            value=dict(schema_version=2,encoding='gzip-base64-json',sha256=hashlib.sha256(raw).hexdigest(),
                uncompressed_bytes=len(raw)if size==27 else size,data=base64.b64encode(gzip.compress(raw,mtime=0)).decode())
            with self.assertRaises(ValueError):decode_crop_history(value)
        with self.assertRaisesRegex(ValueError,'32 MiB'):encode_crop_history(dict(schema_version=1,text='x'*HISTORY_BYTES))


class PortableCropDocument(unittest.TestCase):
    @staticmethod
    def digest(value):
        import hashlib
        return hashlib.sha256(json.dumps(value,ensure_ascii=False,allow_nan=False,sort_keys=True).encode()).hexdigest()

    @staticmethod
    def state(graph,quantum):
        return dict(atoms=copy.deepcopy(graph['atoms']),source=None,molblock=graph['molblock'],
            chemical_graph=copy.deepcopy(graph),smiles=graph['smiles'],quantum_draft=copy.deepcopy(quantum))

    @staticmethod
    def source(graph):
        request=StructureReorder.request(graph,graph['atom_ids']);request.pop('structure_transform');request['operation']='model_info'
        return request

    def crop(self,graph,quantum,**options):
        from czy_workbench.molecular_backend import execute
        options.setdefault('actions',CartesianCrop.cap(qm=True))
        request=CartesianCrop.request(graph,**options);preview=execute(request)['crop_preview'];self.assertTrue(preview['ready'],preview['candidate_error'])
        request['structure_transform'].update(phase='apply',preview_digest=preview['preview_digest']);result=execute(request)
        result['coordinate_provenance']['source_quantum_context']=dict(schema_version=1,source_sha256=preview['source_sha256'],quantum=copy.deepcopy(quantum))
        last=copy.deepcopy(quantum);last['charge_text']='';last['multiplicity_text']=''
        for k in ('scan','scan_atom_ids','neb'):last['options'].pop(k,None)
        state=self.state(result,last);state['crop_receipt']=dict(source_sha256=preview['source_sha256'],preview_digest=preview['preview_digest'],source_quantum_sha256=self.digest(quantum))
        return state

    def document(self):
        graph=CartesianCrop.ethane();quantum=dict(engine='pyscf',task='scan',charge_text='0',multiplicity_text='1',method='HF',basis='sto-3g',threads=2,max_steps=33,
            options=dict(run_time_limit_minutes=90,scan=dict(kind='B',atom_indices=[0,1],values=[1.54,1.6]),scan_atom_ids=graph['atom_ids'][:2]))
        first=self.state(graph,quantum);last=self.crop(graph,quantum)
        return self.at([first,last],1)

    def at(self,states,position):
        current=states[position];graph=current['chemical_graph']
        projected=copy.deepcopy(graph);projected['atoms']=copy.deepcopy(current['atoms'])
        return dict(kind='molcpmpass_molecule',schema_version=1,coordinate_unit='angstrom',source='',molecule=self.source(projected),
            qm_atom_ids=[i for i,a in zip(graph['atom_ids'],current['atoms'])if a['qm']],quantum=copy.deepcopy(current['quantum_draft']),
            crop_history=dict(schema_version=1,position=position,states=copy.deepcopy(states)))

    def capacity_document(self):
        from rdkit import Chem
        from czy_workbench.molecular_backend import describe
        rw=Chem.RWMol();conf=Chem.Conformer(500)
        for n in range(500):
            a=Chem.Atom('He');a.SetNoImplicit(True);a.SetProp('_MolCpmpassId','history-capacity-'+str(n));rw.AddAtom(a);conf.SetAtomPosition(n,[float(n-250),0.,0.])
        rw.AddConformer(conf);Chem.SanitizeMol(rw);graph=describe(rw.GetMol());graph['preparation_state']='existing_geometry'
        q=dict(engine='pyscf',task='sp',charge_text='0',multiplicity_text='1',method='HF',basis='sto-3g',threads=2,max_steps=33,options={})
        return self.at([self.state(graph,q),self.crop(graph,q,minimum=[-1000.]*3,maximum=[0.,1000.,1000.],actions=[])],1)

    def read(self,document):
        from czy_workbench.molecular_backend import execute
        before=copy.deepcopy(document);result=execute(dict(operation='model_document',document=document));self.assertEqual(before,document);return result

    @chemical_runtime_test
    def test_actual_crop_history_reconstructs_and_worker_roundtrip_is_lossless(self):
        document=self.document();parsed=self.read(document)
        self.assertEqual(document['crop_history'],parsed['crop_history']);self.assertEqual(1,parsed['restorable_crop_origins'])
        self.assertEqual('CH4',parsed['molecule']['properties']['formula'])
        worker=core.chemical_request('model_document',document=document);self.assertEqual(parsed,worker)
        self.assertEqual(self.read(self.at(document['crop_history']['states'],0))['molecule']['properties']['formula'],'C2H6')

    @chemical_runtime_test
    def test_interleaved_reorder_multiple_crops_and_later_live_settings_keep_original_context(self):
        from czy_workbench.molecular_backend import execute
        document=self.document();states=document['crop_history']['states'];graph=states[-1]['chemical_graph']
        graph=execute(StructureReorder.request(graph,list(reversed(graph['atom_ids']))))
        states.append(self.state(graph,states[-1]['quantum_draft']));self.read(self.at(states,2))
        states.append(self.crop(graph,states[-1]['quantum_draft']));parsed=self.read(self.at(states,3))
        self.assertEqual(2,parsed['restorable_crop_origins']);self.assertEqual(4,len(parsed['crop_history']['states']))
        states[0]['quantum_draft']['method']='edited after Undo'
        parsed=self.read(self.at(states,0));self.assertEqual('edited after Undo',parsed['crop_history']['states'][0]['quantum_draft']['method'])
        self.assertEqual('HF',parsed['crop_history']['states'][1]['chemical_graph']['coordinate_provenance']['source_quantum_context']['quantum']['method'])

    @chemical_runtime_test
    def test_tampered_source_state_context_receipt_and_current_position_are_refused(self):
        document=self.document()
        def fail(change):
            bad=copy.deepcopy(document);change(bad)
            with self.assertRaises((ValueError,KeyError,TypeError)):self.read(bad)
        for change in [lambda d:d['crop_history'].update(position=True),lambda d:d['crop_history'].update(extra=1),
            lambda d:d['crop_history']['states'][0]['chemical_graph']['atom_ids'].__setitem__(0,'different'),
            lambda d:d['crop_history']['states'][0]['atoms'][0].__setitem__('x',True),
            lambda d:d['crop_history']['states'][0]['chemical_graph']['properties'].__setitem__('formula','wrong'),
            lambda d:d['crop_history']['states'][0]['chemical_graph'].__setitem__('coordinate_provenance','not-an-object'),
            lambda d:d['crop_history']['states'][0]['chemical_graph'].__setitem__('atoms',None),
            lambda d:d['crop_history']['states'][0]['chemical_graph'].__setitem__('preparation_state',{}),
            lambda d:d['crop_history']['states'][0]['chemical_graph'].__setitem__('geometry_edit',[]),
            lambda d:d['crop_history']['states'][1]['crop_receipt'].__setitem__('preview_digest','0'*64),
            lambda d:d['crop_history']['states'][1]['crop_receipt'].__setitem__('source_quantum_sha256','0'*64),
            lambda d:d['crop_history']['states'][1]['chemical_graph']['coordinate_provenance']['source_quantum_context'].__setitem__('source_sha256','0'*64),
            lambda d:d['crop_history']['states'][1].__setitem__('unknown',1),
            lambda d:d['quantum'].__setitem__('charge_text','9'),lambda d:d['molecule']['coordinates'][0].__setitem__(0,-9),
            lambda d:d.__setitem__('qm_atom_ids',[])]:fail(change)

    @chemical_runtime_test
    def test_retained_empty_state_and_pruned_origin_are_explicit_bounded_history(self):
        document=self.document();states=document['crop_history']['states'];empty=dict(atoms=[],source=None,molblock=None,chemical_graph=None,smiles='')
        parsed=self.read(self.at([empty]+states,2));self.assertEqual([],parsed['crop_history']['states'][0]['atoms'])
        # A prior state evicted by the unchanged history budget remains historical,
        # while the still-retained crop source and historical quantum context are checked.
        states.append(self.state(states[-1]['chemical_graph'],states[-1]['quantum_draft']))
        parsed=self.read(self.at(states[1:],1));self.assertEqual(0,parsed['restorable_crop_origins']);self.assertEqual(1,parsed['historical_crop_origins'])

    @chemical_runtime_test
    def test_large_serialized_document_and_real_crop_reply_quotas_refuse(self):
        document=self.document();document['source']='x'*(16*1024*1024)
        with self.assertRaisesRegex(ValueError,'16 MiB'):self.read(document)
        graph=CartesianCrop.ethane();graph['coordinate_provenance']['padding']=''
        request=CartesianCrop.request(graph,actions=CartesianCrop.cap())
        room=16*1024*1024-len(json.dumps(request,ensure_ascii=False,allow_nan=False,sort_keys=True).encode())
        request['coordinate_provenance']['padding']='x'*(room-64)
        from czy_workbench.molecular_backend import execute
        with self.assertRaisesRegex(ValueError,'16 MiB'):execute(request)

    @chemical_runtime_test
    def test_actual500source_archive_reconstructs_without_quantum_execution(self):
        document=self.capacity_document();parsed=self.read(document)
        self.assertEqual(500,len(parsed['crop_history']['states'][0]['atoms']));self.assertEqual(251,len(parsed['molecule']['atoms']))
        self.assertTrue(all(a['element']=='He'for a in parsed['molecule']['atoms']))
        self.assertEqual(500,len(self.read(self.at(document['crop_history']['states'],0))['molecule']['atoms']))
        from czy_workbench.molecular_fragments import encode_crop_history
        states=document['crop_history']['states'];last=states[-1]
        for n in range(46):
            state=copy.deepcopy(last);state.pop('crop_receipt',None);state['atoms'][0]['qm']=bool(n%2);states.append(state)
        expanded=self.at(states,47)
        with self.assertRaisesRegex(ValueError,'16 MiB'):self.read(expanded)
        expanded['crop_history']=encode_crop_history(expanded['crop_history']);decoded=self.read(expanded)
        self.assertEqual(48,len(decoded['crop_history']['states']));self.assertEqual(states,decoded['crop_history']['states'])

    @chemical_runtime_test
    def test_isotope_stereo_dative_geometry_definitions_and_lineage_survive_reconstruction(self):
        from rdkit import Chem
        from czy_workbench.molecular_backend import describe
        q=dict(engine='pyscf',task='sp',charge_text='0',multiplicity_text='1',method='HF',basis='sto-3g',threads=2,max_steps=33,options={})
        sources=[]
        for name,source in [('stereo',core.chemical_request('from_smiles',smiles='[2H][13C@H](F)Cl.F/C=C/Cl')),
                            ('dative',cisplatin()),('declared-site',create())]:
            mol=Chem.MolFromMolBlock(source['molblock'],removeHs=False);rw=Chem.RWMol(mol)
            for n,a in enumerate(rw.GetAtoms()):a.SetProp('_MolCpmpassId',source['atom_ids'][n]);a.SetNoImplicit(source['atom_properties'][n]['no_implicit'])
            conf=rw.GetConformer()
            for n,a in enumerate(source['atoms']):conf.SetAtomPosition(n,[a[k]for k in ('x','y','z')])
            if name=='stereo':
                for n in Chem.GetMolFrags(rw)[1]:
                    point=conf.GetAtomPosition(n);conf.SetAtomPosition(n,[point.x+30.,point.y,point.z])
            else:
                atom=Chem.Atom('He');atom.SetNoImplicit(True);atom.SetProp('_MolCpmpassId','external-spectator');n=rw.AddAtom(atom);rw.GetConformer().SetAtomPosition(n,[30.,0.,0.])
            graph=describe(rw.GetMol());graph['preparation_state']='existing_geometry';graph['geometry_centers']=copy.deepcopy(source.get('geometry_centers',[]))
            if name=='declared-site':graph['internal_constraints']=[dict(kind='B',atom_ids=[graph['atom_ids'][0],graph['atom_ids'][-1]],target=30.)]
            if name=='dative':graph['internal_constraints']=[dict(kind='B',atom_ids=graph['atom_ids'][:2],target=5.)]
            graph['frozen_atom_ids']=graph['atom_ids'][:1];graph['atoms'][0]['qm']=True
            sources.append((name,graph))
        rw=Chem.RWMol();conf=Chem.Conformer(3)
        for n,element in enumerate(['He','Ne','He']):
            atom=Chem.Atom(element);atom.SetNoImplicit(True);atom.SetProp('_MolCpmpassId','zero-'+str(n));rw.AddAtom(atom);conf.SetAtomPosition(n,[float(n*2)if n<2 else 30.,0.,0.])
        rw.AddBond(0,1,Chem.BondType.ZERO);rw.AddConformer(conf);Chem.SanitizeMol(rw);graph=describe(rw.GetMol());graph['preparation_state']='existing_geometry';sources.append(('zero',graph))
        graph=CartesianCrop.ethane();graph['fragment_transfer']=dict(id_map={'historical-carbon':graph['atom_ids'][0]},caps=[],selection_report=dict(atom_ids=['historical-carbon'],atom_count=1),discarded_external_constraints=[],connections=[])
        sources.append(('lineage',graph))
        for name,graph in sources:
            with self.subTest(name=name):
                if name=='lineage':last=self.crop(graph,q)
                else:last=self.crop(graph,q,minimum=[-10.]*3,maximum=[10.]*3,actions=[])
                document=self.at([self.state(graph,q),last],1);parsed=self.read(document)
                self.assertEqual(document['crop_history'],parsed['crop_history'])
                if name=='stereo':self.assertTrue(parsed['molecule']['stereocenters']);self.assertTrue(any(parsed['molecule']['isotope_numbers']))
                if name=='dative':self.assertTrue(any(b['kind']=='dative'for b in parsed['molecule']['bonds']))
                if name=='zero':self.assertTrue(any(b['kind']=='zero'for b in parsed['molecule']['bonds']))
                if name=='declared-site':self.assertTrue(parsed['molecule']['geometry_centers']);self.assertEqual([],parsed['molecule']['internal_constraints'])
                if name=='lineage':self.assertIn('fragment_transfer',parsed['molecule'])


class CartesianCrop(unittest.TestCase):
    @staticmethod
    def octane():
        """Fixed analytic zigzag; not an optimized or experimentally fitted model."""
        from rdkit import Chem
        from czy_workbench.molecular_backend import describe
        molecule=Chem.AddHs(Chem.MolFromSmiles('CCCCCCCC'));conf=Chem.Conformer(molecule.GetNumAtoms())
        along=math.sin(math.radians(56));across=math.cos(math.radians(56))
        points=[[i*1.54*along,(-1 if i%2==0 else 1)*1.54*across/2,0.]for i in range(8)]
        for i in range(8):
            hydrogens=[a.GetIdx()for a in molecule.GetAtomWithIdx(i).GetNeighbors()if a.GetAtomicNum()==1]
            if i in (0,7):
                neighbor=1 if i==0 else 6;direction=[(a-b)/1.54 for a,b in zip(points[neighbor],points[i])]
                perpendicular=[-direction[1],direction[0],0.]
                vectors=[[-direction[k]/3+math.sqrt(8/9)*(perpendicular[k]*math.cos(phase)+(1. if k==2 else 0.)*math.sin(phase))
                          for k in range(3)]for phase in (0.,2*math.pi/3,4*math.pi/3)]
            else:
                height=1/(3*across);sign=1 if i%2==0 else -1
                vectors=[[0.,-sign*height,z*math.sqrt(1-height*height)]for z in (-1,1)]
            for identity,vector in zip(hydrogens,vectors):conf.SetAtomPosition(identity,[a+1.09*b for a,b in zip(points[i],vector)])
            conf.SetAtomPosition(i,points[i])
        for i,atom in enumerate(molecule.GetAtoms()):atom.SetNoImplicit(True);atom.SetProp('_MolCpmpassId','crop-octane-'+str(i))
        molecule.AddConformer(conf);Chem.SanitizeMol(molecule);source=describe(molecule)
        source.update(preparation_state='analytic_unoptimized_octane_fixture',
            coordinate_provenance=dict(kind='analytic_fixed_alkane',carbon_bond_angstrom=1.54,carbon_angle_degrees=112.,hydrogen_bond_angstrom=1.09),
            frozen_atom_ids=source['atom_ids'][:1],internal_constraints=[dict(kind='B',atom_ids=source['atom_ids'][:2],target=1.54)])
        for i,atom in enumerate(source['atoms']):atom.update(name=('C'if i<8 else'H')+str(i+1),chain='B',residue='OCT',resid='1',serial=200-i,qm=i in (0,7))
        return source

    @staticmethod
    def ethane():
        from rdkit import Chem
        from czy_workbench.molecular_backend import describe
        rw=Chem.RWMol();conf=Chem.Conformer(8)
        radius=1.09*math.sqrt(8/9);points=[[-.77,0.,0.],[.77,0.,0.]]
        for side in (-1,1):
            for a in (0.,2*math.pi/3,4*math.pi/3):points.append([side*(.77+1.09/3),radius*math.cos(a),radius*math.sin(a)])
        for n,point in enumerate(points):
            atom=Chem.Atom('C'if n<2 else'H');atom.SetNoImplicit(True);atom.SetProp('_MolCpmpassId','crop-source-'+str(n));rw.AddAtom(atom);conf.SetAtomPosition(n,point)
        rw.AddBond(0,1,Chem.BondType.SINGLE)
        for n in range(2,8):rw.AddBond(0 if n<5 else 1,n,Chem.BondType.SINGLE)
        rw.AddConformer(conf);Chem.SanitizeMol(rw);source=describe(rw.GetMol());source['preparation_state']='original_unoptimized_fixture'
        source['coordinate_provenance']=dict(kind='immutable-parent',source_order=list(source['atom_ids']))
        for n,a in enumerate(source['atoms']):a.update(name='source-'+str(n),chain='B',residue='SRC',resid='11',serial=100-n,qm=n<2)
        return source

    @staticmethod
    def request(source,phase='preview',minimum=None,maximum=None,actions=None,states=None,digest=None):
        request=StructureReorder.request(source,source['atom_ids'])
        edit=dict(mode='crop',phase=phase,minimum=minimum if minimum is not None else[-10.,-10.,-10.],
                  maximum=maximum if maximum is not None else[0.,10.,10.])
        if actions is not None:edit['boundary_actions']=copy.deepcopy(actions)
        if states is not None:edit['atom_states']=copy.deepcopy(states)
        if digest is not None:edit['preview_digest']=digest
        request['structure_transform']=edit;return request

    def perform(self,source,**options):
        from czy_workbench.molecular_backend import execute
        request=self.request(source,**options);saved=copy.deepcopy(request);result=execute(request)
        self.assertEqual(saved,request);return result

    @staticmethod
    def cap(length=1.09,qm=False):return [dict(port=0,action='cap_hydrogen',length_angstrom=length,qm=qm)]

    def apply(self,source,**options):
        preview=self.perform(source,**options)['crop_preview'];self.assertTrue(preview['ready'],preview['candidate_error'])
        result=self.perform(source,phase='apply',digest=preview['preview_digest'],**options)
        candidate={k:v for k,v in result.items()if k not in ('geometry_edit','coordinate_provenance')}
        self.assertEqual(candidate,preview['candidate'])
        import hashlib,json
        canonical=json.dumps(candidate,ensure_ascii=False,sort_keys=True,allow_nan=False).encode('utf-8')
        self.assertEqual(hashlib.sha256(canonical).hexdigest(),preview['candidate_sha256'])
        return result,preview

    def assert_survivors(self,source,result):
        for n,identity in enumerate(source['atom_ids']):
            if identity not in result['atom_ids']:continue
            j=result['atom_ids'].index(identity)
            for key in ('element','x','y','z','serial','name','chain','residue','resid','qm'):
                self.assertEqual(source['atoms'][n][key],result['atoms'][j][key],(identity,key))
            self.assertEqual(source['layout2d'][n],result['layout2d'][j]);self.assertEqual(source['isotope_numbers'][n],result['isotope_numbers'][j])

    @chemical_runtime_test
    def test_source_discovery_then_exact_explicit_H_cap_and_worker_readback(self):
        source=self.ethane();saved=copy.deepcopy(source);ids=source['atom_ids']
        discovery=self.perform(source);report=discovery['crop_preview']
        self.assertEqual(ids,discovery['atom_ids']);self.assertTrue(discovery['geometry_edit']['no_change']);self.assertFalse(report['ready'])
        expected=[i for i,a in zip(ids,source['atoms'])if all(lo<=a[k]<=hi for lo,k,hi in zip([-10.,-10.,-10.],('x','y','z'),[0.,10.,10.]))]
        self.assertEqual(expected,report['kept_atom_ids']);self.assertEqual([0],report['unresolved_cut_ports'])
        result,preview=self.apply(source,actions=self.cap(qm=True));self.assert_survivors(source,result)
        self.assertEqual('CH4',result['properties']['formula']);self.assertEqual(5,len(result['atoms']))
        cap=preview['caps'][0];i=result['atom_ids'].index(cap['atom_id']);self.assertTrue(result['atoms'][i]['qm'])
        self.assertEqual('H',cap['element']);self.assertEqual(coordinates(result)[i],cap['position_angstrom'])
        self.assertEqual('cropped_not_optimized',preview['candidate']['preparation_state'])
        self.assertAlmostEqual(1.09,math.dist(coordinates(result)[0],coordinates(result)[i]),places=13)
        self.assertEqual([.32,0.,0.],[round(x,12)for x in coordinates(result)[i]])
        self.assertEqual(self.request(source)['molblock'],result['coordinate_provenance']['source']['molblock'])
        self.assertEqual(source['coordinate_provenance'],result['coordinate_provenance']['source']['coordinate_provenance'])
        self.assertEqual(source['atomic_masses_amu'],result['coordinate_provenance']['source_observations']['atomic_masses_amu'])
        parsed=independent(result);self.assertEqual(5,len(parsed['atoms']));self.assertEqual('[H]C([H])([H])[H]',parsed['smiles'])
        request=self.request(source,phase='apply',actions=self.cap(qm=True),digest=preview['preview_digest']);request.pop('operation')
        worker=core.chemical_request('model_geometry',**request);self.assertEqual(result,worker)
        self.assertEqual(saved,source)

    @chemical_runtime_test
    def test_repeated_preview_identity_and_stale_source_or_policy_refusal(self):
        from czy_workbench.molecular_backend import execute
        source=self.ethane();options=dict(actions=self.cap());first=self.perform(source,**options)['crop_preview']
        second=self.perform(source,**options)['crop_preview'];self.assertEqual(first,second)
        for changed,params in [(copy.deepcopy(source),dict(actions=self.cap(1.1))),
                               (copy.deepcopy(source),dict(actions=self.cap(qm=True)))]:
            with self.assertRaisesRegex(ValueError,'重新预览'):self.perform(changed,phase='apply',digest=first['preview_digest'],**params)
        changed=copy.deepcopy(source);changed['atoms'][1]['x']+=.01
        with self.assertRaisesRegex(ValueError,'重新预览'):self.perform(changed,phase='apply',digest=first['preview_digest'],**options)
        request=self.request(source,phase='apply',actions=self.cap(),digest='0'*64)
        with self.assertRaises(ValueError):execute(request)

    @chemical_runtime_test
    def test_inclusive_nextafter_boundaries_empty_and_true_noop(self):
        from rdkit import Chem
        from czy_workbench.molecular_backend import describe
        rw=Chem.RWMol();conf=Chem.Conformer(4);points=[[-1.,0.,0.],[0.,0.,0.],[math.nextafter(0.,1.),0.,0.],[1.,0.,0.]]
        for n,point in enumerate(points):
            atom=Chem.Atom('He');atom.SetNoImplicit(True);rw.AddAtom(atom);conf.SetAtomPosition(n,point)
        rw.AddConformer(conf);Chem.SanitizeMol(rw);source=describe(rw.GetMol())
        result,preview=self.apply(source,minimum=[0.,0.,0.],maximum=[0.,0.,0.])
        self.assertEqual(source['atom_ids'][1:2],result['atom_ids']);self.assert_survivors(source,result)
        empty=self.perform(source,minimum=[2.,2.,2.],maximum=[3.,3.,3.])['crop_preview'];self.assertFalse(empty['ready'])
        with self.assertRaises(ValueError):self.perform(source,phase='apply',minimum=[2.,2.,2.],maximum=[3.,3.,3.],digest='0'*64)
        source['coordinate_provenance']=dict(kind='exact-noop-parent');result,preview=self.apply(source,minimum=[-2.,-2.,-2.],maximum=[2.,2.,2.])
        self.assertTrue(result['geometry_edit']['no_change']);self.assertEqual(source['coordinate_provenance'],result['coordinate_provenance'])

    @chemical_runtime_test
    def test_lost_and_unmet_retained_constraints_and_protection_are_reported_not_fitted(self):
        source=self.ethane();ids=source['atom_ids'];source['frozen_atom_ids']=ids[:2]
        retained=dict(kind='B',atom_ids=[ids[0],ids[2]],target=1.3)
        source['internal_constraints']=[retained,dict(kind='B',atom_ids=ids[:2],target=1.54),dict(kind='B',atom_ids=[ids[1],ids[5]],target=1.09)]
        result,preview=self.apply(source,actions=self.cap());self.assertEqual([retained],result['internal_constraints'])
        self.assertEqual(source['internal_constraints'][1:],preview['lost_constraints']);self.assertEqual(ids[1:2],preview['removed_frozen_atom_ids'])
        self.assertEqual(ids[1:2],preview['removed_qm_atom_ids']);self.assertFalse(preview['retained_constraint_observations'][0]['satisfied'])
        self.assertEqual(ids[:1],result['frozen_atom_ids']);self.assert_survivors(source,result)
        source=self.ethane();ids=source['atom_ids']
        for n,x in zip((2,3,4),(-1.3,-1.9,-2.5)):source['atoms'][n].update(x=x,y=0.,z=0.)
        row=dict(kind='D',atom_ids=[ids[2],ids[0],ids[3],ids[4]],target=72.);source['internal_constraints']=[row]
        result,preview=self.apply(source,actions=self.cap());self.assertEqual([row],result['internal_constraints'])
        self.assertFalse(preview['retained_constraint_observations'][0]['defined']);self.assert_survivors(source,result)

    @chemical_runtime_test
    def test_explicit_radical_and_charged_open_states_preserve_old_virtual_H_count(self):
        from rdkit import Chem
        from rdkit.Chem import rdDepictor
        from czy_workbench.molecular_backend import describe
        mol=Chem.MolFromSmiles('CC');rdDepictor.Compute2DCoords(mol);source=describe(mol)
        # Put the two source atoms on opposite sides of the exact Cartesian plane.
        source['atoms'][0].update(x=-1.,y=0.,z=0.);source['atoms'][1].update(x=1.,y=0.,z=0.)
        identity=source['atom_ids'][0]
        for charge,radical in [(0,1),(1,0),(-1,0)]:
            result,preview=self.apply(source,actions=[dict(port=0,action='open')],
                states=[dict(atom_id=identity,formal_charge=charge,radical_electrons=radical)])
            self.assertEqual([identity],result['atom_ids']);self.assertEqual([3],result['implicit_hydrogens_by_atom'])
            self.assertEqual(3,result['atom_properties'][0]['explicit_hydrogens']);self.assertTrue(result['atom_properties'][0]['no_implicit'])
            self.assertEqual(charge,result['formal_charges'][0]);self.assertEqual(radical,result['atom_properties'][0]['radical_electrons'])
            self.assertEqual(1,len(preview['atom_state_changes']))

    @chemical_runtime_test
    def test_actual_center_cap_and_dative_detach_keep_proper_frames_and_slots(self):
        source=create()
        for site in (1,2,3):source=site_request(source,action='attach',center_id=source['atom_ids'][0],site=site,length=1.09,attachment=dict(type='atom',element='H',charge=0))
        source=site_request(source,action='attach',center_id=source['atom_ids'][0],site=0,length=1.54,attachment=dict(type='atom',element='C',charge=0))
        frame=copy.deepcopy(source['geometry_centers'][0]['frame'])
        result,preview=self.apply(source,minimum=[-2.,-2.,-2.],maximum=[.7,.7,.7],actions=self.cap())
        self.assertEqual(frame,result['geometry_centers'][0]['frame']);self.assertEqual(preview['caps'][0]['atom_id'],result['geometry_centers'][0]['slots'][0]['occupant_id'])
        self.assert_survivors(source,result)
        source=create('Fe','octahedral',['in']*6,charge=3)
        source=site_request(source,action='attach',center_id=source['atom_ids'][0],site=0,length=2.,attachment=dict(type='atom',element='N',charge=0))
        frame=copy.deepcopy(source['geometry_centers'][0]['frame']);actions=[dict(port=0,action='detach')]
        blocked=self.perform(source,minimum=[-.1]*3,maximum=[.1]*3,actions=actions)['crop_preview'];self.assertFalse(blocked['ready'])
        self.assertIn('unadopted_atom_states',blocked)
        result,preview=self.apply(source,minimum=[-.1]*3,maximum=[.1]*3,actions=actions,
            states=[dict(atom_id=source['atom_ids'][0],formal_charge=3,radical_electrons=1)])
        self.assertEqual(1,len(result['atoms']));self.assertEqual(frame,result['geometry_centers'][0]['frame']);self.assertEqual(6,len(port_descriptors(result)))
        self.assertIsNone(result['geometry_centers'][0]['slots'][0]['occupant_id']);self.assertEqual(1,len(preview['geometry_center_changes']))
        unsupported=self.perform(source,minimum=[-.1]*3,maximum=[.1]*3,actions=actions,
            states=[dict(atom_id=source['atom_ids'][0],formal_charge=3,radical_electrons=5)])['crop_preview']
        self.assertFalse(unsupported['ready']);self.assertIsNone(unsupported['preview_digest'])

    @chemical_runtime_test
    def test_partial_and_orphan_cap_lineage_are_derived_without_rewriting_the_parent(self):
        from czy_workbench.molecular_fragments import validate_transfer_metadata
        source=self.ethane();ids=source['atom_ids'];old=dict(id_map={'old-C':ids[0],'old-H':ids[3],'old-right':ids[1]},caps=[dict(port=0,atom_id=ids[2],length_angstrom=1.09,isotope=0)],
            selection_report=dict(atom_ids=['old-H','old-C','old-right'],atom_count=3),discarded_external_constraints=[])
        source['fragment_transfer']=copy.deepcopy(old)
        result,preview=self.apply(source,actions=self.cap());self.assertEqual({'old-C':ids[0],'old-H':ids[3]},result['fragment_transfer']['id_map'])
        self.assertEqual(['old-H','old-C'],result['fragment_transfer']['selection_report']['atom_ids'])
        reordered=copy.deepcopy(source);reordered['fragment_transfer']['id_map']=dict(reversed(list(old['id_map'].items())))
        self.assertEqual(preview['preview_digest'],self.perform(reordered,actions=self.cap())['crop_preview']['preview_digest'])
        self.assertEqual('crop_subset_v1',result['fragment_transfer']['lineage_kind'])
        point=coordinates(source)[2];result,preview=self.apply(source,minimum=[x-.1 for x in point],maximum=[x+.1 for x in point],actions=self.cap(.74))
        self.assertEqual({},result['fragment_transfer']['id_map']);self.assertEqual(old['caps'],result['fragment_transfer']['caps'])
        self.assertEqual(old,result['coordinate_provenance']['source']['fragment_transfer'])
        self.assertEqual(result['fragment_transfer'],validate_transfer_metadata(result['fragment_transfer'],result['atom_ids']))
        bad=copy.deepcopy(result['fragment_transfer']);bad.pop('lineage_kind');bad.pop('parent_lineage_sha256')
        with self.assertRaises(ValueError):validate_transfer_metadata(bad,result['atom_ids'])

    @chemical_runtime_test
    def test_overlap_aromatic_unknown_states_and_size_limits_cannot_produce_ready_candidates(self):
        from rdkit import Chem
        from czy_workbench.molecular_backend import describe
        source=self.ethane();mol=Chem.RWMol(Chem.MolFromMolBlock(source['molblock'],removeHs=False));atom=Chem.Atom('He');atom.SetNoImplicit(True);n=mol.AddAtom(atom);mol.GetConformer().SetAtomPosition(n,[-.47,0.,0.]);Chem.SanitizeMol(mol);source=describe(mol.GetMol())
        preview=self.perform(source,actions=self.cap(.3))['crop_preview'];self.assertFalse(preview['ready']);self.assertIn('重合',preview['candidate_error'])
        aromatic=core.chemical_request('from_smiles',smiles='c1ccccc1');x=sorted(a['x']for a in aromatic['atoms']if a['element']=='C')[2]
        discovery=self.perform(aromatic,maximum=[x,10.,10.])['crop_preview'];actions=[dict(port=c['port'],action='cap_hydrogen',length_angstrom=1.09,qm=False)for c in discovery['cut_bonds']]
        preview=self.perform(aromatic,maximum=[x,10.,10.],actions=actions)['crop_preview'];self.assertFalse(preview['ready'])
        rw=Chem.RWMol();conf=Chem.Conformer(500)
        for n in range(500):
            atom=Chem.Atom('C'if n<3 else'He');atom.SetNoImplicit(n>=3);rw.AddAtom(atom)
            conf.SetAtomPosition(n,[[-.5,0.,0.],[-.5,1.,0.],[1.,.5,0.]][n]if n<3 else[-10.-2*(n%10),2.*((n//10)%10),2.*(n//100)])
        for a,b in ((0,1),(1,2),(2,0)):rw.AddBond(a,b,Chem.BondType.SINGLE)
        rw.AddConformer(conf);Chem.SanitizeMol(rw);source=describe(rw.GetMol())
        actions=[dict(port=i,action='cap_hydrogen',length_angstrom=1.09,qm=False)for i in range(2)]
        preview=self.perform(source,minimum=[-100.,-100.,-100.],maximum=[0.,100.,100.],actions=actions)['crop_preview'];self.assertFalse(preview['ready']);self.assertIn('500',preview['candidate_error'])

    @chemical_runtime_test
    def test_actual_whole_isotope_chiral_EZ_fragments_and_explicit_double_or_zero_cuts(self):
        from rdkit import Chem
        from rdkit.Chem import AllChem,rdDistGeom
        from unittest.mock import patch
        from czy_workbench.molecular_backend import describe
        source=core.chemical_request('from_smiles',smiles='[2H][13C@H](F)Cl.F/C=C/Cl')
        mol=Chem.MolFromMolBlock(source['molblock'],removeHs=False);groups=Chem.GetMolFrags(mol);conf=mol.GetConformer()
        for n,a in enumerate(source['atoms']):conf.SetAtomPosition(n,[a[k]for k in ('x','y','z')])
        for n in groups[1]:
            p=conf.GetAtomPosition(n);conf.SetAtomPosition(n,[p.x+10.,p.y,p.z])
        source=describe(mol);expected=[source['atom_ids'][i]for i in groups[0]]
        with patch.object(rdDistGeom,'EmbedMolecule',side_effect=AssertionError('Unexpected embedding')),\
             patch.object(rdDistGeom,'EmbedMultipleConfs',side_effect=AssertionError('Unexpected conformers')),\
             patch.object(AllChem,'MMFFOptimizeMolecule',side_effect=AssertionError('Unexpected optimization')),\
             patch.object(AllChem,'UFFOptimizeMolecule',side_effect=AssertionError('Unexpected optimization')):
            result,preview=self.apply(source,minimum=[-5.]*3,maximum=[5.]*3)
        self.assertEqual(expected,result['atom_ids']);self.assert_survivors(source,result)
        self.assertEqual(1,len(preview['removed_double_bond_stereo']));self.assertTrue(result['stereocenters'])
        self.assertTrue(any(result['isotope_numbers']));self.assertEqual([],preview['atom_CIP_changes'])
        mol=Chem.MolFromSmiles('C=O');conf=Chem.Conformer(2);conf.SetAtomPosition(0,[-1.,0.,0.]);conf.SetAtomPosition(1,[1.,0.,0.]);mol.AddConformer(conf);source=describe(mol)
        result,preview=self.apply(source,actions=[dict(port=0,action='open')],states=[dict(atom_id=source['atom_ids'][0],formal_charge=0,radical_electrons=2)])
        self.assertEqual([2],result['implicit_hydrogens_by_atom']);self.assertEqual(2,result['atom_properties'][0]['radical_electrons'])
        rw=Chem.RWMol();conf=Chem.Conformer(2)
        for n,element in enumerate(('He','Ne')):
            atom=Chem.Atom(element);atom.SetNoImplicit(True);rw.AddAtom(atom);conf.SetAtomPosition(n,[-1. if n==0 else 1.,0.,0.])
        rw.AddBond(0,1,Chem.BondType.ZERO);rw.AddConformer(conf);Chem.SanitizeMol(rw);source=describe(rw.GetMol())
        result,preview=self.apply(source,actions=[dict(port=0,action='detach')]);self.assertEqual(['He'],[a['element']for a in result['atoms']]);self.assertEqual([],result['bonds'])

    @chemical_runtime_test
    def test_malformed_bounds_policies_metadata_and_unready_apply_are_atomic(self):
        from czy_workbench.molecular_backend import execute
        source=self.ethane();base=self.request(source);saved=copy.deepcopy(source)
        for value in ([True,0.,0.],[float('nan'),0.,0.],[0.,0.],None,[10001.,0.,0.]):
            bad=copy.deepcopy(base);bad['structure_transform']['minimum']=value
            with self.assertRaises(ValueError):execute(bad)
        for actions in ([dict(port=0,action='cap_hydrogen',length_angstrom=1.09)],
                [dict(port=True,action='detach')],[dict(port=0,action='unknown')]):
            with self.assertRaises(ValueError):self.perform(source,actions=actions)
        with self.assertRaises(ValueError):self.perform(source,phase='apply',digest='0'*64)
        with self.assertRaises(ValueError):self.perform(source,actions=[dict(port=0,action='open')],states=[dict(atom_id=source['atom_ids'][0],formal_charge=True,radical_electrons=1)])
        bad=copy.deepcopy(base);bad['geometry_centers']=[dict(center_id=source['atom_ids'][0],geometry='unknown')]
        with self.assertRaises(ValueError):execute(bad)
        bad=copy.deepcopy(base);bad['internal_constraints']=[dict(kind='B',atom_ids=source['atom_ids'][:2],target=1.54,unit='bohr')]
        with self.assertRaises(ValueError):execute(bad)
        for key in ('rigid_transform','coordinate_updates','cell'):
            with self.assertRaises(ValueError):execute(dict(base,**{key:{}}))
        self.assertEqual(saved,source)


if __name__=='__main__':unittest.main()
