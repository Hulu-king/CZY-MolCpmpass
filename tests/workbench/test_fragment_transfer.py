"""Canonical selection transfer, explicit cuts and independent graph readback."""
import copy
import json
import math
import unittest

import numpy as np
from czy_workbench import core
from tests.workbench.test_bond_semantics import cisplatin, independent
from tests.workbench.test_geometry_sites import create, request as site_request
from tests.workbench.test_selection_transform import coordinates
from czy_workbench.molecular_backend import atom_metadata, remap_new_serials


def source_request(graph):
    return dict(molblock=graph['molblock'], atom_ids=graph['atom_ids'], coordinates=coordinates(graph),
                layout2d=graph['layout2d'], frozen_ids=graph.get('frozen_atom_ids', []),
                protected_ids=[i for i,a in zip(graph['atom_ids'],graph['atoms']) if a.get('qm')],
                internal_constraints=graph.get('internal_constraints', []),
                geometry_centers=graph.get('geometry_centers', []),
                stereo_bond_preferences=graph.get('stereo_bond_preferences', []),
                coordinate_provenance=graph.get('coordinate_provenance'),atom_metadata=atom_metadata(graph))


def copied(graph, selected=None, **options):
    return core.chemical_request('model_fragment', **source_request(graph), action='copy',
        selected_ids=graph['atom_ids'] if selected is None else selected, **options)


def extract(packet, **options):
    return core.chemical_request('model_fragment', action='extract', packet=packet, **options)


class FragmentTransfer(unittest.TestCase):
    def test_serial_allocator_keeps_existing_rows_even_with_prior_duplicate_labels(self):
        graph=dict(atom_ids=['old1','old2','new1','new2','new3'],
            atoms=[dict(serial=i) for i in (2,2,2,-7,1)])
        old=copy.deepcopy(graph['atoms'][:2])
        changes=remap_new_serials(graph,['old1','old2'])
        self.assertEqual(old,graph['atoms'][:2])
        self.assertEqual([1,-7,3],[a['serial'] for a in graph['atoms'][2:]])
        self.assertEqual([dict(atom_id='new1',source_serial=2,target_serial=1),
            dict(atom_id='new3',source_serial=1,target_serial=3)],changes)
        self.assertEqual([],remap_new_serials(graph,graph['atom_ids']))

    def test_custom_atom_rows_survive_copy_placement_archive_read_and_serial_collision_remapping(self):
        source=core.chemical_request('from_smiles',smiles='O');target=core.chemical_request('from_smiles',smiles='[He]')
        for graph,prefix in [(source,'source'),(target,'target')]:
            for i,atom in enumerate(graph['atoms']):
                atom.update(name=prefix+str(i),chain='B',residue='LIG',resid='20A',serial=101+i)
        packet=copied(source)['packet'];snapshot=copy.deepcopy(target)
        result=core.chemical_request('model_fragment',**source_request(target),action='paste',packet=packet,transform=dict(translation=[5,0,0]))
        self.assertEqual(target['atoms'][0],result['atoms'][0])
        for old,new in zip(source['atoms'],result['atoms'][1:]):
            for key in ['name','chain','residue','resid']:self.assertEqual(old[key],new[key])
        self.assertEqual(4,len({a['serial'] for a in result['atoms']}))
        self.assertEqual(101,result['coordinate_provenance']['serial_map'][0]['source_serial'])
        archive_read=core.chemical_request('model_info',**source_request(result))
        self.assertEqual(atom_metadata(result),atom_metadata(archive_read));self.assertEqual(snapshot,target)

    def test_label_identity_injection_or_invalid_fields_cannot_replace_canonical_atom_data(self):
        source=core.chemical_request('from_smiles',smiles='O');request=source_request(source)
        for key,value in [('atom_id','missing'),('name','bad\nname'),('serial',True),('element','Pt')]:
            bad=copy.deepcopy(request);bad['atom_metadata'][0][key]=value
            with self.subTest(key=key),self.assertRaises(ValueError):
                core.chemical_request('model_fragment',**bad,action='copy',selected_ids=source['atom_ids'])
        capped=extract(copied(source,source['atom_ids'][:1],include_terminal_hydrogens=False)['packet'],
            boundary_actions=[dict(port=i,action='cap_hydrogen',length_angstrom=.96) for i in (0,1)])
        self.assertEqual(3,len({a['serial'] for a in capped['atoms']}))
    def test_partial_aromatic_packet_retains_parent_and_exact_cut_types_without_inventing_a_molecule(self):
        graph=core.chemical_request('from_smiles',smiles='[13cH]1ccccc1');snapshot=copy.deepcopy(graph)
        result=copied(graph,graph['atom_ids'][:3]);packet=result['packet'];report=result['selection_report']
        self.assertEqual(packet,json.loads(json.dumps(packet)))
        self.assertEqual(2,len(report['cut_bonds']));self.assertEqual(6,report['atom_count'])
        self.assertEqual(graph['atom_ids'],packet['source']['atom_ids'])
        self.assertEqual(coordinates(graph),packet['source']['coordinates'])
        self.assertTrue(all(r['connection']['kind']=='aromatic' and r['connection']['order']=='1.5' for r in report['cut_bonds']))
        for policies in [[],[dict(port=i,action='cap_hydrogen',length_angstrom=1.09) for i in range(2)]]:
            with self.assertRaises(ValueError):extract(packet,boundary_actions=policies)
        self.assertEqual(snapshot,graph)

    def test_complete_chiral_nuclide_component_extracts_exact_geometry_with_fresh_identity_and_metadata(self):
        graph=core.chemical_request('from_smiles',smiles='[2H][13CH2][C@H](F)Cl')
        graph['frozen_atom_ids']=graph['atom_ids'][:2];graph['atoms'][2]['qm']=True
        graph['internal_constraints']=[dict(kind='B',atom_ids=graph['atom_ids'][:2],target=math.dist(*coordinates(graph)[:2]))]
        snapshot=copy.deepcopy(graph);packet=copied(graph)['packet'];result=extract(packet)
        self.assertEqual(coordinates(graph),coordinates(result));self.assertEqual(graph['layout2d'],result['layout2d'])
        self.assertFalse(set(graph['atom_ids']) & set(result['atom_ids']))
        mapping=result['fragment_transfer']['id_map']
        self.assertEqual([mapping[i] for i in graph['frozen_atom_ids']],result['frozen_atom_ids'])
        self.assertTrue(result['atoms'][2]['qm']);self.assertEqual([mapping[i] for i in graph['atom_ids'][:2]],result['internal_constraints'][0]['atom_ids'])
        self.assertEqual(independent(graph)['smiles'],independent(result)['smiles'])
        for key in ['isotope_numbers','formal_charges','atom_properties','stereocenters','double_bond_stereo','bonds']:
            self.assertEqual(graph[key],result[key],key)
        self.assertFalse(result['coordinate_provenance']['optimized']);self.assertEqual(snapshot,graph)

    def test_single_cut_h_cap_has_explicit_length_direction_and_no_source_mutation(self):
        graph=core.chemical_request('from_smiles',smiles='[13CH3]CO');snapshot=copy.deepcopy(graph)
        copied_result=copied(graph,graph['atom_ids'][:1]);report=copied_result['selection_report'];self.assertEqual(1,len(report['cut_bonds']))
        result=extract(copied_result['packet'],boundary_actions=[dict(port=0,action='cap_hydrogen',length_angstrom=1.09)])
        self.assertEqual('CH4',result['properties']['formula'])
        self.assertEqual(13,result['isotope_numbers'][0]);self.assertEqual(13,independent(result)['atoms'][0]['isotope'])
        expected_ids=report['atom_ids'];actual=coordinates(result)
        self.assertEqual([coordinates(graph)[graph['atom_ids'].index(i)] for i in expected_ids],actual[:-1])
        origin=np.array(coordinates(graph)[0]);axis=np.array(coordinates(graph)[1])-origin
        np.testing.assert_allclose(actual[-1],origin+axis/np.linalg.norm(axis)*1.09,atol=1e-14,rtol=0)
        self.assertEqual(0,result['isotope_numbers'][-1]);self.assertEqual(1.09,result['fragment_transfer']['caps'][0]['length_angstrom'])
        self.assertEqual(snapshot,graph)

    def test_explicit_dative_detachment_retains_ligand_h_charge_isotope_and_donor_record(self):
        graph=cisplatin();selection=copied(graph,graph['atom_ids'][1:2]);cut=selection['selection_report']['cut_bonds'][0]
        self.assertEqual('dative',cut['connection']['kind']);self.assertEqual(graph['atom_ids'][1],cut['a_id'])
        self.assertEqual(graph['atom_ids'][0],cut['b_id']);self.assertIsNone(cut['connection']['order'])
        result=extract(selection['packet'],boundary_actions=[dict(port=0,action='detach')])
        self.assertEqual('H3N',result['properties']['formula']);self.assertEqual(0,result['properties']['formal_charge'])
        self.assertEqual(4,len(result['atoms']));self.assertEqual(15,result['isotope_numbers'][0])
        with self.assertRaises(ValueError):
            extract(selection['packet'],boundary_actions=[dict(port=0,action='cap_hydrogen',length_angstrom=1.09)])

    def test_complete_directed_metal_graph_roundtrips_without_covalent_retyping(self):
        graph=cisplatin();result=extract(copied(graph)['packet'])
        self.assertEqual(graph['bonds'],result['bonds']);self.assertEqual(graph['isotope_numbers'],result['isotope_numbers'])
        self.assertEqual(independent(graph)['smiles'],independent(result)['smiles'])
        self.assertIn('V3000',result['molblock']);self.assertIn('V2000',result['viewer_molblock'])

    def test_multiple_bond_cuts_remain_explicit_and_cannot_be_retyped_as_single_h_caps(self):
        for smiles,order in [('C=C','2'),('C#N','3')]:
            source=core.chemical_request('from_smiles',smiles=smiles);packet=copied(source,source['atom_ids'][:1])['packet']
            report=core.chemical_request('model_fragment',action='inspect',packet=packet)['selection_report']
            self.assertEqual(order,report['cut_bonds'][0]['connection']['order'])
            with self.subTest(smiles=smiles),self.assertRaisesRegex(ValueError,'多端口'):
                extract(packet,boundary_actions=[dict(port=0,action='cap_hydrogen',length_angstrom=1.09)])

    def test_zero_order_detachment_and_cut_inspection_preserve_the_actual_nuclear_descriptors(self):
        source=core.chemical_request('edit_graph',atoms=[dict(element='He',charge=0,x=0.,y=0.,z=0.),
            dict(element='Ne',charge=0,x=3.,y=0.,z=0.)],bonds=[dict(a=1,b=2,kind='zero',order=None)],add_hydrogens=False)
        packet=copied(source,source['atom_ids'][:1])['packet']
        report=core.chemical_request('model_fragment',action='inspect',packet=packet)['selection_report']
        self.assertEqual('He',report['cut_bonds'][0]['inside_atom']['element'])
        self.assertEqual('Ne',report['cut_bonds'][0]['outside_atom']['element'])
        self.assertIsNone(report['cut_bonds'][0]['connection']['order'])
        result=extract(packet,boundary_actions=[dict(port=0,action='detach')])
        self.assertEqual('He',result['properties']['formula']);self.assertEqual([],result['bonds'])

    def test_cross_boundary_constraints_require_explicit_discard_and_internal_rows_are_remapped(self):
        graph=core.chemical_request('from_smiles',smiles='CC.[Ne]');ids=graph['atom_ids'];xyz=coordinates(graph)
        graph['internal_constraints']=[dict(kind='B',atom_ids=ids[:2],target=math.dist(xyz[0],xyz[1])),
            dict(kind='B',atom_ids=[ids[0],ids[2]],target=math.dist(xyz[0],xyz[2]))]
        selection=copied(graph,ids[:2]);self.assertEqual(1,len(selection['selection_report']['external_constraints']))
        with self.assertRaisesRegex(ValueError,'跨边界约束'):extract(selection['packet'])
        result=extract(selection['packet'],discard_external_constraints=True)
        self.assertEqual(1,len(result['internal_constraints']));self.assertEqual(1,len(result['fragment_transfer']['discarded_external_constraints']))
        mapping=result['fragment_transfer']['id_map'];self.assertEqual([mapping[i] for i in ids[:2]],result['internal_constraints'][0]['atom_ids'])

    def test_sites_and_frozen_state_are_remapped_after_initial_proper_placement(self):
        graph=create();graph=site_request(graph,action='fill_hydrogens',center_id=graph['atom_ids'][0],length=1.09)
        graph['frozen_atom_ids']=graph['atom_ids'][:1];packet=copied(graph)['packet']
        result=extract(packet,transform=dict(axis=[0,0,1],degrees=90,origin=[0,0,0],translation=[4,2,1]))
        rotation=np.array([[0,-1,0],[1,0,0],[0,0,1.]])
        np.testing.assert_allclose(coordinates(result),np.array(coordinates(graph))@rotation.T+[4,2,1],atol=1e-12,rtol=0)
        np.testing.assert_allclose(result['geometry_centers'][0]['frame'],rotation@np.array(graph['geometry_centers'][0]['frame']),atol=1e-12,rtol=0)
        mapping=result['fragment_transfer']['id_map'];self.assertEqual([mapping[graph['atom_ids'][0]]],result['frozen_atom_ids'])
        self.assertEqual(result['atom_ids'][0],result['geometry_centers'][0]['center_id'])

    def test_paste_preserves_target_and_merges_frozen_qm_constraint_state_with_new_identities(self):
        target=core.chemical_request('from_smiles',smiles='[He]');target['frozen_atom_ids']=target['atom_ids'][:];target['atoms'][0]['qm']=True
        source=core.chemical_request('from_smiles',smiles='O');source['frozen_atom_ids']=source['atom_ids'][:1]
        source['internal_constraints']=[dict(kind='B',atom_ids=source['atom_ids'][:2],target=math.dist(*coordinates(source)[:2]))]
        target_snapshot=copy.deepcopy(target);source_snapshot=copy.deepcopy(source);packet=copied(source)['packet']
        result=core.chemical_request('model_fragment',**source_request(target),action='paste',packet=packet,
            transform=dict(translation=[5,0,0]),layout_translation=[3,1])
        self.assertEqual(target['atom_ids'],result['atom_ids'][:1]);self.assertEqual(coordinates(target),coordinates(result)[:1])
        np.testing.assert_allclose(coordinates(result)[1:],np.array(coordinates(source))+[5,0,0],atol=1e-14,rtol=0)
        self.assertEqual(target['layout2d'],result['layout2d'][:1]);self.assertTrue(result['atoms'][0]['qm'])
        self.assertEqual(2,len(result['frozen_atom_ids']));self.assertEqual(1,len(result['internal_constraints']))
        self.assertFalse(set(target['atom_ids']+source['atom_ids']) & set(result['atom_ids'][1:]))
        self.assertEqual(target_snapshot,target);self.assertEqual(source_snapshot,source)

    def test_new_target_overlap_and_improper_or_scaled_placement_refuse(self):
        source=core.chemical_request('from_smiles',smiles='O');packet=copied(source)['packet']
        target=core.chemical_request('from_smiles',smiles='[He]');request=source_request(target);request['coordinates']=[coordinates(source)[0]]
        with self.assertRaisesRegex(ValueError,'严重重合'):
            core.chemical_request('model_fragment',**request,action='paste',packet=packet)
        for transform in [dict(matrix=[[-1,0,0],[0,1,0],[0,0,1]]),dict(scale=2),dict(translation=[True,0,0])]:
            with self.subTest(transform=transform),self.assertRaises(ValueError):extract(packet,transform=transform)

    def test_coordinate_only_target_cannot_be_silently_treated_as_empty(self):
        source=core.chemical_request('from_smiles',smiles='O');packet=copied(source)['packet']
        with self.assertRaisesRegex(ValueError,'不能把现有坐标当作空白'):
            core.chemical_request('model_fragment',action='paste',packet=packet,
                atom_ids=['coordinate-only-target'],coordinates=[[100.,0.,0.]],layout2d=[[0.,0.]])
        empty=core.chemical_request('model_fragment',action='paste',packet=packet)
        self.assertEqual(coordinates(source),coordinates(empty));self.assertEqual(source['bonds'],empty['bonds'])
        self.assertFalse(set(source['atom_ids']) & set(empty['atom_ids']))

    def test_bad_identity_units_flags_coordinates_and_boundary_policies_refuse_atomically(self):
        graph=core.chemical_request('from_smiles',smiles='CC');packet=copied(graph,graph['atom_ids'][:1])['packet']
        invalid=[]
        for field,value in [('selected_ids',['missing']),('selected_ids',packet['selected_ids']*2),('coordinate_unit','bohr'),('schema_version',True)]:
            item=copy.deepcopy(packet);item[field]=value;invalid.append(item)
        for value in [None,[[True,0,0]]*len(graph['atoms']),[[float('nan'),0,0]]*len(graph['atoms'])]:
            item=copy.deepcopy(packet);item['source']['coordinates']=value;invalid.append(item)
        for item in invalid:
            with self.subTest(item=str(item)[:100]),self.assertRaises(ValueError):extract(item)
        policies=[dict(port=0,action='cap_hydrogen',length_angstrom=1.09)]
        for invalid_policy in [policies*2,[dict(port=8,action='detach')],[dict(port=True,action='detach')],
                               [dict(port=0,action='cap_hydrogen')],[dict(port=0,action='cap_hydrogen',length_angstrom=True)]]:
            with self.subTest(policy=invalid_policy),self.assertRaises(ValueError):extract(packet,boundary_actions=invalid_policy)
        with self.assertRaises(ValueError):extract(packet,boundary_actions=policies,discard_external_constraints='yes')
        for extra in [dict(translation=[5,0,0]),dict(scale=2),dict(discard_constraints=True)]:
            with self.subTest(extra=extra),self.assertRaisesRegex(ValueError,'未知参数'):
                extract(packet,boundary_actions=policies,**extra)


if __name__=='__main__':unittest.main()
