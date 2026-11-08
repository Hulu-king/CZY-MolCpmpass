"""Actual final-union port chemistry, proper fits and protected state."""
import copy
import math
import unittest

import numpy as np
from czy_workbench import core
from tests.workbench.test_fragment_transfer import copied, source_request
from tests.workbench.test_selection_transform import coordinates
from tests.workbench.test_bond_semantics import independent, cisplatin
from tests.workbench.test_geometry_sites import create, request as site_request
from tests.workbench.test_manual_builder import independent_ring_readback


def hydrogen(graph, host=None):
    for bond in graph['bonds']:
        a,b=bond['a']-1,bond['b']-1
        for i,j in [(a,b),(b,a)]:
            if (graph['atoms'][i]['element']=='H' and not graph['isotope_numbers'][i]
                    and (host is None or graph['atom_ids'][j]==host)):
                return graph['atom_ids'][i]
    raise ValueError('No ordinary H in fixture')


def connect(port, identity, length):
    return dict(port=port,action='connect',target=dict(kind='hydrogen',atom_id=identity),length_angstrom=length)


def graft(target, packet, actions, **options):
    return core.chemical_request('model_fragment',**source_request(target),action='graft',packet=packet,
        boundary_actions=actions,**options)


def ideal_benzene(center=(0.,0.,0.), isotope=False):
    atoms=[]
    for element,radius in [('C',1.4),('H',2.49)]:
        for i in range(6):
            angle=math.radians(30+60*i)
            atoms.append(dict(element=element,charge=0,properties=dict(isotope=13 if isotope and not atoms else 0,no_implicit=True),
                x=center[0]+radius*math.cos(angle),y=center[1]+radius*math.sin(angle),z=center[2]))
    bonds=[dict(a=i+1,b=(i+1)%6+1,kind='aromatic',order='1.5') for i in range(6)]
    bonds += [dict(a=i+1,b=i+7,kind='covalent',order='1') for i in range(6)]
    return core.chemical_request('edit_graph',atoms=atoms,bonds=bonds,add_hydrogens=False)


def aromatic_pair():
    source=ideal_benzene(isotope=True);target=ideal_benzene((-math.sqrt(3)*1.4,0.,0.))
    selection=copied(source,[source['atom_ids'][i] for i in (0,1,4,5)])
    actions=[]
    for cut in selection['selection_report']['cut_bonds']:
        target_host=target['atom_ids'][0 if source['atoms'][source['atom_ids'].index(cut['inside_id'])]['y']>0 else 5]
        actions.append(connect(cut['port'],hydrogen(target,target_host),1.4))
    return source,target,selection['packet'],actions


def chelate_pair():
    ligand=core.chemical_request('from_smiles',smiles='NCCN');points=np.asarray(coordinates(ligand))
    roots=[i for i,a in enumerate(ligand['atoms']) if a['element']=='N'];a,b=points[roots]
    axis=(b-a)/np.linalg.norm(b-a);perpendicular=np.cross(axis,np.eye(3)[np.argmin(np.abs(axis))]);perpendicular/=np.linalg.norm(perpendicular)
    center=(a+b)/2+np.linalg.norm(b-a)/2*perpendicular
    first=(a-center)/np.linalg.norm(a-center);second=(b-center)/np.linalg.norm(b-center)
    frame=np.column_stack((first,second,np.cross(first,second)));length=float(np.linalg.norm(a-center))
    atoms=[dict(element=row['element'],charge=ligand['formal_charges'][i],x=row['x'],y=row['y'],z=row['z'],
                properties=dict(ligand['atom_properties'][i])) for i,row in enumerate(ligand['atoms'])]
    atoms.append(dict(element='Pt',charge=2,x=center[0],y=center[1],z=center[2],properties=dict(no_implicit=True)))
    bonds=copy.deepcopy(ligand['bonds'])+[dict(a=i+1,b=len(atoms),kind='dative',order=None) for i in roots]
    source=core.chemical_request('edit_graph',atoms=atoms,bonds=bonds,add_hydrogens=False)
    target=core.chemical_request('model_coordination',action='create',element='Pt',charge=2,geometry='square_planar',
        frame=frame.tolist(),position=[10.,-5.,2.],slots=[dict(bond='in',length=length,occupant_id=None) for _ in range(4)])
    selection=copied(source,source['atom_ids'][:-1]);actions=[]
    for cut in selection['selection_report']['cut_bonds']:
        site=0 if cut['inside_id']==source['atom_ids'][roots[0]] else 2
        actions.append(dict(port=cut['port'],action='connect',target=dict(kind='site',center_id=target['atom_ids'][0],site=site),length_angstrom=length))
    return source,target,selection['packet'],actions


class FragmentGraft(unittest.TestCase):
    def test_multiple_bond_vacancies_require_explicit_construction_valence_completion(self):
        for smiles,geometry,bonds,length,formula in [('C=O','trigonal_planar',['2','1','1'],1.22,'CH2O'),
                ('C#C','linear',['3','1'],1.20,'C2H2')]:
            source=core.chemical_request('from_smiles',smiles=smiles);target=create('C',geometry,bonds)
            target=site_request(target,action='fill_hydrogens',center_id=target['atom_ids'][0]);snapshot=copy.deepcopy(target)
            packet=copied(source,[source['atom_ids'][1]])['packet']
            action=dict(port=0,action='connect',target=dict(kind='site',center_id=target['atom_ids'][0],site=0),length_angstrom=length)
            with self.subTest(smiles=smiles),self.assertRaisesRegex(ValueError,'未声明的价态'):graft(target,packet,[action])
            action['target']['complete_valence']=True;result=graft(target,packet,[action])
            self.assertEqual(formula,result['properties']['formula']);self.assertEqual(0,result['atom_properties'][0]['radical_electrons'])
            self.assertEqual(int(bonds[0]),result['fragment_transfer']['connections'][0]['radical_consumption'])
            readback=independent_ring_readback(result,smiles);self.assertEqual(readback['reference'],readback['actual'])
            self.assertEqual(snapshot,target)

    def test_port_lineage_roundtrips_canonical_archive_and_rejects_unknown_current_identities(self):
        source,target,packet,actions=aromatic_pair();result=graft(target,packet,actions)
        record=result['fragment_transfer']
        reopened=core.chemical_request('model_info',**source_request(result),fragment_transfer=record)
        self.assertEqual(record,reopened['fragment_transfer'])
        for field in ['id_map','connections','selection_report']:
            bad=copy.deepcopy(record)
            if field=='id_map':bad[field][next(iter(bad[field]))]='missing'
            elif field=='connections':bad[field][0]['target_id']='missing'
            else:bad[field]['atom_count']=999
            with self.subTest(field=field),self.assertRaises(ValueError):
                core.chemical_request('model_info',**source_request(result),fragment_transfer=bad)

    def test_two_donor_connected_ligand_forms_actual_chelate_cycle_with_directed_edges(self):
        source,target,packet,actions=chelate_pair();snapshot=copy.deepcopy((source,target,packet))
        result=graft(target,packet,actions);readback=independent_ring_readback(result)
        self.assertEqual(1,readback['cycles']);self.assertEqual(2,sum(b['kind']=='dative' for b in result['bonds']))
        self.assertEqual(2,sum(slot['occupant_id'] is not None for slot in result['geometry_centers'][0]['slots']))
        self.assertEqual(snapshot,(source,target,packet))

    def test_actual_source_and_target_stereocenters_and_wedge_preferences_survive_substitution(self):
        source=core.chemical_request('from_smiles',smiles='C[C@H](F)Cl');target=core.chemical_request('from_smiles',smiles='[C@H](F)(Cl)Br')
        source['stereo_bond_preferences']=[dict(center_id=source['atom_ids'][1],neighbor_id=source['atom_ids'][2])]
        leaving=hydrogen(target);target['stereo_bond_preferences']=[dict(center_id=target['atom_ids'][0],neighbor_id=leaving)]
        packet=copied(source,source['atom_ids'][1:4])['packet'];result=graft(target,packet,[connect(0,leaving,1.54)],twist_degrees=-60.)
        mapping=result['fragment_transfer']['id_map'];labels={result['atom_ids'][r['atom']-1]:r['CIP'] for r in result['stereocenters']}
        self.assertEqual(source['stereocenters'][0]['CIP'],labels[mapping[source['atom_ids'][1]]])
        self.assertEqual(target['stereocenters'][0]['CIP'],labels[target['atom_ids'][0]])
        self.assertIn(dict(center_id=target['atom_ids'][0],neighbor_id=mapping[source['atom_ids'][1]]),result['stereo_bond_preferences'])

    def test_severe_new_overlap_and_unrecognized_graft_options_refuse(self):
        source=core.chemical_request('from_smiles',smiles='CO');target=core.chemical_request('from_smiles',smiles='C')
        packet=copied(source,[source['atom_ids'][1]])['packet'];leaving=hydrogen(target);actions=[connect(0,leaving,1.43)]
        first=graft(target,packet,actions);point=next([a[k] for k in ('x','y','z')] for a in first['atoms'] if a['element']=='O')
        other=next(i for i,a in zip(target['atom_ids'],target['atoms']) if a['element']=='H' and i!=leaving)
        for key,value in zip(('x','y','z'),point):target['atoms'][target['atom_ids'].index(other)][key]=value
        with self.assertRaisesRegex(ValueError,'严重重合'):graft(target,packet,actions)
        for options in [dict(twist_degrees=True),dict(transform=dict(scale=2)),dict(source_hydrogen_ids='all')]:
            with self.subTest(options=options),self.assertRaises(ValueError):graft(target,packet,actions,**options)

    def test_single_port_preserves_source_and_target_labels_nuclei_constraints_and_fresh_marks(self):
        source=core.chemical_request('from_smiles',smiles='CO');target=core.chemical_request('from_smiles',smiles='[13CH4]')
        for graph,prefix in [(source,'source'),(target,'target')]:
            for i,a in enumerate(graph['atoms']):a.update(name=prefix+str(i),serial=101+i,chain='B',residue='LIG',resid='9A')
        source['frozen_atom_ids']=[source['atom_ids'][1]];source['atoms'][1]['qm']=True
        target['frozen_atom_ids']=[target['atom_ids'][0]];target['atoms'][0]['qm']=True
        chosen=hydrogen(target);other=next(i for i,a in zip(target['atom_ids'],target['atoms']) if a['element']=='H' and i!=chosen)
        target['internal_constraints']=[dict(kind='B',atom_ids=[target['atom_ids'][0],other],
            target=math.dist(coordinates(target)[0],coordinates(target)[target['atom_ids'].index(other)]))]
        packet=copied(source,[source['atom_ids'][1]])['packet'];snapshots=copy.deepcopy((source,target,packet))
        result=graft(target,packet,[connect(0,chosen,1.43)],twist_degrees=37.)
        self.assertEqual('CH4O',result['properties']['formula']);self.assertEqual(13,result['isotope_numbers'][0])
        for old,identity in zip(target['atoms'],target['atom_ids']):
            if identity==chosen:continue
            new=result['atoms'][result['atom_ids'].index(identity)]
            self.assertEqual({k:v for k,v in old.items() if k!='index'},{k:v for k,v in new.items() if k!='index'})
        mapping=result['fragment_transfer']['id_map'];self.assertFalse(set(mapping.values())&set(source['atom_ids']+target['atom_ids']))
        oxygen=mapping[source['atom_ids'][1]];self.assertIn(oxygen,result['frozen_atom_ids'])
        self.assertTrue(result['atoms'][result['atom_ids'].index(oxygen)]['qm'])
        self.assertEqual('source1',result['atoms'][result['atom_ids'].index(oxygen)]['name'])
        self.assertEqual(len(result['atoms']),len({a['serial'] for a in result['atoms']}))
        self.assertAlmostEqual(1.43,result['fragment_transfer']['connections'][0]['actual_length_angstrom'],places=12)
        self.assertLess(result['coordinate_provenance']['placement']['max_selected_pair_error_angstrom'],1e-8)
        self.assertEqual(snapshots,(source,target,packet));self.assertEqual(1,len(result['internal_constraints']))
        readback=independent_ring_readback(result,'[13CH3]O');self.assertEqual(readback['reference'],readback['actual'])

    def test_complete_copy_opens_only_explicit_source_hydrogen_and_keeps_nuclide_spectator(self):
        source=core.chemical_request('from_smiles',smiles='[2H]CO');target=core.chemical_request('from_smiles',smiles='C')
        host=next(i for i,a in zip(source['atom_ids'],source['atoms']) if a['element']=='O');leaving=hydrogen(source,host)
        packet=copied(source)['packet'];before=copy.deepcopy(packet)
        inspection=core.chemical_request('model_fragment',action='inspect',packet=packet,source_hydrogen_ids=[leaving])
        self.assertEqual(1,len(inspection['selection_report']['cut_bonds']))
        self.assertNotIn(leaving,inspection['selection_report']['atom_ids'])
        result=graft(target,packet,[connect(0,hydrogen(target),1.43)],source_hydrogen_ids=[leaving])
        self.assertEqual('C2H6O',result['properties']['formula']);self.assertIn(2,result['isotope_numbers'])
        self.assertEqual([leaving],result['coordinate_provenance']['consumed_source_hydrogen_ids']);self.assertEqual(before,packet)
        for identity in [next(i for i,n in zip(source['atom_ids'],source['isotope_numbers']) if n==2), 'missing']:
            with self.subTest(identity=identity),self.assertRaises(ValueError):
                core.chemical_request('model_fragment',action='inspect',packet=packet,source_hydrogen_ids=[identity])

    def test_two_real_aromatic_ports_form_full_naphthalene_without_partial_sanitization(self):
        source,target,packet,actions=aromatic_pair();snapshot=copy.deepcopy((source,target,packet))
        result=graft(target,packet,actions)
        self.assertEqual('C10H8',result['properties']['formula'])
        self.assertEqual(11,sum(b['kind']=='aromatic' for b in result['bonds']))
        self.assertEqual(2,len(result['fragment_transfer']['connections']));self.assertIn(13,result['isotope_numbers'])
        self.assertLess(result['coordinate_provenance']['placement']['max_anchor_residual_angstrom'],1e-10)
        self.assertEqual(18,len(independent(result)['atoms']))
        self.assertEqual(snapshot,(source,target,packet))
        readback=independent_ring_readback(result,'[13cH]1ccc2ccccc2c1')
        self.assertEqual(readback['reference'],readback['actual'])

    def test_incompatible_or_reused_multiports_refuse_without_stretching_or_silent_retyping(self):
        source,target,packet,actions=aromatic_pair();snapshot=copy.deepcopy((target,packet))
        bad=copy.deepcopy(actions);bad[1]['target']=copy.deepcopy(bad[0]['target'])
        with self.assertRaisesRegex(ValueError,'重复'):graft(target,packet,bad)
        bad=copy.deepcopy(actions);bad[1]['length_angstrom']=1.6
        with self.assertRaisesRegex(ValueError,'刚体接入不兼容'):graft(target,packet,bad)
        with self.assertRaisesRegex(ValueError,'额外旋转'):graft(target,packet,actions,twist_degrees=20)
        self.assertEqual(snapshot,(target,packet))

    def test_directed_ligand_reconnects_actual_dative_edge_to_compatible_site(self):
        source=cisplatin();packet=copied(source,[source['atom_ids'][1]])['packet']
        target=create('Pt','square_planar',['in']*4,charge=2,position=[10.,2.,-1.])
        center=target['atom_ids'][0]
        action=dict(port=0,action='connect',target=dict(kind='site',center_id=center,site=0),length_angstrom=2.)
        result=graft(target,packet,[action]);connection=result['fragment_transfer']['connections'][0]
        edge=next(b for b in result['bonds'] if b['kind']=='dative')
        self.assertEqual(connection['incoming_id'],result['atom_ids'][edge['a']-1])
        self.assertEqual(center,result['atom_ids'][edge['b']-1]);self.assertIn(15,result['isotope_numbers'])
        self.assertEqual(connection['incoming_id'],result['geometry_centers'][0]['slots'][0]['occupant_id'])
        self.assertTrue(any(b['type']=='DATIVE' for b in independent(result)['bonds']))
        wrong=copy.deepcopy(action);wrong['target']['site']=True
        with self.assertRaises(ValueError):graft(target,packet,[wrong])

    def test_protected_target_and_source_hydrogens_and_unacknowledged_external_constraint_refuse(self):
        source=core.chemical_request('from_smiles',smiles='CO');target=core.chemical_request('from_smiles',smiles='C')
        selected=source['atom_ids'][1];source['internal_constraints']=[dict(kind='B',atom_ids=source['atom_ids'][:2],
            target=math.dist(*coordinates(source)[:2]))]
        packet=copied(source,[selected])['packet'];leaving=hydrogen(target)
        with self.assertRaisesRegex(ValueError,'跨边界约束'):graft(target,packet,[connect(0,leaving,1.43)])
        result=graft(target,packet,[connect(0,leaving,1.43)],discard_external_constraints=True)
        self.assertEqual(1,len(result['fragment_transfer']['discarded_external_constraints']))
        target['frozen_atom_ids']=[leaving]
        with self.assertRaisesRegex(ValueError,'普通中性末端氢'):
            graft(target,packet,[connect(0,leaving,1.43)],discard_external_constraints=True)
        full=copied(target)['packet']
        with self.assertRaisesRegex(ValueError,'普通中性末端氢'):
            core.chemical_request('model_fragment',action='inspect',packet=full,source_hydrogen_ids=[leaving])

    def test_geometry_slot_frames_and_ordinary_h_substitution_remap_to_actual_neighbors(self):
        source=create('O','bent')
        for slot in source['geometry_centers'][0]['slots']:slot['length']=.96
        source=site_request(source,action='fill_hydrogens',center_id=source['atom_ids'][0])
        target=create('C','tetrahedral')
        for slot in target['geometry_centers'][0]['slots']:slot['length']=1.09
        target=site_request(target,action='fill_hydrogens',center_id=target['atom_ids'][0])
        packet=copied(source)['packet'];leaving=hydrogen(source)
        result=graft(target,packet,[connect(0,hydrogen(target),1.43)],source_hydrogen_ids=[leaving],twist_degrees=25.)
        self.assertEqual('CH4O',result['properties']['formula']);self.assertEqual(2,len(result['geometry_centers']))
        self.assertTrue(all(slot['occupant_id'] in result['atom_ids'] for center in result['geometry_centers'] for slot in center['slots']))
        optimized=core.chemical_request('model_optimize',**source_request(result),method='MMFF94',max_steps=1000)
        self.assertTrue(optimized['optimization']['converged'])


if __name__=='__main__':unittest.main()
