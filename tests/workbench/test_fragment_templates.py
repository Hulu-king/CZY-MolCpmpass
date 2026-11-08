"""Selected-only reusable packets through the real final-union worker path."""
import copy
import json
import math
import unittest
import numpy as np

from czy_workbench import core
from tests.workbench.test_fragment_transfer import copied,extract,source_request
from tests.workbench.test_fragment_graft import aromatic_pair,chelate_pair,hydrogen,connect,graft
from tests.workbench.test_geometry_sites import create,attach,request as site_request
from tests.workbench.test_manual_builder import independent_ring_readback
from tests.workbench.test_selection_transform import coordinates
from czy_workbench.molecular_coordination import CATALOG


def capture(packet,**options):
    return core.chemical_request('model_fragment',action='capture',packet=packet,**options)


def inspect(packet,**options):
    return core.chemical_request('model_fragment',action='inspect',packet=packet,**options)


def named_aromatic_pair(existing_ports=0):
    source,target,parent,actions=aromatic_pair();raw=capture(parent)['packet']
    for port in raw['ports']:
        host=raw['source']['atom_ids'].index(port['inside_id']);origin=np.array(raw['source']['atoms'][host]['coordinates'])
        neighbors=[]
        for edge in raw['source']['bonds']:
            if host+1 in (edge['a'],edge['b']):
                index=(edge['b'] if edge['a']==host+1 else edge['a'])-1
                neighbors.append((edge,index))
        neighbors.sort(key=lambda row:row[0]['kind']!='aromatic')
        directions=[port['direction3d']];slots=[dict(bond='1.5',length=1.4,occupant_id=None)]
        for edge,index in neighbors:
            delta=np.array(raw['source']['atoms'][index]['coordinates'])-origin
            directions.append((delta/np.linalg.norm(delta)).tolist())
            slots.append(dict(bond=edge['order'],length=float(np.linalg.norm(delta)),occupant_id=raw['source']['atom_ids'][index]))
        native=np.asarray(CATALOG['trigonal_planar']['directions']);actual=np.asarray(directions)
        left,_,right=np.linalg.svd(native.T@actual);frame=right.T@np.diag([1.,1.,np.linalg.det(right.T@left.T)])@left.T
        raw['source']['geometry_centers'].append(dict(center_id=port['inside_id'],geometry='trigonal_planar',frame=frame.tolist(),slots=slots))
    for port in raw['ports']:port['source_slot']=0
    raw['ports']=raw['ports'][:existing_ports]
    return source,target,raw,actions


class FragmentTemplates(unittest.TestCase):
    def test_named_source_covalent_slots_need_explicit_final_state_and_preserve_source(self):
        cases = [('C','tetrahedral',['1']*4,[1,2,3],1.54,'CC','C2H6'),
                 ('O','single',['2'],[],1.22,'C=O','CH2O'),
                 ('C','linear',['3','1'],[1],1.20,'C#C','C2H2')]
        for element,geometry,roles,hydrogen_sites,length,smiles,formula in cases:
            source=create(element,geometry,roles)
            for site in hydrogen_sites:
                source=attach(source,site,dict(type='atom',element='H',charge=0),1.09)
            source['atoms'][0].update(name='source-root',chain='B',residue='LIG',resid='9')
            source['frozen_atom_ids']=[source['atom_ids'][0]];source['atoms'][0]['qm']=True
            old=copy.deepcopy(source);raw=capture(copied(source)['packet'])['packet']
            sites=inspect(raw)['source_sites'];self.assertEqual(1,len(sites))
            choice=[dict(center_id='a0',site=0)]
            undeclared=capture(raw,source_sites=choice)['packet']
            packet=capture(raw,source_sites=choice,source_states=[dict(atom_id='a0',radical_electrons=0,aromatic=False)])['packet']
            self.assertTrue(packet['ports'][0]['construction_site']);self.assertEqual([],inspect(packet)['source_sites'])
            self.assertEqual(int(roles[0]),packet['source']['atoms'][0]['properties']['radical_electrons'])
            target=(core.chemical_request('from_smiles',smiles='C') if roles[0]=='1' else
                    create('C','trigonal_planar' if roles[0]=='2' else 'linear',[roles[0]]+['1']*(2 if roles[0]=='2' else 1)))
            if roles[0]!='1':target=site_request(target,action='fill_hydrogens',center_id=target['atom_ids'][0])
            action=(connect(0,hydrogen(target),length) if roles[0]=='1' else
                    dict(port=0,action='connect',target=dict(kind='site',center_id=target['atom_ids'][0],site=0,complete_valence=True),length_angstrom=length))
            with self.subTest(role=roles[0]),self.assertRaisesRegex(ValueError,'未声明的价态'):
                graft(target,undeclared,[action])
            result=graft(target,json.loads(json.dumps(packet)),[action]);read=independent_ring_readback(result,smiles)
            self.assertEqual(read['reference'],read['actual']);self.assertEqual(formula,result['properties']['formula'])
            identity=result['fragment_transfer']['id_map']['a0'];index=result['atom_ids'].index(identity)
            self.assertEqual(0,result['atom_properties'][index]['radical_electrons']);self.assertEqual('source-root',result['atoms'][index]['name'])
            self.assertTrue(result['atoms'][index]['qm']);self.assertIn(identity,result['frozen_atom_ids'])
            state=result['coordinate_provenance']['source_construction_states'][0]
            self.assertEqual(identity,state['atom_id']);self.assertEqual(int(roles[0]),state['before']['radical_electrons'])
            center=next(c for c in result['geometry_centers'] if c['center_id']==identity)
            self.assertEqual(target['atom_ids'][0],center['slots'][0]['occupant_id']);self.assertEqual(length,center['slots'][0]['length'])
            reopened=core.chemical_request('model_info',**source_request(result),fragment_transfer=result['fragment_transfer'])
            self.assertEqual(result['fragment_transfer'],reopened['fragment_transfer'])
            # Canonical MOL parsing can normalize no_implicit on a fully
            # saturated atom. That separate format-policy gap remains M03;
            # it is not evidence that this flag roundtrips unchanged.
            for before,after in zip(result['atom_properties'],reopened['atom_properties']):
                for key in ('isotope','radical_electrons','explicit_hydrogens','aromatic'):
                    self.assertEqual(before[key],after[key])
            self.assertEqual(result['implicit_hydrogens_by_atom'],reopened['implicit_hydrogens_by_atom'])
            self.assertEqual(result['formal_charges'],reopened['formal_charges']);self.assertEqual(old,source)
            if roles[0]=='1':
                capped=extract(packet,boundary_actions=[dict(port=0,action='cap_hydrogen',length_angstrom=1.09)])
                self.assertEqual('CH4',capped['properties']['formula'])
                leaving=inspect(packet)['source_hydrogens'][0]['atom_id']
                derived=capture(packet,source_hydrogen_ids=[leaving])['packet']
                self.assertEqual(packet['source']['construction_states'],derived['source']['construction_states'])
                self.assertTrue(derived['ports'][0]['construction_site']);self.assertEqual(2,len(derived['ports']))
                capped=extract(derived,boundary_actions=[dict(port=i,action='cap_hydrogen',length_angstrom=1.09) for i in (0,1)])
                self.assertEqual('CH4',capped['properties']['formula'])

    def test_named_source_incoming_and_outgoing_dative_slots_keep_actual_direction(self):
        for incoming in (True,False):
            metal=create('Pt','square_planar',['in']*4,charge=2)
            donor=create('N','tetrahedral',['out','1','1','1'],position=[8.,2.,-1.])
            donor=site_request(donor,action='fill_hydrogens',center_id=donor['atom_ids'][0])
            source,target=(metal,donor) if incoming else (donor,metal)
            packet=capture(copied(source)['packet'],source_sites=[dict(center_id=source['atom_ids'][0],site=0)])['packet']
            self.assertEqual(not incoming,packet['ports'][0]['begin_inside'])
            result=graft(target,packet,[dict(port=0,action='connect',target=dict(kind='site',center_id=target['atom_ids'][0],site=0),length_angstrom=2.05)])
            edge=next(e for e in result['bonds'] if e['kind']=='dative')
            self.assertEqual(('N','Pt'),tuple(result['atoms'][edge[k]-1]['element'] for k in ('a','b')))
            self.assertEqual('donor_to_acceptor',edge['direction'])
            self.assertEqual(1,sum(e['kind']=='dative' for e in result['bonds']))
            read=independent_ring_readback(result);self.assertEqual(0,read['cycles'])

    def test_named_aromatic_vacancies_form_actual_cycle_with_exact_rigid_fit(self):
        source,target,raw,actions=named_aromatic_pair();snapshot=copy.deepcopy(raw)
        choices=[dict(center_id=c['center_id'],site=0) for c in raw['source']['geometry_centers']]
        self.assertEqual(2,len(inspect(raw)['source_sites']))
        packet=capture(raw,source_sites=choices)['packet'];self.assertEqual(2,len(packet['ports']))
        result=graft(target,packet,actions);read=independent_ring_readback(result,'[13cH]1ccc2ccccc2c1')
        self.assertEqual(read['reference'],read['actual']);self.assertEqual(2,read['cycles'])
        self.assertEqual(11,sum(e['kind']=='aromatic' for e in result['bonds']))
        bad=copy.deepcopy(actions);bad[0]['length_angstrom']+=.2
        with self.assertRaisesRegex(ValueError,'刚体'):graft(target,packet,bad)
        self.assertEqual(snapshot,raw)
        # Explicit raw construction draft: a final aromatic state is declared,
        # not inferred from the numeric 1.5 port label or sanitized in isolation.
        draft=copy.deepcopy(raw);host=choices[0]['center_id'];index=draft['source']['atom_ids'].index(host)
        draft['source']['atoms'][index]['properties'].update(radical_electrons=1,aromatic=False)
        declared=capture(draft,source_sites=choices,source_states=[dict(atom_id=host,radical_electrons=0,aromatic=True)])['packet']
        result=graft(target,declared,actions);read=independent_ring_readback(result,'[13cH]1ccc2ccccc2c1')
        self.assertEqual(read['reference'],read['actual'])
        state=result['coordinate_provenance']['source_construction_states'][0]
        self.assertEqual(dict(radical_electrons=1,aromatic=False),state['before'])
        self.assertEqual(dict(radical_electrons=0,aromatic=True),state['after'])

    def test_named_source_slots_and_states_reject_duplicates_and_undeclared_chemistry(self):
        source=create('C','single',['1']);raw=capture(copied(source)['packet'])['packet'];snapshot=copy.deepcopy(raw)
        choices=[dict(center_id='a0',site=0)]
        with self.assertRaisesRegex(ValueError,'重复'):capture(raw,source_sites=choices*2)
        packet=capture(raw,source_sites=choices)['packet']
        with self.assertRaisesRegex(ValueError,'实际命名空位'):capture(packet,source_sites=choices)
        bad_states=[dict(atom_id='a0',radical_electrons=5,aromatic=False),dict(atom_id='a0',radical_electrons=True,aromatic=False),
                    dict(atom_id='a0',radical_electrons=0,aromatic=True),dict(atom_id='missing',radical_electrons=0,aromatic=False)]
        for state in bad_states:
            with self.subTest(state=state),self.assertRaises(ValueError):capture(raw,source_sites=choices,source_states=[state])
        with self.assertRaises(ValueError):capture(raw,source_states=[dict(atom_id='a0',radical_electrons=0,aromatic=False)])
        declared=capture(raw,source_sites=choices,source_states=[dict(atom_id='a0',radical_electrons=0,aromatic=False)])['packet']
        target=core.chemical_request('from_smiles',smiles='C')
        with self.assertRaisesRegex(ValueError,'未声明的价态'):
            graft(target,declared,[connect(0,hydrogen(target),1.54)])
        malformed=copy.deepcopy(packet);malformed['ports'][0]['construction_site']=1
        with self.assertRaises(ValueError):inspect(malformed)
        self.assertEqual(snapshot,raw)

    def test_capture_omits_unselected_nuclei_original_ids_paths_and_boundary_constraints(self):
        source=core.chemical_request('from_smiles',smiles='[13CH3]O')
        source['atoms'][0]['name']='PRIVATE_UNSELECTED_ATOM'
        source['coordinate_provenance']=dict(source='/private/research/source.mol',secret='PRIVATE_TAG')
        source['internal_constraints']=[dict(kind='B',atom_ids=source['atom_ids'][:2],target=math.dist(*coordinates(source)[:2]))]
        source['frozen_atom_ids']=[source['atom_ids'][1]];source['atoms'][1]['qm']=True
        packet=copied(source,[source['atom_ids'][1]])['packet'];snapshot=copy.deepcopy((source,packet))
        with self.assertRaisesRegex(ValueError,'跨边界约束'):capture(packet)
        result=capture(packet,discard_external_constraints=True);raw=result['packet'];encoded=json.dumps(raw)
        self.assertEqual(1,result['omitted_external_constraint_count']);self.assertEqual(2,len(raw['source']['atoms']))
        self.assertEqual({'O','H'},{r['element'] for r in raw['source']['atoms']})
        for secret in source['atom_ids']+['/private/research','PRIVATE_TAG','PRIVATE_UNSELECTED_ATOM','molblock','coordinate_provenance']:
            self.assertNotIn(secret,encoded)
        self.assertEqual([],raw['source']['internal_constraints']);self.assertIsNone(result['selection_report']['cut_bonds'][0]['outside_atom'])
        restored=extract(json.loads(encoded),boundary_actions=[dict(port=0,action='cap_hydrogen',length_angstrom=.96)])
        self.assertEqual('H2O',restored['properties']['formula']);self.assertTrue(restored['atoms'][0]['qm'])
        self.assertEqual([restored['atom_ids'][0]],restored['frozen_atom_ids'])
        self.assertEqual(snapshot,(source,packet))

    def test_whole_chiral_nuclide_template_preserves_exact_geometry_labels_internal_constraints_and_archive(self):
        source=core.chemical_request('from_smiles',smiles='[2H][13CH2][C@H](F)Cl')
        for i,atom in enumerate(source['atoms']):atom.update(name='chosen'+str(i),chain='B',residue='LIG',resid='8A',serial=21+i)
        source['internal_constraints']=[dict(kind='B',atom_ids=source['atom_ids'][:2],target=math.dist(*coordinates(source)[:2]))]
        source['frozen_atom_ids']=source['atom_ids'][:2];source['atoms'][2]['qm']=True
        raw=capture(copied(source)['packet'])['packet'];snapshot=copy.deepcopy(raw)
        result=extract(json.loads(json.dumps(raw)));read=independent_ring_readback(result,source['smiles'])
        self.assertEqual(read['reference'],read['actual']);self.assertEqual(coordinates(source),coordinates(result))
        self.assertEqual(source['atom_properties'],result['atom_properties']);self.assertEqual(source['stereocenters'],result['stereocenters'])
        for a,b in zip(source['atoms'],result['atoms']):
            self.assertEqual({k:a[k] for k in ['name','chain','residue','resid','serial','qm']},
                             {k:b[k] for k in ['name','chain','residue','resid','serial','qm']})
        self.assertEqual(1,len(result['internal_constraints']));self.assertEqual(2,len(result['frozen_atom_ids']))
        reopened=core.chemical_request('model_info',**source_request(result),fragment_transfer=result['fragment_transfer'])
        self.assertEqual(result['fragment_transfer'],reopened['fragment_transfer']);self.assertEqual(snapshot,raw)

    def test_aromatic_multiport_raw_selection_closes_real_cycle_without_parent_or_fake_atoms(self):
        source,target,packet,actions=aromatic_pair();raw=capture(packet)['packet'];snapshot=copy.deepcopy(raw)
        self.assertEqual(8,len(raw['source']['atoms']));self.assertEqual(2,len(raw['ports']))
        self.assertTrue(all(p['connection']['kind']=='aromatic' for p in raw['ports']))
        with self.assertRaises(ValueError):extract(raw,boundary_actions=[dict(port=i,action='cap_hydrogen',length_angstrom=1.09) for i in (0,1)])
        result=graft(target,json.loads(json.dumps(raw)),actions);read=independent_ring_readback(result,'[13cH]1ccc2ccccc2c1')
        self.assertEqual(read['reference'],read['actual']);self.assertEqual(2,read['cycles'])
        self.assertEqual(11,sum(b['kind']=='aromatic' for b in result['bonds']));self.assertEqual(1,result['isotope_numbers'].count(13))
        bad=copy.deepcopy(actions);bad[0]['length_angstrom']+=.2
        with self.assertRaisesRegex(ValueError,'端口|刚体'):graft(target,raw,bad)
        self.assertEqual(snapshot,raw)

    def test_directed_two_donor_template_reconstructs_actual_chelate_cycle(self):
        source,target,packet,actions=chelate_pair();raw=capture(packet)['packet']
        self.assertNotIn('Pt',{a['element'] for a in raw['source']['atoms']})
        self.assertTrue(all(p['begin_inside'] and p['connection']['kind']=='dative' for p in raw['ports']))
        result=graft(target,raw,actions);read=independent_ring_readback(result)
        self.assertEqual(1,read['cycles']);self.assertEqual(2,sum(b['kind']=='dative' for b in result['bonds']))
        for edge in result['bonds']:
            if edge['kind']=='dative':
                self.assertEqual('N',result['atoms'][edge['a']-1]['element']);self.assertEqual('Pt',result['atoms'][edge['b']-1]['element'])

    def test_source_center_cut_slots_remap_to_new_real_occupants_and_keep_frame(self):
        source=create('Pt','square_planar',['in']*4,charge=2)
        source=attach(source,0,dict(type='ligand',name='ammonia'),2.05)
        packet=copied(source,[source['atom_ids'][0]])['packet'];raw=capture(packet)['packet']
        self.assertEqual(0,raw['ports'][0]['source_slot']);self.assertFalse(raw['ports'][0]['begin_inside'])
        target=create('N','tetrahedral',['out','1','1','1'],position=[8.,2.,-1.])
        target=site_request(target,action='fill_hydrogens',center_id=target['atom_ids'][0])
        result=graft(target,raw,[dict(port=0,action='connect',target=dict(kind='site',center_id=target['atom_ids'][0],site=0),length_angstrom=2.05)])
        incoming=result['fragment_transfer']['id_map']['a0'];center=next(c for c in result['geometry_centers'] if c['center_id']==incoming)
        self.assertEqual(target['atom_ids'][0],center['slots'][0]['occupant_id']);self.assertEqual(2.05,center['slots'][0]['length'])
        self.assertEqual(3,sum(s['occupant_id'] is None for s in center['slots']))
        self.assertEqual('DATIVE',next(b['rdkit_type'] for b in result['bonds'] if b['kind']=='dative'))
        rotation=result['coordinate_provenance']['placement']['rotation'];original=source['geometry_centers'][0]['frame']
        for i in range(3):
            for j in range(3):self.assertAlmostEqual(sum(rotation[i][k]*original[k][j] for k in range(3)),center['frame'][i][j],places=12)

    def test_cross_boundary_wedge_preference_rebinds_to_actual_new_neighbor(self):
        source=core.chemical_request('from_smiles',smiles='C[C@H](F)Cl');target=core.chemical_request('from_smiles',smiles='C')
        source['stereo_bond_preferences']=[dict(center_id=source['atom_ids'][1],neighbor_id=source['atom_ids'][0])]
        raw=capture(copied(source,source['atom_ids'][1:4])['packet'])['packet'];self.assertTrue(raw['ports'][0]['stereo_preference'])
        result=graft(target,raw,[connect(0,hydrogen(target),1.54)],twist_degrees=37.)
        mapping=result['fragment_transfer']['id_map']
        self.assertIn(dict(center_id=mapping['a0'],neighbor_id=target['atom_ids'][0]),result['stereo_bond_preferences'])
        self.assertEqual(source['stereocenters'][0]['CIP'],next(c['CIP'] for c in result['stereocenters'] if result['atom_ids'][c['atom']-1]==mapping['a0']))

    def test_whole_template_source_hydrogen_ports_reuse_guard_and_retain_isotopic_hydrogen(self):
        source=core.chemical_request('from_smiles',smiles='[2H]CO');raw=capture(copied(source)['packet'])['packet']
        inspection=inspect(raw);selected=next(h for h in inspection['source_hydrogens'] if h['host_id']=='a2')
        self.assertNotIn('a0',[h['atom_id'] for h in inspection['source_hydrogens']])
        with self.assertRaises(ValueError):inspect(raw,source_hydrogen_ids=['a0'])
        target=core.chemical_request('from_smiles',smiles='C');snapshot=copy.deepcopy(raw)
        result=graft(target,raw,[connect(0,hydrogen(target),1.43)],source_hydrogen_ids=[selected['atom_id']])
        self.assertEqual(1,result['isotope_numbers'].count(2));self.assertEqual('C2H6O',result['properties']['formula'])
        self.assertEqual(snapshot,raw)
        frozen=copy.deepcopy(raw);frozen['source']['frozen_ids']=[selected['atom_id']]
        with self.assertRaises(ValueError):inspect(frozen,source_hydrogen_ids=[selected['atom_id']])

    def test_existing_unresolved_hydrogen_host_cannot_be_opened_as_ordinary_hydrogen(self):
        source=core.chemical_request('from_smiles',smiles='[H][H]');raw=capture(copied(source,source['atom_ids'][:1],include_terminal_hydrogens=False)['packet'])['packet']
        self.assertEqual([],inspect(raw)['source_hydrogens'])
        with self.assertRaises(ValueError):inspect(raw,source_hydrogen_ids=['a0'])

    def test_partial_template_can_open_hydrogen_while_aromatic_ports_are_retained(self):
        _,target,packet,actions=aromatic_pair();raw=capture(packet)['packet'];inspection=inspect(raw)
        selected=inspection['source_hydrogens'][0]['atom_id'];new=inspect(raw,source_hydrogen_ids=[selected])
        self.assertEqual(3,len(new['selection_report']['cut_bonds']));self.assertEqual(7,new['selection_report']['atom_count'])
        self.assertEqual(2,sum(p['connection']['kind']=='aromatic' for p in new['selection_report']['cut_bonds']))

    def test_multiple_bond_templates_require_the_same_explicit_valence_completion_as_clipboard(self):
        for smiles,geometry,bonds,length,formula in [('C=O','trigonal_planar',['2','1','1'],1.22,'CH2O'),('C#C','linear',['3','1'],1.20,'C2H2')]:
            source=core.chemical_request('from_smiles',smiles=smiles);raw=capture(copied(source,[source['atom_ids'][1]])['packet'])['packet']
            target=create('C',geometry,bonds);target=site_request(target,action='fill_hydrogens',center_id=target['atom_ids'][0])
            action=dict(port=0,action='connect',target=dict(kind='site',center_id=target['atom_ids'][0],site=0),length_angstrom=length)
            with self.subTest(smiles=smiles),self.assertRaisesRegex(ValueError,'未声明的价态'):graft(target,raw,[action])
            action['target']['complete_valence']=True;result=graft(target,raw,[action])
            self.assertEqual(formula,result['properties']['formula']);read=independent_ring_readback(result,smiles)
            self.assertEqual(read['reference'],read['actual'])

    def test_zero_order_template_detaches_explicitly_and_invalid_declared_atom_state_refuses_final_adoption(self):
        source=core.chemical_request('edit_graph',atoms=[dict(element='He',x=x,y=0.,z=0.,charge=0,properties=dict(no_implicit=True)) for x in (0.,3.)],
            bonds=[dict(a=1,b=2,kind='zero',order=None)],add_hydrogens=False)
        raw=capture(copied(source,source['atom_ids'][:1])['packet'])['packet'];self.assertEqual('zero',raw['ports'][0]['connection']['kind'])
        result=extract(raw,boundary_actions=[dict(port=0,action='detach')]);self.assertEqual(1,len(result['atoms']));self.assertEqual([],result['bonds'])
        with self.assertRaises(ValueError):extract(raw,boundary_actions=[dict(port=0,action='cap_hydrogen',length_angstrom=.74)])
        bad=copy.deepcopy(raw);bad['source']['atoms'][0]['implicit_hydrogens']=1
        with self.assertRaisesRegex(ValueError,'未声明的价态'):extract(bad,boundary_actions=[dict(port=0,action='detach')])

    def test_malformed_templates_never_drop_unknown_fields_or_reinterpret_units_states_and_ports(self):
        source,target,packet,actions=aromatic_pair();raw=capture(packet)['packet'];snapshot=copy.deepcopy(raw)
        mutations=[lambda p:p.update(private_path='/private'),lambda p:p.update(coordinate_unit='bohr'),
            lambda p:p['source'].update(molblock='secret parent'),lambda p:p['source']['atom_ids'].__setitem__(1,'a0'),
            lambda p:p['source']['atoms'][0].update(qm=1),lambda p:p['source']['atoms'][0]['properties'].update(isotope=True),
            lambda p:p['source']['atoms'][0]['labels'].update(atom_id='private-parent'),
            lambda p:p['source']['atoms'][0]['properties'].update(radical_electrons=-1),
            lambda p:p['source']['atoms'][0]['coordinates'].__setitem__(0,float('nan')),
            lambda p:p['source']['bonds'][0].update(a=True),lambda p:p['source']['bonds'][0].update(order='1'),
            lambda p:p['ports'][0].update(begin_inside=1),lambda p:p['ports'][0].update(inside_id='private-parent'),
            lambda p:p['ports'][0].update(direction3d=[0.,0.,0.]),lambda p:p['ports'][0].update(source_slot=True),
            lambda p:p['ports'][0]['connection'].update(kind='covalent'),lambda p:p['ports'][0].update(outside_atom={'element':'C'})]
        for index,mutate in enumerate(mutations):
            bad=copy.deepcopy(raw);mutate(bad)
            with self.subTest(case=index),self.assertRaises(ValueError):inspect(bad)
        self.assertEqual(snapshot,raw)


if __name__=='__main__':unittest.main()
