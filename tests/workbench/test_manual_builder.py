"""Graph and chemistry contracts for manual construction, without typed SMILES."""
import copy,json,math,subprocess,sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from czy_workbench import core
from czy_workbench.molecular_drawing import RING_TEMPLATES


def draw(source=None,**values):
    request={}
    if source and source.get('molblock'):
        request=dict(molblock=source['molblock'],atom_ids=source['atom_ids'],
            coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],layout2d=source['layout2d'])
    return core.chemical_request('model_draw',**dict(request,**values))


def independent_ring_readback(result, reference=None):
    # Keep RDKit in the configured chemistry environment, as in the product.
    # This oracle reads a Molfile and a separate reference SMILES; it does not
    # call the ring-construction or description implementations under test.
    code='''
import json,sys,math
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
d=json.load(sys.stdin)
m=Chem.MolFromMolBlock(d['molblock'],removeHs=False)
assert m is not None
actual=Chem.RemoveHs(m);Chem.RemoveStereochemistry(actual)
reference=Chem.MolFromSmiles(d['reference']) if d['reference'] else None
if reference is not None:Chem.RemoveStereochemistry(reference)
p=m.GetConformer()
print(json.dumps(dict(actual=Chem.MolToSmiles(actual),reference=Chem.MolToSmiles(reference) if reference else None,
 formula=rdMolDescriptors.CalcMolFormula(m),cycles=m.GetNumBonds()-m.GetNumAtoms()+len(Chem.GetMolFrags(m)),
 orders=[b.GetBondTypeAsDouble() for b in m.GetBonds()],aromatic_atoms=sum(a.GetIsAromatic() for a in m.GetAtoms()),
 nitrogen_hs=[a.GetTotalNumHs(includeNeighbors=True) for a in m.GetAtoms() if a.GetAtomicNum()==7],
 edge_lengths=[math.dist(list(p.GetAtomPosition(b.GetBeginAtomIdx())),list(p.GetAtomPosition(b.GetEndAtomIdx()))) for b in m.GetBonds()])))
'''
    program=core.configuration()['chemical_python']
    response=subprocess.run([program,'-B','-c',code],input=json.dumps(dict(molblock=result['molblock'],reference=reference)),
        capture_output=True,text=True,timeout=30,env=core.environment(program,threads=2))
    if response.returncode:
        raise AssertionError(response.stderr)
    return json.loads(response.stdout)


class ManualConstruction(unittest.TestCase):
    def assert_ring_graph(self, result, reference, formula, cycles=1):
        independent=independent_ring_readback(result,reference)
        self.assertEqual(independent['reference'],independent['actual'])
        self.assertEqual(formula,result['properties']['formula'])
        self.assertEqual(formula,independent['formula'])
        self.assertEqual(cycles,independent['cycles'])
        self.assertEqual(0,result['properties']['formal_charge'])
        self.assertFalse(result['ring_edit']['optimized'])
        self.assertFalse(result['coordinate_provenance']['optimized'])
        # Every covalent edge has distinct, finite 3D endpoints, even before embedding.
        self.assertTrue(all(length>.15 and math.isfinite(length) for length in independent['edge_lengths']))

    def assert_retained(self, source, result):
        retained=set(result['atom_ids']) & set(source['atom_ids'])
        def records(graph):
            # Row numbers and generated display names change when H rows are removed.
            return {i:({k:v for k,v in a.items() if k not in {'index','serial','name'}},p,charge,isotope)
                    for i,a,p,charge,isotope in zip(graph['atom_ids'],graph['atoms'],graph['layout2d'],
                        graph['formal_charges'],graph['isotope_numbers'])}
        before=records(source);after=records(result)
        self.assertEqual({i:before[i] for i in retained},{i:after[i] for i in retained})
        self.assertEqual(set(result['removed_atom_ids']),set(source['atom_ids'])-retained)

    def ethanol(self):
        result=draw(action='stroke',element='C',end_position=[0,0])
        result=draw(result,action='stroke',element='C',start_id=result['atom_ids'][0],end_position=[1.5,0])
        return draw(result,action='stroke',element='O',start_id=result['atom_ids'][1],end_position=[3,1])

    def test_blank_atom_chain_and_hydrogen_counts(self):
        result=self.ethanol()
        self.assertEqual('C2H6O',result['properties']['formula'])
        self.assertEqual([3,2,1],result['implicit_hydrogens_by_atom'])
        self.assertEqual([[0.,0.],[1.5,0.],[3.,1.]],result['layout2d'])
        self.assertEqual(3,len(result['atoms']))

    def test_double_and_triple_bonds(self):
        result=self.ethanol()
        double=draw(result,action='bond',start_id=result['atom_ids'][0],end_id=result['atom_ids'][1],order=2)
        self.assertEqual('C2H4O',double['properties']['formula'])
        triple=draw(result,action='bond',start_id=result['atom_ids'][0],end_id=result['atom_ids'][1],order=3)
        self.assertEqual('C2H2O',triple['properties']['formula'])
        self.assertEqual(result['atom_ids'],triple['atom_ids'])

    def test_manual_ring_closure(self):
        result=None
        for i in range(6):
            point=[1.5*math.cos(i*math.pi/3),1.5*math.sin(i*math.pi/3)]
            result=draw(result,action='stroke',element='C',end_position=point,
                **({'start_id':result['atom_ids'][-1]} if result else {}))
        self.assertEqual('C6H14',result['properties']['formula'])
        result=draw(result,action='bond',start_id=result['atom_ids'][-1],end_id=result['atom_ids'][0],order=1)
        self.assertEqual('C6H12',result['properties']['formula'])
        self.assertEqual(6,len(result['bonds']))

    def test_ring_templates_and_attachment(self):
        for name,formula in [('benzene','C6H6'),('cyclohexane','C6H12'),('cyclopentane','C5H10')]:
            with self.subTest(ring=name):
                ring=draw(action='ring',ring=name,position=[0,0])
                self.assertEqual(formula,ring['properties']['formula'])
        methane=draw(action='stroke',element='C',end_position=[0,0])
        toluene=draw(methane,action='ring',atom_id=methane['atom_ids'][0],ring='benzene')
        self.assertEqual('C7H8',toluene['properties']['formula'])
        self.assertEqual(methane['atom_ids'][0],toluene['atom_ids'][0])

    def test_heterocycle_catalogue_has_explicit_valid_connectivity(self):
        references={
            'cyclopropane':('C1CC1','C3H6'), 'cyclobutane':('C1CCC1','C4H8'),
            'cycloheptane':('C1CCCCCC1','C7H14'), 'cyclooctane':('C1CCCCCCC1','C8H16'),
            'pyridine':('n1ccccc1','C5H5N'), 'pyrimidine':('n1cnccc1','C4H4N2'),
            'pyrazine':('n1ccncc1','C4H4N2'), 'pyridazine':('n1ncccc1','C4H4N2'),
            'pyrrole':('[nH]1cccc1','C4H5N'), 'furan':('o1cccc1','C4H4O'),
            'thiophene':('s1cccc1','C4H4S'), 'imidazole':('[nH]1cncc1','C3H4N2'),
            'pyrazole':('[nH]1nccc1','C3H4N2'), 'oxazole':('o1cncc1','C3H3NO'),
            'thiazole':('s1cncc1','C3H3NS'), 'piperidine':('N1CCCCC1','C5H11N'),
            'pyrrolidine':('N1CCCC1','C4H9N'), 'tetrahydrofuran':('O1CCCC1','C4H8O'),
            'tetrahydropyran':('O1CCCCC1','C5H10O'), 'morpholine':('O1CCNCC1','C4H9NO'),
            'piperazine':('N1CCNCC1','C4H10N2')}
        for name,(smiles,formula) in references.items():
            with self.subTest(name=name):
                self.assert_ring_graph(draw(action='ring',ring=name),smiles,formula)

    def test_all_eight_locked_ester_ring_presets_match_explicit_graphs(self):
        # Exact named graph parity with the pinned Ester reference, not counts.
        references={
            'benzene':('c1ccccc1','C6H6'), 'cyclopentadiene':('C1C=CC=C1','C5H6'),
            'cyclopropane':('C1CC1','C3H6'), 'cyclobutane':('C1CCC1','C4H8'),
            'cyclopentane':('C1CCCC1','C5H10'), 'cyclohexane':('C1CCCCC1','C6H12'),
            'cycloheptane':('C1CCCCCC1','C7H14'), 'cyclooctane':('C1CCCCCCC1','C8H16')}
        for name,(smiles,formula) in references.items():
            with self.subTest(name=name):
                ring=draw(action='ring',ring=name)
                self.assert_ring_graph(ring,smiles,formula)
                if name=='cyclopentadiene':
                    readback=independent_ring_readback(ring)
                    self.assertEqual([1.,1.,1.,2.,2.],sorted(readback['orders']))
                    self.assertEqual(0,readback['aromatic_atoms'])

    def test_diene_attachment_and_only_saturated_spiro_port(self):
        methyl=draw(action='stroke',element='C',end_position=[0,0])
        for port,reference in [(0,'CC1=CC=CC1'),(4,'CC1C=CC=C1')]:
            with self.subTest(attachment_port=port):
                result=draw(methyl,action='ring',ring='cyclopentadiene',ring_port=port,atom_id=methyl['atom_ids'][0])
                self.assert_ring_graph(result,reference,'C6H8');self.assert_retained(methyl,result)
        source=draw(action='ring',ring='cyclohexane');snapshot=copy.deepcopy(source)
        options=dict(action='ring',ring='cyclopentadiene',ring_connection='spiro',atom_id=source['atom_ids'][0])
        result=draw(source,**options,ring_port=4)
        self.assert_ring_graph(result,'C1CCC2(CC1)C=CC=C2','C10H14',cycles=2)
        self.assert_retained(source,result)
        for port in range(4):
            with self.subTest(spiro_port=port),self.assertRaises(ValueError):draw(source,**options,ring_port=port)
        self.assertEqual(snapshot,source)

    def test_diene_shared_edges_promote_or_retain_declared_covalent_order(self):
        cases=[('cyclohexane',0,'C1CCC2=C(C1)C=CC2','C9H12',1.,2.,2.),
               ('cyclohexane',1,'C1CCC2C(C1)=CCC=2','C9H12',1.,1.,1.),
               ('cyclopentadiene',0,'C12=C(C=CC1)C=CC2','C8H8',2.,2.,2.),
               ('benzene',0,'C1C=CC2=CC=CC=C21','C9H8',1.5,2.,1.5),
               ('benzene',1,'C1C=C2C=CC=CC2=C1','C9H8',1.5,1.,1.5)]
        for base,port,reference,formula,before,template,after in cases:
            with self.subTest(base=base,port=port):
                source=draw(action='ring',ring=base)
                result=draw(source,action='ring',ring='cyclopentadiene',ring_connection='fused',
                            ring_port=port,edge_ids=source['atom_ids'][:2])
                self.assert_ring_graph(result,reference,formula,cycles=2)
                self.assert_retained(source,result)
                self.assertEqual(dict(atom_ids=source['atom_ids'][:2],before=before,template=template,after=after),
                                 result['ring_edit']['shared_bond_edit'])
                self.assertEqual(result['ring_edit'],result['coordinate_provenance']['ring_edit'])
                self.assertEqual(len(result['bonds']),len({frozenset((b['a'],b['b'])) for b in result['bonds']}))
                # Every surviving original edge except the selected shared one is unchanged.
                self.assertEqual(source['bonds'][1:],result['bonds'][1:len(source['bonds'])])

    def test_diene_shared_double_consumes_only_unprotected_ordinary_h(self):
        source=draw(action='ring',ring='cyclohexane')
        source=core.chemical_request('model_embed',molblock=source['molblock'],atom_ids=source['atom_ids'],seed=11)
        xyz=[[a[k] for k in ('x','y','z')] for a in source['atoms']]
        source=core.chemical_request('model_edit',molblock=source['molblock'],atom_ids=source['atom_ids'],
            coordinates=xyz,layout2d=source['layout2d'],action='isotope',isotope=13,selected_ids=[source['atom_ids'][0]])
        options=dict(action='ring',ring='cyclopentadiene',ring_connection='fused',edge_ids=source['atom_ids'][:2])
        result=draw(source,**options,frozen_ids=source['atom_ids'][:6],protected_ids=source['atom_ids'][:2])
        self.assert_ring_graph(result,'[13C]1(=C2CCCC1)CC=C2','C9H12',cycles=2)
        self.assertEqual(4,len(result['removed_atom_ids']));self.assert_retained(source,result)
        shared_h=[source['atom_ids'][b['b']-1] for b in source['bonds']
                  if b['a'] in {1,2} and source['atoms'][b['b']-1]['element']=='H']
        self.assertEqual(set(shared_h),set(result['removed_atom_ids']))
        snapshot=copy.deepcopy(source)
        row=dict(kind='B',atom_ids=[source['atom_ids'][0],shared_h[0]],
                 target=math.dist(xyz[0],xyz[source['atom_ids'].index(shared_h[0])]))
        for protection in [dict(frozen_ids=shared_h[:1]),dict(protected_ids=shared_h[:1]),dict(internal_constraints=[row])]:
            with self.subTest(protection=protection),self.assertRaises(ValueError):draw(source,**options,**protection)
        labeled=core.chemical_request('model_edit',molblock=source['molblock'],atom_ids=source['atom_ids'],
            coordinates=xyz,action='isotope',isotope=2,selected_ids=shared_h[:1])
        with self.assertRaises(ValueError):draw(labeled,**options)
        self.assertEqual(snapshot,source)

    def test_fusion_refuses_noncovalent_edges_or_silent_triple_reduction(self):
        atoms=[dict(element='C',charge=0,x=0,y=0,z=0),dict(element='C',charge=0,x=1.5,y=0,z=0)]
        for kind in ['dative','zero']:
            source=core.chemical_request('edit_graph',atoms=atoms,bonds=[dict(a=1,b=2,kind=kind,order=None)])
            snapshot=copy.deepcopy(source)
            for name in ['cyclopentadiene','cyclopentane','benzene']:
                with self.subTest(kind=kind,ring=name),self.assertRaisesRegex(ValueError,'真实共价键'):
                    draw(source,action='ring',ring=name,ring_connection='fused',edge_ids=source['atom_ids'][:2])
            self.assertEqual(snapshot,source)
        source=draw(action='stroke',element='C',end_position=[0,0])
        source=draw(source,action='stroke',element='C',start_id=source['atom_ids'][0],end_position=[1.5,0],order=3)
        snapshot=copy.deepcopy(source)
        for name in ['cyclopentadiene','benzene']:
            with self.subTest(ring=name),self.assertRaisesRegex(ValueError,'三键冲突'):
                draw(source,action='ring',ring=name,ring_connection='fused',edge_ids=source['atom_ids'][:2])
        self.assertEqual(snapshot,source)

    def test_conflicting_diene_single_port_does_not_erase_source_unsaturation(self):
        source=draw(action='ring',ring='cyclopentadiene');snapshot=copy.deepcopy(source)
        with self.assertRaises(ValueError):
            draw(source,action='ring',ring='cyclopentadiene',ring_connection='fused',
                 ring_port=1,edge_ids=source['atom_ids'][:2])
        self.assertEqual(snapshot,source)

    def test_true_shared_atom_spiro_union_preserves_source_geometry(self):
        source=draw(action='ring',ring='cyclohexane')
        result=draw(source,action='ring',ring='cyclopentane',ring_connection='spiro',atom_id=source['atom_ids'][0])
        self.assert_ring_graph(result,'C1CCC2(CC1)CCCC2','C10H18',cycles=2)
        self.assertEqual(10,len(result['atoms']));self.assertEqual(11,len(result['bonds']))
        self.assertEqual([source['atom_ids'][0]],result['ring_edit']['shared_atom_ids'])
        self.assert_retained(source,result)
        # Two spiro ring planes are not silently placed on top of each other in 3D.
        import numpy as np
        p=np.array([[a[k] for k in ('x','y','z')] for a in result['atoms']])
        old_normal=np.cross(p[1]-p[0],p[5]-p[0]);new_normal=np.cross(p[6]-p[0],p[9]-p[0])
        self.assertAlmostEqual(0.,float(np.dot(old_normal,new_normal)),places=9)

    def test_shared_edge_unions_match_named_fused_graphs(self):
        cases=[('benzene','benzene',0,'c1ccc2ccccc2c1','C10H8'),
               ('benzene','pyrrole',1,'c1ccc2[nH]ccc2c1','C8H7N'),
               ('benzene','furan',1,'c1ccc2occc2c1','C8H6O'),
               ('benzene','thiophene',1,'c1ccc2sccc2c1','C8H6S'),
               ('benzene','pyridine',1,'c1ccc2ncccc2c1','C9H7N'),
               ('benzene','pyridine',0,'c1ccc2cnccc2c1','C9H7N'),
               ('benzene','cyclohexane',0,'c1ccc2c(c1)CCCC2','C10H12'),
               ('cyclohexane','benzene',0,'c1ccc2c(c1)CCCC2','C10H12'),
               ('cyclohexane','cyclohexane',0,'C1CCC2CCCCC2C1','C10H18')]
        for base,name,port,smiles,formula in cases:
            with self.subTest(base=base,name=name,port=port):
                source=draw(action='ring',ring=base)
                result=draw(source,action='ring',ring=name,ring_connection='fused',ring_port=port,edge_ids=source['atom_ids'][:2])
                self.assert_ring_graph(result,smiles,formula,cycles=2)
                self.assertEqual(len(source['atoms'])+len(RING_TEMPLATES[name]['elements'])-2,len(result['atoms']))
                self.assertEqual(source['atom_ids'][:2],result['ring_edit']['shared_atom_ids'])
                self.assert_retained(source,result)
                edges=[frozenset((b['a'],b['b'])) for b in result['bonds']]
                self.assertEqual(len(edges),len(set(edges)))

    def test_repeated_fusion_constructs_a_polycyclic_graph(self):
        source=draw(action='ring',ring='benzene')
        two=draw(source,action='ring',ring='benzene',ring_connection='fused',edge_ids=source['atom_ids'][:2])
        three=draw(two,action='ring',ring='benzene',ring_connection='fused',edge_ids=source['atom_ids'][3:5])
        self.assert_ring_graph(three,'c1ccc2cc3ccccc3cc2c1','C14H10',cycles=3)
        self.assert_retained(two,three)

    def test_shared_hetero_ports_require_matching_elements_and_charge(self):
        source=draw(action='ring',ring='piperidine')
        with self.assertRaisesRegex(ValueError,'元素或形式电荷'):
            draw(source,action='ring',ring='cyclohexane',ring_connection='fused',edge_ids=source['atom_ids'][2:4])
        result=draw(source,action='ring',ring='piperidine',ring_connection='fused',ring_port=2,edge_ids=source['atom_ids'][2:4])
        self.assertEqual('C9H17N',result['properties']['formula'])
        self.assertEqual(1,sum(a['element']=='N' for a in result['atoms']))
        self.assert_retained(source,result)
        charged=core.chemical_request('model_edit',molblock=source['molblock'],atom_ids=source['atom_ids'],
            action='charge',charge=1,selected_ids=[source['atom_ids'][3]])
        with self.assertRaisesRegex(ValueError,'元素或形式电荷'):
            draw(charged,action='ring',ring='piperidine',ring_connection='fused',ring_port=2,edge_ids=charged['atom_ids'][2:4])

    def test_substitution_at_pyrrole_n_consumes_only_its_ordinary_h_count(self):
        source=draw(action='stroke',element='C',end_position=[0,0])
        result=draw(source,action='ring',ring='pyrrole',ring_port=3,atom_id=source['atom_ids'][0])
        self.assert_ring_graph(result,'Cn1cccc1','C5H7N')
        self.assertEqual([0],independent_ring_readback(result)['nitrogen_hs'])
        carbon_substituted=draw(source,action='ring',ring='pyrrole',ring_port=0,atom_id=source['atom_ids'][0])
        self.assertEqual([1],independent_ring_readback(carbon_substituted)['nitrogen_hs'])
        self.assert_retained(source,result)

    def test_port_orientation_and_directed_side_are_independent_of_graph_identity(self):
        source=draw(action='ring',ring='benzene')
        source=draw(source,action='stroke',start_id=source['atom_ids'][2],element='F',end_position=[5.,2.])
        options=dict(action='ring',ring='pyridine',ring_connection='fused',ring_port=1,edge_ids=source['atom_ids'][:2])
        a=draw(source,**options);b=draw(source,**options,ring_reverse=True)
        self.assertNotEqual(a['smiles'],b['smiles'])
        self.assertEqual(a['properties']['formula'],b['properties']['formula'])
        points=source['layout2d'];mid=[(points[0][k]+points[1][k])/2 for k in (0,1)]
        v=[points[1][k]-points[0][k] for k in (0,1)]
        upper=draw(source,**options,position=[mid[0]-v[1],mid[1]+v[0]],ring_directed=True)
        lower=draw(source,**options,position=[mid[0]+v[1],mid[1]-v[0]],ring_directed=True)
        self.assertEqual(upper['smiles'],lower['smiles'])
        self.assertNotEqual(upper['layout2d'][7:],lower['layout2d'][7:])
        self.assert_retained(source,upper);self.assert_retained(source,lower)

    def test_explicit_h_consumption_respects_constraints_freezing_and_isotopes(self):
        source=draw(action='ring',ring='cyclohexane')
        source=core.chemical_request('model_embed',molblock=source['molblock'],atom_ids=source['atom_ids'],seed=11)
        hydrogens=[b['b']-1 for b in source['bonds'] if b['a']==1 and source['atoms'][b['b']-1]['element']=='H']
        self.assertEqual(2,len(hydrogens))
        frozen=[source['atom_ids'][hydrogens[0]]]
        options=dict(action='ring',ring='cyclopentane',ring_connection='spiro',atom_id=source['atom_ids'][0])
        with self.assertRaises(ValueError):draw(source,**options,frozen_ids=frozen)
        with self.assertRaises(ValueError):draw(source,**options,protected_ids=frozen)
        xyz=[[a[k] for k in ('x','y','z')] for a in source['atoms']]
        row=dict(kind='B',atom_ids=[source['atom_ids'][0],frozen[0]],target=math.dist(xyz[0],xyz[hydrogens[0]]))
        with self.assertRaises(ValueError):draw(source,**options,internal_constraints=[row])
        result=draw(source,action='ring',ring='cyclopentane',ring_connection='fused',edge_ids=source['atom_ids'][:2],frozen_ids=frozen)
        self.assertIn(frozen[0],result['atom_ids'])
        self.assertEqual(2,len(result['removed_atom_ids']))
        self.assert_retained(source,result)
        isotope=core.chemical_request('from_smiles',smiles='[2H]C([2H])([2H])[2H]')
        carbon=next(i for i,a in zip(isotope['atom_ids'],isotope['atoms']) if a['element']=='C')
        with self.assertRaises(ValueError):draw(isotope,**dict(options,atom_id=carbon))

    def test_invalid_ring_actions_are_atomic_and_refuse_instead_of_substituting(self):
        source=draw(action='ring',ring='benzene');snapshot=copy.deepcopy(source)
        for values in [dict(ring='missing'),dict(ring_port=True),dict(ring_port=8),dict(ring_connection='bridge'),
                       dict(ring_connection='spiro'),dict(ring_connection='spiro',atom_id=source['atom_ids'][0]),
                       dict(ring_connection='fused',edge_ids=source['atom_ids'][0:1]),
                       dict(ring_connection='fused',edge_ids=[source['atom_ids'][0],source['atom_ids'][3]])]:
            with self.subTest(values=values),self.assertRaises(ValueError):draw(source,action='ring',**values)
            self.assertEqual(snapshot,source)

    def test_fused_heterocycle_embeds_and_reaches_a_real_force_field_minimum(self):
        source=draw(action='ring',ring='benzene')
        fused=draw(source,action='ring',ring='furan',ring_connection='fused',ring_port=1,edge_ids=source['atom_ids'][:2])
        embedded=core.chemical_request('model_embed',molblock=fused['molblock'],atom_ids=fused['atom_ids'],seed=42)
        optimized=core.chemical_request('model_optimize',molblock=embedded['molblock'],atom_ids=embedded['atom_ids'],
            max_steps=1000,method='MMFF94')
        self.assertTrue(optimized['optimization']['converged'])
        self.assertEqual('C8H6O',optimized['properties']['formula'])
        self.assertEqual(embedded['atom_ids'],optimized['atom_ids'])
        self.assertLessEqual(optimized['optimization']['energy_after'],optimized['optimization']['energy_before'])

    def test_explicit_h_is_consumed_without_moving_existing_atoms(self):
        source=core.chemical_request('model_embed',molblock=self.ethanol()['molblock'],seed=7)
        index=0;result=draw(source,action='extend',atom_id=source['atom_ids'][index],element='C')
        self.assertEqual('C3H8O',result['properties']['formula'])
        self.assertEqual(1,len(result['removed_atom_ids']))
        positions={identity:[a[k] for k in ('x','y','z')] for identity,a in zip(source['atom_ids'],source['atoms'])}
        self.assertTrue(all([a[k] for k in ('x','y','z')]==positions[identity] for identity,a in zip(result['atom_ids'],result['atoms']) if identity in positions))

    def test_protected_h_is_never_consumed_implicitly(self):
        source=core.chemical_request('from_smiles',smiles='C')
        frozen=[identity for identity,a in zip(source['atom_ids'],source['atoms']) if a['element']=='H']
        with self.assertRaises(ValueError):draw(source,action='extend',atom_id=source['atom_ids'][0],element='C',frozen_ids=frozen)

    def test_clicking_h_replaces_it_with_chosen_element(self):
        source=core.chemical_request('from_smiles',smiles='C')
        identity=source['atom_ids'][-1]
        result=draw(source,action='extend',atom_id=identity,element='O')
        self.assertEqual('CH4O',result['properties']['formula'])
        self.assertEqual('O',result['atoms'][result['atom_ids'].index(identity)]['element'])

    def test_three_dimensional_building_adds_explicit_hydrogens(self):
        methane=draw(action='stroke',element='C',end_position=[0,0],add_hydrogens=True)
        self.assertEqual(5,len(methane['atoms']))
        ethane=draw(methane,action='extend',atom_id=methane['atom_ids'][0],element='C',add_hydrogens=True)
        self.assertEqual('C2H6',ethane['properties']['formula'])
        self.assertEqual(8,len(ethane['atoms']))
        self.assertEqual(0,ethane['properties']['implicit_hydrogens'])

    def test_deleting_heavy_atom_removes_its_terminal_hydrogens(self):
        methane=draw(action='stroke',element='C',end_position=[0,0],add_hydrogens=True)
        result=draw(methane,action='erase_atom',atom_id=methane['atom_ids'][0])
        self.assertTrue(result['empty'])

    def test_replacement_deletion_and_empty_document(self):
        source=self.ethanol();identity=source['atom_ids'][2]
        result=draw(source,action='replace',atom_id=identity,element='N')
        self.assertEqual('C2H7N',result['properties']['formula'])
        result=draw(result,action='erase_atoms',selected_ids=result['atom_ids'])
        self.assertTrue(result['empty']);self.assertEqual([],result['atoms'])

    def test_invalid_valence_and_self_bonds_are_rejected(self):
        source=self.ethanol()
        with self.assertRaises(ValueError):draw(source,action='bond',start_id=source['atom_ids'][1],end_id=source['atom_ids'][2],order=3)
        with self.assertRaises(ValueError):draw(source,action='bond',start_id=source['atom_ids'][0],end_id=source['atom_ids'][0],order=1)

    def test_stroke_is_one_graph_edit(self):
        source=draw(action='stroke',element='C',start_position=[-1,0],end_position=[1,0],dragged=True)
        self.assertEqual(2,len(source['atoms']));self.assertEqual(1,len(source['bonds']))
        self.assertEqual('C2H6',source['properties']['formula'])

    def test_layout_roundtrip_does_not_change_3d_coordinates(self):
        source=self.ethanol();layout=[[0.,4.],[4.,3.],[6.,8.]]
        result=core.chemical_request('model_info',molblock=source['molblock'],atom_ids=source['atom_ids'],
            coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],layout2d=layout)
        self.assertEqual(layout,result['layout2d'])
        self.assertEqual(source['atoms'],result['atoms'])

    def test_hand_drawn_molecule_embeds_and_optimizes(self):
        source=self.ethanol()
        embedded=core.chemical_request('model_embed',molblock=source['molblock'],atom_ids=source['atom_ids'],seed=9)
        result=core.chemical_request('model_optimize',molblock=embedded['molblock'],atom_ids=embedded['atom_ids'],max_steps=1000,method='MMFF94')
        self.assertTrue(result['optimization']['converged'])
        self.assertLess(result['optimization']['energy_after'],result['optimization']['energy_before'])
        self.assertEqual('C2H6O',result['properties']['formula'])


if __name__=='__main__':unittest.main(verbosity=2)
