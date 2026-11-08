"""Directed coordination identity and canonical V3000/coordinate readback."""
import json
import subprocess
import unittest

from czy_workbench import core
from czy_workbench.molecular_bonds import is_covalent_single,table_order
from tests.workbench.test_manual_builder import draw


def independent(source):
    code='''
import sys,json
from rdkit import Chem
d=json.load(sys.stdin);m=Chem.MolFromMolBlock(d['molblock'],removeHs=False)
assert m is not None
print(json.dumps(dict(atoms=[dict(element=a.GetSymbol(),isotope=a.GetIsotope(),charge=a.GetFormalCharge(),
 h=a.GetTotalNumHs(includeNeighbors=True),radical=a.GetNumRadicalElectrons()) for a in m.GetAtoms()],
 bonds=[dict(a=b.GetBeginAtomIdx()+1,b=b.GetEndAtomIdx()+1,type=str(b.GetBondType())) for b in m.GetBonds()],
 xyz=m.GetConformer().GetPositions().tolist(),smiles=Chem.MolToSmiles(m))))
'''
    program=core.configuration()['chemical_python']
    run=subprocess.run([program,'-B','-c',code],input=json.dumps(source),text=True,capture_output=True,
                       timeout=30,env=core.environment(program,threads=2))
    if run.returncode:
        raise AssertionError(run.stderr)
    return json.loads(run.stdout)


def graph_request(source, **options):
    return dict(molblock=source['molblock'],atom_ids=source['atom_ids'],
        coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],**options)


def cisplatin():
    atoms=[]
    for element,charge,point,isotope in [('Pt',2,[0.,0.,0.],195),('N',0,[2.05,0.,0.],15),
            ('N',0,[0.,2.05,0.],0),('Cl',-1,[-2.3,0.,0.],0),('Cl',-1,[0.,-2.3,0.],0)]:
        atoms.append(dict(element=element,charge=charge,x=point[0],y=point[1],z=point[2],
            atom_id='fixture-'+str(len(atoms)),properties=dict(isotope=isotope,no_implicit=element=='Pt')))
    bonds=[dict(a=i,b=1,kind='dative',order=None) for i in range(2,6)]
    return core.chemical_request('edit_graph',atoms=atoms,bonds=bonds,add_hydrogens=True)


class BondSemantics(unittest.TestCase):
    def test_dative_is_not_a_numeric_single_bond(self):
        source=draw(action='stroke',element='N',end_position=[0.,0.])
        source=draw(source,action='stroke',element='Pt',end_position=[2.,0.])
        # No automatic hydride assignment for a manually chosen metal atom.
        self.assertEqual([3,0],source['implicit_hydrogens_by_atom'])
        directed=draw(source,action='bond',start_id=source['atom_ids'][0],end_id=source['atom_ids'][1],order='dative')
        covalent=draw(source,action='bond',start_id=source['atom_ids'][0],end_id=source['atom_ids'][1],order=1)
        self.assertEqual([3,0],directed['implicit_hydrogens_by_atom'])
        self.assertEqual(2,covalent['implicit_hydrogens_by_atom'][0])
        self.assertIsNone(directed['bonds'][0]['order'])
        self.assertEqual('dative',directed['bonds'][0]['kind'])
        self.assertEqual('donor_to_acceptor',directed['bonds'][0]['direction'])
        self.assertFalse(is_covalent_single(directed['bonds'][0]))
        self.assertNotEqual(directed['graph_fingerprint'],covalent['graph_fingerprint'])
        self.assertEqual('DATIVE',independent(directed)['bonds'][0]['type'])

    def test_direction_and_zero_order_are_distinct_identities(self):
        source=cisplatin()
        reversed_graph=draw(source,action='bond',start_id=source['atom_ids'][0],end_id=source['atom_ids'][1],order='dative')
        self.assertNotEqual(source['graph_fingerprint'],reversed_graph['graph_fingerprint'])
        self.assertNotEqual(independent(source)['smiles'],independent(reversed_graph)['smiles'])
        atoms=[dict(element='Na',charge=1,x=0,y=0,z=0),dict(element='Cl',charge=-1,x=3,y=0,z=0)]
        zero=core.chemical_request('edit_graph',atoms=atoms,bonds=[dict(a=1,b=2,kind='zero',order=None)])
        self.assertEqual('ZERO',independent(zero)['bonds'][0]['type'])
        self.assertIsNone(zero['bonds'][0]['order']);self.assertFalse(is_covalent_single(zero['bonds'][0]))

    def test_coordinate_projection_preserves_all_noncoordinate_records(self):
        source=cisplatin();self.assertIn('V3000',source['molblock'])
        atoms=[core.Atom(**a) for a in source['atoms']]
        for atom in atoms:
            atom.x+=.12345678;atom.y-=.23456789;atom.z+=.34567891
        text=core.molblock_coordinates(source['molblock'],atoms)
        reread=independent(dict(molblock=text));original=independent(source)
        self.assertEqual(original['atoms'],reread['atoms'])
        self.assertEqual(original['bonds'],reread['bonds'])
        for actual,expected in zip(reread['xyz'],atoms):
            self.assertLess(max(abs(actual[i]-getattr(expected,key)) for i,key in enumerate(('x','y','z'))),1e-8)
        def noncoordinate(block):
            inside=False;records=[]
            for line in block.splitlines():
                if line=='M  V30 BEGIN ATOM':inside=True
                elif line=='M  V30 END ATOM':inside=False
                elif inside:
                    fields=line.split();records.append(fields[:4]+fields[7:]);continue
                records.append(line)
            return records
        self.assertEqual(noncoordinate(source['molblock']),noncoordinate(text))

    def test_v3000_bad_identity_count_or_geometry_refuses(self):
        source=cisplatin();atoms=[core.Atom(**a) for a in source['atoms']]
        for block in [source['molblock'].replace('V30 1 Pt ','V30 1 Pd '),
                      source['molblock'].replace('V30 1 Pt ','V30 2 Pt '),
                      source['molblock'].replace('M  V30 END ATOM','M  V30 MISSING'),
                      source['molblock'].replace('V30 COUNTS 11','V30 COUNTS 12')]:
            with self.subTest(block=block[:70]),self.assertRaises(ValueError):core.molblock_coordinates(block,atoms)
        atoms[0].x=float('nan')
        with self.assertRaises(ValueError):core.molblock_coordinates(source['molblock'],atoms)

    def test_editor_roundtrip_preserves_typed_edges_and_atom_state(self):
        source=cisplatin()
        atoms=[dict(element=a['element'],charge=c,x=a['x'],y=a['y'],z=a['z'],atom_id=identity,properties=properties)
            for a,c,identity,properties in zip(source['atoms'],source['formal_charges'],source['atom_ids'],source['atom_properties'])]
        result=core.chemical_request('edit_graph',atoms=atoms,bonds=source['bonds'])
        self.assertEqual(source['atom_ids'],result['atom_ids'])
        self.assertEqual(source['bonds'],result['bonds'])
        self.assertEqual(independent(source),independent(result))
        self.assertEqual([195,15],result['isotope_numbers'][:2])
        self.assertEqual([2,0,0,-1,-1],result['formal_charges'][:5])
        self.assertEqual(['->']*4,[table_order(b) for b in result['bonds'][:4]])

    def test_viewer_copy_omits_dative_edges_and_is_never_canonical(self):
        source=cisplatin();projection=independent(dict(molblock=source['viewer_molblock']))
        self.assertIn('V2000',source['viewer_molblock']);self.assertIn('V3000',source['molblock'])
        self.assertEqual(6,len(projection['bonds']))
        self.assertTrue(all(b['type']=='SINGLE' for b in projection['bonds']))
        self.assertEqual(4,sum(b['kind']=='dative' for b in source['bonds']))
        # Projection retains the atom/isotope/formal-charge order even though
        # the acceptor's display-only valence differs after removing arrows.
        self.assertEqual([(a['element'],a['isotope'],a['charge']) for a in projection['atoms']],
                         [(a['element'],a['isotope'],a['charge']) for a in independent(source)['atoms']])

    def test_unsupported_parameter_or_embedding_routes_do_not_guess(self):
        source=cisplatin()
        for operation in ['model_embed','model_optimize','model_conformers']:
            with self.subTest(operation=operation),self.assertRaisesRegex(ValueError,'配位或零阶'):
                core.chemical_request(operation,**graph_request(source))

    def test_ambiguous_typed_rows_and_unknown_elements_refuse(self):
        atoms=[dict(element='N',charge=0,x=0,y=0,z=0),dict(element='Pt',charge=2,x=2,y=0,z=0)]
        for record in [dict(order='1',kind='dative'),dict(order='2',kind='zero'),
                       dict(order=None,kind='covalent'),dict(order='1',kind='aromatic'),dict(order=[],kind='dative'),
                       dict(order=None,kind='dative',direction='acceptor_to_donor'),
                       dict(order=None,kind='dative',rdkit_type='SINGLE')]:
            with self.subTest(record=record),self.assertRaises(ValueError):
                core.chemical_request('edit_graph',atoms=atoms,bonds=[dict(a=1,b=2,**record)])
        with self.assertRaises(ValueError):draw(action='stroke',element='Xx',end_position=[0,0])
        for element in ['Na','Ca','Fe','Pt','U','Og']:
            with self.subTest(element=element):
                result=draw(action='stroke',element=element,end_position=[0,0])
                self.assertEqual(element,result['atoms'][0]['element'])
                self.assertEqual(0,result['implicit_hydrogens_by_atom'][0])
                reopened=core.chemical_request('model_info',**graph_request(result))
                self.assertEqual(0,reopened['implicit_hydrogens_by_atom'][0])

    def test_invalid_covalent_row_is_not_silently_retyped_as_coordination(self):
        atoms=[dict(element='N',charge=0,x=0,y=0,z=0,properties=dict(explicit_hydrogens=3,no_implicit=True)),
               dict(element='Pt',charge=2,x=2,y=0,z=0)]
        with self.assertRaises(ValueError):
            core.chemical_request('edit_graph',atoms=atoms,bonds=[dict(a=1,b=2,order='1')])
        directed=core.chemical_request('edit_graph',atoms=atoms,bonds=[dict(a=1,b=2,order='->')])
        self.assertEqual('dative',directed['bonds'][0]['kind'])
        self.assertEqual(3,directed['implicit_hydrogens_by_atom'][0])
        covalent_block=directed['molblock'].replace('V30 1 9 1 2','V30 1 1 1 2')
        self.assertNotEqual(covalent_block,directed['molblock'])
        for operation in ['model_info','serialize']:
            # In a Molfile VAL=3 is a valence declaration, not HCOUNT=3.
            # Changing the edge legitimately leaves NH2; retain that SINGLE
            # edge instead of asserting a nonexistent explicit-H conflict.
            with self.subTest(operation=operation):
                result=core.chemical_request(operation,molblock=covalent_block)
                self.assertEqual('covalent',result['bonds'][0]['kind'])
                self.assertEqual('1',result['bonds'][0]['order'])
                self.assertEqual(2,result['implicit_hydrogens_by_atom'][0])


if __name__=='__main__':unittest.main()
