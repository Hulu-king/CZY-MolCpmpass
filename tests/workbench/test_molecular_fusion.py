"""Scientific boundary checks for independent molecular integration."""
import copy
import math
import json
from pathlib import Path
import sys
import tempfile
import subprocess
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from czy_workbench import core
from czy_workbench.molecular_quantum import build_input,cp2k_coordinates,read_quantum_output
from czy_workbench.molecular_geometry import validate_optimization_scope_result


class MolecularContracts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ethanol=core.chemical_request('from_smiles',smiles='CCO')

    def request(self,result=None,**kwargs):
        result=result or self.ethanol
        return dict(molblock=result['molblock'],atom_ids=result['atom_ids'],
            coordinates=[[a[k] for k in ('x','y','z')] for a in result['atoms']],**kwargs)

    def test_all_fragment_graphs_and_bond_lengths(self):
        formulas={'methyl':'C3H8O','hydroxyl':'C2H6O2','amino':'C2H7NO','carbonyl':'C3H6O2',
            'carboxyl':'C3H6O3','amide':'C3H7NO2','phenyl':'C8H10O','pyridyl':'C7H9NO',
            'cyclohexyl':'C8H16O','ethyl':'C4H10O','fluoro':'C2H5FO','chloro':'C2H5ClO'}
        identity=self.ethanol['atom_ids'][3]
        for fragment,formula in formulas.items():
            with self.subTest(fragment=fragment):
                result=core.chemical_request('model_edit',**self.request(action='attach_fragment',fragment=fragment,selected_ids=[identity]))
                self.assertEqual(formula,result['properties']['formula'])
                self.assertNotIn(identity,result['atom_ids'])
                old_ids=set(self.ethanol['atom_ids'])
                for bond in result['bonds']:
                    a,b=bond['a']-1,bond['b']-1
                    if (result['atom_ids'][a] in old_ids)!=(result['atom_ids'][b] in old_ids):
                        distance=math.dist([result['atoms'][a][k] for k in ('x','y','z')],[result['atoms'][b][k] for k in ('x','y','z')])
                        self.assertGreater(distance,1.2);self.assertLess(distance,1.9)

    def test_builtin_graft_cannot_consume_nuclide_frozen_qm_or_constrained_hydrogen(self):
        source=core.chemical_request('from_smiles',smiles='[2H]C');snapshot=copy.deepcopy(source)
        heavy=next(i for i,a in enumerate(source['atoms']) if a['element']=='C')
        ordinary=next(i for i,a in enumerate(source['atoms']) if a['element']=='H' and not source['isotope_numbers'][i])
        nuclide=next(i for i,n in enumerate(source['isotope_numbers']) if n==2)
        identity=source['atom_ids'][ordinary]
        constraint=dict(kind='B',atom_ids=[source['atom_ids'][heavy],identity],
            target=math.dist([source['atoms'][heavy][k] for k in ('x','y','z')],
                [source['atoms'][ordinary][k] for k in ('x','y','z')]))
        for selected,flags in [(source['atom_ids'][nuclide],{}),(identity,dict(frozen_ids=[identity])),
                (identity,dict(protected_ids=[identity])),(identity,dict(internal_constraints=[constraint]))]:
            with self.subTest(flags=flags,selected=selected),self.assertRaisesRegex(ValueError,'普通中性末端氢'):
                core.chemical_request('model_edit',**self.request(source,**flags),action='attach_fragment',
                    selected_ids=[selected],fragment='fluoro')
        result=core.chemical_request('model_edit',**self.request(source,frozen_ids=[source['atom_ids'][heavy]]),
            action='attach_fragment',selected_ids=[identity],fragment='fluoro')
        self.assertNotIn(identity,result['atom_ids']);self.assertIn(source['atom_ids'][nuclide],result['atom_ids'])
        self.assertEqual(snapshot,source)

    def test_invalid_valence_cannot_replace_graph(self):
        with self.assertRaises(ValueError):
            core.chemical_request('model_edit',**self.request(action='bond',order='3',selected_ids=self.ethanol['atom_ids'][:2]))

    def test_original_graph_editor_preserves_atom_identity_when_adding_hydrogen(self):
        source=self.ethanol
        atoms=[dict(element=a['element'],charge=source['formal_charges'][i],x=a['x'],y=a['y'],z=a['z'],atom_id=source['atom_ids'][i]) for i,a in enumerate(source['atoms'][:-1])]
        bonds=[b for b in source['bonds'] if max(b['a'],b['b'])<=len(atoms)]
        result=core.chemical_request('edit_graph',atoms=atoms,bonds=bonds,add_hydrogens=True)
        self.assertEqual(source['atom_ids'][:-1],result['atom_ids'][:len(atoms)])
        self.assertNotIn(source['atom_ids'][-1],result['atom_ids'])
        self.assertEqual('C2H6O',result['properties']['formula'])

    def test_unknown_and_all_frozen_constraints_are_rejected(self):
        for frozen in [['unknown'],self.ethanol['atom_ids']]:
            with self.subTest(frozen=frozen),self.assertRaises(ValueError):
                core.chemical_request('model_optimize',**self.request(frozen_ids=frozen))

    def test_full_3d_regeneration_cannot_ignore_direct_frozen_flags(self):
        identity=self.ethanol['atom_ids'][0]
        for frozen in [[identity],self.ethanol['atom_ids'],['unknown'],[identity,identity],None]:
            with self.subTest(frozen=frozen),self.assertRaisesRegex(ValueError,'冻结'):
                core.chemical_request('model_embed',**self.request(frozen_ids=frozen))

    def test_3d_regeneration_requires_an_explicit_valid_seed_and_retains_current_ids(self):
        for seed in [-1,2147483648,True,1.5,'42']:
            with self.subTest(seed=seed),self.assertRaisesRegex(ValueError,'随机种子'):
                core.chemical_request('model_embed',**self.request(seed=seed))
        for seed in [0,42]:
            with self.subTest(seed=seed):
                result=core.chemical_request('model_embed',**self.request(seed=seed))
                self.assertEqual(result['atom_ids'],self.ethanol['atom_ids'])
                self.assertEqual(result['graph_fingerprint'],self.ethanol['graph_fingerprint'])
                self.assertEqual(result['properties']['formula'],self.ethanol['properties']['formula'])
                self.assertTrue(all(math.isfinite(a[k]) for a in result['atoms'] for k in ('x','y','z')))

    def test_post_hydrogen_capacity_is_checked_before_native_embedding(self):
        code='''
import json
from unittest.mock import patch
from rdkit import Chem
from rdkit.Chem import AllChem
from czy_workbench.molecular_backend import execute
mol=Chem.MolFromSmiles('C'*200);mol.AddConformer(Chem.Conformer(200))
request=dict(operation='model_embed',molblock=Chem.MolToMolBlock(mol),atom_ids=['C'+str(i) for i in range(200)])
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('native embedding must not start')) as native:
 try:execute(request)
 except ValueError as exc:result=dict(message=str(exc),embedding_calls=native.call_count)
 else:raise AssertionError('over-capacity model was accepted')
print(json.dumps(result))
'''
        program=core.configuration()['chemical_python']
        response=subprocess.run([program,'-B','-c',code],text=True,capture_output=True,
            timeout=10,env=core.environment(program),cwd=core.ROOT)
        self.assertEqual(response.returncode,0,response.stderr)
        result=json.loads(response.stdout)
        self.assertIn('500',result['message']);self.assertEqual(result['embedding_calls'],0)

    def test_private_generation_candidate_preserves_actual_source_constraints_and_added_hydrogens(self):
        from tests.workbench.test_geometry_sites import DistanceIntervals
        records=DistanceIntervals().run_native('''
import copy,json,traceback
from rdkit import Chem
from czy_workbench.chemistry import execute as chemical
from czy_workbench.molecular_backend import _generate_3d_candidate,validate_generation_result,describe,GENERATION_POLICY_DIRECT
from czy_workbench.molecular_geometry import geometry_cleanup_source,coordinate_value
records=[]
specs=[('water','O',None),('butane+179','CCCC',179.),('butane-179','CCCC',-179.),
 ('butane180','CCCC',180.),('isotope_chiral','[13CH3][C@H](O)C(=O)O',None),
 ('collapsed_water','O',None),('collapsed_known_chiral','[13CH3][C@H](O)C(=O)O',None),('implicit_CCO',None,None),
 ('alkene_E','F/C=C/Cl',None),('alkene_Z','F/C=C'+chr(92)+'Cl',None),('legacy_no_ids','CCO',None),('undefined_tetra','FC(Cl)(Br)I',None),('undefined_double','FC=CCl',None)]
for name,smiles,torsion in specs:
 if name=='undefined_tetra':
  mol=Chem.MolFromSmiles(smiles);conf=Chem.Conformer(5)
  for i,p in enumerate([[-1.,0.,0.],[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,-1.,0.]]):conf.SetAtomPosition(i,p)
  mol.AddConformer(conf);source=describe(mol,preparation_state='drawn')
 elif name=='undefined_double':
  mol=Chem.MolFromSmiles(smiles);mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()));source=describe(mol,preparation_state='drawn')
 elif smiles is None:
  mol=Chem.MolFromSmiles('CCO');conf=Chem.Conformer(3)
  for i,p in enumerate([[0.,0.,0.],[1.5,0.,0.],[2.5,1.,0.]]):conf.SetAtomPosition(i,p)
  mol.AddConformer(conf);source=describe(mol,preparation_state='drawn')
 else:source=chemical(dict(operation='from_smiles',smiles=smiles))
 ids=source['atom_ids'];points=[[a[k] for k in ('x','y','z')] for a in source['atoms']]
 rows=([dict(kind='D',atom_ids=ids[:4],target=torsion)] if torsion is not None else
  [dict(kind='B',atom_ids=ids[:2],target=coordinate_value(points,'B',[0,1]))] if name in {'water','isotope_chiral','collapsed_known_chiral'} else [])
 if name=='water':rows.append(dict(kind='A',atom_ids=[ids[1],ids[0],ids[2]],target=coordinate_value(points,'A',[1,0,2])))
 request=dict(operation='model_embed',molblock=source['molblock'],atom_ids=ids,
  coordinates=[[0.,0.,0.]]*len(ids) if name.startswith('collapsed_') else points,
  seed=42,max_steps=500,internal_constraints=rows,coordinate_provenance=dict(kind='retained_source',optimized=False))
 if name=='implicit_CCO':request['protected_ids']=ids[:1]
 if name=='legacy_no_ids':request.pop('atom_ids')
 for policy in [None,GENERATION_POLICY_DIRECT]:
  submitted=copy.deepcopy(request)
  if policy is not None:submitted['generation_policy']=policy
  entry=dict(name=name,request=submitted,source_graph=None if name=='legacy_no_ids' else geometry_cleanup_source(source))
  try:
   entry['candidate']=_generate_3d_candidate(submitted)
   entry['validation']=validate_generation_result(entry['candidate'],submitted,entry['source_graph'])
  except Exception as exc:entry.update(error=str(exc),traceback=traceback.format_exc())
  records.append(entry)
print(json.dumps(records,allow_nan=False))
''',None)
        self.generation_native_records=records
        self.assertEqual(len(records),26)
        for record in records:
            with self.subTest(name=record['name'],policy=record['request'].get('generation_policy')):
                self.assertNotIn('error',record,record)
                result=record['candidate'];proof=record['validation'];source=record['request']
                self.assertTrue(proof['complete'],record)
                self.assertTrue(proof['constraints_satisfied']);self.assertTrue(proof['source_stereochemistry_preserved'])
                self.assertFalse(proof['physical_potential']);self.assertFalse(proof['optimized'])
                original_ids=source.get('atom_ids',proof['source_atom_ids'])
                self.assertEqual(result['atom_ids'][:len(original_ids)],original_ids)
                self.assertEqual(result['coordinate_provenance']['source_molecule']['coordinates'],source['coordinates'])
                self.assertEqual(result['coordinate_provenance']['embedding_invocations'],1)
                self.assertEqual(result['coordinate_provenance']['geometry_source'],source['coordinate_provenance'])
                direct='generation_policy' in source
                self.assertEqual(result['coordinate_provenance']['schema_version'],2 if direct else 1)
                self.assertIs(result['coordinate_provenance']['embedding_parameters']['useRandomCoords'],direct)
                if 'chiral' in record['name']:
                    self.assertFalse(proof['refinement_review']['cleanup_complete'])
                    self.assertEqual(len(proof['refinement_review']['explicit_distance_prior_conflicts']),1)
                    self.assertIn(13,result['isotope_numbers'])
                if record['name']=='implicit_CCO':
                    self.assertEqual(len(proof['added_hydrogen_atom_ids']),6)
                    self.assertEqual(result['properties']['formula'],'C2H6O')
                    self.assertEqual(len(proof['added_qm_hydrogen_atom_ids']),3)
                    self.assertTrue(all(parent in original_ids for parent in proof['added_hydrogen_parent_ids'].values()))
                if record['name']=='undefined_tetra':
                    self.assertEqual(len(proof['newly_defined_stereocenter_atom_ids']),1)
                    self.assertFalse(proof['source_stereochemistry']['centers'])
                if record['name']=='undefined_double':
                    self.assertEqual(proof['newly_defined_double_bond_atom_ids'],[])
                    self.assertEqual(len(proof['unassigned_stereochemistry']),1)
                    self.assertEqual(proof['unassigned_stereochemistry'][0]['kind'],'double')
                    self.assertEqual(proof['unassigned_stereochemistry'][0]['specified'],'Unknown')
                    self.assertEqual(proof['unassigned_stereochemistry'][0]['atom_ids'],original_ids[1:3])
                    self.assertEqual(result['double_bond_stereo'],[])
                    self.assertFalse(proof['source_stereochemistry']['double_bonds'])

    def test_generation_diagnostics_do_not_adopt_native_reference_or_collision_failures(self):
        from tests.workbench.test_geometry_sites import DistanceIntervals
        records=DistanceIntervals().run_native('''
import copy,json
from rdkit import Chem
from czy_workbench.chemistry import execute as chemical
from czy_workbench.molecular_backend import _generate_3d_candidate,validate_generation_result,describe,GENERATION_POLICY_DIRECT
from czy_workbench.molecular_geometry import geometry_cleanup_source,coordinate_value
records=[]
for name,smiles in [('unrelated_prior','O'),('native1','CCCC'),('dependent_rows','O'),('fragment_overlap','[He].[He]')]:
 if name=='fragment_overlap':
  mol=Chem.MolFromSmiles(smiles);conf=Chem.Conformer(2);conf.SetAtomPosition(0,[0.,0.,0.]);conf.SetAtomPosition(1,[5.,0.,0.]);mol.AddConformer(conf);source=describe(mol)
 else:source=chemical(dict(operation='from_smiles',smiles=smiles))
 ids=source['atom_ids'];points=[[a[k] for k in ('x','y','z')] for a in source['atoms']]
 if name=='unrelated_prior':rows=[dict(kind='A',atom_ids=[ids[1],ids[0],ids[2]],target=90.)]
 elif name=='native1':rows=[dict(kind='D',atom_ids=ids[:4],target=179.)]
 elif name=='dependent_rows':
  rows=[dict(kind='B',atom_ids=[ids[i],ids[j]],target=coordinate_value(points,'B',[i,j])) for i,j in [(0,1),(0,2),(1,2)]]
  rows.append(dict(kind='A',atom_ids=[ids[1],ids[0],ids[2]],target=coordinate_value(points,'A',[1,0,2])))
 else:rows=[]
 request=dict(operation='model_embed',molblock=source['molblock'],atom_ids=ids,coordinates=points,seed=42,max_steps=1 if name=='native1' else 500,internal_constraints=rows)
 for policy in [None,GENERATION_POLICY_DIRECT]:
  submitted=copy.deepcopy(request)
  if policy is not None:submitted['generation_policy']=policy
  result=_generate_3d_candidate(submitted);proof=validate_generation_result(result,submitted,geometry_cleanup_source(source))
  records.append(dict(name=name,request=submitted,candidate=result,validation=proof))
print(json.dumps(records,allow_nan=False))
''',None)
        self.generation_failure_records=records
        self.assertEqual(len(records),8)
        for record in records:
            with self.subTest(name=record['name'],policy=record['request'].get('generation_policy')):
                self.assertFalse(record['validation']['complete'],record)
                if record['name']=='unrelated_prior':self.assertGreater(record['validation']['refinement_review']['unresolved_pair_violation_count'],0)
                if record['name']=='native1':self.assertEqual(record['candidate']['geometry_cleanup']['native_result']['iterations'],1)
                if record['name']=='dependent_rows':self.assertIsNotNone(record['validation']['refinement_error'])
                if record['name']=='fragment_overlap':self.assertLess(record['validation']['minimum_pair_distance_angstrom'],.15)

    def test_generation_policy_versions_pin_initialization_and_reject_mismatches(self):
        from tests.workbench.test_geometry_sites import DistanceIntervals
        result=DistanceIntervals().run_native('''
import copy,json
from unittest.mock import patch
from rdkit.Chem import AllChem
from czy_workbench.chemistry import execute as chemical
from czy_workbench.molecular_backend import execute,validate_generation_result,GENERATION_POLICY_DIRECT,GENERATION_POLICY_METRIC
from czy_workbench.molecular_geometry import geometry_cleanup_source,coordinate_value
source=chemical(dict(operation='from_smiles',smiles='O'));ids=source['atom_ids'];points=[[a[k] for k in ('x','y','z')] for a in source['atoms']]
request=dict(operation='model_embed',molblock=source['molblock'],atom_ids=ids,coordinates=points,seed=42,max_steps=500,
 internal_constraints=[dict(kind='B',atom_ids=ids[:2],target=coordinate_value(points,'B',[0,1]))])
snapshot=geometry_cleanup_source(source);legacy=execute(request)
direct_request=dict(request,generation_policy=GENERATION_POLICY_DIRECT);direct=execute(direct_request)
assert legacy['coordinate_provenance']['schema_version']==1 and 'generation_policy' not in legacy['coordinate_provenance']
assert legacy['coordinate_provenance']['embedding_parameters']['useRandomCoords'] is False
assert direct['coordinate_provenance']['schema_version']==2 and direct['coordinate_provenance']['generation_policy']==GENERATION_POLICY_DIRECT
assert direct['coordinate_provenance']['embedding_parameters']['useRandomCoords'] is True
assert validate_generation_result(legacy,request,snapshot)['complete']
assert validate_generation_result(legacy,dict(request,generation_policy=GENERATION_POLICY_METRIC),snapshot)['complete']
assert validate_generation_result(direct,direct_request,snapshot)['complete']
rejected=[]
for name,candidate,submitted in [('new_result_old_request',direct,request),('old_result_new_request',legacy,direct_request)]:
 try:validate_generation_result(candidate,submitted,snapshot)
 except ValueError:rejected.append(name)
 else:raise AssertionError(name+' was accepted')
for name,change in [('missing_policy',lambda r:r['coordinate_provenance'].pop('generation_policy')),
 ('false_policy',lambda r:r['coordinate_provenance'].update(generation_policy=GENERATION_POLICY_METRIC)),
 ('schema_type',lambda r:r['coordinate_provenance'].update(schema_version=True)),
 ('false_native_initialization',lambda r:r['coordinate_provenance']['embedding_parameters'].update(useRandomCoords=False))]:
 candidate=copy.deepcopy(direct);change(candidate)
 try:validate_generation_result(candidate,direct_request,snapshot)
 except ValueError:rejected.append(name)
 else:raise AssertionError(name+' was accepted')
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('invalid policy must not execute')) as native:
 for policy in [None,True,{},'unregistered']:
  try:execute(dict(request,generation_policy=policy))
  except ValueError:pass
  else:raise AssertionError('invalid policy was accepted')
 assert native.call_count==0
print(json.dumps(dict(rejected=rejected,invalid_policies=4,invalid_policy_native_calls=native.call_count,legacy_complete=True,direct_complete=True)))
''',None)
        self.assertEqual(len(result['rejected']),6)
        self.assertEqual(result['invalid_policy_native_calls'],0)
        self.assertTrue(result['legacy_complete'] and result['direct_complete'])

    def test_joint_generation_separates_components_without_hiding_constraint_conflicts(self):
        from tests.workbench.test_geometry_sites import DistanceIntervals
        records=DistanceIntervals().run_native('''
import copy,json,math
from unittest.mock import patch
from rdkit import Chem
from rdkit.Chem import AllChem,rdDistGeom
from czy_workbench.molecular_backend import execute,describe,validate_generation_result,GENERATION_POLICY_JOINT
from czy_workbench.molecular_geometry import geometry_cleanup_source
records=[]
specs=[('separated_He','[He].[He]',5.,None),('coincident_He','[He].[He]',0.,None),
       ('salt','[Na+].[Cl-]',0.,None),('water_dimer','O.O',0.,None),
       ('cross_fragment_B','O.O',3.,3.),('invalid_overlap_target','[He].[He]',0.,.1),
       ('three_fragments','[He].[Ne].[Ar]',0.,None)]
for name,smiles,separation,target in specs:
    mol=Chem.MolFromSmiles(smiles);conformer=Chem.Conformer(mol.GetNumAtoms())
    for index,atom in enumerate(mol.GetAtoms()):
        atom.SetProp('_MolCpmpassId','fragment-'+str(index))
        conformer.SetAtomPosition(index,[index*separation,0.,0.])
    mol.AddConformer(conformer);source=describe(mol)
    # Use the same file representation as the native model_info owner. A raw
    # SMILES molecule can carry flags that MOL does not encode (Cl- NoImplicit).
    source=execute(dict(operation='model_info',molblock=source['molblock'],atom_ids=source['atom_ids'],
        coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']]))
    ids=source['atom_ids']
    rows=[] if target is None else [dict(kind='B',atom_ids=ids[:2],target=target)]
    request=dict(operation='model_embed',molblock=source['molblock'],atom_ids=ids,
        coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],
        seed=42,max_steps=500,internal_constraints=rows,
        protected_ids=ids[:1] if name=='water_dimer' else [],generation_policy=GENERATION_POLICY_JOINT)
    snapshot=copy.deepcopy(request);original=AllChem.EmbedMolecule;calls=[]
    def native(molecule,params):
        calls.append((params.useRandomCoords,params.embedFragmentsSeparately,params.randomSeed,params.maxIterations))
        return original(molecule,params)
    with patch.object(AllChem,'EmbedMolecule',side_effect=native):
        if name=='invalid_overlap_target':
            try:execute(request)
            except ValueError as error:assert '0.2' in str(error)
            else:raise AssertionError('An out-of-range distance target was accepted')
            assert calls==[] and request==snapshot
            records.append(dict(name=name,complete=False,native_calls=0,rejected=[]))
            continue
        result=execute(request)
    assert calls==[(True,False,42,0)] and request==snapshot
    proof=validate_generation_result(result,request,geometry_cleanup_source(source))
    assert proof['complete']
    assert proof['source_stereochemistry_preserved'] and result['atom_ids'][:len(ids)]==ids
    assert result['coordinate_provenance']['schema_version']==3
    assert result['coordinate_provenance']['embedding_parameters']['embedFragmentsSeparately'] is False
    assert result['coordinate_provenance']['source_molecule']['coordinates']==request['coordinates']
    candidate=Chem.MolFromMolBlock(result['molblock'],removeHs=False)
    positions=[[a[k] for k in ('x','y','z')] for a in result['atoms']]
    parts=Chem.GetMolFrags(candidate)
    bounds=rdDistGeom.GetMoleculeBoundsMatrix(candidate,set15bounds=True,scaleVDW=False,
        doTriangleSmoothing=True,useMacrocycle14config=False,forceTransAmides=False)
    conflicts=[]
    for part_index,part in enumerate(parts):
        for other in parts[part_index+1:]:
            for left in part:
                for right in other:
                    i,j=sorted((left,right));distance=math.dist(positions[i],positions[j])
                    lower,upper=float(bounds[j,i]),float(bounds[i,j])
                    violation=max(0.,lower-distance)/lower+max(0.,distance-upper)/upper
                    if violation>1e-5:
                        pair={result['atom_ids'][i],result['atom_ids'][j]}
                        exact=[row for row in rows if set(row['atom_ids'])==pair
                               and abs(distance-row['target'])<=1e-5
                               and not lower<=row['target']<=upper]
                        assert len(exact)==1,(name,pair,distance,lower,upper)
                        conflicts.append(sorted(pair))
    if name=='cross_fragment_B':
        assert proof['constraints_satisfied'] and len(conflicts)==1
        assert proof['refinement_review']['eligible'] and not proof['refinement_review']['cleanup_complete']
        assert result['geometry_cleanup']['status']=='partial_targets'
    if name=='water_dimer':assert len(proof['added_qm_hydrogen_atom_ids'])==2
    rejected=[]
    for field,value in [('schema_version',2),('generation_policy','etkdgv3-direct-coordinates-v1')]:
        changed=copy.deepcopy(result);changed['coordinate_provenance'][field]=value
        try:validate_generation_result(changed,request,geometry_cleanup_source(source))
        except ValueError:rejected.append(field)
        else:raise AssertionError('Joint generation accepted changed '+field)
    changed=copy.deepcopy(result);changed['coordinate_provenance']['embedding_parameters']['embedFragmentsSeparately']=True
    try:validate_generation_result(changed,request,geometry_cleanup_source(source))
    except ValueError:rejected.append('fragment_parameter')
    else:raise AssertionError('Joint generation accepted an undeclared native fragment path')
    records.append(dict(name=name,complete=proof['complete'],fragments=len(parts),native_calls=len(calls),
                        conflicts=conflicts,rejected=rejected))
print(json.dumps(records,allow_nan=False))
''',None)
        self.assertEqual(len(records),7)
        self.joint_native_records=records
        for record in records:
            with self.subTest(name=record['name']):
                refused=record['name']=='invalid_overlap_target'
                self.assertEqual(record['complete'],not refused)
                self.assertEqual(record['native_calls'],0 if refused else 1)
                self.assertEqual(len(record['rejected']),0 if refused else 3)

    def test_generation_reader_rejects_source_phase_atomic_and_file_tampering(self):
        from tests.workbench.test_geometry_sites import DistanceIntervals
        record=DistanceIntervals().run_native('''
import copy,json,sys,tempfile
from pathlib import Path
from unittest.mock import patch
from rdkit import Chem
from czy_workbench import core
from czy_workbench.molecular_backend import execute,_generate_3d_candidate,validate_generation_result,describe,read_generation_result
from czy_workbench.molecular_geometry import geometry_cleanup_source
mol=Chem.MolFromSmiles('[13CH3]CO');conf=Chem.Conformer(3)
for i,p in enumerate([[0.,0.,0.],[1.53,0.,0.],[2.5,1.,0.]]):conf.SetAtomPosition(i,p)
mol.AddConformer(conf);source=describe(mol)
source=execute(dict(operation='model_info',molblock=source['molblock'],atom_ids=source['atom_ids'],coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']]))
request=dict(operation='model_embed',molblock=source['molblock'],atom_ids=source['atom_ids'],coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],seed=42,max_steps=500,
 internal_constraints=[dict(kind='B',atom_ids=source['atom_ids'][:2],target=1.53)],coordinate_provenance=dict(kind='known_source',optimized=False))
snapshot=geometry_cleanup_source(source);result=_generate_3d_candidate(request)
assert validate_generation_result(result,request,snapshot)['complete']
def source_coordinate(r):r['coordinate_provenance']['source_molecule']['coordinates'][0][0]+=1e-12
def isotope(r):r['isotope_numbers'][0]=12
def charge(r):r['formal_charges'][0]=1
def radical(r):r['atom_properties'][0]['radical_electrons']=1
def atom(r):r['atoms'][-1]['element']='F'
def mass(r):r['atomic_masses_amu'][0]+=1.
def rename(r):r['atom_ids'][0]='replacement'
def reference(r):r['coordinate_provenance']['embedding_reference']['isotope_numbers'][0]=12
def prior(r):r['coordinate_provenance']['geometry_source']['optimized']=True
def target(r):r['coordinate_provenance']['refinement_provenance']['geometry_targets']['pairs_sha256']='0'*64
mutations=[('source_coordinate',source_coordinate),('isotope',isotope),('charge',charge),('radical',radical),('new_H_identity',atom),('mass',mass),('old_atom_ID',rename),('reference_graph',reference),('prior_source',prior),('target_digest',target),
 ('native_calls',lambda r:r['coordinate_provenance'].update(embedding_invocations=2)),
 ('native_status_type',lambda r:r['coordinate_provenance'].update(embedding_status=True)),
 ('native_parameters',lambda r:r['coordinate_provenance']['embedding_parameters'].update(randomSeed=43)),
 ('native_parameter_type',lambda r:r['coordinate_provenance']['embedding_parameters'].update(numThreads=True)),
 ('native_failure_count_type',lambda r:r['coordinate_provenance'].update(native_failure_counts=[True]*15)),
 ('fabricated_native_attempt_count',lambda r:r['coordinate_provenance'].update(native_attempt_count=1)),
 ('native_source_digest',lambda r:r['coordinate_provenance'].update(source_molblock_sha256='0'*64)),
 ('completion_flag',lambda r:r['geometry_generation'].update(complete=False)),
 ('collision_tolerance',lambda r:r['geometry_generation'].update(minimum_pair_tolerance_angstrom=.01)),
 ('fake_energy',lambda r:r.update(optimization={})),
 ('false_cleanup_completion',lambda r:r['geometry_cleanup'].update(complete=True)),
 ('hidden_refinement',lambda r:r['coordinate_provenance'].update(refinement_error='bypass'))]
rejected=[]
for name,change in mutations:
 candidate=copy.deepcopy(result);change(candidate)
 try:validate_generation_result(candidate,request,snapshot)
 except ValueError as exc:rejected.append(dict(name=name,error=str(exc)))
 else:raise AssertionError('tampering was accepted: '+name)
with tempfile.TemporaryDirectory() as temporary:
 run=core.new_run(temporary,'molecular_embed',sys.executable,[],generated={'molecule_request.json':json.dumps(request)})
 run['expected_outputs']=[dict(path='molecule_result.json',format='json')]
 target=Path(run['directory'])/'molecule_result.json';target.write_text(json.dumps(result,allow_nan=False))
 finished=core.finish_record(run,0,False);data=target.read_bytes()
 parsed,proof=read_generation_result(target,finished,request,snapshot)
 assert parsed==result and proof['complete']
 via=execute(dict(operation='model_generation_validate',result_path=str(target),record=finished,submitted_request=request,source_graph=snapshot))
 assert via['validation']['result_sha256']==proof['result_sha256']
 target.write_bytes(data+b' ')
 try:read_generation_result(target,finished,request,snapshot)
 except ValueError as exc:assert '变化' in str(exc)
 else:raise AssertionError('changed file was accepted')
 target.write_bytes(data);original_read=Path.read_bytes;reads=[]
 def modified_after_read(path):
  value=original_read(path)
  if path==target:reads.append(path);target.write_text('{"changed":true}')
  return value
 with patch.object(Path,'read_bytes',modified_after_read):
  parsed,last=read_generation_result(target,finished,request,snapshot)
 assert parsed==result and last['result_sha256']==proof['result_sha256'] and len(reads)==1
print(json.dumps(dict(rejected=rejected,pinned_snapshot=proof['result_sha256'],single_snapshot_reads=len(reads)),allow_nan=False))
''',None)
        self.assertEqual(len(record['rejected']),22)
        self.assertEqual(record['single_snapshot_reads'],1)


    def test_selected_forcefield_optimization_keeps_temporary_and_permanent_freezes_separate(self):
        original=copy.deepcopy(self.ethanol)
        request=self.request(frozen_ids=[self.ethanol['atom_ids'][0]],
            movable_atom_ids=[self.ethanol['atom_ids'][-1]],max_steps=1000)
        request['coordinates'][1][0]+=.12
        request['coordinates'][-1][1]+=.2
        for method in ['MMFF94','MMFF94s','UFF']:
            with self.subTest(method=method):
                result=core.chemical_request('model_optimize',**request,method=method)
                scope=validate_optimization_scope_result(result,request)
                self.assertTrue(result['optimization']['converged'])
                self.assertEqual(request['frozen_ids'],result['frozen_atom_ids'])
                self.assertEqual(request['movable_atom_ids'],scope['movable_atom_ids'])
                self.assertEqual(self.ethanol['atom_ids'][1:-1],scope['temporarily_fixed_atom_ids'])
                self.assertLess(result['optimization']['energy_after'],result['optimization']['energy_before'])
                self.assertNotEqual(request['coordinates'][-1],[result['atoms'][-1][k] for k in ('x','y','z')])
                self.assertEqual(self.ethanol['graph_fingerprint'],result['graph_fingerprint'])
        self.assertEqual(original,self.ethanol)

    def test_invalid_selected_optimization_scopes_and_frozen_only_selection_are_refused(self):
        identity=self.ethanol['atom_ids'][-1]
        for movable in [[],[identity,identity],['unknown'],identity,True,[True],None]:
            if movable is None:
                options=dict(movable_atom_ids=[identity],frozen_ids=[identity])
            else:options=dict(movable_atom_ids=movable)
            with self.subTest(movable=movable),self.assertRaises(ValueError):
                core.chemical_request('model_optimize',**self.request(**options))

    def test_selected_optimization_applies_cross_boundary_constraints_without_persistent_freezing(self):
        source=core.chemical_request('from_smiles',smiles='O')
        ids=source['atom_ids'];request=self.request(source,frozen_ids=[ids[0]],
            movable_atom_ids=[ids[2]],max_steps=500,method='MMFF94',
            internal_constraints=[dict(kind='B',atom_ids=[ids[0],ids[2]],target=.97)])
        request['coordinates'][2][0]+=.12
        result=core.chemical_request('model_optimize',**request)
        validate_optimization_scope_result(result,request)
        self.assertTrue(result['optimization']['converged'])
        self.assertFalse(result['optimization']['penalty_energy_used'])
        self.assertEqual([ids[0]],result['frozen_atom_ids'])
        self.assertEqual([ids[1]],result['optimization']['optimization_scope']['temporarily_fixed_atom_ids'])
        final=[[atom[k] for k in ('x','y','z')] for atom in result['atoms']]
        self.assertLessEqual(abs(math.dist(final[0],final[2])-.97),1e-5)
        request['internal_constraints']=[dict(kind='B',atom_ids=[ids[0],ids[1]],target=.5)]
        with self.assertRaisesRegex(ValueError,'全部已冻结'):
            core.chemical_request('model_optimize',**request)

    def test_selected_optimization_reader_refuses_drift_and_scope_or_freeze_tampering(self):
        request=self.request(frozen_ids=[self.ethanol['atom_ids'][0]],
            movable_atom_ids=[self.ethanol['atom_ids'][-1]],max_steps=500)
        result=core.chemical_request('model_optimize',**request)
        validate_optimization_scope_result(result,request)
        for change in [lambda r:r['atoms'][1].__setitem__('x',r['atoms'][1]['x']+1e-12),
                       lambda r:r.update(frozen_atom_ids=[]),
                       lambda r:r['optimization'].update(frozen_atom_ids=[]),
                       lambda r:r['optimization'].pop('optimization_scope'),
                       lambda r:r['optimization'].update(interaction_scope='selected_fragment'),
                       lambda r:r['optimization']['optimization_scope'].update(movable_atom_ids=r['atom_ids']),
                       lambda r:r['coordinate_provenance'].update(optimization_scope={}),
                       lambda r:r['coordinate_provenance']['source_coordinates_angstrom'][1].__setitem__(0,0.),
                       lambda r:r['atom_ids'].reverse(),
                       lambda r:r['atoms'][-1].__setitem__('x',float('nan'))]:
            altered=copy.deepcopy(result);change(altered)
            with self.subTest(change=change),self.assertRaises(ValueError):
                validate_optimization_scope_result(altered,request)

    def test_selected_forcefield_energy_and_gradient_match_independent_full_molecule(self):
        request=self.request(frozen_ids=[self.ethanol['atom_ids'][0]],
            movable_atom_ids=[self.ethanol['atom_ids'][-1]],max_steps=1000,method='MMFF94')
        request['coordinates'][-1][1]+=.2
        result=core.chemical_request('model_optimize',**request)
        script='''import json,sys
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
d=json.load(sys.stdin);r=d['result'];q=d['request']
mol=Chem.MolFromMolBlock(r['molblock'],removeHs=False)
for i,a in enumerate(r['atoms']):mol.GetConformer().SetAtomPosition(i,[a[k] for k in ('x','y','z')])
p=AllChem.MMFFGetMoleculeProperties(mol,mmffVariant='MMFF94')
ff=AllChem.MMFFGetMoleculeForceField(mol,p,ignoreInterfragInteractions=False);ff.Initialize()
xyz=np.array([[a[k] for k in ('x','y','z')] for a in r['atoms']]).ravel()
g=np.asarray(ff.CalcGrad(tuple(xyz)));i=len(xyz)-3;fd=[]
for j in range(i,i+3):
 plus,minus=xyz.copy(),xyz.copy();plus[j]+=1e-5;minus[j]-=1e-5
 fd.append((ff.CalcEnergy(tuple(plus))-ff.CalcEnergy(tuple(minus)))/2e-5)
print(json.dumps(dict(before=ff.CalcEnergy(tuple(v for row in q['coordinates'] for v in row)),after=ff.CalcEnergy(tuple(xyz)),gradient_error=float(np.max(abs(g[i:]-fd))),movable_max=float(np.max(abs(g[i:]))))))
'''
        checked=subprocess.run([core.configuration()['chemical_python'],'-B','-c',script],
            input=json.dumps(dict(result=result,request=request)),text=True,capture_output=True,check=True,
            env=core.environment(core.configuration()['chemical_python']),timeout=30)
        reference=json.loads(checked.stdout)
        self.assertLess(abs(reference['before']-result['optimization']['energy_before']),1e-8)
        self.assertLess(abs(reference['after']-result['optimization']['energy_after']),1e-8)
        self.assertLess(reference['gradient_error'],1e-5)
        self.assertLess(abs(reference['movable_max']-result['optimization']['max_gradient_component']),1e-8)

    def test_selected_optimization_retains_interfragment_environment_forces(self):
        source=core.chemical_request('from_smiles',smiles='C.C')
        coords=[[a[k] for k in ('x','y','z')] for a in source['atoms']]
        groups=[]
        for center in [0,1]:
            neighbors=[b['b']-1 if b['a']-1==center else b['a']-1
                for b in source['bonds'] if center in [b['a']-1,b['b']-1]]
            groups.append([center,*neighbors])
        for group,shift in zip(groups,[0.,3.1]):
            origin=list(coords[group[0]])
            for i in group:coords[i]=[coords[i][j]-origin[j]+(shift if j==0 else 0.) for j in range(3)]
        selected=max(groups[0][1:],key=lambda i:coords[i][0])
        request=self.request(source,frozen_ids=[source['atom_ids'][0]],
            movable_atom_ids=[source['atom_ids'][selected]],method='MMFF94',max_steps=1000)
        request['coordinates']=coords
        result=core.chemical_request('model_optimize',**request)
        self.assertTrue(result['optimization']['converged'])
        validate_optimization_scope_result(result,request)
        script='''import json,sys
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
d=json.load(sys.stdin);q=d['request'];selected=d['selected'];records=[]
for ignore in [False,True]:
 mol=Chem.MolFromMolBlock(q['molblock'],removeHs=False)
 for i,p in enumerate(q['coordinates']):mol.GetConformer().SetAtomPosition(i,p)
 props=AllChem.MMFFGetMoleculeProperties(mol,mmffVariant='MMFF94')
 ff=AllChem.MMFFGetMoleculeForceField(mol,props,ignoreInterfragInteractions=ignore)
 for i in range(mol.GetNumAtoms()):
  if i!=selected:ff.AddFixedPoint(i)
 ff.Initialize();status=ff.Minimize(maxIts=1000,forceTol=1e-4,energyTol=1e-6)
 records.append(dict(ignore_interfragment=ignore,status=status,energy=ff.CalcEnergy(),position=list(mol.GetConformer().GetAtomPosition(selected))))
print(json.dumps(records))
'''
        checked=subprocess.run([core.configuration()['chemical_python'],'-B','-c',script],
            input=json.dumps(dict(request=request,selected=selected)),text=True,capture_output=True,check=True,
            env=core.environment(core.configuration()['chemical_python']),timeout=30)
        reference=json.loads(checked.stdout);full,omitted=reference
        self.assertEqual([0,0],[r['status'] for r in reference])
        self.assertGreater(math.dist(full['position'],omitted['position']),1e-3)
        self.assertLess(math.dist(full['position'],[result['atoms'][selected][k] for k in ('x','y','z')]),1e-4)
        self.assertLess(abs(full['energy']-result['optimization']['energy_after']),1e-6)

    def test_public_forcefield_structure_converges_without_retyping_canonical_graph(self):
        # RDKit Issue62 record13: UFF formerly exhausted50-step restarts,
        # while MMFF typing modified the canonical aromatic representation.
        fixture=Path(__file__).with_name('fixtures')/'uff-issue62-record13.mol'
        source=core.chemical_request('load',path=str(fixture))
        for method in ['UFF','MMFF94','MMFF94s']:
            with self.subTest(method=method):
                request=self.request(source,method=method,max_steps=1000,
                    frozen_ids=source['atom_ids'][:1],
                    no_implicit_hydrogens=[a['no_implicit'] for a in source['atom_properties']])
                result=core.chemical_request('model_optimize',**request)
                scope=validate_optimization_scope_result(result,request)
                self.assertTrue(result['optimization']['converged'])
                self.assertEqual(0,result['optimization_returncode'])
                self.assertEqual(source['atom_ids'][:1],scope['permanent_frozen_atom_ids'])
                self.assertEqual(request['coordinates'][0],[result['atoms'][0][k] for k in ('x','y','z')])
                for key in ['atom_ids','graph_fingerprint','bonds','atom_properties','formal_charges','isotope_numbers']:
                    self.assertEqual(source[key],result[key])
                self.assertEqual(method,result['optimization']['method'])
                self.assertLess(result['optimization']['energy_after'],result['optimization']['energy_before'])

    def test_public_conformer_frames_preserve_canonical_graph_at_success_and_iteration_limit(self):
        fixture=Path(__file__).with_name('fixtures')/'uff-issue62-record13.mol'
        source=core.chemical_request('load',path=str(fixture))
        original=copy.deepcopy(source)
        for method in ['UFF','MMFF94','MMFF94s']:
            for steps in [1,1000]:
                with self.subTest(method=method,max_steps=steps):
                    request=self.request(source,method=method,max_steps=steps,count=3,seed=20261104,
                        no_implicit_hydrogens=[a['no_implicit'] for a in source['atom_properties']])
                    snapshot=copy.deepcopy(request)
                    result=core.chemical_request('model_conformers',**request)
                    self.assertTrue(result['frames'])
                    for frame in result['frames']:
                        candidate=frame['result']
                        for key in ['atom_ids','graph_fingerprint','bonds','atom_properties','formal_charges','isotope_numbers']:
                            self.assertEqual(source[key],candidate[key])
                        self.assertEqual(method,frame['method'])
                        self.assertEqual('kcal/mol',frame['unit'])
                        self.assertEqual(steps==1000,frame['converged'])
                        self.assertEqual(0 if steps==1000 else 1,candidate['optimization_returncode'])
                        if steps==1:
                            self.assertIsNone(frame['relative_energy'])
                            self.assertFalse(frame['comparison_eligible'])
                    self.assertEqual(snapshot,request)
        self.assertEqual(original,source)


    def test_public_mmff_iteration_limit_retains_original_aromatic_representation(self):
        fixture=Path(__file__).with_name('fixtures')/'uff-issue62-record13.mol'
        source=core.chemical_request('load',path=str(fixture))
        original=copy.deepcopy(source)
        for method in ['MMFF94','MMFF94s']:
            with self.subTest(method=method):
                request=self.request(source,method=method,max_steps=1,
                    frozen_ids=source['atom_ids'][:1],
                    no_implicit_hydrogens=[a['no_implicit'] for a in source['atom_properties']])
                result=core.chemical_request('model_optimize',**request)
                validate_optimization_scope_result(result,request)
                self.assertEqual(1,result['optimization_returncode'])
                self.assertFalse(result['optimization']['converged'])
                self.assertEqual('iteration_limit',result['preparation_state'])
                self.assertFalse(result['coordinate_provenance']['optimized'])
                for key in ['atom_ids','graph_fingerprint','bonds','atom_properties','formal_charges','isotope_numbers']:
                    self.assertEqual(source[key],result[key])
                self.assertNotEqual(request['coordinates'],[[a[k] for k in ('x','y','z')] for a in result['atoms']])
        self.assertEqual(original,source)

    def test_nonconvergence_is_retained_as_nonconvergence(self):
        result=core.chemical_request('model_optimize',**self.request(max_steps=1,method='MMFF94'))
        self.assertFalse(result['optimization']['converged'])
        self.assertEqual(result['preparation_state'],'iteration_limit')

    def test_stereochemistry_and_explicit_method_are_preserved(self):
        source=core.chemical_request('from_smiles',smiles='C[C@H](O)C(=O)O')
        result=core.chemical_request('model_optimize',**self.request(source,max_steps=1000,method='MMFF94s'))
        self.assertEqual(source['stereocenters'],result['stereocenters'])
        self.assertEqual('MMFF94s',result['optimization']['method'])
        self.assertTrue(result['optimization']['stereochemistry_preserved'])

    def test_electronic_state_and_index_projection(self):
        atoms=self.ethanol['atoms']
        settings=dict(charge=0,multiplicity=1,task='opt',threads=2)
        orca=build_input(atoms,dict(settings,engine='orca'),[0,2])
        gaussian=build_input(atoms,dict(settings,engine='gaussian'),[0,2])
        cp2k=build_input(atoms,dict(settings,engine='cp2k'),[0,2])
        self.assertIn('{ C 0 C }',orca['text']);self.assertIn('{ C 2 C }',orca['text'])
        self.assertEqual(2,len([line for line in gaussian['text'].splitlines() if ' -1 ' in line]))
        self.assertIn('LIST 1 3',cp2k['text'])
        self.assertEqual(1,len(set(cp2k['metadata']['cell_angstrom'])))
        for engine in ['cp2k','gaussian','orca']:
            with self.subTest(engine=engine),self.assertRaises(ValueError):
                build_input(atoms,dict(settings,engine=engine,multiplicity=2))
        with self.assertRaises(ValueError):build_input(atoms,dict(settings,engine='orca',task='freq'),[0])

    def test_cp2k_inverse_translation_and_identity_failure(self):
        atoms=self.ethanol['atoms'];bundle=build_input(atoms,dict(charge=0,multiplicity=1,engine='cp2k',task='opt'),[0])
        shift=bundle['metadata']['coordinate_translation_angstrom']
        with tempfile.TemporaryDirectory() as temporary:
            path=Path(temporary)/'molecule.xyz'
            text=str(len(atoms))+'\nvalid fixture\n'+'\n'.join(a['element']+' '+' '.join(str(a[k]+shift[j]) for j,k in enumerate(('x','y','z'))) for a in atoms)+'\n'
            path.write_text(text)
            result=cp2k_coordinates(path,bundle['metadata'],atoms)
            self.assertLess(max(abs(a[k]-b[k]) for a,b in zip(result['atoms'],atoms) for k in ('x','y','z')),1e-12)
            path.write_text(text.replace('C ','N ',1))
            with self.assertRaises(ValueError):cp2k_coordinates(path,bundle['metadata'],atoms)
            path.write_text('\n'.join(text.splitlines()[:-1])+'\n')
            with self.assertRaises(ValueError):cp2k_coordinates(path,bundle['metadata'],atoms)

    def test_orca_output_units_and_failure(self):
        with tempfile.TemporaryDirectory() as temporary:
            path=Path(temporary)/'orca.out'
            text='O   R   C   A\nFINAL SINGLE POINT ENERGY -75.12345\nTHE OPTIMIZATION HAS CONVERGED\nCARTESIAN COORDINATES (ANGSTROEM)\n--------------------------\nO 0.0 0.0 0.0\nH 0.0 0.0 0.96\nH 0.93 0.0 -0.24\n\n 0: -25.12 cm**-1\nORCA TERMINATED NORMALLY\n'
            path.write_text(text);result=read_quantum_output(path)
            self.assertTrue(result['normal']);self.assertEqual(-25.12,result['frequencies'][0]);self.assertEqual(3,len(result['atoms']))
            path.write_text(text.replace('ORCA TERMINATED NORMALLY','ORCA finished by error termination'))
            self.assertFalse(read_quantum_output(path)['normal'])




class ConformerResultIntegrity(unittest.TestCase):
    """Fixed native payloads exercise metadata readers without repeating optimizers."""

    def test_existing_large_staged_request_has_no_new_input_read_cap(self):
        from czy_workbench.molecular_backend import read_conformer_result
        fixture=Path(__file__).with_name('fixtures')/'conformer-record13-mmff94.json'
        frozen=json.loads(fixture.read_text())
        request=copy.deepcopy(frozen['request'])
        request['unused_input_padding']=' '*(32*1024*1024+1)
        with tempfile.TemporaryDirectory() as temporary:
            run=core.new_run(temporary,'molecular_conformers',sys.executable,[],
                generated={'molecule_request.json':json.dumps(request,ensure_ascii=False)})
            run['expected_outputs']=[dict(path='molecule_result.json',format='json')]
            path=Path(run['directory'])/'molecule_result.json'
            path.write_text(json.dumps(frozen['result'],ensure_ascii=False))
            record=core.finish_record(copy.deepcopy(run),0,False)
            self.assertGreater((path.parent/'molecule_request.json').stat().st_size,32*1024*1024)
            self.assertEqual(frozen['result'],read_conformer_result(path,record,request)[0])

    def test_molecular_output_reader_preserves_json_finiteness_and_original_size_limits(self):
        import copy,sys
        from czy_workbench.outputs import validate_file
        from czy_workbench.molecular_geometry import read_completed_molecule_result
        with tempfile.TemporaryDirectory() as temporary:
            for kind in ['molecular_embed','molecular_geometry_clean','molecular_conformers']:
                run=core.new_run(temporary,kind,sys.executable,[],generated={'molecule_request.json':'{}'})
                run['expected_outputs']=[dict(path='molecule_result.json',format='file')]
                target=Path(run['directory'])/'molecule_result.json'
                for data in [b'{"unused":1e999}',b'{"unused":NaN}',b'{"unused":Infinity}',b'[]',b'null']:
                    with self.subTest(kind=kind,data=data):
                        target.write_bytes(data);record=core.finish_record(copy.deepcopy(run),0,False)
                        self.assertEqual(record['status'],'process_succeeded')
                        with self.assertRaises(ValueError):read_completed_molecule_result(target,record,kind=kind)
                target.write_text(json.dumps(dict(padding=' '*(4*1024*1024+1))))
                with self.assertRaisesRegex(ValueError,'4 MiB'):validate_file(target,dict(format='json'))
                self.assertEqual(validate_file(target,dict(format='file')),{})
                record=core.finish_record(copy.deepcopy(run),0,False)
                parsed,identity=read_completed_molecule_result(target,record,kind=kind)
                self.assertEqual(len(parsed['padding']),4*1024*1024+1)
                self.assertEqual(identity['result_sha256'],core.sha256(target))
                if kind=='molecular_embed':
                    with self.assertRaises(ValueError):
                        core.chemical_request('model_generation_validate',result_path=str(target),record=record,
                                              submitted_request=dict(operation='model_embed'),source_graph=None)
                with target.open('r+b') as stream:stream.seek(32*1024*1024);stream.write(b' ')
                record=core.finish_record(copy.deepcopy(run),0,False)
                with self.assertRaisesRegex(ValueError,'读取上限'):
                    read_completed_molecule_result(target,record,kind=kind)


    def test_conformer_reader_binds_request_output_and_consistent_metadata(self):
        from czy_workbench.molecular_backend import read_conformer_result
        fixture=Path(__file__).with_name('fixtures')/'conformer-record13-mmff94.json'
        frozen=json.loads(fixture.read_text())
        request=copy.deepcopy(frozen['request']);actual=copy.deepcopy(frozen['result'])
        with tempfile.TemporaryDirectory() as temporary:
            run=core.new_run(temporary,'molecular_conformers',sys.executable,[],
                generated={'molecule_request.json':json.dumps(request,ensure_ascii=False)})
            run['expected_outputs']=[dict(path='molecule_result.json',format='json')]
            path=Path(run['directory'])/'molecule_result.json'
            path.write_text(json.dumps(actual,ensure_ascii=False))
            record=core.finish_record(copy.deepcopy(run),0,False)
            parsed,identity=read_conformer_result(path,record,request)
            self.assertEqual(actual,parsed)
            self.assertEqual(core.sha256(path),identity['result_sha256'])
            original=path.read_bytes()
            path.write_bytes(original+b' ')
            with self.assertRaises(ValueError):read_conformer_result(path,record,request)
            mutations=[
                ('operation',lambda r:r.update(operation='other')),
                ('request_count',lambda r:r.update(requested=4)),
                ('seed',lambda r:r.update(seed=1)),
                ('frame_count',lambda r:r.update(generated=r['generated']+1)),
                ('top_method',lambda r:r['frames'][0].update(method='UFF')),
                ('top_energy',lambda r:r['frames'][0].update(energy=r['frames'][0]['energy']+10)),
                ('nested_method',lambda r:r['frames'][0]['result']['optimization'].update(method='UFF')),
                ('nested_energy',lambda r:r['frames'][0]['result']['optimization'].update(energy_after=0)),
                ('native_status',lambda r:r['frames'][0]['result'].update(optimization_returncode=1)),
                ('bool_status',lambda r:r['frames'][0].update(converged=1)),
                ('relative_energy',lambda r:r['frames'][0].update(relative_energy=1)),
                ('relative_reference',lambda r:r['frames'][0].update(relative_energy_reference_id=99)),
                ('eligibility',lambda r:r['frames'][0].update(comparison_eligible=False)),
                ('identities',lambda r:r['frames'][0]['result'].update(atom_ids=list(reversed(r['atom_ids'])))),
                ('missing_atom',lambda r:r['frames'][0]['result']['atoms'].pop()),
                ('nonfinite_coordinates',lambda r:r['frames'][0]['result']['atoms'][0].update(x=float('inf'))),
            ]
            for name,change in mutations:
                with self.subTest(name=name):
                    bad=copy.deepcopy(actual);change(bad)
                    path.write_text(json.dumps(bad,ensure_ascii=False))
                    coherent=core.finish_record(copy.deepcopy(run),0,False)
                    with self.assertRaises(ValueError):read_conformer_result(path,coherent,request)
            path.write_bytes(original)
            record=core.finish_record(copy.deepcopy(run),0,False)
            staged=Path(run['directory'])/'molecule_request.json'
            input_bytes=staged.read_bytes()
            for value in ['UFF',3.0]:
                changed=copy.deepcopy(request)
                changed['method' if isinstance(value,str) else 'count']=value
                staged.write_text(json.dumps(changed,ensure_ascii=False))
                with self.assertRaises(ValueError):read_conformer_result(path,record,request)
                coherent=copy.deepcopy(record)
                coherent['generated_inputs'][0]['sha256']=core.sha256(staged)
                with self.assertRaises(ValueError):read_conformer_result(path,coherent,request)
            staged.write_bytes(input_bytes)
            self.assertEqual(actual,read_conformer_result(path,record,request)[0])


if __name__=='__main__':unittest.main(verbosity=2)
