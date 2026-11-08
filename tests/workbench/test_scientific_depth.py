"""Numerical and workflow failures that must not masquerade as useful results."""
import copy,hashlib,json,math,re,sys,tempfile,unittest
from unittest.mock import patch
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from czy_workbench import core
from czy_workbench.molecular_geometry import coordinate_value,angular_difference,normalize_constraints
from czy_workbench.molecular_backend import rank_conformers
from czy_workbench.molecular_quantum import build_input,read_quantum_output,snapshot_quantum_output

def request(source,**values):
    return dict(molblock=source['molblock'],atom_ids=source['atom_ids'],
        coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],layout2d=source['layout2d'],**values)

class ScientificDepth(unittest.TestCase):
    def test_balanced_bad_uses_equal_geometric_halves_and_preserves_rigid_sides(self):
        source=core.chemical_request('from_smiles',smiles='[13CH3]CCC');ids=source['atom_ids'];before=request(source)['coordinates']
        for kind,count,delta in [('B',2,.06),('A',3,7.),('D',4,23.)]:
            old=coordinate_value(before,kind,list(range(count)))
            target=(old+delta+180)%360-180 if kind=='D' else old+delta
            result=core.chemical_request('model_geometry',**request(source,geometry_edit=dict(kind=kind,atom_ids=ids[:count],target=target,moving_side='both')))
            after=request(result)['coordinates'];meta=result['geometry_edit']
            self.assertEqual({'first':.5,'last':.5},meta['fractions'])
            self.assertEqual('equal_geometric_change_not_mass_weighted',meta['weighting'])
            self.assertLess(abs(meta['after']-target),1e-5)
            for group in meta['side_atom_ids'].values():
                for a in group:
                    for b in group:self.assertAlmostEqual(math.dist(before[ids.index(a)],before[ids.index(b)]),math.dist(after[ids.index(a)],after[ids.index(b)]),places=11)
            for identity in meta['anchor_ids']:self.assertEqual(before[ids.index(identity)],after[ids.index(identity)])
            if kind=='B':
                for old,new in zip([(a+b)/2 for a,b in zip(*before[:2])],[(a+b)/2 for a,b in zip(*after[:2])]):
                    self.assertAlmostEqual(old,new,delta=1e-12)
            for key in ('atom_ids','bonds','isotope_numbers','formal_charges'):self.assertEqual(source[key],result[key])

    def test_balanced_frozen_side_transfers_change_and_frozen_axis_does_not_block_rotation(self):
        source=core.chemical_request('from_smiles',smiles='CCCC');ids=source['atom_ids'];before=request(source)['coordinates']
        target=math.dist(*before[:2])+.04
        result=core.chemical_request('model_geometry',**request(source,frozen_ids=ids[:1],geometry_edit=dict(kind='B',atom_ids=ids[:2],target=target,moving_side='both')))
        self.assertEqual({'first':0.,'last':1.},result['geometry_edit']['fractions']);self.assertEqual(before[0],request(result)['coordinates'][0])
        with self.assertRaisesRegex(ValueError,'两侧均固定'):
            core.chemical_request('model_geometry',**request(source,frozen_ids=ids[:2],geometry_edit=dict(kind='B',atom_ids=ids[:2],target=target,moving_side='both')))
        target=(coordinate_value(before,'D',[0,1,2,3])+17+180)%360-180
        result=core.chemical_request('model_geometry',**request(source,frozen_ids=ids[1:3],geometry_edit=dict(kind='D',atom_ids=ids[:4],target=target,moving_side='both')))
        self.assertEqual(before[1:3],request(result)['coordinates'][1:3]);self.assertEqual({'first':.5,'last':.5},result['geometry_edit']['fractions'])

    def test_explicit_ring_endpoints_reach_target_and_existing_equality_optimizer_relaxes_real_ring(self):
        source=core.chemical_request('from_smiles',smiles='C1CCCCC1');ids=source['atom_ids'];before=request(source)['coordinates'];target=math.dist(*before[:2])+.04
        edit=dict(kind='B',atom_ids=ids[:2],target=target,moving_side='both',side_modes=dict(first='endpoint',last='endpoint'))
        result=core.chemical_request('model_geometry',**request(source,frozen_ids=ids[:1],geometry_edit=edit))
        self.assertEqual(before[0],request(result)['coordinates'][0]);self.assertEqual(before[2:],request(result)['coordinates'][2:])
        self.assertTrue(result['geometry_edit']['boundary_connection_changes']);self.assertEqual(source['bonds'],result['bonds'])
        constrained=core.chemical_request('model_optimize',**request(result,frozen_ids=ids[:1],internal_constraints=[dict(kind='B',atom_ids=ids[:2],target=target)],method='MMFF94',max_steps=1000))
        self.assertTrue(constrained['optimization']['converged']);self.assertFalse(constrained['optimization']['penalty_energy_used'])
        self.assertLess(abs(math.dist(*request(constrained)['coordinates'][:2])-target),1e-5)
        self.assertEqual(before[0],request(constrained)['coordinates'][0]);self.assertEqual(ids,constrained['atom_ids'])

    def test_explicit_chelate_groups_keep_dative_identity_without_claiming_metal_energy(self):
        from tests.workbench.test_fragment_graft import chelate_pair
        source,_,_,_=chelate_pair();ids=source['atom_ids'];before=request(source)['coordinates']
        roots=[i for i,a in enumerate(source['atoms']) if a['element']=='N'];metal=len(ids)-1
        groups=[]
        for root in roots:
            group=[ids[root]]
            for edge in source['bonds']:
                if root+1 in (edge['a'],edge['b']):
                    neighbor=(edge['b'] if edge['a']==root+1 else edge['a'])-1
                    if source['atoms'][neighbor]['element']=='H':group.append(ids[neighbor])
            groups.append(group)
        selected=[ids[roots[0]],ids[metal],ids[roots[1]]];target=coordinate_value(before,'A',[roots[0],metal,roots[1]])+5.
        result=core.chemical_request('model_geometry',**request(source,frozen_ids=[ids[metal]],geometry_edit=dict(kind='A',atom_ids=selected,target=target,moving_side='both',side_modes=dict(first='selection',last='selection'),first_ids=groups[0],last_ids=groups[1])))
        self.assertEqual(before[metal],request(result)['coordinates'][metal]);self.assertEqual(source['bonds'],result['bonds']);self.assertEqual(source['formal_charges'],result['formal_charges'])
        self.assertEqual(2,sum(e['kind']=='dative' for e in result['bonds']));self.assertTrue(result['geometry_edit']['boundary_connection_changes'])
        with self.assertRaisesRegex(ValueError,'配位|共价'):
            core.chemical_request('model_optimize',**request(result,method='MMFF94',max_steps=100))

    def test_legacy_and_balanced_branch_edits_cannot_create_severe_overlap(self):
        source=core.chemical_request('edit_graph',atoms=[dict(element=e,charge=0,x=x,y=0.,z=0.,properties=dict(no_implicit=True)) for e,x in [('H',0.),('H',.74),('He',1.)]],bonds=[dict(a=1,b=2,kind='covalent',order='1')],add_hydrogens=False)
        for side,target in [('last',1.),('both',1.26)]:
            with self.subTest(side=side),self.assertRaisesRegex(ValueError,'重合'):
                core.chemical_request('model_geometry',**request(source,geometry_edit=dict(kind='B',atom_ids=source['atom_ids'][:2],target=target,moving_side=side)))

    def test_balanced_groups_reject_overlap_anchor_unknown_and_silent_unused_fields(self):
        source=core.chemical_request('from_smiles',smiles='CCCC');ids=source['atom_ids']
        edit=dict(kind='A',atom_ids=ids[:3],target=120.,moving_side='both',side_modes=dict(first='selection',last='selection'),first_ids=ids[:1],last_ids=ids[2:3])
        changes=[dict(first_ids=ids[:2]),dict(first_ids=[ids[0],ids[2]]),dict(first_ids=['missing']),dict(first_ids=[ids[0],ids[0]]),dict(side_modes=dict(first='unknown',last='selection')),dict(moving_side=[]),dict(undocumented=True)]
        for change in changes:
            with self.subTest(change=change),self.assertRaises(ValueError):core.chemical_request('model_geometry',**request(source,geometry_edit=dict(edit,**change)))

    def test_balanced_edits_use_shared_constraints_and_explicit_nonbonded_endpoint_scope(self):
        source=core.chemical_request('from_smiles',smiles='CCCC');ids=source['atom_ids'];before=request(source)['coordinates']
        constraint=dict(kind='B',atom_ids=ids[:2],target=math.dist(*before[:2]))
        snapshot=copy.deepcopy(source)
        with self.assertRaisesRegex(ValueError,'已有内坐标约束'):
            core.chemical_request('model_geometry',**request(source,internal_constraints=[constraint],geometry_edit=dict(kind='B',atom_ids=ids[:2],target=constraint['target']+.06,moving_side='both')))
        self.assertEqual(snapshot,source)
        selected=[ids[0],ids[3]];target=math.dist(before[0],before[3])+.05
        result=core.chemical_request('model_geometry',**request(source,geometry_edit=dict(kind='B',atom_ids=selected,target=target,moving_side='both',side_modes=dict(first='endpoint',last='endpoint'))))
        after=request(result)['coordinates']
        self.assertAlmostEqual(target,math.dist(after[0],after[3]),places=11)
        self.assertTrue(result['geometry_edit']['boundary_connection_changes'])
        for i in range(len(ids)):
            if i not in (0,3):self.assertEqual(before[i],after[i])
        self.assertEqual(source['bonds'],result['bonds'])

    def test_real_ring_optimization_preserves_coupled_b_a_d_equalities_and_frozen_atom(self):
        source=core.chemical_request('from_smiles',smiles='C1CCCCC1');ids=source['atom_ids'];before=request(source)['coordinates']
        constraints=[]
        for kind,count,delta in [('B',2,.02),('A',3,1.),('D',4,2.)]:
            target=coordinate_value(before,kind,list(range(count)))+delta
            constraints.append(dict(kind=kind,atom_ids=ids[:count],target=target))
        result=core.chemical_request('model_optimize',**request(source,method='MMFF94',max_steps=1500,frozen_ids=ids[:1],internal_constraints=constraints))
        meta=result['optimization']
        self.assertTrue(meta['converged']);self.assertFalse(meta['penalty_energy_used'])
        self.assertLess(meta['max_projected_gradient'],1e-3)
        self.assertTrue(all(row['satisfied'] for row in meta['constraint_observations']))
        self.assertEqual(before[0],request(result)['coordinates'][0]);self.assertEqual(ids,result['atom_ids'])

    @classmethod
    def setUpClass(cls):cls.butane=core.chemical_request('from_smiles',smiles='CCCC')

    def test_both_branch_sides_and_internal_rigidity(self):
        source=self.butane;old=request(source)['coordinates'];ids=source['atom_ids']
        for kind,count,target in [('B',2,1.7),('A',3,125.),('D',4,179.9)]:
            for side in ['first','last']:
                with self.subTest(kind=kind,side=side):
                    result=core.chemical_request('model_geometry',**request(source,geometry_edit=dict(kind=kind,atom_ids=ids[:count],target=target,moving_side=side)))
                    xyz=request(result)['coordinates'];moved=set(result['geometry_edit']['moved_atom_ids'])
                    value=coordinate_value(xyz,kind,list(range(count)))
                    self.assertLess(abs(angular_difference(value,target) if kind=='D' else value-target),1e-8)
                    self.assertEqual(ids,result['atom_ids']);self.assertEqual(source['layout2d'],result['layout2d'])
                    for a in range(len(ids)):
                        if ids[a] not in moved:self.assertEqual(old[a],xyz[a])
                        for b in range(a):
                            if ids[a] in moved and ids[b] in moved:self.assertAlmostEqual(math.dist(old[a],old[b]),math.dist(xyz[a],xyz[b]),places=9)

    def test_ring_is_not_torn_and_frozen_branch_is_not_moved(self):
        source=core.chemical_request('from_smiles',smiles='C1CCCCC1')
        with self.assertRaisesRegex(ValueError,'闭环'):
            core.chemical_request('model_geometry',**request(source,geometry_edit=dict(kind='B',atom_ids=source['atom_ids'][:2],target=1.8)))
        source=self.butane
        with self.assertRaisesRegex(ValueError,'冻结'):
            core.chemical_request('model_geometry',**request(source,frozen_ids=[source['atom_ids'][3]],geometry_edit=dict(kind='B',atom_ids=source['atom_ids'][:2],target=1.8)))

    def test_degenerate_coordinate_and_ambiguous_definitions_fail(self):
        with self.assertRaises(ValueError):coordinate_value([[0,0,0],[1,0,0],[2,0,0],[3,0,0]],'D',[0,1,2,3])
        row=dict(kind='B',atom_ids=['a','b'],target=1.5)
        for rows in [[row,dict(row,atom_ids=['b','a'])],[dict(row,atom_ids=['a','a'])],[dict(row,target=float('nan'))]]:
            with self.assertRaises(ValueError):normalize_constraints(rows,['a','b'])

    def test_exact_constraints_and_frozen_xyz_with_projected_gradient(self):
        source=self.butane;ids=source['atom_ids']
        constraints=[dict(kind='B',atom_ids=ids[:2],target=1.6),dict(kind='D',atom_ids=ids[:4],target=60.)]
        result=core.chemical_request('model_optimize',**request(source,internal_constraints=constraints,frozen_ids=ids[:1],method='MMFF94',max_steps=1000))
        meta=result['optimization'];self.assertTrue(meta['converged']);self.assertTrue(meta['constraints_satisfied'])
        self.assertLess(meta['max_projected_gradient'],1e-3);self.assertFalse(meta['penalty_energy_used'])
        self.assertEqual(request(source)['coordinates'][0],request(result)['coordinates'][0])
        self.assertEqual('kcal/mol',meta['energy_unit'])
        for row in meta['constraint_observations']:self.assertLess(abs(row['residual']),row['tolerance'])

    def test_constrained_failure_and_fixed_conflict_not_reported_success(self):
        source=self.butane;ids=source['atom_ids'];row=dict(kind='B',atom_ids=ids[:2],target=1.9)
        result=core.chemical_request('model_optimize',**request(source,internal_constraints=[row],max_steps=1))
        self.assertFalse(result['optimization']['converged'])
        with self.assertRaisesRegex(ValueError,'冻结.*冲突'):
            core.chemical_request('model_optimize',**request(source,internal_constraints=[row],frozen_ids=ids[:2]))

    def test_conformers_never_reference_an_unconverged_lower_energy(self):
        rows=[dict(id=1,energy=-100,converged=False,method='MMFF94'),dict(id=2,energy=-2,converged=True,method='MMFF94'),dict(id=3,energy=1,converged=True,method='MMFF94')]
        ranked=rank_conformers(rows)
        self.assertEqual([2,3,1],[r['id'] for r in ranked]);self.assertEqual([0,3,None],[r['relative_energy'] for r in ranked])
        self.assertEqual(2,ranked[0]['relative_energy_reference_id'])
        self.assertIsNone(rank_conformers([dict(rows[0])])[0]['relative_energy'])
        with self.assertRaises(ValueError):rank_conformers([dict(rows[0]),dict(rows[1],method='UFF')])

    def test_conformer_steps_are_honored_and_constraints_not_silently_lost(self):
        source=self.butane
        result=core.chemical_request('model_conformers',**request(source,count=3,seed=240,method='MMFF94',max_steps=1))
        self.assertTrue(all(not r['converged'] and r['relative_energy'] is None for r in result['frames']))
        with self.assertRaisesRegex(ValueError,'约束'):
            core.chemical_request('model_conformers',**request(source,internal_constraints=[dict(kind='B',atom_ids=source['atom_ids'][:2],target=1.6)]))

    def test_legacy_optimization_uses_same_convergence_contract(self):
        result=core.chemical_request('optimize',**request(self.butane,max_steps=1))
        self.assertFalse(result['optimization']['converged']);self.assertEqual(self.butane['atom_ids'],result['atom_ids'])

    def test_engine_constraint_indices_units_and_explicit_unsupported_cases(self):
        source=self.butane;atoms=source['atoms'];coords=request(source)['coordinates']
        value=coordinate_value(coords,'D',[0,1,2,3]);constraints=[dict(kind='D',atom_indices=[0,1,2,3],target=value)]
        settings=dict(task='opt',charge=0,multiplicity=1,threads=2,internal_constraints=constraints)
        gaussian=build_input(atoms,dict(settings,engine='gaussian'))
        orca=build_input(atoms,dict(settings,engine='orca'),[0])
        self.assertRegex(gaussian['text'],r'Opt=\([^\n)]*\bModRedundant\b[^\n)]*\)');self.assertIn('D 1 2 3 4 F',gaussian['text'])
        self.assertIn('{ D 0 1 2 3',orca['text']);self.assertIn('{ C 0 C }',orca['text'])
        for engine,task in [('cp2k','opt'),('orca','freq'),('gaussian','sp')]:
            with self.subTest(engine=engine),self.assertRaises(ValueError):build_input(atoms,dict(settings,engine=engine,task=task))
        changed=[dict(constraints[0],target=value+10)]
        with self.assertRaisesRegex(ValueError,'目标'):build_input(atoms,dict(settings,engine='gaussian',internal_constraints=changed))

    def read(self,text,job_index=None):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'source.out';f.write_text(text);return read_quantum_output(f,job_index)

    def orca(self,energy='-7.512345D+01'):
        return 'O   R   C   A\nFINAL SINGLE POINT ENERGY '+energy+'\nTHE OPTIMIZATION HAS CONVERGED\nCARTESIAN COORDINATES (ANGSTROEM)\n--------------------------\nO 0 0 0\nH 0 0 1\nH 1 0 0\n\nORCA TERMINATED NORMALLY\n'

    def test_orca_exponents_keep_entire_energy_and_normal_does_not_hide_scf_failure(self):
        result=self.read(self.orca());self.assertAlmostEqual(-75.12345,result['energies'][0]);self.assertTrue(result['adoption_eligible'])
        result=self.read(self.orca().replace('THE OPTIMIZATION','SCF NOT CONVERGED\nTHE OPTIMIZATION'))
        self.assertTrue(result['normal']);self.assertTrue(result['scf_failed']);self.assertFalse(result['adoption_eligible'])
        for value in ['NaN','-Infinity','1E999']:
            with self.subTest(value=value),self.assertRaises(ValueError):self.read(self.orca(value))

    def test_final_incomplete_job_cannot_inherit_previous_coordinates_or_success(self):
        result=self.read(self.orca()+'O   R   C   A\nFINAL SINGLE POINT ENERGY -7.6E+01\n')
        self.assertEqual(2,len(result['jobs']));self.assertEqual([-76],result['energies']);self.assertEqual([],result['atoms'])
        self.assertFalse(result['optimized']);self.assertFalse(result['normal']);self.assertFalse(result['adoption_eligible'])
        first=self.read(self.orca()+'O   R   C   A\n',0);self.assertTrue(first['adoption_eligible'])

    def test_gaussian_link1_job_fields_stay_separate(self):
        text='Entering Gaussian System\nSCF Done: E(RHF) = -7.5D+01 A.U.\nOptimization completed.\nLink1: Proceeding to internal job step number 2.\nSCF Done: E(RHF) = -7.6D+01 A.U.\nFrequencies -- -1.0D+01 5.0e+01\nNormal termination of Gaussian 16\n'
        result=self.read(text);self.assertEqual(2,len(result['jobs']));self.assertEqual([-76],result['energies'])
        self.assertFalse(result['optimized']);self.assertEqual([-10,50],result['frequencies'])
        self.assertTrue(result['jobs'][0]['optimized']);self.assertFalse(result['jobs'][0]['normal'])

    def test_source_snapshot_keeps_parsed_bytes_and_changed_source_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);f=root/'source.out';text=self.orca();f.write_text(text);result=read_quantum_output(f)
            proof=snapshot_quantum_output(result,root/'snapshots');f.write_text('later output')
            self.assertEqual(text,Path(proof['snapshot_path']).read_text());self.assertEqual(hashlib.sha256(text.encode()).hexdigest(),proof['sha256'])
            with self.assertRaisesRegex(ValueError,'变化'):snapshot_quantum_output(result,root/'snapshots')

    def test_native_json_snapshot_cannot_collide_with_its_own_receipt(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);f=root/'electronic_result.json';f.write_text('{"source_data":true}')
            parsed=dict(source=str(f),source_sha256=core.sha256(f))
            proof=snapshot_quantum_output(parsed,root/'sources')
            target=Path(proof['snapshot_path'])
            self.assertEqual(f.read_bytes(),target.read_bytes())
            self.assertNotEqual(target,target.parent/'manifest.json')
            self.assertEqual(proof['sha256'],json.loads((target.parent/'manifest.json').read_text())['sha256'])

class QuantumExportLimits(unittest.TestCase):
    atoms=[dict(element='H',x=0.,y=0.,z=0.),dict(element='H',x=.8,y=0.,z=0.)]

    def settings(self,engine,task='opt',steps=37,**extra):
        return dict(engine=engine,task=task,method='HF',basis='sto-3g',charge=0,
                    multiplicity=1,threads=2,max_steps=steps,**extra)

    def exported_limit(self,bundle,engine):
        text=bundle['text']
        if engine=='gaussian':
            route=next(line for line in text.splitlines() if line.startswith('#'))
            values=re.findall(r'\bMaxCycles=(\d+)\b',route,re.I)
            self.assertEqual(1,len(re.findall(r'\bOpt\b',route,re.I)))
        else:
            lines=[line.strip() for line in text.splitlines()]
            self.assertEqual(1,lines.count('%geom'))
            depth=1;geometry=[]
            for line in lines[lines.index('%geom')+1:]:
                if line.casefold()=='constraints':depth+=1
                if line.casefold()=='end':depth-=1
                if not depth:break
                geometry.append(line)
            self.assertEqual(0,depth,'The geometry and constraints blocks must close separately')
            values=[line.split()[1] for line in geometry if line.lower().startswith('maxiter ')]
        self.assertEqual(1,len(values),'Exactly one explicit optimization limit is required')
        return int(values[0])

    def test_requested_limits_survive_opt_and_optfreq_export(self):
        with patch('subprocess.run',side_effect=AssertionError('Input export must not invoke an engine')):
            for engine in ['gaussian','orca']:
                for task in ['opt','optfreq']:
                    for steps in [1,37,1234,2000]:
                        with self.subTest(engine=engine,task=task,steps=steps):
                            result=build_input(self.atoms,self.settings(engine,task,steps))
                            self.assertEqual(steps,self.exported_limit(result,engine))
                            self.assertEqual(steps,result['metadata']['max_steps'])
                            route=next(line for line in result['text'].splitlines() if line.startswith(('#','!')))
                            self.assertEqual(task=='optfreq',bool(re.search(r'\bFreq\b',route,re.I)))

    def test_limits_do_not_replace_frozen_atoms_or_internal_constraints(self):
        constraint=dict(kind='B',atom_indices=[0,1],target=.8)
        for engine in ['gaussian','orca']:
            settings=self.settings(engine,internal_constraints=[constraint])
            original=copy.deepcopy(settings)
            result=build_input(self.atoms,settings,[0])
            self.assertEqual(37,self.exported_limit(result,engine))
            self.assertEqual(original,settings)
            self.assertEqual([0],result['metadata']['frozen_indices_zero_based'])
            self.assertEqual([constraint],result['metadata']['internal_constraints_zero_based'])
            if engine=='gaussian':
                self.assertRegex(result['text'],r'Opt=\([^\n)]*\bModRedundant\b[^\n)]*\)')
                self.assertIn('B 1 2 F',result['text'])
                self.assertIn('H -1 0.0000000000 0.0000000000 0.0000000000',result['text'])
            else:
                self.assertIn('{ C 0 C }',result['text'])
                self.assertIn('{ B 0 1 0.8000000000 C }',result['text'])

    def test_exported_nuclei_state_and_coordinates_remain_exact(self):
        for engine in ['gaussian','orca']:
            bundle=build_input(self.atoms,self.settings(engine))
            lines=bundle['text'].splitlines()
            if engine=='gaussian':
                index=lines.index('0 1')
                rows=[line.split() for line in lines[index+1:index+3]]
                positions=[[float(value) for value in row[2:]] for row in rows]
            else:
                index=lines.index('* xyz 0 1')
                rows=[line.split() for line in lines[index+1:index+3]]
                positions=[[float(value) for value in row[1:]] for row in rows]
            self.assertEqual(['H','H'],[row[0] for row in rows])
            self.assertEqual([[0.,0.,0.],[.8,0.,0.]],positions)

    def test_invalid_optimization_limits_refuse_instead_of_clipping(self):
        for engine in ['gaussian','orca']:
            for task in ['opt','optfreq']:
                for value in [None,True,0,-1,2001,'37',37.5,float('inf'),float('nan')]:
                    with self.subTest(engine=engine,task=task,value=value),self.assertRaisesRegex(ValueError,'步数上限'):
                        build_input(self.atoms,self.settings(engine,task,value))

    def test_default_limit_matches_the_visible_quantum_default(self):
        for engine in ['gaussian','orca']:
            settings=self.settings(engine)
            settings.pop('max_steps')
            self.assertEqual(500,self.exported_limit(build_input(self.atoms,settings),engine))

    def test_single_point_and_frequency_inputs_do_not_acquire_optimization_controls(self):
        for engine in ['gaussian','orca']:
            for task in ['sp','freq']:
                first=build_input(self.atoms,self.settings(engine,task,37))
                second=build_input(self.atoms,self.settings(engine,task,1234))
                self.assertEqual(first,second)
                self.assertNotRegex(first['text'],r'(?i)\b(?:MaxCycles|MaxIter)\b')


if __name__=='__main__':unittest.main()
