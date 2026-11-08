"""MD unit/ensemble checks, native-result invariants, IRC and pose identity regressions."""
import copy,json,math,subprocess,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
import numpy as np
from czy_workbench import core
from czy_workbench.md_diagnostics import load_energy_xvg,analyze_energy
from czy_workbench.electronic_results import validate_result
from czy_workbench.irc import trace_downhill

class MDDiagnostics(unittest.TestCase):
    def fixture(self,folder,unit='ps',conserved=True):
        names=['Total Energy','Kinetic En.','Temperature']+(['Conserved En.'] if conserved else [])
        rows=['@ xaxis label "Time ('+unit+')"']+[f'@ s{i} legend "{n}"' for i,n in enumerate(names)]
        for t in range(11):
            temperature=300+2*math.sin(t);values=[t/1000 if unit=='ns' else t,-100+.002*t,.5*30*.00831446261815324*temperature,temperature]+([-200+.001*t] if conserved else [])
            rows.append(' '.join(f'{v:.14g}' for v in values))
        p=Path(folder)/('energy-'+unit+'.xvg');p.write_text('\n'.join(rows));return p

    def test_time_units_and_per_atom_drift_match_analytic_reference(self):
        with tempfile.TemporaryDirectory() as folder:
            for unit in ['ps','ns']:
                data=load_energy_xvg(self.fixture(folder,unit));report=analyze_energy(data,ensemble='NVE',atom_count=10,degrees_of_freedom=30,expected_duration_ps=10,drift_limit_kj_mol_atom_ns=.25)
                self.assertTrue(report['configured_checks_passed']);self.assertAlmostEqual(.2,report['drift']['slope_kj_mol_atom_ns'],places=8)

    def test_nvt_uses_extended_conserved_quantity_instead_of_total_energy(self):
        with tempfile.TemporaryDirectory() as folder:
            data=load_energy_xvg(self.fixture(folder));report=analyze_energy(data,ensemble='NVT',atom_count=10,drift_limit_kj_mol_atom_ns=.15)
            self.assertTrue(report['configured_checks_passed']);self.assertEqual('conserved',report['drift']['quantity']);self.assertAlmostEqual(.1,report['drift']['slope_kj_mol_atom_ns'])
            data=load_energy_xvg(self.fixture(folder,conserved=False))
            with self.assertRaisesRegex(ValueError,'Conserved'):analyze_energy(data,ensemble='NVT',atom_count=10,drift_limit_kj_mol_atom_ns=.15)

    def test_wrong_dof_and_incomplete_duration_fail_configured_checks(self):
        with tempfile.TemporaryDirectory() as folder:
            report=analyze_energy(load_energy_xvg(self.fixture(folder)),ensemble='NVE',degrees_of_freedom=60,expected_duration_ps=20)
            self.assertFalse(report['configured_checks_passed']);self.assertTrue(all(not c['passed'] for c in report['checks']))

    def test_restarted_and_nonfinite_time_series_cannot_be_silently_merged(self):
        with tempfile.TemporaryDirectory() as folder:
            p=self.fixture(folder);text=p.read_text()
            for changed in [text+'\n0 1 2 3 4',text.replace('0 -100','nan -100')]:
                p.write_text(changed)
                with self.assertRaises(ValueError):load_energy_xvg(p)

    def test_no_configured_criterion_is_not_certification(self):
        with tempfile.TemporaryDirectory() as folder:
            r=analyze_energy(load_energy_xvg(self.fixture(folder)),ensemble='NVE');self.assertIsNone(r['configured_checks_passed']);self.assertFalse(r['scientifically_validated'])

class NativeResultValidation(unittest.TestCase):
    def fixture(self):
        return dict(atoms=[dict(element='H',x=0.,y=0.,z=0.),dict(element='H',x=0.,y=0.,z=.74)],atom_ids=['a','b'],basis_functions=2,
            normal=True,scf_converged=True,scf_failed=False,optimized=False,stationary_geometry=True,charge=0,
            energies=[-1.],energy_hartree=-1.,gradient_hartree_per_bohr=[[0.,0.,0.],[0.,0.,0.]],mulliken_charges_e=[0.,0.],
            orbitals=[dict(energy_unit='hartree',energies=[-.5,.1],occupations=[2.,0.])],normal_modes=[],frequencies=[])

    def test_valid_fixture_and_inconsistent_scientific_states(self):
        validate_result(self.fixture(),2)
        for patch in [dict(normal='true'),dict(scf_failed=True),dict(atom_ids=['a','a']),dict(energy_hartree=-2),dict(mulliken_charges_e=[1.,0.]),dict(optimized=True)]:
            with self.subTest(patch=patch),self.assertRaises(ValueError):validate_result(dict(self.fixture(),**patch),2)

    def test_stationary_flag_requires_matching_complete_gradient(self):
        value=self.fixture();value['gradient_hartree_per_bohr'][1][2]=.01
        with self.assertRaisesRegex(ValueError,'驻点'):validate_result(value,2)

    def test_orbital_electron_count_and_frequency_displacement_are_checked(self):
        value=self.fixture();value['orbitals'][0]['occupations']=[1.,0.]
        with self.assertRaisesRegex(ValueError,'电子数'):validate_result(value,2)
        value=self.fixture();value['frequencies']=[100.]
        with self.assertRaisesRegex(ValueError,'数量'):validate_result(value,2)

    def scan_fixture(self):
        from czy_workbench.molecular_geometry import constraint_observations
        value=self.fixture();axis=dict(kind='B',atom_indices=[0,1],start=.7,stop=.8,points=2)
        value['calculation']=dict(task='scan',scan=axis);points=[]
        for index,target in enumerate((.7,.8)):
            atoms=[dict(element='H',x=0.,y=0.,z=0.),dict(element='H',x=0.,y=0.,z=target)]
            constraints=[dict(kind='B',atom_ids=['a','b'],target=target)]
            points.append(dict(point=index+1,target=target,converged=True,directory=f'point_{index+1:03d}',atoms=atoms,atom_ids=['a','b'],energy_hartree=-1.+.1*index,relative_energy_kj_mol=.1*index*2625.4996394799,constraint_observations=constraint_observations([[a[k] for k in ('x','y','z')] for a in atoms],['a','b'],constraints)))
        value.update(atoms=copy.deepcopy(points[-1]['atoms']),energies=[p['energy_hartree'] for p in points],energy_hartree=points[-1]['energy_hartree'])
        value['scan']=dict(definition=dict(kind='B',atom_indices=[0,1],unit='angstrom',start=.7,stop=.8,warm_start=True),points=points,complete=True)
        return value

    def test_legacy_scan_rechecks_actual_point_geometry_identity_energy_and_constraints(self):
        value=self.scan_fixture();snapshot=copy.deepcopy(value);validate_result(value,2);self.assertEqual(snapshot,value)
        def alter(case):
            changed=copy.deepcopy(value);point=changed['scan']['points'][0]
            if case=='coordinate':point['atoms'][1]['z']+=.01
            elif case=='isotope':point['atoms'][1]['isotope']=2
            elif case=='identity':point['atom_ids'].reverse()
            elif case=='tolerance':point['constraint_observations'][0]['tolerance']=1.
            elif case=='observation':point['constraint_observations'][0]['value']+=.01
            elif case=='relative_energy':point['relative_energy_kj_mol']+=1.
            elif case=='grid':point['grid_indices']=[99]
            elif case=='target':point['target']+=.01
            elif case=='directory':point['directory']='../outside'
            elif case=='scf':point['scf_converged']=False
            elif case=='convergence':point['converged']=False
            elif case=='complete':changed['scan']['complete']=False
            elif case=='root_geometry':changed['atoms'][1]['z']+=.01
            return changed
        for case in ('coordinate','isotope','identity','tolerance','observation','relative_energy','grid','target','directory','scf','convergence','complete','root_geometry'):
            with self.subTest(case=case),self.assertRaises(ValueError):validate_result(alter(case),2)

class IRC(unittest.TestCase):
    @staticmethod
    def potential(r):
        x,y,z=r[0];return (x*x-1)**2+y*y+z*z,np.array([[4*x*(x*x-1),2*y,2*z]])

    def test_two_branches_reach_known_minima_with_monotonic_energy(self):
        for sign in [-1,1]:
            report=trace_downhill([[0.,0.,0.]],[[1.,0.,0.]],[1.],self.potential,sign=sign,gradient_tolerance=1e-5,max_steps=500)
            self.assertTrue(report['converged']);self.assertAlmostEqual(sign,report['points'][-1]['coordinates_angstrom'][0][0],places=4)
            self.assertTrue(all(b['energy_hartree']<a['energy_hartree'] for a,b in zip(report['points'],report['points'][1:])))

    def test_uniform_mass_and_step_rescaling_preserves_cartesian_path(self):
        a=trace_downhill([[0.,0.,0.]],[[1.,0.,0.]],[1.],self.potential,step=.02,initial_displacement=.02,gradient_tolerance=1e-5,max_steps=500)
        b=trace_downhill([[0.,0.,0.]],[[1.,0.,0.]],[4.],self.potential,step=.04,initial_displacement=.04,gradient_tolerance=1e-5,max_steps=500)
        np.testing.assert_allclose([p['coordinates_angstrom'] for p in a['points']],[p['coordinates_angstrom'] for p in b['points']],atol=1e-12)

    def test_nonnegative_hessian_direction_and_step_limit_do_not_claim_completion(self):
        with self.assertRaisesRegex(ValueError,'降低能量'):trace_downhill([[0.,0.,0.]],[[0.,1.,0.]],[1.],self.potential)
        r=trace_downhill([[0.,0.,0.]],[[1.,0.,0.]],[1.],self.potential,max_steps=1);self.assertFalse(r['converged']);self.assertEqual('step_limit',r['termination'])

class PoseMetrics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary=tempfile.TemporaryDirectory();cls.root=Path(cls.temporary.name)
        code='''from pathlib import Path
import sys,math
from rdkit import Chem
from rdkit.Chem import AllChem
p=Path(sys.argv[1]);m=Chem.MolFromSmiles('c1ccccc1');c=Chem.Conformer(6)
for i in range(6):c.SetAtomPosition(i,(math.cos(i*math.pi/3),math.sin(i*math.pi/3),0.))
m.AddConformer(c)
def write(name,values):
 w=Chem.SDWriter(str(p/name))
 for v in values:w.write(v)
 w.close()
write('reference.sdf',[m]);permuted=Chem.RenumberAtoms(m,[3,4,5,0,1,2]);translated=Chem.Mol(m)
for i in range(6):v=translated.GetConformer().GetAtomPosition(i);translated.GetConformer().SetAtomPosition(i,(v.x+2,v.y,v.z))
different=Chem.MolFromSmiles('c1ccncc1');different.AddConformer(Chem.Conformer(c));write('poses.sdf',[permuted,translated,different])
chiral=Chem.AddHs(Chem.MolFromSmiles('C[C@H](F)Cl'));AllChem.EmbedMolecule(chiral,randomSeed=17);write('chiral.sdf',[chiral]);mirror=Chem.Mol(chiral)
for i in range(mirror.GetNumAtoms()):v=mirror.GetConformer().GetAtomPosition(i);mirror.GetConformer().SetAtomPosition(i,(-v.x,v.y,v.z))
write('mirror.sdf',[mirror])
'''
        process=subprocess.run([core.configuration()['chemical_python'],'-B','-c',code,str(cls.root)],capture_output=True,text=True,timeout=60)
        if process.returncode:raise AssertionError(process.stderr)

    @classmethod
    def tearDownClass(cls):cls.temporary.cleanup()

    def test_symmetry_handles_atom_reordering_without_erasing_pose_translation(self):
        r=core.chemical_request('pose_metrics',reference=str(self.root/'reference.sdf'),poses=str(self.root/'poses.sdf'))
        self.assertAlmostEqual(0,r['poses'][0]['rmsd_angstrom'],places=6);self.assertAlmostEqual(2,r['poses'][1]['rmsd_angstrom'],places=5)
        self.assertFalse(r['alignment_applied']);self.assertFalse(r['poses'][2]['comparable']);self.assertEqual(12,r['poses'][0]['symmetry_mappings'])

    def test_mirrored_chiral_coordinates_cannot_be_compared_as_same_stereoisomer(self):
        r=core.chemical_request('pose_metrics',reference=str(self.root/'chiral.sdf'),poses=str(self.root/'mirror.sdf'));self.assertFalse(r['poses'][0]['comparable'])

if __name__=='__main__':unittest.main()
