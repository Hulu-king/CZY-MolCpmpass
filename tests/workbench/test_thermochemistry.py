"""Physical invariants and scientific boundaries of gas-phase RRHO postprocessing."""
import copy,json,math,sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from czy_workbench.thermochemistry import calculate,R

class GasThermochemistry(unittest.TestCase):
    def source(self):
        return dict(engine='PySCF',normal=True,scf_converged=True,stationary_geometry=True,energy_hartree=-76.,multiplicity=1,atoms=[dict(element='O',x=0.,y=0.,z=0.),dict(element='H',x=.757,y=0.,z=.587),dict(element='H',x=-.757,y=0.,z=.587)],masses_amu=[15.999,1.008,1.008],frequencies=[1650.,3800.,3900.],gradient_hartree_per_bohr=[[0.,0.,0.]]*3,calculation={},solvent=dict(model='none'),optimization=None)
    def run_rrho(self,s=None,**settings):return calculate(s or self.source(),**dict(dict(temperature_kelvin=298.15,pressure_pascal=100000.,symmetry_number=2),**settings))
    def test_pressure_changes_entropy_and_gibbs_but_not_enthalpy(self):
        a=self.run_rrho();b=self.run_rrho(pressure_pascal=1000000.);self.assertAlmostEqual(b['entropy_j_per_mol_kelvin']-a['entropy_j_per_mol_kelvin'],-R*math.log(10),places=10);self.assertAlmostEqual(b['gibbs_correction_kj_per_mol']-a['gibbs_correction_kj_per_mol'],R*298.15*math.log(10)/1000,places=10);self.assertEqual(a['enthalpy_correction_kj_per_mol'],b['enthalpy_correction_kj_per_mol'])
    def test_symmetry_changes_rotational_entropy_by_R_log_sigma(self):
        a=self.run_rrho(symmetry_number=1);b=self.run_rrho(symmetry_number=2);self.assertAlmostEqual(b['entropy_j_per_mol_kelvin']-a['entropy_j_per_mol_kelvin'],-R*math.log(2),places=10)
    def test_rigid_translation_and_rotation_do_not_change_thermodynamics(self):
        a=self.run_rrho();s=self.source()
        for atom in s['atoms']:atom['x'],atom['y'],atom['z']=-atom['y']+9,atom['x']-3,atom['z']+4
        b=self.run_rrho(s);self.assertAlmostEqual(a['entropy_j_per_mol_kelvin'],b['entropy_j_per_mol_kelvin'],places=10)
    def test_linear_molecule_has_two_rotational_dof_and_3N_minus_5_modes(self):
        s=self.source();s.update(atoms=[dict(element='H',x=0,y=0,z=z) for z in [-.37,.37]],masses_amu=[1.008,1.008],frequencies=[4400.],gradient_hartree_per_bohr=[[0.,0.,0.]]*2);r=self.run_rrho(s);self.assertEqual(r['rotational_dof'],2);self.assertEqual(r['rotor'],'linear')
    def test_atomic_ideal_gas_has_no_rotations_and_correct_heat_capacity(self):
        s=self.source();s.update(atoms=[dict(element='He',x=2,y=3,z=4)],masses_amu=[4.002602],frequencies=[],gradient_hartree_per_bohr=[[0.,0.,0.]]);r=self.run_rrho(s,symmetry_number=1);self.assertEqual(r['rotor'],'atom');self.assertAlmostEqual(r['cp_j_per_mol_kelvin'],2.5*R,places=10)
    def test_imaginary_zero_and_missing_modes_are_not_discarded(self):
        for frequencies in [[-20.,3800.,3900.],[0.,3800.,3900.],[3800.,3900.]]:
            s=self.source();s['frequencies']=frequencies
            with self.subTest(frequencies=frequencies),self.assertRaises(ValueError):self.run_rrho(s)
    def test_stationary_flag_cannot_hide_an_unconverged_gradient(self):
        s=self.source();s['gradient_hartree_per_bohr'][0]=[.001,0,0]
        with self.assertRaisesRegex(ValueError,'梯度'):self.run_rrho(s)
    def test_solvent_and_constraints_cannot_silently_become_gas_free_energy(self):
        for settings in [dict(solvent=dict(model='IEF-PCM')),dict(calculation=dict(internal_constraints=[dict(kind='B')]))]:
            s=self.source();s.update(settings)
            with self.subTest(settings=settings),self.assertRaises(ValueError):self.run_rrho(s)
    def test_missing_nuclear_masses_cannot_be_guessed(self):
        s=self.source();s.pop('masses_amu')
        with self.assertRaises(ValueError):self.run_rrho(s)
    def test_soft_modes_are_retained_with_a_visible_model_limitation(self):
        s=self.source();s['frequencies'][0]=30.;r=self.run_rrho(s);self.assertTrue(r['warnings']);self.assertEqual(r['frequencies_cm1'][0],30.)
    def test_thermal_quantities_are_independent_of_electronic_energy_zero(self):
        a=self.run_rrho();s=self.source();s['energy_hartree']+=10;b=self.run_rrho(s);self.assertEqual(a['gibbs_correction_kj_per_mol'],b['gibbs_correction_kj_per_mol']);self.assertAlmostEqual(b['gibbs_electronic_plus_rrho_hartree']-a['gibbs_electronic_plus_rrho_hartree'],10,places=10)
    def test_conditions_reject_nonphysical_and_ambiguous_values(self):
        for kw in [dict(temperature_kelvin=0),dict(temperature_kelvin=True),dict(pressure_pascal=float('nan')),dict(pressure_pascal=-1),dict(symmetry_number=2.5),dict(symmetry_number=True)]:
            with self.subTest(kw=kw),self.assertRaises(ValueError):self.run_rrho(**kw)

if __name__=='__main__':unittest.main()
