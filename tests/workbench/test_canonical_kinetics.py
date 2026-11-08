import unittest
from czy_workbench.md_diagnostics import analyze_energy

class CanonicalKinetics(unittest.TestCase):
    def data(self):
        # Four exact kinetic values, explicit DOF=2, R*T=1 kJ/mol.
        return dict(time_ps=[0.,1.,2.,3.],fields={'kinetic':[0.,1.,1.,2.],'total':[3.,3.,3.,3.]},units={'kinetic':'kJ/mol','total':'kJ/mol'},source='synthetic',sha256='test')
    def test_exact_gamma_moments_and_width_are_descriptive(self):
        result=analyze_energy(self.data(),ensemble='NVT',degrees_of_freedom=2,target_temperature_K=1/.00831446261815324);r=result['canonical_kinetic_diagnostics']
        self.assertAlmostEqual(r['expected_kinetic_mean_kj_mol'],1);self.assertAlmostEqual(r['expected_kinetic_variance_kj2_mol2'],1);self.assertAlmostEqual(r['kinetic_variance_ratio'],2/3);self.assertAlmostEqual(r['effective_temperature_from_width_K']/r['effective_temperature_from_mean_K'],(2/3)**.5);self.assertIsNone(r['automatic_acceptance']);self.assertFalse(result['scientifically_validated'])
    def test_microcanonical_data_has_no_canonical_distribution_claim(self):
        self.assertIsNone(analyze_energy(self.data(),ensemble='NVE',degrees_of_freedom=2,target_temperature_K=300)['canonical_kinetic_diagnostics'])
    def test_unknown_dof_or_temperature_does_not_guess(self):
        for conditions in ({'degrees_of_freedom':2},{'target_temperature_K':300}):
            self.assertIsNone(analyze_energy(self.data(),ensemble='NPT',**conditions)['canonical_kinetic_diagnostics'])

if __name__=='__main__':unittest.main()
