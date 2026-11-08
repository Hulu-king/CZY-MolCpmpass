"""Independent response eigensystems, spin-adapted normalization and source properties."""
import copy,unittest
from types import SimpleNamespace
import numpy as np
from czy_workbench.electronic_response import bounded_matrices,dense_solve,validate_excited

class ResponseContracts(unittest.TestCase):
    def test_batch_budget_cannot_accept_boolean_or_unbounded_values(self):
        for value in [True, 1, 1024, 128.0]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                bounded_matrices(None, None, value)

    def test_direct_matrix_builder_rejects_unvalidated_orbital_spaces(self):
        for occupations, frozen in [([1., 1., 0.], None),
                                    ([[2., 0.], [2., 0.]], None),
                                    ([2., 0.], 1), ([2., 2.], None)]:
            with self.subTest(occupations=occupations, frozen=frozen), self.assertRaises(ValueError):
                bounded_matrices(SimpleNamespace(frozen=frozen),
                                 SimpleNamespace(mo_occ=np.array(occupations)))

    def test_tda_matches_independent_hermitian_diagonalization(self):
        a=np.array([[1.,.1],[.1,2.]]);e,x,y,r=dense_solve(a,np.ones((2,2))*.03,'TDA',2);np.testing.assert_allclose(e,np.linalg.eigvalsh(a),atol=1e-12);np.testing.assert_allclose(x.T@x,.5*np.eye(2),atol=1e-12);self.assertTrue(np.all(y==0));self.assertFalse(r['iterative'])
    def test_full_td_matches_independent_nonhermitian_block_matrix(self):
        rng=np.random.default_rng(4512);m=rng.normal(size=(9,9));a=m@m.T+np.eye(9);m=rng.normal(size=(9,9));b=.01*(m+m.T);e,x,y,r=dense_solve(a,b,'TD',5);reference=np.linalg.eigvals(np.block([[a,b],[-b,-a]]));reference=np.sort(reference[reference>0].real)[:5];np.testing.assert_allclose(e,reference,atol=1e-11);self.assertGreater(np.linalg.norm(y),.001);self.assertLess(max(r['residual_norms_hartree']),1e-10);np.testing.assert_allclose(x.T@x-y.T@y,.5*np.eye(5),atol=1e-11)
    def test_analytic_single_transition_td_and_zero_b_limit(self):
        e,x,y,_=dense_solve(np.array([[2.]]),np.array([[.5]]),'TD',1);self.assertAlmostEqual(e[0],np.sqrt(4-.25));self.assertAlmostEqual(float((x*x-y*y)[0,0]),.5)
        a=np.diag([1.,1.,2.]);e,x,y,_=dense_solve(a,np.zeros_like(a),'TD',3);np.testing.assert_allclose(e,[1,1,2]);np.testing.assert_allclose(y,0,atol=1e-12)
    def test_instability_asymmetry_nonfinite_and_resource_refused(self):
        for a,b in [(np.eye(2),2*np.eye(2)),(np.array([[1.,.2],[0,1.]]),np.zeros((2,2))),(np.array([[np.nan]]),np.zeros((1,1)))]:
            with self.assertRaises(ValueError):dense_solve(a,b,'TD',1)
        with self.assertRaises(ValueError):dense_solve(np.eye(1201),np.eye(1201)*.01,'TD',1)
    def fixture(self):
        omega=.2;dipole=[1.,0,0];row=dict(state=1,spin='singlet',converged=True,excitation_hartree=omega,energy_ev=omega*27.21138602,wavelength_nm=1239.8419739640717/(omega*27.21138602),oscillator_strength_length=2/3*omega,transition_dipole_au=dipole)
        return dict(multiplicity=1,method='HF',calculation=dict(task='excited'),fields=[],basis_functions=2,excited_states=dict(method='TDA',reference='HF',states=[row],solvent_response='vacuum'))
    def test_native_vertical_units_and_length_gauge_relation_are_checked(self):
        value=self.fixture();validate_excited(value)
        for key,v in [('state',True),('energy_ev',5.),('wavelength_nm',100.),('converged',False),('oscillator_strength_length',.9),('transition_dipole_au',[1.,1.,0])]:
            value=self.fixture();value['excited_states']['states'][0][key]=v
            with self.subTest(key=key),self.assertRaises(ValueError):validate_excited(value)
    def test_direct_or_iterative_solver_cannot_fabricate_convergence(self):
        for solver in [dict(method='TDA',converged=True,iterative=True,state_convergence=[False],returned_states=1),dict(method='TDA',converged=True,iterative=False,residual_norms_hartree=[.01],residual_tolerance_hartree=1e-8,normalization_max_error=0.)]:
            value=self.fixture();value['excited_states']['solver']=solver
            with self.assertRaises(ValueError):validate_excited(value)
if __name__=='__main__':unittest.main()
