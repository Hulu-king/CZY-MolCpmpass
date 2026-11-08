import unittest
import numpy as np
from czy_workbench.saddle_optimizer import partitioned_step,vibrational_basis,refine
from czy_workbench.electronic_options import normalize_options

class SaddleTests(unittest.TestCase):
    def radial(self,xyz):
        delta=xyz[1]-xyz[0];distance=np.linalg.norm(delta);q=distance-2.;u=delta/distance;first=-q+q**3;second=-1+3*q*q;block=second*np.outer(u,u)+first/distance*(np.eye(3)-np.outer(u,u));return -.5*q*q+.25*q**4,np.array([-first*u,first*u]),np.block([[block,-block],[-block,block]])
    def test_partitioned_rfo_has_uphill_and_downhill_newton_limit(self):
        g=np.array([.00001,.00002,-.00003]);h=np.array([-1.,2.,3.]);step=partitioned_step(h,g,0,.2);np.testing.assert_allclose(step,-g/h,atol=1e-12)
    def test_restricted_step_is_finite_and_hits_trust_boundary(self):
        h=np.array([-1.,2.,3.]);g=np.array([1.,2.,-3.]);step=partitioned_step(h,g,0,.03);self.assertAlmostEqual(np.linalg.norm(step),.03,places=12);self.assertGreater(step[0],0);self.assertLess(step[1],0)
    def test_rigid_projection_linear_and_nonlinear(self):
        for xyz,columns in [(np.array([[0.,0.,0.],[0,0,2.]]),1),(np.array([[0.,0.,0.],[0,0,2.],[1.,0.,0.]]),3)]:
            basis=vibrational_basis(xyz);self.assertEqual(basis.shape,(xyz.size,columns));np.testing.assert_allclose(basis.T@basis,np.eye(columns),atol=1e-14)
    def test_refine_radial_saddle_without_mutating_source(self):
        xyz=np.array([[0.,0.,0.],[0.,0.,2.2]]);original=xyz.copy();r=refine(xyz,self.radial);self.assertTrue(r['converged']);self.assertAlmostEqual(np.linalg.norm(np.diff(r['coordinates_bohr'],axis=0)),2.,places=6);np.testing.assert_array_equal(xyz,original)
    def test_rigid_transform_preserves_saddle_energy_and_distance(self):
        direction=np.array([1.,2.,3.]);direction/=np.linalg.norm(direction);xyz=np.array([[2.,-3.,7.],np.array([2.,-3.,7.])+direction*2.2]);r=refine(xyz,self.radial);self.assertTrue(r['converged']);self.assertLess(abs(r['energy_hartree']),1e-12)
    def test_starting_minimum_refused(self):
        with self.assertRaisesRegex(ValueError,'负曲率'):refine(np.array([[0.,0.,0.],[0,0,3.]]),self.radial)
    def test_step_limit_never_claims_convergence(self):
        r=refine(np.array([[0.,0.,0.],[0,0,2.3]]),self.radial,max_steps=1,trust_bohr=.001);self.assertFalse(r['converged']);self.assertEqual(r['termination'],'step_limit')
    def test_invalid_hessian_and_options_refused(self):
        def bad(x):return 0.,np.zeros_like(x),np.full((6,6),np.nan)
        with self.assertRaises(ValueError):refine(np.array([[0.,0.,0.],[0,0,2.]]),bad)
        with self.assertRaises(ValueError):partitioned_step([-1,2],[0,1],0,0)
        with self.assertRaises(ValueError):refine(np.array([[0.,0.,0.],[0,0,2.]]),self.radial,max_steps=True)
    def test_unsupported_ts_physics_and_unchecked_state_are_refused(self):
        settings=dict(task='ts',multiplicity=1,stability=dict(mode='internal_external'));self.assertIsNotNone(normalize_options(settings,4)['ts'])
        for extra in [dict(stability={}),dict(fields=dict(kinds=['density'])),dict(solvent=dict(model='IEF-PCM')),dict(internal_constraints=[1]),dict(multiplicity=3),dict(ts=dict(trust_bohr=.4,max_trust_bohr=.1))]:
            with self.assertRaises(ValueError):normalize_options(dict(settings,**extra),4)
    def fixture(self):
        from test_research_validation import NativeResultValidation
        r=NativeResultValidation().fixture();r['atoms'][1]['z']=2*.52917721092;r['frequencies']=[-700.];r['normal_modes']=[dict(frequency_cm1=-700.,displacements=[[0,0,1],[0,0,-1]],reduced_mass_amu=1.)];r['scf_stability']=dict(kind='molcpmpass_scf_stability',schema_version=1,requested_mode='internal_external',internal_stable=True,external_stable=True,reference_unchanged=True,requested_checks_passed=True,reference_energy_hartree=-1.);points=[[0,0,0],[0,0,2.]];r['saddle_optimization']=dict(kind='molcpmpass_saddle_optimization',schema_version=1,converged=True,final_hessian_first_order_verified=True,energy_hartree=-1.,coordinates_bohr=points,final_frequencies_cm1=[-700.],max_gradient_hartree_bohr=0.,settings=dict(gradient_tolerance_hartree_bohr=1e-5),trajectory=[dict(coordinates_bohr=points,energy_hartree=-1.)]);return r
    def test_saddle_ingestion_requires_matching_geometry_curvature_and_trajectory(self):
        import copy
        from czy_workbench.electronic_results import validate_result
        r=self.fixture();validate_result(r,2)
        for key,value in [('coordinates_bohr',[[0,0,0],[0,0,3.]]),('trajectory',[]),('converged',False),('final_hessian_first_order_verified',False),('final_frequencies_cm1',[700.]),('max_gradient_hartree_bohr',.001)]:
            v=copy.deepcopy(r);v['saddle_optimization'][key]=value
            with self.subTest(key=key),self.assertRaises(ValueError):validate_result(v,2)
    def test_saddle_preview_cannot_supply_inconsistent_intermediate_images(self):
        from czy_workbench.electronic_results import validate_result
        r=self.fixture();r['saddle_optimization']['trajectory'][0]['coordinates_bohr']=[[0,0,0]]
        with self.assertRaises(ValueError):validate_result(r,2)
if __name__=='__main__':unittest.main()
