import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
import numpy as np
from czy_workbench.neb import band_forces,optimize_band

class NEB(unittest.TestCase):
    @staticmethod
    def evaluate(i,xyz):
        x,y,z=xyz[0];d=y-.5*(1-x*x)
        return (x*x-1)**2+5*d*d+z*z,np.array([[4*x*(x*x-1)+10*x*d,10*d,2*z]])

    def test_climbing_band_finds_known_curved_double_well_saddle(self):
        x=np.linspace(-1,1,7);initial=np.array([[[v,.2*np.sin(np.pi*i/6),.03*np.sin(np.pi*i/6)]] for i,v in enumerate(x)])
        positions=[];result=optimize_band(initial,self.evaluate,spring=1.,force_tolerance=1e-4,max_steps=1500,climb=True,callback=lambda x,r:positions.append(x))
        self.assertTrue(result['converged']);highest=np.array(result['positions'])[result['highest_image'],0]
        np.testing.assert_allclose(highest,[0,.5,0],atol=1e-4);self.assertAlmostEqual(1.,max(result['energies_ev']),places=6)
        for state in positions:np.testing.assert_array_equal(state[[0,-1]],initial[[0,-1]])
        for a,b in zip(positions,positions[1:]):self.assertLessEqual(float(np.linalg.norm((b-a)[1:-1],axis=-1).max()),.100000001)

    def test_climbing_reverses_parallel_force_and_removes_springs(self):
        positions=np.array([[[0.,0,0]],[[1.,0,0]],[[3.,0,0]]]);energy=[0,2,0];gradient=np.array([[[0.,0,0]],[[.4,.2,0]],[[0.,0,0]]])
        ordinary,_=band_forces(positions,energy,gradient,.1,False);climbing,_=band_forces(positions,energy,gradient,.1,True)
        np.testing.assert_allclose(ordinary[1,0],[.1,-.2,0]);np.testing.assert_allclose(climbing[1,0],[.4,-.2,0])

    def test_climbing_cannot_claim_convergence_on_a_monotonic_linear_path(self):
        initial=np.array([[[0.,0,0]],[[1.,0,0]],[[2.,0,0]]])
        result=optimize_band(initial,lambda i,x:(float(x[0,0]),np.array([[1.,0,0]])),max_steps=1,climb=True)
        self.assertFalse(result['converged']);self.assertTrue(result['climbing']);self.assertGreater(result['highest_max_physical_force_ev_per_angstrom'],.5)

    def test_invalid_nonfinite_and_degenerate_images_are_rejected(self):
        positions=np.zeros((3,1,3))
        with self.assertRaises(ValueError):band_forces(positions,[0,1,0],np.zeros_like(positions))
        positions[1,0,0]=1;positions[2,0,0]=2
        with self.assertRaises(ValueError):band_forces(positions,[0,float('nan'),0],np.zeros_like(positions))

    def test_projected_forces_are_rotation_covariant(self):
        x=np.array([[[-1.,0,0]],[[.1,.3,0]],[[1.,0,0]]]);values=[self.evaluate(i,p) for i,p in enumerate(x)];e=[v[0] for v in values];g=np.array([v[1] for v in values]);rotation=np.array([[0,-1,0],[1,0,0],[0,0,1]])
        before,_=band_forces(x,e,g,.3,True);after,_=band_forces(x@rotation,e,g@rotation,.3,True);np.testing.assert_allclose(after,before@rotation,atol=1e-12)

    def test_fire_stiff_transverse_mode_damps_velocity_before_acceleration(self):
        def evaluate(i,p):
            x,y,z=p[0];d=y-.5*(1-x*x)
            return (x*x-1)**2+150*d*d+z*z,np.array([[4*x*(x*x-1)+300*x*d,300*d,2*z]])
        initial=np.array([[[v,.2*np.sin(np.pi*i/6),0]] for i,v in enumerate(np.linspace(-1,1,7))])
        result=optimize_band(initial,evaluate,spring=1.,force_tolerance=1e-3,max_steps=1500)
        self.assertTrue(result['converged']);np.testing.assert_allclose(np.asarray(result['positions'])[result['highest_image'],0],[0,.5,0],atol=1e-3)

if __name__=='__main__':unittest.main()
