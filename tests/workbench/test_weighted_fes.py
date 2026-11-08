import copy,json,math,tempfile,unittest
from pathlib import Path
import numpy as np
from czy_workbench.weighted_fes import estimate,read_colvar,from_colvar

class WeightedFES(unittest.TestCase):
    def settings(self):return dict(lower=-4.,upper=4.,points=401,bandwidth=.2,kbt=1.,cv_unit='dimensionless',energy_unit='kBT',time_unit='reduced',blocks=4)
    def test_identical_samples_give_exact_gaussian_kernel(self):
        r=estimate(np.zeros(400),np.zeros(400),**self.settings());x=np.array(r['grid']);expected=.5*(x/.2)**2;expected-=expected.min();np.testing.assert_allclose(r['free_energy'],expected,atol=1e-12);self.assertAlmostEqual(r['weight_effective_samples'],400);self.assertAlmostEqual(r['grid_probability_mass'],1,places=10);self.assertEqual(max(r['block_standard_error']),0);self.assertFalse(r['scientifically_validated'])
    def test_constant_log_weight_shift_does_not_change_distribution(self):
        x=np.linspace(-2,2,400);w=np.sin(x);a=estimate(x,w,**self.settings());b=estimate(x,w+10000,**self.settings());np.testing.assert_allclose(a['free_energy'],b['free_energy'],atol=1e-10)
    def test_unit_conversion_scales_fes_and_uncertainty(self):
        x=np.linspace(-2,2,400);s=self.settings();s.update(energy_unit='kJ/mol',kbt=2.5);a=estimate(x,np.sin(x),**s);s.update(energy_unit='kcal/mol',kbt=2.5/4.184);b=estimate(x,np.sin(x),**s);np.testing.assert_allclose(np.array(a['free_energy'])/4.184,b['free_energy'],atol=1e-12);np.testing.assert_allclose(np.array(a['block_standard_error'])/4.184,b['block_standard_error'],atol=1e-12)
    def test_periodic_density_wraps_at_seam_and_normalizes(self):
        s=self.settings();s.update(lower=-math.pi,upper=math.pi,periodic=True,points=400);x=np.full(400,math.pi-.01);a=estimate(x,np.zeros(400),**s);b=estimate(x+2*math.pi,np.zeros(400),**s);np.testing.assert_allclose(a['free_energy'],b['free_energy'],atol=1e-10);self.assertAlmostEqual(a['grid_probability_mass'],1,places=10);self.assertGreater(a['density'][0],1)
    def test_effective_samples_detect_weight_collapse(self):
        w=np.full(400,-1000.);w[0]=0;r=estimate(np.zeros(400),w,**self.settings());self.assertAlmostEqual(r['weight_effective_samples'],1);self.assertTrue(r['warnings'])
    def test_nonfinite_or_incompatible_inputs_rejected(self):
        for values in [{'x':[float('nan')]*400,'log_weights':[0]*400},{'x':[0]*400,'log_weights':[0]*399}]:
            with self.assertRaises(ValueError):estimate(**values,**self.settings())
        for override in [dict(periodic='yes'),dict(bandwidth=0),dict(points=True),dict(kbt=2),dict(cv_unit=''),dict(blocks=20,points=10)]:
            with self.assertRaises(ValueError):estimate(np.zeros(400),np.zeros(400),**dict(self.settings(),**override))
    def test_colvar_headers_restart_units_and_source_are_explicit(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'COLVAR';text='#! FIELDS time x lw\n'+'\n'.join(f'{i} {math.sin(i)} 0' for i in range(400));p.write_text(text);r=from_colvar(p,cv_field='x',weight_field='lw',start=100,**self.settings());self.assertEqual(r['samples'],300);self.assertEqual(r['time_interval'],[100,399]);self.assertEqual(len(r['source_sha256']),64);json.dumps(r,allow_nan=False)
            p.write_text(text+'\n#! FIELDS time x lw\n')
            with self.assertRaises(ValueError):read_colvar(p)
            p.write_text(text+'\n0 1 0\n')
            with self.assertRaises(ValueError):read_colvar(p)
    def test_unselected_or_reused_columns_are_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'COLVAR';p.write_text('#! FIELDS time x\n'+'\n'.join(f'{i} 1' for i in range(100)))
            for cv,weight in [('time',None),('x','x'),('missing',None),('x','missing')]:
                with self.assertRaises(ValueError):from_colvar(p,cv_field=cv,weight_field=weight,**self.settings())
if __name__=='__main__':unittest.main()
