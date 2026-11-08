"""TDA pair algebra, AO metric, state binding and explicit unsupported-physics refusal."""
import copy,unittest
import numpy as np
from czy_workbench.electronic_nto import decompose,validate

class NTOContracts(unittest.TestCase):
    def fixture(self,pairs=2):
        rng=np.random.default_rng(5123);q,_=np.linalg.qr(rng.normal(size=(6,6)));a=rng.normal(size=(6,6));s=a@a.T+np.eye(6);c=np.linalg.solve(np.linalg.cholesky(s).T,q);x=np.array([[.3,.2,.1,.15],[.1,.4,.12,.05]]);x*=np.sqrt(.5)/np.linalg.norm(x);v=decompose(x,0,c[:,:2],c[:,2:],s,pairs);v.update(state=1,spin='singlet',energy_ev=5.);states=[dict(spin='singlet',energy_ev=5.)];fields=[dict(kind='nto',nto_pair=p+1,nto_role=r,nto_state=1,nto_weight=v['weights'][p],orbital_index_one_based=None) for p in range(pairs) for r in ['hole','particle']];return v,states,fields
    def test_full_transition_reconstruction_and_ao_orthogonality(self):
        v,states,fields=self.fixture();self.assertLess(v['full_svd_reconstruction_error'],1e-12);self.assertLess(v['reference_ao_orthogonality_error'],1e-12);self.assertAlmostEqual(sum(v['weights']),1.);validate(v,6,states,fields)
    def test_pair_weights_are_not_molecular_orbital_occupations(self):
        v,_,fields=self.fixture();self.assertFalse(v['scientifically_validated']);self.assertTrue(all(f['orbital_index_one_based'] is None for f in fields));self.assertIn('not electron populations',v['definition'])
    def test_tdhf_y_is_never_discarded(self):
        with self.assertRaisesRegex(ValueError,'去激发'):decompose(np.sqrt(.5)*np.ones((1,1)),np.array([[.01]]),np.eye(2)[:,:1],np.eye(2)[:,1:],np.eye(2),1)
    def test_wrong_restricted_tda_normalization_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'归一化'):decompose(np.ones((1,1)),0,np.eye(2)[:,:1],np.eye(2)[:,1:],np.eye(2),1)
    def test_rank_and_zero_weight_pairs_rejected(self):
        for pairs in [0,True,3]:
            with self.assertRaises(ValueError):decompose(np.array([[np.sqrt(.5),0.]]),0,np.eye(3)[:,:1],np.eye(3)[:,1:],np.eye(3),pairs)
        with self.assertRaisesRegex(ValueError,'权重'):decompose(np.diag([np.sqrt(.5),0.]),0,np.eye(4)[:,:2],np.eye(4)[:,2:],np.eye(4),2)
    def test_nonfinite_complex_or_wrong_ao_metric_rejected(self):
        for x,s in [(np.array([[np.nan]]),np.eye(2)),(np.array([[1j*np.sqrt(.5)]]),np.eye(2)),(np.array([[np.sqrt(.5)]]),2*np.eye(2))]:
            with self.assertRaises(ValueError):decompose(x,0,np.eye(2)[:,:1],np.eye(2)[:,1:],s,1)
    def test_complete_degenerate_pairs_allow_coupled_rotations(self):
        v=decompose(np.eye(2)*.5,0,np.eye(4)[:,:2],np.eye(4)[:,2:],np.eye(4),2);v.update(state=1,spin='singlet',energy_ev=5.);rotation=np.array([[.6,-.8],[.8,.6]])
        for key in ['hole_coefficients_ao','particle_coefficients_ao']:v[key]=(np.array(v[key])@rotation).tolist()
        fields=[dict(kind='nto',nto_pair=p+1,nto_role=r,nto_state=1,nto_weight=v['weights'][p],orbital_index_one_based=None) for p in range(2) for r in ['hole','particle']];validate(v,4,[dict(spin='singlet',energy_ev=5.)],fields)
    def test_tampered_weights_coefficients_and_reference_metric_rejected(self):
        for key in ['weights','normalized_x','hole_coefficients_ao','particle_coefficients_ao','ao_overlap']:
            v,states,fields=self.fixture();a=np.array(v[key]);a.flat[0]+=.1;v[key]=a.tolist()
            with self.subTest(key=key),self.assertRaises(ValueError):validate(v,6,states,fields)
    def test_wrong_state_spin_or_diagnostic_cannot_relabel_nto(self):
        for patch in [dict(state=2),dict(state=True),dict(spin='triplet'),dict(energy_ev=6.),dict(y_norm=.1),dict(full_svd_reconstruction_error=.01),dict(scientifically_validated=True)]:
            v,states,fields=self.fixture();v.update(patch)
            with self.subTest(patch=patch),self.assertRaises(ValueError):validate(v,6,states,fields)
    def test_cube_roles_state_weight_and_completeness_are_bound(self):
        for patch in [dict(nto_pair=3),dict(nto_role='electron_density'),dict(nto_state=2),dict(nto_weight=.5),dict(orbital_index_one_based=1)]:
            v,states,fields=self.fixture();fields[0].update(patch)
            with self.subTest(patch=patch),self.assertRaises(ValueError):validate(v,6,states,fields)
        v,states,fields=self.fixture()
        with self.assertRaises(ValueError):validate(v,6,states,fields[:-1])
    def test_booleans_cannot_impersonate_unit_weight_state_or_energy(self):
        v=decompose(np.array([[np.sqrt(.5)]]),0,np.eye(2)[:,:1],np.eye(2)[:,1:],np.eye(2),1);v.update(state=1,spin='singlet',energy_ev=1.);states=[dict(spin='singlet',energy_ev=1.)];fields=[dict(kind='nto',nto_state=1,nto_pair=1,nto_role=r,nto_weight=1.,orbital_index_one_based=None) for r in ['hole','particle']]
        for key in ['nto_state','nto_weight']:
            changed=copy.deepcopy(fields);changed[0][key]=True
            with self.assertRaises(ValueError):validate(v,2,states,changed)
        v['energy_ev']=True
        with self.assertRaises(ValueError):validate(v,2,states,fields)
if __name__=='__main__':unittest.main()
