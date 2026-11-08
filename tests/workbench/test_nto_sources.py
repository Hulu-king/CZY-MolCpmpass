"""Exact and portable NTO result/cube custody; these fixtures are not science calculations."""
import copy,hashlib,json,tempfile,unittest
from pathlib import Path
import numpy as np
from czy_workbench.electronic_nto import decompose
from czy_workbench.nto_sources import export_nto,source_bytes

class NTOSourceContracts(unittest.TestCase):
    def fixture(self,root):
        n=decompose(np.array([[np.sqrt(.5)]]),0,np.eye(2)[:,:1],np.eye(2)[:,1:],np.eye(2),1);energy=.2*27.21138602;n.update(state=1,spin='singlet',energy_ev=energy);fields=[]
        for role in ['hole','particle']:
            path=root/(role+'.cube');path.write_bytes(b'Unit custody fixture; not a physical cube.\n');fields.append(dict(path=path.name,kind='nto',nto_state=1,nto_pair=1,nto_role=role,nto_weight=n['weights'][0],orbital_index_one_based=None,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),coordinate_unit='bohr',unit='bohr^-3/2',grid_shape=[20,20,20]))
        r=dict(kind='molcpmpass_electronic_result',method='HF',basis='fixture',atoms=[],charge=0,multiplicity=1,basis_functions=2,calculation=dict(task='excited'),engine_identity=dict(fixture=True),fields=fields,excited_states=dict(method='TDA',reference='HF',solvent_response='vacuum',nto=n,states=[dict(state=1,spin='singlet',converged=True,excitation_hartree=.2,energy_ev=energy,wavelength_nm=1239.8419739640717/energy,oscillator_strength_length=0.,transition_dipole_au=[0,0,0])]))
        r.update(schema_version=1,engine='PySCF',pyscf_version='test',normal=True,scf_converged=True,optimized=False,stationary_geometry=False,energy_unit='hartree',coordinate_unit='angstrom',frequency_unit='cm^-1',energy_hartree=-1.1,energies=[-1.1],atoms=[dict(element='H',x=0.,y=0.,z=z) for z in [0.,.74]],atom_ids=['0','1'],gradient_hartree_per_bohr=[[0.,0.,0.]]*2,mulliken_charges_e=[0.,0.],orbitals=[dict(spin='restricted',energy_unit='hartree',energies=[-.5,.3],occupations=[2.,0.])],frequencies=[],normal_modes=[])
        source=root/'result.json';source.write_text(json.dumps(r));r.update(source=str(source),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest());return r
    def test_exact_complete_export_and_readback(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);r=self.fixture(root);target=export_nto(r,root/'export');self.assertEqual((target/'electronic-source.json').read_bytes(),Path(r['source']).read_bytes());self.assertTrue((target/'nto-weights.csv').is_file());self.assertEqual(len(list(target.glob('*.cube'))),2);self.assertFalse(json.loads((target/'export-source.json').read_text())['scientifically_validated'])
            with self.assertRaises(FileExistsError):export_nto(r,target)
    def test_source_or_context_change_refuses_before_target_creation(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);r=self.fixture(root);changed=copy.deepcopy(r);changed['basis']='other'
            with self.assertRaises(ValueError):export_nto(changed,root/'export')
            self.assertFalse((root/'export').exists());Path(r['source']).write_bytes(Path(r['source']).read_bytes()+b'\n')
            with self.assertRaises(ValueError):source_bytes(r)
    def test_missing_changed_or_escaped_field_refuses_before_target_creation(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);r=self.fixture(root);(root/'hole.cube').write_bytes(b'changed')
            with self.assertRaises(ValueError):export_nto(r,root/'export')
            self.assertFalse((root/'export').exists())
    def test_sealed_snapshot_survives_original_change(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);r=self.fixture(root);sealed=root/'sealed.json';sealed.write_bytes(Path(r['source']).read_bytes());r['source_proof']=dict(snapshot_path=str(sealed),sha256=r['source_sha256']);Path(r['source']).write_text('Changed original fixture');target=export_nto(r,root/'export');self.assertEqual((target/'electronic-source.json').read_bytes(),sealed.read_bytes())
if __name__=='__main__':unittest.main()
