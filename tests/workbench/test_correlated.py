"""Post-HF scientific state boundaries, energy accounting, source custody and portable comparisons."""
import copy,hashlib,json,tempfile,unittest
from pathlib import Path
from czy_workbench.correlated import normalize,validate,read_result,export_result,compare,read_comparison,HARTREE_KJMOL

class CorrelatedContracts(unittest.TestCase):
    def request(self):return dict(atoms=[dict(element='H',x=0.,y=0.,z=z,atom_id=str(i)) for i,z in enumerate([0.,.74])],settings=dict(method='MP2',basis='cc-pvdz',charge=0,multiplicity=1))
    def fixture(self,folder=None,method='MP2'):
        q=self.request();q['settings']['method']=method;q=normalize(q);artifacts=[]
        for name in ['pyscf.log','reference.chk','stability.json','amplitudes.npz','methods.json']:
            raw=('Isolated test artifact '+name+'\n').encode()
            if folder:(folder/name).write_bytes(raw)
            artifacts.append(dict(path=name,sha256=hashlib.sha256(raw).hexdigest(),size_bytes=len(raw)))
        r=dict(kind='molcpmpass_correlated_single_point',schema_version=1,normal=True,request=q,method=method,basis='cc-pvdz',atoms=q['atoms'],atom_ids=['0','1'],charge=0,multiplicity=1,coordinate_unit='angstrom',energy_unit='hartree',reference_method='RHF',reference_energy_hartree=-1.,correlation_energy_hartree=-.1,perturbative_triples_hartree=0.,energy_hartree=-1.1,correlated_electrons=2,reference_electrons=2,basis_functions=2,occupied_orbitals=1,virtual_orbitals=1,frozen_core_orbitals=0,masses_amu=[1.,1.],scf_converged=True,scf_stability=dict(kind='molcpmpass_scf_stability',schema_version=1,requested_mode='internal_external',internal_stable=True,external_stable=True,reference_unchanged=True,requested_checks_passed=True,reference_energy_hartree=-1.),reference_gap_hartree=.5,convergence=dict(iterative=False,converged=None),diagnostics=dict(t2_frobenius_norm=.1),iterations=[],artifacts=artifacts,geometry_optimized=False,derivatives_computed=False,properties_computed=False)
        r['engine_identity']=dict(pyscf='test',numpy='test',scipy='test',h5py='test',threads=2,correlated_backend_sha256='0'*64)
        if method!='MP2':r.update(convergence=dict(iterative=True,converged=True,cycles=12,energy_tolerance_hartree=1e-10,amplitude_tolerance=1e-8),diagnostics=dict(t2_frobenius_norm=.1,t1_diagnostic=.005))
        if folder:(folder/'result.json').write_text(json.dumps(r,indent=2)+'\n')
        return r
    def test_normalization_preserves_explicit_settings_without_mutating_input(self):
        q=self.request();before=copy.deepcopy(q);r=normalize(q);self.assertEqual(q,before);self.assertEqual(r['settings']['frozen_core_orbitals'],0)
    def test_open_shell_and_inconsistent_electrons_rejected(self):
        for patch in [dict(multiplicity=3),dict(multiplicity=True),dict(charge=1),dict(charge=False)]:
            q=self.request();q['settings'].update(patch)
            with self.assertRaises(ValueError):normalize(q)
    def test_extra_physics_is_not_silently_ignored(self):
        for key,value in [('solvent',dict(model='IEF-PCM')),('task','opt'),('internal_constraints',[])]:
            q=self.request();q['settings'][key]=value
            with self.assertRaises(ValueError):normalize(q)
    def test_resource_and_method_types_rejected(self):
        for patch in [dict(method='DFT'),dict(basis='../basis'),dict(frozen_core_orbitals=True),dict(max_cycles=0),dict(threads=65),dict(energy_tolerance=float('nan'))]:
            q=self.request();q['settings'].update(patch)
            with self.assertRaises(ValueError):normalize(q)
    def test_component_energy_accounting_and_nonfinite_values(self):
        for patch in [dict(energy_hartree=-1.2),dict(correlation_energy_hartree=float('nan')),dict(perturbative_triples_hartree=-.01)]:
            r=self.fixture();r.update(patch)
            with self.assertRaises(ValueError):validate(r)
    def test_explicitly_uncomputed_properties_cannot_be_relabelled(self):
        for key in ['geometry_optimized','derivatives_computed','properties_computed']:
            r=self.fixture();r[key]=True
            with self.assertRaises(ValueError):validate(r)
    def test_orbital_space_and_frozen_electrons_are_consistent(self):
        for patch in [dict(correlated_electrons=1),dict(reference_electrons=4),dict(virtual_orbitals=2),dict(frozen_core_orbitals=1),dict(masses_amu=[])]:
            r=self.fixture();r.update(patch)
            with self.assertRaises(ValueError):validate(r)
    def test_failed_or_changed_reference_not_accepted(self):
        for patch in [dict(requested_checks_passed=False,external_stable=False),dict(reference_energy_hartree=-2.),dict(reference_unchanged=False)]:
            r=self.fixture();r['scf_stability'].update(patch)
            with self.assertRaises(ValueError):validate(r)
        r=self.fixture();r['scf_stability'].update(requested_mode='internal',external_stable=None)
        with self.assertRaises(ValueError):validate(r)
    def test_missing_or_incompatible_execution_identity_refused(self):
        for identity in [None,{},dict(self.fixture()['engine_identity'],threads=8),dict(self.fixture()['engine_identity'],correlated_backend_sha256='invented')]:
            r=self.fixture();r['engine_identity']=identity
            with self.assertRaises(ValueError):validate(r)
    def test_mp2_does_not_fabricate_iterative_convergence(self):
        r=self.fixture();validate(r);r['convergence']=dict(iterative=True,converged=True)
        with self.assertRaises(ValueError):validate(r)
    def test_ccsd_requires_its_actual_convergence_conditions(self):
        for patch in [dict(converged=False),dict(cycles=0),dict(energy_tolerance_hartree=1e-6)]:
            r=self.fixture(method='CCSD');r['convergence'].update(patch)
            with self.assertRaises(ValueError):validate(r)
    def test_artifact_paths_size_and_duplicates_rejected(self):
        for patch in [dict(path='../reference.chk'),dict(path='unknown'),dict(size_bytes=10**12),dict(sha256='not-a-hash')]:
            r=self.fixture();r['artifacts'][0].update(patch)
            with self.assertRaises(ValueError):validate(r)
        r=self.fixture();r['artifacts'].append(r['artifacts'][0])
        with self.assertRaises(ValueError):validate(r)
    def test_partial_read_preserves_numbers_but_complete_export_refuses(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);self.fixture(root);(root/'amplitudes.npz').unlink();r=read_result(root/'result.json');self.assertEqual(r['missing_artifacts'],['amplitudes.npz'])
            with self.assertRaises(ValueError):export_result(r,root/'export')
            self.assertFalse((root/'export').exists())
    def test_artifact_changes_and_external_symlinks_refused(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);self.fixture(root);(root/'reference.chk').write_bytes(b'changed')
            with self.assertRaises(ValueError):read_result(root/'result.json')
            self.fixture(root);(root/'reference.chk').unlink();(root/'reference.chk').symlink_to(root/'pyscf.log')
            with self.assertRaises(ValueError):read_result(root/'result.json')
    def test_portable_export_has_identical_bytes_and_never_overwrites(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);self.fixture(root);r=read_result(root/'result.json');target=export_result(r,root/'export');copied=read_result(target/'correlated_result.json');self.assertFalse(copied['missing_artifacts']);self.assertEqual((root/'result.json').read_bytes(),(target/'correlated_result.json').read_bytes())
            with self.assertRaises(FileExistsError):export_result(r,target)
    def test_changed_result_refuses_old_source_export(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);self.fixture(root);r=read_result(root/'result.json');p=root/'result.json';p.write_bytes(p.read_bytes()+b'\n')
            with self.assertRaises(ValueError):export_result(r,root/'export')
            self.assertFalse((root/'export').exists())
    def test_comparison_energy_sign_and_units(self):
        first=self.fixture();second=copy.deepcopy(first);second['correlation_energy_hartree']+=.001;second['energy_hartree']+=.001;r=compare(first,second);self.assertAlmostEqual(r['difference_kj_mol'],.001*HARTREE_KJMOL);self.assertAlmostEqual(compare(second,first)['difference_hartree'],-.001)
    def test_comparison_incompatible_method_basis_or_core_refused(self):
        first=self.fixture()
        for second in [self.fixture(method='CCSD')]:
            with self.assertRaises(ValueError):compare(first,second)
        second=copy.deepcopy(first);second['basis']=second['request']['settings']['basis']='def2-svp'
        with self.assertRaises(ValueError):compare(first,second)
    def test_reordered_identities_do_not_invent_an_atom_mapping(self):
        first=self.fixture();second=copy.deepcopy(first);second['atoms']=second['request']['atoms']=list(reversed(second['atoms']));second['atom_ids']=['1','0'];self.assertIn('Atom mapping',compare(first,second)['scope'])
    def portable_comparison(self,root):
        values=[]
        for name in ['first','second']:
            folder=root/name;folder.mkdir();self.fixture(folder);values.append(read_result(folder/'result.json'))
            (folder/'correlated_result.json').write_bytes((folder/'result.json').read_bytes())
        result=dict(compare(*values),portable_sources=['first/correlated_result.json','second/correlated_result.json']);path=root/'energy-difference.json';path.write_text(json.dumps(result));return path,result
    def test_portable_comparison_recomputes_sources_and_retains_hash(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);path,value=self.portable_comparison(root);result=read_comparison(path)
            self.assertEqual(result['comparison']['difference_hartree'],0.);self.assertEqual(result['imported_source']['sha256'],hashlib.sha256(path.read_bytes()).hexdigest());self.assertEqual(len(result['values']),2)
    def test_comparison_reopens_after_bundle_relocation(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);bundle=root/'original';bundle.mkdir();path,_=self.portable_comparison(bundle);moved=root/'moved';bundle.rename(moved);result=read_comparison(moved/path.name)
            self.assertEqual(result['comparison']['difference_hartree'],0.);self.assertTrue(all(Path(v['source']).is_relative_to(moved) for v in result['values']))
    def test_portable_comparison_rejects_changed_report_or_source(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);path,value=self.portable_comparison(root)
            for patch in [dict(difference_hartree=1.),dict(difference_kj_mol=float('inf')),dict(conditions={}),dict(source_results=[{},{}]),dict(source_results=[None,None]),dict(portable_sources=['../first/result.json','second/correlated_result.json'])]:
                path.write_text(json.dumps(dict(value,**patch)))
                with self.assertRaises(ValueError):read_comparison(path)
            path.write_text(json.dumps(value));source=root/'first'/'correlated_result.json';source.write_bytes(source.read_bytes()+b'\n')
            with self.assertRaises(ValueError):read_comparison(path)
    def test_portable_comparison_refuses_external_directory_symlink(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);bundle=root/'bundle';bundle.mkdir();path,value=self.portable_comparison(bundle);(bundle/'first').rename(root/'outside');(bundle/'first').symlink_to(root/'outside',target_is_directory=True)
            with self.assertRaises(ValueError):read_comparison(path)
    def test_malformed_source_shapes_raise_controlled_errors(self):
        for field,value in [('artifacts',[None]*5),('convergence',[])]:
            r=self.fixture();r[field]=value
            with self.assertRaises(ValueError):validate(r)
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'comparison.json';path.write_text('[]')
            with self.assertRaises(ValueError):read_comparison(path)
if __name__=='__main__':unittest.main()
