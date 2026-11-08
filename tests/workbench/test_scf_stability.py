import copy,unittest
from czy_workbench.electronic_options import normalize_options
from czy_workbench.electronic_stability import validate
from czy_workbench.molecular_quantum import build_input

class StabilityContracts(unittest.TestCase):
    def sample(self):return dict(kind='molcpmpass_scf_stability',schema_version=1,requested_mode='internal',internal_stable=True,external_stable=None,reference_unchanged=True,requested_checks_passed=True,reference_energy_hartree=-1.)
    def test_disabled_is_not_a_pass(self):
        self.assertEqual(normalize_options({'task':'sp'},2)['stability']['mode'],'none')
    def test_unchecked_external_is_none(self):
        r=self.sample();validate(r,-1.);r['external_stable']=True
        with self.assertRaises(ValueError):validate(r,-1.)
    def test_external_false_cannot_be_marked_passed(self):
        r=self.sample();r.update(requested_mode='internal_external',external_stable=False)
        with self.assertRaises(ValueError):validate(r)
        r['requested_checks_passed']=False;validate(r)
    def test_reference_energy_must_match(self):
        with self.assertRaises(ValueError):validate(self.sample(),-.9)
    def test_nonboolean_unknown_and_mutated_source_rejected(self):
        for key,value in [('internal_stable',None),('requested_checks_passed',1),('reference_unchanged',False),('reference_energy_hartree',float('nan'))]:
            r=self.sample();r[key]=value
            with self.assertRaises(ValueError):validate(r)
    def test_unsupported_physical_combinations_not_silently_ignored(self):
        settings=dict(task='sp',multiplicity=1,stability={'mode':'internal_external'})
        for extra in [dict(multiplicity=3),dict(solvent={'model':'IEF-PCM'})]:
            with self.assertRaises(ValueError):normalize_options(dict(settings,**extra),2)
    def test_other_engines_cannot_drop_the_request(self):
        atoms=[dict(element='H',x=0,y=0,z=0),dict(element='H',x=0,y=0,z=.74)]
        for engine in ['cp2k','gaussian','orca']:
            with self.assertRaises(ValueError):build_input(atoms,dict(engine=engine,task='sp',charge=0,multiplicity=1,method='HF',basis='sto-3g',stability={'mode':'internal'}))
    def test_tolerance_and_root_types(self):
        for setting in [{'mode':'invented'},{'nroots':True},{'tolerance':0},{'nroots':11}]:
            with self.assertRaises(ValueError):normalize_options(dict(task='sp',multiplicity=1,stability=setting),2)
    def test_failed_checked_reference_is_ineligible_for_rrho(self):
        from czy_workbench.thermochemistry import calculate
        source=dict(engine='PySCF',normal=True,scf_converged=True,stationary_geometry=True,scf_stability=dict(requested_checks_passed=False))
        with self.assertRaisesRegex(ValueError,'稳定性'):calculate(source,temperature_kelvin=298.15,pressure_pascal=100000,symmetry_number=1)
    def test_explicit_grid_is_preserved_and_unsupported_engines_cannot_drop_it(self):
        import json
        atoms=[dict(element='H',x=0,y=0,z=0),dict(element='H',x=0,y=0,z=.74)];settings=dict(engine='pyscf',task='sp',charge=0,multiplicity=1,method='PBE0',basis='sto-3g',dft_grid_level=5);value=build_input(atoms,settings);self.assertEqual(json.loads(value['text'])['settings']['dft_grid_level'],5)
        for grid in [True,0,8,'5']:
            with self.assertRaises(ValueError):normalize_options(dict(settings,dft_grid_level=grid),2)
        for engine in ['cp2k','orca','gaussian']:
            with self.assertRaises(ValueError):build_input(atoms,dict(settings,engine=engine))
if __name__=='__main__':unittest.main()
