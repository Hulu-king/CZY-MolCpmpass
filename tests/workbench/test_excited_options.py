"""Response/NTO scientific scope and range-separated method boundaries."""
import unittest
from czy_workbench.electronic_options import normalize_options
from czy_workbench.molecular_quantum import build_input

class ExcitedOptions(unittest.TestCase):
    def test_full_td_solvent_wrong_state_or_wrong_task_nto_refused(self):
        base=dict(task='excited',multiplicity=1,excited=dict(method='TDA',states=3,nto=True))
        for change in [dict(task='sp'),dict(solvent=dict(model='IEF-PCM')),dict(excited=dict(method='TD',states=3,nto=True)),dict(excited=dict(nto=True,nto_state=4,states=3)),dict(excited=dict(nto=1))]:
            with self.subTest(change=change),self.assertRaises(ValueError):normalize_options(dict(base,**change),3)
    def test_solver_parameters_are_typed_and_unknown_fields_are_not_ignored(self):
        for excited in [dict(solver='unknown'),dict(tolerance=True),dict(tolerance=float('nan')),dict(max_cycles=0),dict(max_cycles=True),dict(nto_pairs=4),dict(unknown_property='NMR')]:
            with self.subTest(excited=excited),self.assertRaises(ValueError):normalize_options(dict(excited=excited),3)
    def test_dense_pcm_or_triplet_not_silently_projected_as_gas_singlet(self):
        for patch in [dict(solvent=dict(model='C-PCM')),dict(excited=dict(solver='dense',spin='triplet'))]:
            q=dict(task='excited',multiplicity=1,excited=dict(solver='dense'));q.update(patch)
            with self.assertRaises(ValueError):normalize_options(q,3)
    def test_volume_preflight_matches_actual_source_export_limit(self):
        with self.assertRaisesRegex(ValueError,'256MiB'):normalize_options(dict(task='excited',multiplicity=1,excited=dict(nto=True,nto_pairs=3),fields=dict(kinds=['density','esp','homo','lumo','orbital'],orbital_indices=list(range(1,13)),grid=100)),3)
    def test_new_functionals_are_explicitly_bounded_to_verified_tasks(self):
        atoms=[dict(element='H',x=0.,y=0.,z=z) for z in [0.,.74]]
        for method in ['CAM-B3LYP','WB97X']:
            for task in ['sp','excited']:
                settings=dict(engine='pyscf',task=task,method=method,basis='cc-pvdz',charge=0,multiplicity=1);self.assertEqual(build_input(atoms,settings)['metadata']['method'],method)
            for patch in [dict(task='freq'),dict(task='opt'),dict(task='irc'),dict(solvent=dict(model='IEF-PCM')),dict(multiplicity=3)]:
                q=dict(engine='pyscf',task='sp',method=method,basis='cc-pvdz',charge=0,multiplicity=1);q.update(patch)
                with self.subTest(method=method,patch=patch),self.assertRaises(ValueError):build_input(atoms,q)
if __name__=='__main__':unittest.main()
