"""Fragment identity, spin coupling, counterpoise roles, units and import integrity."""
import copy,json,sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from czy_workbench.interactions import normalize,validate_result,HARTREE_KJMOL,HARTREE_EV
from czy_workbench.molecular_interactions import atom_indices
class FragmentContracts(unittest.TestCase):
    def request(self):return dict(atoms=[dict(element='H',x=0.,y=0.,z=z,atom_id=i) for i,z in [('a',0.),('b',.74)]],settings=dict(engine='pyscf',task='interaction',method='HF',basis='sto-3g',threads=2,charge=0,multiplicity=1),fragments=[dict(name='A',atom_ids=['a'],charge=0,multiplicity=2),dict(name='B',atom_ids=['b'],charge=0,multiplicity=2)])
    def result(self):
        q=self.request();rows=[]
        def point(name,energy,real,ghost,nuclear,basis,multiplicity):return dict(name=name,energy_hartree=energy,reference_energy_hartree=energy,correlation_energy_hartree=0.,scf_converged=True,charge=0,multiplicity=multiplicity,real_atom_ids=real,ghost_atom_ids=ghost,basis_functions=basis,electrons=sum(nuclear),nuclear_charges=nuclear,path=name+'/point.json',sha256='0'*64)
        rows=[point('complex',-1.1,['a','b'],[],[1,1],2,1),point('fragment-01-own',-.45,['a'],[],[1],1,2),point('fragment-01-ghost',-.5,['a'],['b'],[1,0],2,2),point('fragment-02-own',-.45,['b'],[],[1],1,2),point('fragment-02-ghost',-.5,['b'],['a'],[0,1],2,2)];unc=-1.1+.9;cp=-1.1+1.;bsse=cp-unc
        return dict(kind='molcpmpass_interaction',schema_version=1,normal=True,request=q,points=rows,complex_energy_hartree=-1.1,fragments=[dict(definition=d,own_basis_energy_hartree=-.45,full_basis_energy_hartree=-.5,own_point=f'fragment-{i+1:02d}-own',ghost_point=f'fragment-{i+1:02d}-ghost') for i,d in enumerate(q['fragments'])],uncorrected_interaction_hartree=unc,counterpoise_interaction_hartree=cp,bsse_correction_hartree=bsse,uncorrected_interaction_kj_per_mol=unc*HARTREE_KJMOL,counterpoise_interaction_kj_per_mol=cp*HARTREE_KJMOL,counterpoise_interaction_ev=cp*HARTREE_EV,bsse_correction_kj_per_mol=bsse*HARTREE_KJMOL)
    def test_two_doublet_fragments_can_form_singlet_or_triplet(self):
        q=self.request();normalize(q);q['settings']['multiplicity']=3;normalize(q)
    def test_overlapping_or_missing_fragment_membership_rejected(self):
        for selected in [['a'],[]]:
            q=self.request();q['fragments'][1]['atom_ids']=selected
            with self.subTest(selected=selected),self.assertRaises(ValueError):normalize(q)
    def test_charge_cannot_disappear_between_fragment_and_complex(self):
        q=self.request();q['settings'].update(charge=1,multiplicity=2)
        with self.assertRaisesRegex(ValueError,'电荷'):normalize(q)
    def test_incompatible_spin_coupling_is_rejected_before_calculation(self):
        q=self.request();q['settings']['multiplicity']=5
        with self.assertRaises(ValueError):normalize(q)
    def test_mp2_does_not_silently_use_closed_shell_formula_for_open_fragments(self):
        q=self.request();q['settings']['method']='MP2'
        with self.assertRaisesRegex(ValueError,'闭壳层'):normalize(q)
    def test_unsupported_solvent_or_constraints_cannot_be_silently_ignored(self):
        for setting in [('solvent',dict(model='IEF-PCM')),('internal_constraints',[])]:
            q=self.request();q['settings'][setting[0]]=setting[1]
            with self.subTest(setting=setting),self.assertRaises(ValueError):normalize(q)
    def test_one_based_range_parser_cannot_duplicate_or_allocate_outside_source(self):
        self.assertEqual(atom_indices('1-3,5',5),[0,1,2,4])
        for value in ['0','1-999999999','3-1','1,1','1.5']:
            with self.subTest(value=value),self.assertRaises(ValueError):atom_indices(value,5)
    def test_counterpoise_energy_identity_and_units_are_checked_together(self):
        r=self.result();validate_result(r);r['counterpoise_interaction_kj_per_mol']+=1
        with self.assertRaisesRegex(ValueError,'单位'):validate_result(r)
    def test_dropping_ghost_basis_or_adding_ghost_nuclear_charge_is_rejected(self):
        for changes in [dict(basis_functions=1),dict(nuclear_charges=[1,1]),dict(electrons=2)]:
            r=self.result();r['points'][2].update(changes)
            with self.subTest(changes=changes),self.assertRaises(ValueError):validate_result(r)
    def test_relabeling_or_traversing_point_files_is_rejected(self):
        r=self.result();r['points'][2]['path']='../elsewhere.json'
        with self.assertRaises(ValueError):validate_result(r)
    def test_failed_scf_is_not_hidden_by_an_outer_normal_flag(self):
        r=self.result();r['points'][3]['scf_converged']=False
        with self.assertRaises(ValueError):validate_result(r)
    def test_changing_fragment_reference_energy_is_not_silently_accepted(self):
        r=self.result();r['points'][3]['reference_energy_hartree']+=.01
        with self.assertRaises(ValueError):validate_result(r)
if __name__=='__main__':unittest.main()
