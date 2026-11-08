"""Scientific-file/transform invariants; run with the isolated chemistry Python."""
import copy,json,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
import numpy as np
from ase import Atoms
from ase.constraints import FixCartesian,FixAtoms
from ase.io import write
from czy_workbench.materials import execute,from_atoms,to_atoms,transform,read_structure,export_structure,validate
from czy_workbench.periodic_convergence import specification,summarize
from czy_workbench.periodic_analysis import band_plot_sections

class PeriodicContracts(unittest.TestCase):
    def model(self):return execute(dict(action='example',example='silicon'))['document']
    def test_non_diagonal_supercell_preserves_parent_translation_and_fixed_direction(self):
        d=self.model();a=to_atoms(d);a.set_constraint(FixCartesian(0,mask=[True,False,True]));d=from_atoms(a,ids=d['atom_ids']);q=transform(d,'supercell',dict(matrix=[[2,1,0],[0,1,0],[0,0,1]]));self.assertEqual(len(q['symbols']),4);self.assertEqual(len(set(q['atom_ids'])),4);self.assertEqual(q['site_constraints'][0]['kwargs']['mask'],[True,False,True]);self.assertEqual(len(q['site_constraints'][0]['kwargs']['a']),2)
    def test_vacancy_reindexes_remaining_fixed_site_without_reassigning_identity(self):
        d=self.model();a=to_atoms(d);a.set_constraint(FixAtoms(indices=[1]));d=from_atoms(a,ids=d['atom_ids']);q=transform(d,'vacancy',dict(atom_ids=[d['atom_ids'][0]]));self.assertEqual(q['atom_ids'],[d['atom_ids'][1]]);self.assertEqual(q['site_constraints'][0]['kwargs']['indices'],[0])
    def test_lattice_edit_has_explicit_fractional_vs_cartesian_semantics(self):
        d=self.model();new=(np.array(d['lattice_angstrom'])*1.1).tolist();fractional=transform(d,'lattice',dict(lattice_angstrom=new,preserve='fractional'));cartesian=transform(d,'lattice',dict(lattice_angstrom=new,preserve='cartesian'));self.assertTrue(np.allclose(fractional['fractional_coordinates'],d['fractional_coordinates']));self.assertTrue(np.allclose(to_atoms(cartesian).positions,to_atoms(d).positions));self.assertFalse(np.allclose(to_atoms(fractional).positions,to_atoms(d).positions))
    def test_substitution_changes_default_mass_and_preserves_identity(self):
        d=self.model();q=transform(d,'substitute',dict(atom_ids=[d['atom_ids'][0]],element='C'));self.assertEqual(q['atom_ids'],d['atom_ids']);self.assertLess(q['masses_amu'][0],13.);self.assertEqual(q['masses_amu'][1],d['masses_amu'][1])
    def test_cif_roundtrip_receipt_restores_nonperiodic_axis_mass_and_constraints(self):
        a=Atoms('Cu2',positions=[[0,0,2],[1.8,1.8,2]],cell=[3.6,3.6,10],pbc=[True,True,False]);a.set_masses([63.,65.]);a.set_constraint(FixAtoms(indices=[1]));d=from_atoms(a,ids=['site-one','site-two'])
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'surface.cif';export_structure(d,p);q=read_structure(p);self.assertEqual(q['pbc'],d['pbc']);self.assertEqual(q['masses_amu'],d['masses_amu']);self.assertEqual(q['atom_ids'],d['atom_ids']);self.assertEqual(q['site_constraints'],d['site_constraints'])
    def test_modified_export_cannot_inherit_source_identity(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'model.cif';export_structure(self.model(),p);p.write_text(p.read_text()+'\n# changed\n')
            with self.assertRaisesRegex(ValueError,'来源记录'):read_structure(p)
    def test_disordered_or_partially_occupied_site_is_not_silently_selected(self):
        a=to_atoms(self.model());a.info['occupancy']={'0':{'Si':.5,'C':.5}}
        with self.assertRaisesRegex(ValueError,'占据'):from_atoms(a)
    def test_multiple_frames_require_explicit_selection(self):
        a=to_atoms(self.model());b=a.copy();b.positions[0,0]+=.1
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'frames.extxyz';write(p,[a,b]);
            with self.assertRaisesRegex(ValueError,'模型'):read_structure(p)
            self.assertAlmostEqual(to_atoms(read_structure(p,index=1)).positions[0,0],b.positions[0,0])
    def test_native_drafts_and_nondefault_periodic_state_survive(self):
        d=self.model();d['calculation_draft']=dict(task='convergence',convergence_levels='41,41,41;61,61,61;81,81,81');d['lattice_editor_draft']='unapplied'
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'native.json';p.write_text(json.dumps(d));q=read_structure(p);self.assertEqual(q['atom_ids'],d['atom_ids']);self.assertEqual(q['calculation_draft'],d['calculation_draft']);self.assertEqual(q['lattice_editor_draft'],'unapplied')
    def test_nonrefining_and_overlarge_studies_are_rejected_before_jobs(self):
        for levels,axis in [([[41]*3,[31]*3,[61]*3],'fft'),([[41]*3]*3,'fft'),([[1]*3,[2]*3,[4]*3],'k')]:
            with self.subTest(levels=levels),self.assertRaises(ValueError):specification(dict(convergence_axis=axis,convergence_levels=levels))
    def test_false_final_plateau_does_not_erase_penultimate_energy_error(self):
        result=summarize([dict(energy_ev=x) for x in [1.,1.1,1.100001]],2,1.);self.assertFalse(result['passed']);self.assertTrue(summarize([dict(energy_ev=x) for x in [1.,1.000001,1.000002]],2,1.)['passed'])
    def test_reciprocal_plot_does_not_join_disconnected_branches(self):
        path=dict(axis_inverse_angstrom=[0,1,1,2],scaled_kpoints=[[0,0,0],[.5,0,0],[0,.5,0],[0,0,0]],tick_positions_inverse_angstrom=[0,1,1,2],labels=['G','K','U','G']);q=band_plot_sections(path);self.assertEqual(q['segments'],[(0,2),(2,4)]);self.assertEqual(q['labels'],['Γ','K|U','Γ'])

if __name__=='__main__':unittest.main()
