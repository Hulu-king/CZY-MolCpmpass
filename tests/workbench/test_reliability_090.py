"""v0.9.0 regression coverage; temporary workspaces, no research data or jobs."""
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from czy_workbench import core, research, records, safety, integration


class OutputChecks(unittest.TestCase):
    def finish(self,text,code=0,extra=None):
        with tempfile.TemporaryDirectory() as temp:
            rec=core.new_run(temp,'cp2k',sys.executable,[])
            folder=Path(rec['directory']);(folder/'cp2k.out').write_text(text)
            if extra:(folder/'failed.out').write_text(extra)
            final=core.finish_record(rec,code)
            json.loads((folder/'run.json').read_text(),parse_constant=lambda value: (_ for _ in ()).throw(ValueError(value)))
            return final
    def test_finite_and_fortran_exponents(self):
        result=self.finish('ENERGY| Total FORCE_EVAL [hartree] -1.2D+00\nPROGRAM ENDED AT now')
        self.assertEqual(result['status'],'process_succeeded');self.assertEqual(result['observations'][0]['energies_hartree'],[-1.2]);self.assertFalse(result['scientifically_validated'])
    def test_all_nonfinite_and_malformed_tokens_fail(self):
        for token in ['NaN','nan','Inf','-Infinity','1e999','********','unknown']:
            with self.subTest(token=token):
                result=self.finish('ENERGY| Total FORCE_EVAL [a.u.]: '+token+'\nPROGRAM ENDED AT now')
                self.assertEqual(result['status'],'output_checks_failed');self.assertTrue(result['output_validation']['errors'])
    def test_secondary_truncated_output_not_ignored(self):
        result=self.finish('ENERGY| Total FORCE_EVAL [a.u.] -1\nPROGRAM ENDED AT now','0' if False else 0, 'SCF run NOT converged')
        self.assertEqual(result['status'],'output_checks_failed')
    def test_process_failure_not_relabelled(self):
        result=self.finish('ABORT',7);self.assertEqual(result['status'],'process_failed');self.assertEqual(result['process_status'],'failed')
    def test_missing_output_and_cancellation(self):
        with tempfile.TemporaryDirectory() as temp:
            rec=core.new_run(temp,'cp2k',sys.executable,[])
            self.assertEqual(core.finish_record(rec,0)['status'],'output_checks_failed')
            self.assertEqual(core.finish_record(rec,-1,True)['status'],'cancelled')
    def test_source_and_staged_input_changes(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'source';p.write_text('before');rec=core.new_run(Path(temp)/'runs','test',sys.executable,[],files=[p]);p.write_text('after')
            final=core.finish_record(rec,0);self.assertFalse(final['source_inputs_unchanged']);self.assertEqual(final['status'],'output_checks_failed')
    def test_expected_fields_file(self):
        with tempfile.TemporaryDirectory() as temp:
            rec=core.new_run(temp,'plumed',sys.executable,[]);rec['expected_outputs']=[{'path':'COLVAR','format':'fields'}]
            self.assertEqual(core.finish_record(rec,0)['status'],'output_checks_failed')
            (Path(rec['directory'])/'COLVAR').write_text('#! FIELDS time d\n0 1\n1 2\n')
            self.assertEqual(core.finish_record(rec,0)['output_validation']['status'],'passed')
    def test_json_rejects_nan(self):
        with tempfile.TemporaryDirectory() as temp:
            with self.assertRaises(ValueError):core.atomic_json(Path(temp)/'a.json',{'bad':float('nan')})
    def test_cp2k_reference_package(self):
        with tempfile.TemporaryDirectory() as temp:
            f=Path(temp)/'coords.xyz';f.write_text('1\n\nH 0 0 0\n')
            refs=core.validate_cp2k_references('COORD_FILE_NAME coords.xyz',[f],temp);self.assertEqual(len(refs),1)
            with self.assertRaises(ValueError):core.validate_cp2k_references('COORD_FILE_NAME missing.xyz',[],temp)
            with self.assertRaises(ValueError):core.validate_cp2k_references('COORD_FILE_NAME ${COORD}',[],temp)
    def test_cp2k_nested_include(self):
        with tempfile.TemporaryDirectory() as temp:
            f=Path(temp)/'part.inp';f.write_text('COORD_FILE_NAME x.xyz');x=Path(temp)/'x.xyz';x.write_text('x')
            values=[{'source':str(f),'relative':'inputs/part.inp'},{'source':str(x),'relative':'inputs/x.xyz'}]
            self.assertEqual(len(core.validate_cp2k_references('@INCLUDE inputs/part.inp',values,temp)),2)


class ScientificBookkeeping(unittest.TestCase):
    def test_balance_and_theoretical_products(self):
        result=research.balance('Ca(OH)2 + HCl -> CaCl2 + H2O')
        self.assertEqual(result['coefficients'],[1,2,1,2]);v=research.material_balance(result,{'Ca(OH)2':1,'HCl':1})
        self.assertEqual(v['theoretical_products_mol'],{'CaCl2':.5,'H2O':1});self.assertEqual(v['limiting_reactants'],['HCl'])
    def test_charge_conservation(self):self.assertEqual(research.balance('Fe^2+ + Ce^4+ -> Fe^3+ + Ce^3+')['coefficients'],[1,1,1,1])
    def test_hydrate_nested_formula(self):
        self.assertEqual(research.composition('CuSO4·5H2O'),{'Cu':1,'S':1,'O':9,'H':10})
        self.assertEqual(research.composition('Ca[OH]2'),{'Ca':1,'O':2,'H':2})
    def test_ambiguous_or_invalid_formula(self):
        for value in ['Xx2','H0','Ca(OH','H2..O','[]','', 'h2o']:
            with self.subTest(value=value):
                with self.assertRaises(ValueError):research.composition(value)
        with self.assertRaises(ValueError):research.balance('H2 + O2 -> H2O + H2O2')
    def test_invalid_amounts(self):
        r=research.balance('NaOH + HCl -> NaCl + H2O')
        for values in [{'NaOH':1},{'NaOH':1,'HCl':-1},{'NaOH':1,'HCl':float('nan')}]:
            with self.assertRaises(ValueError):research.material_balance(r,values)
    def test_units_and_quantities(self):
        self.assertAlmostEqual(research.convert(1,'nm','Å'),10)
        self.assertAlmostEqual(research.convert(25,'°C','K'),298.15)
        self.assertAlmostEqual(research.convert(1,'kcal/mol','kJ/mol'),4.184)
        self.assertAlmostEqual(research.convert(1,'hartree/entity','kJ/mol'),2625.4996394791626)
        with self.assertRaises(ValueError):research.convert(1,'nm','ps')
        with self.assertRaises(ValueError):research.convert(-274,'°C','K')
    def test_import_properties_requires_provenance(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'p.json';p.write_text('[{"substance":"water","value":1}]')
            with self.assertRaises(ValueError):research.load_property_data(p)
            v={'substance':'teaching','property':'test','value':1,'unit':'test','source':'synthetic fixture','temperature_K':300,'pressure_Pa':100000,'validity':'test only'}
            p.write_text(json.dumps([v]));self.assertEqual(len(research.load_property_data(p)['records']),1)


class AnalysisChecks(unittest.TestCase):
    def test_interval_and_block_summary(self):
        v=research.summarize_series([[i,i] for i in range(10)],start=2,end=7,blocks=3)
        self.assertEqual(v['n'],6);self.assertEqual(v['mean'],4.5);self.assertEqual(v['block_means'],[2.5,4.5,6.5]);self.assertNotIn('sem',v)
    def test_duplicate_times_and_invalid_bounds(self):
        with self.assertRaises(ValueError):research.summarize_series([[0,1],[0,2]],blocks=2)
        with self.assertRaises(ValueError):research.summarize_series([[0,1],[1,2]],start=float('nan'),blocks=2)
    def test_independent_runs_summary(self):
        v=research.independent_replicates([{'mean':1},{'mean':3}]);self.assertEqual(v['mean_of_run_means'],2);self.assertAlmostEqual(v['sem_of_run_means'],1)
    def test_load_numerical_files(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'x.xvg';p.write_text('@ title "x"\n0 1\n1 2\n');self.assertEqual(research.load_series(p)[1],[[0.,1.],[1.,2.]])
            p.write_text('time,d\n0,1\n1,NaN\n')
            with self.assertRaises(ValueError):research.load_series(p)
    def test_free_energy_offset_and_grid(self):
        r=research.compare_surfaces([[0,0],[1,2]],[[0,10],[1,12]])
        self.assertEqual(r['rms_difference'],0)
        with self.assertRaises(ValueError):research.compare_surfaces([[0,0]],[[1,0]])


class IntegrityAndHistory(unittest.TestCase):
    def test_seal_rejects_modified_input_config_and_commands(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);(root/'md.mdp').write_text('dt = .002')
            cfg={'gmx_path':sys.executable};cmd=['example'];seal=safety.workflow_seal(root,cfg,cmd)
            state={'status':'failed','commands':cmd,'integrity':seal}
            self.assertTrue(safety.verify_workflow(state,root,cfg))
            with self.assertRaises(ValueError):safety.verify_workflow(state,root,dict(cfg,changed=True))
            (root/'md.mdp').write_text('dt = .004')
            with self.assertRaises(ValueError):safety.verify_workflow(state,root,cfg)
    def test_live_or_legacy_not_auto_resumed(self):
        for state in [{'status':'running'},{'status':'failed'}]:
            with self.assertRaises(ValueError):safety.verify_workflow(state,'.',{})
    def test_charge_diagnostic_never_changes_source(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'ligand.itp';p.write_text('[ atoms ]\n1 C 1 MOL C1 1 -0.0001 12\n')
            before=p.read_bytes();r=safety.charge_diagnostic(p,Path(temp)/'diagnostic.json');self.assertFalse(r['modified']);self.assertEqual(p.read_bytes(),before)
    def test_history_normalizes_untrusted_directory(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);folder=root/'run';folder.mkdir();core.atomic_json(folder/'run.json',{'id':'r','kind':'test','status':'running','directory':'/etc'})
            found,errors=records.discover(root);self.assertFalse(errors);self.assertEqual(found[0]['directory'],str(folder));self.assertEqual(found[0]['observed_status'],'requires_reconciliation')
    def test_portable_package_manifest_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);rec=core.new_run(root/'runs','test',sys.executable,[]);folder=Path(rec['directory']);(folder/'data.txt').write_text('data');(folder/'link').symlink_to('/etc/passwd')
            target=root/'pack.zip';manifest=records.portable_package(rec,target)
            with zipfile.ZipFile(target) as z:self.assertIn('manifest.json',z.namelist());self.assertNotIn('run/link',z.namelist())
            self.assertTrue(manifest['excluded'])
            with self.assertRaises(ValueError):records.portable_package(rec,target)
    def test_report_escapes_content(self):
        content=records.report_html([{'id':'<script>bad</script>','kind':'test'}]);self.assertNotIn('<script>',content);self.assertIn('&lt;script&gt;',content)
    def test_native_mode_has_no_provider(self):
        with patch.dict(os.environ,{'CZY_MOLCPMPASS_NATIVE_ONLY':'1'}):self.assertIsNone(integration.provider_root())



# Additional contracts are discovered by unittest (the direct CLI above runs the earlier classes).
class PackagesAndExecution(unittest.TestCase):
    def test_portable_import_roundtrip_preserves_run_record(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);rec=core.new_run(root/'runs','test',sys.executable,[],generated={'note.txt':'test'})
            original=(Path(rec['directory'])/'run.json').read_bytes();records.portable_package(rec,root/'p.zip')
            target=records.import_package(root/'p.zip',root/'imports')
            self.assertEqual((target/'run.json').read_bytes(),original)
            self.assertFalse(json.loads((target/'import_provenance.json').read_text())['execution_permitted'])
    def test_import_rejects_bad_hash_and_unlisted_path(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);p=root/'bad.zip'
            with zipfile.ZipFile(p,'w') as z:
                z.writestr('run/run.json','{}');z.writestr('manifest.json',json.dumps({'schema_version':1,'files':[{'path':'run.json','size':2,'sha256':'0'*64}]}))
            with self.assertRaises(ValueError):records.import_package(p,root/'imports')
            self.assertFalse(list((root/'imports').glob('imported_*')))
    def test_simple_commands_use_argv_and_compounds_explicit(self):
        from czy_workbench.execution import adapt_legacy
        spec=adapt_legacy("'/tmp/a b/tool' 'file with spaces' --flag")
        self.assertEqual(spec.program,'/tmp/a b/tool');self.assertEqual(spec.arguments,['file with spaces','--flag']);self.assertFalse(spec.legacy_shell)
        from czy_workbench.execution import compile_legacy
        self.assertEqual(len(compile_legacy('echo first && echo second')),2)
        with self.assertRaises(ValueError):adapt_legacy('echo first && echo second')


class AdditionalSafety(unittest.TestCase):
    def test_project_lock_excludes_other_runner(self):
        from czy_workbench.execution import ProjectLock
        with tempfile.TemporaryDirectory() as temp:
            a,b=ProjectLock(),ProjectLock()
            try:
                self.assertTrue(a.acquire(temp));self.assertFalse(b.acquire(temp));a.release();self.assertTrue(b.acquire(temp))
            finally:a.release();b.release()
    def test_nonfinite_history_is_reported_not_rewritten(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);folder=root/'r';folder.mkdir();p=folder/'run.json';p.write_text('{"id":"r","kind":"test","status":"done","energy":Infinity}')
            original=p.read_bytes();values,errors=records.discover(root);self.assertFalse(values);self.assertEqual(len(errors),1);self.assertEqual(original,p.read_bytes())
    def test_material_balance_rejects_array(self):
        with self.assertRaises(ValueError):research.material_balance(research.balance('NaOH + HCl -> NaCl + H2O'),[])




class ResearchDesktopControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def workbench(self):
        class Stub:
            def __init__(self):self.errors=[]
            def notice(self,text):self.errors.append(text)
        return Stub()
    def test_amount_entry_table_and_readable_results(self):
        from czy_workbench.research_ui import ResearchPage
        page=ResearchPage(self.workbench());page.calculate()
        self.assertEqual(page.amount_table.rowCount(),2)
        for i in range(2):page.amount_table.item(i,1).setText('1')
        page.calculate_amounts();self.assertEqual(page.result['material_balance']['theoretical_products_mol']['CaCl2'],.5)
        self.assertIn('理论产物量',page.output.toPlainText());page.close()
    def test_changed_equation_cannot_reuse_old_amounts(self):
        from czy_workbench.research_ui import ResearchPage
        wb=self.workbench();page=ResearchPage(wb);page.calculate();page.equation.setText('NaOH + HCl -> NaCl + H2O');page.calculate_amounts()
        self.assertIsNone(page.result);self.assertTrue(wb.errors);page.close()
    def test_statistics_ui_retains_units_and_evidence(self):
        from czy_workbench.research_ui import AnalysisPage
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'values.csv';path.write_text('time,value\n0,1\n1,3\n2,5\n3,7\n')
            page=AnalysisPage(self.workbench());page.paths=[str(path)];page.units.setText('x: ps; y: nm');page.blocks.setValue(2);page.plot=lambda curves:None;page.analyze()
            self.assertEqual(page.result['summaries'][0]['mean'],4);self.assertEqual(page.result['summaries'][0]['source_sha256'],core.sha256(path));self.assertIn('均值 4',page.output.toPlainText());page.close()
    def test_odt_report_has_actual_energy_and_units(self):
        from czy_workbench.research_ui import export_report
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'r.odt';export_report([{'id':'teaching','kind':'cp2k','status':'process_succeeded','observations':[{'path':'cp2k.out','energies_hartree':[-1.25],'program_ended':True}]}],path)
            with zipfile.ZipFile(path) as archive:
                self.assertEqual(archive.read('mimetype').decode(),'application/vnd.oasis.opendocument.text')
                content=archive.read('content.xml').decode();self.assertIn('-1.25',content);self.assertIn('hartree',content)


if __name__=='__main__':unittest.main()
