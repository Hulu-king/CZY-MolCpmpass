"""Continuation/reliability contracts; all files and processes isolated."""
import json,os,shlex,sys,tempfile,unittest,subprocess
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from czy_workbench import core,execution,quality,recovery,schema

class StructuredExecution(unittest.TestCase):
    def test_literal_stdin_unicode_paths_and_conditional_sequence(self):
        plan=execution.compile_legacy("printf %b '中文\\n0\\n' | '/tmp/tool with spaces' 'a b' && echo done")
        self.assertEqual(plan[0].stdin,'中文\n0\n');self.assertEqual(plan[0].program,'/tmp/tool with spaces')
        self.assertEqual(plan[0].arguments,['a b']);self.assertFalse(any(v.legacy_shell for v in plan))
    def test_path_and_environment_assignments(self):
        plan=execution.compile_legacy("export PATH='/tmp/my tools':$PATH && OMP_NUM_THREADS=2 echo x")
        self.assertTrue(plan[0].environment['PATH'].startswith('/tmp/my tools:'))
        self.assertEqual(plan[0].environment['OMP_NUM_THREADS'],'2')
    def test_generated_historical_python_helper(self):
        command="cat > test.py <<'PYEOF'\nprint('hello')\nPYEOF\npython3 test.py\nstatus=$?\nrm -f test.py\nexit $status"
        plan=execution.compile_legacy(command);self.assertEqual(plan[0].arguments,['-c',"print('hello')\n"])
    def test_arbitrary_redirection_or_pipeline_rejected(self):
        for command in ['echo x > file','echo x | cat','echo x || echo y','echo a ; echo b','export HOME=x && echo y']:
            with self.subTest(command=command),self.assertRaises(ValueError):execution.compile_legacy(command)
    def test_capture_has_explicit_stdin(self):
        result=execution.run_capture(execution.ExecutionSpec(sys.executable,['-c','import sys;print(sys.stdin.read())'],stdin='input 中文'))
        self.assertEqual(result.returncode,0);self.assertIn('input 中文',result.stdout)
    def test_timeout_kills_child_process_group(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'child'
            source='import subprocess,time; p=subprocess.Popen(["sleep","60"]);open('+repr(str(path))+',"w").write(str(p.pid));time.sleep(60)'
            with self.assertRaises(subprocess.TimeoutExpired):execution.run_capture(execution.ExecutionSpec(sys.executable,['-c',source]),timeout=.4)
            pid=int(path.read_text());stat=Path(f'/proc/{pid}/stat')
            try:state=stat.read_text().split(') ')[1][0]
            except OSError:state='gone'
            # Linux /proc/pid/stat(5) defines X as dead. It can be observed
            # during reaping after pidfd exit notification, before procfs
            # removal. Running/sleeping/stopped/unknown states still fail.
            # https://man7.org/linux/man-pages/man5/proc_pid_stat.5.html
            self.assertIn(state,('Z','X','gone'))

class MethodAndSchema(unittest.TestCase):
    def test_geometry_requires_explicit_convergence(self):
        bad=quality.cp2k_method('GLOBAL| Run type GEO_OPT\nMAXIMUM NUMBER OF OPTIMIZATION STEPS REACHED')
        good=quality.cp2k_method('GLOBAL| Run type GEO_OPT\nGEOMETRY OPTIMIZATION COMPLETED')
        self.assertEqual(bad['status'],'failed');self.assertEqual(good['status'],'passed')
    def test_md_step_coverage(self):
        request=quality.cp2k_request('&GLOBAL\nRUN_TYPE MD\n&END\n&MOTION\n&MD\nSTEPS 20\n&END MD\n&END MOTION')
        self.assertEqual(request['md_steps'],20)
        self.assertEqual(quality.cp2k_method('MD| Step number 19',request)['status'],'failed')
        self.assertEqual(quality.cp2k_method('MD| Step number 20',request)['status'],'passed')
    def test_constraints_and_nonconverged_minimization(self):
        for text in ['Finished mdrun\nLINCS WARNING','Finished mdrun\nPotential Energy = nan','Steepest Descents\nFinished mdrun']:
            self.assertEqual(quality.gromacs_method(text)['status'],'failed')
        self.assertEqual(quality.gromacs_method('Steepest Descents converged to Fmax < 100\nFinished mdrun')['status'],'passed')
    def test_old_schema_read_only_and_future_schema_rejected(self):
        old={'id':'old','status':'failed','kind':'md'};new=schema.normalize_record(old)
        self.assertNotIn('schema_version',old);self.assertEqual(new['source_schema_version'],1)
        with self.assertRaises(ValueError):schema.normalize_record(dict(old,schema_version=999))
    def test_changed_inputs_cannot_launch(self):
        with tempfile.TemporaryDirectory() as d:
            rec=core.new_run(d,'fixture',sys.executable,[],generated={'input':'before'})
            (Path(rec['directory'])/'input').write_text('after')
            with self.assertRaises(ValueError):schema.validate_for_execution(rec)
    def test_terminal_runs_and_imports_cannot_resubmit(self):
        with tempfile.TemporaryDirectory() as d:
            rec=core.new_run(d,'fixture',sys.executable,[])
            terminal=core.finish_record(rec,0)
            with self.assertRaises(ValueError):schema.validate_for_execution(terminal)
            (Path(rec['directory'])/'import_provenance.json').write_text('{}')
            with self.assertRaises(ValueError):schema.validate_for_execution(rec)
    def test_process_identity_and_pid_reuse(self):
        identity=recovery.process_identity(os.getpid());self.assertEqual(recovery.observe_process(identity)['status'],'same_process')
        fake=dict(identity,start_ticks='different');self.assertEqual(recovery.observe_process(fake)['status'],'pid_reused')
        self.assertEqual(recovery.observe_process(None)['status'],'unknown')
    def test_old_records_not_eligible_for_physical_recovery(self):
        with self.assertRaises(ValueError):recovery.prepare_continuation({'directory':'/tmp','id':'old'},'/tmp')

if __name__=='__main__':unittest.main()


class ProjectDataAndReports(unittest.TestCase):
    def test_project_package_preserves_nested_data_and_blocks_recorded_execution(self):
        from czy_workbench import records
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)/'project';root.mkdir();(root/'project_config.json').write_text('{}')
            rec=core.new_run(root/'workbench_runs','fixture',sys.executable,[])
            (root/'original.xyz').write_text('1\nfixture\nH 0 0 0\n')
            package=Path(d)/'project.zip';manifest=records.portable_project(root,package)
            imported=records.import_package(package,Path(d)/'imports')
            self.assertEqual((imported/'original.xyz').read_bytes(),(root/'original.xyz').read_bytes())
            opened,_=records.discover(imported/'workbench_runs')
            self.assertEqual(len(opened),1)
            with self.assertRaises(ValueError):schema.validate_for_execution(opened[0])
            # Import receipts never overwrite archived data with the same name.
            second=Path(d)/'second.zip';records.portable_project(imported,second)
            again=records.import_package(second,Path(d)/'imports2')
            self.assertEqual((again/'import_provenance.json').read_bytes(),(imported/'import_provenance.json').read_bytes())
    def test_parameter_revisions_keep_original_and_diff(self):
        from czy_workbench.safety import write_scientific_text
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'md.mdp';p.write_text('nsteps = 10\n')
            revision=Path(write_scientific_text(p,'nsteps = 20\n','Explicit user editor save'))
            self.assertEqual((revision/'md.mdp').read_text(),'nsteps = 10\n')
            self.assertIn('-nsteps = 10',(revision/'changes.diff').read_text())
            self.assertEqual(json.loads((revision/'revision.json').read_text())['after_sha256'],core.sha256(p))
    def test_legacy_workflow_protects_preexisting_parameters(self):
        from czy_workbench import safety
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);p=root/'topol.top';p.write_text('original\n')
            rec=core.new_run(root/'workbench_runs','fixture',sys.executable,[])
            safety.capture_project_inputs(rec,root);p.write_text('generated\n');safety.finish_project_inputs(rec)
            self.assertEqual(len(rec['project_input_changes']),1)
            self.assertEqual((Path(rec['directory'])/rec['project_input_snapshots'][0]['snapshot']).read_text(),'original\n')
    def test_documented_infinite_dielectric_is_not_failed_energy(self):
        self.assertEqual(quality.gromacs_method('epsilon-rf = inf\nFinished mdrun')['status'],'passed')
        self.assertEqual(quality.gromacs_method('Potential Energy = inf\nFinished mdrun')['status'],'failed')
    def test_irregular_and_constant_series_have_explicit_limits(self):
        from czy_workbench import research
        self.assertEqual(research.correlation_diagnostics([[0,1],[1,2],[3,4],[4,5]],0,1)['correlation_status'],'not_computed_irregular_sampling')
        self.assertEqual(research.correlation_diagnostics([[i,1] for i in range(10)],0,1)['correlation_status'],'undefined_constant_series')


class RemainingNumericalContracts(unittest.TestCase):
    def test_embedded_helpers_compile_inside_stage_sequence(self):
        helper="cat > 'a b.py' <<'PYEOF'\nprint('done')\nPYEOF\nexport PATH=\"$HOME/.local/bin:$PATH\" && python3 'a b.py'\nstatus=$?\nrm -f 'a b.py'\nexit $status"
        plan=execution.compile_legacy('mkdir -p results && '+helper+' && echo end')
        self.assertEqual(len(plan),3);self.assertEqual(plan[1].arguments,['-c',"print('done')\n"])
        self.assertNotIn('$HOME',plan[1].environment['PATH'])
    def test_overflowing_force_and_energy_results_fail(self):
        self.assertEqual(quality.cp2k_method('GLOBAL| Run type ENERGY_FORCE\n1 1 H 0.0 1e999 0.0')['status'],'failed')
        self.assertEqual(quality.gromacs_method('Potential Energy = 1e999\nFinished mdrun')['status'],'failed')
    def test_fes_nonfinite_rejected(self):
        from czy_workbench import research
        with self.assertRaises(ValueError):research.compare_surfaces([[0,float('nan')]],[[0,1]])


class StaleProcessContracts(unittest.TestCase):
    def test_stale_prepared_ui_record_cannot_resubmit_finished_disk_run(self):
        with tempfile.TemporaryDirectory() as d:
            rec=core.new_run(d,'fixture',sys.executable,[]);stale=dict(rec)
            core.finish_record(rec,0)
            with self.assertRaises(ValueError):schema.validate_for_execution(stale)
    def test_inaccessible_process_is_unknown_not_missing(self):
        with patch('czy_workbench.recovery.process_identity',return_value={'pid':1,'unavailable':'Permission denied'}):
            self.assertEqual(recovery.observe_process({'pid':1,'start_ticks':'x'})['status'],'unknown')


class Cp2kFormattingContract(unittest.TestCase):
    def test_cp2k_md_star_separator_is_not_numeric_overflow(self):
        self.assertEqual(quality.cp2k_method('GLOBAL| Run type MD\n MD| ************\n MD| Step number 2',{'run_type':'MD','md_steps':2})['status'],'passed')
        self.assertTrue(quality.invalid_numeric_line('1 1 H ************ 0.0 0.0'))
