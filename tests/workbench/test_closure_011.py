"""Isolated regression checks; temporary inputs only, no production calculations."""
import json,os,sys,tempfile,unittest,subprocess
from pathlib import Path
from dataclasses import dataclass,field
from unittest.mock import patch
from czy_workbench import settings,outputs,dependencies,scientific_workflow as workflow,records,core
from czy_workbench.execution import ProjectLock,ExecutionSpec,compile_legacy
from czy_science.interfaces import verify_manifest,SHARED_ID,BRIDGE_ID,require_bridge,require_shared

@dataclass
class Config:
    schema_version:int=2
    extensions:dict=field(default_factory=dict)
    project_path:str=''
    workflow_use_gpu:bool=True
    forcefield:str='amber99sb-ildn'

class Settings(unittest.TestCase):
    def test_legacy_unknown_fields_and_source_remain(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'project_config.json';p.write_text(json.dumps({'project_path':'中文 path','workflow_use_gpu':0,'future_parameter':{'a':[1,2]}}));before=p.read_bytes()
            cfg,info=settings.load_project(p,Config)
            self.assertEqual(p.read_bytes(),before);self.assertFalse(cfg.workflow_use_gpu);self.assertEqual(cfg.extensions['future_parameter'],{'a':[1,2]})
            settings.save_project(p,cfg);cfg2,_=settings.load_project(p,Config);self.assertEqual(cfg2,cfg)
            snapshots=list((Path(d)/'.molcpmpass_revisions').rglob('project_config.json'));self.assertTrue(snapshots)
    def test_unknown_and_invalid_schema_and_field_types_rejected(self):
        for value in [{'schema_version':999},{'schema_version':True},{'workflow_use_gpu':'false'},{'project_path':3},{'extensions':[]},{'extensions':{'plugin':1},'plugin':2}]:
            with self.subTest(value=value),self.assertRaises(ValueError):settings.migrate_project(value,Config)
    def test_tools_read_only_migration_and_range(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'tools.json';p.write_text('{"threads":4,"plugin_extra":{"a":1}}');before=p.read_bytes()
            value=settings.tool_configuration(p,{'threads':2,'gromacs':'gmx'});self.assertEqual(value['schema_version'],1);self.assertIn('plugin_extra',value);self.assertEqual(before,p.read_bytes())
            for token in ['NaN','Infinity','1e999']:
                p.write_text('{"threads":'+token+'}')
                with self.assertRaises(ValueError):settings.tool_configuration(p,{'threads':2})
    def test_future_config_never_overwritten(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'project_config.json';p.write_text('{"schema_version":999}');before=p.read_bytes()
            with self.assertRaises(ValueError):settings.save_project(p,Config())
            self.assertEqual(before,p.read_bytes())

    def test_settings_envelope_preserves_unknown_fields_and_rejects_future(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'settings.json';p.write_text('{"schema":1,"fields":{"unseen":2,"known":1},"plugin":3}')
            settings.save_envelope(p,{'fields':{'known':7}});value=settings.load_envelope(p);self.assertEqual(value['fields'],{'unseen':2,'known':7});self.assertEqual(value['plugin'],3)
            p.write_text('{"schema":999}');before=p.read_bytes()
            with self.assertRaises(ValueError):settings.save_envelope(p,{'fields':{}})
            self.assertEqual(before,p.read_bytes())

class Interfaces(unittest.TestCase):
    def test_installed_shared_handshake_is_executed(self):self.assertEqual(require_shared()['major'],1)
    def test_missing_mismatch_and_noninteger_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'interface.json'
            with self.assertRaises(ValueError):verify_manifest(p,SHARED_ID)
            for override in [{'major':2},{'minor':-1},{'interface_id':'other'},{'major':True}]:
                p.write_text(json.dumps(dict({'schema_version':1,'interface_id':SHARED_ID,'major':1,'minor':0},**override)))
                with self.subTest(override=override),self.assertRaises(ValueError):verify_manifest(p,SHARED_ID)
    def test_bridge_code_change_invalidates_registration(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);(root/'services').mkdir();p=root/'services/gromacs_view_bridge.py';p.write_text('def create_window():pass\n')
            m=root/'services/gromacs_view_interface.json';m.write_text(json.dumps({'schema_version':1,'interface_id':BRIDGE_ID,'major':1,'minor':0,'bridge_sha256':core.sha256(p)}))
            require_bridge(root);p.write_text('def create_window():return 2\n')
            with self.assertRaises(ValueError):require_bridge(root)

class OutputGates(unittest.TestCase):
    def test_explicit_missing_nonfinite_truncated_and_stale_fail(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'a.xvg';spec={'program':sys.executable,'arguments':[],'expected_outputs':[{'path':'a.xvg','format':'xvg'}]}
            for data in [None,'0 nan\n','0 1e999\n','0 1\n1\n','@ title only\n']:
                p.unlink(missing_ok=True);state=outputs.begin(spec,d)
                if data:p.write_text(data)
                self.assertEqual(outputs.finish(state)['status'],'failed')
            p.write_text('0 1\n1 2\n');state=outputs.begin(spec,d);self.assertEqual(outputs.finish(state)['status'],'failed')
            p.write_text('0 1\n1 2\n');self.assertEqual(outputs.finish(state)['status'],'passed')
    def test_contracts_validate_before_execution(self):
        for value in [[{'path':'../a'}],[{'path':'/tmp/a'}],[{'path':'x','format':'unknown'}],'x']:
            with self.assertRaises(ValueError):ExecutionSpec(sys.executable,[],expected_outputs=value).validate()
    def test_gmx_commands_have_method_specific_outputs(self):
        for cmd,args in [('grompp',['-o','run.tpr']),('mdrun',['-deffnm','md']),('rms',['-o','analysis/rms.xvg']),('covar',[]),('anaeig',['-proj','pc.xvg']),('make_ndx',[])]:
            with self.subTest(cmd=cmd):self.assertTrue(outputs.declared({'program':'gmx','arguments':[cmd,*args]},'/tmp'))
    def test_helper_declaration_and_wrapped_amber_outputs(self):
        code='# CZY_EXPECTED_OUTPUTS: [{"path":"ligand.gro","format":"gro"}]\nprint(1)'
        self.assertEqual(outputs.declared({'program':'python','arguments':['-c',code]},'/tmp')[0]['format'],'gro')
        value=outputs.declared({'program':'micromamba','arguments':['run','-p','env','antechamber','-o','ligand.mol2']},'/tmp');self.assertEqual(value[0]['format'],'mol2')
    def test_separated_frames_are_checked_as_glob(self):
        value=outputs.declared({'program':'gmx','arguments':['trjconv','-o','frames/frame.pdb','-sep']},'/tmp');self.assertEqual(value[0]['glob'],'frames/frame*.pdb')
    def test_output_escape_and_wrong_structures_rejected(self):
        with tempfile.TemporaryDirectory() as d,tempfile.TemporaryDirectory() as external:
            p=Path(d)/'alias';p.symlink_to(external,target_is_directory=True)
            with self.assertRaises(ValueError):outputs.begin({'program':'x','expected_outputs':[{'path':'alias/a'}]},d)
            for name,text,format in [('a.gro','title\n2\n','gro'),('a.pdb','HEADER only\n','pdb'),('a.top','x 1e999\n','top')]:
                p=Path(d)/name;p.write_text(text)
                with self.assertRaises(ValueError):outputs.validate_file(p,{'format':format})
    def test_core_preserves_exit_zero_and_fails_output_quality(self):
        with tempfile.TemporaryDirectory() as d:
            record=core.new_run(d,'legacy_workflow',sys.executable,[]);record['completed_steps']=[{'returncode':0,'output_validation':{'status':'failed','errors':['Missing result'],'contracts':[{'path':'x'}]}}]
            value=core.finish_record(record,0);self.assertEqual(value['process_status'],'succeeded');self.assertEqual(value['status'],'output_checks_failed')

    def test_zero_step_artifact_contract_comes_from_input_before_run(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);binary=root/'gmx';binary.write_text('#!'+sys.executable+'\nprint("  nsteps = 0")\n');binary.chmod(0o700);(root/'q.tpr').write_text('fixture binary')
            value=outputs.declared({'program':str(binary),'arguments':['mdrun','-deffnm','q']},root)
            self.assertEqual({v['path'] for v in value},{'q.log','q.edr'})
            binary.write_text('#!'+sys.executable+'\nprint("  nsteps = 10")\n');value=outputs.declared({'program':str(binary),'arguments':['mdrun','-deffnm','q']},root);self.assertIn('q.gro',{v['path'] for v in value})
    def test_endpoint_multisection_csv_checks_delta_without_rectangular_assumption(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'per_frame.csv';p.write_text('Complex Energy Terms\nFrame #,BOND,ANGLE,TOTAL\n1,1,2,3\n\nDELTA Energy Terms\nFrame #,DELTA TOTAL,\n1,-2.3,\n2,-2.1,\n')
            self.assertEqual(outputs.validate_file(p,{'format':'endpoint_csv'})['delta_frames'],2)
            p.write_text(p.read_text().replace('2,-2.1,','2,1e999,'))
            with self.assertRaises(ValueError):outputs.validate_file(p,{'format':'endpoint_csv'})

class ResourceExclusivity(unittest.TestCase):
    def test_different_projects_and_processes_cannot_overlap(self):
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,{'CZY_MOLCPMPASS_LOCK_ROOT':str(Path(d)/'locks')}):
            a,b=ProjectLock(),ProjectLock()
            try:
                self.assertTrue(a.acquire(Path(d)/'project1'));self.assertTrue(a.acquire(Path(d)/'project1'));self.assertFalse(b.acquire(Path(d)/'project2'))
                script="from czy_workbench.execution import ProjectLock;import sys;v=ProjectLock();sys.exit(0 if not v.acquire(sys.argv[1]) else 8)"
                self.assertEqual(subprocess.run([sys.executable,'-c',script,str(Path(d)/'project2')]).returncode,0)
            finally:a.release();b.release()
            self.assertTrue(b.acquire(Path(d)/'project2'));b.release()
    def test_crash_releases_kernel_lease(self):
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,{'CZY_MOLCPMPASS_LOCK_ROOT':str(Path(d)/'locks')}):
            script="from czy_workbench.execution import ProjectLock;import os,sys;v=ProjectLock();assert v.acquire(sys.argv[1]);os._exit(7)"
            self.assertEqual(subprocess.run([sys.executable,'-c',script,d]).returncode,7)
            lease=ProjectLock();self.assertTrue(lease.acquire(d));lease.release()

class ScientificReview(unittest.TestCase):
    def fixture(self,d):
        root=Path(d);(root/'fes.dat').write_text('#! FIELDS x free\n0 0\n1 1\n');(root/'HILLS').write_text('fixture hills')
        workflow.record_reconstruction({'directory':d,'kind':'plumed','arguments':['sum_hills'],'process_status':'succeeded','output_validation':{'status':'passed'},'inputs':[{'staged':'HILLS'}]})
        return root
    def test_no_automatic_review_and_prerequisites(self):
        with tempfile.TemporaryDirectory() as d:
            root=self.fixture(d);self.assertEqual(workflow.state(root)['scientific_review'],'not_performed')
            with self.assertRaises(ValueError):workflow.human_review(root,'Fixture reviewer','accept','test scope','test only',True)
            (root/'other.dat').write_text('0 0\n1 2\n');workflow.record_diagnostic(root,{'rms_difference':.5},[root/'fes.dat',root/'other.dat'])
            with self.assertRaises(ValueError):workflow.human_review(root,'Fixture reviewer','accept','scope','reason',False)
    def test_review_persists_then_invalidates_on_evidence_change(self):
        with tempfile.TemporaryDirectory() as d:
            root=self.fixture(d);workflow.record_diagnostic(root,{'test_fixture':True},[root/'fes.dat']);workflow.human_review(root,'Automated-test fixture identity','accept','Synthetic lifecycle test only','No production scientific assertion',True)
            self.assertEqual(workflow.state(root)['scientific_review'],'accepted_for_recorded_scope');self.assertFalse(workflow.state(root)['scientifically_validated'])
            (root/'fes.dat').write_text('changed');self.assertEqual(workflow.state(root)['scientific_review'],'invalidated')
    def test_new_diagnostic_invalidates_old_review_and_chain_detects_edits(self):
        with tempfile.TemporaryDirectory() as d:
            root=self.fixture(d);workflow.record_diagnostic(root,{'a':1},[root/'fes.dat']);workflow.human_review(root,'Fixture','reject','Test only','Synthetic decision',True)
            workflow.record_diagnostic(root,{'a':2},[root/'fes.dat']);self.assertEqual(workflow.state(root)['scientific_review'],'invalidated')
            event=sorted((root/'scientific_workflow').glob('*.json'))[0];value=json.loads(event.read_text());value['payload']['scope']='modified';event.write_text(json.dumps(value))
            with self.assertRaises(ValueError):workflow.state(root)

    def test_replacement_diagnostic_recovers_changed_external_comparison(self):
        with tempfile.TemporaryDirectory() as d:
            root=self.fixture(d);other=root/'other.dat';other.write_text('0 0\n1 2\n')
            workflow.record_diagnostic(root,{'fixture':1},[root/'fes.dat',other]);workflow.human_review(root,'Fixture','accept','Test lifecycle','Synthetic only',True)
            other.write_text('0 0\n1 3\n');self.assertEqual(workflow.state(root)['scientific_review'],'invalidated');self.assertEqual(workflow.state(root)['reconstruction'],'reconstructed')
            workflow.record_diagnostic(root,{'fixture':2},[root/'fes.dat',other]);self.assertEqual(workflow.state(root)['diagnostics'],'recorded');self.assertEqual(workflow.state(root)['scientific_review'],'invalidated')
            workflow.human_review(root,'Fixture','reject','New lifecycle evidence','Synthetic only',True);self.assertEqual(workflow.state(root)['scientific_review'],'rejected_for_recorded_scope')

class DependencyManifests(unittest.TestCase):
    def test_external_relocation_missing_and_changed(self):
        with tempfile.TemporaryDirectory() as d,tempfile.TemporaryDirectory() as e:
            root=Path(d);ext=Path(e)/'forcefield.itp';ext.write_text('[ atomtypes ]\nX 1 1 0 A 1 1\n');(root/'topol.top').write_text('#include "'+str(ext)+'"\n[ system ]\nteaching\n')
            manifest=dependencies.build(root);item=next(v for v in manifest['dependencies'] if v['external']);self.assertEqual(dependencies.check(manifest,root)['status'],'declared_dependencies_matched')
            moved=Path(e)/'renamed.itp';ext.rename(moved);self.assertEqual(dependencies.check(manifest,root)['status'],'dependencies_require_attention')
            check=dependencies.resolve(root,manifest,item['id'],moved);self.assertEqual(check['status'],'declared_dependencies_matched')
            moved.write_text('changed');self.assertEqual(dependencies.check(manifest,root,{item['id']:str(moved)})['observations'][-1]['status'],'changed')
    def test_package_embeds_dependency_manifest_without_copying_external(self):
        with tempfile.TemporaryDirectory() as d,tempfile.TemporaryDirectory() as e:
            root=Path(d)/'project';root.mkdir();source=Path(e)/'source.pdb';source.write_text('fixture')
            (root/'project_config.json').write_text(json.dumps({'pdb_file':str(source)}));zip=Path(d)/'project.zip';manifest=records.portable_project(root,zip)
            self.assertIn('dependencies',manifest);imported=records.import_package(zip,Path(d)/'imports');self.assertTrue((imported/'dependency_check.json').is_file());self.assertFalse((imported/'source.pdb').exists());self.assertFalse(json.loads((imported/'import_provenance.json').read_text())['execution_permitted'])
    def test_unknown_dependency_baseline_not_approved_by_file_presence(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);(root/'topol.top').write_text('#include "absent.itp"\n[ system ]\nx\n');manifest=dependencies.build(root);(root/'absent.itp').write_text('new')
            check=dependencies.check(manifest,root);self.assertEqual(check['status'],'dependencies_require_attention');self.assertTrue(any(v['status']=='unverified_no_baseline' for v in check['observations']))
    def test_normal_project_baseline_persists_instead_of_accepting_changed_files(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);top=root/'topol.top';top.write_text('[ system ]\nfirst\n');m,_,check=dependencies.current(root);before=core.sha256(root/'.molcpmpass/dependencies.json')
            top.write_text('[ system ]\nchanged\n');m2,_,check=dependencies.current(root);self.assertEqual(check['status'],'dependencies_require_attention');self.assertEqual(before,core.sha256(root/'.molcpmpass/dependencies.json'))
            dependencies.refresh_baseline(root);self.assertEqual(dependencies.current(root)[2]['status'],'declared_dependencies_matched');self.assertTrue(list((root/'.molcpmpass/.molcpmpass_revisions').glob('*/dependencies.json')))
    def test_project_package_blocks_while_another_local_entry_holds_lease(self):
        with tempfile.TemporaryDirectory() as d,patch.dict(os.environ,{'CZY_MOLCPMPASS_LOCK_ROOT':str(Path(d)/'locks')}):
            root=Path(d)/'project';root.mkdir();(root/'input').write_text('fixture');lease=ProjectLock();self.assertTrue(lease.acquire(root))
            try:
                with self.assertRaises(ValueError):records.portable_project(root,Path(d)/'blocked.zip')
                self.assertFalse((Path(d)/'blocked.zip').exists())
            finally:lease.release()
    def test_unsafe_manifest_paths_rejected(self):
        with self.assertRaises(ValueError):dependencies.validate({'schema_version':1,'dependencies':[{'id':'x','relative_path':'../outside'}]})

if __name__=='__main__':unittest.main()


class FeatureMatrixExport(unittest.TestCase):
    def test_csv_retains_dependency_list_and_all_six_independent_states(self):
        from czy_workbench.capabilities import export_csv,LEVELS
        import csv
        row={'id':'fixture','name':'fixture','entry':'test','implementation':['example.py'],'dependencies':['actual dependency'],'inputs':['x'],'outputs':['y'],'limitations':'fixture','todo':[],'validation':{key:{'status':'not_verified','scope':'fixture'} for key in LEVELS}}
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'matrix.csv';export_csv({'features':[row]},path)
            with path.open(encoding='utf-8-sig') as stream:reader=csv.DictReader(stream);headers=reader.fieldnames;restored=next(reader)
            self.assertEqual(len(headers),len(set(headers)));self.assertEqual(json.loads(restored['declared_dependencies']),['actual dependency'])
            self.assertEqual({key for key in headers if key.endswith('_validation')},{key+'_validation' for key in LEVELS})
            self.assertEqual(json.loads(restored['dependencies_validation'])['status'],'not_verified')
