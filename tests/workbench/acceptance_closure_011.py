"""Real-display acceptance of the original-plan gaps, isolated teaching project."""
from pathlib import Path
import os,sys,time,json,traceback,dataclasses,shlex,zipfile
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from czy_workbench import core,outputs,settings,records,dependencies,scientific_workflow as workflow
from czy_workbench.standalone import create_window
from czy_science.ui.molecular_workbench import MolecularWorkbench
from PySide6.QtWidgets import QApplication,QMessageBox,QFileDialog,QDialog,QPlainTextEdit,QLineEdit,QComboBox,QCheckBox,QDialogButtonBox
from PySide6.QtCore import QEventLoop,QTimer,QProcess
from unittest.mock import patch
out=ROOT/'exports/closure_011'/os.environ.get('CZY_CLOSURE_ACCEPTANCE_NAME','desktop_first');out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
project=out/'旧项目 中文 path';project.mkdir()
# Representative unversioned 0.8.x project configuration, with unknown extension.
legacy={'project_path':str(project),'forcefield':'amber99sb-ildn','water_model':'spce','box_distance':'1.2','workflow_dt_ps':'0.001','workflow_md_steps':'40','workflow_use_gpu':False,'analysis_receptor_group':'System','analysis_partner_group':'Water','research_extension':{'owner':'teaching fixture','parameter':7}}
config=project/'project_config.json';config.write_text(json.dumps(legacy,ensure_ascii=False,indent=2));before=core.sha256(config)
old=project/'workbench_runs/old_fixture';old.mkdir(parents=True);old_record={'id':'legacy_fixture','kind':'legacy_md','status':'process_failed','schema_version':1,'directory':'/old/location'};core.atomic_json(old/'run.json',old_record);old_hash=core.sha256(old/'run.json')
app=QApplication([]);w,m=create_window(app,str(project),native_only=True,preferences=out/'preferences.json');w.resize(1440,1000);w.show();wb=w.workbench
results={'checks':[],'errors':[]};notices=[]
wb.notice=notices.append
for name in ['information','warning','critical']:setattr(QMessageBox,name,lambda *a,**kw:notices.append(str(a[-1])))
def wait(test,seconds=90):
    end=time.monotonic()+seconds
    while time.monotonic()<end:
        loop=QEventLoop();QTimer.singleShot(20,loop.quit);loop.exec()
        if test():return
    raise TimeoutError('Acceptance timed out')
def check(name,value):
    if not value:raise AssertionError(name)
    results['checks'].append(name);core.atomic_json(out/'progress.json',results)
prep=None
try:
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    check('unversioned project opens without changing source or historical records',core.sha256(config)==before and core.sha256(old/'run.json')==old_hash)
    collected=w.collect_config()
    check('legacy scientific parameters restored in actual native UI',collected.forcefield=='amber99sb-ildn' and collected.box_distance=='1.2' and collected.workflow_dt_ps=='0.001' and collected.workflow_md_steps=='40' and not collected.workflow_use_gpu)
    check('unknown old configuration fields retained in memory',w.project_config_extensions['research_extension']==legacy['research_extension'])
    with patch.object(QFileDialog,'getSaveFileName',return_value=(str(config),'JSON')):w.save_project_config()
    saved=settings.read_json(config);check('explicit save emits schema and preserves extension',saved['schema_version']==2 and saved['extensions']['research_extension']==legacy['research_extension'])
    check('explicit save preserves old configuration bytes in revision',any(core.sha256(p)==before for p in project.glob('.molcpmpass_revisions/*/project_config.json')))
    found,errors=records.discover(project/'workbench_runs');check('old run migration is read only',any(v['id']=='legacy_fixture' and v['source_schema_version']==1 for v in found) and not errors and core.sha256(old/'run.json')==old_hash)
    # Failure after exit zero must stop the next command, preserving both facts.
    codes=[];failures=[];w.runner.finished.connect(codes.append);w.runner.failed.connect(failures.append)
    spec={'program':sys.executable,'arguments':['-c','print("No output intentionally produced")'],'expected_outputs':[{'path':'missing.xvg','format':'xvg'}]}
    next_spec={'program':sys.executable,'arguments':['-c',"open('should_not_execute','w').write('bad')"]}
    w.runner.run_many([spec,next_spec],str(project));wait(lambda:bool(codes))
    failed=w.runner.last_record;check('exit-zero missing output halts old queue and preserves process status',codes[-1]==-2 and failed['process_status']=='succeeded' and failed['status']=='output_checks_failed' and not (project/'should_not_execute').exists())
    core.atomic_json(out/'failed_output_record.json',failed)
    codes.clear();spec['arguments']=['-c',"open('valid.xvg','w').write('0 1\\n1 2\\n')"];spec['expected_outputs']=[{'path':'valid.xvg','format':'xvg'}]
    w.runner.run_many([spec],str(project));wait(lambda:bool(codes));check('actual legacy producer passes finite/fresh output check',codes[-1]==0 and w.runner.last_record['completed_steps'][0]['output_validation']['status']=='passed')
    # All generated teaching workflow templates must declare appropriate outputs.
    coverage=[]
    for key in ['pdb2gmx','editconf','solvate','genion','em','nvt','npt','md','analysis']:
        if key=='pdb2gmx':continue # requires selected input structure; tested separately by UI_010
        command=w.command_builder.command_for_stage(key)
        if not command:continue
        from czy_workbench.execution import compile_legacy
        for step in compile_legacy(command):
            contracts=outputs.declared(dataclasses.asdict(step),project)
            coverage.append({'stage':key,'program':step.program,'subcommand':step.arguments[:1],'contracts':contracts})
            check('generated '+key+' step has output contract '+str(len(coverage)),bool(contracts))
    core.atomic_json(out/'generated_contracts.json',coverage)
    prep=MolecularWorkbench(str(project),w);prep.show();prep.last_output=None
    # Real benign process holds the native runner lease; other entry points reject.
    codes.clear();w.runner.run_one({'program':sys.executable,'arguments':['-c','import time;time.sleep(.8)']},str(project));wait(lambda:w.runner.process is not None and w.runner.process.state()==QProcess.Running)
    try:prep._start(sys.executable,['-c','print(1)'])
    except ValueError:check('native runner excludes molecular preparation',True)
    else:raise AssertionError('prep overlapped native')
    try:w.trajectory_tools.set_busy(True)
    except ValueError:check('native runner excludes trajectory worker',True)
    else:raise AssertionError('trajectory overlapped native')
    pending=len(wb.pending);wb.async_call(lambda:None,lambda value:None);check('native runner excludes molecular-editor computation',len(wb.pending)==pending and bool(notices))
    wait(lambda:bool(codes));prep._start(sys.executable,['-c','import time;time.sleep(.6)']);wait(lambda:prep.process.state()==QProcess.Running)
    failures.clear();w.runner.run_one({'program':sys.executable,'arguments':['-c','print(1)']},str(project));check('preparation worker excludes native runner',bool(failures) and not w.runner.is_running())
    wait(lambda:prep.process.state()==QProcess.NotRunning);check('successful preparation releases resource lease',prep.resource_lock.stream is None)
    prep._start('/not/a/real/python',[]);wait(lambda:prep.process.state()==QProcess.NotRunning);check('failed-to-start preparation releases resource lease',prep.resource_lock.stream is None)
    # Cooperative parent + TERM-ignoring child must be cleaned before lease release.
    childfile=out/'prep_child.pid'
    source="import subprocess,sys,signal,time;child=subprocess.Popen([sys.executable,'-c','import signal,time;signal.signal(signal.SIGTERM,signal.SIG_IGN);time.sleep(60)']);open(sys.argv[1],'w').write(str(child.pid));signal.signal(signal.SIGTERM,lambda a,b:sys.exit(0));time.sleep(60)"
    prep._start(sys.executable,['-c',source,str(childfile)]);wait(lambda:childfile.is_file());time.sleep(.1);prep.stop();wait(lambda:prep.process.state()==QProcess.NotRunning)
    childpid=int(childfile.read_text());stat=Path('/proc')/str(childpid)/'stat';wait(lambda:not stat.exists() or stat.read_text().split()[2]=='Z')
    check('preparation cancellation cleans descendant before resource lease release',prep.resource_lock.stream is None and (not stat.exists() or stat.read_text().split()[2]=='Z'))
    w.trajectory_tools.set_busy(True)
    try:prep._start(sys.executable,['-c','print(1)'])
    except ValueError:check('trajectory lease excludes preparation',True)
    else:raise AssertionError('preparation overlapped trajectory')
    w.trajectory_tools.set_busy(False)
    # Actual PLUMED reconstruction, persisted comparison and human UI lifecycle.
    hills=out/'HILLS';hills.write_text('#! FIELDS time d sigma_d height biasf\n#! SET multivariate false\n#! SET kerneltype gaussian\n0 0.2 0.1 1.0 10\n1 0.3 0.1 1.0 10\n')
    page=wb.plumed;page.mode.setCurrentIndex(2);page.mdp.setText(str(hills));page.prepare(True);wait(lambda:not wb.controller.busy())
    rec=wb.controller.records[-1];directory=Path(rec['directory']);check('real sum_hills records reconstruction independently of review',rec['status']=='process_succeeded' and workflow.state(directory)['reconstruction']=='reconstructed' and workflow.state(directory)['scientific_review']=='not_performed')
    other=out/'reference_fes.dat';other.write_bytes((directory/'fes.dat').read_bytes());wb.statistics.paths=[str(directory/'fes.dat'),str(other)];wb.statistics.units.setText('x: nm; y: kJ/mol (synthetic HILLS fixture)');wb.statistics.surfaces()
    check('FES comparison through actual UI persists diagnostic evidence',workflow.state(directory)['diagnostics']=='recorded' and wb.statistics.result['rms_difference']<1e-12)
    # Drive the real reviewer dialog with explicitly labelled automated-test identity.
    from czy_workbench.research_ui import workflow_selected
    wb.visible_records=[rec]
    with patch('czy_workbench.research_ui.selected',return_value=[rec]),patch.object(wb,'show_text',lambda title,text:core.atomic_json(out/'review_ui_output.json',{'title':title,'text':text})):
        def fill_review():
            for d in app.topLevelWidgets():
                if isinstance(d,QDialog) and d.windowTitle()=='记录人工科研审核':
                    fields=d.findChildren(QLineEdit);fields[0].setText('Automated UI acceptance fixture');fields[1].setText('Synthetic workflow lifecycle only; no production conclusion')
                    d.findChild(QPlainTextEdit).setPlainText('This is an automated UI test of persistence, not a scientific review.');d.findChild(QCheckBox).setChecked(True);d.accept();return
        QTimer.singleShot(100,fill_review);workflow_selected(wb,True)
    check('explicit reviewer UI persists scoped decision and identity',workflow.state(directory)['scientific_review']=='accepted_for_recorded_scope' and workflow.state(directory)['review']['reviewer']=='Automated UI acceptance fixture')
    report=records.report_html([rec]);check('fresh report exposes reconstruction diagnostics and reviewer evidence','Automated UI acceptance fixture' in report and 'accepted_for_recorded_scope' in report);(out/'workflow_report.html').write_text(report)
    other.write_text(other.read_text()+'\n# changed after review\n');check('changed diagnostic source invalidates previous review',workflow.state(directory)['scientific_review']=='invalidated')
    core.atomic_json(out/'workflow_state_after_change.json',workflow.state(directory))
    # External dependency relocation is explicit and does not execute anything.
    external=out/'external_forcefield.itp';external.write_text('[ atomtypes ]\nX 1 1 0 A 1 1\n');(project/'topol.top').write_text('#include "'+str(external.resolve())+'"\n[ system ]\nteaching\n')
    manifest=records.portable_project(project,out/'project.zip');imported=records.import_package(out/'project.zip',out/'imports');check('project import records external dependency verification',bool(manifest['dependencies']['dependencies']) and (imported/'dependency_check.json').is_file())
    external_item=next(v for v in manifest['dependencies']['dependencies'] if v['original_path']==str(external.resolve()))
    moved=out/'relocated_forcefield.itp';external.rename(moved);initial=dependencies.check(manifest['dependencies'],imported);check('relocation check identifies missing external file',any(v['id']==external_item['id'] and v['status']=='missing' for v in initial['observations']))
    resolved=dependencies.resolve(imported,manifest['dependencies'],external_item['id'],moved);check('explicit path mapping checks same hash',any(v['id']==external_item['id'] and v['status']=='matched' for v in resolved['observations']))
    check('resolving dependencies never grants imported execution',not json.loads((imported/'import_provenance.json').read_text())['execution_permitted'])
    wb.navigate('tasks');w.grab().save(str(out/'tasks_and_new_actions.png'))
except BaseException:results['errors'].append(traceback.format_exc())
finally:
    if w.runner.is_running():w.runner.terminate()
    if wb.controller.busy():wb.controller.stop();wait(lambda:not wb.controller.busy())
    if prep:
        if prep.process and prep.process.state()!=QProcess.NotRunning:prep.stop();wait(lambda:prep.process.state()==QProcess.NotRunning)
        prep.close()
    wait(lambda:not wb.pending)
    core.atomic_json(out/'result.json',results);print(json.dumps(results,ensure_ascii=False));w.close();app.processEvents()
raise SystemExit(bool(results['errors']))
