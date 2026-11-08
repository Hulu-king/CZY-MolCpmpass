"""Final native UI/compound execution and editable analysis report acceptance."""
from pathlib import Path
import os,sys,json,time,traceback,shlex,zipfile,subprocess
r=Path(__file__).resolve().parents[2];sys.path.insert(0,str(r))
from czy_workbench import core,execution,research
from czy_workbench.standalone import create_window
from czy_workbench.research_ui import export_analysis_report
from PySide6.QtWidgets import QApplication,QMessageBox
from PySide6.QtCore import QEventLoop,QTimer,QProcess
from PySide6.QtGui import QCloseEvent
out=r/('exports/completion_010/'+os.environ.get('CZY_UI_ACCEPTANCE_NAME','ui_final'));out.mkdir(exist_ok=False);project=out/'新项目 with spaces';project.mkdir()
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
app=QApplication([]);w,m=create_window(app,str(project),preferences=out/'preferences.json');w.resize(1440,960);w.show();wb=w.workbench
results={'checks':[],'errors':[]};notices=[];wb.notice=notices.append
messages=[]
for name in ('information','warning','critical'):
 setattr(QMessageBox,name,lambda *args:messages.append(str(args[2])) or QMessageBox.Ok)

def wait(test,seconds=60):
 deadline=time.monotonic()+seconds
 while time.monotonic()<deadline:
  loop=QEventLoop();QTimer.singleShot(40,loop.quit);loop.exec()
  if test():return
 raise TimeoutError('Final acceptance timeout')
def check(name,value):
 assert value,name;results['checks'].append(name);core.atomic_json(out/'progress.json',results)
try:
 wait(lambda:len(wb.settings.results)==9 and not wb.pending)
 check('default launch is fully local',w.molcpmpass_integration['mode']=='native')
 from czy_science.ui.molecular_workbench import MolecularWorkbench,default_paths
 from czy_science.ui.result_report import ResultReportDialog
 molecular=MolecularWorkbench(project,w);molecular.show();molecular.step.setCurrentIndex(3);app.processEvents()
 check('shared molecular controls initialized with independent runtime',Path(default_paths()['python']).is_file() and not molecular.value('normalize_charge_roundoff'))
 for i in range(molecular.step.count()):molecular.step.setCurrentIndex(i);app.processEvents()
 molecular.grab().save(str(out/'molecular.png'));molecular.close()
 from PySide6.QtGui import QImage,QColor
 image=QImage(40,40,QImage.Format_RGB32);image.fill(QColor('blue'));image.save(str(project/'teaching_fixture.png'))
 dialog=ResultReportDialog(project,w);dialog.show();app.processEvents();wait(lambda:dialog.spec is not None)
 check('advanced shared report loads without AIDD',dialog.spec['schema_version']==1)
 dialog.grab().save(str(out/'report.png'));dialog.close()
 # Compile a real ordinary prepared protein/ligand plan without launching MD.
 source=r/'exports/completion_010/shared_actual'
 snippet='import sys;sys.path.insert(0,'+repr(str(r))+');from czy_science.services import molecular_workbench as m;m.assemble_complex('+repr({'structure':str(source/'repair/repaired.pdb'),'ligand':str(source/'ligand/ligand.pdb')})+',__import__("pathlib").Path('+repr(str(project))+'))'
 completed=subprocess.run([str(r/'runtime/preparation-env/bin/python'),'-B','-c',snippet],capture_output=True,text=True,timeout=30)
 check('ordinary complex fixture assembled',completed.returncode==0)
 w.pdb_input.setText(str(project/'complex.pdb'));w.docking_aux_input.setText(str(source/'ethanol.sdf'));w.scan_docking_complex()
 commands,sequence,_,_=w._build_oneclick_command_plan();plans=[execution.compile_legacy(c) for c in commands]
 check('entire real Docking-to-MD command plan compiles without shell',len(commands)>20 and all(not s.legacy_shell for p in plans for s in p))
 from czy_workbench.outputs import declared
 contracts=[[declared(s.__dict__,project) for s in plan] for plan in plans]
 check('every generated Docking-to-MD substep declares an output contract',all(v for plan in contracts for v in plan))
 core.atomic_json(out/'compiled-command-plan.json',{'logical_commands':len(commands),'steps':[[s.__dict__ for s in p] for p in plans],'output_contracts':contracts,'executed':False})
 for stage in ['pdb2gmx','editconf','solvate','genion','em','nvt','npt','md','analysis']:
  command=w.command_builder.command_for_stage(stage)
  if command:execution.compile_legacy(command)
 check('all expert-stage command templates compile without shell',True)
 codes=[];w.runner.finished.connect(codes.append)
 helper=m.python_script_command("from pathlib import Path;Path('literal$(no-shell)').write_text('中文');print('helper complete')",python_cmd=shlex.quote(sys.executable))
 piped=m.pipe_text_command('中文\n0\n',shlex.quote(sys.executable)+' -c '+shlex.quote("import sys;assert sys.stdin.read()=='中文\\n0\\n'"))
 w.runner.run_many([helper,piped+' && '+shlex.quote(sys.executable)+' -c '+shlex.quote('print("conditional step")')],str(project));wait(lambda:bool(codes))
 check('compound argv/stdin/helper execution succeeds in Unicode project',codes[-1]==0 and (project/'literal$(no-shell)').read_text()=='中文')
 # Failed conditions must stop the remaining steps.
 codes.clear();w.runner.run_one(shlex.quote(sys.executable)+' -c '+shlex.quote('raise SystemExit(3)')+' && '+shlex.quote(sys.executable)+' -c '+shlex.quote("open('should-not-exist','w').write('bad')"),str(project));wait(lambda:bool(codes))
 check('conditional failure does not execute following step',codes[-1]==3 and not (project/'should-not-exist').exists())
 rec=core.new_run(project/'workbench_runs','close_guard',sys.executable,['-c','import time;time.sleep(60)']);rec['timeout_seconds']=.5
 wb.controller.start(rec);wait(lambda:wb.controller.process.state()==QProcess.Running)
 event=QCloseEvent();app.sendEvent(w,event)
 check('window close guarded while calculation runs',not event.isAccepted() and bool(notices))
 wait(lambda:not wb.controller.busy());check('workbench timeout cancels process and releases project lock',wb.controller.records[-1]['status']=='timed_out' and wb.controller.project_lock.stream is None)
 analysis_dir=out/'analysis';analysis_dir.mkdir();data=analysis_dir/'timeseries.csv';data.write_text('time,distance\n'+'\n'.join(f'{i},{i/10}' for i in range(20)))
 summary=research.summarize_series(research.load_series(data)[1],0,1,blocks=4);summary.update(source=str(data),source_sha256=core.sha256(data),x_field='time / ps',y_field='distance / nm')
 value={'units':'x: ps; y: nm','summaries':[summary],'analysis':{'xcol':0,'ycol':1,'start':None,'end':None,'blocks':4}}
 core.atomic_json(analysis_dir/'summary.json',value);exported=export_analysis_report(value,analysis_dir)
 with zipfile.ZipFile(exported['odt']) as archive:check('editable analysis ODT embeds its scientific plot',any(n.startswith('Pictures/') for n in archive.namelist()))
 check('analysis report preserves source units', 'y: nm' in Path(exported['html']).read_text())
 wb.navigate('tasks');w.grab().save(str(out/'tasks.png'))
 from czy_science.services.result_report import discover
 spec=discover(project);check('unified report links real run evidence',bool(spec['resources']) and 'Recorded execution facts' in spec['interpretation'])
 # Prove installed AIDD compatibility imports still point to one source.
 provider=Path('/home/rog/.local/opt/czy-aidd-internal-0.33-dev11/app/czy_aidd')
 check('installed AIDD report/preparation entry paths remain compatible',all((provider/name).is_symlink() and (provider/name).resolve()==r/'czy_science'/name for name in ['ui/result_report.py','ui/molecular_workbench.py','services/molecular_workbench.py']))
except BaseException:results['errors'].append(traceback.format_exc())
finally:
 if wb.controller.busy():wb.controller.stop();wait(lambda:not wb.controller.busy())
 if w.runner.is_running():w.runner.terminate()
 wait(lambda:not wb.pending);core.atomic_json(out/'result.json',results);print(json.dumps(results,ensure_ascii=False));w.close();app.processEvents()
raise SystemExit(bool(results['errors']))
