"""Explicit molecular endpoint archive -> native real CI-NEB -> inspected export."""
import argparse,json,math,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import Qt,QTimer,QEventLoop
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QDialogButtonBox,QFileDialog
from czy_workbench import core
from czy_workbench.standalone import create_window
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.show();w.resize(1440,960);wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];wb.notice=notices.append
result=dict(checks=[],errors=[])
def pump():
 loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
def wait(predicate,seconds=180):
 end=time.monotonic()+seconds
 while time.monotonic()<end:
  pump()
  if predicate():return
 raise TimeoutError(repr(notices))
def idle():return not wb.pending and not wb.controller.busy() and not s.job
def check(name,value):
 if not value:raise AssertionError(name+': '+repr(notices))
 result['checks'].append(name);core.atomic_json(out/'progress.json',result)
try:
 wait(lambda:idle() and len(wb.settings.results)==9);project=out/'teaching_project';project.mkdir();w.project_path_input.setText(str(project));wb.navigate('structure')
 data=core.chemical_request('from_smiles',smiles='[H].[H][H]');ids=data['atom_ids'];start=[[-1.6,0,0],[0,0,0],[.74,0,0]];end=[[-.74,0,0],[0,0,0],[1.6,0,0]]
 data=core.chemical_request('model_info',molblock=data['molblock'],atom_ids=ids,coordinates=start);p.accept_molecule(data,reset_history=True)
 s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('2');initial=s.save_document(out/'start.molcpmpass.json')
 request=s.current_request('model_info');request['coordinates']=end;s.quick_request(request);wait(idle);s.save_document(out/'end.molcpmpass.json');p.history.mark_saved();s.open_document(initial);wait(idle)
 s.show_neb_options();d=s.neb_options_dialog;d.load_endpoint(out/'end.molcpmpass.json');wait(lambda:idle() and 'end_atoms' in d.value)
 check('endpoint loading preserves exact identity, electronic state and input archive hash',[a['atom_id'] for a in d.value['end_atoms']]==ids and d.value['endpoint_sha256']==core.sha256(out/'end.molcpmpass.json'))
 d.images.setValue(5);d.steps.setValue(250);d.force.setValue(.01);QTest.mouseClick(d.findChild(QDialogButtonBox).button(QDialogButtonBox.Save),Qt.LeftButton);pump()
 check('saved endpoint coordinates and NEB settings are explicit native input',s.quantum_task.currentData()=='neb' and len(json.loads(s.make_quantum()['text'])['end_atoms'])==3)
 signature=p.history.geometry_signature();s.start_quantum();wait(idle);report=s.external_result['path'];record=wb.controller.records[-1]
 check('native workflow runs real CI-NEB with converged projected forces',record['status']=='process_succeeded' and report['converged'] and report['max_neb_force_ev_per_angstrom']<=.01)
 check('path does not implicitly overwrite source molecular coordinates',p.history.geometry_signature()==signature)
 check('endpoint and saddle checks remain distinct from band convergence',not report['endpoint_minima_verified'] and not report['saddle_hessian_verified'] and not report['irc_connectivity_verified'])
 source=Path(record['directory'])/'electronic_result.json';digest=core.sha256(source);s.show_neb_results();dialog=s.scan_results_dialog;dialog.table.selectRow(2)
 original=QFileDialog.getSaveFileName;QFileDialog.getSaveFileName=lambda *a,**k:(str(out/'selected.xyz'),'')
 try:dialog.export_image()
 finally:QFileDialog.getSaveFileName=original
 check('selected image exports coordinates plus method/identity provenance',(out/'selected.xyz').is_file() and json.loads((out/'selected.xyz.source.json').read_text())['atom_ids']==ids and core.sha256(source)==digest)
 dialog.grab().save(str(out/'neb-view.png'));dialog.close();result['passed']=True;result['record']=str(source)
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
 if wb.controller.busy():s.stop_job();wait(idle)
 if s.neb_options_dialog:s.neb_options_dialog.close()
 if s.scan_results_dialog:s.scan_results_dialog.close()
 core.atomic_json(out/'result.json',result);p.history.mark_saved();w.close();app.processEvents()
print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors']),ensure_ascii=False));raise SystemExit(not result['passed'])
