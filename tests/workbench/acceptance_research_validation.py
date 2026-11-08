"""Native MD/pose diagnostics and source-derived real IRC with read-only playback."""
import argparse,json,math,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import Qt,QTimer,QEventLoop,QCoreApplication,QEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QPushButton,QFileDialog
from czy_workbench import core
from czy_workbench.standalone import create_window
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();wb=w.workbench;s=wb.molecular_workspace;p=wb.structure;notices=[];plots=[];wb.notice=notices.append;wb.plot=lambda *a,**k:plots.append(a)
result=dict(checks=[],errors=[],gaussian_invoked=False)
def pump(ms=30):
 loop=QEventLoop();QTimer.singleShot(ms,loop.quit);loop.exec()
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
def click(dialog,text):QTest.mouseClick(next(b for b in dialog.findChildren(QPushButton) if b.text()==text),Qt.LeftButton);pump()
def js(web,code):
 a=[];web.page().runJavaScript(code,a.append);wait(lambda:bool(a),20);return a[0]
base=ROOT/'exports/research_extensions_20261104'
try:
 wait(lambda:idle() and len(wb.settings.results)==9);project=out/'teaching_project';project.mkdir();w.project_path_input.setText(str(project));wb.navigate('statistics')
 wb.statistics.md_diagnostics();d=wb.statistics.md_dialog;energy=base/'md-second/water/nve-energy.xvg';digest=core.sha256(energy);d.path.setText(str(energy));d.ensemble.setCurrentText('NVE')
 for key,value in dict(atom_count=1947,degrees_of_freedom=3891,expected_duration_ps=4,drift_limit_kj_mol_atom_ns=.5,target_temperature_K=300).items():d.fields[key].setText(str(value))
 click(d,'读取并检查');check('native MD dialog reads real trajectory energies and configured numerical criteria',d.result and d.result['configured_checks_passed'] and not d.result['scientifically_validated'])
 click(d,'绘制守恒量');check('MD plot receives actual ps and kJ/mol data',plots and plots[-1][2]=='Time / ps' and len(plots[-1][0])==d.result['samples'])
 original=QFileDialog.getSaveFileName;QFileDialog.getSaveFileName=lambda *a,**k:(str(out/'md-check.json'),'')
 try:click(d,'保存检查结果 JSON')
 finally:QFileDialog.getSaveFileName=original
 check('MD inspection export preserves the original energy file and its source digest',core.sha256(energy)==digest and json.loads((out/'md-check.json').read_text())['source_sha256']==digest);d.grab().save(str(out/'md-check.png'));d.close()
 wb.statistics.pose_comparison();d=wb.statistics.pose_dialog;reference=base/'docking-first/crystal-benzene.sdf';poses=base/'docking-first/seed_17389/poses.sdf';d.paths['reference'].setText(str(reference));d.paths['poses'].setText(str(poses));click(d,'比较重原子 RMSD');wait(lambda:not wb.pending and d.result is not None)
 check('native pose comparison processes actual docking poses with symmetry and no alignment',d.table.rowCount()>0 and not d.result['alignment_applied'] and d.result['poses'][0]['rmsd_angstrom']<2 and d.result['poses'][0]['symmetry_mappings']==12)
 original=QFileDialog.getSaveFileName;QFileDialog.getSaveFileName=lambda *a,**k:(str(out/'pose-check.json'),'')
 try:click(d,'保存比较及来源副本')
 finally:QFileDialog.getSaveFileName=original
 check('pose export includes byte-identical immutable reference and candidate copies',core.sha256(out/'pose-check_sources/reference.sdf')==core.sha256(reference) and core.sha256(out/'pose-check_sources/poses.sdf')==core.sha256(poses));d.grab().save(str(out/'pose-check.png'));d.close()
 p.history.mark_saved();wb.desktop.open_paths([str(base/'neb-desktop-first/start.molcpmpass.json')]);wait(idle)
 source=next((base/'neb-desktop-first/teaching_project/workbench_runs').glob('*/electronic_result.json'));check('native validated NEB source can be reopened for a derived calculation',wb.desktop.open_paths([str(source)]))
 signature=p.history.signature(p.history.capture());position=p.history.position;s.show_irc_options();d=s.irc_options_dialog;click(d,'检查并运行双向 IRC');wait(idle,300)
 data=s.external_result;record=wb.controller.records[-1]
 check('native action performs a fresh saddle Hessian and both real IRC branches',record['status']=='process_succeeded' and data.get('irc',{}).get('complete') and len(data['irc']['branches'])==2 and sum(f<0 for f in data['frequencies'])==1)
 check('derived calculation retains exact parent source bytes and unchanged molecular document',core.sha256(Path(record['directory'])/'derived_source.json')==core.sha256(source) and p.history.signature(p.history.capture())==signature and p.history.position==position)
 s.show_path_view();viewer=s.path_view_dialog;wait(lambda:js(viewer.web,'window.pathLoaded===true||!!window.pathError'));check('path viewer loads the actual IRC atom sequence',not js(viewer.web,'window.pathError||null') and js(viewer.web,'window.pathComponent.structure.atomCount')==3)
 viewer.slider.setValue(viewer.slider.maximum());pump(100);expected=viewer.groups[0][1][-1]['coordinates_angstrom'][0]
 actual=json.loads(js(viewer.web,'JSON.stringify([window.pathComponent.structure.atomStore.x[0],window.pathComponent.structure.atomStore.y[0],window.pathComponent.structure.atomStore.z[0]])'))
 check('image selection displays actual computed angstrom coordinates',math.dist(actual,expected)<2e-5)
 old=viewer.slider.value();QTest.mouseClick(viewer.play,Qt.LeftButton);pump(350);QTest.mouseClick(viewer.play,Qt.LeftButton)
 check('path playback changes the view while preserving source scientific coordinates and undo',viewer.slider.value()!=old and p.history.signature(p.history.capture())==signature and p.history.position==position)
 viewer.grab().save(str(out/'irc-playback.png'));viewer.close();result['passed']=True;result['irc_record']=record['directory']
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
 for widget in [getattr(wb.statistics,'md_dialog',None),getattr(wb.statistics,'pose_dialog',None),s.path_view_dialog,s.irc_options_dialog]:
  if widget:widget.close()
 if wb.controller.busy():s.stop_job();wait(idle)
 core.atomic_json(out/'result.json',result);p.history.mark_saved();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete);w.close();app.processEvents()
print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors']),ensure_ascii=False));raise SystemExit(not result['passed'])
