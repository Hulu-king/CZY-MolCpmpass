"""Real manually drawn implicit-H molecule cannot silently become another quantum system."""
import argparse,hashlib,json,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QPointF,QTimer,QEventLoop
from PySide6.QtTest import QTest
from czy_workbench import core
from czy_workbench.standalone import create_window
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.show();wb=w.workbench;s=wb.molecular_workspace;page=wb.structure;result=dict(checks=[],errors=[],implementation_sha256=core.sha256(ROOT/'czy_workbench/molecular_correlated.py'))
def wait(test):
 end=time.monotonic()+120
 while time.monotonic()<end:
  loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
  if test():return
 raise TimeoutError('Manual input probe did not settle')
def idle():return not wb.pending and not s.drawing_busy and not s.draw_queue and not wb.controller.busy()
def check(name,value):
 if not value:raise AssertionError(name)
 result['checks'].append(name)
try:
 wait(lambda:len(wb.settings.results)==9 and idle());s.new_molecule();s.element.setCurrentText('C');QTest.mouseClick(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,s.canvas.mapFromScene(QPointF(0,0)));wait(idle);graph=page.chemical_graph
 check('physical manual carbon click represents methane with four implicit hydrogens',graph['properties']['formula']=='CH4' and graph['properties']['implicit_hydrogens']==4 and len(page.model.atoms)==1)
 d=s.show_correlated();d.charge.setText('0');d.multiplicity.setText('1');d.confirmed.setChecked(True);observed=None;error=None;stamp=s.stamp();records=len(wb.controller.records)
 try:observed=d.request()
 except ValueError as exc:error=str(exc)
 if observed:(out/'observed-wrong-composition-request.json').write_text(json.dumps(observed,ensure_ascii=False,indent=2)+'\n')
 result['observed_error']=error;check('correlation request refuses implicit hydrogens before a different atomic system can be staged',error is not None and '氢' in error and observed is None)
 check('input refusal preserves the manually drawn molecule and creates no scientific job',s.stamp()==stamp and len(wb.controller.records)==records and d.job is None and idle());d.close()
except BaseException:result['errors'].append(traceback.format_exc())
finally:
 result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);page.history.mark_saved();w.close();app.processEvents()
print(json.dumps(result,ensure_ascii=False));raise SystemExit(not result['passed'])
