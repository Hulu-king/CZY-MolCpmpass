"""Real-display local rendering and PLUMED acceptance; isolated teaching inputs."""
from pathlib import Path
import json,os,sys,time,traceback
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from czy_workbench import core
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QEventLoop,QTimer
from PySide6.QtTest import QTest
from czy_workbench.standalone import create_window
out=ROOT/('exports/reliability_090/'+os.environ.get('CZY_ACCEPTANCE_NAME','desktop'));out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
app=QApplication([]);w,m=create_window(app,str(out/'project'),preferences=out/'preferences.json');w.resize(1280,900);w.show();wb=w.workbench
result={'checks':[],'errors':[]}
wb.notice=lambda text:(_ for _ in ()).throw(ValueError(text))
def wait(test,seconds=60):
 end=time.monotonic()+seconds
 while time.monotonic()<end:
  loop=QEventLoop();QTimer.singleShot(50,loop.quit);loop.exec()
  if test():return
 raise TimeoutError('Desktop acceptance timed out')
def check(name,value):
 assert value,name;result['checks'].append(name)
try:
 wait(lambda:len(wb.settings.results)==9 and not wb.pending)
 wb.navigate('structure');molecule=core.chemical_request('from_smiles',smiles='CCO');wb.structure.accept_molecule(molecule)
 # Rapid refresh must publish the latest structure, regardless of load completion order.
 other=core.chemical_request('from_smiles',smiles='O');wb.structure.accept_molecule(other);wb.structure.accept_molecule(molecule)
 ngl=[]
 for _ in range(200):
  wb.structure.web.page().runJavaScript('JSON.stringify({loaded:window.loaded,atoms:typeof stage!=="undefined"&&stage.compList.length?stage.compList[0].structure.atomCount:0})',lambda value:ngl.append(value))
  loop=QEventLoop();QTimer.singleShot(100,loop.quit);loop.exec()
  if ngl and json.loads(ngl[-1] or '{}').get('loaded') and json.loads(ngl[-1] or '{}').get('atoms')==9:break
 result['ngl_observations']=ngl[-5:]
 w.grab().save(str(out/'structure.png'))
 check('NGL real-display ethanol atoms',bool(ngl) and json.loads(ngl[-1] or '{}').get('atoms')==9)
 w.grab().save(str(out/'structure.png'))
 xyz=out/'distance.xyz';xyz.write_text('2\n10 10 10\nH 0 0 0\nH 1 0 0\n2\n10 10 10\nH 0 0 0\nH 2 0 0\n')
 page=wb.plumed;page.mode.setCurrentIndex(0);page.coordinate.setText(str(xyz));page.editor.setPlainText('UNITS LENGTH=A\nd: DISTANCE ATOMS=1,2 NOPBC\nPRINT ARG=d FILE=COLVAR STRIDE=1\n');page.prepare(True);wait(lambda:not wb.controller.busy())
 r=wb.controller.records[-1];check('real PLUMED driver quality gate',r['status']=='process_succeeded' and r['output_validation']['status']=='passed')
 fields,rows=core.parse_colvar(Path(r['directory'])/'COLVAR');check('PLUMED distance units',abs(rows[0][1]-1)<1e-6 and abs(rows[1][1]-2)<1e-6)
 hills=out/'HILLS';hills.write_text('#! FIELDS time d sigma_d height biasf\n#! SET multivariate false\n#! SET kerneltype gaussian\n0 0.2 0.1 1.0 10\n1 0.3 0.1 1.0 10\n')
 page.mode.setCurrentIndex(2);page.mdp.setText(str(hills));page.prepare(True);wait(lambda:not wb.controller.busy())
 r=wb.controller.records[-1];check('real PLUMED synthetic HILLS quality gate',r['status']=='process_succeeded' and r['output_validation']['status']=='passed')
 # Use a synthetic data series to test the new statistics UI without claiming MD validation.
 numbers=out/'series.csv';numbers.write_text('time,value\n'+'\n'.join(str(i)+','+str(i) for i in range(10)))
 wb.statistics.paths=[str(numbers)];wb.statistics.units.setText('x: ps; y: dimensionless')
 plot_original=wb.statistics.plot;wb.statistics.plot=lambda curves:None;wb.statistics.analyze();wb.statistics.plot=plot_original
 check('statistics UI numerical result',wb.statistics.result['summaries'][0]['mean']==4.5)
 wb.navigate('statistics');w.grab().save(str(out/'statistics.png'))
 w.presentation.set_language('en',persist=True);wb.navigate('chemistry');QTest.qWait(350);w.grab().save(str(out/'chemistry_en.png'))
 check('new navigation English',wb.nav_items['chemistry'].text(0)=='Stoichiometry')
 w.presentation.set_language('zh_CN',persist=True);QTest.qWait(350);wb.chemistry.calculate();w.grab().save(str(out/'chemistry_zh.png'))
 check('new navigation Chinese restored',wb.nav_items['chemistry'].text(0)=='反应配平与单位')
except Exception:result['errors'].append(traceback.format_exc())
finally:
 if wb.controller.busy():wb.controller.stop();wait(lambda:not wb.controller.busy())
 wait(lambda:not wb.pending)
 core.atomic_json(out/'result.json',result);print(json.dumps(result,ensure_ascii=False),flush=True);w.close();app.processEvents()
raise SystemExit(bool(result['errors']))
