"""Current catalog, inactive excitation drafts, real WB97X SP/TDA-NTO and bilingual help."""
import argparse,json,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QEventLoop,QTimer
from czy_workbench import core,__version__
from czy_workbench.standalone import create_window
from czy_workbench.capabilities import load_matrix
from czy_workbench.molecular_quantum_options import QuantumOptionsDialog
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();wb=w.workbench;s=wb.molecular_workspace;page=wb.structure;notices=[];wb.notice=notices.append;result=dict(checks=[],errors=[])
def wait(test):
 end=time.monotonic()+180
 while time.monotonic()<end:
  loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
  if test():return
 raise TimeoutError(str(notices))
def idle():return not wb.pending and not wb.controller.busy() and not s.job
def check(name,value):
 if not value:raise AssertionError(name+': '+str(notices))
 result['checks'].append(name)
try:
 wait(lambda:len(wb.settings.results)==9 and idle());matrix=load_matrix();check('installed native version and all retained feature entries match the bounded snapshot',__version__==matrix['version']=='0.12.0.dev8' and len(matrix['features'])==56 and {'NTO','CORRELATED','RESPONSE','MD','QMMM'}<={r['id'] for r in matrix['features']});project=out/'project';project.mkdir();w.project_path_input.setText(str(project));page.smiles.setText('[H][H]');page.build_molecule();wait(idle);s.total_charge.setText('0');s.multiplicity.setText('1');s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('WB97X');s.basis.setText('cc-pvdz');s.quantum_options=dict(stability=dict(mode='internal_external'),dft_grid_level=5,excited=dict(method='TDA',states=1,nto=True,nto_state=1,nto_pairs=1),fields=dict(grid=32,margin_bohr=8.));s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));bundle=s.make_quantum();check('switching tasks retains the NTO draft but excludes inactive excitation settings from an SP request','excited' not in json.loads(bundle['text'])['settings'] and s.quantum_options['excited']['nto']);stamp=s.stamp();s.start_quantum(bundle);wait(idle);sp=s.external_result;sp_hash=core.sha256(sp['source']);check('native WB97X SP runs with explicit real range-separated fractions',sp['normal'] and sp['method']=='WB97X' and sp['excited_states']is None and abs(sp['engine_identity']['xc_range_separation']['omega_bohr_inverse']-.3)<1e-12 and s.stamp()==stamp);count=len(notices);s.show_nto();check('NTO menu on a ground-state result returns a useful notice instead of a missing-value exception',len(notices)==count+1)
 s.quantum_task.setCurrentIndex(s.quantum_task.findData('excited'));s.start_quantum(s.make_quantum());wait(idle);r=s.external_result;n=s.show_nto();check('native range-separated TDA integrates with the actual source-bound NTO menu',r['method']=='WB97X' and r['excited_states']['nto']['state']==1 and len(r['fields'])==2 and n.result is r and s.stamp()==stamp);options=QuantumOptionsDialog(s);options.show();w.presentation.set_language('en',persist=False);w.presentation.apply();check('new NTO and response controls translate through native language settings',n.windowTitle()=='Natural Transition Orbitals (NTO)' and n.export_button.text()=='Export NTOs, electronic result and CUBE' and options.response_solver.itemText(options.response_solver.findData('dense'))=='Direct diagonalization');options.close();guides=[];wb.show_text=lambda title,body:guides.append((title,body));wb.show_guide();check('current English help contains response/NTO and retained quantum/MD workflows',__version__ in guides[-1][0] and 'Hermitian Casida' in guides[-1][1] and '1D reweighted free energy' in guides[-1][1]);w.presentation.set_language('zh_CN',persist=False);wb.show_guide();check('current Chinese help uses the current snapshot and full retained workflows',__version__ in guides[-1][0] and '自然跃迁轨道' in guides[-1][1] and '一维自由能' in guides[-1][1]);check('original completed SP bytes remain unchanged',core.sha256(sp['source'])==sp_hash);n.close();w.grab().save(str(out/'desktop.png'))
except BaseException:result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
 if wb.controller.busy():wb.controller.stop();wait(idle)
 wait(lambda:not wb.pending);result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);page.history.mark_saved();w.close();app.processEvents()
print(json.dumps(result));raise SystemExit(not result['passed'])
