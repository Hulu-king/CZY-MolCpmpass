"""Final native catalog, correlation translation/readback and original quantum-route verification."""
import argparse,json,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QEventLoop,QTimer
from czy_workbench import core,__version__
from czy_workbench.standalone import create_window
from czy_workbench.capabilities import load_matrix
from czy_workbench.molecular_quantum_options import QuantumOptionsDialog
app=QApplication([]);core.SETTINGS=out/'settings.json';w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.show();wb=w.workbench;s=wb.molecular_workspace;page=wb.structure;notices=[];wb.notice=notices.append;result=dict(checks=[],errors=[])
def pump():loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
def wait(test):
    end=time.monotonic()+180
    while time.monotonic()<end:
        pump()
        if test():return
    raise TimeoutError(str(notices))
def idle():return not wb.pending and not wb.controller.busy() and not s.job
def check(name,value):
    if not value:raise AssertionError(name+': '+str(notices))
    result['checks'].append(name)
try:
    wait(lambda:len(wb.settings.results)==9 and idle());matrix=load_matrix();check('native version and default six-level feature catalog are the current development snapshot',__version__==matrix['version']=='0.12.0.dev7' and len(matrix['features'])==55 and {'SCF-STABILITY','SADDLE','WEIGHTED-FES','CORRELATED'}<={row['id'] for row in matrix['features']});project=out/'project';project.mkdir();w.project_path_input.setText(str(project));page.smiles.setText('[H][H]');page.build_molecule();wait(idle)
    s.quantum_method.setText('PBE0');s.basis.setText('def2-svp');s.total_charge.setText('0');s.multiplicity.setText('1');s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));dialog=QuantumOptionsDialog(s);dialog.show();dialog.stability.setCurrentIndex(dialog.stability.findData('internal_external'));dialog.dft_grid.setCurrentIndex(dialog.dft_grid.findData(5));w.presentation.set_language('en',persist=False);pump();w.presentation.apply();check('new scientific option title and task label translate through native language controls',dialog.windowTitle()=='Electronic-structure options' and s.quantum_task.itemText(s.quantum_task.findData('ts'))=='Local saddle refinement');dialog.save();correlated=s.show_correlated();w.presentation.apply();check('correlated title and controls translate with native language settings',correlated.windowTitle()=='Correlated Single Points and Electronic Energy Differences' and correlated.run.text()=='Run correlated single point');correlated.close();stamp=s.stamp();s.start_quantum(s.make_quantum());wait(idle);r=s.external_result
    check('final native PBE0 interface executes explicit grid 5 with stable unchanged reference',r and r['method']=='PBE0' and r['normal'] and r['engine_identity']['dft_grid_level']==5 and r['scf_stability']['requested_checks_passed'] and r['scf_stability']['reference_unchanged'] and r['engine_identity']['resolved_xc_components'][1]==[[406,1.]])
    check('final single-point job preserves current molecular coordinates and native source receipt',s.stamp()==stamp and core.sha256(r['source'])==r['source_sha256'])
    guides=[];wb.show_text=lambda title,body:guides.append((title,body));wb.show_guide();check('native English help uses the current correlation guide and retains original scientific workflows',__version__ in guides[-1][0] and 'Correlated Single Points' in guides[-1][1] and '1D reweighted free energy' in guides[-1][1]);w.presentation.set_language('zh_CN',persist=False);wb.show_guide();check('native Chinese help opens the current guide rather than the older hardcoded snapshot',__version__ in guides[-1][0] and '关联单点与电子能差' in guides[-1][1] and '一维自由能' in guides[-1][1]);w.resize(1440,960);w.grab().save(str(out/'desktop.png'))
except BaseException:result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
    if wb.controller.busy():wb.controller.stop();wait(idle)
    wait(lambda:not wb.pending);result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);page.history.mark_saved();w.close();app.processEvents()
print(json.dumps(result));raise SystemExit(not result['passed'])
