"""Native coupled-input gate blocks unsupported pressure/FEP before staging; fixed-volume run remains real."""
import argparse,json,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QEventLoop,QTimer
from czy_workbench import core
from czy_workbench.standalone import create_window
app=QApplication([]);core.SETTINGS=out/'settings.json';w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.show();wb=w.workbench;notices=[];wb.notice=notices.append;result=dict(checks=[],errors=[])
def pump():loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
def wait(test,seconds=180):
    end=time.monotonic()+seconds
    while time.monotonic()<end:
        pump()
        if test():return
    raise TimeoutError(str(notices))
def check(name,value):
    if not value:raise AssertionError(name+': '+str(notices))
    result['checks'].append(name)
try:
    wait(lambda:len(wb.settings.results)==9 and not wb.pending);project=out/'project';project.mkdir();w.project_path_input.setText(str(project));wb.navigate('qmmm');page=wb.qmmm;page.qmmm_example();source=Path(page.mdp.text());digest=core.sha256(source);base=source.read_text();count=len(wb.controller.records)
    for name,raw,label in [('pressure',base.replace('pcoupl = no','pcoupl = C-rescale'),'virial'),('fep',base+'\nfree-energy = yes\n','B 态')]:
        local=out/(name+'.mdp');local.write_text(raw);page.mdp.setText(str(local));page.prepare(True);pump();check('native '+name+' request is blocked before local job or staging',len(wb.controller.records)==count and not wb.controller.busy() and any(label in n for n in notices));check(name+' original local parameter file is unchanged',local.read_text()==raw)
    page.mdp.setText(str(source));page.prepare(True);wait(lambda:not wb.controller.busy());record=wb.controller.records[-1];folder=Path(record['directory']);check('fixed-volume coupled route still executes real GROMACS-CP2K',record['status']=='process_succeeded' and (folder/'run.tpr').is_file() and (folder/'qmmm.edr').is_file());check('the exact original MDP is preserved beside explicit generated QM settings',core.sha256(source)==digest and core.sha256(folder/'original_mdp'/source.name)==digest and 'pcoupl = no' in (folder/'workbench_qmmm.mdp').read_text());page.grab().save(str(out/'qmmm-conditions.png'))
except BaseException:result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
    if wb.controller.busy():wb.controller.stop();wait(lambda:not wb.controller.busy())
    wait(lambda:not wb.pending);result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);wb.structure.history.mark_saved();w.close();app.processEvents()
print(json.dumps(result,ensure_ascii=False));raise SystemExit(not result['passed'])
