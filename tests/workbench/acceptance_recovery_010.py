"""Actual CPU two-water checkpoint continuation; no production/scientific claim."""
from pathlib import Path
import sys,json,time,shutil,traceback,os
r=Path(__file__).resolve().parents[2];sys.path.insert(0,str(r))
from czy_workbench import core,recovery
from czy_workbench.ui import RunController
from PySide6.QtCore import QObject,QCoreApplication,QEventLoop,QTimer
out=r/('exports/completion_010/'+os.environ.get('CZY_RECOVERY_ACCEPTANCE_NAME','recovery_actual'));out.mkdir(exist_ok=False)
app=QCoreApplication([])
class Host(QObject):
    class Runner:
        def is_running(self):return False
    runner=Runner()
host=Host();controller=RunController(host);checks=[];results={'checks':checks,'errors':[]}
def run(record):
    controller.start(record);deadline=time.monotonic()+60
    while controller.busy() and time.monotonic()<deadline:
        loop=QEventLoop();QTimer.singleShot(20,loop.quit);loop.exec()
    assert not controller.busy(),'timeout';return controller.records[-1]
def check(name,value):
    assert value,name;checks.append(name)
try:
    tpr=r/'exports/completion_010/checkpoint_teaching_v3/water.tpr';gmx=str(r/'runtime/gromacs/bin/gmx')
    args=['mdrun','-s','water.tpr','-deffnm','water','-nsteps','20','-ntmpi','1','-ntomp','1','-nb','cpu','-reprod']
    record=core.new_run(out/'workbench_runs','gromacs_teaching',gmx,args,files=[tpr],threads=1)
    initial=run(record);contract=initial['checkpoint_contracts'][-1]
    check('checkpoint recorded from observed mdrun',contract['observation']['step']==20 and contract['observation']['remaining'])
    originals={p:core.sha256(p) for p in Path(initial['directory']).iterdir() if p.is_file()}
    new=recovery.prepare_continuation(initial,out/'workbench_runs')
    final=run(new);core.atomic_json(out/'continued_result.json',final)
    check('actual noappend continuation succeeds',final['status']=='process_succeeded')
    latest=final['checkpoint_contracts'][-1]['observation'];check('checkpoint progressed from 20 to sealed endpoint 40',latest['step']==40 and not latest['remaining'])
    check('original data remains byte-identical',all(core.sha256(p)==v for p,v in originals.items()))
    try:recovery.prepare_continuation(initial,out/'workbench_runs')
    except FileExistsError:checks.append('durable claim prevents duplicate continuation')
    else:raise AssertionError('duplicate permitted')
    # Corruption is never accepted as a reason to restart from coordinates.
    changed=dict(initial);changed['checkpoint_contracts']=[dict(contract,tpr_sha256='invalid')]
    try:recovery.prepare_continuation(changed,out/'workbench_runs')
    except ValueError:checks.append('changed sealed input blocks recovery')
    else:raise AssertionError('changed input accepted')
    # A dead, observed process can be reconciled from the pre-launch seal after
    # an application crash, keeping its original running record untouched.
    stale=core.new_run(out/'crash/workbench_runs','gromacs_teaching',gmx,args,files=[tpr],threads=1)
    stale=run(stale);stale['status']='running';stale['process_identity']={'pid':2147483647,'start_ticks':'0','boot_id':'unavailable'}
    for c in stale['checkpoint_contracts']:c.pop('observation',None)
    core.atomic_json(Path(stale['directory'])/'run.json',stale);before=core.sha256(Path(stale['directory'])/'run.json')
    restored=recovery.prepare_continuation(stale,out/'crash/workbench_runs')
    check('crashed application reconciles without rewriting original record',before==core.sha256(Path(stale['directory'])/'run.json'))
    check('crash-reconciled checkpoint actually continues',run(restored)['checkpoint_contracts'][-1]['observation']['step']==40)
except BaseException:results['errors'].append(traceback.format_exc())
finally:core.atomic_json(out/'result.json',results);print(json.dumps(results,ensure_ascii=False))
raise SystemExit(bool(results['errors']))
