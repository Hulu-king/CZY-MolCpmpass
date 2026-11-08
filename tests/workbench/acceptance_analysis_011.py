"""Actual ordinary two-water MD, legacy analysis gates and trajectory service.

Fresh teaching inputs only. No equilibrium or research applicability claim.
"""
from pathlib import Path
import sys,os,json,time,shutil,traceback
R=Path(__file__).resolve().parents[2];sys.path.insert(0,str(R))
from czy_workbench import core,outputs
from czy_workbench.ui import RunController
from czy_workbench.execution import ProjectLock
from czy_science.services import gromacs_view_trajectory as trajectory
from PySide6.QtCore import QCoreApplication,QObject,QEventLoop,QTimer
out=R/'exports/closure_011'/os.environ.get('CZY_ANALYSIS_ACCEPTANCE_NAME','analysis_first');out.mkdir(exist_ok=False)
app=QCoreApplication([])
class Host(QObject):
 class Runner:
  def is_running(self):return False
 runner=Runner()
host=Host();controller=RunController(host);results={'checks':[],'errors':[]}
def check(name,value):
 assert value,name;results['checks'].append(name)
def run(rec):
 controller.start(rec);end=time.monotonic()+120
 while controller.busy() and time.monotonic()<end:
  loop=QEventLoop();QTimer.singleShot(20,loop.quit);loop.exec()
 assert not controller.busy(),'timeout';return controller.records[-1]
try:
 base=R/'exports/completion_010/checkpoint_teaching_v3';gmx=str(R/'runtime/gromacs/bin/gmx')
 mdp=(base/'water.mdp').read_text()+'\nnstxout = 1\nnstvout = 0\nnstfout = 0\nnstxout-compressed = 1\n'
 args=['grompp','-c','two_water.gro','-p','two_water.top','-f','teaching.mdp','-o','md.tpr']
 rec=core.new_run(out/'workbench_runs','gromacs_analysis_teaching',gmx,args,files=[base/'two_water.gro',base/'two_water.top'],generated={'teaching.mdp':mdp},threads=1)
 steps=[dict(program=gmx,arguments=args),dict(program=gmx,arguments=['mdrun','-s','md.tpr','-deffnm','md','-ntmpi','1','-ntomp','1','-nb','cpu','-reprod'])]
 for args,stdin in [(['make_ndx','-f','md.tpr','-o','index.ndx'],'q\n'),(['energy','-f','md.edr','-o','energy.xvg'],'Potential\n0\n'),(['rms','-s','md.tpr','-f','md.xtc','-o','rmsd.xvg'],'0\n0\n'),(['rmsf','-s','md.tpr','-f','md.xtc','-o','rmsf.xvg'],'0\n'),(['gyrate','-s','md.tpr','-f','md.xtc','-o','gyrate.xvg'],'0\n'),(['sasa','-s','md.tpr','-f','md.xtc','-o','sasa.xvg'],'0\n0\n'),(['trjconv','-s','md.tpr','-f','md.xtc','-dump','0','-o','snapshot.pdb'],'0\n')]:steps.append(dict(program=gmx,arguments=args,stdin=stdin))
 rec['steps']=steps;core.atomic_json(Path(rec['directory'])/'run.json',rec);final=run(rec);core.atomic_json(out/'analysis_run.json',final)
 check('actual MD and seven legacy analysis/preparation substeps pass per-step gates',final['status']=='process_succeeded' and len(final['completed_steps'])==len(steps) and all(v['output_validation']['status']=='passed' for v in final['completed_steps']))
 directory=Path(final['directory']);before={p.name:core.sha256(p) for p in directory.iterdir() if p.is_file()}
 lease=ProjectLock();assert lease.acquire(out)
 try:result=trajectory.execute(out,gmx,directory/'md.tpr',directory/'md.xtc',directory/'index.ndx',whole=True,center=True,center_id=0,output_id=0,output_parent=out/'trajectory')
 finally:lease.release()
 receipt=result['receipt'];core.atomic_json(out/'trajectory_result.json',receipt)
 check('actual whole/center trajectory preprocessing retains frames atoms and times',receipt['status']=='complete' and receipt['source_check']['frames']==receipt['output_check']['frames'] and receipt['source_check']['atoms']==receipt['output_check']['atoms'])
 check('source MD trajectory and analysis inputs remain byte-identical',all(core.sha256(directory/name)==digest for name,digest in before.items()))
 invalid=core.new_run(out/'failure/workbench_runs','gromacs_invalid_teaching',gmx,['grompp','-f','bad.mdp','-c','two_water.gro','-p','two_water.top','-o','must_not_exist.tpr'],files=[base/'two_water.gro',base/'two_water.top'],generated={'bad.mdp':'integrator = deliberately_invalid\n'},threads=1)
 failed=run(invalid);check('real invalid GROMACS input fails and does not produce accepted TPR',failed['process_status']=='failed' and failed['status']=='process_failed' and not (Path(failed['directory'])/'must_not_exist.tpr').exists())
except BaseException:results['errors'].append(traceback.format_exc())
finally:core.atomic_json(out/'result.json',results);print(json.dumps(results,ensure_ascii=False))
raise SystemExit(bool(results['errors']))
