"""Current app MDP generator -> actual CPU water EM/NVT/NPT/NVE -> unit-aware checks."""
import argparse,hashlib,json,os,re,subprocess,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QEventLoop,QTimer
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.quality import gromacs_method
from czy_workbench.md_diagnostics import load_energy_xvg,analyze_energy
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');wb=w.workbench;notices=[];wb.notice=notices.append
result=dict(checks=[],commands=[],errors=[],scope='Small rigid TIP3P water, generated app stage inputs with explicit teaching overrides. Numerical execution/invariant checks only; not long-run research equilibrium or force-field validation.')
def pump():
 loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
deadline=time.monotonic()+60
while wb.pending or len(wb.settings.results)!=9:
 pump()
 if time.monotonic()>deadline:raise TimeoutError('Environment probes')
work=out/'water';work.mkdir();w.project_path_input.setText(str(work));gmx=core.configuration()['gromacs'];environment=dict(os.environ,OMP_NUM_THREADS='2')
def check(name,value,**evidence):
 result['checks'].append(dict(name=name,passed=bool(value),**evidence));core.atomic_json(out/'progress.json',result)
 if not value:raise AssertionError(name)
def command(label,args,stdin=''):
 with (out/(label+'.log')).open('x') as stream:
  run=subprocess.run([gmx,*args],cwd=work,env=environment,input=stdin,text=True,stdout=stream,stderr=subprocess.STDOUT,timeout=240)
 result['commands'].append(dict(label=label,program=gmx,arguments=args,stdin=stdin,returncode=run.returncode))
 core.atomic_json(out/'progress.json',result)
 if run.returncode:raise RuntimeError(label+' failed; preserved '+str(out/(label+'.log')))
def mdp(name,stage,overrides):
 values=w.default_mdp_values(stage);values.update(dict(define='',rcoulomb='.9',rvdw='.9',nstenergy='10',nstlog='100',**overrides))
 text=w.generate_mdp_text_from_values(stage,values);(work/(name+'.mdp')).write_text(text);return text
def stage(name,source,checkpoint=None):
 arguments=['grompp','-f',name+'.mdp','-c',source,'-p','topol.top','-o',name+'.tpr','-po',name+'-processed.mdp']
 if checkpoint:arguments+=['-t',checkpoint]
 command(name+'-grompp',arguments);command(name+'-mdrun',['mdrun','-deffnm',name,'-ntmpi','1','-ntomp','2','-nb','cpu','-pme','cpu','-bonded','cpu','-update','cpu','-pin','off'])
 report=gromacs_method((work/(name+'.log')).read_text());check(name+' reaches normal end without explicit numerical/constraint failures',report['status']=='passed',method_observations=report)
try:
 command('version',['--version']);(work/'topol.top').write_text('#include "amber99sb-ildn.ff/forcefield.itp"\n#include "amber99sb-ildn.ff/tip3p.itp"\n\n[ system ]\nIsolated teaching water\n\n[ molecules ]\n')
 command('solvate',['solvate','-cs','spc216.gro','-box','2.7','2.7','2.7','-o','solv.gro','-p','topol.top']);atoms=int((work/'solv.gro').read_text().splitlines()[1])
 mdp('em','em',dict(nsteps='2000',emtol='1000'));stage('em','solv.gro')
 base={'tc-grps':'System','tau-t':'.1','ref-t':'300','dt':'.001','nstxout-compressed':'100'}
 mdp('nvt','nvt',dict(base,**{'nsteps':'2000','gen-seed':'17389'}));stage('nvt','em.gro')
 mdp('npt','npt',dict(base,**{'nsteps':'4000'}));stage('npt','nvt.gro','nvt.cpt')
 for name,dt,steps in [('nve','.001','4000'),('nve_half','.0005','8000')]:
  mdp(name,'md',dict(base,**{'dt':dt,'nsteps':steps,'tcoupl':'no','pcoupl':'no','tau-t':'','tc-grps':'','ref-t':'','tau-p':'','ref-p':'','pcoupltype':'','compressibility':''}));stage(name,'npt.gro','npt.cpt')
  command(name+'-energy',['energy','-f',name+'.edr','-o',name+'-energy.xvg'],'Potential\nKinetic-En.\nTotal-Energy\nTemperature\nPressure\nVolume\nDensity\n0\n')
  data=load_energy_xvg(work/(name+'-energy.xvg'));log=(work/(name+'.log')).read_text();match=re.search(r'Number of degrees of freedom.*?is\s+([0-9.]+)',log);dof=float(match[1]) if match else None
  if not dof:
   pp=(out/(name+'-grompp.log')).read_text();match=re.search(r'Number of degrees of freedom.*?is\s+([0-9.]+)',pp);dof=float(match[1]) if match else None
  check(name+' retains explicit temperature degrees of freedom from GROMACS',dof is not None,degrees_of_freedom=dof)
  report=analyze_energy(data,ensemble='NVE',atom_count=atoms,degrees_of_freedom=dof,expected_duration_ps=4.,drift_limit_kj_mol_atom_ns=.5,target_temperature_K=300.)
  core.atomic_json(out/(name+'-diagnostics.json'),report);check(name+' duration/equipartition/configured drift checks pass',report['configured_checks_passed'],drift=report['drift'])
 command('trajectory-check',['check','-f','nve.xtc'])
 full=json.loads((out/'nve-diagnostics.json').read_text());half=json.loads((out/'nve_half-diagnostics.json').read_text())
 fluctuation=lambda d:d['summaries']['total']['maximum']-d['summaries']['total']['minimum']
 check('halving integration step reduces total-energy fluctuation in this paired trial',fluctuation(half)<fluctuation(full),full_step_energy_range_kj_mol=fluctuation(full),half_step_energy_range_kj_mol=fluctuation(half))
 result.update(passed=True,atom_count=atoms,gromacs_program_sha256=core.sha256(gmx),mdp_generator_sha256=core.sha256(ROOT/'CZY_MolCpmpass.py'))
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc())
finally:
 core.atomic_json(out/'result.json',result);wb.structure.history.mark_saved();w.close();app.processEvents()
print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors'])));raise SystemExit(not result['passed'])
