"""Coupled GROMACS-CP2K forces vs independent rigid-MM translation energy differences."""
import argparse,json,re,shutil,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from czy_workbench import core
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
examples=ROOT/'packaging/workbench/examples';reference=ROOT/'exports/qmmm_gpu_validation_20261029/runs/joint_cpu_0/run_cp2k.inp'
program=core.configuration()['gromacs_qmmm'];environment=core.environment(program,2);result=dict(checks=[],runs=[],errors=[],scope='Neutral singlet QM water + rigid MM water in the existing periodic teaching model; rigid MM x translation only. Not a boundary/link-atom, chemical mechanism or biological-system validation.')
source_hashes={str(p):core.sha256(p) for p in [examples/'two_water.gro',examples/'two_water.top',examples/'two_water.ndx',examples/'two_water.mdp',reference]}
template=reference.read_text().replace('EPS_SCF 5.0E-8','EPS_SCF 1.0E-10').replace('MAX_SCF 20','MAX_SCF 100').replace('SCF_GUESS RESTART','SCF_GUESS ATOMIC')
core.validate_cp2k_joint(template,0,1)
def check(name,value,**evidence):
 result['checks'].append(dict(name=name,passed=bool(value),**evidence));core.atomic_json(out/'progress.json',result)
 if not value:raise AssertionError(name)
def run(name,translation_nm):
 directory=out/name;directory.mkdir();atoms=core.load_simple_atoms(examples/'two_water.gro')
 lines=['Coupled derivative trial; nm',str(len(atoms))]
 for i,a in enumerate(atoms):
  x=a.x/10+(translation_nm if i>=3 else 0.);lines.append(f'{int(a.resid):5d}{a.residue:<5}{a.name:>5}{i+1:5d}{x:12.7f}{a.y/10:12.7f}{a.z/10:12.7f}')
 lines.append('2.4 2.4 2.4');(directory/'system.gro').write_text('\n'.join(lines)+'\n')
 for source in ['two_water.top','two_water.ndx']:shutil.copy2(examples/source,directory/source)
 mdp=core.qm_mdp((examples/'two_water.mdp').read_text(),'QMatoms',0,1,'INPUT')+'\nnstfout = 1\nnstxout = 1\n';(directory/'joint.mdp').write_text(mdp);(directory/'custom.inp').write_text(template)
 specs=[('grompp',['grompp','-c','system.gro','-p','two_water.top','-f','joint.mdp','-n','two_water.ndx','-qmi','custom.inp','-o','run.tpr'],''),('mdrun',['mdrun','-s','run.tpr','-deffnm','joint','-ntomp','2'],''),('energy',['energy','-f','joint.edr','-o','potential.xvg','-dp'],'Potential\n0\n'),('forces',['dump','-f','joint.trr'],'')]
 for label,args,stdin in specs:
  with (directory/(label+'.log')).open('x') as stream:process=subprocess.run([program,*args],cwd=directory,env=environment,input=stdin,text=True,stdout=stream,stderr=subprocess.STDOUT,timeout=180)
  if process.returncode:raise RuntimeError(str(directory)+' '+label+' failed')
 cpoutputs=list(directory.glob('*cp2k.out'))
 if not cpoutputs or any(core.parse_cp2k_output(p)['scf_failure'] for p in cpoutputs):raise ValueError('CP2K SCF 未通过检查')
 rows=[line.split() for line in (directory/'potential.xvg').read_text().splitlines() if line.strip() and not line.startswith(('#','@'))];energy=float(rows[-1][1])
 token=r'[+\-0-9.eEdD]+';force=re.findall(r'f\[\s*\d+\]\s*=\s*\{\s*('+token+r'),\s*('+token+r'),\s*('+token+r')\s*\}',(directory/'forces.log').read_text());force=[[float(x.replace('D','E')) for x in row] for row in force]
 if len(force)!=6:raise ValueError('联合力的原子数与明确映射不匹配')
 data=dict(name=name,translation_nm=translation_nm,energy_kj_mol=energy,forces_kj_mol_nm=force,directory=str(directory));result['runs'].append(data);core.atomic_json(out/'progress.json',result);return data
try:
 zero=run('reference',0.);analytic=sum(p[0] for p in zero['forces_kj_mol_nm'][3:]);differences=[]
 for h in [.0002,.0001]:
  plus=run('plus_'+str(h),h);minus=run('minus_'+str(h),-h);finite=-(plus['energy_kj_mol']-minus['energy_kj_mol'])/(2*h);differences.append(abs(analytic-finite))
  check('rigid MM translation force agrees with coupled energy derivative at h='+str(h),abs(analytic-finite)<2.,analytic_force_kj_mol_nm=analytic,finite_difference_force_kj_mol_nm=finite,absolute_difference=abs(analytic-finite),tolerance_kj_mol_nm=2.)
 check('both finite-difference step sizes agree within the declared tolerance',max(differences)<2.)
 check('all original example inputs and prior evidence remain byte-identical',all(core.sha256(p)==digest for p,digest in source_hashes.items()))
 result.update(passed=True,source_hashes=source_hashes,program_sha256=core.sha256(program),energy_unit='kJ/mol',force_unit='kJ/mol/nm')
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc())
core.atomic_json(out/'result.json',result);print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors'])));raise SystemExit(not result['passed'])
