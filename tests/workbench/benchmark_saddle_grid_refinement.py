"""Grid-refined saddle/IRC test; retain the preceding default-grid rotational failure."""
import argparse,copy,hashlib,json,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
import numpy as np
source=ROOT/'exports/research_continuation_20261104/ammonia-inversion-reviewed';reference=json.loads((source/'planar-saddle/result.json').read_text());minimum=json.loads((source/'minimum/result.json').read_text());result=dict(checks=[],runs=[],errors=[],scientifically_validated=False,protocol=dict(method='B3LYP',basis='aug-cc-pvdz',asymmetric_initial_guesses=3,gradient_tolerance_hartree_bohr=1e-5,trust_bohr=.08,max_trust_bohr=.2,max_steps=40,geometry_rmsd_limit_angstrom=.005,energy_difference_limit_hartree=1e-5,frequency_difference_limit_cm1=5.,initial_minimum_must_be_refused=True,irc_step_sqrt_amu_angstrom=.015,reference_source=str(source),source_sha256=hashlib.sha256((source/'planar-saddle/result.json').read_bytes()).hexdigest(),scope='Local NH3 first-order saddle refinement from near-saddle asymmetric guesses, not general TS discovery or a new quantitative barrier-model acceptance.',algorithm_reference='https://geometric.readthedocs.io/en/latest/transition.html'))
result['protocol']['finite_grid_hessian_symmetrization']=dict(maximum_raw_antisymmetry_hartree_bohr2=1e-4,record_each_evaluation=True,scope='Arithmetic symmetric part for P-RFO steps; raw finite-grid analytic Hessian retained at the final classification.')
result['protocol'].update(dft_grid_level=5,rigid_transform_energy_limit_hartree=1e-7,rigid_transform_rmsd_limit_angstrom=.001,preceding_failed_protocol='exports/research_continuation_20261104/saddle-numerical-reviewed/result.json',comparison_reference='New grid-5 frequency calculation on the independent planar saddle and new grid-5 minimum. No grid-3 energies mixed into grid-5 barriers or endpoints.')
(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n')
def save():(out/'progress.json').write_text(json.dumps(result,indent=2)+'\n')
def check(name,value,**details):result['checks'].append(dict(name=name,passed=bool(value),**details));save()
def xyz(state):return np.array([[atom[k] for k in ['x','y','z']] for atom in state['atoms']])
def rmsd(first,second):
    first=first-first.mean(axis=0);second=second-second.mean(axis=0);u,s,vt=np.linalg.svd(first.T@second);rotation=u@np.diag([1,1,np.linalg.det(u@vt)])@vt;return float(np.sqrt(np.mean(np.sum((first@rotation-second)**2,axis=1))))
def run(name,points,task='ts',expect_failure=False):
    directory=out/name;directory.mkdir();atoms=[dict(atom,atom_id='nh3-'+str(i),**{key:float(point[j]) for j,key in enumerate(['x','y','z'])}) for i,(atom,point) in enumerate(zip(reference['atoms'],points))];settings=dict(engine='pyscf',task=task,method='B3LYP',basis='aug-cc-pvdz',charge=0,multiplicity=1,threads=2,stability=dict(mode='internal_external'))
    settings['dft_grid_level']=5
    if task=='ts':settings['ts']=dict(max_steps=40,trust_bohr=.08,max_trust_bohr=.2,gradient_tolerance=1e-5)
    elif task=='irc':settings['irc']=dict(step_sqrt_amu_angstrom=.015,initial_displacement_sqrt_amu_angstrom=.03,steps=500,gradient_tolerance_hartree_per_bohr=1e-5)
    request=dict(atoms=atoms,settings=settings);(directory/'request.json').write_text(json.dumps(request,indent=2)+'\n')
    with (directory/'worker.log').open('x') as log:r=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=directory,stdout=log,stderr=subprocess.STDOUT,timeout=900)
    value=json.loads((directory/'result.json').read_text());result['runs'].append(dict(name=name,returncode=r.returncode));save()
    if r.returncode and not expect_failure:raise ValueError(name+': '+str(value.get('error')))
    return value
try:
    reference=run('planar-grid5',xyz(reference),'freq');minimum=run('minimum-grid5',xyz(minimum),'optfreq');check('grid-refined independent planar saddle and minimum retain their Hessian order',reference['stationary_geometry'] and sum(v<0 for v in reference['frequencies'])==1 and minimum['stationary_geometry'] and min(minimum['frequencies'])>20)
    base=xyz(reference);first=base.copy();first[0]+=[.02,-.01,.08];first[1]+=[.035,.015,-.005];second=base.copy();second[0]+=[-.025,.015,-.1];second[2]+=[.02,-.025,.01];angle=.73;rotation=np.array([[np.cos(angle),-np.sin(angle),0],[np.sin(angle),np.cos(angle),0],[0,0,1]]);third=first@rotation+np.array([1.7,-2.3,.6]);states=[]
    for i,points in enumerate([first,second,third]):
        r=run('asymmetric-'+str(i+1),points);states.append(r);s=r['saddle_optimization'];check('guess '+str(i+1)+' converges with stable reference, full gradient and exactly one imaginary mode',s['converged'] and s['final_hessian_first_order_verified'] and r['scf_stability']['requested_checks_passed'] and s['max_gradient_hartree_bohr']<=1e-5 and len([v for v in r['frequencies'] if v<0])==1,iterations=len(s['trajectory'])-1,maximum_gradient_hartree_bohr=s['max_gradient_hartree_bohr'])
        distance=rmsd(xyz(r),base);energy=abs(r['energy_hartree']-reference['energy_hartree']);frequency=abs(min(r['frequencies'])-min(reference['frequencies']));check('guess '+str(i+1)+' matches independent planar saddle geometry energy and imaginary curvature',distance<.005 and energy<1e-5 and frequency<5,aligned_rmsd_angstrom=distance,energy_difference_hartree=energy,imaginary_frequency_difference_cm1=frequency)
    check('rigid transformed guess retains the same optimized saddle',abs(states[0]['energy_hartree']-states[2]['energy_hartree'])<1e-7 and rmsd(xyz(states[0]),xyz(states[2]))<.001,energy_difference_hartree=abs(states[0]['energy_hartree']-states[2]['energy_hartree']),rmsd_angstrom=rmsd(xyz(states[0]),xyz(states[2])))
    refused=run('minimum-refused',xyz(minimum),expect_failure=True);check('a stable energy minimum cannot be relabeled as an optimized transition state',not refused['normal'] and '负曲率' in refused['error'])
    r=run('refined-saddle-irc',xyz(states[0]),'irc');branches=r['irc']['branches'];check('refined asymmetric saddle links to two converged descending IRC branches',r['irc']['complete'] and all(branch['converged'] for branch in branches));check('both refined-saddle IRC endpoints match independently verified minimum energy',all(abs(branch['points'][-1]['energy_hartree']-minimum['energy_hartree'])<1e-5 for branch in branches))
except BaseException:result['errors'].append(traceback.format_exc())
result['passed']=not result['errors'] and bool(result['checks']) and all(row['passed'] for row in result['checks']);(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result));raise SystemExit(not result['passed'])
