"""Native NH3 saddle, two IRC resolutions and endpoint minima; electronic model errors separate."""
import argparse,copy,hashlib,json,shutil,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--reuse');a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
import numpy as np
from pyscf import gto,scf,cc,lib
lib.num_threads(2);reference=ROOT/'exports/research_acceptance_20261104/thermo-numerical-reviewed/ammonia/result.json';seed=json.loads(reference.read_text());result=dict(checks=[],runs=[],errors=[],scientifically_validated=False,protocol=dict(method='B3LYP',basis='aug-cc-pvdz',source=str(reference),source_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),irc_steps=[.03,.015],initial_displacement=.03,gradient_tolerance_hartree_bohr=1e-5,endpoint_coordinate_tolerance_angstrom=.005,endpoint_energy_tolerance_hartree=1e-5,irc_refinement_energy_tolerance_hartree=1e-6,correlated_reference='CCSD(T)/aug-cc-pVDZ single points at the same B3LYP stationary geometries',electronic_barrier_model_error_limit_kj_mol=2.,scope='Ordinary gas-phase NH3 inversion. Special planar symmetry supplies a saddle guess; this is not a universal transition-state search or experimental rate/tunnelling validation.'))
(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n')
def save():(out/'progress.json').write_text(json.dumps(result,indent=2)+'\n')
def check(name,value,**details):result['checks'].append(dict(name=name,passed=bool(value),**details));save()
def run(name,atoms,task='freq',**extra):
    directory=out/name;settings=dict(engine='pyscf',method='B3LYP',basis='aug-cc-pvdz',task=task,charge=0,multiplicity=1,threads=2,max_steps=300);settings.update(extra);request=dict(atoms=atoms,settings=settings)
    previous=Path(a.reuse)/name if a.reuse else None
    if previous and (previous/'result.json').is_file() and json.loads((previous/'request.json').read_text())==request:
        cached=json.loads((previous/'result.json').read_text())
        if cached.get('normal') and (task!='irc' or cached.get('irc',{}).get('complete')):
            from czy_workbench.electronic_results import validate_result
            validate_result(cached,10);shutil.copytree(previous,directory);result['runs'].append(dict(name=name,reused_from=str(previous),result_sha256=hashlib.sha256((previous/'result.json').read_bytes()).hexdigest(),returncode=0));save();return cached
    directory.mkdir();(directory/'request.json').write_text(json.dumps(request,indent=2))
    with (directory/'worker.log').open('x') as log:p=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=directory,stdout=log,stderr=subprocess.STDOUT,timeout=600)
    r=json.loads((directory/'result.json').read_text());result['runs'].append(dict(name=name,returncode=p.returncode));save()
    if p.returncode:raise ValueError(name+': '+str(r.get('error')))
    return r
def atoms_at(xyz):return [dict(element=atom['element'],atom_id='nh3-'+str(i),isotope=atom.get('isotope',0),x=float(p[0]),y=float(p[1]),z=float(p[2])) for i,(atom,p) in enumerate(zip(seed['atoms'],xyz))]
def xyz(r):return np.array([[atom[k] for k in ['x','y','z']] for atom in r['atoms']])
def volume(points):return float(np.linalg.det(np.array(points)[1:]-np.array(points)[0]))
def rmsd(first,second):
    a=np.array(first)-np.mean(first,axis=0);b=np.array(second)-np.mean(second,axis=0);u,s,vt=np.linalg.svd(a.T@b);rotation=u@np.diag([1,1,np.linalg.det(u@vt)])@vt;return float(np.sqrt(np.mean(np.sum((a@rotation-b)**2,axis=1))))
try:
    minimum=run('minimum',atoms_at(xyz(seed)),'optfreq',stability=dict(mode='internal_external'));check('source minimum is stationary with six real vibrational modes and stable RHF/RKS reference',minimum['stationary_geometry'] and len(minimum['frequencies'])==6 and min(minimum['frequencies'])>20 and minimum['scf_stability']['requested_checks_passed'])
    plane=np.array([[0.,0.,0.]]+[[1.01*np.cos(angle),1.01*np.sin(angle),0.] for angle in [0,2*np.pi/3,4*np.pi/3]])
    saddle=run('planar-saddle',atoms_at(plane),'optfreq',stability=dict(mode='internal_external'));negatives=[v for v in saddle['frequencies'] if v < -20];check('planar stationary point has exactly one significant imaginary mode',saddle['stationary_geometry'] and len(negatives)==1 and sum(v<0 for v in saddle['frequencies'])==1,frequencies_cm1=saddle['frequencies'])
    paths=[];endpoints=[]
    for step in [.03,.015]:
        r=run('irc-'+str(step),atoms_at(xyz(saddle)),'irc',irc=dict(step_sqrt_amu_angstrom=step,initial_displacement_sqrt_amu_angstrom=.03,steps=500,gradient_tolerance_hartree_per_bohr=1e-5));paths.append(r['irc']);check('both IRC branches converge at step '+str(step),r['irc']['complete'])
        for branch in r['irc']['branches']:
            end=branch['points'][-1];points=end['coordinates_angstrom'];energies=[p['energy_hartree'] for p in branch['points']];check('IRC '+str(step)+' '+branch['direction']+' descends monotonically to a minimum energy neighborhood',all(b<a for a,b in zip(energies,energies[1:])) and abs(end['energy_hartree']-minimum['energy_hartree'])<1e-5,final_energy_hartree=end['energy_hartree'],oriented_volume_angstrom3=volume(points));endpoints.append(dict(irc_step=step,direction=branch['direction'],**end))
    refined=[p for p in endpoints if p['irc_step']==.015]
    for point in refined:
        r=run('endpoint-'+point['direction'],atoms_at(point['coordinates_angstrom']));check('independent endpoint '+point['direction']+' analytic Hessian verifies a real minimum',r['stationary_geometry'] and len(r['frequencies'])==6 and min(r['frequencies'])>20)
    check('two source-identity-preserving branches reach opposite NH3 pyramids',volume(refined[0]['coordinates_angstrom'])*volume(refined[1]['coordinates_angstrom'])<0)
    for direction in ['forward','backward']:
        pair=[p for p in endpoints if p['direction']==direction];delta=abs(pair[0]['energy_hartree']-pair[1]['energy_hartree']);distance=rmsd(pair[0]['coordinates_angstrom'],pair[1]['coordinates_angstrom']);check(direction+' IRC step refinement retains endpoint geometry and energy',delta<1e-6 and distance<.005,energy_difference_hartree=delta,aligned_rmsd_angstrom=distance)
    electronic_barrier=(saddle['energy_hartree']-minimum['energy_hartree'])*2625.4996394799;correlated=[]
    for name,state in [('minimum',minimum),('saddle',saddle)]:
        directory=out/('ccsd-t-'+name);directory.mkdir();mol=gto.M(atom=[(atom['element'],[atom[k] for k in ['x','y','z']]) for atom in state['atoms']],basis='aug-cc-pvdz',charge=0,spin=0,verbose=4,max_memory=1500,output=str(directory/'pyscf.log'));mf=scf.RHF(mol);mf.conv_tol=1e-11;mf.chkfile=str(directory/'rhf-reference.chk');mf.kernel()
        if not mf.converged:raise ValueError('Correlated reference RHF failed')
        coupled=cc.CCSD(mf);coupled.conv_tol=1e-9;coupled.kernel()
        if not coupled.converged:raise ValueError('Reference CCSD failed')
        energy=float(coupled.e_tot+coupled.ccsd_t());(directory/'result.json').write_text(json.dumps(dict(method='RHF-CCSD(T)',basis='aug-cc-pvdz',energy_hartree=energy,geometry_source=str(out/('minimum' if name=='minimum' else 'planar-saddle')/'result.json'),scf_converged=True,ccsd_converged=True),indent=2)+'\n');correlated.append(energy)
    reference_barrier=(correlated[1]-correlated[0])*2625.4996394799;result['model_comparison']=dict(dft_electronic_barrier_kj_mol=electronic_barrier,ccsd_t_same_geometry_barrier_kj_mol=reference_barrier,error_kj_mol=electronic_barrier-reference_barrier,within_declared_2kj_mol=abs(electronic_barrier-reference_barrier)<=2.,not_an_experimental_or_free_energy_reference=True)
except BaseException:result['errors'].append(traceback.format_exc())
result['passed']=not result['errors'] and bool(result['checks']) and all(row['passed'] for row in result['checks']);(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(dict(passed=result['passed'],checks=result['checks'],model=result.get('model_comparison'),errors=result['errors'])));raise SystemExit(not result['passed'])
