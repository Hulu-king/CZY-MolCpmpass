"""Predeclared PBE0 hypothesis; native derivatives separate from same-geometry model error."""
import argparse,copy,hashlib,json,os,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
import numpy as np
from pyscf import gto,dft,lib
from pyscf.data import nist
lib.num_threads(2);source=ROOT/'exports/research_continuation_20261104/ammonia-inversion-reviewed';states={name:json.loads((source/folder/'result.json').read_text()) for name,folder in [('minimum','minimum'),('saddle','planar-saddle')]};ref=json.loads((source/'result.json').read_text())['model_comparison']['ccsd_t_same_geometry_barrier_kj_mol']
result=dict(checks=[],runs=[],models=[],errors=[],scientifically_validated=False,protocol=dict(hypothesis='PBE0 may reduce the B3LYP NH3 electronic inversion-barrier error; test, do not assume.',basis='aug-cc-pvdz',geometry_scope='Same independently checked B3LYP minimum and saddle for all four methods; PBE0 geometries not optimized by this test.',reference='RHF-CCSD(T)/aug-cc-pVDZ at identical source geometries',reference_barrier_kj_mol=ref,model_error_limit_kj_mol=2.,gradient_fd_steps_bohr=[.002,.001],gradient_max_error_limit_hartree_bohr=2e-5,hessian_column_max_error_limit_hartree_bohr2=2e-4,asymmetric_gradient_check_displacement_bohr=[.015,0,.07],grid_levels=[3,5],grid_barrier_limit_kj_mol=.1,reference_documents=['https://pyscf.org/user/dft.html','https://pyscf.org/_modules/pyscf/dft/libxc.html']))
(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n')
def save():(out/'progress.json').write_text(json.dumps(result,indent=2)+'\n')
def check(name,value,**details):result['checks'].append(dict(name=name,passed=bool(value),**details));save()
def run(name,atoms,method,task='sp'):
    directory=out/name;directory.mkdir();request=dict(atoms=atoms,settings=dict(engine='pyscf',method=method,basis='aug-cc-pvdz',charge=0,multiplicity=1,task=task,threads=2,stability=dict(mode='internal_external')));(directory/'request.json').write_text(json.dumps(request,indent=2)+'\n')
    with (directory/'worker.log').open('x') as log:r=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=directory,stdout=log,stderr=subprocess.STDOUT,timeout=600)
    value=json.loads((directory/'result.json').read_text());result['runs'].append(dict(name=name,returncode=r.returncode));save()
    if r.returncode:raise ValueError(name+': '+str(value.get('error')))
    return value
try:
    energies={};native={}
    for method in ['HF','PBE','B3LYP','PBE0']:
        values=[]
        for name,state in states.items():
            atoms=[dict(atom,atom_id='nh3-'+str(i)) for i,atom in enumerate(state['atoms'])];r=run(method+'-'+name,atoms,method,'freq' if method=='PBE0' and name=='saddle' else 'sp');values.append(r['energy_hartree']);native[(method,name)]=r
            check(method+' '+name+' SCF and requested stability checks pass',r['scf_converged'] and r['scf_stability']['requested_checks_passed'])
        barrier=(values[1]-values[0])*2625.4996394799;energies[method]=values;result['models'].append(dict(method=method,electronic_barrier_kj_mol=barrier,same_geometry_reference_error_kj_mol=barrier-ref,within_declared_2kj_mol=abs(barrier-ref)<=2.));save()
    coeff=dft.libxc.hybrid_coeff('pbe0',spin=0);check('PBE0 resolves to the explicit LibXC functional with 25 percent exact exchange',abs(coeff-.25)<1e-12,hybrid_coefficient=float(coeff),native_identity=native[('PBE0','minimum')]['engine_identity']['resolved_xc_components'])
    atom_list=states['saddle']['atoms'];xyz=np.array([[atom[k] for k in ['x','y','z']] for atom in atom_list])/nist.BOHR
    def independent(label,coordinates,grid=3):
        directory=out/label;directory.mkdir();mol=gto.M(atom=[(atom['element'],p) for atom,p in zip(atom_list,coordinates)],unit='Bohr',basis='aug-cc-pvdz',verbose=4,output=str(directory/'pyscf.log'));mf=dft.RKS(mol);mf.xc='pbe0';mf.grids.level=grid;mf.conv_tol=1e-11;mf.conv_tol_grad=1e-7;mf.chkfile=None;energy=mf.kernel()
        if not mf.converged:raise ValueError(label+' reference SCF not converged')
        return float(energy),mf.nuc_grad_method().kernel()
    analytical_gradient=np.asarray(native[('PBE0','saddle')]['gradient_hartree_per_bohr']);h=np.load(out/'PBE0-saddle/hessian.npy');column=h.transpose(0,2,1,3).reshape((12,12))[:,2]
    for step in [.002,.001]:
        plus=xyz.copy();minus=xyz.copy();plus[0,2]+=step;minus[0,2]-=step;ep,gp=independent('fd-'+str(step)+'-plus',plus);em,gm=independent('fd-'+str(step)+'-minus',minus);ge=abs((ep-em)/(2*step)-analytical_gradient[0,2]);he=float(np.max(abs(((gp-gm)/(2*step)).ravel()-column)));check('PBE0 energy-gradient and Hessian-gradient finite differences '+str(step),ge<2e-5 and he<2e-4,energy_gradient_error_hartree_bohr=float(ge),hessian_column_error_hartree_bohr2=he)
    asymmetric=xyz.copy();asymmetric[0]+=[.015,0,.07];atoms=[dict(atom,atom_id='nh3-'+str(i),**{key:float(point[j]*nist.BOHR) for j,key in enumerate(['x','y','z'])}) for i,(atom,point) in enumerate(zip(atom_list,asymmetric))];r=run('PBE0-asymmetric',atoms,'PBE0');g=np.asarray(r['gradient_hartree_per_bohr'])
    for step in [.002,.001]:
        plus=asymmetric.copy();minus=asymmetric.copy();plus[0,2]+=step;minus[0,2]-=step;ep,_=independent('asym-fd-'+str(step)+'-plus',plus);em,_=independent('asym-fd-'+str(step)+'-minus',minus);error=abs((ep-em)/(2*step)-g[0,2]);check('PBE0 nonzero asymmetric energy derivative '+str(step),abs(g[0,2])>1e-4 and error<2e-5,analytic_gradient=float(g[0,2]),finite_difference_error_hartree_bohr=float(error))
    tight=[]
    for name,state in states.items():
        coordinates=np.array([[atom[k] for k in ['x','y','z']] for atom in state['atoms']])/nist.BOHR;e,_=independent('grid5-'+name,coordinates,5);tight.append(e)
    barrier=(tight[1]-tight[0])*2625.4996394799;native_barrier=(energies['PBE0'][1]-energies['PBE0'][0])*2625.4996394799;check('PBE0 same-geometry barrier stable under grid 3 to 5 refinement',abs(barrier-native_barrier)<.1,barrier_grid5_kj_mol=barrier,delta_kj_mol=barrier-native_barrier)
    result['source_fingerprints']={str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest() for path in [source/'minimum/result.json',source/'planar-saddle/result.json',source/'result.json']}
except BaseException:result['errors'].append(traceback.format_exc())
result['numerical_passed']=not result['errors'] and bool(result['checks']) and all(row['passed'] for row in result['checks']);result['model_hypothesis_passed']=next((row['within_declared_2kj_mol'] for row in result['models'] if row['method']=='PBE0'),False);(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result));raise SystemExit(not result['numerical_passed'])
