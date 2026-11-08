"""Native NTO cubes and dense response vs independent eigensystems and iterative APIs."""
import argparse,hashlib,json,os,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='2'
import numpy as np
from pyscf import scf,lib
from czy_workbench.electronic_nto import validate
lib.num_threads(2);result=dict(checks=[],runs=[],errors=[],protocol=dict(nto_weight_error_limit=1e-9,orbital_overlap_error_limit=1e-7,finite_cube_norm_error_limit=.02,response_energy_error_hartree=1e-7,response_oscillator_error=1e-6,grid_points=[32,64],grid_margin_bohr=8.,scope='Finite-basis response and NTO algebra/real-grid checks, not experimental excitation accuracy or excited-state density.'));(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n')
def check(name,passed,**details):
 result['checks'].append(dict(name=name,passed=bool(passed),**details));(out/'progress.json').write_text(json.dumps(result,indent=2)+'\n')
 if not passed:raise AssertionError(name)
def atoms(name):
 if name=='h2':return [dict(element='H',atom_id=str(i),x=0.,y=0.,z=z) for i,z in enumerate([0.,.74])]
 raw=(ROOT/'exports/research_excited_20261105/public-quest/static/data/structures/QUEST1'/f'{name}.xyz').read_text().splitlines();return [dict(element=line.split()[0],atom_id=str(i),**dict(zip(['x','y','z'],map(float,line.split()[1:])))) for i,line in enumerate(raw[2:2+int(raw[0])])]
def run(name,xyz,**extra):
 d=out/name;d.mkdir();settings=dict(engine='pyscf',task='excited',method='HF',basis='6-31g',charge=0,multiplicity=1,threads=2,stability=dict(mode='internal_external'),excited=dict(method='TDA',states=3,nto=True,nto_state=3,nto_pairs=2),fields=dict(grid=48,margin_bohr=8.));settings.update(extra);q=dict(atoms=xyz,settings=settings,frozen_indices=[])
 (d/'request.json').write_text(json.dumps(q,indent=2)+'\n')
 with (d/'worker.log').open('x') as stream:r=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=d,stdout=stream,stderr=subprocess.STDOUT,timeout=300)
 value=json.loads((d/'result.json').read_text());result['runs'].append(dict(name=name,returncode=r.returncode,sha256=hashlib.sha256((d/'result.json').read_bytes()).hexdigest()));check(name+' native scientific execution',r.returncode==0 and value.get('normal')is True,error=value.get('error'));return d,value
try:
 for name in ['water','ammonia','formaldehyde']:
  d,r=run('nto-'+name,atoms(name),method='PBE0' if name=='formaldehyde' else 'HF');n=r['excited_states']['nto'];validate(n,r['basis_functions'],r['excited_states']['states'],r['fields']);x=np.array(n['normalized_x']);e=np.linalg.eigvalsh(x@x.T)[::-1][:len(n['weights'])];check(name+' weights vs independent density-matrix eigensystem',np.max(np.abs(e-n['weights']))<1e-9,maximum_weight_error=float(np.max(np.abs(e-n['weights']))))
  mol,record=scf.chkfile.load_scf(str(d/'wavefunction.chk'));mf=scf.RHF(mol);mf.__dict__.update(record);mf.converged=True;td=mf.TDA();td.xy=[(x/np.sqrt(2.),0)];w,coeff=td.get_nto(state=1,verbose=0);check(name+' weights vs independent public PySCF NTO API',np.max(np.abs(w-n['weights']))<1e-9)
  overlap=np.array(n['ao_overlap']);no=n['occupied_orbitals'];errors=[]
  for i in range(n['selected_pairs']):
   if min([abs(n['weights'][i]-other) for j,other in enumerate(n['weights']) if j!=i] or [1.])>1e-6:
    errors += [abs(abs(np.array(n[key])[:,i]@overlap@coeff[:,index+i])-1.) for key,index in [('hole_coefficients_ao',0),('particle_coefficients_ao',no)]]
  check(name+' nondegenerate paired orbitals vs public API up to phase',bool(errors) and max(errors)<1e-7,overlap_errors=errors)
  norms=[f['squared_integral_grid_rectangle'] for f in r['fields']];check(name+' actual hole and particle finite grids retain near-unit norm',max(abs(v-1) for v in norms)<.02,grid_norms=norms)
 for method in ['HF','PBE0']:
  for name in ['h2','water','formaldehyde']:
   if method=='HF' and name=='formaldehyde':continue
   for response in ['TDA','TD']:
    d,r=run('response-'+name+'-'+method+'-'+response,atoms(name),method=method,basis='cc-pvdz' if name=='h2' else 'sto-3g',excited=dict(method=response,states=1,solver='dense'))
    mol,record=scf.chkfile.load_scf(str(d/'wavefunction.chk'))
    if method=='HF':mf=scf.RHF(mol)
    else:
     from pyscf import dft
     mf=dft.RKS(mol);mf.xc='pbe0';mf.grids.level=3
    mf.__dict__.update(record);mf.converged=True;td=mf.TDA() if response=='TDA' else mf.TDHF() if method=='HF' else mf.TDDFT();td.nstates=1;td.conv_tol=1e-9;td.max_cycle=300;e,_=td.kernel();check(name+'/'+method+'/'+response+' direct vs independent iterative response energy',bool(np.asarray(td.converged).all()) and abs(e[0]-r['excited_states']['states'][0]['excitation_hartree'])<1e-7,energy_error_hartree=float(e[0]-r['excited_states']['states'][0]['excitation_hartree']));f=td.oscillator_strength(gauge='length')[0];check(name+'/'+method+'/'+response+' full X/Y length-gauge strength',abs(f-r['excited_states']['states'][0]['oscillator_strength_length'])<1e-6,oscillator_error=float(f-r['excited_states']['states'][0]['oscillator_strength_length']))
 for grid in [32,64]:
  d,r=run('grid-h2-'+str(grid),atoms('h2'),basis='cc-pvdz',excited=dict(method='TDA',states=1,nto=True),fields=dict(grid=grid,margin_bohr=8.));norms=[f['squared_integral_grid_rectangle'] for f in r['fields']];check('H2 finite grid '+str(grid)+' normalization',max(abs(v-1) for v in norms)<.02,grid_norms=norms)
 d,r=run('nto-h2-triplet',atoms('h2'),basis='cc-pvdz',excited=dict(method='TDA',states=1,spin='triplet',nto=True),fields=dict(grid=32,margin_bohr=8.));state=r['excited_states']['states'][0];check('triplet TDA NTO does not become an electric-dipole singlet absorption',state['spin']=='triplet' and state['oscillator_strength_length']==0. and np.linalg.norm(state['transition_dipole_au'])==0.);check('triplet NTO carries T1 labels and real paired fields',r['excited_states']['nto']['spin']=='triplet' and len(r['fields'])==2 and all(f['label'].startswith('NTO T1') for f in r['fields']));result['numerical_passed']=True
except BaseException:result['numerical_passed']=False;result['errors'].append(traceback.format_exc())
result['scientifically_validated']=False;(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(dict(numerical_passed=result['numerical_passed'],checks=len(result['checks']),errors=result['errors'])));raise SystemExit(not result['numerical_passed'])
