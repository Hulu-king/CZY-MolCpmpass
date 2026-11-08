"""Native SCF checks versus independent AO-integral spin-rotation curvature."""
import argparse,json,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
import numpy as np
from pyscf import gto,scf,lib
from czy_workbench.electronic_stability import validate
lib.num_threads(2);report=dict(checks=[],cases=[],errors=[],scientifically_validated=False,protocol=dict(h2_distances_angstrom=[.74,2.],basis='sto-3g',rotation_step_radian=.001,external_sign_test='Independent AO integral UHF energy along opposite alpha/beta occupied-virtual rotations; no SCF optimization in the finite difference.',scope='Local finite-basis RHF/RKS stability, not global electronic model accuracy.'))
(out/'protocol.json').write_text(json.dumps(report,indent=2)+'\n')
def check(name,value,**details):report['checks'].append(dict(name=name,passed=bool(value),**details));(out/'progress.json').write_text(json.dumps(report,indent=2)+'\n')
def run(name,atoms,method='HF',basis='sto-3g',task='sp',mode='internal_external'):
    directory=out/name;directory.mkdir();q=dict(atoms=[dict(atom_id=str(i),**atom) for i,atom in enumerate(atoms)],settings=dict(engine='pyscf',method=method,basis=basis,task=task,charge=0,multiplicity=1,threads=2,stability=dict(mode=mode,tolerance=1e-7,nroots=3),excited=dict(method='TDA',states=1,spin='singlet')));(directory/'request.json').write_text(json.dumps(q,indent=2))
    with (directory/'worker.log').open('x') as log:p=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=directory,stdout=log,stderr=subprocess.STDOUT,timeout=300)
    value=json.loads((directory/'result.json').read_text());report['cases'].append(dict(name=name,returncode=p.returncode,result=value.get('scf_stability'),error=value.get('error')));return value,p.returncode,directory
try:
    for distance in [.74,2.]:
        atoms=[dict(element='H',x=0,y=0,z=0),dict(element='H',x=0,y=0,z=distance)];r,code,directory=run('h2-'+str(distance),atoms);s=validate(r['scf_stability'],r['energy_hartree']);expected=distance<1.
        check('native H2 '+str(distance)+' SCF converges while external stability remains distinct',code==0 and r['scf_converged'] and s['internal_stable'] and s['external_stable']==expected and s['reference_unchanged'])
        mol=gto.M(atom=[(atom['element'],[atom[k] for k in ['x','y','z']]) for atom in atoms],basis='sto-3g',verbose=0);mf=scf.RHF(mol);mf.conv_tol=1e-12;mf.kernel();h=mf.get_hcore();eri=mol.intor('int2e');coeff=mf.mo_coeff
        def energy(theta):
            ca=coeff[:,0]*np.cos(theta)+coeff[:,1]*np.sin(theta);cb=coeff[:,0]*np.cos(theta)-coeff[:,1]*np.sin(theta);da=np.outer(ca,ca);db=np.outer(cb,cb);total=da+db;j=np.einsum('pqrs,rs->pq',eri,total);ka=np.einsum('prqs,rs->pq',eri,da);kb=np.einsum('prqs,rs->pq',eri,db)
            return float(np.einsum('pq,pq',total,h)+.5*np.einsum('pq,pq',total,j)-.5*(np.einsum('pq,pq',da,ka)+np.einsum('pq,pq',db,kb))+mol.energy_nuc())
        step=.001;curvature=(energy(step)+energy(-step)-2*energy(0))/step**2
        check('independent AO spin-rotation curvature has the native stability sign at '+str(distance),(curvature>0)==s['external_stable'],curvature_hartree_per_radian2=curvature,independent_reference_energy_hartree=energy(0),native_reference_energy_hartree=r['energy_hartree'])
    atoms=[dict(element='O',x=0,y=0,z=0),dict(element='H',x=.7586,y=0,z=.5043),dict(element='H',x=-.7586,y=0,z=.5043)]
    for method in ['PBE','B3LYP']:
        r,code,directory=run('water-'+method,atoms,method,'def2-svp');check(method+' closed-shell water internal/external stability executes',code==0 and r['scf_stability']['requested_checks_passed'])
    r,code,directory=run('internal-only',atoms,'HF','sto-3g',mode='internal');check('unrequested external channel remains unknown',code==0 and r['scf_stability']['external_stable'] is None)
    atoms=[dict(element='H',x=0,y=0,z=0),dict(element='H',x=0,y=0,z=2.)];r,code,directory=run('unstable-excited',atoms,task='excited');s=json.loads((directory/'stability.json').read_text());check('unstable requested reference stops vertical excitation and retains scientific diagnosis',code!=0 and r['normal'] is False and s['external_stable'] is False and not (directory/'excitations.csv').exists())
except BaseException:report['errors'].append(traceback.format_exc())
report['passed']=not report['errors'] and bool(report['checks']) and all(row['passed'] for row in report['checks']);(out/'result.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(dict(passed=report['passed'],checks=report['checks'],errors=report['errors'])));raise SystemExit(not report['passed'])
