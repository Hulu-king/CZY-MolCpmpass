"""Independent augmented-QZ reference beyond the bounded native 150-AO correlation route."""
import argparse,hashlib,json,os,shutil,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--reuse-minimum',type=Path);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[key]='2'
import numpy as np,pyscf
from pyscf import gto,scf,mp,cc,lib
from czy_workbench.correlated import read_result,compare
from czy_workbench.electronic_stability import analyze
lib.num_threads(2);result=dict(checks=[],cases=[],errors=[],protocol=dict(reference_basis='aug-cc-pvqz',native_model_basis='aug-cc-pvtz',methods=['MP2','CCSD','CCSD(T)'],maximum_reference_basis_functions=300,memory_setting_mb=2000,threads=2,frozen_core_orbitals=0,reference_energy_tolerance_hartree=1e-11,cc_energy_tolerance_hartree=1e-10,cc_amplitude_tolerance=1e-8,tz_qz_barrier_change_limit_kj_mol=1.,native_ccsd_tz_to_reference_ccsd_t_qz_error_limit_kj_mol=2.,scope='Separate benchmark-only 218-AO RHF post-HF reference, beyond native correlation UI 150-AO scope. Same B3LYP stationary geometries, no correlated reoptimization, CBS/extrapolation, ZPE/thermal/free energy or experimental validation.'));(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n')
def save():(out/'progress.json').write_text(json.dumps(result,indent=2)+'\n')
try:
    start=time.monotonic();states={};source=ROOT/'exports/research_continuation_20261104/ammonia-inversion-reviewed'
    for name,folder in [('minimum','minimum'),('saddle','planar-saddle')]:
        if name=='minimum' and a.reuse_minimum:
            old=a.reuse_minimum.resolve();path=source/folder/'result.json';row=json.loads((old/'result.json').read_text());assert row['name']=='minimum' and row['source_sha256']==hashlib.sha256(path.read_bytes()).hexdigest() and row['pyscf']==pyscf.__version__ and row['basis_functions']==218 and row['frozen_core_orbitals']==0 and row['ccsd_converged']is True and row['reference_stability']['requested_checks_passed']is True
            files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in old.iterdir() if p.is_file()};assert {'pyscf.log','reference.chk','stability.json','amplitudes.npz','result.json'}<=files.keys();assert 'CCSD(T) correction' in (old/'pyscf.log').read_text();shutil.copytree(old,out/name)
            assert all(hashlib.sha256((out/name/n).read_bytes()).hexdigest()==digest for n,digest in files.items());result['reused_minimum']=dict(path=str(old),files_sha256=files,scope='Completed sealed minimum only; interrupted saddle is not reused.');states[name]=row;result['cases'].append(row);save();continue
        path=source/folder/'result.json';state=json.loads(path.read_text());d=out/name;d.mkdir();mol=gto.M(atom=[(a['element'],[a[k] for k in ['x','y','z']]) for a in state['atoms']],basis='aug-cc-pvqz',spin=0,charge=0,verbose=4,output=str(d/'pyscf.log'),max_memory=2000)
        if mol.nao_nr()>300 or mol.nelectron!=10 or len(state['atoms'])!=4:raise ValueError('Reference outside the predeclared NH3 scope')
        mf=scf.RHF(mol);mf.conv_tol=1e-11;mf.conv_tol_grad=1e-7;mf.chkfile=str(d/'reference.chk');mf.max_cycle=150;mf.kernel()
        if not mf.converged:raise ValueError(name+' reference RHF failed')
        stability=analyze(mf,dict(mode='internal_external',tolerance=1e-7,nroots=3));(d/'stability.json').write_text(json.dumps(stability,indent=2)+'\n')
        if not stability['requested_checks_passed']:raise ValueError(name+' reference unstable')
        second=mp.MP2(mf,frozen=0);emp2=float(second.kernel()[0]);coupled=cc.CCSD(mf,frozen=0);coupled.conv_tol=1e-10;coupled.conv_tol_normt=1e-8;coupled.max_cycle=120;coupled.diis_file=str(d/'ccsd-diis.h5');ecorr,t1,t2=coupled.kernel()
        if not coupled.converged:raise ValueError(name+' reference CCSD failed')
        triples=float(coupled.ccsd_t());energies={'MP2':float(mf.e_tot+emp2),'CCSD':float(mf.e_tot+ecorr),'CCSD(T)':float(mf.e_tot+ecorr+triples)}
        if not all(np.isfinite(v) for v in energies.values()):raise ValueError('Nonfinite reference')
        row=dict(name=name,energies_hartree=energies,basis_functions=int(mol.nao_nr()),source_path=str(path),source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),pyscf=pyscf.__version__,frozen_core_orbitals=0,reference_stability=stability,ccsd_converged=True,ccsd_cycles=int(coupled.cycles),t1_diagnostic=float(cc.ccsd.get_t1_diagnostic(t1)),triples_hartree=triples);(d/'result.json').write_text(json.dumps(row,indent=2)+'\n');np.savez_compressed(d/'amplitudes.npz',t1=t1,t2=t2);states[name]=row;result['cases'].append(row);save()
    qz={method:(states['saddle']['energies_hartree'][method]-states['minimum']['energies_hartree'][method])*2625.4996394799 for method in ['MP2','CCSD','CCSD(T)']};result['qz_barriers_kj_mol']=qz;rows=[]
    for method in ['MP2','CCSD','CCSD(T)']:
        root=ROOT/'exports/research_correlated_20261104/correlated-numerical';first=read_result(root/('nh3-aug-cc-pvtz-'+method+'-minimum')/'result.json');second=read_result(root/('nh3-aug-cc-pvtz-'+method+'-saddle')/'result.json');tz=compare(first,second)['difference_kj_mol'];rows.append(dict(method=method,tz_barrier_kj_mol=tz,qz_barrier_kj_mol=qz[method],change_kj_mol=qz[method]-tz,passed=abs(qz[method]-tz)<=1.))
    result['basis_refinement']=rows;native=next(row['tz_barrier_kj_mol'] for row in rows if row['method']=='CCSD');error=native-qz['CCSD(T)'];result['native_model_comparison']=dict(method='CCSD',basis='aug-cc-pvtz',reference='CCSD(T)/aug-cc-pVQZ benchmark-only same-geometry',error_kj_mol=error,within_declared_2kj_mol=abs(error)<=2.,basis_and_model_gates_passed=abs(error)<=2. and all(row['passed'] for row in rows if row['method'] in {'CCSD','CCSD(T)'}));result['seconds']=time.monotonic()-start;result['checks'].append(dict(name='both augmented-QZ correlated references converge at stable unchanged RHF states',passed=len(states)==2))
except BaseException:result['errors'].append(traceback.format_exc())
result['numerical_passed']=not result['errors'] and bool(result['checks']) and all(row['passed'] for row in result['checks']);result['scientifically_validated']=False;(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result));raise SystemExit(not result['numerical_passed'])
