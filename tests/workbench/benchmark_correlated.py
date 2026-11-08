"""Independent two-electron Hamiltonian/MP2 sum, public code reference and NH3 model gates."""
import argparse,hashlib,json,subprocess,sys,traceback,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--basis-refinement',action='store_true');p.add_argument('--reuse');a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
import numpy as np
from pyscf import gto,scf,lib
from czy_workbench.correlated import compare,read_result
lib.num_threads(2);pair=['cc-pvtz','cc-pvqz'] if a.basis_refinement else ['aug-cc-pvdz','aug-cc-pvtz'];result=dict(checks=[],runs=[],models=[],errors=[],protocol=dict(independent_mp2_energy_tolerance_hartree=1e-8,two_electron_dense_exact_tolerance_hartree=1e-8,previous_ccsd_t_reproduction_tolerance_hartree=1e-7,nh3_same_geometry_method_error_limit_kj_mol=2.,successive_basis_barrier_change_limit_kj_mol=1.,same_tz_diffuse_barrier_change_limit_kj_mol=1.,basis_pair=pair,preceding_augmented_result='exports/research_correlated_20261104/correlated-numerical/result.json' if a.basis_refinement else None,frozen_core_orbitals=0,scope='Canonical closed-shell gas-phase single points. Own explicit two-electron Hamiltonian and direct MP2 sums are numerical checks; NH3 correlated-method and basis comparisons are not experiments, CBS, optimized correlated barriers or activation free energies.'));(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n')
def save():(out/'progress.json').write_text(json.dumps(result,indent=2)+'\n')
def check(name,value,**details):result['checks'].append(dict(name=name,passed=bool(value),**details));save()
def run(name,atoms,method,basis,frozen=0,**extra):
    d=out/name;q=dict(atoms=[dict(atom,atom_id=atom.get('atom_id','atom-'+str(i))) for i,atom in enumerate(atoms)],settings=dict(method=method,basis=basis,charge=0,multiplicity=1,threads=2,frozen_core_orbitals=frozen,**extra));previous=Path(a.reuse)/name if a.reuse else None
    if previous and (previous/'result.json').is_file() and json.loads((previous/'request.json').read_text())==q and json.loads((previous/'result.json').read_text()).get('normal'):
        read_result(previous/'result.json');shutil.copytree(previous,d);result['runs'].append(dict(name=name,returncode=0,execution='reused_validated_result',reused_from=str(previous),result_sha256=hashlib.sha256((previous/'result.json').read_bytes()).hexdigest()));save();return read_result(d/'result.json')
    d.mkdir();(d/'request.json').write_text(json.dumps(q,indent=2)+'\n')
    with (d/'worker.log').open('x') as stream:r=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/correlated_worker.py'),'request.json','result.json'],cwd=d,stdout=stream,stderr=subprocess.STDOUT,timeout=900)
    result['runs'].append(dict(name=name,returncode=r.returncode,execution='fresh'));save()
    if r.returncode:raise ValueError(name+': '+str(json.loads((d/'result.json').read_text()).get('error')))
    return read_result(d/'result.json')
def independent(name,atoms,basis,frozen=0,two_electron=False):
    d=out/name;d.mkdir();mol=gto.M(atom=[(a['element'],[a[k] for k in ['x','y','z']]) for a in atoms],basis=basis,verbose=4,output=str(d/'pyscf.log'));mf=scf.RHF(mol);mf.conv_tol=1e-13;mf.conv_tol_grad=1e-9;mf.chkfile=None;mf.kernel()
    if not mf.converged:raise ValueError('Independent RHF failed')
    c=mf.mo_coeff;ao=mol.intor('int2e');eri=np.einsum('pqrs,pi,qj,rk,sl->ijkl',ao,c,c,c,c,optimize=True);n=mol.nelectron//2;e=mf.mo_energy;correlation=0.
    for i in range(frozen,n):
        for j in range(frozen,n):
            coulomb=eri[i,n:,j,n:];exchange=eri[i,n:,j,n:].T;denominator=e[i]+e[j]-e[n:,None]-e[None,n:];correlation+=float(np.sum((2*coulomb*coulomb-coulomb*exchange)/denominator))
    report=dict(reference_energy_hartree=float(mf.e_tot),mp2_correlation_hartree=correlation,source='Explicit AO integral transform and closed-shell ijab energy sum; no PySCF mp/cc/fci solver used.')
    if two_electron:
        if mol.nelectron!=2:raise ValueError('Exact dense reference requires two electrons')
        h=c.T@mf.get_hcore()@c;eye=np.eye(len(h));matrix=np.einsum('pr,qs->pqrs',h,eye)+np.einsum('pr,qs->pqrs',eye,h)+eri.transpose(0,2,1,3);matrix=matrix.reshape((len(h)**2,len(h)**2));report.update(exact_two_electron_energy_hartree=float(np.linalg.eigvalsh(matrix)[0]+mol.energy_nuc()),hamiltonian_dimension=len(matrix),maximum_antisymmetry=float(abs(matrix-matrix.T).max()),exact_scope='Explicit one-alpha/one-beta spatial-orbital determinant Hamiltonian, h(1)+h(2)+r12^-1; includes both spins of the Sz=0 sector.')
    (d/'reference.json').write_text(json.dumps(report,indent=2)+'\n');return report
try:
    basic=[] if a.basis_refinement else [('h2-equilibrium',[dict(element='H',x=0.,y=0.,z=z) for z in [0.,.74]],'cc-pvdz'),('h2-expanded',[dict(element='H',x=0.,y=0.,z=z) for z in [0.,1.]],'cc-pvdz'),('helium',[dict(element='He',x=0.,y=0.,z=0.)],'cc-pvdz')]
    for name,atoms,basis in basic:
        ref=independent(name+'-independent',atoms,basis,two_electron=True)
        for method in ['MP2','CCSD','CCSD(T)']:
            r=run(name+'-'+method,atoms,method,basis);error=r['energy_hartree']-(ref['reference_energy_hartree']+ref['mp2_correlation_hartree'] if method=='MP2' else ref['exact_two_electron_energy_hartree']);check(name+' '+method+' independent numerical energy',abs(error)<1e-8,error_hartree=error)
    water=[dict(element='O',x=0.,y=0.,z=0.),dict(element='H',x=0.,y=-.757,z=.587),dict(element='H',x=0.,y=.757,z=.587)]
    for frozen in ([] if a.basis_refinement else [0,1]):
        ref=independent('water-independent-core'+str(frozen),water,'cc-pvdz',frozen);r=run('water-MP2-core'+str(frozen),water,'MP2','cc-pvdz',frozen);error=r['correlation_energy_hartree']-ref['mp2_correlation_hartree'];check('water explicit frozen-core '+str(frozen)+' direct MP2 energy sum',abs(error)<1e-8,error_hartree=error,correlated_electrons=r['correlated_electrons'])
    previous=ROOT/'exports/research_continuation_20261104/ammonia-inversion-reviewed';states={name:json.loads((previous/folder/'result.json').read_text()) for name,folder in [('minimum','minimum'),('saddle','planar-saddle')]};barriers={}
    for basis in pair:
        candidates={}
        for method in ['MP2','CCSD','CCSD(T)']:
            values=[]
            for name,state in states.items():values.append(run('nh3-'+basis+'-'+method+'-'+name,state['atoms'],method,basis))
            difference=compare(*values);candidates[method]=difference['difference_kj_mol'];(out/('nh3-'+basis+'-'+method+'-difference.json')).write_text(json.dumps(difference,indent=2)+'\n');check('NH3 '+basis+' '+method+' component, state and provenance contracts',all(value['normal'] and not value['missing_artifacts'] for value in values))
            if basis=='aug-cc-pvdz' and method=='CCSD(T)':
                for name,value in zip(states,values):
                    old=json.loads((previous/('ccsd-t-'+name)/'result.json').read_text());check('native CCSD(T) reproduces separate prior '+name+' reference',abs(value['energy_hartree']-old['energy_hartree'])<1e-7,error_hartree=value['energy_hartree']-old['energy_hartree'])
        barriers[basis]=candidates
        for method in ['MP2','CCSD']:
            error=candidates[method]-candidates['CCSD(T)'];result['models'].append(dict(basis=basis,method=method,electronic_barrier_kj_mol=candidates[method],same_basis_ccsd_t_reference_kj_mol=candidates['CCSD(T)'],error_kj_mol=error,within_declared_2kj_mol=abs(error)<=2.));save()
    result['basis_refinement']=[dict(method=method,coarser_basis=pair[0],finer_basis=pair[1],coarser_barrier_kj_mol=barriers[pair[0]][method],finer_barrier_kj_mol=barriers[pair[1]][method],difference_kj_mol=barriers[pair[1]][method]-barriers[pair[0]][method],within_declared_1kj_mol=abs(barriers[pair[1]][method]-barriers[pair[0]][method])<=1.) for method in ['MP2','CCSD','CCSD(T)']]
    if a.basis_refinement:
        result['diffuse_comparison']=[]
        for method in ['MP2','CCSD','CCSD(T)']:
            folder=ROOT/'exports/research_correlated_20261104/correlated-numerical';first=read_result(folder/('nh3-aug-cc-pvtz-'+method+'-minimum')/'result.json');second=read_result(folder/('nh3-aug-cc-pvtz-'+method+'-saddle')/'result.json');augmented=compare(first,second)['difference_kj_mol'];error=barriers['cc-pvtz'][method]-augmented;result['diffuse_comparison'].append(dict(method=method,cc_pvtz_minus_aug_cc_pvtz_kj_mol=error,within_declared_1kj_mol=abs(error)<=1.))
        result['bounded_candidate_gates']=[dict(method=method,passed=all(row['within_declared_2kj_mol'] for row in result['models'] if row['method']==method) and all(row['within_declared_1kj_mol'] for row in result['basis_refinement']+result['diffuse_comparison'] if row['method'] in {method,'CCSD(T)'}),scope='Only listed same-geometry method, successive TZ/QZ and TZ diffuse-function tests; not CBS or independent experimental acceptance.') for method in ['MP2','CCSD']]
except BaseException:result['errors'].append(traceback.format_exc())
result['numerical_passed']=not result['errors'] and bool(result['checks']) and all(row['passed'] for row in result['checks']);result['scientifically_validated']=False;(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result));raise SystemExit(not result['numerical_passed'])
