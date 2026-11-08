"""Public S22 frozen-fragment correlated energies; numerical and model gates separate."""
import argparse,copy,hashlib,json,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from pyscf import gto,scf,mp,lib
from czy_workbench.interactions import validate_result,HARTREE_KJMOL
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);a=parser.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);refs=ROOT/'exports/research_extensions_20261104/public-references-second';report=dict(checks=[],models=[],errors=[],predeclared=dict(method='canonical RHF-MP2',bases=['aug-cc-pvdz','aug-cc-pvtz'],highest_basis_public_error_tolerance_kj_per_mol=2.,independent_ghost_energy_tolerance_hartree=2e-8,reference='ASE 3.29 S22 updated Takatani CCSD(T)/CBS CP electronic interaction values; no experimental binding free energies'))
def save(): (out/'progress.json').write_text(json.dumps(report,indent=2))
def check(name,value,**details):report['checks'].append(dict(name=name,passed=bool(value),**details));save()
def independent_ghost(q):
    atoms=q['atoms'];real=set(q['fragments'][0]['atom_ids']);basis=q['settings']['basis'];labels=[];mapping={}
    for index,atom in enumerate(atoms):
        label=atom['element']+str(index) if atom['atom_id'] in real else 'ghost'+str(index);labels.append((label,[atom[k] for k in ('x','y','z')]));mapping[label]=gto.basis.load(basis,atom['element'])
    mol=gto.M(atom=labels,basis=mapping,charge=0,spin=0,verbose=0,max_memory=1500);mf=scf.RHF(mol);mf.conv_tol=1e-11;mf.conv_tol_grad=1e-7;energy=mf.kernel();correlation=mp.MP2(mf).kernel()[0];return float(energy+correlation)
try:
    lib.num_threads(2)
    for name in ['Water_dimer','Ammonia_dimer','Methane_dimer']:
        reference=json.loads((refs/('s22-'+name+'.json')).read_text());ids=[name+'-'+str(i) for i in range(len(reference['elements']))];split=reference['fragment_atom_counts'][0];models=[]
        for basis in report['predeclared']['bases']:
            directory=out/(name+'-'+basis);directory.mkdir();q=dict(atoms=[dict(element=e,x=p[0],y=p[1],z=p[2],atom_id=i) for e,p,i in zip(reference['elements'],reference['coordinates_angstrom'],ids)],fragments=[dict(name='A',atom_ids=ids[:split],charge=0,multiplicity=1),dict(name='B',atom_ids=ids[split:],charge=0,multiplicity=1)],settings=dict(engine='pyscf',task='interaction',method='MP2',basis=basis,threads=2,charge=0,multiplicity=1));(directory/'request.json').write_text(json.dumps(q,indent=2))
            with (directory/'worker.log').open('x') as f:process=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/interaction_worker.py'),'request.json','result.json'],cwd=directory,stdout=f,stderr=subprocess.STDOUT,timeout=600)
            result=json.loads((directory/'result.json').read_text())
            if process.returncode:raise ValueError(name+' '+basis+': '+str(result.get('error')))
            validate_result(result);check(name+' '+basis+' complete real fragment/ghost point ledger',len(result['points'])==5 and all(p['scf_converged'] for p in result['points']))
            reference_ghost=independent_ghost(q);actual=result['points'][2]['energy_hartree'];check(name+' '+basis+' independent explicit basis-tag ghost implementation agrees',abs(reference_ghost-actual)<2e-8,native_ghost_energy_hartree=actual,independent_energy_hartree=reference_ghost,tolerance_hartree=2e-8)
            check(name+' '+basis+' listed fixture has a nonnegative BSSE correction (no general MP2 variational claim)',result['bsse_correction_hartree']>=-1e-7,bsse_correction_kj_per_mol=result['bsse_correction_kj_per_mol'])
            error=(result['counterpoise_interaction_ev']-reference['interaction_energy_ev'])*96.4853321233;model=dict(system=name,basis=basis,method='MP2',predicted_interaction_ev=result['counterpoise_interaction_ev'],public_reference_ev=reference['interaction_energy_ev'],error_kj_per_mol=error,within_declared_2kj_tolerance=abs(error)<=2.,reference_sha256=hashlib.sha256((refs/('s22-'+name+'.json')).read_bytes()).hexdigest());models.append(model);report['models'].append(model);save()
        report.setdefault('basis_refinements',[]).append(dict(system=name,change_kj_per_mol=(models[-1]['predicted_interaction_ev']-models[0]['predicted_interaction_ev'])*96.4853321233,error_abs_reduced=abs(models[-1]['error_kj_per_mol'])<abs(models[0]['error_kj_per_mol']),scope='Two basis levels assess sensitivity; this is not a complete-basis-limit proof.'))
    report.update(passed=all(c['passed'] for c in report['checks']),highest_basis_models_passed=all(m['within_declared_2kj_tolerance'] for m in report['models'] if m['basis']=='aug-cc-pvtz'),scope='Three public ordinary dimers, explicit neutral singlet fragments, canonical MP2 two-basis CP. General biomolecular affinity, correlation/basis extrapolation and other fragment states remain unvalidated.')
except BaseException:report['passed']=False;report['errors'].append(traceback.format_exc())
(out/'result.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(dict(passed=report['passed'],checks=len(report['checks']),models=report['models'],errors=report['errors'])));raise SystemExit(not report['passed'])
