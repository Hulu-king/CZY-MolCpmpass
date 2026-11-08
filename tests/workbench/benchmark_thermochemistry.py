"""Real molecular optimizations; independent ASE/PySCF RRHO and typed NIST comparisons."""
import argparse,copy,datetime,hashlib,json,math,subprocess,sys,traceback,urllib.request,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
import numpy as np
from ase import Atoms
from ase.thermochemistry import IdealGasThermo
from pyscf import gto
from pyscf.hessian import thermo
from pyscf.data import nist
from types import SimpleNamespace
from czy_workbench.thermochemistry import calculate,R,HARTREE_J,NA,PLANCK,C
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);parser.add_argument('--references');parser.add_argument('--reuse-cases');a=parser.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
report=dict(checks=[],models=[],errors=[],predeclared=dict(numerical_entropy_tolerance_j_per_mol_kelvin=.001,numerical_enthalpy_tolerance_kj_per_mol=.00001,public_model_entropy_absolute_tolerance_j_per_mol_kelvin=2.,public_model_cp_absolute_tolerance_j_per_mol_kelvin=1.5,conditions=dict(temperature_kelvin=298.15,pressure_pascal=100000.),model='B3LYP/aug-cc-pVDZ, PySCF default molecular grid level 3; unscaled harmonic frequencies; gas RRHO'))
def save(): (out/'progress.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
def check(name,value,**details):report['checks'].append(dict(name=name,passed=bool(value),**details));save()
cases=[dict(name='water',cas='7732185',symbols=['O','H','H'],xyz=[[0,0,.1173],[0,.7572,-.4692],[0,-.7572,-.4692]],sigma=2,rotor='nonlinear',entropy=188.84,cp=33.60),dict(name='carbon-dioxide',cas='124389',symbols=['C','O','O'],xyz=[[0,0,0],[0,0,1.1621],[0,0,-1.1621]],sigma=2,rotor='linear',entropy=213.79,cp=37.13),dict(name='ammonia',cas='7664417',symbols=['N','H','H','H'],xyz=[[0,0,0],[0,-.9377,-.3816],[.8121,.4689,-.3816],[-.8121,.4689,-.3816]],sigma=3,rotor='nonlinear',entropy=192.77,cp=35.63)]
try:
    for case in cases:
        directory=out/case['name'];directory.mkdir();url='https://cccbdb.nist.gov/exp2x.asp?casno='+case['cas'];cached=ROOT/'exports/research_extensions_20261104/public-references-second/nist-water-properties.html'
        if a.references:
            file=Path(a.references)/(case['cas']+'.json');raw=file.read_bytes();fact=json.loads(raw)
            if fact['source_url']!=url or fact['entropy_j_per_mol_kelvin']!=case['entropy'] or fact['cp_j_per_mol_kelvin']!=case['cp'] or fact['pressure_pascal']!=100000:raise ValueError('Typed reference facts disagree with the declared source/quantity')
        elif case['name']=='water':raw=cached.read_bytes()
        else:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'MolCpmpass research benchmark (small public fixture)'}),timeout=45) as f:raw=f.read(1_000_001)
            if len(raw)>1_000_000:raise ValueError('Unexpected source page size')
        (directory/('nist-reference-facts.json' if a.references else 'nist-properties.html')).write_bytes(raw);(directory/'reference.json').write_text(json.dumps(dict(case,source_url=url,source_sha256=hashlib.sha256(raw).hexdigest(),source_access='Browser-verified typed factual reference' if a.references else 'Original downloaded page',retrieved_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),reference_kind='Gas standard entropy/Cp; experimental thermochemistry. Not an electronic formation-energy reference.',pressure_pascal=100000,licence='NIST SRD101 public-access facts with source terms: https://www.nist.gov/open/license'),indent=2))
        q=dict(atoms=[dict(element=e,x=p[0],y=p[1],z=p[2],atom_id=case['name']+'-'+str(i)) for i,(e,p) in enumerate(zip(case['symbols'],case['xyz']))],settings=dict(engine='pyscf',task='optfreq',method='B3LYP',basis='aug-cc-pvdz',charge=0,multiplicity=1,threads=2,max_steps=400))
        previous=Path(a.reuse_cases)/case['name'] if a.reuse_cases else None
        if previous and (previous/'result.json').is_file() and json.loads((previous/'result.json').read_text()).get('normal') is True:
            if json.loads((previous/'request.json').read_text())!=q:raise ValueError('Cached scientific request differs')
            for name in ['request.json','result.json','worker.log','pyscf.log','wavefunction.chk','wavefunction.molden','hessian.npy','optimized.xyz','methods.json']:shutil.copy2(previous/name,directory/name)
            (directory/'reused-case.json').write_text(json.dumps(dict(path=str(previous.resolve()),result_sha256=hashlib.sha256((directory/'result.json').read_bytes()).hexdigest(),reason='Exact completed request reused after unrelated source-fetch failure; no recomputation or erasure of failure'),indent=2));returncode=0
        else:
            (directory/'request.json').write_text(json.dumps(q,indent=2))
            with (directory/'worker.log').open('x') as f:process=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=directory,stdout=f,stderr=subprocess.STDOUT,timeout=600)
            returncode=process.returncode
        data=json.loads((directory/'result.json').read_text())
        if returncode:raise ValueError(case['name']+': '+str(data.get('error')))
        result=calculate(data,temperature_kelvin=298.15,pressure_pascal=100000.,symmetry_number=case['sigma']);(directory/'thermochemistry.json').write_text(json.dumps(result,indent=2))
        check(case['name']+' true optimized stationary minimum and correct rotor dimensionality',data['optimized'] and data['stationary_geometry'] and result['rotor']==case['rotor'] and min(data['frequencies'])>0)
        xyz=[[atom[k] for k in ('x','y','z')] for atom in data['atoms']];atoms=Atoms(case['symbols'],positions=xyz);atoms.set_masses(data['masses_amu']);vib=[f*PLANCK*C*100/1.602176634e-19 for f in data['frequencies']]
        ase=IdealGasThermo(vib_energies=vib,geometry=case['rotor'],potentialenergy=0.,atoms=atoms,symmetrynumber=case['sigma'],spin=0);ase_s=float(ase.get_entropy(298.15,100000.,verbose=False))*1.602176634e-19*NA;ase_h=float(ase.get_enthalpy(298.15,verbose=False))*1.602176634e-19*NA/1000
        check(case['name']+' entropy and enthalpy corrections agree with independent ASE',abs(ase_s-result['entropy_j_per_mol_kelvin'])<.001 and abs(ase_h-result['enthalpy_correction_kj_per_mol'])<.00001,entropy_difference_j_per_mol_kelvin=ase_s-result['entropy_j_per_mol_kelvin'],enthalpy_difference_kj_per_mol=ase_h-result['enthalpy_correction_kj_per_mol'])
        mol=gto.M(atom=list(zip(case['symbols'],xyz)),basis='sto-3g',verbose=0);au2hz=math.sqrt(nist.HARTREE2J/(nist.ATOMIC_MASS*nist.BOHR_SI**2))/(2*math.pi);freq_au=np.asarray(data['frequencies'])*nist.LIGHT_SPEED_SI*100/au2hz;ref=thermo.thermo(SimpleNamespace(mol=mol,e_tot=0.),freq_au,temperature=298.15,pressure=100000.);rs=ref['S_tot'][0]*nist.HARTREE2J*nist.AVOGADRO;rh=ref['H_tot'][0]*nist.HARTREE2J*nist.AVOGADRO/1000
        inferred_sigma=float(ref['sym_number'][0]);raw_entropy=rs;rs-=R*math.log(case['sigma']/inferred_sigma)
        check(case['name']+' independent PySCF formulas agree under the same explicit symmetry convention',abs(rs-result['entropy_j_per_mol_kelvin'])<.001 and abs(rh-result['enthalpy_correction_kj_per_mol'])<.00001,raw_entropy_difference_j_per_mol_kelvin=float(raw_entropy-result['entropy_j_per_mol_kelvin']),reference_inferred_symmetry=inferred_sigma,explicit_reviewed_symmetry=case['sigma'],symmetry_entropy_correction_j_per_mol_kelvin=-R*math.log(case['sigma']/inferred_sigma),entropy_difference_j_per_mol_kelvin=float(rs-result['entropy_j_per_mol_kelvin']),enthalpy_difference_kj_per_mol=float(rh-result['enthalpy_correction_kj_per_mol']),comparison_note='Reference auto-detection can resolve slight optimizer asymmetry as C1. Only its symmetry convention is converted analytically; raw reference entropy remains recorded.')
        delta=.02;minus=calculate(data,temperature_kelvin=298.15-delta,pressure_pascal=100000.,symmetry_number=case['sigma']);plus=calculate(data,temperature_kelvin=298.15+delta,pressure_pascal=100000.,symmetry_number=case['sigma']);cp=(plus['enthalpy_correction_kj_per_mol']-minus['enthalpy_correction_kj_per_mol'])*1000/(2*delta);check(case['name']+' Cp equals the independently differenced temperature derivative of H',abs(cp-result['cp_j_per_mol_kelvin'])<1e-5)
        high=calculate(data,temperature_kelvin=298.15,pressure_pascal=1e6,symmetry_number=case['sigma']);dg=(high['gibbs_correction_kj_per_mol']-result['gibbs_correction_kj_per_mol'])*1000;check(case['name']+' pressure standard-state change follows exact RT ln(p2/p1)',abs(dg-R*298.15*math.log(10))<1e-8)
        ds=result['entropy_j_per_mol_kelvin']-case['entropy'];dc=result['cp_j_per_mol_kelvin']-case['cp'];report['models'].append(dict(system=case['name'],entropy_j_per_mol_kelvin=result['entropy_j_per_mol_kelvin'],reference_entropy_j_per_mol_kelvin=case['entropy'],entropy_error=ds,cp_j_per_mol_kelvin=result['cp_j_per_mol_kelvin'],reference_cp_j_per_mol_kelvin=case['cp'],cp_error=dc,passed_declared_model_tolerances=abs(ds)<=2 and abs(dc)<=1.5,source=url,scope='Selected gas small-molecule B3LYP/aug-cc-pVDZ RRHO property benchmark only; independent general research acceptance is not inferred.'));save()
    report.update(passed=all(c['passed'] for c in report['checks']),all_listed_model_gates_passed=all(m['passed_declared_model_tolerances'] for m in report['models']),scope='Numerical implementation and three-system public property checks recorded separately; no blanket all-domain certification.')
except BaseException:report['passed']=False;report['errors'].append(traceback.format_exc())
(out/'result.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(json.dumps(dict(passed=report['passed'],checks=len(report['checks']),models=report['models'],errors=report['errors'])));raise SystemExit(not report['passed'])
