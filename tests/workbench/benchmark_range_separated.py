"""Actual range-separated identity and nonzero analytic gradients at two FD resolutions."""
import argparse,copy,json,os,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);env=dict(os.environ,OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2');result=dict(protocol=dict(methods=['CAM-B3LYP','WB97X'],basis='6-31g',dft_grid_level=5,step_angstrom=[.0002,.0001],gradient_limit_hartree_bohr=2e-5,source='Exact public QUEST water geometry with explicit H1 displacement +0.05 angstrom; not a stationary-point or experimental accuracy claim.'),checks=[],runs=[],errors=[]);(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n');lines=(ROOT/'exports/research_excited_20261105/public-quest/static/data/structures/QUEST1/water.xyz').read_text().splitlines();atoms=[dict(element=row.split()[0],x=float(row.split()[1]),y=float(row.split()[2]),z=float(row.split()[3])) for row in lines[2:5]];atoms[1]['z']+=.05
def check(name,passed,**details):
 result['checks'].append(dict(name=name,passed=bool(passed),**details));(out/'progress.json').write_text(json.dumps(result,indent=2)+'\n')
 if not passed:raise AssertionError(name)
def run(name,method,shift):
 d=out/name;d.mkdir();xyz=copy.deepcopy(atoms);xyz[1]['z']+=shift;q=dict(atoms=xyz,settings=dict(task='sp',method=method,basis='6-31g',charge=0,multiplicity=1,threads=2,dft_grid_level=5,stability=dict(mode='internal_external')),frozen_indices=[]);(d/'request.json').write_text(json.dumps(q,indent=2)+'\n')
 with (d/'worker.log').open('x') as log:r=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=d,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=180)
 value=json.loads((d/'result.json').read_text());result['runs'].append(dict(name=name,returncode=r.returncode));check(name+' actual stable-reference execution',r.returncode==0 and value.get('normal')is True,error=value.get('error'));return value
try:
 for method,expected in [('CAM-B3LYP',dict(omega_bohr_inverse=.33,short_range_hf_fraction=.19,long_range_hf_fraction=.65)),('WB97X',dict(omega_bohr_inverse=.3,short_range_hf_fraction=.157706,long_range_hf_fraction=1.))]:
  ref=run(method+'-reference',method,0.);identity=ref['engine_identity']['xc_range_separation'];check(method+' actual resolved range-separated exchange fractions',all(abs(identity[k]-v)<1e-10 for k,v in expected.items()),actual=identity);analytic=ref['gradient_hartree_per_bohr'][1][2];check(method+' explicitly nonzero analytic gradient',abs(analytic)>1e-4,gradient_hartree_bohr=analytic);finite=[]
  for step in [.0002,.0001]:
   plus=run(method+'-plus-'+str(step),method,step);minus=run(method+'-minus-'+str(step),method,-step);fd=(plus['energy_hartree']-minus['energy_hartree'])/(2*step)*.52917721092;finite.append(fd);check(method+' finite-difference gradient at '+str(step),abs(fd-analytic)<2e-5,analytic=analytic,finite_difference=fd,error_hartree_bohr=abs(fd-analytic))
  check(method+' finite-difference step refinement',abs(finite[0]-finite[1])<2e-5,difference_hartree_bohr=abs(finite[0]-finite[1]))
 result['numerical_passed']=True
except BaseException:result['numerical_passed']=False;result['errors'].append(traceback.format_exc())
result['scientifically_validated']=False;(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(dict(numerical_passed=result['numerical_passed'],checks=len(result['checks']),errors=result['errors'])));raise SystemExit(not result['numerical_passed'])
