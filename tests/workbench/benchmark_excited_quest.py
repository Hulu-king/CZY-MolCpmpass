"""Native vertical response against exact public QUEST geometries and theoretical references."""
import argparse,hashlib,json,os,re,subprocess,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--response',choices=['TDA','TD'],required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
source=ROOT/'exports/research_excited_20261105/public-quest';receipt=json.loads((source/'receipt.json').read_text());env=dict(os.environ,OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',NUMEXPR_NUM_THREADS='2');result=dict(protocol=dict(molecules=['water','ammonia','formaldehyde'],methods=['HF','PBE','B3LYP','PBE0','CAM-B3LYP','WB97X'],response=a.response,basis='aug-cc-pvtz',dft_grid_level=5,charge=0,multiplicity=1,states=3,lowest_singlet_abs_error_limit_ev=.3,mean_absolute_error_limit_ev=.2,hypothesis='Untuned range-separated CAM-B3LYP/WB97X may reduce lowest-singlet Rydberg errors observed in conventional functionals. Exploratory three-system comparison, no held-out generalization.',scope='Lowest vertical singlet at exact QUEST#1 ground-state CC3/aug-cc-pVTZ geometry vs same-basis TBE. Not experimental absorption, all-state character assignment, excited-state optimization or statistical generalization.'),checks=[],runs=[],models=[],errors=[]);(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n')
def save():(out/'progress.json').write_text(json.dumps(result,indent=2)+'\n')
try:
 for row in receipt['files']:assert hashlib.sha256((source/row['path']).read_bytes()).hexdigest()==row['sha256']
 references={}
 for name in result['protocol']['molecules']:
  xyz=source/'static/data/structures/QUEST1'/f'{name}.xyz';lines=xyz.read_text().splitlines();count=int(lines[0]);assert ',^1A_1,CC3,aug-cc-pVTZ' in lines[1];atoms=[]
  for i,line in enumerate(lines[2:2+count]):
   symbol,x,y,z=line.split();atoms.append(dict(element=symbol,atom_id=str(i),x=float(x),y=float(y),z=float(z)))
  ref=source/'static/data/abs'/f'{name}_TBE_aug-cc-pVTZ.dat';rows=[]
  for line in ref.read_text().splitlines():
   if not line.strip() or line.lstrip().startswith('#'):continue
   tokens=line.split();energy=re.search(r'\)\s+([\d.]+)\s+',line)
   if tokens[1]=='1' and tokens[4]=='1' and tokens[-1]=='false':rows.append(dict(energy_ev=float(energy[1]),initial_symmetry=tokens[2],final_symmetry=tokens[5],raw=line))
  reference=min(rows,key=lambda r:r['energy_ev']);references[name]=reference
  for method in result['protocol']['methods']:
   d=out/(name+'-'+method);d.mkdir();q=dict(atoms=atoms,settings=dict(engine='pyscf',task='excited',method=method,basis='aug-cc-pvtz',charge=0,multiplicity=1,threads=2,dft_grid_level=5,stability=dict(mode='internal_external'),excited=dict(method=a.response,spin='singlet',states=3)),frozen_indices=[]);(d/'request.json').write_text(json.dumps(q,indent=2)+'\n');start=time.monotonic()
   with (d/'worker.log').open('x') as log:r=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=d,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=420)
   value=json.loads((d/'result.json').read_text());row=dict(molecule=name,method=method,returncode=r.returncode,seconds=time.monotonic()-start,path=str(d/'result.json'),sha256=hashlib.sha256((d/'result.json').read_bytes()).hexdigest());result['runs'].append(row);good=r.returncode==0 and value.get('normal')is True and value['scf_stability']['requested_checks_passed']is True and len(value['excited_states']['states'])==3;result['checks'].append(dict(name=name+'/'+method+' completes three stable-reference vertical singlets',passed=good));save()
   if not good:raise ValueError(name+'/'+method+': '+str(value.get('error')))
   state=min(value['excited_states']['states'],key=lambda r:r['energy_ev']);error=state['energy_ev']-reference['energy_ev'];row.update(energy_ev=state['energy_ev'],reference=reference,error_ev=error,model_abs_error_gate_passed=abs(error)<=.3,geometry_source_sha256=hashlib.sha256(xyz.read_bytes()).hexdigest(),reference_source_sha256=hashlib.sha256(ref.read_bytes()).hexdigest(),geometry_model_selected=0,geometry_models_present=xyz.read_text().count('CC3,aug-cc-pVTZ'));save();print(json.dumps(row),flush=True)
 for method in result['protocol']['methods']:
  rows=[r for r in result['runs'] if r['method']==method];mae=sum(abs(r['error_ev']) for r in rows)/len(rows);result['models'].append(dict(method=method,response=a.response,systems=len(rows),mae_ev=mae,largest_abs_error_ev=max(abs(r['error_ev']) for r in rows),bounded_model_gate_passed=mae<=.2 and all(r['model_abs_error_gate_passed'] for r in rows)))
except BaseException:result['errors'].append(traceback.format_exc())
result['numerical_passed']=not result['errors'] and len(result['runs'])==len(result['protocol']['methods'])*len(result['protocol']['molecules']) and all(r['passed'] for r in result['checks']);result['scientifically_validated']=False;(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(dict(numerical_passed=result['numerical_passed'],models=result['models'],errors=result['errors'])));raise SystemExit(not result['numerical_passed'])
