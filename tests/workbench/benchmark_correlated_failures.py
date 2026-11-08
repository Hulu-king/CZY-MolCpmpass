"""Real failed-state and nonconverged-CC refusal; evidence remains in fresh directories."""
import argparse,json,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);checks=[]
for name,distance,extra,expected in [('unstable-rhf',2.,{},'稳定性'),('cc-step-limit',.74,dict(max_cycles=1),'未同时收敛')]:
    d=out/name;d.mkdir();request=dict(atoms=[dict(element='H',atom_id=str(i),x=0.,y=0.,z=z) for i,z in enumerate([0.,distance])],settings=dict(method='CCSD(T)',basis='cc-pvdz',charge=0,multiplicity=1,threads=2,**extra));(d/'request.json').write_text(json.dumps(request,indent=2)+'\n')
    with (d/'worker.log').open('x') as stream:r=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/correlated_worker.py'),'request.json','result.json'],cwd=d,stdout=stream,stderr=subprocess.STDOUT,timeout=120)
    value=json.loads((d/'result.json').read_text());checks.append(dict(name=name,passed=r.returncode!=0 and value.get('normal')is False and expected in value['error'] and (d/'reference.chk').is_file() and (d/'stability.json').is_file() and not (d/'amplitudes.npz').exists(),returncode=r.returncode,error=value.get('error')))
result=dict(checks=checks,passed=all(row['passed'] for row in checks));(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result));raise SystemExit(not result['passed'])
