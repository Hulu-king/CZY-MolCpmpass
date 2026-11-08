"""Read-only cross-checks of retained backend evidence and final installation."""
from pathlib import Path
import sys,json,hashlib
r=Path(__file__).resolve().parents[2];sys.path.insert(0,str(r))
from czy_workbench import core,quality
out=r/'exports/completion_010';checks=[];errors=[]
def check(name,value):
 if value:checks.append(name)
 else:errors.append(name)
for name in ['native_release','provider_final','recovery_release','methods_actual','shared_actual','charge_formats','ui_final_retry6']:
 d=json.loads((out/name/'result.json').read_text());check(name+' acceptance has no errors',not d['errors'] and bool(d['checks']))
for kind in ['GEO_OPT','MD']:
 rec=json.loads((out/'methods_actual'/(kind+'_result.json')).read_text());folder=Path(rec['directory'])
 current=quality.cp2k_method((folder/'cp2k.out').read_text(),rec.get('method_request'))
 check('final parser accepts real '+kind+' output',current['status']=='passed')
for program in [core.configuration()[name] for name in ['gromacs','cp2k','plumed','chemical_python']]:
 version=core.program_version(program,core.sha256(program));check('actual version observed for '+Path(program).name,version not in ['version_probe_failed','not_recorded_for_unknown_tool'])
# Scientific CPU/GPU binaries were not rebuilt by this release.
baseline=json.loads((r/'exports/qmmm_gpu_validation_20261029/baseline.json').read_text())
# Preserve the original schema in the audit; compare each path/hash pair present.
def walk(value):
 if isinstance(value,dict):
  for k,v in value.items():
   if isinstance(v,str) and len(v)==64 and Path(k).is_file():yield k,v
   else:yield from walk(v)
 elif isinstance(value,list):
  for v in value:
   if isinstance(v,dict) and 'path' in v and 'sha256' in v:yield v['path'],v['sha256']
   yield from walk(v)
items=[(str(r/name),data['sha256']) for name,data in baseline.items() if name.startswith('runtime/') and isinstance(data,dict) and 'sha256' in data]
check('baseline includes verifiable backend hashes',len(items)>=4)
for path,digest in items:check('unchanged backend '+path,core.sha256(path)==digest)
record={'schema_version':1,'version':'0.10.0','checks':checks,'errors':errors,'scope':'Final installed code + recorded real backend outputs; no production scientific certification'}
core.atomic_json(out/'release-audit.json',record);print(json.dumps(record,ensure_ascii=False,indent=2))
raise SystemExit(bool(errors))
