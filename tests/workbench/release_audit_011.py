"""Read-only evidence/source audit. No calculation submission or data mutation."""
from pathlib import Path
import sys,json,csv,re
R=Path(__file__).resolve().parents[2];sys.path.insert(0,str(R))
from czy_workbench import core,quality,__version__
from czy_workbench.capabilities import load_matrix,LEVELS
from czy_science.interfaces import require_shared,require_bridge
out=R/'exports/closure_011';checks=[];errors=[]
def check(name,value):
 (checks if value else errors).append(name)
canonical=['exports/closure_011/native_candidate/result.json','exports/closure_011/desktop_release/result.json','exports/closure_011/analysis_final/result.json','exports/closure_011/provider_candidate/result.json','exports/closure_011/integrations_final/result.json','exports/closure_011/matrix_final/result.json','exports/completion_010/ui_011_final/result.json','exports/completion_010/recovery_011_first/result.json']
for name in canonical:
 value=json.loads((R/name).read_text());check(name+' passed within recorded scope',bool(value.get('checks')) and not value.get('errors'))
check('workbench and main version 0.11.0',__version__=='0.11.0' and 'APP_VERSION = "0.11.0"' in (R/'CZY_MolCpmpass.py').read_text())
check('actual launcher reports 0.11.0',(out/'launcher-version.log').read_text().strip()=='CZY MolCpmpass 0.11.0')
for name,count in [('unit-final-105.log',105),('shared-tests.log',24)]:
 text=(out/name).read_text();check(str(count)+' retained regression tests passed',bool(re.search(r'Ran '+str(count)+r' tests',text)) and text.rstrip().endswith('OK'))
plan=json.loads((R/'docs/workbench/PLAN-ACCEPTANCE-0.11.0.json').read_text());check('57 original-plan engineering requirements mapped with explicit scope',len(plan['engineering_items'])==57 and all(row['status']=='engineering_accepted' and row['scope'] and row['evidence'] for row in plan['engineering_items']) and not plan['open_engineering_items'])
matrix=load_matrix();check('30 distinct features with six independent levels',len(matrix['features'])==30 and len({r['id'] for r in matrix['features']})==30 and all(set(r['validation'])==set(LEVELS) for r in matrix['features']))
check('no blanket scientific certification',all(r['validation']['scientific_applicability']['status']=='requires_project_specific_review' for r in matrix['features']))
for row in matrix['features']:
 for level in row['validation'].values():
  for item in level['evidence']:check('evidence hash '+row['id']+' '+item['path'],(R/item['path']).is_file() and core.sha256(R/item['path'])==item['sha256'])
with (R/'docs/workbench/FEATURE-MATRIX-0.11.0.csv').open(encoding='utf-8-sig') as stream:
 reader=csv.DictReader(stream);rows=list(reader);check('editable CSV retains dependency list and separate dependency validation',len(rows)==30 and len(reader.fieldnames)==len(set(reader.fieldnames)) and 'declared_dependencies' in reader.fieldnames and 'dependencies_validation' in reader.fieldnames)
for kind in ['GEO_OPT','MD']:
 record=json.loads((R/'exports/completion_010/methods_actual'/(kind+'_result.json')).read_text());current=quality.cp2k_method((Path(record['directory'])/'cp2k.out').read_text(),record.get('method_request'));check('current parser revalidates retained actual '+kind+' output',current['status']=='passed')
# Current CPU binaries/libraries are compared to a pre-0.11 baseline. Historical
# GPU assertions remain conditional on their own registered current file hashes.
baseline=json.loads((R/'exports/qmmm_gpu_validation_20261029/baseline.json').read_text())
def paths(value):
 if isinstance(value,dict):
  for key,item in value.items():
   if isinstance(item,str) and len(item)==64 and Path(key).is_file():yield Path(key),item
   elif isinstance(item,dict) and item.get('sha256') and Path(key).is_file():yield Path(key),item['sha256']
   else:yield from paths(item)
 elif isinstance(value,list):
  for item in value:yield from paths(item)
binaries=[(p if p.is_absolute() else R/p,d) for p,d in paths(baseline) if '/runtime/' in str(p if p.is_absolute() else R/p)]
check('retained baseline includes actual runtime identities',bool(binaries))
for path,digest in binaries:check('runtime unchanged '+str(path),core.sha256(path)==digest)
provider=Path.home()/'.local/opt/czy-aidd-internal-0.33-dev11/app/czy_aidd';require_bridge(provider);require_shared();check('actual shared and optional bridge version handshakes pass',True)
migration=json.loads((R/'docs/workbench/SHARED-MIGRATION.json').read_text());check('single authoritative shared source retained at every installed AIDD compatibility entry',all(Path(v['original']).is_symlink() and Path(v['original']).resolve()==Path(v['authoritative']).resolve() for v in migration['moves']))
check('compatibility project link retained',Path('/media/Project/Ubuntu/Python/CZY Gromacs View').resolve()==R)
backup=json.loads((R/'backups/20261031_011_original_plan/manifest.json').read_text());check('all pre-change backup bytes still match baseline',all(Path(item['backup']).is_file() and core.sha256(item['backup'])==item['sha256'] for item in backup['files']))
sources=[R/'CZY_MolCpmpass.py',R/'czy_analysis_support.py',*R.glob('czy_workbench/*.py'),*R.glob('czy_science/**/*.py'),R/'packaging/maintenance/rollback_011.py']
try:
 for source in sources:compile(source.read_text(),str(source),'exec')
 check('current installed Python sources compile',True)
except SyntaxError as exc:errors.append(str(exc))
# Freeze the current reviewable file set, excluding unchanged licensed runtimes.
files={}
for path in [R/'CZY_MolCpmpass.py',R/'czy_analysis_support.py',R/'czy_docking_pipeline_module.py',R/'czy_endpoint_runner.py',R/'czy_endpoint_decomposition.py',*R.glob('czy_workbench/**/*'),*R.glob('czy_science/**/*'),*R.glob('tests/workbench/*.py'),*R.glob('tests/shared/*.py'),*R.glob('docs/workbench/*'),*R.glob('config/*'),R/'packaging/maintenance/rollback_011.py']:
 if path.is_file() and '__pycache__' not in path.parts and path.suffix not in ('.pyc',):files[path.relative_to(R).as_posix()]=core.sha256(path)
files['launcher']=core.sha256(Path.home()/'.local/bin/czy-molcpmpass')
external={str(path):core.sha256(path) for path in [provider/'services/gromacs_view_bridge.py',provider/'services/gromacs_view_managed_runner.py',provider/'services/gromacs_view_playback.py',provider/'services/gromacs_view_interface.json'] if path.is_file()}
core.atomic_json(out/'release-files.json',{'version':__version__,'installed_root':str(R),'files':files,'external_components':external,'runtime_included':False,'source_baseline':'backups/20261031_011_original_plan/manifest.json','scientific_project_data_included':False})
core.atomic_json(out/'release-audit.json',{'schema_version':2,'version':__version__,'checks':checks,'errors':errors,'regression_tests':{'workbench':105,'shared':24,'total':129},'original_requirements':57,'features_with_six_levels':30,'scope':'Engineering and stated teaching/reference evidence only; no general scientific certification'})
print(json.dumps({'checks':len(checks),'errors':errors},ensure_ascii=False));raise SystemExit(bool(errors))
