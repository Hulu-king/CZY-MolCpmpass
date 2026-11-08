"""Check installed backends before/after deleting obsolete independent copies."""
import importlib.util,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from czy_workbench import core
from czy_workbench.water import supported_models
config=core.configuration();result={'root':str(core.ROOT),'tools':{},'hashes':{}}
for key in core.TOOLS:
 result['tools'][key]=core.probe_tool(key,config[key])
 path=Path(config[key]);result['hashes'][str(path)]=core.sha256(path)
spec=importlib.util.spec_from_file_location('installed_extensions',ROOT/'CZY_Gromacs_View_Extensions_v1_2.py');module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
result['extensions']=module.detect_extensions(str(ROOT/'czy_gromacs_extensions'))
for data in result['extensions']['tools'].values():
 result['hashes'][data['path']]=core.sha256(data['path'])
result['water_models']={ff:supported_models(config['gromacs'],ff) for ff in ['amber14sb','amber19sb','amber99sb-ildn','charmm27']}
result['molecule_atoms']=len(core.chemical_request('from_smiles',smiles='CCO')['atoms'])
result['passed']=all(v['ready'] for v in result['tools'].values()) and result['extensions']['ready_count']==6 and result['molecule_atoms']==9
stage=sys.argv[1]
core.atomic_json(ROOT/'exports/molcpmpass_migration'/('probe-'+stage+'.json'),result)
print(json.dumps({'passed':result['passed'],'tools':{k:v['ready'] for k,v in result['tools'].items()},'extensions':result['extensions']['ready_count'],'water_models':result['water_models']}),flush=True)
sys.exit(0 if result['passed'] else 1)
