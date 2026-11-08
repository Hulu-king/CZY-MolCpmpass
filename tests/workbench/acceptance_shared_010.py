"""Independent shared services: benign public protein and ethanol teaching work."""
import json,sys,math,traceback
from pathlib import Path
r=Path(__file__).resolve().parents[2];sys.path.insert(0,str(r))
from czy_science.services import molecular_workbench as m
from czy_science.services import result_report as report
from rdkit import Chem
from rdkit.Chem import AllChem
out=r/'exports/completion_010/shared_actual';out.mkdir(exist_ok=False)
result={'checks':[],'errors':[],'scope':'Backend functional acceptance only; ethanol docking has no affinity or screening claim.'}
def check(name,condition):
 assert condition,name;result['checks'].append(name)
try:
 def execute(op,settings):return m.execute({'operation':op,'settings':settings},out/op)
 downloaded=execute('download',{'pdb_id':'1crn','kind':'pdb'})
 original=m.fingerprint(downloaded['structure'])
 inspection=execute('inspect_repair',{'structure':downloaded['structure'],'chains':'A'})
 check('independent PDBFixer inspection executes',isinstance(inspection['gaps'],list))
 repaired=execute('repair',{'structure':downloaded['structure'],'chains':'A','add_loops':False,'selection_explicit':True,'add_hydrogens':True,'ph':7.0,'seed':20261030})
 check('independent OpenMM repair produces a structure',Path(repaired['structure']).is_file())
 receptor=execute('receptor_pdbqt',{'structure':repaired['structure']})
 mol=Chem.AddHs(Chem.MolFromSmiles('CCO'));AllChem.EmbedMolecule(mol,randomSeed=10);AllChem.MMFFOptimizeMolecule(mol)
 ligand=out/'ethanol.sdf'
 with Chem.SDWriter(str(ligand)) as writer:writer.write(mol)
 before=m.fingerprint(ligand)
 parameter=execute('ligand',{'ligand':str(ligand),'charge':0,'resname':'ETL','seed':10,'amber_home':str(r/'czy_gromacs_extensions/conda_env')})
 check('real AmberTools parameterization with original charges preserved',parameter['atoms']==9 and not parameter['charge_correction']['modified'])
 aa=m.atoms(repaired['structure']);center=[sum(a['xyz'][i] for a in aa)/len(aa) for i in range(3)]
 docked=execute('dock',{'receptor':receptor['receptor'],'ligand':str(ligand),'center':center,'size':[18,18,18],
     'pocket_basis':'Public 1CRN structure center for software teaching only, not a biological binding-site claim','poses':2,'exhaustiveness':1,'cpu':1,'seed':10})
 check('real Vina and Meeko roundtrip executes',len(docked['scores_kcal_mol'])>=1 and all(math.isfinite(v) for row in docked['scores_kcal_mol'] for v in row) and Path(docked['poses_sdf']).is_file())
 check('public structure and ethanol source unchanged',m.fingerprint(downloaded['structure'])==original and m.fingerprint(ligand)==before)
 from PIL import Image
 source=out/'report_source';source.mkdir();Image.new('RGB',(30,30),'blue').save(source/'teaching.png');(source/'results.csv').write_text('case,value,unit\nsoftware_fixture,1,count\n')
 spec={'schema_version':1,'title':'共享报告实际验收','cards':[{'title':'工程验收图','path':'teaching.png','caption':'人工合成图，非科研结果','links':[['CSV','results.csv']]}],'resources':[],'operations':[]}
 exported=report.generate(source,out/'exported_report',spec,editions=['academic','presentation'],encrypt=False)
 check('independent two-edition report exports real files',all((out/'exported_report'/name/'index.html').is_file() for name in ['academic','presentation']))
 check('runtime independent of AIDD source paths',all('CZY_AIDD' not in str(Path(__import__(name).__file__).resolve()) for name in ['rdkit','vina','meeko','pdbfixer','openmm','cryptography']))
except BaseException:result['errors'].append(traceback.format_exc())
finally:(out/'result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));print(json.dumps(result,ensure_ascii=False))
raise SystemExit(bool(result['errors']))
