from pathlib import Path
import sys,json,subprocess,traceback
r=Path(__file__).resolve().parents[2];sys.path.insert(0,str(r))
from czy_workbench import core
out=r/'exports/completion_010/charge_formats';out.mkdir(exist_ok=False)
result={'checks':[],'errors':[]}
try:
 code='from rdkit import Chem;from pathlib import Path;p=Path('+repr(str(out))+');cases=[("ammonium","[NH4+]"),("formate","[O-]C=O"),("zwitterion","[NH3+]CC(=O)[O-]")];\nfor name,smi in cases:\n m=Chem.MolFromSmiles(smi);(p/(name+".mol")).write_text(Chem.MolToMolBlock(m,forceV3000=True))\nm=Chem.MolFromSmiles("CCO");w=Chem.SDWriter(str(p/"multiple.sdf"));w.write(m);w.write(m);w.close()'
 subprocess.run([str(r/'runtime/preparation-env/bin/python'),'-I','-c',code],check=True)
 for name,expected in [('ammonium',1),('formate',-1),('zwitterion',0)]:
  p=out/(name+'.mol');before=core.sha256(p);actual=core.chemical_request('formal_charge',path=str(p))
  assert actual['formal_charge']==expected and core.sha256(p)==before
  result['checks'].append(name+' V3000 formal charge and original unchanged')
 try:core.chemical_request('formal_charge',path=str(out/'multiple.sdf'))
 except ValueError:result['checks'].append('multiple SDF entries rejected instead of summed')
 else:raise AssertionError('ambiguous ligand accepted')
except BaseException:result['errors'].append(traceback.format_exc())
finally:core.atomic_json(out/'result.json',result);print(json.dumps(result))
raise SystemExit(bool(result['errors']))
