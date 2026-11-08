"""Independent one-dimensional grid reference for constrained water minima.

This checks the numerical optimizer against the same force-field potential;
it does not validate that potential against electronic or experimental data.
"""
import argparse,csv,json,math,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from rdkit import Chem,rdBase
from rdkit.Chem import AllChem
from czy_workbench.molecular_backend import optimize
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
mol=Chem.AddHs(Chem.MolFromSmiles('O'));conf=Chem.Conformer(3)
xyz=[[0.,0.,0.],[.96,0.,0.],[-.2,.9,.1]]
for i,p in enumerate(xyz):conf.SetAtomPosition(i,p)
mol.AddConformer(conf);ids=['water:O','water:H1','water:H2'];target=1.1
results=[]
for method in ['MMFF94','MMFF94s','UFF']:
    req=dict(molblock=Chem.MolToMolBlock(mol),atom_ids=ids,coordinates=xyz,frozen_ids=ids[:2],method=method,max_steps=1000,
        internal_constraints=[dict(kind='B',atom_ids=[ids[0],ids[2]],target=target)])
    result=optimize(req);meta=result['optimization'];reference=Chem.Mol(mol)
    if method=='UFF':ff=AllChem.UFFGetMoleculeForceField(reference,ignoreInterfragInteractions=False)
    else:ff=AllChem.MMFFGetMoleculeForceField(reference,AllChem.MMFFGetMoleculeProperties(reference,mmffVariant=method),ignoreInterfragInteractions=False)
    ff.Initialize();best=(float('inf'),None)
    with (out/(method+'-angle-grid.csv')).open('x') as stream:
        writer=csv.writer(stream);writer.writerow(['angle_degree','energy_kcal_mol'])
        for step in range(12001):
            angle=80+step*.005;rad=math.radians(angle)
            coordinates=[0.,0.,0.,.96,0.,0.,target*math.cos(rad),target*math.sin(rad),0.]
            energy=ff.CalcEnergy(coordinates);writer.writerow([angle,energy]);best=min(best,(energy,angle))
    error=abs(meta['energy_after']-best[0]);fixed_exact=all([a[k] for k in ('x','y','z')]==xyz[i] for i,a in enumerate(result['atoms'][:2]))
    passed=meta['converged'] and meta['constraints_satisfied'] and error<1e-4 and fixed_exact
    record=dict(method=method,passed=passed,rdkit_version=rdBase.rdkitVersion,energy_kcal_mol=meta['energy_after'],
        grid_minimum_energy_kcal_mol=best[0],grid_minimum_angle_degree=best[1],energy_difference_kcal_mol=error,
        energy_tolerance_kcal_mol=1e-4,grid_range_degree=[80,140],grid_step_degree=.005,
        frozen_atoms_exact=fixed_exact,optimization=meta)
    results.append(record);(out/(method+'-optimized.json')).write_text(json.dumps(result,ensure_ascii=False,indent=2))
summary=dict(passed=all(r['passed'] for r in results),cases=results,
    scope='Numerical agreement with independent angle grid on identical RDKit potentials; no force-field, experimental or production-system scientific validation')
(out/'result.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
print(json.dumps({r['method']:dict(passed=r['passed'],energy_difference_kcal_mol=r['energy_difference_kcal_mol']) for r in results}))
if not summary['passed']:raise SystemExit(1)
