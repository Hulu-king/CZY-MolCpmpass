"""Current preparation/Vina workflow on the public 181L benzene co-crystal."""
import argparse,collections,json,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from czy_science.services.molecular_workbench import execute
from czy_workbench.docking_metrics import compare_poses
from czy_workbench import core
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
source=ROOT/'exports/research_extensions_20261104/docking-reference/181L.pdb';original=core.sha256(source);lines=source.read_text().splitlines();result=dict(checks=[],errors=[],source='https://www.rcsb.org/structure/181L',source_sha256=original,
 scope='Co-crystal cavity center, stripped water/cofactors, template-repaired receptor at declared pH 7, rigid receptor, neutral benzene; this is a favorable redocking test and does not validate affinity, screening enrichment or arbitrary targets.')
def check(name,value,**evidence):
 result['checks'].append(dict(name=name,passed=bool(value),**evidence));core.atomic_json(out/'progress.json',result)
 if not value:raise AssertionError(name)
try:
 residues=collections.defaultdict(list)
 for line in lines:
  if line.startswith('HETATM'):residues[(line[17:20].strip(),line[21],line[22:27])].append(line)
 benzene=[(key,rows) for key,rows in residues.items() if key[0]=='BNZ'];check('public reference has one explicit benzene residue',len(benzene)==1,removed_hetero_residues=[list(k) for k in residues])
 selected=benzene[0][1];assert len(selected)==6
 molecule=Chem.MolFromPDBBlock('\n'.join(selected)+'\nEND\n',sanitize=False,removeHs=False);molecule=AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles('c1ccccc1'),molecule);Chem.SanitizeMol(molecule);molecule=Chem.AddHs(molecule,addCoords=True)
 reference=out/'crystal-benzene.sdf';writer=Chem.SDWriter(str(reference));writer.write(molecule);writer.close();center=np.asarray(molecule.GetConformer().GetPositions())[:6].mean(axis=0).tolist()
 protein=out/'protein-heavy.pdb';protein.write_text('\n'.join(line for line in lines if line.startswith(('ATOM  ','TER   ','SEQRES')) and (not line.startswith('ATOM') or line[16] in {' ','A'}))+'\nEND\n')
 repair=execute(dict(operation='repair',settings=dict(structure=str(protein),chains='A',add_loops=False,selection_explicit=True,gap_keys='',add_hydrogens=True,pH=7.,replace_nonstandard=False,seed=17389)),out/'repair')
 repaired=out/'repair/repaired.pdb';check('existing repair workflow retains a declared ordinary protein preparation',repaired.is_file() and not repair.get('peptide_bond_outliers'),preparation=repair)
 receptor=execute(dict(operation='receptor_pdbqt',settings=dict(structure=str(repaired))),out/'receptor')
 metrics=[]
 for seed in [17389,17390,17391]:
  folder=out/('seed_'+str(seed));settings=dict(receptor=receptor['receptor'],ligand=str(reference),center=center,size=[12.,12.,12.],pocket_basis='181L deposited BNZ heavy-atom centroid; co-crystal redocking, not blind pocket prediction',seed=seed,cpu=2,exhaustiveness=8,poses=10)
  docked=execute(dict(operation='dock',settings=settings),folder);comparison=compare_poses(reference,docked['poses_sdf']);core.atomic_json(folder/'pose-comparison.json',comparison);metrics.append(comparison)
  check('seed '+str(seed)+' top-ranked pose reproduces co-crystal geometry within 2 angstrom',comparison['poses'][0]['comparable'] and comparison['poses'][0]['rmsd_angstrom']<2.,top_pose_rmsd_angstrom=comparison['poses'][0]['rmsd_angstrom'],scores_kcal_mol=docked['scores_kcal_mol'])
 check('source crystal is unchanged after preparation and docking',core.sha256(source)==original)
 result.update(passed=True,reference_sdf=str(reference),receptor_pdbqt=receptor['receptor'],center_angstrom=center,successful_seed_count=len(metrics),service_source_sha256=core.sha256(ROOT/'czy_science/services/molecular_workbench.py'))
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc())
core.atomic_json(out/'result.json',result);print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors'])));raise SystemExit(not result['passed'])
