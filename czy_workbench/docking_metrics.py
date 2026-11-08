"""Chemical/symmetry-aware heavy-atom pose RMSD in the receptor coordinate frame."""
from pathlib import Path
import hashlib,json,math

def compare_poses(reference,poses):
    import numpy as np
    from rdkit import Chem,rdBase
    def read(path):
        path=Path(path)
        if not path.is_file() or path.stat().st_size>64*1024*1024:raise ValueError('构象 SDF 不存在或超过读取上限')
        before=path.stat();raw=path.read_bytes();after=path.stat()
        if (before.st_ino,before.st_size,before.st_mtime_ns)!=(after.st_ino,after.st_size,after.st_mtime_ns):raise ValueError('读取期间构象来源变化')
        import io
        molecules=list(Chem.ForwardSDMolSupplier(io.BytesIO(raw),removeHs=False))
        if not molecules or len(molecules)>1000:raise ValueError('此入口接受 1–1000 条 SDF 构象')
        return molecules,dict(path=str(path.resolve()),sha256=hashlib.sha256(raw).hexdigest())
    def heavy(molecule):
        if molecule is None or not molecule.GetNumConformers():raise ValueError('SDF 构象无有效连接表和坐标')
        molecule=Chem.Mol(molecule)
        for i,a in enumerate(molecule.GetAtoms()):a.SetIntProp('_source_index',i+1);a.SetAtomMapNum(0)
        molecule=Chem.RemoveHs(molecule)
        if not 1<=molecule.GetNumAtoms()<=300 or len(Chem.GetMolFrags(molecule))!=1:raise ValueError('构象需要 1–300 个重原子的单一化学物种')
        xyz=np.asarray(molecule.GetConformer().GetPositions())
        if not np.isfinite(xyz).all():raise ValueError('构象坐标非有限')
        Chem.AssignStereochemistryFrom3D(molecule,confId=0,replaceExistingTags=True)
        Chem.AssignStereochemistry(molecule,cleanIt=True,force=True)
        return molecule,xyz,Chem.MolToSmiles(molecule,canonical=True,isomericSmiles=True)
    refs,refproof=read(reference);candidates,poseproof=read(poses)
    if len(refs)!=1:raise ValueError('参考 SDF 必须恰好包含一个明确构象')
    ref,refxyz,identity=heavy(refs[0]);rows=[]
    for i,molecule in enumerate(candidates):
        row=dict(pose=i+1,comparable=False,rmsd_angstrom=None)
        try:
            candidate,xyz,key=heavy(molecule)
            if key!=identity:raise ValueError('化学形式、电荷或立体化学与参考不同，不能混作同一构象')
            matches=candidate.GetSubstructMatches(ref,uniquify=False,useChirality=True,maxMatches=10001)
            if not matches:raise ValueError('没有保持化学与立体化学的完整原子映射')
            if len(matches)>10000:raise ValueError('对称性映射超过穷举上限，未把截断映射当作准确最小 RMSD')
            distances=np.asarray([float(np.sqrt(np.mean(np.sum((xyz[list(match)]-refxyz)**2,axis=1)))) for match in matches]);best=matches[int(np.argmin(distances))]
            row.update(comparable=True,rmsd_angstrom=float(distances.min()),symmetry_mappings=len(matches),
                reference_to_pose_original_atom_indices=[[a.GetIntProp('_source_index'),candidate.GetAtomWithIdx(b).GetIntProp('_source_index')] for a,b in zip(ref.GetAtoms(),best)])
        except ValueError as exc:row['error']=str(exc)
        rows.append(row)
    valid=[r for r in rows if r['comparable']]
    return dict(kind='molcpmpass_pose_comparison',schema_version=1,reference=refproof,poses_source=poseproof,rdkit_version=rdBase.rdkitVersion,
        chemical_identity=identity,heavy_atoms=ref.GetNumAtoms(),poses=rows,best_pose=min(valid,key=lambda r:r['rmsd_angstrom'])['pose'] if valid else None,
        atom_mapping='Graph- and chirality-preserving symmetry mappings; hydrogens excluded.',alignment_applied=False,
        coordinate_frame='Original receptor/crystal coordinates; no rigid fit of the ligand.',
        scope='Pose geometry comparison only; Vina score, binding free energy and experimental affinity remain separate.')
