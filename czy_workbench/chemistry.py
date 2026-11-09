"""Isolated RDKit worker. JSON stdin/stdout; no dependency on the Qt runtime."""
import json
import sys


def execute(request):
    if request.get('operation')=='materials':
        try:from .materials import execute as materials_execute
        except ImportError:from materials import execute as materials_execute
        return materials_execute(request)
    if request.get('operation')=='pose_metrics':
        try:from .docking_metrics import compare_poses
        except ImportError:from docking_metrics import compare_poses
        return compare_poses(request['reference'],request['poses'])
    if request.get('operation','').startswith('model_'):
        try:from .molecular_backend import execute as molecular_execute
        except ImportError:from molecular_backend import execute as molecular_execute
        return molecular_execute(request)
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdCIPLabeler
    try:from .molecular_bonds import sanitize_connections
    except ImportError:from molecular_bonds import sanitize_connections
    operation = request["operation"]
    if operation == 'formal_charge':
        from pathlib import Path
        path=Path(request['path'])
        if path.suffix.lower()=='.sdf':
            supplier=Chem.SDMolSupplier(str(path),removeHs=False)
            if len(supplier)!=1:raise ValueError('参数化需要恰好一个化学物种；请先选择一个构象和化学形式')
            molecule=supplier[0]
        elif path.suffix.lower()=='.mol':molecule=Chem.MolFromMolFile(str(path),removeHs=False)
        elif path.suffix.lower()=='.mol2':molecule=Chem.MolFromMol2File(str(path),removeHs=False)
        else:raise ValueError('PDB 不完整定义键级和质子化状态；请提供经核实的 SDF/MOL/标准 MOL2')
        if molecule is None or len(Chem.GetMolFrags(molecule))!=1:raise ValueError('无法唯一解析配体化学形式，请检查键级、电荷及连接关系')
        return {'formal_charge':sum(a.GetFormalCharge() for a in molecule.GetAtoms()),'atom_count':molecule.GetNumAtoms(),
            'chemical_identity':Chem.MolToSmiles(molecule,True),'scope':'Formal charge encoded by input; not an automatic pKa/protonation assignment'}
    if operation == "from_smiles":
        molecule = Chem.MolFromSmiles(request["smiles"],sanitize=False)
        if molecule is None:
            raise ValueError("SMILES 无法解析")
        sanitize_connections(molecule)
        molecule = Chem.AddHs(molecule)
        options = AllChem.ETKDGv3()
        options.randomSeed = 20261029
        options.enforceChirality = True
        if AllChem.EmbedMolecule(molecule, options) != 0:
            raise ValueError("三维构象生成失败")
    elif operation == "edit_graph":
        try:from .molecular_bonds import input_bond_type
        except ImportError:from molecular_bonds import input_bond_type
        supplied = request['atoms']
        if not 1 <= len(supplied) <= 300: raise ValueError('此编辑器接受 1–300 个原子')
        editable = Chem.RWMol()
        coordinates = Chem.Conformer(len(supplied))
        for i, a in enumerate(supplied):
            atom = Chem.Atom(a['element'])
            atom.SetFormalCharge(int(a.get('charge',0)))
            attributes=a.get('properties',{})
            if attributes:
                for key in ('isotope','radical_electrons','explicit_hydrogens'):
                    value=attributes.get(key,0)
                    if type(value)is not int or value<0:raise ValueError('原子核素/自由基/显式氢属性无效')
                atom.SetIsotope(attributes.get('isotope',0))
                atom.SetNumRadicalElectrons(attributes.get('radical_electrons',0))
                atom.SetNumExplicitHs(attributes.get('explicit_hydrogens',0))
                atom.SetNoImplicit(bool(attributes.get('no_implicit',False)))
                atom.SetIsAromatic(bool(attributes.get('aromatic',False)))
            if a.get('atom_id'):atom.SetProp('_MolCpmpassId',str(a['atom_id']))
            editable.AddAtom(atom)
            coordinates.SetAtomPosition(i,[float(a[k]) for k in ('x','y','z')])
        for b in request['bonds']:
            i,j = int(b['a'])-1,int(b['b'])-1
            if not 0<=i<len(supplied) or not 0<=j<len(supplied) or i==j:
                raise ValueError('键的原子编号无效')
            editable.AddBond(i,j,input_bond_type(b))
        molecule = editable.GetMol()
        molecule.AddConformer(coordinates)
        sanitize_connections(molecule)
        if request.get('add_hydrogens'):
            molecule = Chem.AddHs(molecule,addCoords=True)
    elif operation in {"load", "optimize", "serialize"}:
        path = request.get("path", "")
        if request.get("molblock"):
            molecule = Chem.MolFromMolBlock(request["molblock"], removeHs=False, sanitize=False)
        elif path.lower().endswith((".sdf", ".mol")):
            molecule = Chem.MolFromMolFile(path, removeHs=False, sanitize=False)
        elif path.lower().endswith(".mol2"):
            molecule = Chem.MolFromMol2File(path, removeHs=False, sanitize=False)
        else:
            raise ValueError("化学后端接受 SDF、MOL 或标准 MOL2")
        if molecule is None:
            raise ValueError("化学连接关系无法解析；GAFF 原子类型 MOL2 请改用其原始 SDF")
        sanitize_connections(molecule)
        if molecule.GetNumConformers() == 0:
            raise ValueError("文件没有分子坐标")
        if request.get("coordinates"):
            if len(request["coordinates"]) != molecule.GetNumAtoms():
                raise ValueError("坐标与原子数不一致")
            for i, xyz in enumerate(request["coordinates"]):
                molecule.GetConformer().SetAtomPosition(i, xyz)
    else:
        raise ValueError("未知分子操作")
    if operation == "optimize" or request.get("optimize"):
        try:from .molecular_backend import optimize
        except ImportError:from molecular_backend import optimize
        projected=dict(request,molblock=Chem.MolToMolBlock(molecule),
            coordinates=[list(molecule.GetConformer().GetAtomPosition(i)) for i in range(molecule.GetNumAtoms())])
        return optimize(projected)
    else:
        code, method = None, None
    if operation=='serialize':
        try:from .molecular_coordination import require_complete
        except ImportError:from molecular_coordination import require_complete
        require_complete(request)
    Chem.AssignStereochemistryFrom3D(molecule, replaceExistingTags=True)
    rdCIPLabeler.AssignCIPLabels(molecule)
    atoms = []
    for i, atom in enumerate(molecule.GetAtoms()):
        xyz = molecule.GetConformer().GetAtomPosition(i)
        atoms.append({"index": i+1, "serial": i+1, "name": atom.GetSymbol()+str(i+1),
                      "element": atom.GetSymbol(), "residue": "MOL", "chain": "",
                      "resid": "1", "x": xyz.x, "y": xyz.y, "z": xyz.z, "qm": False})
    result = {"atoms": atoms, "molblock": Chem.MolToMolBlock(molecule),
            "formal_charges":[a.GetFormalCharge() for a in molecule.GetAtoms()],
            "bonds":[{'a':b.GetBeginAtomIdx()+1,'b':b.GetEndAtomIdx()+1,'order':str(b.GetBondTypeAsDouble()).removesuffix('.0')} for b in molecule.GetBonds()],
            "smiles": Chem.MolToSmiles(Chem.RemoveHs(molecule), isomericSmiles=True),
            "stereocenters": [{"atom": a.GetIdx()+1, "CIP": a.GetProp("_CIPCode")}
                              for a in molecule.GetAtoms() if a.HasProp("_CIPCode")],
            "optimization_method": method, "optimization_returncode": code,
            "scope": "Small-molecule geometry preparation; not a QM/MM calculation"}
    try:from .molecular_backend import enrich
    except ImportError:from molecular_backend import enrich
    if operation=='edit_graph':
        import uuid
        result['atom_ids']=[a.GetProp('_MolCpmpassId') if a.HasProp('_MolCpmpassId') else uuid.uuid4().hex for a in molecule.GetAtoms()]
    if operation=='serialize':
        result['serialization_precision']=Chem.MolWriterParams().precision if 'V3000'in result['molblock'].splitlines()[3]else 4
    return enrich(result)


if __name__ == "__main__":
    try:
        print(json.dumps(execute(json.load(sys.stdin)), ensure_ascii=False))
    except Exception as error:
        print(str(error), file=sys.stderr)
        sys.exit(1)
