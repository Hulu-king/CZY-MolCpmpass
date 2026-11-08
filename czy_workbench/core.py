"""Qt-independent file, environment and execution contracts.

Inputs are immutable. Every calculation receives a new working directory and
an explicit argument vector; command text is never passed through a shell.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import functools
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import uuid

ROOT = Path(__file__).resolve().parents[1]
PREFIX = ROOT / "runtime/workbench-env"
SETTINGS = ROOT / "config/workbench_tools.json"
TOOLS = {
    "gromacs": ("GROMACS（现有 MD）", str(ROOT / "runtime/gromacs/bin/gmx")),
    "gromacs_qmmm": ("GROMACS–CP2K", str(ROOT / "runtime/gromacs-qmmm/bin/gmx_mpi_d")),
    "cp2k": ("CP2K", str(PREFIX / "bin/cp2k")),
    "gromacs_qmmm_gpu": ("GROMACS–CP2K（QM GPU）", str(ROOT / "runtime/gromacs-qmmm-gpu/bin/gmx_mpi_d")),
    "cp2k_gpu": ("CP2K（GPU）", str(ROOT / "runtime/cp2k-gpu/bin/cp2k")),
    "plumed": ("PLUMED", str(PREFIX / "bin/plumed")),
    "chemical_python": ("化学计算环境", str(PREFIX / "bin/python")),
    "avogadro": ("Avogadro", shutil.which("avogadro2") or shutil.which("avogadro") or ""),
    "pymol": ("PyMOL 开源版", str(ROOT / "czy_gromacs_extensions/conda_env/bin/pymol")),
}


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
    try:
        temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def configuration():
    result = {key: value[1] for key, value in TOOLS.items()}
    result.update(threads=2, workspace="", cp2k_data=str(PREFIX / "share/cp2k/data"))
    from .settings import tool_configuration
    return tool_configuration(SETTINGS,result)


def executable(value):
    path = Path(value).expanduser() if value else None
    if path and path.is_file() and os.access(path, os.X_OK):
        return str(path.absolute())
    found = shutil.which(value) if value else None
    if not found:
        raise ValueError("程序不存在或不能执行：" + str(value))
    return found


def environment(program="", threads=2, workdir=None):
    env = dict(os.environ)
    for key in ("PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV", "QT_PLUGIN_PATH",
                "QT_QPA_PLATFORM_PLUGIN_PATH", "QML2_IMPORT_PATH", "QML_IMPORT_PATH",
                "QTWEBENGINEPROCESS_PATH"):
        env.pop(key, None)
    env["OMP_NUM_THREADS"] = str(min(os.cpu_count() or 1, max(1, int(threads))))
    env["OPENBLAS_NUM_THREADS"] = env["OMP_NUM_THREADS"]
    env["MKL_NUM_THREADS"] = env["OMP_NUM_THREADS"]
    env["OMP_STACKSIZE"] = "128M"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    config = configuration()
    env["CP2K_DATA_DIR"] = str(config["cp2k_data"])
    normalized_program = str(Path(program).resolve()) if program else ""
    gpu_program = any(normalized_program.startswith(str(ROOT / "runtime" / name) + os.sep)
                      for name in ("cp2k-gpu", "gromacs-qmmm-gpu"))
    if gpu_program:
        runtime = ROOT / "runtime"
        directories = [runtime / "cp2k-gpu/lib", runtime / "cuda-qmmm/lib",
                       runtime / "cuda-qmmm/targets/x86_64-linux/lib", PREFIX / "lib"]
        env["PATH"] = str(PREFIX / "bin") + os.pathsep + env.get("PATH", "")
        env["LD_LIBRARY_PATH"] = os.pathsep.join(map(str, directories)) + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    elif str(program).startswith(str(PREFIX)) or "/gromacs-qmmm/" in str(program):
        env["PATH"] = str(PREFIX / "bin") + os.pathsep + env.get("PATH", "")
        env["LD_LIBRARY_PATH"] = str(PREFIX / "lib") + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    kernel = PREFIX / "lib/libplumedKernel.so"
    if kernel.is_file():
        env["PLUMED_KERNEL"] = str(kernel)
    if workdir:
        env["TMPDIR"] = str(workdir)
    return env


def probe_tool(key, value):
    result = {"key": key, "label": TOOLS[key][0], "path": value,
              "available": False, "ready": False, "capabilities": {}, "details": ""}
    try:
        program = executable(value)
        if key in {"avogadro", "pymol"}:
            result.update(available=True, ready=True, details="可执行程序已找到；图形会话由用户启动")
            return result
        base_key = key.removesuffix("_gpu")
        arguments = {
            "gromacs": ["--version"], "gromacs_qmmm": ["--version"],
            "cp2k": ["-h", "-v"], "plumed": ["info", "--version"],
            "chemical_python": ["-B", "-c", "from rdkit import rdBase\nimport importlib\nprint('RDKit '+rdBase.rdkitVersion)\nfor name,package in [('PySCF','pyscf'),('SciPy','scipy'),('ASE','ase'),('spglib','spglib')]:\n try: print(name+' '+importlib.import_module(package).__version__)\n except Exception as exc: print(name+' unavailable: '+str(exc))"],
        }[base_key]
        completed = subprocess.run([program, *arguments], capture_output=True,
                                   text=True, timeout=20, env=environment(program))
        output = (completed.stdout + "\n" + completed.stderr).strip()
        result.update(available=True, ready=completed.returncode == 0,
                      details=output[-12000:], returncode=completed.returncode)
        if key.startswith("gromacs"):
            for label in ("CP2K", "Plumed", "GPU"):
                match = re.search(r"^" + label + r" support:\s*(.+)$", output, re.M | re.I)
                result["capabilities"][label.lower()] = match.group(1).strip() if match else "unknown"
            if base_key == "gromacs_qmmm":
                result["ready"] = result["ready"] and result["capabilities"].get("cp2k", "").lower().startswith("enabled")
                result["capabilities"]["mm_gpu"] = result["capabilities"]["gpu"]
        if base_key == "cp2k":
            flags = re.search(r"^\s*cp2kflags:\s*(.*)$", output, re.M | re.I)
            result["capabilities"]["qm_gpu"] = "CUDA (compiled)" if flags and re.search(r"(?:^|\s)(?:offload_)?cuda(?:\s|$)", flags.group(1), re.I) else "not detected"
        if base_key=='chemical_python':
            for name in ['PySCF','SciPy','ASE','spglib']:
                match=re.search(r'^'+name+r'\s+(.+)$',output,re.M)
                result['capabilities'][name.lower()]=match[1] if match else 'not detected'
        if key.endswith("_gpu"):
            manifest = ROOT / "runtime/cp2k-gpu/backend.json"
            if manifest.is_file():
                data = json.loads(manifest.read_text(encoding="utf-8"))
                files = data.get("files", {})
                matched = (Path(program).resolve() in {Path(p).resolve() for p in files} and bool(files)
                           and all(Path(p).is_file() and sha256(p) == digest for p, digest in files.items()))
                result["capabilities"]["qm_gpu"] = "CUDA (compiled)" if matched else "installation changed; revalidate"
                result["capabilities"]["water_test"] = "passed" if matched and data.get("validation", {}).get("passed") else "not verified"
                result["validation_report"] = data.get("validation_report", "")
    except (OSError, ValueError, subprocess.TimeoutExpired) as error:
        result["ready"] = False
        result["details"] = str(error)
    return result


@dataclass
class Atom:
    index: int
    serial: int
    name: str
    element: str
    residue: str
    chain: str
    resid: str
    x: float
    y: float
    z: float
    qm: bool = False


def infer_element(name, residue=''):
    ions={'NA':'Na','NA+':'Na','SOD':'Na','CL':'Cl','CL-':'Cl','CLA':'Cl','CA':'Ca','CA2':'Ca',
          'MG':'Mg','MG2':'Mg','ZN':'Zn','FE':'Fe','K':'K','K+':'K','POT':'K','CU':'Cu','MN':'Mn'}
    if residue.upper() in ions:return ions[residue.upper()]
    token=re.sub('[^A-Za-z]','',name)
    if token[:2].upper() in {'CL','BR','ZN','FE','MG','MN','CU','SI','SE'}:
        return token[:2].title()
    return token[:1].upper() or 'X'


def load_simple_atoms(path):
    path = Path(path)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atoms = []
    if path.suffix.lower() in {".pdb", ".ent"}:
        for line in lines:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            if line[16:17] not in {" ", "A", ""}:
                continue
            name = line[12:16].strip()
            element = line[76:78].strip() if len(line) >= 78 else ""
            element = element or infer_element(name,line[17:20].strip())
            atoms.append(Atom(len(atoms)+1, int(line[6:11]), name, element.title(),
                              line[17:20].strip(), line[21:22].strip(), line[22:27].strip(),
                              float(line[30:38]), float(line[38:46]), float(line[46:54])))
    elif path.suffix.lower() == ".gro":
        for line in lines[2:2+int(lines[1])]:
            name = line[10:15].strip()
            decimals=[m.start() for m in re.finditer(r'\.',line[20:])]
            width=decimals[1]-decimals[0] if len(decimals)>=2 else 8
            atoms.append(Atom(len(atoms)+1, int(line[15:20]), name,
                              infer_element(name,line[5:10].strip()), line[5:10].strip(), "",
                              line[:5].strip(), float(line[20:20+width])*10,
                              float(line[20+width:20+2*width])*10, float(line[20+2*width:20+3*width])*10))
    elif path.suffix.lower() == ".xyz":
        for line in lines[2:2+int(lines[0])]:
            element, x, y, z, *_ = line.split()
            atoms.append(Atom(len(atoms)+1, len(atoms)+1, element+str(len(atoms)+1),
                              element, "MOL", "", "1", float(x), float(y), float(z)))
    else:
        raise ValueError("请通过分子编辑后端读取 SDF/MOL2，或选择 PDB、GRO、XYZ")
    if not atoms:
        raise ValueError("结构没有可读取的原子")
    for atom in atoms:
        if not all(math.isfinite(v) for v in (atom.x, atom.y, atom.z)):
            raise ValueError("坐标含非有限值")
    return atoms


def pdb_text(atoms):
    output = []
    for i, atom in enumerate(atoms, 1):
        if i > 99999:
            raise ValueError("PDB 原子编号超过 99999；请使用 XYZ 导出")
        try:
            resid = int(re.match(r"-?\d+", atom.resid or "1").group())
        except (ValueError, AttributeError):
            resid = 1
        record = "ATOM  " if atom.residue.upper() in {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL","HID","HIE","HIP","CYX"} else "HETATM"
        output.append(f"{record}{i:5d} {atom.name[:4]:>4s} {atom.residue[:3]:>3s} "
                      f"{atom.chain[:1] or ' '}{resid:4d}    {atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}"
                      f"  1.00  0.00          {atom.element[:2]:>2s}")
    return "\n".join(output + ["END", ""])


def xyz_text(atoms):
    return f"{len(atoms)}\nCZY Workbench coordinates, angstrom\n" + "\n".join(
        f"{a.element} {a.x:.8f} {a.y:.8f} {a.z:.8f}" for a in atoms) + "\n"


def molblock_coordinates(molblock, atoms):
    lines=molblock.splitlines()
    if len(lines)>=4 and 'V3000' in lines[3]:
        # Canonical RDKit V3000 atom records. Keep every connection/property
        # record intact; no V2000 downgrade or dative-to-single conversion.
        try:
            start=lines.index('M  V30 BEGIN ATOM')+1
            end=lines.index('M  V30 END ATOM',start)
            counts=next(line.split() for line in lines if line.startswith('M  V30 COUNTS '))
            if int(counts[3])!=len(atoms) or end-start!=len(atoms):raise ValueError
            for index,atom in enumerate(atoms):
                match=re.fullmatch(r'(M  V30 (\d+) (\S+) )\S+ \S+ \S+( .*)',lines[start+index])
                if not match or int(match[2])!=index+1 or match[3]!=atom.element:raise ValueError
                xyz=[float(atom.x),float(atom.y),float(atom.z)]
                if any(not math.isfinite(v) or abs(v)>10000 for v in xyz):raise ValueError
                lines[start+index]=match[1]+' '.join(f'{v:.8f}' for v in xyz)+match[4]
        except (ValueError,StopIteration,IndexError,TypeError):
            raise ValueError('V3000 原子记录与当前坐标不匹配；未修改连接、类型或原子属性') from None
        return '\n'.join(lines)+'\n'
    if len(lines)<4 or 'V2000' not in lines[3] or int(lines[3][:3])!=len(atoms):
        raise ValueError('分子连接关系与坐标不匹配')
    for i,a in enumerate(atoms):
        lines[4+i]=f'{a.x:10.4f}{a.y:10.4f}{a.z:10.4f}'+lines[4+i][30:]
    return '\n'.join(lines)+'\n'


def export_structure(path, atoms, source=None):
    path = Path(path).expanduser().absolute()
    if source and path.resolve() == Path(source).resolve():
        raise ValueError("请另存为新文件，原始结构保持不变")
    if path.exists():
        raise ValueError("目标已存在，请选择新文件名")
    text = xyz_text(atoms) if path.suffix.lower() == ".xyz" else pdb_text(atoms)
    path.write_text(text, encoding="utf-8")
    atomic_json(path.with_name(path.name+".provenance.json"), {
        "kind": "edited_geometry", "source": str(source or ""),
        "source_sha256": sha256(source) if source else None,
        "output_sha256": sha256(path), "atoms": len(atoms),
        "scope": "Geometry export; not a validated force field or QM/MM model"})
    return path


def export_qm_index(path, atoms, source):
    if not source or not Path(source).is_file():
        raise ValueError("请先另存并重新载入结构，让索引对应明确的坐标文件")
    if Path(source).suffix.lower() in {'.pdb','.ent'}:
        count=0
        for line in Path(source).read_text().splitlines():
            if line.startswith('ENDMDL'):break
            if line.startswith(('ATOM  ','HETATM')):count+=1
        if count != len(atoms):
            raise ValueError('源 PDB 包含未载入的替代构象；请先另存单一构象并重新载入，再导出索引')
    ids = [a.index for a in atoms if a.qm]
    if not ids:
        raise ValueError("尚未选择 QM 原子")
    path = Path(path)
    if path.exists():
        raise ValueError("输出已存在，请另选文件名")
    system = list(range(1, len(atoms)+1))
    path.write_text("[ System ]\n"+"\n".join(" ".join(map(str, system[i:i+15])) for i in range(0,len(system),15))+"\n[ QMatoms ]\n" + "\n".join(" ".join(map(str, ids[i:i+15]))
                    for i in range(0, len(ids), 15)) + "\n", encoding="utf-8")
    atomic_json(path.with_name(path.name+".mapping.json"), {
        "source": str(source), "source_sha256": sha256(source) if source else None,
        "atom_numbering": "1-based position in the loaded coordinate file, not PDB serial",
        "atoms": [asdict(a) for a in atoms if a.qm],
        "scope": "User selection only. Topology correspondence, charge and boundaries require review."})
    return ids


def qm_mdp(text, group, charge, multiplicity, method):
    if not isinstance(group,str) or not group.strip() or any(c in group for c in "\n\r;=[]"):
        raise ValueError("请填写索引文件中的 QM 组名")
    def electronic_integer(value):
        if type(value)is int:return value
        if isinstance(value,str) and re.fullmatch(r'[+-]?\d+',value.strip()):return int(value)
        raise ValueError('QM 总电荷和多重度须为明确整数，不能截断小数或使用布尔值')
    charge, multiplicity = electronic_integer(charge), electronic_integer(multiplicity)
    if multiplicity < 1 or method not in {"PBE", "INPUT"}:
        raise ValueError("请核对自旋多重度和 QM 方法")
    from .mdp_parameters import parse,fingerprint
    values={fingerprint(key):value.strip().lower() for key,value in parse(text).items()}
    if values.get('pcoupl','no') not in {'no','false','off',''}:
        raise ValueError('当前 GROMACS–CP2K 接口未计入 QM/MM virial，此入口不能接受压力耦合作为已核验路线；请明确选择 NVT/NVE。依据：GROMACS QM/MM interface limitations。')
    if values.get('free-energy','no') not in {'no','false','off',''}:
        raise ValueError('当前 GROMACS–CP2K 接口忽略拓扑 B 态参数，此入口不接受双拓扑/FEP 设置。')
    replacements = {'qmmm-cp2k-active':'true', 'qmmm-cp2k-qmgroup':group.strip(),
        'qmmm-cp2k-qmcharge':str(charge), 'qmmm-cp2k-qmmultiplicity':str(multiplicity),
        'qmmm-cp2k-qmmethod':method}
    kept = [line for line in text.splitlines() if '=' not in line.split(';',1)[0] or fingerprint(line.split('=',1)[0].strip()) not in replacements]
    return '\n'.join(kept)+"\n; CZY Workbench: explicit QM/MM settings\n"+'\n'.join(f'{k} = {v}' for k,v in replacements.items())+'\n'


def validate_qm_group(index, group, atom_count):
    groups, current = {}, None
    for line in Path(index).read_text().splitlines():
        line = line.split(';',1)[0].strip()
        if line.startswith('[') and line.endswith(']'):
            current = line[1:-1].strip()
            if current in groups: raise ValueError('索引组名重复：'+current)
            groups[current] = []
        elif line and current:
            groups[current].extend(int(v) for v in line.split())
    ids = groups.get(group, [])
    if not ids or len(ids) != len(set(ids)) or min(ids)<1 or max(ids)>atom_count:
        raise ValueError('QM 索引为空、重复、越界或组名不匹配：'+group)
    if 'System' not in groups or sorted(groups['System']) != list(range(1,atom_count+1)):
        raise ValueError('索引中需要包含与坐标原子数一致的 [ System ] 组。请保留原索引组并加入 QM 组。')
    return ids


def validate_cp2k_joint(text, charge, multiplicity):
    cleaned='\n'.join(line.split('!',1)[0].split('#',1)[0] for line in text.splitlines())
    if re.search(r'^\s*@INCLUDE\b',cleaned,re.I|re.M):
        raise ValueError('GROMACS–CP2K 自定义输入不接受 @INCLUDE；请展开为完整输入')
    required=[r'^\s*RUN_TYPE\s+ENERGY_FORCE\s*$',r'^\s*COORD_FILE_NAME\s+\S+',
              r'^\s*COORD_FILE_FORMAT\s+PDB\s*$',r'^\s*CHARGE_EXTENDED\s+(?:TRUE|T|ON|\.TRUE\.)\s*$']
    if not all(re.search(pattern,cleaned,re.I|re.M) for pattern in required):
        raise ValueError('联合输入需要 ENERGY_FORCE、COORD_FILE_NAME、COORD_FILE_FORMAT PDB、CHARGE_EXTENDED TRUE')
    for name,value in [('CHARGE',charge),('MULTIPLICITY',multiplicity)]:
        found=re.findall(r'^\s*'+name+r'\s+([+-]?\d+)\s*$',cleaned,re.I|re.M)
        if len(found)!=1 or int(found[0])!=int(value):
            raise ValueError('CP2K 输入中的 '+name+' 须与界面填写值一致')


def chemical_request(operation, **kwargs):
    config = configuration()
    program = executable(config["chemical_python"])
    response = subprocess.run([program, "-B", str(Path(__file__).with_name("chemistry.py"))],
                              input=json.dumps({"operation": operation, **kwargs}),
                              capture_output=True, text=True, timeout=120,
                              env=environment(program))
    if response.returncode:
        raise ValueError(response.stderr[-2500:] or response.stdout[-2500:])
    return json.loads(response.stdout)


def parse_colvar(path):
    fields = None
    rows = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("#! FIELDS"):
            current = line.split()[2:]
            if fields and fields != current:
                raise ValueError("文件包含不一致的 FIELDS；请分段分析")
            fields = current
        elif line.strip() and not line.lstrip().startswith("#"):
            row = [float(v) for v in line.split()]
            if not all(math.isfinite(v) for v in row):
                raise ValueError("数据含 NaN/Inf")
            if fields and len(row) != len(fields):
                raise ValueError("数据列数与 FIELDS 不一致")
            rows.append(row)
    if not rows:
        raise ValueError("文件没有数值数据")
    fields = fields or ["column_"+str(i+1) for i in range(len(rows[0]))]
    if any(len(row) != len(fields) for row in rows):
        raise ValueError("数据行列数不一致")
    return fields, rows


def parse_cp2k_output(path):
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    tokens = re.findall(r"ENERGY\|\s+Total FORCE_EVAL[^\n]*?\]\s*:?\s*(\S+)", text)
    values, invalid = [], []
    for token in tokens:
        try:
            value = float(token.replace("D", "E").replace("d", "e"))
            if not math.isfinite(value):
                raise ValueError("nonfinite")
            values.append(value)
        except ValueError:
            invalid.append(token)
    failed_scf = bool(re.search(r"SCF run (?:NOT|did NOT) converg", text, re.I))
    return {"energies_hartree": values, "invalid_energy_tokens": invalid,
            "program_ended": "PROGRAM ENDED AT" in text,
            "scf_failure": failed_scf, "aborted": bool(re.search(r"\bABORT(?:ED)?\b", text, re.I)),
            "scientifically_validated": False,
            "scope": "Execution/output observations only; scientific validity requires separate review"}


@functools.lru_cache(maxsize=128)
def program_version(program,digest):
    name=Path(program).name
    if name.startswith('gmx'):args=['--version']
    elif name.startswith('cp2k'):args=['-h','-v']
    elif name=='plumed':args=['info','--version']
    elif name.startswith('python'):args=['--version']
    else:return 'not_recorded_for_unknown_tool'
    try:
        result=subprocess.run([program,*args],capture_output=True,text=True,timeout=15,env=environment(program))
        text=(result.stdout+'\n'+result.stderr).strip()
        lines=[v.strip() for v in text.splitlines() if re.search(r'GROMACS version:|CP2K version|^Python |^\d+\.\d+',v,re.I)]
        return ('; '.join(lines[:3]) or text[:400]) if result.returncode==0 else 'version_probe_failed'
    except (OSError,subprocess.TimeoutExpired):return 'version_probe_failed'


def record_tool(record,program):
    path=executable(program);digest=sha256(path)
    record.setdefault('tool_versions',{})[path]={'sha256':digest,'version':program_version(path,digest)}


def new_run(parent, kind, program, arguments, files=(), generated=None, threads=2):
    if not str(parent).strip():
        raise ValueError("请选择明确的输出目录")
    parent = Path(parent).expanduser().absolute()
    if parent == Path("/"):
        raise ValueError("请选择明确的输出目录")
    resolved_program = executable(program)
    prepared = []
    occupied = set()
    for item in files:
        source = Path(item["source"] if isinstance(item, dict) else item).expanduser().resolve(strict=True)
        if not source.is_file():
            raise ValueError("输入必须为文件："+str(source))
        relative = Path(item.get("relative", source.name) if isinstance(item, dict) else source.name)
        if relative.is_absolute() or ".." in relative.parts or str(relative) in {"", "."}:
            raise ValueError("配套文件的相对路径无效："+str(relative))
        name = relative.as_posix()
        if name in occupied or name in {"run.json", "execution.log"}:
            raise ValueError("输入路径冲突："+name)
        occupied.add(name)
        prepared.append((source, relative))
    for name in (generated or {}):
        if Path(name).name != name or name in occupied or name in {"run.json", "execution.log"}:
            raise ValueError("生成文件名与输入冲突或包含路径："+name)
    parent.mkdir(parents=True, exist_ok=True)
    folder = parent / (datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S_")+kind+"_"+uuid.uuid4().hex[:8])
    folder.mkdir(exist_ok=False)
    evidence = []
    for source, relative in prepared:
        destination = folder/relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
        digest=sha256(source)
        if sha256(destination)!=digest:
            raise ValueError('输入在暂存时发生变化，请重试：'+str(source))
        evidence.append({"source": str(source), "staged": relative.as_posix(), "sha256": digest})
    for name, value in (generated or {}).items():
        (folder/name).write_text(value, encoding="utf-8")
    record = {"id": folder.name, "kind": kind, "program": resolved_program,
              "arguments": list(arguments), "directory": str(folder), "inputs": evidence,
              "threads": int(threads), "status": "prepared", "scientifically_validated": False,
              "schema_version": 3, "created_utc": datetime.now(timezone.utc).isoformat()}
    record['generated_inputs']=[{'staged':name,'sha256':sha256(folder/name)} for name in (generated or {})]
    record['program_sha256']=sha256(resolved_program)
    record_tool(record,resolved_program)
    inventory=ROOT/'docs/workbench/runtime-inventory.json'
    if inventory.is_file():record['runtime_inventory_sha256']=sha256(inventory)
    record['environment']={k:v for k,v in environment(resolved_program,threads).items() if k in {'OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','CP2K_DATA_DIR','PLUMED_KERNEL'}}
    atomic_json(folder/"run.json", record)
    return record


def finish_record(record, returncode, cancelled=False):
    record = dict(record)
    record.update(returncode=returncode, status="cancelled" if cancelled else (
        "process_succeeded" if returncode == 0 else "process_failed"),
        process_status="cancelled" if cancelled else ("succeeded" if returncode == 0 else "failed"),
        scientifically_validated=False, scientific_review="not_performed",
        finished_utc=datetime.now(timezone.utc).isoformat())
    if record.get("timeout"):
        record.update(status="timed_out",process_status="timed_out")
    folder = Path(record["directory"])
    from .recovery import finish_checkpoints
    finish_checkpoints(record)
    from .safety import finish_project_inputs
    finish_project_inputs(record)
    observations, errors, artifacts = [], [], []
    methods=[]
    for step in record.get('completed_steps',[]):
        check=step.get('output_validation',{})
        errors.extend('Step '+str(step.get('step',step.get('queue_index','?')))+': '+v for v in check.get('errors',[]))
        for item in check.get('artifacts',[]):
            artifacts.append(dict(item,working_directory=check.get('working_directory','')))
            if item.get('method'):methods.append(dict(path=item['path'],**item['method']))
    for p in sorted(folder.glob("*.out")):
        try:
            parsed = parse_cp2k_output(p)
            # A failed/truncated output must not disappear merely because it has no energy.
            if record["kind"].startswith("cp2k") or parsed["energies_hartree"] or parsed["invalid_energy_tokens"]:
                observations.append({"path": p.name, **parsed})
                from .quality import cp2k_method
                method=cp2k_method(p.read_text(errors='replace'),record.get('method_request'))
                methods.append(dict(path=p.name,**method));errors.extend(p.name+': '+v for v in method['errors'])
                if parsed["invalid_energy_tokens"]: errors.append(p.name+": invalid/nonfinite energy")
                if not parsed["energies_hartree"]: errors.append(p.name+": missing finite FORCE_EVAL energy")
                if parsed["scf_failure"]: errors.append(p.name+": SCF failure reported")
                if parsed["aborted"]: errors.append(p.name+": abort reported")
                if not parsed["program_ended"]: errors.append(p.name+": missing normal end marker")
        except (OSError, ValueError) as exc:
            errors.append(p.name+": "+str(exc))
    if record["kind"].startswith("cp2k") and not observations:
        errors.append("No CP2K output observations")
    for expected in record.get("expected_outputs", []):
        relative = Path(expected.get("path",expected.get('glob','')))
        if relative.is_absolute() or ".." in relative.parts or not str(relative):
            errors.append("Unsafe expected-output path"); continue
        paths=list(folder.glob(str(relative))) if 'glob' in expected else [folder/relative]
        if not paths:errors.append(str(relative)+': missing output')
        for file in paths:
            try:
                if not file.is_file() or file.stat().st_size == 0:raise ValueError("missing or empty output")
                if expected.get("format") == "fields":parse_colvar(file)
                if expected.get("format") == "gromacs_log":
                    from .quality import gromacs_method
                    method=gromacs_method(file.read_text(errors='replace'))
                    methods.append(dict(path=file.name,**method));errors.extend(file.name+': '+v for v in method['errors'])
                artifacts.append({"path":file.relative_to(folder).as_posix(),"sha256":sha256(file),"size":file.stat().st_size})
            except (OSError, ValueError) as exc:errors.append(str(relative)+": "+str(exc))
    if record.get('kind')=='legacy_workflow':
        log=folder/'execution.log'
        completed=record.get('completed_steps',[])
        count=sum(v.get('spec',{}).get('arguments',[''])[0:1]==['mdrun'] and v.get('returncode')==0 for v in completed)
        if count and log.exists():
            text=log.read_text(errors='replace')
            if text.count('Finished mdrun')<count:errors.append('Legacy mdrun step lacks normal completion evidence')
    record['method_validation']={'status':'failed' if any(m['status']=='failed' for m in methods) else ('passed' if methods and all(m['status']=='passed' for m in methods) else 'not_configured'),'observations':methods,'scientifically_validated':False}
    changed = []
    for item in record.get("inputs", []):
        try:
            if sha256(item["source"]) != item["sha256"]: changed.append(item["source"])
            if sha256(folder/item["staged"]) != item["sha256"]: errors.append("Staged input changed: "+item["staged"])
        except OSError:
            changed.append(item["source"]); errors.append("Input missing: "+item["staged"])
    record.update(observations=observations, output_artifacts=artifacts,
                  source_inputs_unchanged=not changed, changed_source_inputs=changed)
    if changed: errors.append("Source inputs changed or unavailable; verify provenance")
    for reference in record.get('validated_references', []):
        try:
            if sha256(reference['source']) != reference['sha256']:
                errors.append('CP2K reference changed: ' + reference['reference'])
        except OSError:
            errors.append('CP2K reference missing: ' + reference['reference'])
    required = record["kind"].startswith("cp2k") or bool(record.get("expected_outputs")) or any(v.get("output_validation",{}).get("contracts") for v in record.get("completed_steps",[]))
    record["output_validation"] = {"status":"failed" if errors else ("passed" if required else "not_configured"), "errors":errors,
        "scope":"Configured integrity, finite values and explicit failure/end-marker checks; not full method convergence or scientific validation"}
    if errors and not cancelled and returncode == 0: record["status"] = "output_checks_failed"
    atomic_json(folder/"run.json", record)
    from .scientific_workflow import record_reconstruction
    record_reconstruction(record)
    return record


def validate_cp2k_references(text, files, data_directory):
    """Conservative input-package check; never rewrite scientific input paths."""
    import shlex
    staged = {}
    for item in files:
        source=Path(item['source'] if isinstance(item,dict) else item)
        relative=Path(item.get('relative',source.name) if isinstance(item,dict) else source.name)
        staged[relative.as_posix()]=source
    checked=[];seen=set()
    def inspect(content,base=Path('.')):
        for raw in content.splitlines():
            line=raw.strip()
            if not line or line.startswith(('#','!')):continue
            match=re.match(r'(@INCLUDE|COORD_FILE_NAME|BASIS_SET_FILE_NAME|POTENTIAL_FILE_NAME)\s+(.+)',line,re.I)
            if not match:continue
            tokens=shlex.split(match[2].split('!',1)[0].split('#',1)[0])
            if not tokens:raise ValueError('缺少 CP2K 引用文件名')
            name=tokens[0]
            if '$' in name or '*' in name:raise ValueError('引用含变量或通配符，尚不能核验；请展开后再提交：'+name)
            path=Path(name)
            if '..' in path.parts:raise ValueError('请将引用文件按明确的相对目录加入运行包：'+name)
            key=(base/path).as_posix()
            source=staged.get(key)
            data=Path(data_directory)/name
            builtin=match[1].upper() in ('BASIS_SET_FILE_NAME','POTENTIAL_FILE_NAME')
            if source is None and builtin and data.is_file(): source=data
            if source is None:raise ValueError('运行包缺少引用文件：'+name)
            checked.append({'reference':key,'source':str(source),'sha256':sha256(source)})
            if match[1].upper()=='@INCLUDE':
                if key in seen:raise ValueError('循环 CP2K include：'+key)
                seen.add(key)
                if len(seen)>100:raise ValueError('CP2K include 数量过多')
                inspect(source.read_text(),Path(key).parent)
                seen.remove(key)
    inspect(text)
    return checked
