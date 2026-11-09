"""Qt-independent file, environment and execution contracts.

Inputs are immutable. Every calculation receives a new working directory and
an explicit argument vector; command text is never passed through a shell.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from contextlib import contextmanager, ExitStack
import copy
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


def _coordinate_periodicity_lines(lines, suffix):
    """Detect represented cell records; this does not parse or validate atoms."""
    rows=iter(lines)
    if suffix in {'.pdb','.ent'}:
        return any(line.startswith('CRYST1')for line in rows)
    if suffix=='.xyz':
        next(rows,None);comment=next(rows,'')
        return bool(re.search(r'\b(?:Lattice|pbc)\s*=',comment,re.I))
    if suffix=='.gro':
        next(rows,None)
        try:count=int(next(rows,''))
        except ValueError:return None
        if count<0:return None
        for _ in range(count):
            if next(rows,None)is None:return None
        fields=next(rows,'').split()
        try:return True if len(fields)in (3,9)and all(math.isfinite(float(v))for v in fields)else None
        except ValueError:return None
    return None


def _simple_coordinate_periodicity(source):
    if not source:return None
    path=Path(source)
    if path.suffix.lower()not in {'.pdb','.ent','.xyz','.gro'}:return None
    try:
        with path.open(encoding='utf-8',errors='replace')as stream:
            return _coordinate_periodicity_lines(stream,path.suffix.lower())
    except OSError:return None


def load_simple_atoms(path):
    path=Path(path)
    return _simple_atoms_text(path.read_text(encoding='utf-8',errors='replace'),path.suffix.lower())


def _simple_atoms_text(text, suffix, *, strict=False):
    """Share the display reader; verified exports additionally require complete records."""
    lines=text.splitlines()
    if strict and suffix in {'.xyz','.gro'}:
        try:declared=int(lines[0 if suffix=='.xyz'else 1])
        except (ValueError,IndexError)as exc:raise ValueError('原子数量声明无效')from exc
        end=2+declared
        if declared<1 or len(lines)<end+(suffix=='.gro'):
            raise ValueError('声明的原子数量与实际记录不一致')
        if suffix=='.gro':
            box=lines[end].split()
            try:valid=len(box)in (3,9)and all(math.isfinite(float(v))for v in box)
            except ValueError:valid=False
            if not valid:raise ValueError('GRO 晶胞记录不完整或含非有限数值')
            end+=1
        if any(line.strip()for line in lines[end:]):
            raise ValueError('坐标文件在声明的原子记录后仍有额外数据')
    atoms = []
    if suffix in {".pdb", ".ent"}:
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
    elif suffix == ".gro":
        for line in lines[2:2+int(lines[1])]:
            name = line[10:15].strip()
            decimals=[m.start() for m in re.finditer(r'\.',line[20:])]
            width=decimals[1]-decimals[0] if len(decimals)>=2 else 8
            atoms.append(Atom(len(atoms)+1, int(line[15:20]), name,
                              infer_element(name,line[5:10].strip()), line[5:10].strip(), "",
                              line[:5].strip(), float(line[20:20+width])*10,
                              float(line[20+width:20+2*width])*10, float(line[20+2*width:20+3*width])*10))
    elif suffix == ".xyz":
        for line in lines[2:2+int(lines[0])]:
            element, x, y, z, *_ = line.split()
            atoms.append(Atom(len(atoms)+1, len(atoms)+1, element+str(len(atoms)+1),
                              element, "MOL", "", "1", float(x), float(y), float(z)))
    else:
        raise ValueError("请通过分子编辑后端读取 SDF/MOL2，或选择 PDB、GRO、XYZ")
    if strict:
        if suffix in {'.xyz','.gro'} and len(atoms)!=declared:
            raise ValueError('声明的原子数量与实际记录不一致')
        if suffix in {'.pdb','.ent'}:
            records=[]
            for line in lines:
                if line.startswith('ENDMDL'):break
                if line.startswith(('ATOM  ','HETATM')):records.append(line)
            if len(records)!=len(atoms):
                raise ValueError('源 PDB 包含未载入的替代构象；请先另存单一构象并重新载入，再导出索引')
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


def _export_resolved_path(path):
    path=Path(path).expanduser().absolute()
    try:return path.resolve()
    except (OSError,RuntimeError):return path


def source_snapshot(source):
    """Observe current source bytes, not an authenticated historical load identity."""
    path=_export_resolved_path(source)if source else None
    suffix=path.suffix.lower().lstrip('.')if path else None
    fmt=suffix if suffix in {'pdb','ent','gro','xyz'}else None
    result=dict(path=str(path)if path else None,status='none',sha256=None,format=fmt,periodic_record=None)
    if path is None:return result
    try:
        if not path.is_file():
            result['status']='unreadable'if path.exists()else'missing';return result
        data=path.read_bytes()
    except FileNotFoundError:result['status']='missing';return result
    except OSError:result['status']='unreadable';return result
    result.update(status='readable',sha256=hashlib.sha256(data).hexdigest(),
        periodic_record=_coordinate_periodicity_lines(data.decode('utf-8',errors='replace').splitlines(),'.'+fmt)if fmt else None)
    return result


def _source_binding(source, binding):
    binding=copy.deepcopy(binding)if binding is not None else source_snapshot(source)
    _check_source_binding(source,binding)
    return binding


def _check_source_binding(source, binding):
    if source_snapshot(source)!=binding:raise ValueError('导出期间来源文件已变化，请重新检查后导出')


def _export_atoms(atoms, *, selection=False):
    atoms=copy.deepcopy(list(atoms))
    if not atoms or any(not isinstance(a,Atom)for a in atoms):raise ValueError('请先打开或构建结构')
    for a in atoms:
        if (type(a.qm)is not bool or type(a.index)is not int or type(a.serial)is not int
                or any(not isinstance(getattr(a,k),str)for k in ('name','element','residue','chain','resid'))
                or not re.fullmatch(r'[A-Za-z]{1,2}',a.element)
                or any(isinstance(v,bool)or not isinstance(v,(int,float))or not math.isfinite(v)for v in (a.x,a.y,a.z))):
            raise ValueError('导出需要完整的原子记录、布尔 QM 标记和有限坐标')
    if selection and not any(a.qm for a in atoms):raise ValueError('尚未选择 QM 原子')
    return atoms


def _export_atom_ids(atom_ids, count):
    if atom_ids is None:return None
    if (not isinstance(atom_ids,(list,tuple))or len(atom_ids)!=count
            or any(not isinstance(i,str)or not i for i in atom_ids)or len(set(atom_ids))!=count):
        raise ValueError('导出原子身份须与当前原子逐一对应且不重复')
    return list(atom_ids)


def _export_json(value):
    return json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False).encode('utf-8')


def _preflight_export_paths(paths, sources):
    paths=[Path(p).expanduser().absolute()for p in paths]
    if any(os.path.lexists(p)for p in paths):raise ValueError('导出文件或附属文件已存在，请选择新名称')
    resolved=[_export_resolved_path(p)for p in paths]
    origins={_export_resolved_path(p)for p in sources if p}
    if len(set(resolved))!=len(paths)or any(p in origins for p in resolved):
        raise ValueError('导出路径不能重用来源文件或彼此重叠')
    if len({p.parent.resolve()for p in paths})!=1 or not all(p.parent.is_dir()for p in paths):
        raise ValueError('成套导出需要同一个已存在的目录')
    if any(os.path.lexists(p)for p in paths):raise ValueError('导出文件或附属文件已存在，请选择新名称')
    return paths


@contextmanager
def _exclusive_export_files(paths, sources):
    paths=_preflight_export_paths(paths,sources)
    with ExitStack()as stack:
        handles={p:stack.enter_context(p.open('xb'))for p in paths}
        yield handles


def _write_export_file(path, data, handles):
    stream=handles[path]
    if stream.write(data)!=len(data):raise OSError('导出写入不完整')
    stream.flush();stream.close()
    if sha256(path)!=hashlib.sha256(data).hexdigest():raise ValueError('导出文件写入后摘要不一致')


def _coordinate_export_bytes(atoms, fmt):
    if fmt in {'pdb','ent'}:
        for row,a in enumerate(atoms,1):
            try:resid=int(re.match(r'-?\d+',a.resid or'1').group())
            except (ValueError,AttributeError):resid=1
            if len(f'{row:5d}')!=5 or len(f'{resid:4d}')!=4 or any(len(f'{v:8.3f}')!=8 for v in (a.x,a.y,a.z)):
                raise ValueError('PDB 导出字段在取整后超出列宽，请改用 XYZ 或分子工作档案')
        try:data=pdb_text(atoms).encode('ascii')
        except UnicodeError as exc:raise ValueError('PDB 固定列只能使用 ASCII 标签，请改用其他格式')from exc
        rows=data.splitlines()
        if (len(rows)!=len(atoms)+1 or rows[-1]!=b'END'
                or any(len(line)!=78 or any(v<32 or v>126 for v in line)for line in rows[:-1])):
            raise ValueError('PDB 固定列标签无效，未创建导出文件')
        return data
    if fmt=='xyz':return xyz_text(atoms).encode('utf-8')
    raise ValueError('坐标导出仅支持 PDB、ENT 或 XYZ')


def _coordinate_keys(atoms, fmt):
    fields=('element','x','y','z')if fmt=='xyz'else (
        ('serial','name','element','residue','resid','x','y','z')if fmt=='gro'else
        ('serial','name','element','residue','chain','resid','x','y','z'))
    return [tuple(getattr(a,k)for k in fields)for a in atoms]


def _verified_coordinate_source(binding, atoms):
    fmt=binding['format']
    if binding['status']!='readable'or fmt not in {'pdb','ent','gro','xyz'}:
        raise ValueError('索引来源必须是可读取的 PDB、GRO 或 XYZ 坐标文件；工作档案和 SDF 不是此模式的坐标来源')
    data=Path(binding['path']).read_bytes()
    if hashlib.sha256(data).hexdigest()!=binding['sha256']:raise ValueError('导出期间来源文件已变化，请重新检查后导出')
    try:parsed=_simple_atoms_text(data.decode('utf-8'),'.'+fmt,strict=True)
    except (UnicodeError,IndexError)as exc:raise ValueError('来源坐标记录不完整或编码无效')from exc
    expected=_coordinate_keys(parsed,fmt);raw=_coordinate_keys(atoms,fmt)
    if raw==expected:
        if len(set(raw))!=len(raw):raise ValueError('来源含无法区分的重复原子记录，请导出当前坐标与索引的成套文件')
        return
    if fmt in {'pdb','ent','xyz'}:
        projected=_simple_atoms_text(_coordinate_export_bytes(atoms,fmt).decode('utf-8'),'.'+fmt,strict=True)
        keys=_coordinate_keys(projected,fmt)
        # Generated PDB row serials cannot distinguish otherwise identical rows.
        identity=[key[1:]for key in keys]if fmt!='xyz'else keys
        if keys==expected and len(set(identity))==len(identity):return
    raise ValueError('当前原子顺序、标签或坐标与来源文件不一致，请导出当前坐标与索引的成套文件')


def _verify_coordinate_export(path, atoms, fmt, precision=None):
    if fmt=='sdf':
        result=chemical_request('load',path=str(path));rows=result['atoms']
        actual=[(a['element'],a['x'],a['y'],a['z'])for a in rows]
    else:
        parsed=_simple_atoms_text(path.read_text(encoding='utf-8'),'.'+fmt,strict=True)
        actual=[(a.element,a.x,a.y,a.z)for a in parsed]
        precision=3 if fmt in {'pdb','ent'}else 8
    expected=[(a.element.title()if fmt in {'pdb','ent'}else a.element,
        *(float(format(v,'.'+str(precision)+'f'))for v in (a.x,a.y,a.z)))for a in atoms]
    if actual!=expected:raise ValueError('导出坐标读回后与当前快照的原子顺序或格式精度不一致')


def _geometry_provenance(atoms, origin, source, fmt, digest):
    if fmt=='sdf':
        value=dict(source=str(source or''),sha256=digest,scope='User-edited molecular geometry',output_sha256=digest)
    else:
        value=dict(kind='edited_geometry',source=str(source or''),source_sha256=origin['sha256'],
            output_sha256=digest,atoms=len(atoms),scope='Geometry export; not a validated force field or QM/MM model')
    value.update(schema_version=1,coordinate_format=fmt,origin_source_status=origin['status'])
    return value


def export_structure(path, atoms, source=None, *, molblock=None, source_binding=None):
    atoms=_export_atoms(atoms);origin=_source_binding(source,source_binding)
    path=Path(path).expanduser().absolute();fmt=path.suffix.lower().lstrip('.')
    if fmt not in {'pdb','ent','xyz','sdf'}:raise ValueError('几何导出仅支持 PDB、XYZ 或 SDF')
    provenance=path.with_name(path.name+'.provenance.json');paths=[path,provenance]
    _preflight_export_paths(paths,[origin['path']]);precision=None
    with ExitStack()as stack:
        if fmt=='sdf':
            if not molblock:raise ValueError('SDF 导出需要已知的化学连接关系，请使用 PDB/XYZ')
            from .execution import ProjectLock
            lease=stack.enter_context(ProjectLock())
            if not lease.acquire(path.parent):raise ValueError('已有本地计算运行中')
            result=chemical_request('serialize',molblock=molblock,coordinates=[[a.x,a.y,a.z]for a in atoms])
            precision=result.get('serialization_precision')
            if type(precision)is not int or not 0<=precision<=16:raise ValueError('SDF 序列化缺少可核对的坐标精度')
            if [(a['element'],a['x'],a['y'],a['z'])for a in result['atoms']]!=[(a.element,a.x,a.y,a.z)for a in atoms]:
                raise ValueError('SDF 序列化原子与当前快照不一致')
            data=(result['molblock']+'\n$$$$\n').encode('utf-8')
        else:data=_coordinate_export_bytes(atoms,fmt)
        _check_source_binding(source,origin)
        with _exclusive_export_files(paths,[origin['path']])as handles:
            _write_export_file(path,data,handles);_verify_coordinate_export(path,atoms,fmt,precision)
            _check_source_binding(source,origin)
            metadata=_geometry_provenance(atoms,origin,source,fmt,hashlib.sha256(data).hexdigest())
            _write_export_file(provenance,_export_json(metadata),handles)
            _check_source_binding(source,origin)
            if sha256(path)!=metadata['output_sha256']:raise ValueError('导出文件写入后摘要不一致')
    return path


def _selection_bytes(atoms):
    selected=[n for n,a in enumerate(atoms,1)if a.qm]
    system=list(range(1,len(atoms)+1))
    group=lambda values:'\n'.join(' '.join(map(str,values[i:i+15]))for i in range(0,len(values),15))
    return ('[ System ]\n'+group(system)+'\n[ QMatoms ]\n'+group(selected)+'\n').encode('utf-8'),selected


def _verify_export_index(path, positions, count):
    if validate_qm_group(path,'QMatoms',count)!=positions or validate_qm_group(path,'System',count)!=list(range(1,count+1)):
        raise ValueError('索引读回后与导出的有序原子位置不一致')


def _selection_mapping(atoms, atom_ids, positions, coordinate, digest, origin, mode, index_digest):
    return dict(source=coordinate['path'],source_sha256=digest,
        atom_numbering='1-based position in the loaded coordinate file, not PDB serial',
        atoms=[asdict(a)for a in atoms if a.qm],
        scope='User selection only. Topology correspondence, charge and boundaries require review.',
        schema_version=1,kind='molcpmpass_coordinate_index',index_sha256=index_digest,
        selected_positions_1based=positions,
        selected_atom_ids=[atom_ids[n-1]for n in positions]if atom_ids is not None else None,
        coordinate_format=coordinate['format'],coordinate_unit='angstrom',
        source_coordinate_unit='nm'if coordinate['format']=='gro'else'angstrom',mode=mode,
        coordinate_file=Path(coordinate['path']).name if mode=='paired'else None,
        origin_source=origin['path'],origin_source_sha256=origin['sha256'],origin_source_status=origin['status'])


def export_qm_index(path, atoms, source, *, atom_ids=None, source_binding=None):
    atoms=_export_atoms(atoms,selection=True);atom_ids=_export_atom_ids(atom_ids,len(atoms))
    origin=_source_binding(source,source_binding);_verified_coordinate_source(origin,atoms)
    path=Path(path).expanduser().absolute();mapping=path.with_name(path.name+'.mapping.json')
    data,positions=_selection_bytes(atoms)
    with _exclusive_export_files([path,mapping],[origin['path']])as handles:
        _check_source_binding(source,origin);_write_export_file(path,data,handles)
        _verify_export_index(path,positions,len(atoms));_check_source_binding(source,origin)
        metadata=_selection_mapping(atoms,atom_ids,positions,origin,origin['sha256'],origin,'existing_coordinate',hashlib.sha256(data).hexdigest())
        _write_export_file(mapping,_export_json(metadata),handles);_check_source_binding(source,origin)
        if sha256(path)!=metadata['index_sha256']:raise ValueError('导出文件写入后摘要不一致')
    return positions


def _qm_bundle_paths(index_path, coordinate_format):
    if coordinate_format not in {'pdb','xyz'}:raise ValueError('成套坐标导出仅支持 PDB 或 XYZ')
    index=Path(index_path).expanduser().absolute();coordinate=index.with_name(index.stem+'-coordinate.'+coordinate_format)
    return dict(index=index,coordinate=coordinate,mapping=index.with_name(index.name+'.mapping.json'),
        provenance=coordinate.with_name(coordinate.name+'.provenance.json'))


def _check_bundle_periodicity(origin, periodic_metadata):
    if periodic_metadata is None:
        raise ValueError('尚不能确认当前结构的周期信息，未创建成套文件')
    if not isinstance(periodic_metadata,dict):raise ValueError('当前周期信息的声明无效')
    if periodic_metadata or origin['periodic_record']is True or (origin['format']and origin['status']=='readable'and origin['periodic_record']is None):
        raise ValueError('成套 PDB/XYZ 导出不能完整保留晶胞或周期信息，请保留原坐标并核对后导出索引')


def export_qm_bundle(index_path, atoms, source=None, *, atom_ids=None, coordinate_format='pdb', periodic_metadata, source_binding=None):
    atoms=_export_atoms(atoms,selection=True);atom_ids=_export_atom_ids(atom_ids,len(atoms))
    origin=_source_binding(source,source_binding)
    _check_bundle_periodicity(origin,periodic_metadata)
    paths=_qm_bundle_paths(index_path,coordinate_format);coordinate=paths['coordinate'];index=paths['index']
    data=_coordinate_export_bytes(atoms,coordinate_format);ndx,positions=_selection_bytes(atoms)
    digest=hashlib.sha256(data).hexdigest();coor=dict(path=str(coordinate),format=coordinate_format)
    with _exclusive_export_files(list(paths.values()),[origin['path']])as handles:
        _check_source_binding(source,origin);_write_export_file(coordinate,data,handles)
        _verify_coordinate_export(coordinate,atoms,coordinate_format)
        _write_export_file(paths['provenance'],_export_json(_geometry_provenance(atoms,origin,source,coordinate_format,digest)),handles)
        _write_export_file(index,ndx,handles);_verify_export_index(index,positions,len(atoms))
        _check_source_binding(source,origin)
        metadata=_selection_mapping(atoms,atom_ids,positions,coor,digest,origin,'paired',hashlib.sha256(ndx).hexdigest())
        _write_export_file(paths['mapping'],_export_json(metadata),handles)
        _check_source_binding(source,origin)
        if sha256(coordinate)!=digest or sha256(index)!=metadata['index_sha256']:raise ValueError('导出文件写入后摘要不一致')
    return dict(paths,selected_positions=positions)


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
