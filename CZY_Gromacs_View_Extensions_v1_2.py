
import json
import os
import shutil
import subprocess
import sys
import time
import tempfile
from pathlib import Path
from typing import Dict, List, Optional

EXT_PACKAGE_NAME = "CZY Gromacs View Extensions"
EXT_PACKAGE_VERSION = "v0.1.2 + Runtime Probe Fix"

_TOOL_SPECS = {
    "gmx_MMPBSA": {
        "commands": ["gmx_MMPBSA", "gmx_MMPBSA_ana"],
        "description": "MM/PBSA 结合能与残基分解",
    },
    "AmberTools": {
        "commands": ["antechamber", "parmchk2", "tleap", "cpptraj"],
        "description": "gmx_MMPBSA 核心依赖",
    },
    "APBS": {
        "commands": ["apbs"],
        "description": "Poisson-Boltzmann 电势计算",
    },
    "PDB2PQR": {
        "commands": ["pdb2pqr30", "pdb2pqr"],
        "description": "APBS 前处理",
    },
    "PLIP": {
        "commands": ["plip", "plipcmd"],
        "description": "蛋白-配体相互作用识别",
    },
    "PyMOL_open_source": {
        "commands": ["pymol"],
        "description": "开源版 PyMOL 渲染",
    },
}


def _script_dir() -> Path:
    return Path(__file__).resolve().parent


def _default_local_root() -> Path:
    return _script_dir() / "czy_gromacs_extensions"


def candidate_roots(root_hint: Optional[str] = None) -> List[Path]:
    roots: List[Path] = []
    if root_hint:
        roots.append(Path(root_hint).expanduser())
    env_root = os.environ.get("CZY_GROMACS_EXT_ROOT", "").strip()
    if env_root:
        roots.append(Path(env_root).expanduser())
    here = _script_dir()
    roots.extend(
        [
            here / "czy_gromacs_extensions",
            here / "extensions",
            Path("/opt/czy-gromacs-view-extensions"),
            Path("/opt/czy-gromacs-view-extensions/helper"),
            Path.home() / ".local" / "share" / "czy-gromacs-view-extensions",
        ]
    )
    dedup: List[Path] = []
    seen = set()
    for r in roots:
        key = str(r.resolve()) if r.exists() else str(r)
        if key not in seen:
            seen.add(key)
            dedup.append(r)
    return dedup


def _find_existing_root(root_hint: Optional[str] = None) -> Optional[Path]:
    for root in candidate_roots(root_hint):
        if root.exists():
            return root
    return None


def _search_paths_from_root(root: Optional[Path] = None) -> List[str]:
    paths: List[str] = []
    if root is None:
        return paths
    rels = [
        "bin",
        "venv/bin",
        "conda_env/bin",
        "ambertools/bin",
        "apbs",
        "apbs/bin",
        "pymol",
        "pymol/bin",
        "wrappers",
        ".",
    ]
    for rel in rels:
        candidate = (root / rel).resolve() if rel != "." else root.resolve()
        if candidate.exists():
            paths.append(str(candidate))
    return paths


def _which_any(commands: List[str], root: Optional[Path] = None) -> Optional[str]:
    search_paths = _search_paths_from_root(root)
    path_env = os.environ.get("PATH", "")
    if search_paths:
        path_env = os.pathsep.join(search_paths + [path_env])
    for command in commands:
        found = shutil.which(command, path=path_env)
        if found:
            return found
    return None


_PROBE_CACHE = {}

def _probe_tool(name, command, root):
    key=(name,command,Path(command).stat().st_mtime_ns)
    cached=_PROBE_CACHE.get(key)
    if cached and time.monotonic()-cached[0]<20:
        return cached[1]
    args=[command,"--version"]
    if name=="PLIP": args=[command,"--help"]
    if name=="PyMOL_open_source": args=[command,"-cq","-d","quit"]
    if name=="AmberTools":
        native=root/"conda_env/bin/python" if root else None
        if native and native.exists():
            args=[str(native),"-c","import parmed; print('AmberTools Python OK')"]
    try:
        with tempfile.TemporaryDirectory(prefix="czy-tool-probe-") as scratch:
            result=subprocess.run(args,capture_output=True,text=True,timeout=8,cwd=scratch)
        output=(result.stdout+result.stderr).strip()
        ok=result.returncode==0
        if name=="APBS":ok=result.returncode in (0,13) and "APBS" in output and "error while loading" not in output.lower()
        if name=="AmberTools" and root:
            ok=ok and all(_which_any([c],root) for c in ["antechamber","parmchk2","tleap","cpptraj","sander"])
        value={"ok":ok,"exit_code":result.returncode,"command":args,"output":output[-1500:]}
    except Exception as exc:
        value={"ok":False,"command":args,"error":str(exc)}
    _PROBE_CACHE[key]=(time.monotonic(),value)
    return value

def detect_extensions(root_hint: Optional[str] = None) -> Dict[str, object]:
    found_root = _find_existing_root(root_hint)
    tools = {}
    ready_count = 0

    for name, spec in _TOOL_SPECS.items():
        found = _which_any(spec["commands"], found_root)
        probe = _probe_tool(name, found, found_root) if found else {"ok":False,"error":"Executable not found"}
        ok = bool(found) and probe["ok"]
        if ok:
            ready_count += 1
        tools[name] = {
            "available": ok,
            "path": found or "",
            "description": spec["description"],
            "commands": spec["commands"],
            "runtime_probe":probe,
        }

    manifest = {}
    manifest_path = ""
    if found_root:
        mp = found_root / "manifest.json"
        if mp.exists():
            manifest_path = str(mp)
            try:
                manifest = json.loads(mp.read_text(encoding="utf-8"))
            except Exception:
                manifest = {}

    status = {
        "package_name": EXT_PACKAGE_NAME,
        "version": EXT_PACKAGE_VERSION,
        "root": str(found_root) if found_root else "",
        "installed": bool(found_root),
        "ready_count": ready_count,
        "tool_count": len(_TOOL_SPECS),
        "manifest_path": manifest_path,
        "manifest": manifest,
        "tools": tools,
    }
    status["categories"] = category_status(status)
    return status


def write_manifest(root: str) -> Path:
    root_path = Path(root).expanduser()
    root_path.mkdir(parents=True, exist_ok=True)
    for rel in ["bin", "venv", "scripts", "templates", "wrappers"]:
        (root_path / rel).mkdir(parents=True, exist_ok=True)
    payload = {
        "package": "czy-gromacs-view-extensions",
        "version": "0.2-local-real-bridge",
        "tools": {name: False for name in _TOOL_SPECS},
        "features": [
            "mmpbsa",
            "per_residue_decomp",
            "electrostatics",
            "plip_2d_interactions",
            "pymol_structural_rendering",
        ],
    }
    manifest = root_path / "manifest.json"
    manifest.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return manifest


def _write_wrapper(wrapper_path: Path, body: str) -> None:
    wrapper_path.write_text(body, encoding="utf-8")
    try:
        wrapper_path.chmod(0o755)
    except Exception:
        pass


def write_install_helpers(root: Optional[str] = None) -> Path:
    root_path = Path(root).expanduser() if root else _default_local_root()
    if not (root_path / 'manifest.json').exists(): write_manifest(str(root_path))
    scripts_dir = root_path / "scripts"
    bin_dir = root_path / "bin"
    templates_dir = root_path / "templates"
    scripts_dir.mkdir(parents=True, exist_ok=True)
    bin_dir.mkdir(parents=True, exist_ok=True)
    templates_dir.mkdir(parents=True, exist_ok=True)

    (root_path / "requirements-python-tools.txt").write_text(
        "\n".join([
            "pdb2pqr",
            "plip",
            "pymol-open-source",
        ]) + "\n",
        encoding="utf-8",
    )

    (root_path / "gmx_mmpbsa_env.yml").write_text(
        """name: gmxMMPBSA
channels:
  - conda-forge
dependencies:
  - python=3.11
  - ambertools<=23.3
  - mpi4py=4.0.1
  - numpy=1.26.4
  - matplotlib=3.7.3
  - scipy=1.14.1
  - pandas=1.5.3
  - seaborn=0.11.2
  - pip
  - openmpi
  - openssh
  - pip:
      - gmx-MMPBSA
""",
        encoding="utf-8",
    )

    _write_wrapper(
        scripts_dir / "install_python_tools.sh",
        f"""#!/usr/bin/env bash
set -e
ROOT="{root_path}"
python3 -m venv "$ROOT/venv"
"$ROOT/venv/bin/python" -m pip install --upgrade pip wheel setuptools
"$ROOT/venv/bin/python" -m pip install -r "$ROOT/requirements-python-tools.txt"
echo "Python 扩展工具已安装到: $ROOT/venv"
echo "当前可检测: pdb2pqr / plip / pymol (若 pymol-open-source 在你的平台有可用包)"
""",
    )

    _write_wrapper(
        scripts_dir / "install_gmx_mmpbsa_conda.sh",
        f"""#!/usr/bin/env bash
set -e
ROOT="{root_path}"
YML="$ROOT/gmx_mmpbsa_env.yml"
if command -v micromamba >/dev/null 2>&1; then
  micromamba env create -y -p "$ROOT/conda_env" -f "$YML" || micromamba env update -y -p "$ROOT/conda_env" -f "$YML"
elif command -v mamba >/dev/null 2>&1; then
  mamba env create -y -p "$ROOT/conda_env" -f "$YML" || mamba env update -y -p "$ROOT/conda_env" -f "$YML"
elif command -v conda >/dev/null 2>&1; then
  conda env create -y -p "$ROOT/conda_env" -f "$YML" || conda env update -y -p "$ROOT/conda_env" -f "$YML"
else
  echo "没有检测到 conda / mamba / micromamba。请先安装其中之一。"
  exit 1
fi
echo "gmx_MMPBSA + AmberTools 环境已安装到: $ROOT/conda_env"
""",
    )

    _write_wrapper(
        scripts_dir / "install_apbs_from_archive.sh",
        f"""#!/usr/bin/env bash
set -e
ROOT="{root_path}"
ARCHIVE="${{1:-}}"
if [ -z "$ARCHIVE" ]; then
  echo "用法: ./install_apbs_from_archive.sh /path/to/APBS-Linux-archive.tar.gz"
  exit 1
fi
rm -rf "$ROOT/apbs"
mkdir -p "$ROOT/apbs"
tar -xf "$ARCHIVE" -C "$ROOT/apbs" --strip-components=1
echo "APBS 已解压到: $ROOT/apbs"
echo "如果二进制不在 apbs/bin 下，请手动检查目录结构。"
""",
    )

    _write_wrapper(
        scripts_dir / "activate_czy_extensions.sh",
        f"""#!/usr/bin/env bash
ROOT="{root_path}"
export CZY_GROMACS_EXT_ROOT="$ROOT"
export PATH="$ROOT/bin:$ROOT/wrappers:$ROOT/venv/bin:$ROOT/conda_env/bin:$ROOT/apbs/bin:$ROOT/apbs:$PATH"
echo "已加载 CZY 扩展环境:"
echo "  CZY_GROMACS_EXT_ROOT=$ROOT"
""",
    )

    wrapper_defs = {
        "gmx_MMPBSA": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
exec "$ROOT/conda_env/bin/gmx_MMPBSA" "$@"
""",
        "gmx_MMPBSA_ana": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
exec "$ROOT/conda_env/bin/gmx_MMPBSA_ana" "$@"
""",
        "antechamber": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
exec "$ROOT/conda_env/bin/antechamber" "$@"
""",
        "parmchk2": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
exec "$ROOT/conda_env/bin/parmchk2" "$@"
""",
        "tleap": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
exec "$ROOT/conda_env/bin/tleap" "$@"
""",
        "cpptraj": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
exec "$ROOT/conda_env/bin/cpptraj" "$@"
""",
        "pdb2pqr": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
if [ -x "$ROOT/venv/bin/pdb2pqr30" ]; then
  exec "$ROOT/venv/bin/pdb2pqr30" "$@"
else
  exec "$ROOT/venv/bin/pdb2pqr" "$@"
fi
""",
        "plip": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
exec "$ROOT/venv/bin/plip" "$@"
""",
        "pymol": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
exec "$ROOT/venv/bin/pymol" "$@"
""",
        "apbs": """#!/usr/bin/env bash
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
if [ -x "$ROOT/apbs/bin/apbs" ]; then
  exec "$ROOT/apbs/bin/apbs" "$@"
elif [ -x "$ROOT/apbs/apbs" ]; then
  exec "$ROOT/apbs/apbs" "$@"
else
  echo "没有找到 APBS 可执行文件。"
  exit 1
fi
""",
    }

    # Merely generating installers must preserve an existing installation and custom wrappers.
    for name, module in [('pdb2pqr', 'pdb2pqr'), ('pdb2pqr30', 'pdb2pqr'), ('plip', 'plip.plipcmd'), ('pymol', 'pymol')]:
        wrapper_defs[name] = '''#!/usr/bin/env bash
set -e
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1
''' + f'''if [ -x "$ROOT/conda_env/bin/python" ] && "$ROOT/conda_env/bin/python" -c "import {module}" >/dev/null 2>&1; then
  exec "$ROOT/conda_env/bin/python" -m {module} "$@"
fi
exec "$ROOT/venv/bin/python" -m {module} "$@"
'''
    for name, body in wrapper_defs.items():
        if not (bin_dir / name).exists():
            _write_wrapper(bin_dir / name, body)

    (templates_dir / "README_installation.txt").write_text(
        "CZY Gromacs View 扩展安装辅助脚本\n\n"
        "建议顺序：\n"
        "1. 先运行 scripts/install_python_tools.sh（安装 PDB2PQR / PLIP / 可能的开源 PyMOL）\n"
        "2. 再运行 scripts/install_gmx_mmpbsa_conda.sh（安装 gmx_MMPBSA + AmberTools）\n"
        "3. 最后运行 scripts/install_apbs_from_archive.sh <APBS压缩包>\n\n"
        "完成后可以 source scripts/activate_czy_extensions.sh 再测试命令。\n",
        encoding="utf-8",
    )
    return root_path


def category_status(status: Optional[Dict[str, object]] = None) -> Dict[str, bool]:
    if status is None:
        status = detect_extensions()
    tools = status.get("tools", {})

    def ok(name: str) -> bool:
        return bool(tools.get(name, {}).get("available"))

    return {
        "mmpbsa_ready": ok("gmx_MMPBSA") and ok("AmberTools"),
        "electrostatics_ready": ok("APBS") and ok("PDB2PQR"),
        "interaction_ready": ok("PLIP"),
        "pymol_ready": ok("PyMOL_open_source"),
    }


def summary_lines(status: Optional[Dict[str, object]] = None) -> List[str]:
    if status is None:
        status = detect_extensions()
    lines = []
    installed = bool(status.get("installed", False))
    root = status.get("root", "")
    manifest = status.get("manifest", {}) or {}
    manifest_version = manifest.get("version", "")
    helper_version = status.get("version", EXT_PACKAGE_VERSION)
    lines.append(f"扩展目录：{'已检测到' if installed else '未检测到'}")
    if root:
        lines.append(f"扩展根目录：{root}")
    lines.append(f"扩展版本：{manifest_version or helper_version}")
    cats = category_status(status)
    lines.append(
        "功能就绪："
        f"MMPBSA={'√' if cats['mmpbsa_ready'] else '×'}  "
        f"电势={'√' if cats['electrostatics_ready'] else '×'}  "
        f"相互作用图={'√' if cats['interaction_ready'] else '×'}  "
        f"PyMOL渲染={'√' if cats['pymol_ready'] else '×'}"
    )
    tools = status.get("tools", {})
    for name, info in tools.items():
        lines.append(f"- {name}: {'可用' if info.get('available') else '缺失'} {info.get('path', '')}".rstrip())
    return lines


def generate_external_templates(
    project_path: str,
    receptor: str = "Protein",
    partner: str = "Ligand",
    complex_group: str = "Complex",
    index_file: str = "index.ndx",
    extension_status: Optional[Dict[str, object]] = None,
) -> Path:
    base = Path(project_path).expanduser() / "analysis" / "external_templates"
    base.mkdir(parents=True, exist_ok=True)

    if extension_status is None:
        extension_status = detect_extensions()

    root = Path(str(extension_status.get("root") or _default_local_root()))
    bin_dir = root / "bin"
    tools = extension_status.get("tools", {})

    def _cmd(tool_key: str, fallback: str) -> str:
        candidate = bin_dir / fallback
        if candidate.exists():
            return str(candidate)
        tool = tools.get(tool_key, {}) or {}
        path = tool.get("path", "")
        return path if path else fallback

    mmpbsa_cmd = _cmd("gmx_MMPBSA", "gmx_MMPBSA")
    mmpbsa_ana_cmd = _cmd("gmx_MMPBSA", "gmx_MMPBSA_ana")
    pdb2pqr_cmd = _cmd("PDB2PQR", "pdb2pqr")
    apbs_cmd = _cmd("APBS", "apbs")
    plip_cmd = _cmd("PLIP", "plip")
    pymol_cmd = _cmd("PyMOL_open_source", "pymol")

    (base / "run_gmx_mmpbsa.sh").write_text(f"""#!/usr/bin/env bash
set -e
RECEPTOR_GROUP_ID=1
PARTNER_GROUP_ID=13
{mmpbsa_cmd} -O \\
  -i mmpbsa.in \\
  -cs md.tpr \\
  -ci {index_file} \\
  -cg "$RECEPTOR_GROUP_ID" "$PARTNER_GROUP_ID" \\
  -ct md.xtc \\
  -cp topol.top
""", encoding="utf-8")

    (base / "run_gmx_mmpbsa_ana.sh").write_text(f"""#!/usr/bin/env bash
set -e
{mmpbsa_ana_cmd} -f FINAL_RESULTS_MMPBSA.dat
""", encoding="utf-8")

    (base / "mmpbsa.in").write_text("""&general
sys_name="CZY Gromacs View Project"
startframe=1
interval=10
verbose=1
/
&gb
igb=5
saltcon=0.150
/
&decomp
idecomp=1
dec_verbose=1
/
""", encoding="utf-8")

    (base / "run_apbs_electrostatics.sh").write_text(f"""#!/usr/bin/env bash
set -e
SNAPSHOT_PDB="${{1:-snapshot_0ns.pdb}}"
{pdb2pqr_cmd} --ff=AMBER "$SNAPSHOT_PDB" snapshot_0ns.pqr
{apbs_cmd} apbs.in
""", encoding="utf-8")

    (base / "apbs.in").write_text("""read
    mol pqr snapshot_0ns.pqr
end

elec
    mg-auto
    dime 161 161 161
    cglen 80 80 80
    fglen 50 50 50
    cgcent mol 1
    fgcent mol 1
    mol 1
    lpbe
    bcfl sdh
    pdie 2.0
    sdie 78.5
    srfm smol
    chgm spl2
    sdens 10.0
    srad 1.4
    swin 0.3
    temp 298.15
    calcenergy total
    calcforce no
    write pot dx potential
end

quit
""", encoding="utf-8")

    (base / "run_plip.sh").write_text(f"""#!/usr/bin/env bash
set -e
SNAPSHOT_PDB="${{1:-snapshot_0ns.pdb}}"
{plip_cmd} -f "$SNAPSHOT_PDB" -o plip_output
""", encoding="utf-8")

    (base / "interaction_view.pml").write_text(f"""load snapshot_0ns.pdb
hide everything
show cartoon, {receptor}
show sticks, {partner}
show surface, {receptor}
set transparency, 0.25
color cyan, {receptor}
color yellow, {partner}
png interaction_view.png, dpi=300
""", encoding="utf-8")

    (base / "run_pymol_render.sh").write_text(f"""#!/usr/bin/env bash
set -e
{pymol_cmd} -cq interaction_view.pml
""", encoding="utf-8")

    (base / "snapshot_from_md.sh").write_text("""#!/usr/bin/env bash
set -e
echo "请使用 GROMACS 先导出 snapshot_0ns.pdb / snapshot_50ns.pdb / snapshot_100ns.pdb，再运行扩展工具。"
""", encoding="utf-8")

    summary = summary_lines(extension_status)
    cats = category_status(extension_status)
    (base / "README_external_templates.txt").write_text(
        "当前项目：" + str(project_path) + "\n\n" +
        "已生成真实扩展运行模板：\n"
        "- run_gmx_mmpbsa.sh / run_gmx_mmpbsa_ana.sh / mmpbsa.in\n"
        "- run_apbs_electrostatics.sh / apbs.in\n"
        "- run_plip.sh\n"
        "- interaction_view.pml / run_pymol_render.sh\n\n"
        f"当前组设置：\n- Complex: {complex_group}\n- Receptor: {receptor}\n- Partner: {partner}\n- Index: {index_file}\n\n"
        "说明：gmx_MMPBSA 里 -cg 需要数值组号，脚本开头已预留变量，请按你的 index.ndx 调整。\n\n"
        "扩展环境检测结果：\n" + "\n".join(summary) + "\n\n"
        "功能就绪：\n"
        f"- MMPBSA: {'是' if cats['mmpbsa_ready'] else '否'}\n"
        f"- 电势: {'是' if cats['electrostatics_ready'] else '否'}\n"
        f"- 相互作用图: {'是' if cats['interaction_ready'] else '否'}\n"
        f"- PyMOL渲染: {'是' if cats['pymol_ready'] else '否'}\n",
        encoding="utf-8",
    )

    for sh_name in [
        "run_gmx_mmpbsa.sh",
        "run_gmx_mmpbsa_ana.sh",
        "run_apbs_electrostatics.sh",
        "run_plip.sh",
        "run_pymol_render.sh",
        "snapshot_from_md.sh",
    ]:
        try:
            (base / sh_name).chmod(0o755)
        except Exception:
            pass
    return base


if __name__ == "__main__":
    status = detect_extensions()
    print("\n".join(summary_lines(status)))
