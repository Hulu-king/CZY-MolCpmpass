import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional

EXT_PACKAGE_NAME = "CZY Gromacs View Extensions"
EXT_PACKAGE_VERSION = "v0.1.0 Local Extension Helper"

_TOOL_SPECS = {
    "gmx_MMPBSA": {
        "commands": ["gmx_MMPBSA"],
        "description": "MMPBSA 结合能 / 残基贡献",
    },
    "AmberTools": {
        "commands": ["MMPBSA.py", "antechamber", "parmchk2"],
        "description": "gmx_MMPBSA 依赖环境",
    },
    "APBS": {
        "commands": ["apbs"],
        "description": "表面电势计算",
    },
    "PDB2PQR": {
        "commands": ["pdb2pqr30", "pdb2pqr"],
        "description": "表面电势预处理",
    },
    "PLIP": {
        "commands": ["plip"],
        "description": "2D / 3D 相互作用分析",
    },
    "PyMOL_open_source": {
        "commands": ["pymol"],
        "description": "结构图 / 表面图 / 骨架图",
    },
}


def candidate_roots(root_hint: Optional[str] = None) -> List[Path]:
    roots: List[Path] = []
    if root_hint:
        roots.append(Path(root_hint).expanduser())
    env_root = os.environ.get("CZY_GROMACS_EXT_ROOT", "").strip()
    if env_root:
        roots.append(Path(env_root).expanduser())
    here = Path(__file__).resolve().parent
    roots.extend(
        [
            here / "czy_gromacs_extensions",
            here / "extensions",
            Path("/opt/czy-gromacs-view-extensions"),
            Path.home() / ".local" / "share" / "czy-gromacs-view-extensions",
        ]
    )
    dedup = []
    seen = set()
    for r in roots:
        key = str(r)
        if key not in seen:
            seen.add(key)
            dedup.append(r)
    return dedup


def _search_paths_from_root(root: Optional[Path] = None) -> List[str]:
    paths: List[str] = []
    if root is None:
        return paths
    for rel in ["bin", "venv/bin", "wrappers", "."]:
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


def detect_extensions(root_hint: Optional[str] = None) -> Dict[str, object]:
    found_root: Optional[Path] = None
    for root in candidate_roots(root_hint):
        if root.exists():
            found_root = root
            break

    tools = {}
    ready_count = 0
    for name, spec in _TOOL_SPECS.items():
        found = _which_any(spec["commands"], found_root)
        ok = bool(found)
        if ok:
            ready_count += 1
        tools[name] = {
            "available": ok,
            "path": found or "",
            "description": spec["description"],
            "commands": spec["commands"],
        }

    manifest_path = ""
    manifest = {}
    if found_root:
        mp = found_root / "manifest.json"
        if mp.exists():
            manifest_path = str(mp)
            try:
                manifest = json.loads(mp.read_text(encoding="utf-8"))
            except Exception:
                manifest = {}

    return {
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


def write_manifest(root: str) -> Path:
    root_path = Path(root).expanduser()
    root_path.mkdir(parents=True, exist_ok=True)
    (root_path / "bin").mkdir(parents=True, exist_ok=True)
    payload = {
        "package": "czy-gromacs-view-extensions",
        "version": EXT_PACKAGE_VERSION,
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

    tools = extension_status.get("tools", {})

    def _cmd(tool_key: str, fallback: str) -> str:
        tool = tools.get(tool_key, {})
        path = tool.get("path", "")
        return path if path else fallback

    mmpbsa_cmd = _cmd("gmx_MMPBSA", "gmx_MMPBSA")
    pdb2pqr_cmd = _cmd("PDB2PQR", "pdb2pqr30")
    apbs_cmd = _cmd("APBS", "apbs")
    plip_cmd = _cmd("PLIP", "plip")
    pymol_cmd = _cmd("PyMOL_open_source", "pymol")

    (base / "run_gmx_mmpbsa.sh").write_text(f"""#!/usr/bin/env bash
set -e
{mmpbsa_cmd} -O \\
  -i mmpbsa.in \\
  -cs md.tpr \\
  -ci {index_file} \\
  -cg {receptor} {partner} \\
  -ct md.xtc \\
  -cp topol.top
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
{pdb2pqr_cmd} --ff=AMBER snapshot_0ns.pdb snapshot_0ns.pqr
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
    calcenergy no
    calcforce no
    write pot dx potential
end

quit
""", encoding="utf-8")

    (base / "interaction_view.pml").write_text(f"""load ../snapshot_0ns.pdb
hide everything
show cartoon, {receptor}
show sticks, {partner}
show surface, {receptor}
set transparency, 0.25
color cyan, {receptor}
color yellow, {partner}
png interaction_view.png, dpi=300
# 可在命令行运行：{pymol_cmd} interaction_view.pml
""", encoding="utf-8")

    (base / "run_plip.sh").write_text(f"""#!/usr/bin/env bash
set -e
{plip_cmd} -f ../snapshot_0ns.pdb -o plip_output
""", encoding="utf-8")

    summary = summary_lines(extension_status)
    (base / "README_external_templates.txt").write_text(
        "当前项目：" + str(project_path) + "\n\n" +
        "已生成模板：\n"
        "- run_gmx_mmpbsa.sh / mmpbsa.in\n"
        "- run_apbs_electrostatics.sh / apbs.in\n"
        "- interaction_view.pml\n"
        "- run_plip.sh\n\n"
        f"当前组设置：\n- Complex: {complex_group}\n- Receptor: {receptor}\n- Partner: {partner}\n- Index: {index_file}\n\n"
        "扩展环境检测结果：\n" + "\n".join(summary) + "\n",
        encoding="utf-8",
    )

    for sh_name in ["run_gmx_mmpbsa.sh", "run_apbs_electrostatics.sh", "run_plip.sh"]:
        try:
            (base / sh_name).chmod(0o755)
        except Exception:
            pass
    return base




def category_status(status: Optional[Dict[str, object]] = None) -> Dict[str, bool]:
    if status is None:
        status = detect_extensions()
    tools = status.get("tools", {})
    def ok(name: str) -> bool:
        return bool(tools.get(name, {}).get("available"))
    return {
        "mmpbsa_ready": ok("gmx_MMPBSA") and ok("AmberTools"),
        "electrostatics_ready": ok("APBS") and ok("PDB2PQR"),
        "interaction_ready": ok("PLIP") or ok("PyMOL_open_source"),
    }


def summary_lines(status: Optional[Dict[str, object]] = None) -> List[str]:
    if status is None:
        status = detect_extensions()
    lines = []
    installed = status.get("installed", False)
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
        f"相互作用图={'√' if cats['interaction_ready'] else '×'}"
    )
    tools = status.get("tools", {})
    for name, info in tools.items():
        lines.append(f"- {name}: {'可用' if info.get('available') else '缺失'} {info.get('path', '')}".rstrip())
    return lines


def main() -> int:
    status = detect_extensions()
    print(f"{EXT_PACKAGE_NAME} {EXT_PACKAGE_VERSION}")
    for line in summary_lines(status):
        print(line)
    if "--write-manifest" in sys.argv:
        idx = sys.argv.index("--write-manifest")
        if idx + 1 >= len(sys.argv):
            print("用法：python CZY_Gromacs_View_Extensions_v1.py --write-manifest /path/to/extensions")
            return 2
        manifest = write_manifest(sys.argv[idx + 1])
        print(f"已写入 manifest: {manifest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
