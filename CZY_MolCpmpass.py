
import json
import signal
import czy_analysis_support as endpoint_support
import base64
import math
import os
import re
import shlex
import tempfile
import importlib
import importlib.util
import hashlib
import subprocess
import shutil
import sys
from dataclasses import field, asdict, dataclass
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Tuple

from PySide6.QtCore import QObject, QProcess, Qt, Signal, QTimer, QEventLoop, QUrl
from PySide6.QtGui import QAction, QPixmap, QTextCursor
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QInputDialog,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPushButton,
    QPlainTextEdit,
    QScrollArea,
    QSplitter,
    QTabWidget,
    QTableWidget,
    QTableWidgetItem,
    QTextEdit,
    QVBoxLayout,
    QWidget,
    QSlider,
)

try:
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
    from matplotlib.figure import Figure

    MATPLOTLIB_AVAILABLE = True
except Exception:
    MATPLOTLIB_AVAILABLE = False
    FigureCanvas = None
    Figure = None

try:
    from PySide6.QtWebEngineWidgets import QWebEngineView
    WEBENGINE_AVAILABLE = True
except Exception:
    QWebEngineView = None
    WEBENGINE_AVAILABLE = False

try:
    import imageio.v2 as imageio
    IMAGEIO_AVAILABLE = True
except Exception:
    imageio = None
    IMAGEIO_AVAILABLE = False


PDB_WATER_NAMES = {
    "HOH", "WAT", "SOL", "TIP3", "TIP3P", "TIP4", "TIP4P", "SPC", "SPCE", "H2O"
}
PDB_ION_NAMES = {
    "NA", "NA+", "CL", "CL-", "K", "K+", "CA", "CA2", "MG", "MG2", "ZN", "ZN2",
    "MN", "MN2", "FE", "FE2", "FE3", "CU", "CU2", "CO", "CO2", "NI", "NI2",
    "CD", "CD2", "HG", "CS", "RB", "LI", "SR", "BA", "IOD", "BR", "F"
}
PDB_STANDARD_AA = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE",
    "PRO","SER","THR","TRP","TYR","VAL","MSE","HID","HIE","HIP","ASH","GLH","LYN","CYX","NLN"
}
PDB_STANDARD_NA = {
    "A","C","G","U","T","DA","DC","DG","DT","DU","ADE","CYT","GUA","THY","URA"
}


EXT_HELPER_MODULE_NAMES = [
    "CZY_Gromacs_View_Extensions_v1_2",
    "CZY_Gromacs_View_Extensions_v1_1",
    "CZY_Gromacs_View_Extensions_v1",
]
extpkg = None
EXT_HELPER_AVAILABLE = False


def _extension_helper_candidates() -> List[Path]:
    here = Path(__file__).resolve().parent
    env_helper = os.environ.get("CZY_GROMACS_EXT_HELPER", "").strip()
    candidates: List[Path] = []
    if env_helper:
        candidates.append(Path(env_helper).expanduser())

    search_dirs = [
        here,
        here / "extensions",
        Path("/opt/czy-gromacs-view-extensions"),
        Path("/opt/czy-gromacs-view-extensions") / "helper",
        Path.home() / ".local" / "share" / "czy-gromacs-view-extensions",
    ]
    for module_name in EXT_HELPER_MODULE_NAMES:
        for search_dir in search_dirs:
            candidates.append(search_dir / f"{module_name}.py")

    # 兜底：同目录和常见扩展目录下的任意扩展助手脚本
    wildcard_dirs = search_dirs
    for search_dir in wildcard_dirs:
        if search_dir.exists():
            candidates.extend(sorted(search_dir.glob("CZY_Gromacs_View_Extensions*.py")))

    seen = set()
    dedup: List[Path] = []
    for item in candidates:
        key = str(item)
        if key not in seen:
            seen.add(key)
            dedup.append(item)
    return dedup


def _load_extension_helper() -> bool:
    global extpkg, EXT_HELPER_AVAILABLE
    # 先尝试按模块名直接导入，兼容 v1_1 / v1
    for module_name in EXT_HELPER_MODULE_NAMES:
        try:
            extpkg = importlib.import_module(module_name)
            EXT_HELPER_AVAILABLE = True
            return True
        except Exception:
            pass

    # 再尝试按文件路径加载
    for candidate in _extension_helper_candidates():
        if not candidate.exists():
            continue
        try:
            module_name = candidate.stem
            spec = importlib.util.spec_from_file_location(module_name, candidate)
            if spec is None or spec.loader is None:
                continue
            module = importlib.util.module_from_spec(spec)
            sys.modules[module_name] = module
            spec.loader.exec_module(module)
            extpkg = module
            EXT_HELPER_AVAILABLE = True
            return True
        except Exception:
            continue

    extpkg = None
    EXT_HELPER_AVAILABLE = False
    return False


def _load_best_extension_helper_for_install():
    candidates = []

    if EXT_HELPER_AVAILABLE and extpkg is not None:
        candidates.append(extpkg)

    for candidate in _extension_helper_candidates():
        if not candidate.exists():
            continue
        try:
            module_name = candidate.stem
            spec = importlib.util.spec_from_file_location(module_name, candidate)
            if spec is None or spec.loader is None:
                continue
            module = importlib.util.module_from_spec(spec)
            sys.modules[module_name] = module
            spec.loader.exec_module(module)
            candidates.append(module)
        except Exception:
            continue

    seen = set()
    for module in candidates:
        key = getattr(module, "__file__", None) or id(module)
        if key in seen:
            continue
        seen.add(key)
        if hasattr(module, "write_install_helpers"):
            return module
    return None


_load_extension_helper()

try:
    from czy_docking_pipeline_module import (
        DockingPDBScanner,
        StructureExtractor,
        ProteinCleaner,
        ProteinIntegrityChecker,
        make_ligand_itp_from_gmx_top,
        merge_protein_and_ligand_gro,
        build_combined_topology,
        repair_solvent_count,
        DockingWorkflowPlanner,
        WorkflowPaths as DockWorkflowPaths,
        WorkflowConfig as DockWorkflowConfig,
        WorkflowState as DockWorkflowState,
        QT_BINDING as DOCKING_QT_BINDING,
    )
    if DOCKING_QT_BINDING:
        from czy_docking_pipeline_module import DockingPipelineWizard
    else:
        DockingPipelineWizard = None
    DOCKING_WORKFLOW_AVAILABLE = True
    DOCKING_WORKFLOW_IMPORT_ERROR = ""
except Exception as exc:
    DockingPDBScanner = None
    StructureExtractor = None
    ProteinCleaner = None
    ProteinIntegrityChecker = None
    make_ligand_itp_from_gmx_top = None
    merge_protein_and_ligand_gro = None
    build_combined_topology = None
    repair_solvent_count = None
    DockingWorkflowPlanner = None
    DockWorkflowPaths = None
    DockWorkflowConfig = None
    DockWorkflowState = None
    DockingPipelineWizard = None
    DOCKING_QT_BINDING = None
    DOCKING_WORKFLOW_AVAILABLE = False
    DOCKING_WORKFLOW_IMPORT_ERROR = str(exc)

APP_NAME = "CZY MolCpmpass"
APP_VERSION = "0.12.0.dev8"
RELEASE_NOTES = [
    "v0.7.1：统一旧页面、滚动区域与弹窗的配色，修复环境区按钮高度不足及组件名称截断。",
    "v0.7.0：按项目、结构与建模、计算、结果、设置重排导航，保留原有 MD 和分析工作流。",
    "新增 CP2K、GROMACS–CP2K 联算及可选 PLUMED 输入；提供任务日志和独立运行目录。",
    "新增结构查看、坐标和化学键编辑、小分子构建与优化、QM 索引导出，以及 Avogadro / PyMOL 调用。",
    "新增 PLUMED driver、GROMACS 联动、sum_hills 和数值结果绘图；集中检测环境与查看许可证。",
    "支持从 PDB 开始逐步完成 pdb2gmx、editconf、solvate、genion、EM、NVT、NPT 和正式 MD。",
    "启动时自动检测 GROMACS 路径、版本、GPU 后端和 NVIDIA 显卡信息。",
    "新增高级分析中心：复合物/受体/伙伴 RMSD、Rg、RMSF、距离、SASA、Buried SASA、轨迹快照、氢键数量与占有率、PCA、FEL、B-factor。",
    "支持蛋白-小分子、蛋白-蛋白、蛋白-肽、小分子-小分子四种分析预设，并支持自定义 index.ndx 分组。",
    "支持把当前分析图导出为 PNG、JPG、SVG 或 PDF，并可直接打开已有 .xvg 结果文件。",
    "新增外部高级分析模板生成：gmx_MMPBSA、APBS/PDB2PQR、PyMOL/PLIP 脚本模板。",
    "支持保存和读取项目配置，方便重复使用同一个项目流程。",
    "新增主包 / 扩展包联动检测：可识别本地高级分析扩展是否已安装。",
    "帮助菜单新增扩展状态说明，外部高级分析模板会显示当前扩展工具就绪情况。",
    "新增 Docking PDB → MD 向导入口、候选配体扫描表和命令计划预览。",
]
CONTACT_EMAIL = "czy406382908@gmail.com"
CONTACT_WECHAT = "gaiweixinbuchangyong"
DONATION_QR_BASE64 = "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"


INSTALL_LANGUAGE_MAP = {"zh_CN": "zh_CN", "en_US": "en_US", "en": "en_US", "zh": "zh_CN"}

UI_TRANSLATIONS_EN: Dict[str, str] = {
    "文件": "File", "工作流": "Workflow", "进阶模式": "Advanced Mode", "帮助": "Help",
    "保存项目配置": "Save Project Config", "读取项目配置": "Load Project Config",
    "初始化项目目录结构": "Initialize Project Structure", "Docking PDB → MD 向导": "Docking PDB → MD Wizard",
    "扫描当前 Docking PDB": "Scan Current Docking PDB", "生成 Docking→MD 命令计划": "Generate Docking→MD Command Plan",
    "运行 Docking→MD": "Run Docking→MD", "项目配置…": "Open Advanced Project Config",
    "分步参数…": "Open Advanced Step Parameters", "分析与绘图…": "Open Advanced Analysis & Plotting",
    "打开轨迹查看器": "Open Trajectory Viewer", "查看更新说明": "View Release Notes",
    "查看扩展状态": "Check Extension Status", "关于 / 联系方式": "About / Contact",
    "项目配置": "Advanced Project Config", "分步参数": "Advanced Step Parameters",
    "分析与绘图": "Advanced Analysis & Plotting", "轨迹查看 / Movie Viewer": "Trajectory Viewer / Movie Viewer",
    "执行日志": "Execution Log", "当前运行环境": "Current Runtime Environment",
    "刷新环境检测": "Refresh Runtime Detection", "全局项目输入（固定）": "Global Project Inputs (Pinned)",
    "项目路径": "Project Path", "选择项目路径": "Choose Project Path", "初始化项目目录": "Initialize Project",
    "当前复合物 PDB": "Current Complex PDB", "选择 PDB 文件": "Choose PDB File",
    "辅助 ligand 文件": "Auxiliary Ligand File", "选择 ligand sdf/mol2": "Choose Ligand SDF/MOL2",
    "当前没有运行 Docking→MD 任务": "No Docking→MD task is running", "Docking→MD 工作流阶段": "Docking→MD Workflow Stages",
    "Docking→MD 执行": "Docking→MD Execution", "生成命令计划预览": "Preview Command Plan",
    "停止当前任务": "Stop Current Task", "工作流参数面板": "Workflow Parameter Panel",
    "力场": "Force Field", "水模型": "Water Model", "盒子类型": "Box Type", "盒边距离 (nm)": "Box Distance (nm)",
    "时间步长 dt (ps)": "Time Step dt (ps)", "温度 (K)": "Temperature (K)", "压力 (bar)": "Pressure (bar)",
    "EM 步数": "EM Steps", "NVT 步数": "NVT Steps", "NPT 步数": "NPT Steps", "MD 步数": "MD Steps",
    "离子模式": "Ion Mode", "仅中和": "Neutralize Only", "中和 + 指定盐浓度": "Neutralize + Salt Concentration",
    "正离子": "Positive Ion", "负离子": "Negative Ion", "genion 选择组": "genion Selection Group",
    "盐浓度 (mol/L)": "Salt Concentration (mol/L)",
    "启用 GPU 加速（mdrun 使用 GPU 参数）": "Enable GPU Acceleration (use GPU flags for mdrun)",
    "应用到当前工作流": "Apply to Current Workflow", "按这些参数重写当前项目 MDP": "Rewrite Current Project MDPs",
    "主操作": "Main Actions", "确认当前 ligand 选择": "Confirm Current Ligand Selection",
    "运行状态：未开始。": "Resume Hint: Not started.", "分析结果画图": "Analysis Plotting",
    "刷新分析文件列表": "Refresh Analysis File List", "绘制所选 .xvg": "Plot Selected .xvg",
    "打开已有 .xvg": "Open Existing .xvg", "导出当前图片": "Export Current Figure",
    "将 complex / protein / ligand 汇总在一张图": "Combine complex / protein / ligand in one plot",
    "左键点击分析曲线时联动轨迹": "Link trajectory when left-clicking a curve", "分析体系类型": "Analysis System Type",
    "应用体系预设": "Apply Profile", "自定义 index.ndx（可选）": "Custom index.ndx (optional)",
    "分组与时间设置": "Groups and Time Settings", "复合物组名": "Complex Group",
    "受体组名": "Receptor Group", "配体/伙伴组名": "Ligand/Partner Group",
    "轨迹快照输出组": "Snapshot Output Group", "快照时间点 ns（逗号分隔）": "Snapshot Times ns (comma separated)",
    "PCA 组": "PCA Group", "B-factor 组": "B-factor Group", "分析命令设置": "Analysis Command Options",
    "运行所选分析": "Run Selected Analyses", "外部高级分析模板": "External Advanced Analysis",
    "生成外部高级分析模板": "Generate External Templates", "生成扩展安装脚本": "Generate Extension Installer Scripts",
    "刷新扩展检测": "Refresh Extension Detection", "打开外部模板目录": "Open External Template Directory",
    "快照 PDB": "Snapshot PDB", "MMPBSA 受体组号": "MMPBSA Receptor Group ID",
    "MMPBSA 配体/伙伴组号": "MMPBSA Ligand/Partner Group ID", "检查 index 组": "Inspect index Groups",
    "运行 MMPBSA": "Run MMPBSA", "打开 MMPBSA 分析": "Open MMPBSA Analyzer",
    "运行 APBS 电势": "Run APBS Electrostatics", "运行 PLIP 相互作用": "Run PLIP Interaction",
    "运行 PyMOL 渲染": "Run PyMOL Render", "打开外部结果目录": "Open External Results Directory",
    "Energy / 温度 / 压力 / 密度": "Energy / Temperature / Pressure / Density",
    "体系能量项演变（不是结合自由能）": "System energy terms (not binding free energy)",
    "复合物 RMSD / VRMSD": "Complex RMSD / VRMSD", "受体 RMSD": "Receptor RMSD",
    "配体/伙伴 RMSD": "Ligand/Partner RMSD", "受体 RMSF": "Receptor RMSF",
    "配体/伙伴 RMSF": "Ligand/Partner RMSF", "复合物 Rg / Gyrate": "Complex Rg / Gyrate",
    "受体 Rg / Gyrate": "Receptor Rg / Gyrate", "配体/伙伴 Rg / Gyrate": "Ligand/Partner Rg / Gyrate",
    "小分子/伙伴-受体距离演变": "Ligand/Partner-Receptor Distance Evolution",
    "复合物 SASA": "Complex SASA", "受体 SASA": "Receptor SASA", "配体/伙伴 SASA": "Ligand/Partner SASA",
    "轨迹构象快照": "Trajectory Snapshots", "氢键数量演变": "Hydrogen Bond Count",
    "氢键频率/占有率": "Hydrogen Bond Frequency / Occupancy", "PCA 主成分分析": "PCA",
    "自由能形貌 FEL": "Free Energy Landscape FEL", "Buried SASA": "Buried SASA", "B-Factor": "B-Factor",
    "当前阶段说明": "Current Stage Description", "当前阶段命令预览": "Current Stage Command Preview", "阶段提示": "Stage Hint",
    "说明：项目路径、PDB 文件和 ligand 文件已固定在主界面顶部；下方各功能页统一使用这里的输入。": "Note: Project path, PDB file and ligand file are pinned at the top of the main window; the pages below use these inputs.",
    "导入 Docking 复合物": "Import Docking Complex", "读取 docking 后复合物 PDB，并准备工作目录": "Load docking complex PDB and prepare project directory",
    "识别并确认 Ligand": "Identify and Confirm Ligand", "扫描 HETATM，确认真正的小分子配体": "Scan HETATM entries and confirm the true small-molecule ligand",
    "蛋白清洗与标准化": "Protein Cleaning and Standardization", "自动分离蛋白、去氢、常见原子命名修正": "Separate protein automatically, remove hydrogens and normalize common atom names",
    "配体参数化与电荷判定": "Ligand Parameterization and Charge Assignment", "使用 AmberTools / GAFF2 完成小分子参数化": "Use AmberTools / GAFF2 for small-molecule parameterization",
    "复合物组装": "Complex Assembly", "生成 ligand.itp、合并 complex.gro 和 topol.top": "Generate ligand.itp and assemble complex.gro and topol.top",
    "建盒、加水、加离子": "Box, Solvate and Ionize", "建立模拟盒、加水并中和体系": "Create simulation box, solvate and neutralize the system",
    "能量最小化": "Energy Minimization", "恒温平衡": "Constant-Temperature Equilibration", "恒压平衡": "Constant-Pressure Equilibration",
    "正式分子动力学模拟": "Production Molecular Dynamics", "自动分析": "Auto Analysis", "为后续 RMSD/RMSF/能量分析准备结果": "Prepare outputs for RMSD/RMSF/energy analysis",
    "项目目录：": "Project Directory: ", "复合物 PDB：": "Complex PDB: ", "当前确认 ligand：": "Confirmed Ligand: ",
    "辅助 ligand 文件：": "Auxiliary Ligand File: ", "未提供；新建配体参数前需要补充明确的化学结构文件": "Not provided; the program will try to parameterize using the extracted ligand_only.pdb",
    "严格模式：开启（检测到标准残基缺失重原子将阻止继续）": "Strict Mode: ON (missing heavy atoms in standard residues will block continuation)",
    "计划输出文件：": "Planned Output Files:", "建议命令步骤：": "Suggested Command Steps:", "当前未生成任何步骤": "No steps generated yet",
    "已生成 Docking→MD 命令计划预览": "Docking→MD command plan preview generated", "已选择项目目录：": "Project directory selected: ",
    "已保存 MDP 文件：": "MDP file saved: ", "已读取 MDP 文件：": "MDP file loaded: ",
    "当前状态：": "Current Status: ", "执行失败": "Execution Failed", "更新日志": "Release Notes", "本版本已具备的功能：": "Features in this build:",
    "联系方式：": "Contact:", "捐赠二维码：": "Donation QR Code:", "二维码加载失败。": "Failed to load QR code.",
    "你也可以在“帮助 -> 查看更新日志”中再次打开这个窗口。": "You can reopen this dialog from Help -> View Release Notes.",
    "更新日志打开失败": "Failed to open release notes", "启动更新日志没有正常显示。": "The startup release-notes dialog could not be displayed normally.",
    "错误信息：": "Error Message:", "高级扩展状态": "Advanced Extension Status", "高级分析扩展检测结果：": "Advanced analysis extension detection results:",
    "扩展目录：": "Extension Directory: ", "已检测到": "Detected", "未检测到": "Not Detected", "扩展根目录：": "Extension Root: ",
    "无": "None", "扩展助手：": "Extension Helper: ", "已加载": "Loaded", "未加载": "Not Loaded", "功能就绪：": "Capabilities Ready: ",
    "可用": "Available", "缺失": "Missing", "关于": "About",
    "这是一套面向本地 GROMACS 工作流的桌面图形界面，支持：": "This is a desktop GUI for local GROMACS workflows, supporting:",
    "1. 从 PDB 开始一路运行到正式 MD": "1. Run from PDB all the way to production MD",
    "2. 自动检测 GROMACS、GPU 与高级扩展状态": "2. Automatically detect GROMACS, GPU and advanced-extension status",
    "3. 常用分析结果的绘图与图片导出": "3. Plot and export common analysis results",
    "4. 外部高级分析模板生成（主包 / 扩展包联动）": "4. Generate external advanced-analysis templates (main package / extension linkage)",
    "邮箱：": "Email: ",
    "当前没有运行任务": "No Running Task", "当前没有运行 Docking→MD 任务": "No Docking→MD task is running",
    "向导不可用": "Wizard Unavailable", "未加载 docking 工作流模块，无法打开向导。": "The docking workflow module is not loaded, so the wizard cannot be opened.",
    "生成失败": "Generation Failed", "无法生成 Docking→MD 命令计划：": "Failed to generate Docking→MD command plan: ",
    "扫描失败": "Scan Failed", "无法扫描复合物 PDB：": "Failed to scan complex PDB: "
}


UI_TRANSLATIONS_EN.update({
    "自动分离蛋白、去氢、常见原子命名修复，严格检查标准残基完整性，并在通过后执行 pdb2gmx": "Automatically separate protein, remove hydrogens, normalize common atom names, strictly validate standard-residue completeness, and run pdb2gmx after validation passes",
    "这是当前软件的默认主流程。你只需要导入 docking 后": "This is the default main workflow of the software. You only need to import the post-docking ",
    "确认真实 ligand，软件就会自动完成蛋白清洗、": "confirm the real ligand; the software will automatically complete protein cleaning, ",
    "以及后续 MD 前处理与计算。": "and the subsequent MD pre-processing and calculations.",
    "旧的 pdb2gmx / editconf / solvate / genion 分步模式已收到“Advanced Mode”标签页。": "The old stepwise pdb2gmx / editconf / solvate / genion workflow has been moved to the Advanced Mode tabs.",
    "当前Project Path、Complex PDB和Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Please use the pinned Global Project Inputs area at the top for the current Project Path, Complex PDB and Auxiliary Ligand File.",
    "蛋白-配体": "Protein-Ligand",
    "蛋白-蛋白": "Protein-Protein",
    "蛋白-肽": "Protein-Peptide",
    "小分子-小分子": "Small Molecule-Small Molecule",
    "高级分析通常需要你提前准备好包含 Complex / Receptor / Partner 等分组的 index.ndx。": "Advanced analysis usually requires a prepared index.ndx containing groups such as Complex / Receptor / Partner.",
    "energy Select项（自动输入）": "energy Select terms (auto input)",
    "相互作用能Select项（自动输入）": "Interaction-energy Select terms (auto input)",
    "•MMPBSA 结合能分析 / 残基贡献：": "• MMPBSA binding-energy analysis / per-residue contribution: ",
    "•表面电势分布：": "• Surface electrostatic distribution: ",
    "•表面势分布：": "• Surface electrostatic distribution: ",
    "•结构相互作用图 / 2D 相互作用图：": "• Structure interaction diagram / 2D interaction diagram: ",
    "•表面图、骨架图、轨迹Snapshot图：建议结合 PyMOL / ChimeraX 使用": "• Surface, cartoon and trajectory snapshot figures: recommended to use together with PyMOL / ChimeraX",
    "已解锁：": "Unlocked: ",
    "与真实执行按钮": "and real execution buttons",
    "电势√": "Electrostatics=√",
    "相互作用图√": "Interaction diagram=√",
    "MMPBSA=√": "MMPBSA=√",
    "PyMOL=√": "PyMOL=√",
    "MMPBSA=×": "MMPBSA=×",
    "电势=√": "Electrostatics=√",
    "电势=×": "Electrostatics=×",
    "相互作用图=√": "Interaction diagram=√",
    "相互作用图=×": "Interaction diagram=×",
    "PyMOL=×": "PyMOL=×",
    "默认使用：项目目录/": "Default: project_dir/",
    "默认使用：": "Default: ",
    "项目目录/": "project_dir/",
    "蛋白表示": "Protein Representation",
    "配体表示": "Ligand Representation",
    "口袋邻近残基": "Pocket-Neighbour Residues",
    "近似氢键（重原子启发式）": "Approximate H-bonds (heavy-atom heuristic)",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "双视角差异总结": "Dual-View Difference Summary",
    "双视角差异比较结果将在这里显示": "Dual-view difference-comparison results will be shown here",
    "截图 / 导出": "Snapshot / Export",
    "PNG 截图": "PNG Snapshot",
    "导出 mp4 / gif": "Export mp4 / gif",
    "格式": "Format",
    "帧步长": "Frame Step",
    "当前帧口袋邻近残基将在这里显示": "Pocket-neighbour residues for the current frame will be shown here",
    "完成": "Completed",
    "已初始化目录结构：": "Project directory structure initialized:\n",
    "缺少项目路径": "Missing Project Path",
    "请先设置项目路径。": "Please set the project path first.",
    "路径不存在": "Path Does Not Exist",
    "项目路径不存在：": "Project path does not exist:\n",
    "已初始化项目目录结构：": "Project directory structure initialized: ",
    "已应用分析预设：": "Applied analysis preset: ",
    "预设变更：": "Preset changes: ",
    "→取消": "→disabled",
    "→勾选": "→enabled",
    "一勾选": "enabled",
    "主视角结构": "Primary Structure",
    "主视角轨迹": "Primary Trajectory",
    "加载主视角": "Load Primary View",
    "对比视角结构": "Secondary Structure",
    "对比视角轨迹": "Secondary Trajectory",
    "加载对比视角": "Load Secondary View",
    "结构...": "Structure...",
    "轨迹...": "Trajectory...",
    "显示口袋邻域（5 Å）": "Show Pocket Neighbourhood (5 Å)",
    "显示蛋白": "Show Protein",
    "显示配体": "Show Ligand",
    "显示溶剂": "Show Solvent",
    "显示离子": "Show Ions",
    "聚焦配体/口袋": "Focus Ligand/Pocket",
    "应用表示方式": "Apply Representation",
    "立即同步相机": "Sync Camera Now",
    "上一帧": "Previous Frame",
    "播放": "Play",
    "下一帧": "Next Frame",
    "播放速度": "Playback Speed",
    "跳转到时间(ns)": "Jump to Time (ns)",
})


SYSTEM_LABELS_EN: Dict[str, str] = {
    "gmx_path": "GROMACS Path", "gmx_version": "GROMACS Version", "gpu_backend": "GPU Backend",
    "gpu_name": "GPU Device", "extensions": "Advanced Extension Pack", "extension_tools": "Extension Tools"
}


def load_install_language(default: str = "zh_CN") -> str:
    cfg_path = os.environ.get("CZY_GROMACS_INSTALL_CONFIG", "").strip()
    if not cfg_path:
        return default
    try:
        data = json.loads(Path(cfg_path).read_text(encoding="utf-8"))
    except Exception:
        return default
    value = str(data.get("language", default) or default).strip()
    return INSTALL_LANGUAGE_MAP.get(value, default)



UI_TRANSLATIONS_EN.update({
    "新建配体参数所需 SDF/MOL/标准 MOL2（须明确化学形式）": "Optional: ligand sdf/mol2. If not provided, the extracted ligand_only.pdb will be used for parameterization when possible.",
    "说明：项目路径、PDB 文件和 ligand 文件已固定在主界面顶部；下方各功能页统一使用这里的输入。": "Note: Project path, PDB file and ligand file are pinned at the top of the main window; all function tabs below will use these shared inputs.",
    "这是当前软件的默认主流程。你只需要导入 docking 后复合物 PDB，确认真实 ligand，软件会自动完成蛋白清洗、配体参数化、复合物组装，以及后续 MD 前处理与计算。旧的 pdb2gmx / editconf / solvate / genion 分步模式已收到“Advanced Mode”标签页。": "This is the default main workflow of the software. You only need to import the post-docking complex PDB and confirm the real ligand; the program will automatically complete protein cleaning, ligand parameterization, complex assembly, and the subsequent MD pre-processing and calculations. The old stepwise pdb2gmx / editconf / solvate / genion workflow has been moved to the Advanced Mode tabs.",
    "当前阶段说明": "Current Stage Description",
    "当前阶段命令预览": "Current Stage Command Preview",
    "阶段提示": "Stage Hint",
    "当前状态：": "Current Status: ",
    "导入并验证复合物 PDB 路径，准备当前项目目录。": "Import and validate the complex PDB path, then prepare the current project directory.",
    "候选 HETATM 实体扫描结果（必须只确认一个真正的 ligand）": "Candidate HETATM Entity Scan Results (you must confirm exactly one true ligand)",
    "选择": "Select",
    "类型": "Type",
    "残基名": "Residue Name",
    "残基号": "Residue ID",
    "链": "Chain",
    "原子数": "Atom Count",
    "备注": "Notes",
    "使用当前项目": "Use Current Project",
    "准备播放专用轨迹": "Prepare Playback Trajectory",
    "NGL 资源：已找到本地离线文件": "NGL Asset: local offline file detected",
    "NGL 资源：未找到本地离线文件": "NGL Asset: local offline file not found",
    "刷新 NGL 资源状态": "Refresh NGL Asset Status",
    "生成 NGL 下载脚本": "Generate NGL Download Script",
    "双视角同步播放 / 适合 apo-holo 或双轨迹比较": "Dual-view synchronized playback / suitable for apo-holo or dual-trajectory comparison",
    "同步相机（主视角 → 对比视角）": "Synchronize Camera (Primary → Secondary)",
    "显示与播放": "Display and Playback",
    "当前帧结构信息": "Current Frame Structure Information",
    "分析当前帧：距离 / 邻近残基 / 氢键": "Analyze Current Frame: Distance / Nearby Residues / H-bonds",
    "比较当前双视角：差异口袋 / 氢键": "Compare Current Dual Views: Pocket Difference / H-bonds",
    "口袋邻近残基将在这里显示": "Pocket-neighbour residues will be shown here",
    "当前帧距离：未分析": "Current Frame Distance: not analyzed",
    "支持从 PDB 开始逐步完成 pdb2gmx、editconf、solvate、genion、EM、NVT、NPT 和正式 MD。": "Supports the full stepwise workflow from PDB through pdb2gmx, editconf, solvate, genion, EM, NVT, NPT, and production MD.",
    "启动时自动检测 GROMACS 路径、版本、GPU 后端和 NVIDIA 显卡信息。": "Automatically detects the GROMACS path, version, GPU backend, and NVIDIA GPU information at startup.",
    "新增高级分析中心：复合物/受体/伙伴 RMSD、Rg、RMSF、距离、SASA、Buried SASA、轨迹快照、氢键数量与占有率、PCA、FEL、B-factor。": "Adds an advanced analysis center for complex/receptor/partner RMSD, Rg, RMSF, distance, SASA, Buried SASA, trajectory snapshots, hydrogen-bond count and occupancy, PCA, FEL, and B-factor.",
    "支持蛋白-小分子、蛋白-蛋白、蛋白-肽、小分子-小分子四种分析预设，并支持自定义 index.ndx 分组。": "Supports four analysis presets: protein-small molecule, protein-protein, protein-peptide, and small molecule-small molecule, with optional custom index.ndx grouping.",
    "支持把当前分析图导出为 PNG、JPG、SVG 或 PDF，并可直接打开已有 .xvg 结果文件。": "Supports exporting the current analysis figure as PNG, JPG, SVG, or PDF, and opening existing .xvg result files directly.",
    "新增外部高级分析模板生成：gmx_MMPBSA、APBS/PDB2PQR、PyMOL/PLIP 脚本模板。": "Adds external advanced-analysis template generation for gmx_MMPBSA, APBS/PDB2PQR, and PyMOL/PLIP scripts.",
    "支持保存和读取项目配置，方便重复使用同一个项目流程。": "Supports saving and loading project configurations for convenient reuse of the same workflow.",
    "新增主包 / 扩展包联动检测：可识别本地高级分析扩展是否已安装。": "Adds linked detection between the main package and extension package to identify whether the local advanced-analysis extension is installed.",
    "帮助菜单新增扩展状态说明，外部高级分析模板会显示当前扩展工具就绪情况。": "Adds extension-status information to the Help menu, and external advanced-analysis templates now show whether required extension tools are ready.",
    "新增 Docking PDB → MD 向导入口、候选配体扫描表和命令计划预览。": "Adds a Docking PDB → MD wizard entry, a candidate ligand scan table, and a command-plan preview.",
    "本版本已具备的功能：": "Features in this build:",
    "联系方式：": "Contact:",
    "捐赠二维码：": "Donation QR Code:",
    "当前为测试版": "current test build"
})


UI_TRANSLATIONS_EN.update({
    "Docking 工作流模块：已加载，可用": "Docking workflow module: loaded and ready",
    "Docking 工作流模块：未加载": "Docking workflow module: not loaded",
    "Docking PDB → MD 主Workflow": "Docking PDB → MD Main Workflow",
    "Docking→MD 主Workflow": "Docking→MD Main Workflow",
    "提示：这里修改的是 Docking→MD 主Workflow的默认条件。点击“Run Docking→MD”前会自动使用这些参数，并可重写当前项目的 EM/NVT/NPT/MD 配置。":
        "Note: These are the default parameters for the Docking→MD main workflow. They will be applied automatically before you click Run Docking→MD, and can also rewrite the EM/NVT/NPT/MD settings of the current project.",
    "提示：当前Project Path、复合物 PDB和Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。":
        "Note: Please use the pinned Global Project Inputs area at the top for the current Project Path, complex PDB and Auxiliary Ligand File.",
    "导出扫描报告 JSON": "Export Scan Report JSON",
    "打开 Docking PDB → MD Wizard": "Open Docking PDB → MD Wizard",
    "主视角结构": "Primary Structure",
    "主视角轨迹": "Primary Trajectory",
    "对比视角结构": "Secondary Structure",
    "对比视角轨迹": "Secondary Trajectory",
    "加载主视角": "Load Primary View",
    "加载对比视角": "Load Secondary View",
    "结构...": "Structure...",
    "轨迹...": "Trajectory...",
    "配体Residue Name（可空）": "Ligand Residue Name (optional)",
    "配体残基名（可空）": "Ligand Residue Name (optional)",
    "显示口袋邻域（5 Å）": "Show Pocket Neighbourhood (5 Å)",
    "显示蛋白": "Show Protein",
    "显示配体": "Show Ligand",
    "显示溶剂": "Show Solvent",
    "显示离子": "Show Ions",
    "聚焦配体/口袋": "Focus Ligand/Pocket",
    "应用表示方式": "Apply Representation",
    "立即同步相机": "Sync Camera Now",
    "上一帧": "Previous Frame",
    "播放": "Play",
    "下一帧": "Next Frame",
    "播放速度": "Playback Speed",
    "跳转到时间(ns)": "Jump to Time (ns)",
    "分析预设与索引": "Analysis Presets and Index",
    "提示：蛋白-配体、蛋白-蛋白、蛋白-肽的高级分析通常需要你提前准备好包含 Complex / Receptor / Partner 等分组的 index.ndx 分组。":
        "Note: Advanced analysis for protein-ligand, protein-protein and protein-peptide systems usually requires an index.ndx file that already contains groups such as Complex / Receptor / Partner.",
    "energy Select项（自动输入）": "energy Select Terms (auto input)",
    "相互作用能Select项（自动输入）": "Interaction Energy Select Terms (auto input)",
    "提示：当横轴是 Time(ps/ns) 时，左键点击曲线会把轨迹跳到对应时间点。":
        "Note: When the x-axis is Time (ps/ns), left-clicking the curve will jump the trajectory to the corresponding time point.",
    "Project Path与输入File": "Project Path and Input Files",
    "Project Path、PDB File和Auxiliary Ligand File已固定在主界面顶部的“全局项目输入”区域。":
        "Project Path, PDB File and Auxiliary Ligand File are pinned in the Global Project Inputs area at the top of the main window.",
    "gmx 路径": "gmx Path",
    "基础设置": "Basic Settings",
    "Positive Ion名称": "Positive Ion Name",
    "Negative Ion名称": "Negative Ion Name",
    "各阶段 .mdp File名": "Per-Stage .mdp File Names",
    "离子阶段": "Ion Stage",
    "当前编辑阶段": "Current Editing Stage",
    "读取项目中的该 MDP": "Load This MDP from Project",
    "保存当前文本到该 MDP": "Save Current Text to This MDP",
    "参数化生成当前阶段 MDP": "Generate Current Stage MDP from Parameters",
    "生成Missing/全部阶段 MDP": "Generate Missing/All Stage MDPs",
    "MDP 编辑器": "MDP Editor",
    "当前阶段说明": "Current Stage Description",
    "当前阶段命令预览": "Current Stage Command Preview",
    "阶段提示": "Stage Hint",
    "当前编辑阶段": "Current Editing Stage",
    "当前没有运行任务。": "No task is currently running.",
    "[INFO] 已应用分析预设：": "[INFO] Applied analysis preset: ",
    "[INFO] 预设变更：": "[INFO] Preset changes: ",
    "蛋白-小分子": "Protein-Ligand",
    "蛋白-蛋白": "Protein-Protein",
    "蛋白-肽": "Protein-Peptide",
    "小分子-小分子": "Small-molecule / Small-molecule",
    "一勾选": "enabled",
    "一勾选；": "enabled; ",
    "一勾选，": "enabled, ",
    "一勾选 ": "enabled ",
    "复合物": "Complex",
    "受体": "Receptor",
    "配体": "Ligand",
    "伙伴": "Partner",
    "快照": "Snapshot",
    "氢键频率/占有率": "Hydrogen Bond Frequency / Occupancy",
    "当横轴是 Time(ps/ns) 时，左键点击曲线会把轨迹跳到对应时间点。":
        "When the x-axis is Time (ps/ns), left-clicking the curve will move the trajectory to the corresponding time point.",
    "自动分离蛋白、去氢、常见原子命名修正": "Automatically separate protein, remove hydrogens and normalize common atom names",
    "使用 AmberTools / GAFF2 完成小分子参数化": "Use AmberTools / GAFF2 to parameterize the small molecule",
    "生成 ligand.itp、合并 complex.gro 和 topol.top": "Generate ligand.itp and merge complex.gro with topol.top",
    "建立模拟盒、加水并中和体系": "Create the simulation box, solvate and neutralize the system",
    "项目路径、PDB 文件和 ligand 文件已固定在主界面顶部；下方各功能页统一使用这里的输入。":
        "Project path, PDB file and ligand file are pinned at the top of the main window; all tabs below use these shared inputs.",
    "可选：": "Optional: ",
    "未提供时会尝试使用提取出的": "If not provided, the program will try to use the extracted ",
    "参数化": "for parameterization",
    "候选 HETATM 实体扫描结果（必须只确认一个真正的 ligand）": "Candidate HETATM Entity Scan Results (you must confirm exactly one true ligand)",
    "说明：": "Note: ",
    "提示：": "Note: ",
})

UI_TRANSLATIONS_EN.update({
    "当前为测试版": "current test build",
    "支持从 PDB 开始逐步完成 pdb2gmx、editconf、solvate、genion、EM、NVT、NPT 和正式 MD。": "Support the full stepwise workflow from PDB through pdb2gmx, editconf, solvate, genion, EM, NVT, NPT and production MD.",
    "自动检测 GROMACS 路径、版本、GPU 后端和 NVIDIA 显卡信息。": "Automatically detect the GROMACS path, version, GPU backend and NVIDIA GPU information.",
    "新增高级分析中心：复合物/受体/伙伴 RMSD、Rg、RMSF、距离、SASA、Buried SASA、轨迹快照、氢键数量与占有率、PCA、FEL、B-factor。": "Add an advanced analysis center for complex / receptor / partner RMSD, Rg, RMSF, distance, SASA, Buried SASA, trajectory snapshots, H-bond count / occupancy, PCA, FEL and B-factor.",
    "支持蛋白-小分子、蛋白-蛋白、蛋白-肽、小分子-小分子四种分析预设，并支持自定义 index.ndx 分组。": "Support four analysis presets: protein-ligand, protein-protein, protein-peptide and small-molecule / small-molecule, with custom index.ndx groups.",
    "支持把当前分析图导出为 PNG、JPG、SVG 或 PDF，并可直接打开已有 .xvg 结果文件。": "Support exporting the current analysis figure as PNG, JPG, SVG or PDF, and directly opening existing .xvg result files.",
    "新增外部高级分析模板生成：gmx_MMPBSA、APBS/PDB2PQR、PyMOL/PLIP 脚本模板。": "Add external advanced-analysis template generation for gmx_MMPBSA, APBS/PDB2PQR and PyMOL/PLIP script templates.",
    "支持保存和读取项目配置，方便重复使用同一个项目流程。": "Support saving and loading project configuration for convenient reuse of the same workflow.",
    "新增主包 / 扩展包联动检测：可识别本地高级分析扩展是否已安装。": "Add linked detection between the main package and extension package, so the program can detect whether the local advanced-analysis extension is installed.",
    "帮助菜单新增扩展状态说明，外部高级分析模板会显示当前扩展工具就绪情况。": "Add extension-status notes in the Help menu, and show current extension-tool readiness in the external advanced-analysis templates.",
    "新增 Docking PDB → MD 向导入口、候选配体扫描表和命令计划预览。": "Add a Docking PDB → MD wizard entry, a candidate-ligand scan table and a command-plan preview."
})


UI_TRANSLATIONS_EN.update({
    "自动分离蛋白、去氢、常见原子命名修复，严格检查标准残基完整性，并在通过后执行 pdb2gmx": "Automatically separate the protein, remove hydrogens, normalize common atom names, strictly validate standard-residue completeness, and run pdb2gmx only after the checks pass.",
    "这是当前软件的默认主流程。你只需要导入 docking 后复合物 PDB，确认真实 ligand，软件就会自动完成蛋白清洗、配体参数化、复合物组装，以及后续 MD 前处理与计算。\n旧的 pdb2gmx / editconf / solvate / genion 分步模式已收纳到“进阶模式”标签页。": "This is the default main workflow of the software. You only need to import the post-docking complex PDB and confirm the real ligand; the program will then automatically complete protein cleaning, ligand parameterization, complex assembly, and the subsequent MD pre-processing and calculations.\nThe old stepwise pdb2gmx / editconf / solvate / genion workflow has been moved into the Advanced Mode tabs.",
    "旧的 pdb2gmx / editconf / solvate / genion 分步模式已收纳到“进阶模式”标签页。": "The old stepwise pdb2gmx / editconf / solvate / genion workflow has been moved into the Advanced Mode tabs.",
    "Docking 工作流模块：已加载，可用": "Docking workflow module: loaded and ready",
    "Docking 工作流模块：未加载": "Docking workflow module: not loaded",
    "工作流参数面板": "Workflow Parameter Panel",
    "主操作": "Main Actions",
    "提示：当前Project Path、复合物 PDB和Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Note: Please use the pinned Global Project Inputs area at the top for the current Project Path, complex PDB and Auxiliary Ligand File.",
    "新建配体参数所需 SDF/MOL/标准 MOL2（须明确化学形式）": "Optional: ligand sdf/mol2. If not provided, the extracted ligand_only.pdb will be used for parameterization when possible.",
    "自动分离蛋白、去氢、常见原子命名修复": "Automatically separate protein, remove hydrogens and normalize common atom names",
    "轨迹来源与对比": "Trajectory Source and Comparison",
    "蛋白表示": "Protein Representation",
    "配体表示": "Ligand Representation",
    "口袋邻近残基": "Pocket-Neighbour Residues",
    "近似氢键（重原子启发式）": "Approximate H-Bonds (heavy-atom heuristic)",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "双视角差异总结": "Dual-View Difference Summary",
    "双视角差异比较结果将在这里显示": "Dual-view difference comparison results will be shown here",
    "截图 / 导出": "Screenshot / Export",
    "PNG 截图": "Save PNG Screenshot",
    "导出 mp4 / gif": "Export mp4 / gif",
    "格式": "Format",
    "帧步长": "Frame Step",
    "保存 PNG 截图": "Save PNG Screenshot",
    "导出当前图片": "Export Current Figure",
    "清空日志": "Clear Log",
    "打开项目目录": "Open Project Directory",
    "当前帧距离：蛋白-配体 COM = ": "Current Frame Distance: Protein-Ligand COM = ",
    "近似氢键数 = ": "Approx. H-bond count = ",
    "主视角近似氢键：": "Primary-view approximate H-bonds: ",
    "对比视角近似氢键：": "Secondary-view approximate H-bonds: ",
    "共享近似氢键：": "Shared approximate H-bonds: ",
    "主视角独有近似氢键：": "Primary-view unique approximate H-bonds: ",
    "对比视角独有近似氢键：": "Secondary-view unique approximate H-bonds: ",
    "Project Path与输入文件": "Project Path and Input Files",
    "项目路径与输入文件": "Project Path and Input Files",
    "Project Path、PDB File和Auxiliary Ligand File已固定在主界面顶部的“全局项目输入”区域。": "Project Path, PDB File and Auxiliary Ligand File are pinned in the Global Project Inputs area at the top of the main window.",
    "正离子名称": "Positive Ion Name",
    "负离子名称": "Negative Ion Name",
    "各阶段 .mdp 文件名": "Per-Stage .mdp File Names",
    "生成缺失/全部阶段 MDP": "Generate Missing/All Stage MDPs",
    "分析预设与索引": "Analysis Presets and Index",
    "提示：蛋白-配体、蛋白-蛋白、蛋白-肽的高级分析通常需要你提前准备好包含 Complex / Receptor / Partner 等分组的 index.ndx。": "Note: Advanced analysis for protein-ligand, protein-protein and protein-peptide systems usually requires an index.ndx file that already contains groups such as Complex / Receptor / Partner.",
    "提示：蛋白-配体、蛋白-蛋白、蛋白-肽的高级分析通常需要你提前准备好包含 Complex / Receptor / Partner 等分组的 index.ndx 分组。": "Note: Advanced analysis for protein-ligand, protein-protein and protein-peptide systems usually requires an index.ndx file that already contains groups such as Complex / Receptor / Partner.",
    "蛋白-配体、蛋白-蛋白、蛋白-肽的高级分析通常需要你提前准备好包含 Complex / Receptor / Partner 等分组的 index.ndx。": "Advanced analysis for protein-ligand, protein-protein and protein-peptide systems usually requires an index.ndx file that already contains groups such as Complex / Receptor / Partner.",
    "蛋白-小分子": "Protein-Ligand",
    "蛋白-蛋白": "Protein-Protein",
    "蛋白-肽": "Protein-Peptide",
    "小分子-小分子": "Small Molecule - Small Molecule",
    "energy Select项（自动输入）": "Energy Selection Terms (auto input)",
    "相互作用能Select项（自动输入）": "Interaction-Energy Selection Terms (auto input)",
    "以下功能需要额外工具支持，软件会为当前项目生成可直接修改的模板脚本：": "The following functions require extra external tools. The software will generate editable template scripts for the current project:",
    "•MMPBSA 结合能分析 / 残基贡献：": "• MMPBSA binding-energy analysis / per-residue contribution: ",
    "•表面电势分布：": "• Surface electrostatic potential: ",
    "•结构相互作用图 / 2D 相互作用图：": "• Structure interaction diagram / 2D interaction diagram: ",
    "•表面图、骨架图、轨迹Snapshot图：建议结合 PyMOL / ChimeraX 使用": "• Surface, cartoon and trajectory snapshot figures: recommended to use together with PyMOL / ChimeraX",
    "已解锁：External Advanced Analysis与其真实执行按钮": "Unlocked: External Advanced Analysis and its real execution buttons",
    "默认使用：项目目录/analysis/snapshot_0...": "Default: project_dir/analysis/snapshot_0...",
    "SelectSnapshotPDB": "Select Snapshot PDB",
    "检查 index 组": "Inspect index Groups",
    "打开 MMPBSA 分析": "Open MMPBSA Analyzer",
    "运行 MMPBSA": "Run MMPBSA",
    "运行 APBS 电势": "Run APBS Electrostatics",
    "运行 PLIP 相互作用": "Run PLIP Interaction",
    "运行 PyMOL 渲染": "Run PyMOL Render",
    "打开外部结果目录": "Open External Results Directory",
    "清空日志": "Clear Log",
    "打开项目目录": "Open Project Directory",
    "已应用分析预设：": "Applied analysis preset: ",
    "预设变更：": "Preset changes: ",
    "取消": "disabled",
    "勾选": "enabled",
    "一勾选": "enabled",
    "一勾选；": "enabled; ",
    "一勾选，": "enabled, ",
    "一勾选 ": "enabled ",
    "复合物": "Complex",
    "受体": "Receptor",
    "配体": "Ligand",
    "伙伴": "Partner",
    "快照": "Snapshot",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "Pocket-neighbour residues will be shown here": "Pocket-neighbour residues will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息总结将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here"
})

UI_TRANSLATIONS_EN.update({
    "这里修改的是 Docking→MD Main Workflow 的默认条件。点击“Run Docking→MD”前会自动使用这些参数，并重写当前项目的 EM/NVT/NPT/MD 配置。": "Note: These are the default conditions for the Docking→MD Main Workflow. Before clicking Run Docking→MD, the program will automatically use these parameters and rewrite the current project's EM/NVT/NPT/MD settings.",
    "提示：当前Project Path、Complex PDB和Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Note: Please use the pinned Global Project Inputs area at the top for the current Project Path, Complex PDB and Auxiliary Ligand File.",
    "提示：当前Project Path、复合物 PDB和Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Note: Please use the pinned Global Project Inputs area at the top for the current Project Path, complex PDB and Auxiliary Ligand File.",
    "蛋白-配体复合物组装": "Protein-Ligand Complex Assembly",
    "生成 ligand.itp、合并 complex.gro 和 topol.top": "Generate ligand.itp and merge complex.gro and topol.top",
    "表面电势分布：": "Surface electrostatic potential: ",
    "表面势分布：": "Surface electrostatic potential: ",
    "结构相互作用图 / 2D 相互作用图：": "Structure interaction diagram / 2D interaction diagram: ",
    "PyMOL / PLIP 等": "PyMOL / PLIP etc.",
    "表面图、骨架图、轨迹Snapshot图：建议结合 PyMOL / ChimeraX 使用": "Surface, cartoon and trajectory snapshot figures: recommended for use with PyMOL / ChimeraX",
    "已解锁：External Advanced Analysis与真实执行按钮": "Unlocked: External Advanced Analysis and real execution buttons",
    "默认使用：项目目录/analysis/snapshot_0...": "Default: project_dir/analysis/snapshot_0...",
    "默认使用： 项目目录/analysis/snapshot_0...": "Default: project_dir/analysis/snapshot_0...",
    "SelectSnapshotPDB": "Select Snapshot PDB",
    "蛋白-Ligand": "Protein-Ligand",
    "蛋白表示": "Protein Representation",
    "Ligand表示": "Ligand Representation",
    "配体表示": "Ligand Representation",
    "口袋邻近残基": "Pocket-Neighbour Residues",
    "近似氢键（重原子启发式）": "Approximate H-Bonds (heavy-atom heuristic)",
    "双视角差异总结": "Dual-View Difference Summary",
    "当前帧近似氢键信息将在这里显示": "Approximate H-bond information for the current frame will be shown here",
    "双视角差异比较结果将在这里显示": "Dual-view difference comparison results will be shown here",
    "截图 / 导出": "Screenshot / Export",
    "PNG 截图": "Save PNG Screenshot",
    "导出 mp4 / gif": "Export mp4 / gif",
    "格式": "Format",
    "帧步长": "Frame Step",
    "[INFO] 已应用分析预设：蛋白-小分子": "[INFO] Applied analysis preset: Protein-Ligand",
    "[INFO] 已应用分析预设：蛋白-蛋白": "[INFO] Applied analysis preset: Protein-Protein",
    "[INFO] 已应用分析预设：蛋白-肽": "[INFO] Applied analysis preset: Protein-Peptide",
    "[INFO] 已应用分析预设：小分子-小分子": "[INFO] Applied analysis preset: Small Molecule - Small Molecule",
    "→取消": " -> disabled",
    "→勾选": " -> enabled",
    "，并重写当前项目的 EM/NVT/NPT/MD 配置。": ", and rewrite the current project's EM/NVT/NPT/MD settings.",
})
UI_TRANSLATIONS_EN.update({
    "Docking 工作流模块：未加载。请把 czy_docking_pipeline_module.py 放到主程序同目录。": "Docking workflow module: not loaded. Please place czy_docking_pipeline_module.py in the same directory as the main program.",
    "已成功加载 docking 工作流模块，可使用扫描、命令计划和向导入口。": "The docking workflow module has been loaded successfully. Scanning, command-plan preview and the wizard are available.",
    "未检测到 czy_docking_pipeline_module.py，新的 Docking→MD 功能将保持只读。": "czy_docking_pipeline_module.py was not detected. The new Docking→MD features will remain read-only.",
    "结合能分析": "binding-energy analysis",
    "残基贡献": "per-residue contribution",
    "表面电势分布": "Surface electrostatic potential",
    "结构相互作用图 / 2D 相互作用图": "Structure interaction diagram / 2D interaction diagram",
    "表面图、骨架图、轨迹快照图": "Surface, cartoon and trajectory snapshot figures",
    "这里修改的是 Docking→MD 主工作流的默认条件。点击“运行 Docking→MD”前会自动使用这些参数，并可重写当前项目的 EM/NVT/NPT/MD 配置。": "These are the default parameters for the Docking→MD main workflow. They will be applied automatically before you click Run Docking→MD, and can also rewrite the EM/NVT/NPT/MD settings of the current project.",
    "当前Project Path、复合物 PDB和Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Please use the pinned Global Project Inputs area at the top for the current Project Path, complex PDB and Auxiliary Ligand File.",
    "当前Project Path、Complex PDB和Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Please use the pinned Global Project Inputs area at the top for the current Project Path, Complex PDB and Auxiliary Ligand File.",
    "已解锁：外部高级分析模板与真实执行按钮": "Unlocked: External Advanced Analysis and real execution buttons",
    "当前已自动禁用：外部高级分析模板与真实执行按钮（原因：扩展助手缺失）": "Currently auto-disabled: External Advanced Analysis and real execution buttons (reason: extension helper missing)",
    "当前已自动禁用：外部高级分析模板与真实执行按钮": "Currently auto-disabled: External Advanced Analysis and real execution buttons",
    "当前就绪工具：": "Tools ready: ",
    "默认使用：项目目录/analysis/snapshot_0ns.pdb": "Default: project_dir/analysis/snapshot_0ns.pdb",
    "默认使用：项目目录/analysis/": "Default: project_dir/analysis/",
})


UI_TRANSLATIONS_EN.update({
    "已应用体系预设": "Preset Applied",
    "已确认 ligand": "Ligand Confirmed",
    "已应用 ": "Applied ",
    " 推荐分析方案。": " recommended analysis preset.",
    "当前勾选状态已与该预设一致。": "The current selections already match this preset.",
    "当前勾选状态已与该预设一致，无需调整。": "The current selections already match this preset. No changes were needed.",
    "……其余 ": "... the remaining ",
    " 项已同步调整": " items were also synchronized",
    "当前选中的配体为：": "The currently selected ligand is:",
    "后续 Docking→MD 规划将以它为准。": "Subsequent Docking→MD planning will use this ligand as the reference.",
    "当前Project Path、Complex PDB 和 Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Please use the pinned Global Project Inputs area at the top for the current Project Path, Complex PDB and Auxiliary Ligand File.",
    "提示：当前Project Path、Complex PDB 和 Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Note: Please use the pinned Global Project Inputs area at the top for the current Project Path, Complex PDB and Auxiliary Ligand File.",
    "Note:当前Project Path、Complex PDB 和 Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Note: Please use the pinned Global Project Inputs area at the top for the current Project Path, Complex PDB and Auxiliary Ligand File.",
    "Note: 当前Project Path、Complex PDB 和 Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Note: Please use the pinned Global Project Inputs area at the top for the current Project Path, Complex PDB and Auxiliary Ligand File.",
    "• Surface, cartoon and trajectory snapshot figures：建议结合 PyMOL / ChimeraX 使用": "• Surface, cartoon and trajectory snapshot figures: recommended for use with PyMOL / ChimeraX",
    "Surface, cartoon and trajectory snapshot figures：建议结合 PyMOL / ChimeraX 使用": "Surface, cartoon and trajectory snapshot figures: recommended for use with PyMOL / ChimeraX",
})



UI_TRANSLATIONS_EN.update({
    "1. 导入 Docking 复合物": "1. Import Docking Complex",
    "2. 识别并确认 Ligand": "2. Identify and Confirm Ligand",
    "3. 蛋白清洗与标准化": "3. Protein Cleaning and Standardization",
    "4. 配体参数化与电荷判定": "4. Ligand Parameterization and Charge Assignment",
    "5. 蛋白-配体复合物组装": "5. Protein-Ligand Complex Assembly",
    "6. 建盒、加水、加离子": "6. Box, Solvate and Ionize",
    "11. 自动分析": "11. Auto Analysis",
    "必须只确认 1 个真实 ligand。若检测到多个候选，会要求人工确认。": "You must confirm exactly one true ligand. If multiple candidates are detected, manual confirmation will be required.",
    "自动提取 protein_only.pdb，清洗命名、去掉输入氢，并执行 pdb2gmx。": "Automatically extract protein_only.pdb, clean naming, remove input hydrogens, and run pdb2gmx.",
    "优先使用用户提供的 sdf/mol2；未提供时尝试使用 ligand_only.pdb 走 AmberTools 参数化。": "Prefer the user-provided sdf/mol2 file; if none is provided, try parameterizing ligand_only.pdb through AmberTools.",
    "自动生成 ligand.itp、位置限制文件，并与蛋白合并为 complex.gro / topol.top。": "Automatically generate ligand.itp and position-restraint files, then merge them with the protein into complex.gro / topol.top.",
    "自动 editconf、solvate、修正 SOL 计数，并执行 genion 中和。": "Automatically run editconf and solvate, fix the SOL count, and neutralize the system with genion.",
    "生产模拟。当前默认是测试版 md.mdp。": "Production simulation. The current default is the test md.mdp.",
    "本版不会自动跑完整分析，但会把结果留给进阶模式分析页继续处理。": "This build does not run the full analysis automatically, but it leaves the results for further processing in the Advanced Mode analysis page.",
    "本版不会自动跑完整分析，但会把结果留给Advanced Mode分析页继续处理。": "This build does not run the full analysis automatically, but it leaves the results for further processing in the Advanced Mode analysis page.",
    "Note: 当前Project Path、Complex PDB和Auxiliary Ligand File请直接使用顶部固定的“全局项目输入”区域。": "Note: Please use the pinned Global Project Inputs area at the top for the current Project Path, Complex PDB and Auxiliary Ligand File.",
    "已生成完整体系 playback 文件和帧缓存。": "The full-system playback files and frame cache have been generated.",
    "帧数：": "Frame Count: ",
    "准备播放专用轨迹失败，请查看日志。": "Failed to prepare the playback trajectory. Please check the log.",
})

def translate_ui_text(text: str, lang: str) -> str:
    if lang != "en_US":
        return text
    return UI_TRANSLATIONS_EN.get(text, text)


def translate_ui_block(text: str, lang: str) -> str:
    if lang != "en_US" or not isinstance(text, str):
        return text
    result = text
    for zh, en in sorted(UI_TRANSLATIONS_EN.items(), key=lambda kv: len(kv[0]), reverse=True):
        result = result.replace(zh, en)
    return result


def translate_status_value(value: str, lang: str) -> str:
    if lang != "en_US":
        return value
    mapping = {
        "pending": "pending",
        "running": "running",
        "done": "done",
        "failed": "failed",
        "ready": "ready",
        "idle": "idle",
    }
    return mapping.get(value, value)


def apply_widget_language(root: QWidget, lang: str) -> None:
    if lang != "en_US":
        return
    candidates = [root] + list(root.findChildren(QObject))
    for obj in candidates:
        for getter, setter in (("text", "setText"), ("title", "setTitle"), ("placeholderText", "setPlaceholderText"), ("windowTitle", "setWindowTitle"), ("toolTip", "setToolTip")):
            if hasattr(obj, getter) and hasattr(obj, setter):
                try:
                    value = getattr(obj, getter)()
                    if isinstance(value, str) and value:
                        new_value = translate_ui_block(value, lang)
                        if new_value != value:
                            getattr(obj, setter)(new_value)
                except Exception:
                    pass
        if isinstance(obj, QAction):
            try:
                obj.setText(translate_ui_block(obj.text(), lang))
            except Exception:
                pass
        if isinstance(obj, QMenu):
            try:
                obj.setTitle(translate_ui_block(obj.title(), lang))
            except Exception:
                pass
        if isinstance(obj, QTabWidget):
            for i in range(obj.count()):
                try:
                    obj.setTabText(i, translate_ui_block(obj.tabText(i), lang))
                except Exception:
                    pass
        if isinstance(obj, QComboBox):
            for i in range(obj.count()):
                try:
                    obj.setItemText(i, translate_ui_block(obj.itemText(i), lang))
                except Exception:
                    pass
        if isinstance(obj, QListWidget):
            for i in range(obj.count()):
                try:
                    item = obj.item(i)
                    if item is not None:
                        item.setText(translate_ui_block(item.text(), lang))
                except Exception:
                    pass
        if isinstance(obj, QTableWidget):
            try:
                for i in range(obj.columnCount()):
                    item = obj.horizontalHeaderItem(i)
                    if item is not None:
                        item.setText(translate_ui_block(item.text(), lang))
                for i in range(obj.rowCount()):
                    item = obj.verticalHeaderItem(i)
                    if item is not None:
                        item.setText(translate_ui_block(item.text(), lang))
            except Exception:
                pass


@dataclass
class StageDefinition:
    key: str
    title: str
    description: str


@dataclass
class ProjectConfig:
    schema_version: int = 2
    extensions: dict = field(default_factory=dict)
    project_path: str = ""
    pdb_file: str = ""
    gmx_path: str = str(Path(__file__).resolve().parent / "runtime/gromacs/bin/gmx")
    forcefield: str = "amber99sb-ildn"
    water_model: str = "spce"
    box_type: str = "cubic"
    box_distance: str = "1.0"
    positive_ion: str = "NA"
    negative_ion: str = "CL"
    ion_group: str = "SOL"
    salt_concentration: str = "0.15"
    ions_mdp: str = "ions.mdp"
    em_mdp: str = "em.mdp"
    nvt_mdp: str = "nvt.mdp"
    npt_mdp: str = "npt.mdp"
    md_mdp: str = "md.mdp"
    analysis_energy_terms: str = "Potential\nTemperature\nPressure\n0"
    analysis_rmsd_fit_group: str = "Backbone"
    analysis_rmsd_out_group: str = "Backbone"
    analysis_rmsf_group: str = "Backbone"
    analysis_gyrate_group: str = "Protein"
    analysis_hbond_group_1: str = "Protein"
    analysis_hbond_group_2: str = "Protein"
    analysis_profile: str = "蛋白-小分子"
    analysis_index_file: str = ""
    analysis_complex_group: str = "Complex"
    analysis_receptor_group: str = "Protein"
    analysis_partner_group: str = "Ligand"
    analysis_snapshot_group: str = "System"
    analysis_snapshot_times_ns: str = "0,50,100"
    analysis_pca_group: str = "Backbone"
    analysis_bfactor_group: str = "Backbone"
    analysis_interaction_energy_terms: str = "LJ-(SR)\nCoulomb-(SR)\n0"
    docking_ligand_aux_file: str = ""
    workflow_ion_mode: str = "中和 + 指定盐浓度"
    workflow_em_steps: str = "5000"
    workflow_nvt_steps: str = "50000"
    workflow_npt_steps: str = "50000"
    workflow_md_steps: str = "250000"
    workflow_dt_ps: str = "0.002"
    workflow_temperature_k: str = "300"
    workflow_pressure_bar: str = "1.0"
    workflow_use_gpu: bool = True


DOCKING_STAGES: List[StageDefinition] = [
    StageDefinition("import_pdb", "1. 导入 Docking 复合物", "读取 docking 后复合物 PDB，并准备工作目录"),
    StageDefinition("identify_ligand", "2. 识别并确认 Ligand", "扫描 ATOM/HETATM 并分类，确认真正的小分子配体"),
    StageDefinition("clean_protein", "3. 蛋白清洗与标准化", "自动分离蛋白、去氢、常见原子命名修复，严格检查标准残基完整性，并在通过后执行 pdb2gmx"),
    StageDefinition("parameterize_ligand", "4. 配体参数化与电荷判定", "使用 AmberTools / GAFF2 完成小分子参数化"),
    StageDefinition("assemble_complex", "5. 蛋白-配体复合物组装", "生成 ligand.itp、合并 complex.gro 和 topol.top"),
    StageDefinition("solvate_ions", "6. 建盒、加水、加离子", "建立模拟盒、加水并中和体系"),
    StageDefinition("em", "7. EM", "能量最小化"),
    StageDefinition("nvt", "8. NVT", "恒温平衡"),
    StageDefinition("npt", "9. NPT", "恒压平衡"),
    StageDefinition("md", "10. Production MD", "正式分子动力学模拟"),
    StageDefinition("analysis", "11. 自动分析", "为后续 RMSD/RMSF/能量分析准备结果"),
]

EXPERT_STAGES: List[StageDefinition] = [
    StageDefinition("pdb2gmx", "1. pdb2gmx", "生成拓扑、处理后的结构和位置限制文件"),
    StageDefinition("editconf", "2. editconf", "建立模拟盒子"),
    StageDefinition("solvate", "3. solvate", "加水"),
    StageDefinition("genion", "4. grompp + genion", "预处理并加离子"),
    StageDefinition("em", "5. EM", "能量最小化"),
    StageDefinition("nvt", "6. NVT", "恒温平衡"),
    StageDefinition("npt", "7. NPT", "恒压平衡"),
    StageDefinition("md", "8. Production MD", "正式分子动力学模拟"),
    StageDefinition("analysis", "9. Analysis", "能量 / RMSD / RMSF / 回转半径 / 氢键分析"),
]

STAGES = DOCKING_STAGES
DOCKING_STAGE_KEYS = [stage.key for stage in DOCKING_STAGES]
PIPELINE_STAGE_KEYS = ["pdb2gmx", "editconf", "solvate", "genion", "em", "nvt", "npt", "md"]


MDP_STAGE_KEYS = ["genion", "em", "nvt", "npt", "md"]
MDP_STAGE_TITLES = {
    "genion": "离子阶段",
    "em": "EM",
    "nvt": "NVT",
    "npt": "NPT",
    "md": "MD",
}
MDP_FIELD_LABELS = {
    "integrator": "积分器",
    "nsteps": "步数 nsteps",
    "dt": "时间步长 dt (ps)",
    "emtol": "收敛阈值 emtol",
    "emstep": "最小化步长 emstep",
    "cutoff-scheme": "截断方案",
    "nstlist": "邻居表更新步数 nstlist",
    "coulombtype": "静电算法 coulombtype",
    "rcoulomb": "静电截断 rcoulomb (nm)",
    "vdwtype": "范德华算法 vdwtype",
    "rvdw": "范德华截断 rvdw (nm)",
    "constraints": "约束 constraints",
    "constraint-algorithm": "约束算法",
    "tcoupl": "温度耦合 tcoupl",
    "tc-grps": "温度耦合分组 tc-grps",
    "tau-t": "温度耦合时间常数 tau-t",
    "ref-t": "目标温度 ref-t (K)",
    "pcoupl": "压力耦合 pcoupl",
    "pcoupltype": "压力耦合类型",
    "tau-p": "压力耦合时间常数 tau-p",
    "ref-p": "目标压力 ref-p (bar)",
    "compressibility": "可压缩系数",
    "refcoord_scaling": "参考坐标缩放 refcoord_scaling",
    "continuation": "是否延续 continuation",
    "gen-vel": "是否重新生成速度 gen-vel",
    "gen-temp": "初始速度温度 gen-temp (K)",
    "gen-seed": "随机种子 gen-seed",
    "define": "define 宏",
    "nstxout-compressed": "压缩轨迹输出间隔",
    "nstenergy": "能量输出间隔",
    "nstlog": "日志输出间隔",
    "pbc": "周期边界 pbc",
}
MDP_TEMPLATE_FIELDS = {
    "genion": ["integrator", "nsteps", "emtol", "emstep", "cutoff-scheme", "nstlist", "coulombtype", "rcoulomb", "vdwtype", "rvdw", "pbc", "constraints"],
    "em": ["integrator", "nsteps", "emtol", "emstep", "cutoff-scheme", "nstlist", "coulombtype", "rcoulomb", "vdwtype", "rvdw", "pbc", "constraints"],
    "nvt": ["define", "integrator", "nsteps", "dt", "nstxout-compressed", "nstenergy", "nstlog", "cutoff-scheme", "nstlist", "coulombtype", "rcoulomb", "vdwtype", "rvdw", "tcoupl", "tc-grps", "tau-t", "ref-t", "pcoupl", "constraints", "constraint-algorithm", "pbc", "continuation", "gen-vel", "gen-temp", "gen-seed"],
    "npt": ["define", "integrator", "nsteps", "dt", "nstxout-compressed", "nstenergy", "nstlog", "cutoff-scheme", "nstlist", "coulombtype", "rcoulomb", "vdwtype", "rvdw", "tcoupl", "tc-grps", "tau-t", "ref-t", "pcoupl", "pcoupltype", "tau-p", "ref-p", "compressibility", "refcoord_scaling", "constraints", "constraint-algorithm", "pbc", "continuation", "gen-vel"],
    "md": ["integrator", "nsteps", "dt", "nstxout-compressed", "nstenergy", "nstlog", "cutoff-scheme", "nstlist", "coulombtype", "rcoulomb", "vdwtype", "rvdw", "tcoupl", "tc-grps", "tau-t", "ref-t", "pcoupl", "pcoupltype", "tau-p", "ref-p", "compressibility", "constraints", "constraint-algorithm", "pbc", "continuation", "gen-vel"],
}

from czy_workbench.safety import write_scientific_text


def shell_quote(value: str) -> str:
    return shlex.quote(value)


def pipe_text_command(stdin_text: str, command: str) -> str:
    escaped = stdin_text.replace("\\", "\\\\").replace("\n", "\\n")
    return f"printf %b {shell_quote(escaped)} | {command}"


def python_here_doc(code: str, expected_outputs=None) -> str:
    return python_script_command(code, expected_outputs=expected_outputs)


def python_script_command(code: str, python_cmd: str = "python3", script_name: Optional[str] = None, expected_outputs=None) -> str:
    if expected_outputs is not None:code="# CZY_EXPECTED_OUTPUTS: "+json.dumps(expected_outputs,ensure_ascii=False)+"\n"+code
    normalized = code.strip("\n") + "\n"
    if script_name is None:
        digest = hashlib.sha1(normalized.encode("utf-8")).hexdigest()[:12]
        script_name = f"._czy_inline_{digest}.py"
    script_q = shell_quote(script_name)
    return (
        f"cat > {script_q} <<'PYEOF'\n"
        f"{normalized}"
        f"PYEOF\n"
        f"{python_cmd} {script_q}\n"
        f"status=$?\n"
        f"rm -f {script_q}\n"
        f"exit $status"
    )


def parse_snapshot_times_ns(text: str) -> List[Tuple[str, float]]:
    results: List[Tuple[str, float]] = []
    for raw in text.split(","):
        raw = raw.strip()
        if not raw:
            continue
        try:
            value = float(raw)
        except ValueError:
            raise ValueError('快照时间必须为逗号分隔的非负 ns 数值')
        if not math.isfinite(value) or value < 0:
            raise ValueError('快照时间必须为有限的非负 ns 数值')
        label = str(int(value)) if float(value).is_integer() else str(value).replace(".", "p")
        results.append((label, value))
    if not results:
        raise ValueError('请填写至少一个快照时间（ns）')
    return results


def buried_sasa_command(complex_xvg: str, receptor_xvg: str, partner_xvg: str, out_xvg: str) -> str:
    code = f"""
from pathlib import Path

def read_xvg(path):
    data = []
    for line in Path(path).read_text(encoding='utf-8', errors='replace').splitlines():
        s = line.strip()
        if not s or s.startswith('#') or s.startswith('@'):
            continue
        parts = s.split()
        if len(parts) < 2:
            continue
        try:
            data.append((float(parts[0]), float(parts[1])))
        except ValueError:
            pass
    return data

c = read_xvg({complex_xvg!r})
r = read_xvg({receptor_xvg!r})
p = read_xvg({partner_xvg!r})
n = min(len(c), len(r), len(p))
lines = [
    '@    title "Buried SASA"',
    '@    xaxis  label "Time (ps)"',
    '@    yaxis  label "Buried SASA (nm^2)"',
]
for i in range(n):
    t = c[i][0]
    buried = r[i][1] + p[i][1] - c[i][1]
    lines.append(f"{{t:.6f}} {{buried:.6f}}")
Path({out_xvg!r}).write_text("\\n".join(lines) + "\\n", encoding='utf-8')
print("Wrote", {out_xvg!r})
"""
    return python_here_doc(code,[dict(path=out_xvg,format="xvg")])


def hbond_occupancy_from_xpm_command(xpm_path: str, out_xvg: str, out_txt: str) -> str:
    code = f"""
from pathlib import Path
import re

path = Path({xpm_path!r})
counts = []
for line in Path('analysis/hbond_num.xvg').read_text().splitlines():
    if line.strip() and not line.startswith(('#','@')):
        counts.append(float(line.split()[1]))
if not counts:
    raise SystemExit('No hydrogen-bond count frames; cannot validate occupancy')
if all(n == 0 for n in counts):
    Path({out_xvg!r}).write_text('@ title "Hydrogen bond occupancy: no bonds observed"' + chr(10) + '# No bond rows; all sampled frame counts are zero' + chr(10))
    Path({out_txt!r}).write_text('No hydrogen bonds observed in ' + str(len(counts)) + ' sampled frames.' + chr(10))
    print('No hydrogen bonds observed; saved empty occupancy table, not a calculation failure.')
    raise SystemExit(0)
if not path.exists():
    raise SystemExit(f"Missing XPM file: {{path}}")

lines = path.read_text(encoding='utf-8', errors='replace').splitlines()
quoted = [line.strip().rstrip(',') for line in lines if line.strip().startswith('"')]
if not quoted:
    raise SystemExit("No XPM payload found")

header = quoted[0].strip('"').split()
if len(header) < 4:
    raise SystemExit("Invalid XPM header")
nx, ny, ncolors, cpp = map(int, header[:4])
if nx != len(counts):
    raise SystemExit('Hydrogen-bond map/count frame mismatch; refusing stale or incompatible map')

color_map = {{}}
for i in range(1, 1 + ncolors):
    raw = quoted[i].strip('"')
    key = raw[:cpp]
    rest = raw[cpp:]
    m = re.search(r'c\\s+([^\\s]+)', rest)
    color = m.group(1) if m else rest.strip()
    color_map[key] = color.lower()

rows = [q.strip('"') for q in quoted[1 + ncolors:1 + ncolors + ny]]
present_tokens = set()
for key, color in color_map.items():
    if color not in ('#ffffff', 'white', 'none'):
        present_tokens.add(key)

occupancies = []
for idx, row in enumerate(rows, start=1):
    tokens = [row[j:j+cpp] for j in range(0, min(len(row), nx * cpp), cpp)]
    if not tokens:
        continue
    occ = sum(1 for token in tokens if token in present_tokens) / len(tokens)
    occupancies.append((idx, occ))

xvg_lines = [
    '@    title "Hydrogen bond occupancy"',
    '@    xaxis  label "Bond index"',
    '@    yaxis  label "Occupancy"',
]
for idx, occ in occupancies:
    xvg_lines.append(f"{{idx}} {{occ:.6f}}")
Path({out_xvg!r}).write_text("\\n".join(xvg_lines) + "\\n", encoding='utf-8')

txt_lines = [f"HBOND_{{idx}}\t{{occ:.6f}}" for idx, occ in occupancies]
Path({out_txt!r}).write_text("\\n".join(txt_lines) + "\\n", encoding='utf-8')
print("Wrote", {out_xvg!r}, "and", {out_txt!r})
"""
    return python_here_doc(code,[dict(path=out_xvg,format="occupancy"),dict(path=out_txt,format="file")])


def parse_xvg(file_path: Path) -> Tuple[List[float], List[float], str, str, str]:
    x: List[float] = []
    y: List[float] = []
    title = file_path.name
    xlabel = "X"
    ylabel = "Y"

    for line in file_path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith("@"):
            lower = line.lower()
            if "title" in lower:
                parts = line.split('"')
                if len(parts) >= 2:
                    title = parts[1]
            elif "xaxis" in lower and "label" in lower:
                parts = line.split('"')
                if len(parts) >= 2:
                    xlabel = parts[1]
            elif "yaxis" in lower and "label" in lower:
                parts = line.split('"')
                if len(parts) >= 2:
                    ylabel = parts[1]
            continue
        if line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        try:
            x.append(float(parts[0]))
            y.append(float(parts[1]))
        except ValueError:
            continue

    return x, y, title, xlabel, ylabel


class SequentialCommandRunner(QObject):
    started = Signal(str)
    output = Signal(str)
    finished = Signal(int)
    failed = Signal(str)
    queue_index_changed = Signal(int, int)

    def __init__(self, parent=None):
        super().__init__(parent)
        from czy_workbench.execution import ProjectLock
        self.process=None; self.queue=[]; self.working_directory=''; self.current_index=-1
        self.project_lock=ProjectLock(); self.cancelled=False; self.record=None; self.log=None
        self.generation=0; self.substeps=[]; self.subindex=0

    def reserve_project(self,directory):return self.project_lock.acquire(directory)
    def is_running(self):return self.record is not None or (self.process is not None and self.process.state()!=QProcess.NotRunning)
    def run_one(self,command,working_directory):self.run_many([command],working_directory)

    def run_many(self,commands,working_directory):
        from czy_workbench.execution import compile_legacy
        from czy_workbench import core
        if self.is_running():self.failed.emit('当前已有任务正在运行，请先等待完成。');return
        if not commands:self.failed.emit('没有可执行的命令。');return
        try:
            # Compile the entire queue before any side effect or process launch.
            plans=[compile_legacy(cmd) for cmd in commands]
            if not self.reserve_project(working_directory):raise ValueError('当前项目已有本地执行器持锁，请先等待任务结束。')
            first=plans[0][0]
            self.record=core.new_run(Path(working_directory)/'workbench_runs','legacy_workflow',first.program,first.arguments)
            self.record.update(working_directory=str(Path(working_directory).resolve()),
                steps=[asdict(step) for plan in plans for step in plan],completed_steps=[],status='prepared')
            from czy_workbench.safety import capture_project_inputs
            capture_project_inputs(self.record,working_directory)
            self.log=(Path(self.record['directory'])/'execution.log').open('a',encoding='utf-8')
            self.queue=list(commands);self.plans=plans;self.cancelled=False;self.generation+=1
            self.working_directory=str(working_directory);self.current_index=-1;self._run_next()
        except (ValueError,OSError) as exc:
            self.project_lock.release();self.failed.emit('命令准备失败：'+str(exc))
            if self.record:self._complete(-1,emit=False)

    def _run_next(self):
        self.current_index+=1
        if self.current_index>=len(self.queue):self._complete(0);return
        self.queue_index_changed.emit(self.current_index+1,len(self.queue))
        command=self.queue[self.current_index]
        self.started.emit(command if isinstance(command,str) else json.dumps(command,ensure_ascii=False))
        self.substeps=self.plans[self.current_index];self.subindex=0;self._start_spec()

    def _start_spec(self):
        from czy_workbench import core
        from PySide6.QtCore import QProcessEnvironment
        spec=self.substeps[self.subindex];self.current_execution_spec=asdict(spec)
        from czy_workbench.recovery import begin_step
        try:
            from czy_workbench.outputs import begin
            self.step_output_state=begin(self.current_execution_spec,spec.cwd or self.working_directory)
            begin_step(self.record,self.current_execution_spec,spec.cwd or self.working_directory)
        except (OSError,ValueError) as exc:
            self.record.setdefault('execution_errors',[]).append({'stage':'step_preflight','message':str(exc),'spec':self.current_execution_spec});self.output.emit(str(exc));self._complete(-1);return
        core.record_tool(self.record,spec.program)
        self.record.update(status='running',queue_index=self.current_index,substep=self.subindex)
        core.atomic_json(Path(self.record['directory'])/'run.json',self.record)
        process=QProcess(self);self.process=process
        process.setWorkingDirectory(spec.cwd or self.working_directory)
        env=core.environment(spec.program,self.record['threads']);env.update(spec.environment)
        qenv=QProcessEnvironment()
        for key,value in env.items():qenv.insert(key,value)
        process.setProcessEnvironment(qenv);process.setProcessChannelMode(QProcess.MergedChannels)
        process.readyReadStandardOutput.connect(self._handle_output)
        process.finished.connect(self._handle_finished)
        if sys.platform.startswith('linux') and shutil.which('setsid'):process.start('setsid',[spec.program,*spec.arguments])
        else:process.start(spec.program,spec.arguments)
        if not process.waitForStarted(3000):
            self.record.setdefault('execution_errors',[]).append({'stage':'start','message':process.errorString(),'spec':self.current_execution_spec});self._complete(-1);return
        self.record['process_identity']=__import__('czy_workbench.recovery',fromlist=['process_identity']).process_identity(int(process.processId()))
        core.atomic_json(Path(self.record['directory'])/'run.json',self.record)
        if spec.stdin:process.write(spec.stdin.encode())
        process.closeWriteChannel()
        if spec.timeout_seconds:
            generation,pid=self.generation,int(process.processId())
            QTimer.singleShot(int(spec.timeout_seconds*1000),lambda:self._timeout(generation,pid))

    def _timeout(self,generation,pid):
        if generation==self.generation and self.process and int(self.process.processId())==pid and self.process.state()!=QProcess.NotRunning:
            self.record['timeout']=True;self.terminate()

    def terminate(self):
        self.cancelled=True
        process=self.process
        if process and process.state()!=QProcess.NotRunning:
            pid=int(process.processId())
            try:os.killpg(pid,signal.SIGTERM)
            except (ProcessLookupError,PermissionError):process.terminate()
            if not process.waitForFinished(3000):
                try:os.killpg(pid,signal.SIGKILL)
                except (ProcessLookupError,PermissionError):process.kill()
                process.waitForFinished(2000)
            # Also reap children that ignore TERM after their parent exits.
            try:os.killpg(pid,signal.SIGKILL)
            except (ProcessLookupError,PermissionError):pass
        elif self.record:self._complete(-15)

    def _handle_output(self):
        if not self.process:return
        text=bytes(self.process.readAllStandardOutput()).decode('utf-8',errors='replace')
        if text:
            if self.log:self.log.write(text);self.log.flush()
            self.output.emit(text)

    def _handle_finished(self,code,status):
        self._handle_output()
        if not self.record:return
        if (self.cancelled or code!=0 or status==QProcess.CrashExit) and self.record.get('process_identity',{}).get('pid'):
            try:os.killpg(self.record['process_identity']['pid'],signal.SIGKILL)
            except ProcessLookupError:pass
        if self.cancelled and code==0:code=-15
        if status==QProcess.CrashExit and code==0:code=-1
        from czy_workbench.outputs import finish
        check=finish(self.step_output_state) if code==0 and not self.cancelled else {'status':'not_checked','errors':[]}
        self.record['completed_steps'].append(dict(queue_index=self.current_index,substep=self.subindex,returncode=code,spec=self.current_execution_spec,output_validation=check))
        core=__import__('czy_workbench.core',fromlist=['atomic_json'])
        core.atomic_json(Path(self.record['directory'])/'run.json',self.record)
        if check['status']=='failed':
            self.output.emit('步骤输出检查失败：'+'; '.join(check['errors'])+'\n')
            self._complete(code);return
        previous=self.process;self.process=None
        if previous:previous.deleteLater()
        if code!=0:self._complete(code);return
        self.subindex+=1
        if self.subindex<len(self.substeps):self._start_spec()
        else:self._run_next()

    def _complete(self,code,emit=True):
        from czy_workbench import core
        self.project_lock.release()
        if self.log:self.log.close();self.log=None
        if self.record:
            try:self.last_record=core.finish_record(self.record,code,self.cancelled)
            except Exception as exc:
                self.last_record=dict(self.record,status='recording_failed',recording_error=str(exc))
                self.output.emit('运行记录写入失败：'+str(exc)+'\n')
            self.record=None
        self.process=None
        if emit:self.finished.emit(-2 if code==0 and self.last_record.get('status')=='output_checks_failed' else code)


class StageCommandBuilder:
    def __init__(self, ui: "MainWindow") -> None:
        self.ui = ui

    def project_path(self) -> Path:
        return Path(self.ui.project_path_input.text().strip())

    def gmx(self) -> str:
        value = self.ui.gmx_path_input.text().strip() or "gmx"
        return shell_quote(value)

    def _gmx_version_str(self) -> str:
        try:
            info = self.ui._detect_gromacs_info()
            return str(info.get("version") or "")
        except Exception:
            return ""

    def _gmx_major_version(self) -> int:
        version = self._gmx_version_str()
        m = re.search(r"(\d{4})", version)
        if m:
            try:
                return int(m.group(1))
            except Exception:
                return 0
        return 0

    def use_hbond_legacy(self) -> bool:
        major = self._gmx_major_version()
        return major >= 2024

    def pdb_source(self) -> Path:
        return Path(self.ui.pdb_input.text().strip())

    def imported_pdb_name(self) -> str:
        if self.pdb_source().name:
            return self.pdb_source().name
        return "input.pdb"

    def stage_mdp_name(self, stage_key: str) -> str:
        mapping = {
            "genion": self.ui.ions_mdp_input.text().strip() or "ions.mdp",
            "em": self.ui.em_mdp_input.text().strip() or "em.mdp",
            "nvt": self.ui.nvt_mdp_input.text().strip() or "nvt.mdp",
            "npt": self.ui.npt_mdp_input.text().strip() or "npt.mdp",
            "md": self.ui.md_mdp_input.text().strip() or "md.mdp",
        }
        return mapping.get(stage_key, "")

    def analysis_index_option(self) -> str:
        idx = self.ui.analysis_index_input.text().strip()
        return f" -n {shell_quote(idx)}" if idx else ""

    def prepare_inputs_command(self) -> str:
        src = self.pdb_source()
        if not src.exists():
            return ""
        dest = self.project_path() / self.imported_pdb_name()
        try:
            if src.resolve() == dest.resolve():
                return f"mkdir -p {shell_quote(str(self.project_path()))}"
        except Exception:
            pass
        return f"mkdir -p {shell_quote(str(self.project_path()))} && cp -f {shell_quote(str(src))} {shell_quote(str(dest))}"

    def pdb2gmx_command(self) -> str:
        gmx = self.gmx()
        pdb_name = shell_quote(self.imported_pdb_name())
        ff = shell_quote(self.ui.forcefield_combo.currentText().strip())
        water = shell_quote(self.ui.water_combo.currentText().strip())
        from czy_workbench.water import validate
        validate(self.ui.gmx_path_input.text(),self.ui.forcefield_combo.currentText(),self.ui.water_combo.currentText(),str(self.project_path()))
        return f"{gmx} pdb2gmx -f {pdb_name} -o processed.gro -ff {ff} -water {water}"

    def editconf_command(self) -> str:
        gmx = self.gmx()
        d = shell_quote(self.ui.box_distance_input.text().strip())
        box = shell_quote(self.ui.box_type_combo.currentText().strip())
        return f"{gmx} editconf -f processed.gro -o boxed.gro -c -d {d} -bt {box}"

    def solvate_command(self) -> str:
        gmx = self.gmx()
        from czy_workbench.water import solvent_source
        source=solvent_source(self.ui.gmx_path_input.text(),self.ui.forcefield_combo.currentText(),self.ui.water_combo.currentText(),str(self.project_path()))
        return f"{gmx} solvate -cp boxed.gro -cs {shell_quote(source)} -o solv.gro -p topol.top"

    def genion_command(self) -> str:
        gmx = self.gmx()
        mdp = shell_quote(self.stage_mdp_name("genion"))
        p_ion = shell_quote(self.ui.positive_ion_input.text().strip() or "NA")
        n_ion = shell_quote(self.ui.negative_ion_input.text().strip() or "CL")
        ion_group = self.ui.ion_group_input.text().strip() or "SOL"
        salt_conc = self.ui.salt_conc_input.text().strip() or "0.15"
        ion_mode = "中和 + 指定盐浓度"
        if hasattr(self.ui, "workflow_ion_mode_combo"):
            ion_mode = self.ui.workflow_ion_mode_combo.currentText().strip() or ion_mode

        grompp = f"{gmx} grompp -f {mdp} -c solv.gro -p topol.top -o ions.tpr"
        genion_suffix = " -neutral" if "仅中和" in ion_mode else f" -neutral -conc {shell_quote(salt_conc)}"
        genion_raw = (
            f"{gmx} genion -s ions.tpr -o solv_ions.gro -p topol.top "
            f"-pname {p_ion} -nname {n_ion}{genion_suffix}"
        )
        genion = pipe_text_command(f"{ion_group}\n", genion_raw)
        return f"{grompp} && {genion}"

    def em_command(self) -> str:
        gmx = self.gmx()
        mdp = shell_quote(self.stage_mdp_name("em"))
        gpu_flags = self.ui._gpu_flags_for_stage("em")
        return (
            f"{gmx} grompp -f {mdp} -c solv_ions.gro -p topol.top -o em.tpr && "
            f"{gmx} mdrun -deffnm em{gpu_flags}"
        )

    def nvt_command(self) -> str:
        gmx = self.gmx()
        mdp = shell_quote(self.stage_mdp_name("nvt"))
        gpu_flags = self.ui._gpu_flags_for_stage("nvt")
        return (
            f"{gmx} grompp -f {mdp} -c em.gro -r em.gro -p topol.top -o nvt.tpr && "
            f"{gmx} mdrun -deffnm nvt{gpu_flags}"
        )

    def npt_command(self) -> str:
        gmx = self.gmx()
        mdp = shell_quote(self.stage_mdp_name("npt"))
        gpu_flags = self.ui._gpu_flags_for_stage("npt")
        return (
            f"{gmx} grompp -f {mdp} -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr && "
            f"{gmx} mdrun -deffnm npt{gpu_flags}"
        )

    def md_command(self) -> str:
        gmx = self.gmx()
        mdp = shell_quote(self.stage_mdp_name("md"))
        gpu_flags = self.ui._gpu_flags_for_stage("md")
        return (
            f"{gmx} grompp -f {mdp} -c npt.gro -t npt.cpt -p topol.top -o md.tpr && "
            f"{gmx} mdrun -deffnm md{gpu_flags}"
        )

    def analysis_command_items(self) -> List[Tuple[str, str]]:
        gmx = self.gmx()
        index_opt = self.analysis_index_option()
        items: List[Tuple[str, str]] = []
        analysis_dir = shell_quote(str(self.project_path() / "analysis"))
        results_dir = shell_quote(str(self.project_path() / "Results"))
        items.append(("准备 analysis 目录", f"mkdir -p {analysis_dir} {results_dir}"))

        receptor = self.ui.receptor_group_input.text().strip() or "Protein"
        partner = self.ui.partner_group_input.text().strip() or "Ligand"
        complex_group = self.ui.complex_group_input.text().strip() or "Complex"
        pca_group = self.ui.pca_group_input.text().strip() or receptor
        bfactor_group = self.ui.bfactor_group_input.text().strip() or receptor
        snapshot_group = self.ui.snapshot_group_input.text().strip() or "System"

        if self.ui.analysis_energy_checkbox.isChecked():
            terms_text = self.ui.energy_terms_input.toPlainText().strip() + "\n"
            cmd = f"{gmx} energy -f md.edr -o analysis/energy.xvg"
            items.append(("Energy / 温度 / 压力 / 密度", pipe_text_command(terms_text, cmd)))

        if self.ui.analysis_interaction_energy_checkbox.isChecked():
            terms_text = self.ui.interaction_energy_terms_input.toPlainText().strip() + "\n"
            cmd = f"{gmx} energy -f md.edr -o analysis/interaction_energy.xvg"
            items.append(("体系能量项演变（非结合自由能）", pipe_text_command(terms_text, cmd)))

        if self.ui.analysis_complex_rmsd_checkbox.isChecked():
            cmd = f"{gmx} rms -s md.tpr -f md.xtc{index_opt} -o analysis/rmsd_complex.xvg"
            items.append(("复合物 RMSD / VRMSD", pipe_text_command(f"{complex_group}\n{complex_group}\n", cmd)))

        if self.ui.analysis_receptor_rmsd_checkbox.isChecked():
            cmd = f"{gmx} rms -s md.tpr -f md.xtc{index_opt} -o analysis/rmsd_receptor.xvg"
            items.append(("受体 RMSD", pipe_text_command(f"{receptor}\n{receptor}\n", cmd)))

        if self.ui.analysis_partner_rmsd_checkbox.isChecked():
            cmd = f"{gmx} rms -s md.tpr -f md.xtc{index_opt} -o analysis/rmsd_partner.xvg"
            items.append(("配体/伙伴 RMSD", pipe_text_command(f"{partner}\n{partner}\n", cmd)))

        if self.ui.analysis_receptor_rmsf_checkbox.isChecked():
            cmd = f"{gmx} rmsf -s md.tpr -f md.xtc{index_opt} -o analysis/rmsf_receptor.xvg"
            items.append(("受体 RMSF", pipe_text_command(f"{receptor}\n", cmd)))

        if self.ui.analysis_partner_rmsf_checkbox.isChecked():
            cmd = f"{gmx} rmsf -s md.tpr -f md.xtc{index_opt} -o analysis/rmsf_partner.xvg"
            items.append(("配体/伙伴 RMSF", pipe_text_command(f"{partner}\n", cmd)))

        if self.ui.analysis_complex_gyrate_checkbox.isChecked():
            cmd = f"{gmx} gyrate -s md.tpr -f md.xtc{index_opt} -o analysis/gyrate_complex.xvg"
            items.append(("复合物 Rg / Gyrate", pipe_text_command(f"{complex_group}\n", cmd)))

        if self.ui.analysis_receptor_gyrate_checkbox.isChecked():
            cmd = f"{gmx} gyrate -s md.tpr -f md.xtc{index_opt} -o analysis/gyrate_receptor.xvg"
            items.append(("受体 Rg / Gyrate", pipe_text_command(f"{receptor}\n", cmd)))

        if self.ui.analysis_partner_gyrate_checkbox.isChecked():
            cmd = f"{gmx} gyrate -s md.tpr -f md.xtc{index_opt} -o analysis/gyrate_partner.xvg"
            items.append(("配体/伙伴 Rg / Gyrate", pipe_text_command(f"{partner}\n", cmd)))

        if self.ui.analysis_distance_checkbox.isChecked():
            select_expr = shell_quote(f'com of group "{receptor}" plus com of group "{partner}"')
            cmd = f"{gmx} distance -s md.tpr -f md.xtc{index_opt} -select {select_expr} -oall analysis/distance_receptor_partner.xvg"
            items.append(("小分子/伙伴-受体距离演变", cmd))

        need_sasa_complex = self.ui.analysis_sasa_complex_checkbox.isChecked() or self.ui.analysis_buried_sasa_checkbox.isChecked()
        need_sasa_receptor = self.ui.analysis_sasa_receptor_checkbox.isChecked() or self.ui.analysis_buried_sasa_checkbox.isChecked()
        need_sasa_partner = self.ui.analysis_sasa_partner_checkbox.isChecked() or self.ui.analysis_buried_sasa_checkbox.isChecked()

        if need_sasa_complex:
            cmd = f"{gmx} sasa -s md.tpr -f md.xtc{index_opt} -o analysis/sasa_complex.xvg"
            items.append(("复合物 SASA", pipe_text_command(f"{complex_group}\n{complex_group}\n", cmd)))

        if need_sasa_receptor:
            cmd = f"{gmx} sasa -s md.tpr -f md.xtc{index_opt} -o analysis/sasa_receptor.xvg"
            items.append(("受体 SASA", pipe_text_command(f"{receptor}\n{receptor}\n", cmd)))

        if need_sasa_partner:
            cmd = f"{gmx} sasa -s md.tpr -f md.xtc{index_opt} -o analysis/sasa_partner.xvg"
            items.append(("配体/伙伴 SASA", pipe_text_command(f"{partner}\n{partner}\n", cmd)))

        if self.ui.analysis_buried_sasa_checkbox.isChecked():
            items.append((
                "Buried SASA",
                buried_sasa_command(
                    "analysis/sasa_complex.xvg",
                    "analysis/sasa_receptor.xvg",
                    "analysis/sasa_partner.xvg",
                    "analysis/buried_sasa.xvg",
                ),
            ))

        if self.ui.analysis_snapshots_checkbox.isChecked():
            for label, value_ns in parse_snapshot_times_ns(self.ui.snapshot_times_input.text().strip()):
                ps = value_ns * 1000.0
                out_name = f"analysis/snapshot_{label}ns.pdb"
                cmd = f"{gmx} trjconv -s md.tpr -f md.xtc{index_opt} -dump {ps:.3f} -o {shell_quote(out_name)}"
                items.append((f"轨迹构象快照 {label} ns", pipe_text_command(f"{snapshot_group}\n", cmd)))

        need_hbond_num = self.ui.analysis_hbond_num_checkbox.isChecked() or self.ui.analysis_hbond_occ_checkbox.isChecked()
        if need_hbond_num:
            extras = ""
            hbond_tool = "hbond-legacy" if self.use_hbond_legacy() else "hbond"
            if self.use_hbond_legacy() and self.ui.analysis_hbond_occ_checkbox.isChecked():
                extras = " -hbm analysis/hbond_matrix.xpm -hbn analysis/hbond_pairs.ndx"
            cmd = f"{gmx} {hbond_tool} -s md.tpr -f md.xtc{index_opt} -num analysis/hbond_num.xvg{extras}"
            label = "氢键数量演变"
            if self.use_hbond_legacy():
                label += "（hbond-legacy 兼容模式）"
            items.append((label, pipe_text_command(f"{receptor}\n{partner}\n", cmd)))

        if self.ui.analysis_hbond_occ_checkbox.isChecked():
            items.append((
                "氢键频率/占有率",
                hbond_occupancy_from_xpm_command(
                    "analysis/hbond_matrix.xpm",
                    "analysis/hbond_occupancy.xvg",
                    "analysis/hbond_occupancy.txt",
                ),
            ))

        need_pca = self.ui.analysis_pca_checkbox.isChecked() or self.ui.analysis_fel_checkbox.isChecked()
        if need_pca:
            cmd = f"{gmx} covar -s md.tpr -f md.xtc{index_opt} -o analysis/pca_eigenval.xvg -v analysis/pca_eigenvec.trr -av analysis/pca_average.pdb"
            items.append(("PCA 主成分分析（covar）", pipe_text_command(f"{pca_group}\n{pca_group}\n", cmd)))
            cmd = f"{gmx} anaeig -v analysis/pca_eigenvec.trr -s md.tpr -f md.xtc{index_opt} -first 1 -last 2 -proj analysis/pca_proj.xvg -2d analysis/pca_pc1_pc2.xvg"
            items.append(("PCA 主成分分析（anaeig）", pipe_text_command(f"{pca_group}\n{pca_group}\n", cmd)))

        if self.ui.analysis_fel_checkbox.isChecked():
            temp = float(self.ui._workflow_temperature_value())
            if not math.isfinite(temp) or temp <= 0: raise ValueError('FEL 温度必须为有限正值（K）')
            cmd = f"{gmx} sham -f analysis/pca_pc1_pc2.xvg -notime -tsham {temp:g} -ls analysis/fel.xpm -lp analysis/fel_prob.xpm -g analysis/fel.log"
            items.append(("自由能形貌 FEL", cmd))

        if self.ui.analysis_bfactor_checkbox.isChecked():
            cmd = f"{gmx} rmsf -s md.tpr -f md.xtc{index_opt} -oq analysis/bfactor.pdb -res"
            items.append(("B-Factor", pipe_text_command(f"{bfactor_group}\n", cmd)))

        return items

    def analysis_commands(self) -> List[str]:
        return [cmd for _, cmd in self.analysis_command_items()]

    def command_for_stage(self, stage_key: str) -> str:
        if stage_key == "pdb2gmx":
            prep = self.prepare_inputs_command()
            core = self.pdb2gmx_command()
            return f"{prep} && {core}" if prep else core
        if stage_key == "editconf":
            return self.editconf_command()
        if stage_key == "solvate":
            return self.solvate_command()
        if stage_key == "genion":
            return self.genion_command()
        if stage_key == "em":
            return self.em_command()
        if stage_key == "nvt":
            return self.nvt_command()
        if stage_key == "npt":
            return self.npt_command()
        if stage_key == "md":
            return self.md_command()
        if stage_key == "analysis":
            return " && ".join(self.analysis_commands())
        return ""

    def commands_from_stage_to_md(self, start_stage_key: str) -> List[str]:
        commands: List[str] = []
        start_index = PIPELINE_STAGE_KEYS.index(start_stage_key)
        for key in PIPELINE_STAGE_KEYS[start_index:]:
            cmd = self.command_for_stage(key)
            if cmd:
                commands.append(cmd)
        return commands


class XvgPlotWidget(QWidget):
    def __init__(self) -> None:
        super().__init__()
        self.ui_language = load_install_language()
        self.current_plot_source: Optional[object] = None
        self.current_x: List[float] = []
        self.current_y: List[float] = []
        self.current_title: str = ""
        self.current_xlabel: str = ""
        self.current_ylabel: str = ""
        self.on_point_clicked: Optional[Callable[[float], None]] = None
        self._last_clicked_x: Optional[float] = None
        layout = QVBoxLayout(self)
        if MATPLOTLIB_AVAILABLE:
            self.figure = Figure(figsize=(5, 4))
            self.canvas = FigureCanvas(self.figure)
            layout.addWidget(self.canvas)
            self.canvas.mpl_connect("button_press_event", self._on_canvas_click)
        else:
            self.figure = None
            self.canvas = None
            label = QLabel("未检测到 matplotlib，无法在界面内画图。请先安装：pip install matplotlib")
            label.setWordWrap(True)
            layout.addWidget(label)

    def plot_xvg(self, file_path: Path) -> None:
        if not MATPLOTLIB_AVAILABLE:
            return
        if not file_path.exists():
            raise FileNotFoundError(f"文件不存在：{file_path}")
        x, y, title, xlabel, ylabel = parse_xvg(file_path)
        self.current_x = list(x)
        self.current_y = list(y)
        self.current_title = title
        self.current_xlabel = xlabel
        self.current_ylabel = ylabel
        self._last_clicked_x = None
        self.figure.clear()
        ax = self.figure.add_subplot(111)
        ax.plot(x, y)
        ax.set_title(title)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.grid(True)
        self.figure.tight_layout()
        self.canvas.draw()
        self.current_plot_source = file_path

    def plot_multiple_xvg(self, series: List[Tuple[Path, str]], title: Optional[str] = None) -> None:
        if not MATPLOTLIB_AVAILABLE:
            return
        if not series:
            raise ValueError("没有可汇总的曲线文件。")
        self.figure.clear()
        ax = self.figure.add_subplot(111)
        xlabel = "X"
        ylabel = "Y"
        plot_title = title or "Combined Plot"
        last_x: List[float] = []
        last_y: List[float] = []
        for file_path, legend_label in series:
            if not file_path.exists():
                continue
            x, y, parsed_title, parsed_xlabel, parsed_ylabel = parse_xvg(file_path)
            if not x or not y:
                continue
            ax.plot(x, y, label=legend_label)
            xlabel = parsed_xlabel or xlabel
            ylabel = parsed_ylabel or ylabel
            if title is None and parsed_title:
                plot_title = parsed_title
            last_x = list(x)
            last_y = list(y)
        if not ax.lines:
            raise ValueError("没有找到可绘制的数据列。")
        ax.set_title(plot_title)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.grid(True)
        ax.legend()
        self.figure.tight_layout()
        self.canvas.draw()
        self.current_x = last_x
        self.current_y = last_y
        self.current_title = plot_title
        self.current_xlabel = xlabel
        self.current_ylabel = ylabel
        self._last_clicked_x = None
        first_path = series[0][0]
        self.current_plot_source = first_path.with_name(f"{first_path.stem}_combined.xvg")


    def _on_canvas_click(self, event: Any) -> None:
        if not MATPLOTLIB_AVAILABLE or self.figure is None or self.canvas is None:
            return
        if event is None or getattr(event, 'button', None) != 1:
            return
        if getattr(event, 'xdata', None) is None:
            return
        self._last_clicked_x = float(event.xdata)
        ax = self.figure.axes[0] if self.figure.axes else None
        if ax is not None:
            old_cursor = getattr(self, '_cursor_line', None)
            if old_cursor is not None:
                try: old_cursor.remove()
                except ValueError: pass
            self._cursor_line = ax.axvline(self._last_clicked_x, color='red', linestyle='--', linewidth=1.0)
            self.canvas.draw_idle()
        if callable(self.on_point_clicked):
            try:
                self.on_point_clicked(self._last_clicked_x)
            except Exception:
                pass

    def save_current_figure(self, output_path: Path) -> None:
        if not MATPLOTLIB_AVAILABLE or self.figure is None:
            raise RuntimeError("当前环境没有可导出的绘图。")
        self.figure.savefig(output_path, dpi=300, bbox_inches="tight")


class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.ui_language = load_install_language()
        self.setWindowTitle(f"{APP_NAME} - {APP_VERSION}")
        self.setMinimumSize(1100, 760)
        self._fit_initial_window_to_screen()

        self.runner = SequentialCommandRunner(self)
        self.runner.started.connect(self.on_command_started)
        self.runner.output.connect(self.on_command_output)
        self.runner.finished.connect(self.on_command_finished)
        self.runner.failed.connect(self.on_command_failed)
        self.runner.queue_index_changed.connect(self.on_queue_progress)
        self.extension_status: Dict[str, object] = {}
        self.docking_scanner = DockingPDBScanner() if DOCKING_WORKFLOW_AVAILABLE and DockingPDBScanner else None
        self.structure_extractor = StructureExtractor() if DOCKING_WORKFLOW_AVAILABLE and StructureExtractor else None
        self.protein_cleaner = ProteinCleaner() if DOCKING_WORKFLOW_AVAILABLE and ProteinCleaner else None
        self.docking_workflow_state = DockWorkflowState() if DOCKING_WORKFLOW_AVAILABLE and DockWorkflowState else None
        self.docking_scan_report = None
        self.docking_stage_status: Dict[str, str] = {stage.key: "pending" for stage in DOCKING_STAGES}
        self.docking_stage_notes: Dict[str, str] = {}
        self.docking_command_stage_sequence: List[Tuple[str, str]] = []
        self.docking_run_mode: str = "idle"
        self.last_oneclick_commands: List[str] = []
        self.last_oneclick_sequence: List[Tuple[str, str]] = []
        self.last_oneclick_project: str = ""
        self.last_oneclick_ligand: Optional[Dict[str, object]] = None
        self.current_command_text: str = ""
        self.current_command_output_buffer: str = ""
        self.analysis_command_labels: List[str] = []
        self.analysis_command_output_files: List[str] = []
        self._last_analysis_progress_index: int = 0
        self.viewer_frame_count_primary = 0
        self.viewer_frame_count_secondary = 0
        self.viewer_total_time_ps_primary = 0.0
        self.viewer_total_time_ps_secondary = 0.0
        self.viewer_current_frame = 0
        self.viewer_loaded_primary = False
        self.viewer_loaded_secondary = False
        self.viewer_play_timer = QTimer(self)
        self.viewer_play_timer.timeout.connect(self._viewer_play_step)
        self.viewer_camera_sync_timer = QTimer(self)
        self.viewer_camera_sync_timer.timeout.connect(self._viewer_camera_sync_tick)
        self.viewer_camera_sync_busy = False
        self.viewer_last_clicked_time_ns: Optional[float] = None
        self.viewer_frame_files_primary: List[Path] = []
        self.viewer_frame_files_secondary: List[Path] = []
        self.viewer_frame_times_ps_primary: List[float] = []
        self.viewer_frame_times_ps_secondary: List[float] = []

        self._build_ui()
        apply_widget_language(self, self.ui_language)
        self.command_builder = StageCommandBuilder(self)
        self._connect_signals()
        self._load_defaults()
        self._refresh_stage_panel()
        self._reapply_runtime_translation()
        self.viewer_camera_sync_timer.start(350)
        QTimer.singleShot(0, self._reapply_runtime_translation)
        QTimer.singleShot(200, self._reapply_runtime_translation)
        QTimer.singleShot(600, self._reapply_runtime_translation)
        QTimer.singleShot(250, self.show_startup_changelog)

    def _fit_initial_window_to_screen(self) -> None:
        screen = QApplication.primaryScreen()
        if screen is None:
            self.resize(1400, 900)
            return
        geom = screen.availableGeometry()
        width = max(1100, int(geom.width() * 0.96))
        height = max(760, int(geom.height() * 0.93))
        width = min(width, geom.width())
        height = min(height, geom.height())
        self.resize(width, height)

    def _is_english_ui(self) -> bool:
        return getattr(self, "ui_language", "zh_CN") == "en_US"

    def _translated(self, text: str) -> str:
        return translate_ui_text(text, getattr(self, "ui_language", "zh_CN"))

    def _translated_block(self, text: str) -> str:
        return translate_ui_block(text, getattr(self, "ui_language", "zh_CN"))

    
    def _reapply_runtime_translation(self) -> None:
        try:
            apply_widget_language(self, getattr(self, "ui_language", "zh_CN"))
            if hasattr(self, "docking_scan_table"):
                for i in range(self.docking_scan_table.columnCount()):
                    item = self.docking_scan_table.horizontalHeaderItem(i)
                    if item is not None:
                        item.setText(self._translated_block(item.text()))
            if hasattr(self, "docking_stage_list"):
                for i in range(self.docking_stage_list.count()):
                    item = self.docking_stage_list.item(i)
                    if item is not None:
                        item.setText(self._translated_block(item.text()))
            for attr in [
                "current_stage_title", "current_stage_desc", "stage_note", "docking_status_label",
                "plot_link_status_label", "viewer_neighbor_text", "viewer_hbond_text", "viewer_compare_text",
                "project_path_note_label", "global_input_note_label"
            ]:
                if hasattr(self, attr):
                    obj = getattr(self, attr)
                    if hasattr(obj, 'text') and hasattr(obj, 'setText'):
                        obj.setText(self._translated_block(obj.text()))
                    if hasattr(obj, 'toPlainText') and hasattr(obj, 'setPlainText'):
                        obj.setPlainText(self._translated_block(obj.toPlainText()))
                    if hasattr(obj, 'placeholderText') and hasattr(obj, 'setPlaceholderText'):
                        obj.setPlaceholderText(self._translated_block(obj.placeholderText()))
            if hasattr(self, "command_preview"):
                self.command_preview.setPlainText(self._translated_block(self.command_preview.toPlainText()))
            if hasattr(self, "log_output"):
                self.log_output.setPlainText(self._translated_block(self.log_output.toPlainText()))
        except Exception:
            pass

    def _system_label_text(self, key: str, value: str) -> str:
        if self._is_english_ui():
            return f"{SYSTEM_LABELS_EN.get(key, key)}: {value}"
        label_map = {
            "gmx_path": "GROMACS 路径",
            "gmx_version": "GROMACS 版本",
            "gpu_backend": "GPU 后端",
            "gpu_name": "GPU 型号",
            "extensions": "高级扩展包",
            "extension_tools": "扩展工具",
        }
        return f"{label_map.get(key, key)}：{value}"

    def _workflow_use_gpu_value(self) -> bool:
        if hasattr(self, "workflow_use_gpu_checkbox"):
            return self.workflow_use_gpu_checkbox.isChecked()
        return True

    def _gpu_flags_for_stage(self, stage_key: str) -> str:
        if not self._workflow_use_gpu_value():
            return " -nb cpu -pme cpu -bonded cpu -update cpu"
        if stage_key == "em":
            return " -nb gpu -pme cpu -bonded cpu -update cpu"
        return " -nb gpu -pme gpu -bonded cpu -update cpu"

    def _results_dir(self) -> Path:
        project_path = self.project_path_input.text().strip()
        base = Path(project_path) if project_path else Path.home()
        return base / "Results"

    def _combined_plot_series(self, file_path: Path) -> List[Tuple[Path, str]]:
        stem = file_path.stem
        match = re.match(r"^(rmsd|gyrate|sasa)_(complex|receptor|partner)$", stem)
        if not match:
            return []
        prefix = match.group(1)
        directory = file_path.parent
        items: List[Tuple[Path, str]] = []
        mapping = [("complex", "Complex"), ("receptor", "Protein"), ("partner", "Ligand/Partner")]
        for suffix, label in mapping:
            candidate = directory / f"{prefix}_{suffix}.xvg"
            if candidate.exists():
                items.append((candidate, label))
        return items

    def _prepare_scrollable_tab(self, tab: QWidget, *, min_width: int = 0) -> Tuple[QWidget, QVBoxLayout]:
        outer_layout = QVBoxLayout(tab)
        outer_layout.setContentsMargins(0, 0, 0, 0)
        outer_layout.setSpacing(0)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        scroll.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        container = QWidget()
        if min_width > 0:
            container.setMinimumWidth(min_width)
        scroll.setWidget(container)
        outer_layout.addWidget(scroll)
        layout = QVBoxLayout(container)
        return container, layout

    def _create_shared_input_widgets(self) -> None:
        self.project_path_input = QLineEdit()
        self.project_browse_button = QPushButton("选择项目路径")
        self.project_init_button = QPushButton("初始化项目目录")

        self.pdb_input = QLineEdit()
        self.pdb_browse_button = QPushButton("选择 PDB 文件")

        self.docking_aux_input = QLineEdit()
        self.docking_aux_input.setPlaceholderText("可选：ligand sdf/mol2。未提供时会尝试使用提取出的 ligand_only.pdb 参数化")
        self.docking_aux_browse_button = QPushButton("选择 ligand sdf/mol2")

    def _build_shared_input_group(self, parent_layout: QVBoxLayout) -> None:
        shared_group = QGroupBox("全局项目输入（固定）")
        shared_layout = QGridLayout(shared_group)
        shared_layout.addWidget(QLabel("项目路径"), 0, 0)
        shared_layout.addWidget(self.project_path_input, 0, 1, 1, 2)
        shared_layout.addWidget(self.project_browse_button, 0, 3)
        shared_layout.addWidget(self.project_init_button, 0, 4)

        shared_layout.addWidget(QLabel("当前复合物 PDB"), 1, 0)
        shared_layout.addWidget(self.pdb_input, 1, 1, 1, 3)
        shared_layout.addWidget(self.pdb_browse_button, 1, 4)

        shared_layout.addWidget(QLabel("辅助 ligand 文件"), 2, 0)
        shared_layout.addWidget(self.docking_aux_input, 2, 1, 1, 3)
        shared_layout.addWidget(self.docking_aux_browse_button, 2, 4)

        shared_hint = QLabel("说明：项目路径、PDB 文件和 ligand 文件已固定在主界面顶部；下方各功能页统一使用这里的输入。")
        shared_hint.setWordWrap(True)
        shared_layout.addWidget(shared_hint, 3, 0, 1, 5)
        parent_layout.addWidget(shared_group)


    def _build_ui(self) -> None:
        root = QWidget()
        self.setCentralWidget(root)
        root_layout = QVBoxLayout(root)

        system_group = QGroupBox("当前运行环境")
        system_layout = QGridLayout(system_group)
        self.detect_gmx_path_label = QLabel("GROMACS 路径：检测中...")
        self.detect_gmx_version_label = QLabel("GROMACS 版本：检测中...")
        self.detect_gpu_backend_label = QLabel("GPU 后端：检测中...")
        self.detect_gpu_name_label = QLabel("GPU 型号：检测中...")
        self.detect_extension_label = QLabel("高级扩展包：检测中...")
        self.detect_extension_tools_label = QLabel("扩展工具：检测中...")
        self.refresh_system_info_button = QPushButton("刷新环境检测")
        self.show_extensions_info_button = QPushButton("查看扩展状态")

        for label in [
            self.detect_gmx_path_label,
            self.detect_gmx_version_label,
            self.detect_gpu_backend_label,
            self.detect_gpu_name_label,
            self.detect_extension_label,
            self.detect_extension_tools_label,
        ]:
            label.setWordWrap(True)

        system_layout.addWidget(self.detect_gmx_path_label, 0, 0, 1, 2)
        system_layout.addWidget(self.detect_gmx_version_label, 1, 0)
        system_layout.addWidget(self.detect_gpu_backend_label, 1, 1)
        system_layout.addWidget(self.detect_gpu_name_label, 2, 0, 1, 2)
        system_layout.addWidget(self.detect_extension_label, 3, 0, 1, 2)
        system_layout.addWidget(self.detect_extension_tools_label, 4, 0, 1, 2)
        system_layout.addWidget(self.refresh_system_info_button, 5, 0, alignment=Qt.AlignLeft)
        system_layout.addWidget(self.show_extensions_info_button, 5, 1, alignment=Qt.AlignRight)
        system_group.setMaximumHeight(190)
        root_layout.addWidget(system_group)

        splitter = QSplitter(Qt.Horizontal)
        splitter.setChildrenCollapsible(True)
        splitter.setHandleWidth(8)
        root_layout.addWidget(splitter)

        left_panel = QWidget()
        left_layout = QVBoxLayout(left_panel)
        splitter.addWidget(left_panel)

        right_panel = QWidget()
        right_layout = QVBoxLayout(right_panel)
        splitter.addWidget(right_panel)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([300, 1200])

        self._create_shared_input_widgets()
        self._build_shared_input_group(right_layout)

        stage_group = QGroupBox("Docking→MD 工作流阶段")
        stage_layout = QVBoxLayout(stage_group)
        self.stage_list = QListWidget()
        for stage in STAGES:
            item = QListWidgetItem(f"{stage.title}\n{stage.description}")
            item.setData(Qt.UserRole, stage.key)
            self.stage_list.addItem(item)
        self.stage_list.setCurrentRow(0)
        stage_layout.addWidget(self.stage_list)
        left_layout.addWidget(stage_group)

        action_group = QGroupBox("Docking→MD 执行")
        action_layout = QVBoxLayout(action_group)
        self.preview_button = QPushButton("生成命令计划预览")
        self.run_button = QPushButton("扫描当前 Docking PDB")
        self.run_pipeline_button = QPushButton("运行 Docking→MD")
        self.stop_button = QPushButton("停止当前任务")
        self.stop_button.setEnabled(False)
        self.queue_label = QLabel("当前没有运行 Docking→MD 任务")
        action_layout.addWidget(self.preview_button)
        action_layout.addWidget(self.run_button)
        action_layout.addWidget(self.run_pipeline_button)
        action_layout.addWidget(self.stop_button)
        action_layout.addWidget(self.queue_label)
        left_layout.addWidget(action_group)

        self.tabs = QTabWidget()
        right_layout.addWidget(self.tabs)

        self.setup_tab = QWidget()
        self.stage_tab = QWidget()
        self.analysis_tab = QWidget()
        self.viewer_tab = QWidget()
        self.docking_tab = QWidget()
        self.log_tab = QWidget()

        self.tabs.addTab(self.docking_tab, "Docking→MD")
        self.tabs.addTab(self.setup_tab, "项目配置")
        self.tabs.addTab(self.stage_tab, "分步参数")
        self.tabs.addTab(self.analysis_tab, "分析与绘图")
        self.tabs.addTab(self.viewer_tab, "轨迹查看 / Movie Viewer")
        self.tabs.addTab(self.log_tab, "执行日志")

        self._build_setup_tab()
        self._build_stage_tab()
        self._build_analysis_tab()
        self._build_viewer_tab()
        self._build_docking_tab()
        self._build_log_tab()
        self._build_menu()

    def _build_menu(self) -> None:
        file_menu = self.menuBar().addMenu("文件")
        workflow_menu = self.menuBar().addMenu("工作流")
        expert_menu = self.menuBar().addMenu("进阶模式")
        help_menu = self.menuBar().addMenu("帮助")

        save_cfg_action = QAction("保存项目配置", self)
        save_cfg_action.triggered.connect(self.save_project_config)
        file_menu.addAction(save_cfg_action)

        load_cfg_action = QAction("读取项目配置", self)
        load_cfg_action.triggered.connect(self.load_project_config)
        file_menu.addAction(load_cfg_action)

        import_results_action = QAction("打开已有 GROMACS 结果…", self)
        import_results_action.triggered.connect(lambda: endpoint_support.import_existing(self))
        file_menu.addAction(import_results_action)

        report_action = QAction("生成学术版 / 演示版报告…", self)
        report_action.triggered.connect(self.open_result_report)
        file_menu.addAction(report_action)

        structure_audit_action = QAction("结构覆盖与建模评估…", self)
        structure_audit_action.triggered.connect(lambda: self.open_structure_audit())
        workflow_menu.addAction(structure_audit_action)

        molecular_action = QAction("结构、对接与膜体系准备…", self)
        molecular_action.triggered.connect(self.open_molecular_workbench)
        workflow_menu.addAction(molecular_action)

        init_project_action = QAction("初始化项目目录结构", self)
        init_project_action.triggered.connect(self.initialize_project_structure)
        file_menu.addAction(init_project_action)

        docking_workflow_action = QAction("Docking PDB → MD 向导", self)
        docking_workflow_action.triggered.connect(self.open_docking_pipeline_wizard)
        workflow_menu.addAction(docking_workflow_action)

        scan_docking_action = QAction("扫描当前 Docking PDB", self)
        scan_docking_action.triggered.connect(self.scan_docking_complex)
        workflow_menu.addAction(scan_docking_action)

        plan_docking_action = QAction("生成 Docking→MD 命令计划", self)
        plan_docking_action.triggered.connect(self.generate_docking_command_plan)
        workflow_menu.addAction(plan_docking_action)

        run_docking_action = QAction("运行 Docking→MD", self)
        run_docking_action.triggered.connect(self.start_oneclick_docking_to_md)
        workflow_menu.addAction(run_docking_action)

        expert_setup_action = QAction("项目配置…", self)
        expert_setup_action.triggered.connect(lambda: self.tabs.setCurrentWidget(self.setup_tab))
        expert_menu.addAction(expert_setup_action)

        expert_stage_action = QAction("分步参数…", self)
        expert_stage_action.triggered.connect(lambda: self.tabs.setCurrentWidget(self.stage_tab))
        expert_menu.addAction(expert_stage_action)

        expert_analysis_action = QAction("分析与绘图…", self)
        expert_analysis_action.triggered.connect(lambda: self.tabs.setCurrentWidget(self.analysis_tab))
        expert_menu.addAction(expert_analysis_action)

        viewer_action = QAction("打开轨迹查看器", self)
        viewer_action.triggered.connect(lambda: self.tabs.setCurrentWidget(self.viewer_tab))
        workflow_menu.addAction(viewer_action)

        exit_action = QAction("退出", self)
        exit_action.triggered.connect(self.close)
        file_menu.addAction(exit_action)

        changelog_action = QAction("查看更新日志", self)
        changelog_action.triggered.connect(self.show_startup_changelog)
        help_menu.addAction(changelog_action)

        extensions_action = QAction("查看扩展状态", self)
        extensions_action.triggered.connect(self.show_extensions_info)
        help_menu.addAction(extensions_action)

        about_action = QAction("关于", self)
        about_action.triggered.connect(self.show_about)
        help_menu.addAction(about_action)

    def _build_setup_tab(self) -> None:
        _, layout = self._prepare_scrollable_tab(self.setup_tab, min_width=1100)

        path_group = QGroupBox("项目路径与输入文件")
        path_layout = QGridLayout(path_group)

        self.gmx_path_input = QLineEdit()
        shared_note = QLabel("项目路径、PDB 文件和辅助 ligand 文件已固定在主界面顶部的“全局项目输入”区域。")
        shared_note.setWordWrap(True)

        path_layout.addWidget(shared_note, 0, 0, 1, 4)
        path_layout.addWidget(QLabel("gmx 路径"), 1, 0)
        path_layout.addWidget(self.gmx_path_input, 1, 1, 1, 3)

        layout.addWidget(path_group)

        basic_group = QGroupBox("基础设置")
        basic_layout = QFormLayout(basic_group)

        self.forcefield_combo = QComboBox()
        self.forcefield_combo.addItems(["amber99sb-ildn", "amber14sb", "amber19sb", "amber03", "charmm27", "oplsaa"])

        self.water_combo = QComboBox()
        self.water_combo.addItems(["spce", "spc", "tip3p", "tip4p"])

        self.box_type_combo = QComboBox()
        self.box_type_combo.addItems(["cubic", "dodecahedron", "triclinic"])

        self.box_distance_input = QLineEdit("1.0")
        self.positive_ion_input = QLineEdit("NA")
        self.negative_ion_input = QLineEdit("CL")
        self.ion_group_input = QLineEdit("SOL")
        self.salt_conc_input = QLineEdit("0.15")

        basic_layout.addRow("力场", self.forcefield_combo)
        basic_layout.addRow("水模型", self.water_combo)
        basic_layout.addRow("盒子类型", self.box_type_combo)
        basic_layout.addRow("盒边距离 (nm)", self.box_distance_input)
        basic_layout.addRow("正离子名称", self.positive_ion_input)
        basic_layout.addRow("负离子名称", self.negative_ion_input)
        basic_layout.addRow("genion 选择组", self.ion_group_input)
        basic_layout.addRow("盐浓度 (mol/L)", self.salt_conc_input)

        layout.addWidget(basic_group)

        mdp_group = QGroupBox("各阶段 .mdp 文件名")
        mdp_layout = QFormLayout(mdp_group)
        self.ions_mdp_input = QLineEdit("ions.mdp")
        self.em_mdp_input = QLineEdit("em.mdp")
        self.nvt_mdp_input = QLineEdit("nvt.mdp")
        self.npt_mdp_input = QLineEdit("npt.mdp")
        self.md_mdp_input = QLineEdit("md.mdp")

        mdp_layout.addRow("离子阶段", self.ions_mdp_input)
        mdp_layout.addRow("EM", self.em_mdp_input)
        mdp_layout.addRow("NVT", self.nvt_mdp_input)
        mdp_layout.addRow("NPT", self.npt_mdp_input)
        mdp_layout.addRow("MD", self.md_mdp_input)
        layout.addWidget(mdp_group)

        editor_group = QGroupBox("MDP 编辑器")
        editor_layout = QVBoxLayout(editor_group)
        editor_top = QHBoxLayout()
        self.mdp_stage_combo = QComboBox()
        self.mdp_stage_combo.addItems(["genion", "em", "nvt", "npt", "md"])
        self.load_mdp_button = QPushButton("读取项目中的该 MDP")
        self.save_mdp_button = QPushButton("保存当前文本到该 MDP")
        self.generate_mdp_button = QPushButton("参数化生成当前阶段 MDP")
        self.generate_all_mdps_button = QPushButton("生成缺失/全部阶段 MDP")
        editor_top.addWidget(QLabel("当前编辑阶段"))
        editor_top.addWidget(self.mdp_stage_combo)
        editor_top.addWidget(self.load_mdp_button)
        editor_top.addWidget(self.save_mdp_button)
        editor_top.addWidget(self.generate_mdp_button)
        editor_top.addWidget(self.generate_all_mdps_button)

        self.mdp_editor = QPlainTextEdit()
        self.mdp_editor.setPlainText(
            "integrator = md\n"
            "nsteps = 500000\n"
            "dt = 0.002\n"
            "cutoff-scheme = Verlet\n"
            "coulombtype = PME\n"
            "rcoulomb = 1.0\n"
            "rvdw = 1.0\n"
            "tcoupl = V-rescale\n"
            "ref-t = 300\n"
            "pcoupl = Parrinello-Rahman\n"
        )

        editor_layout.addLayout(editor_top)
        editor_layout.addWidget(self.mdp_editor)
        layout.addWidget(editor_group)
        layout.addStretch(1)

    def _build_stage_tab(self) -> None:
        _, layout = self._prepare_scrollable_tab(self.stage_tab, min_width=1100)

        header_group = QGroupBox("当前阶段说明")
        header_layout = QVBoxLayout(header_group)
        self.current_stage_title = QLabel()
        self.current_stage_title.setStyleSheet("font-size: 18px; font-weight: 700;")
        self.current_stage_desc = QLabel()
        self.current_stage_desc.setWordWrap(True)
        header_layout.addWidget(self.current_stage_title)
        header_layout.addWidget(self.current_stage_desc)
        layout.addWidget(header_group)

        cmd_group = QGroupBox("当前阶段命令预览")
        cmd_layout = QVBoxLayout(cmd_group)
        self.command_preview = QPlainTextEdit()
        self.command_preview.setReadOnly(True)
        self.command_preview.setMinimumHeight(180)
        cmd_layout.addWidget(self.command_preview)
        layout.addWidget(cmd_group)

        note_group = QGroupBox("阶段提示")
        note_layout = QVBoxLayout(note_group)
        self.stage_note = QTextEdit()
        self.stage_note.setReadOnly(True)
        self.stage_note.setMinimumHeight(180)
        note_layout.addWidget(self.stage_note)
        layout.addWidget(note_group)

        layout.addStretch(1)

    def _build_analysis_tab(self) -> None:
        _, layout = self._prepare_scrollable_tab(self.analysis_tab, min_width=1380)

        top_split = QSplitter(Qt.Horizontal)
        layout.addWidget(top_split)

        left_scroll = QScrollArea()
        left_scroll.setWidgetResizable(True)
        left_container = QWidget()
        left_layout = QVBoxLayout(left_container)
        left_scroll.setWidget(left_container)
        top_split.addWidget(left_scroll)

        right = QWidget()
        right_layout = QVBoxLayout(right)
        top_split.addWidget(right)
        top_split.setSizes([620, 760])

        profile_group = QGroupBox("分析预设与索引")
        profile_layout = QGridLayout(profile_group)
        self.analysis_profile_combo = QComboBox()
        self.analysis_profile_combo.addItems(["蛋白-小分子", "蛋白-蛋白", "蛋白-肽", "小分子-小分子"])
        self.apply_profile_button = QPushButton("应用体系预设")
        self.analysis_index_input = QLineEdit()
        self.analysis_index_browse_button = QPushButton("选择 index.ndx")
        profile_layout.addWidget(QLabel("分析体系类型"), 0, 0)
        profile_layout.addWidget(self.analysis_profile_combo, 0, 1)
        profile_layout.addWidget(self.apply_profile_button, 0, 2)
        profile_layout.addWidget(QLabel("自定义 index.ndx（可选）"), 1, 0)
        profile_layout.addWidget(self.analysis_index_input, 1, 1)
        profile_layout.addWidget(self.analysis_index_browse_button, 1, 2)
        tip = QLabel("提示：蛋白-配体、蛋白-蛋白、蛋白-肽的高级分析通常需要你提前准备好包含 Complex / Receptor / Partner 等分组的 index.ndx。")
        tip.setWordWrap(True)
        profile_layout.addWidget(tip, 2, 0, 1, 3)
        left_layout.addWidget(profile_group)

        group_group = QGroupBox("分组与时间设置")
        group_layout = QGridLayout(group_group)
        self.complex_group_input = QLineEdit("Complex")
        self.receptor_group_input = QLineEdit("Protein")
        self.partner_group_input = QLineEdit("Ligand")
        self.snapshot_group_input = QLineEdit("System")
        self.snapshot_times_input = QLineEdit("0,50,100")
        self.pca_group_input = QLineEdit("Backbone")
        self.bfactor_group_input = QLineEdit("Backbone")
        group_layout.addWidget(QLabel("复合物组名"), 0, 0)
        group_layout.addWidget(self.complex_group_input, 0, 1)
        group_layout.addWidget(QLabel("受体组名"), 1, 0)
        group_layout.addWidget(self.receptor_group_input, 1, 1)
        group_layout.addWidget(QLabel("配体/伙伴组名"), 2, 0)
        group_layout.addWidget(self.partner_group_input, 2, 1)
        group_layout.addWidget(QLabel("轨迹快照输出组"), 3, 0)
        group_layout.addWidget(self.snapshot_group_input, 3, 1)
        group_layout.addWidget(QLabel("快照时间点 ns（逗号分隔）"), 4, 0)
        group_layout.addWidget(self.snapshot_times_input, 4, 1)
        group_layout.addWidget(QLabel("PCA 组"), 5, 0)
        group_layout.addWidget(self.pca_group_input, 5, 1)
        group_layout.addWidget(QLabel("B-factor 组"), 6, 0)
        group_layout.addWidget(self.bfactor_group_input, 6, 1)
        left_layout.addWidget(group_group)

        analysis_group = QGroupBox("分析命令设置")
        analysis_layout = QVBoxLayout(analysis_group)

        self.analysis_energy_checkbox = QCheckBox("Energy / 温度 / 压力 / 密度")
        self.analysis_interaction_energy_checkbox = QCheckBox("体系能量项演变（不是结合自由能）")
        self.analysis_complex_rmsd_checkbox = QCheckBox("复合物 RMSD / VRMSD")
        self.analysis_receptor_rmsd_checkbox = QCheckBox("受体 RMSD")
        self.analysis_partner_rmsd_checkbox = QCheckBox("配体/伙伴 RMSD")
        self.analysis_receptor_rmsf_checkbox = QCheckBox("受体 RMSF")
        self.analysis_partner_rmsf_checkbox = QCheckBox("配体/伙伴 RMSF")
        self.analysis_complex_gyrate_checkbox = QCheckBox("复合物 Rg / Gyrate")
        self.analysis_receptor_gyrate_checkbox = QCheckBox("受体 Rg / Gyrate")
        self.analysis_partner_gyrate_checkbox = QCheckBox("配体/伙伴 Rg / Gyrate")
        self.analysis_distance_checkbox = QCheckBox("小分子/伙伴-受体距离演变")
        self.analysis_sasa_complex_checkbox = QCheckBox("复合物 SASA")
        self.analysis_sasa_receptor_checkbox = QCheckBox("受体 SASA")
        self.analysis_sasa_partner_checkbox = QCheckBox("配体/伙伴 SASA")
        self.analysis_buried_sasa_checkbox = QCheckBox("Buried SASA")
        self.analysis_snapshots_checkbox = QCheckBox("轨迹构象快照")
        self.analysis_hbond_num_checkbox = QCheckBox("氢键数量演变")
        self.analysis_hbond_occ_checkbox = QCheckBox("氢键频率/占有率")
        self.analysis_pca_checkbox = QCheckBox("PCA 主成分分析")
        self.analysis_fel_checkbox = QCheckBox("自由能形貌 FEL")
        self.analysis_bfactor_checkbox = QCheckBox("B-Factor")

        for cb in [
            self.analysis_energy_checkbox,
            self.analysis_interaction_energy_checkbox,
            self.analysis_complex_rmsd_checkbox,
            self.analysis_receptor_rmsd_checkbox,
            self.analysis_partner_rmsd_checkbox,
            self.analysis_receptor_rmsf_checkbox,
            self.analysis_partner_rmsf_checkbox,
            self.analysis_complex_gyrate_checkbox,
            self.analysis_receptor_gyrate_checkbox,
            self.analysis_partner_gyrate_checkbox,
            self.analysis_distance_checkbox,
            self.analysis_sasa_complex_checkbox,
            self.analysis_sasa_receptor_checkbox,
            self.analysis_sasa_partner_checkbox,
            self.analysis_buried_sasa_checkbox,
            self.analysis_snapshots_checkbox,
            self.analysis_hbond_num_checkbox,
            self.analysis_hbond_occ_checkbox,
            self.analysis_pca_checkbox,
            self.analysis_fel_checkbox,
            self.analysis_bfactor_checkbox,
        ]:
            cb.setChecked(False)

        self.analysis_energy_checkbox.setChecked(True)
        self.analysis_complex_rmsd_checkbox.setChecked(True)
        self.analysis_receptor_rmsd_checkbox.setChecked(True)
        self.analysis_complex_gyrate_checkbox.setChecked(True)
        self.analysis_hbond_num_checkbox.setChecked(True)

        analysis_layout.addWidget(self.analysis_energy_checkbox)
        self.energy_terms_input = QPlainTextEdit()
        self.energy_terms_input.setPlainText("Potential\nTemperature\nPressure\nDensity\n0")
        self.energy_terms_input.setPlaceholderText("gmx energy 的自动输入，每行一个条目，最后一行通常是 0")
        analysis_layout.addWidget(QLabel("energy 选择项（自动输入）"))
        analysis_layout.addWidget(self.energy_terms_input)

        analysis_layout.addWidget(self.analysis_interaction_energy_checkbox)
        self.interaction_energy_terms_input = QPlainTextEdit()
        self.interaction_energy_terms_input.setPlainText("LJ-(SR)\nCoulomb-(SR)\n0")
        self.interaction_energy_terms_input.setPlaceholderText("这里提取的是 .edr 里已经存在的能量项；若要真正的组间结合能，请先在 mdp 中设置 energygrps。")
        analysis_layout.addWidget(QLabel("相互作用能选择项（自动输入）"))
        analysis_layout.addWidget(self.interaction_energy_terms_input)

        for cb in [
            self.analysis_complex_rmsd_checkbox,
            self.analysis_receptor_rmsd_checkbox,
            self.analysis_partner_rmsd_checkbox,
            self.analysis_receptor_rmsf_checkbox,
            self.analysis_partner_rmsf_checkbox,
            self.analysis_complex_gyrate_checkbox,
            self.analysis_receptor_gyrate_checkbox,
            self.analysis_partner_gyrate_checkbox,
            self.analysis_distance_checkbox,
            self.analysis_sasa_complex_checkbox,
            self.analysis_sasa_receptor_checkbox,
            self.analysis_sasa_partner_checkbox,
            self.analysis_buried_sasa_checkbox,
            self.analysis_snapshots_checkbox,
            self.analysis_hbond_num_checkbox,
            self.analysis_hbond_occ_checkbox,
            self.analysis_pca_checkbox,
            self.analysis_fel_checkbox,
            self.analysis_bfactor_checkbox,
        ]:
            analysis_layout.addWidget(cb)

        self.run_analysis_button = QPushButton("运行所选分析")
        analysis_layout.addWidget(self.run_analysis_button)
        left_layout.addWidget(analysis_group)

        external_group = QGroupBox("外部高级分析模板")
        external_layout = QVBoxLayout(external_group)
        external_info = QLabel(
            "以下功能需要额外工具支持，软件会为当前项目生成可直接修改的模板脚本：\n"
            "• MMPBSA 结合能分析 / 残基贡献：gmx_MMPBSA\n"
            "• 表面电势分布：PDB2PQR + APBS\n"
            "• 结构相互作用图 / 2D 相互作用图：PyMOL / PLIP 等\n"
            "• 表面图、骨架图、轨迹快照图：建议结合 PyMOL / ChimeraX 使用"
        )
        external_info.setWordWrap(True)
        self.external_extensions_status_label = QLabel("扩展状态：检测中...")
        self.external_extensions_status_label.setWordWrap(True)
        self.generate_external_templates_button = QPushButton("生成外部高级分析模板")
        self.generate_extension_installers_button = QPushButton("生成扩展安装脚本")
        self.refresh_extensions_button = QPushButton("刷新扩展检测")
        self.open_external_templates_button = QPushButton("打开外部模板目录")

        self.external_snapshot_input = QLineEdit()
        self.external_snapshot_input.setPlaceholderText(self._translated_block("默认使用：项目目录/analysis/snapshot_0ns.pdb"))
        self.external_snapshot_browse_button = QPushButton("选择快照 PDB")
        self.external_mmpbsa_receptor_id_input = QLineEdit()
        self.external_mmpbsa_partner_id_input = QLineEdit()
        self.inspect_index_button = QPushButton("检查 index 组")
        self.configure_mmpbsa_button = QPushButton("MMPBSA 设置：输入与参数…")
        self.configure_mmpbsa_button.clicked.connect(lambda: endpoint_support.configure(self))

        self.run_external_mmpbsa_button = QPushButton("运行 MMPBSA")
        self.run_external_mmpbsa_ana_button = QPushButton("打开 MMPBSA 分析")
        self.run_external_apbs_button = QPushButton("运行 APBS 电势")
        self.run_external_plip_button = QPushButton("运行 PLIP 相互作用")
        self.run_external_pymol_button = QPushButton("运行 PyMOL 渲染")
        self.open_external_results_button = QPushButton("打开外部结果目录")

        self.extension_only_widgets = [
            self.generate_external_templates_button,
            self.open_external_templates_button,
            self.external_snapshot_input,
            self.external_snapshot_browse_button,
            self.external_mmpbsa_receptor_id_input,
            self.external_mmpbsa_partner_id_input,
            self.inspect_index_button,
            self.configure_mmpbsa_button,
            self.run_external_mmpbsa_button,
            self.run_external_mmpbsa_ana_button,
            self.run_external_apbs_button,
            self.run_external_plip_button,
            self.run_external_pymol_button,
            self.open_external_results_button,
        ]

        external_layout.addWidget(external_info)
        external_layout.addWidget(self.external_extensions_status_label)

        btns = QHBoxLayout()
        btns.addWidget(self.generate_external_templates_button)
        btns.addWidget(self.generate_extension_installers_button)
        btns.addWidget(self.refresh_extensions_button)
        btns.addWidget(self.open_external_templates_button)
        btns.addStretch(1)
        external_layout.addLayout(btns)

        params_form = QGridLayout()
        params_form.addWidget(QLabel("快照 PDB / APBS PQR"), 0, 0)
        params_form.addWidget(self.external_snapshot_input, 0, 1)
        params_form.addWidget(self.external_snapshot_browse_button, 0, 2)
        params_form.addWidget(QLabel("MMPBSA 受体组号"), 1, 0)
        params_form.addWidget(self.external_mmpbsa_receptor_id_input, 1, 1)
        params_form.addWidget(QLabel("MMPBSA 配体/伙伴组号"), 1, 2)
        params_form.addWidget(self.external_mmpbsa_partner_id_input, 1, 3)
        params_form.addWidget(self.inspect_index_button, 2, 0, 1, 2)
        params_form.addWidget(self.configure_mmpbsa_button, 2, 2, 1, 2)
        external_layout.addLayout(params_form)

        run_btns = QGridLayout()
        run_btns.addWidget(self.run_external_mmpbsa_button, 0, 0)
        run_btns.addWidget(self.run_external_mmpbsa_ana_button, 0, 1)
        run_btns.addWidget(self.run_external_apbs_button, 1, 0)
        run_btns.addWidget(self.run_external_plip_button, 1, 1)
        run_btns.addWidget(self.run_external_pymol_button, 2, 0)
        run_btns.addWidget(self.open_external_results_button, 2, 1)
        external_layout.addLayout(run_btns)

        left_layout.addWidget(external_group)
        left_layout.addStretch(1)

        plot_group = QGroupBox("分析结果画图")
        plot_layout = QVBoxLayout(plot_group)
        plot_select_layout = QHBoxLayout()
        self.plot_file_combo = QComboBox()
        self.refresh_plot_files_button = QPushButton("刷新分析文件列表")
        self.plot_selected_button = QPushButton("绘制所选 .xvg")
        self.open_xvg_button = QPushButton("打开已有 .xvg")
        self.save_plot_button = QPushButton("导出当前图片")
        self.result_report_button = QPushButton("生成结果报告…")
        self.result_report_button.clicked.connect(self.open_result_report)
        self.plot_combine_checkbox = QCheckBox("将 complex / protein / ligand 汇总在一张图")
        self.plot_combine_checkbox.setChecked(False)
        plot_select_layout.addWidget(self.plot_file_combo)
        plot_select_layout.addWidget(self.refresh_plot_files_button)
        plot_select_layout.addWidget(self.plot_selected_button)
        plot_select_layout.addWidget(self.open_xvg_button)
        plot_select_layout.addWidget(self.save_plot_button)
        plot_select_layout.addWidget(self.result_report_button)
        self.plot_widget = XvgPlotWidget()
        self.plot_link_checkbox = QCheckBox("左键点击分析曲线时联动轨迹")
        self.plot_link_checkbox.setChecked(True)
        self.plot_link_status_label = QLabel("提示：当横轴是 Time(ps/ns) 时，左键点击曲线会把轨迹跳到对应时间点。")
        self.plot_link_status_label.setWordWrap(True)

        plot_layout.addLayout(plot_select_layout)
        plot_layout.addWidget(self.plot_combine_checkbox)
        plot_layout.addWidget(self.plot_link_checkbox)
        plot_layout.addWidget(self.plot_link_status_label)
        plot_layout.addWidget(self.plot_widget)
        right_layout.addWidget(plot_group)

    def _build_docking_tab(self) -> None:
        _, layout = self._prepare_scrollable_tab(self.docking_tab, min_width=1180)

        intro_group = QGroupBox("Docking PDB → MD 主工作流")
        intro_layout = QVBoxLayout(intro_group)
        self.docking_status_label = QLabel()
        self.docking_status_label.setWordWrap(True)
        intro_text = QLabel(
            "这是当前软件的默认主流程。你只需要导入 docking 后复合物 PDB，确认真实 ligand，软件就会自动完成蛋白清洗、配体参数化、复合物组装，以及后续 MD 前处理与计算。\n"
            "旧的 pdb2gmx / editconf / solvate / genion 分步模式已收纳到“进阶模式”标签页。"
        )
        intro_text.setWordWrap(True)
        intro_layout.addWidget(self.docking_status_label)
        intro_layout.addWidget(intro_text)
        self.molecular_workbench_button = QPushButton("结构修补 / OPM / Vina 对接 / 非对称膜 / 分段平衡…")
        self.molecular_workbench_button.clicked.connect(self.open_molecular_workbench)
        intro_layout.addWidget(self.molecular_workbench_button)
        layout.addWidget(intro_group)

        workflow_group = QGroupBox("工作流参数面板")
        workflow_layout = QGridLayout(workflow_group)
        self.workflow_forcefield_combo = QComboBox()
        self.workflow_forcefield_combo.addItems(["amber99sb-ildn", "amber14sb", "amber19sb", "amber03", "charmm27", "oplsaa"])
        self.workflow_water_combo = QComboBox()
        self.workflow_water_combo.addItems(["spce", "spc", "tip3p", "tip4p"])
        self.workflow_box_type_combo = QComboBox()
        self.workflow_box_type_combo.addItems(["cubic", "dodecahedron", "triclinic"])
        self.workflow_box_distance_input = QLineEdit("1.0")
        self.workflow_dt_input = QLineEdit("0.002")
        self.workflow_temperature_input = QLineEdit("300")
        self.workflow_pressure_input = QLineEdit("1.0")
        self.workflow_em_steps_input = QLineEdit("5000")
        self.workflow_nvt_steps_input = QLineEdit("50000")
        self.workflow_npt_steps_input = QLineEdit("50000")
        self.workflow_md_steps_input = QLineEdit("250000")
        self.workflow_positive_ion_input = QLineEdit("NA")
        self.workflow_negative_ion_input = QLineEdit("CL")
        self.workflow_salt_conc_input = QLineEdit("0.15")
        self.workflow_ion_group_input = QLineEdit("SOL")
        self.workflow_ion_mode_combo = QComboBox()
        self.workflow_ion_mode_combo.addItems(["仅中和", "中和 + 指定盐浓度"])
        self.workflow_use_gpu_checkbox = QCheckBox("启用 GPU 加速（mdrun 使用 GPU 参数）")
        self.workflow_use_gpu_checkbox.setChecked(True)
        self.workflow_apply_button = QPushButton("应用到当前工作流")
        self.workflow_regen_mdps_button = QPushButton("按这些参数重写当前项目 MDP")
        workflow_layout.addWidget(QLabel("力场"), 0, 0)
        workflow_layout.addWidget(self.workflow_forcefield_combo, 0, 1)
        workflow_layout.addWidget(QLabel("水模型"), 0, 2)
        workflow_layout.addWidget(self.workflow_water_combo, 0, 3)
        workflow_layout.addWidget(QLabel("盒子类型"), 1, 0)
        workflow_layout.addWidget(self.workflow_box_type_combo, 1, 1)
        workflow_layout.addWidget(QLabel("盒边距离 (nm)"), 1, 2)
        workflow_layout.addWidget(self.workflow_box_distance_input, 1, 3)
        workflow_layout.addWidget(QLabel("时间步长 dt (ps)"), 2, 0)
        workflow_layout.addWidget(self.workflow_dt_input, 2, 1)
        workflow_layout.addWidget(QLabel("温度 (K)"), 2, 2)
        workflow_layout.addWidget(self.workflow_temperature_input, 2, 3)
        workflow_layout.addWidget(QLabel("压力 (bar)"), 3, 0)
        workflow_layout.addWidget(self.workflow_pressure_input, 3, 1)
        workflow_layout.addWidget(QLabel("EM 步数"), 3, 2)
        workflow_layout.addWidget(self.workflow_em_steps_input, 3, 3)
        workflow_layout.addWidget(QLabel("NVT 步数"), 4, 0)
        workflow_layout.addWidget(self.workflow_nvt_steps_input, 4, 1)
        workflow_layout.addWidget(QLabel("NPT 步数"), 4, 2)
        workflow_layout.addWidget(self.workflow_npt_steps_input, 4, 3)
        workflow_layout.addWidget(QLabel("MD 步数"), 5, 0)
        workflow_layout.addWidget(self.workflow_md_steps_input, 5, 1)
        workflow_layout.addWidget(QLabel("离子模式"), 5, 2)
        workflow_layout.addWidget(self.workflow_ion_mode_combo, 5, 3)
        workflow_layout.addWidget(QLabel("正离子"), 6, 0)
        workflow_layout.addWidget(self.workflow_positive_ion_input, 6, 1)
        workflow_layout.addWidget(QLabel("负离子"), 6, 2)
        workflow_layout.addWidget(self.workflow_negative_ion_input, 6, 3)
        workflow_layout.addWidget(QLabel("genion 选择组"), 7, 0)
        workflow_layout.addWidget(self.workflow_ion_group_input, 7, 1)
        workflow_layout.addWidget(QLabel("盐浓度 (mol/L)"), 7, 2)
        workflow_layout.addWidget(self.workflow_salt_conc_input, 7, 3)
        workflow_layout.addWidget(self.workflow_use_gpu_checkbox, 8, 0, 1, 4)
        workflow_layout.addWidget(self.workflow_apply_button, 9, 2)
        workflow_layout.addWidget(self.workflow_regen_mdps_button, 9, 3)
        workflow_tip = QLabel(self._translated_block("提示：这里修改的是 Docking→MD 主工作流的默认条件。点击“运行 Docking→MD”前会自动使用这些参数，并可重写当前项目的 EM/NVT/NPT/MD 配置。"))
        workflow_tip.setWordWrap(True)
        workflow_layout.addWidget(workflow_tip, 10, 0, 1, 4)
        layout.addWidget(workflow_group)
        self._sync_workflow_panel_from_base()

        file_group = QGroupBox("主操作")
        file_layout = QGridLayout(file_group)
        self.scan_docking_button = QPushButton("扫描当前 Docking PDB")
        self.export_docking_report_button = QPushButton("导出扫描报告 JSON")
        self.generate_docking_plan_button = QPushButton("生成 Docking→MD 命令计划")
        self.open_docking_wizard_button = QPushButton("打开 Docking→MD 参数向导")
        self.apply_docking_ligand_button = QPushButton("确认当前 ligand 选择")
        self.docking_oneclick_button = QPushButton("运行 Docking→MD")
        self.docking_oneclick_button.setMinimumHeight(40)
        self.docking_failure_hint_label = QLabel("运行状态：未开始。")
        self.docking_failure_hint_label.setWordWrap(True)
        docking_global_note = QLabel("提示：当前项目路径、复合物 PDB 和辅助 ligand 文件请直接使用顶部固定的“全局项目输入”区域。")
        docking_global_note.setWordWrap(True)

        file_layout.addWidget(docking_global_note, 0, 0, 1, 4)
        file_layout.addWidget(self.scan_docking_button, 1, 0)
        file_layout.addWidget(self.export_docking_report_button, 1, 1)
        file_layout.addWidget(self.generate_docking_plan_button, 1, 2)
        file_layout.addWidget(self.open_docking_wizard_button, 1, 3)
        file_layout.addWidget(self.apply_docking_ligand_button, 2, 0, 1, 2)
        file_layout.addWidget(self.docking_oneclick_button, 2, 2, 1, 2)
        file_layout.addWidget(self.docking_failure_hint_label, 3, 0, 1, 4)
        layout.addWidget(file_group)

        split = QSplitter(Qt.Vertical)
        split.setChildrenCollapsible(True)
        split.setHandleWidth(8)
        layout.addWidget(split)

        top = QWidget()
        top_layout = QVBoxLayout(top)
        self.docking_scan_table = QTableWidget(0, 7)
        self.docking_scan_table.setHorizontalHeaderLabels(["选择", "类型", "残基名", "残基号", "链", "原子数", "备注"])
        self.docking_scan_table.horizontalHeader().setStretchLastSection(True)
        top_layout.addWidget(QLabel("ATOM/HETATM 组分分类结果（新建流程须明确确认一个 ligand）"))
        top_layout.addWidget(self.docking_scan_table)
        split.addWidget(top)

        bottom = QWidget()
        bottom_layout = QVBoxLayout(bottom)
        self.docking_scan_summary = QPlainTextEdit()
        self.docking_scan_summary.setReadOnly(True)
        self.docking_scan_summary.setPlaceholderText("这里显示扫描摘要、警告和阶段进度。")
        self.docking_plan_preview = QPlainTextEdit()
        self.docking_plan_preview.setReadOnly(True)
        self.docking_plan_preview.setPlaceholderText("生成 Docking→MD 命令计划后，这里会显示建议步骤与命令。")
        bottom_layout.addWidget(QLabel("扫描摘要 / 执行状态"))
        bottom_layout.addWidget(self.docking_scan_summary)
        bottom_layout.addWidget(QLabel("命令计划预览"))
        bottom_layout.addWidget(self.docking_plan_preview)
        split.addWidget(bottom)
        split.setSizes([360, 280])

        self._apply_docking_ui_state()
        self._sync_workflow_panel_from_base()
        self.tabs.setCurrentWidget(self.docking_tab)
        self._reset_docking_stage_list()

    def _build_viewer_tab(self) -> None:
        _, layout = self._prepare_scrollable_tab(self.viewer_tab, min_width=1350)

        top_split = QSplitter(Qt.Horizontal)
        layout.addWidget(top_split)

        controls_scroll = QScrollArea()
        controls_scroll.setWidgetResizable(True)
        controls_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        controls_scroll.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        controls = QWidget()
        controls_layout = QVBoxLayout(controls)
        controls.setMinimumWidth(430)
        controls_scroll.setWidget(controls)
        top_split.addWidget(controls_scroll)

        views_container = QWidget()
        views_layout = QVBoxLayout(views_container)
        top_split.addWidget(views_container)
        top_split.setSizes([470, 1100])

        source_group = QGroupBox("轨迹来源与对比")
        source_layout = QGridLayout(source_group)
        self.viewer_use_current_button = QPushButton("使用当前项目")
        self.viewer_prepare_button = QPushButton("准备播放专用轨迹")
        self.viewer_primary_struct_input = QLineEdit()
        self.viewer_primary_traj_input = QLineEdit()
        self.viewer_primary_struct_browse = QPushButton("结构...")
        self.viewer_primary_traj_browse = QPushButton("轨迹...")
        self.viewer_load_primary_button = QPushButton("加载主视角")

        self.viewer_secondary_struct_input = QLineEdit()
        self.viewer_secondary_traj_input = QLineEdit()
        self.viewer_secondary_struct_browse = QPushButton("结构...")
        self.viewer_secondary_traj_browse = QPushButton("轨迹...")
        self.viewer_load_secondary_button = QPushButton("加载对比视角")
        self.viewer_sync_checkbox = QCheckBox("双视角同步播放 / 适合 apo-holo 或双轨迹比较")
        self.viewer_sync_checkbox.setChecked(True)
        self.viewer_sync_camera_checkbox = QCheckBox("同步相机（主视角 → 对比视角）")
        self.viewer_sync_camera_checkbox.setChecked(True)
        self.viewer_asset_status_label = QLabel()
        self.viewer_asset_status_label.setWordWrap(True)
        self.viewer_refresh_assets_button = QPushButton("刷新 NGL 资源状态")
        self.viewer_write_download_script_button = QPushButton("生成 NGL 下载脚本")

        source_layout.addWidget(self.viewer_use_current_button, 0, 0)
        source_layout.addWidget(self.viewer_prepare_button, 0, 1, 1, 2)
        source_layout.addWidget(QLabel("主视角结构"), 1, 0)
        source_layout.addWidget(self.viewer_primary_struct_input, 1, 1)
        source_layout.addWidget(self.viewer_primary_struct_browse, 1, 2)
        source_layout.addWidget(QLabel("主视角轨迹"), 2, 0)
        source_layout.addWidget(self.viewer_primary_traj_input, 2, 1)
        source_layout.addWidget(self.viewer_primary_traj_browse, 2, 2)
        source_layout.addWidget(self.viewer_load_primary_button, 3, 0, 1, 3)

        source_layout.addWidget(QLabel("对比视角结构"), 4, 0)
        source_layout.addWidget(self.viewer_secondary_struct_input, 4, 1)
        source_layout.addWidget(self.viewer_secondary_struct_browse, 4, 2)
        source_layout.addWidget(QLabel("对比视角轨迹"), 5, 0)
        source_layout.addWidget(self.viewer_secondary_traj_input, 5, 1)
        source_layout.addWidget(self.viewer_secondary_traj_browse, 5, 2)
        source_layout.addWidget(self.viewer_load_secondary_button, 6, 0, 1, 3)
        source_layout.addWidget(self.viewer_sync_checkbox, 7, 0, 1, 3)
        source_layout.addWidget(self.viewer_sync_camera_checkbox, 8, 0, 1, 3)
        source_layout.addWidget(self.viewer_asset_status_label, 9, 0, 1, 3)
        source_layout.addWidget(self.viewer_refresh_assets_button, 10, 0)
        source_layout.addWidget(self.viewer_write_download_script_button, 10, 1, 1, 2)
        controls_layout.addWidget(source_group)

        style_group = QGroupBox("显示与播放")
        style_layout = QGridLayout(style_group)
        self.viewer_ligand_name_input = QLineEdit("LIG")
        self.viewer_protein_style_combo = QComboBox()
        self.viewer_protein_style_combo.addItems(["cartoon", "backbone", "surface"])
        self.viewer_ligand_style_combo = QComboBox()
        self.viewer_ligand_style_combo.addItems(["sticks", "ball+stick", "spacefill"])
        self.viewer_show_pocket_checkbox = QCheckBox("显示口袋邻域（5 Å）")
        self.viewer_show_pocket_checkbox.setChecked(True)
        self.viewer_show_protein_checkbox = QCheckBox("显示蛋白")
        self.viewer_show_protein_checkbox.setChecked(True)
        self.viewer_show_ligand_checkbox = QCheckBox("显示配体")
        self.viewer_show_ligand_checkbox.setChecked(True)
        self.viewer_show_water_checkbox = QCheckBox("显示溶剂")
        self.viewer_show_water_checkbox.setChecked(False)
        self.viewer_show_ion_checkbox = QCheckBox("显示离子")
        self.viewer_show_ion_checkbox.setChecked(False)
        self.viewer_show_membrane_checkbox = QCheckBox("显示膜/脂质")
        self.viewer_show_membrane_checkbox.setChecked(True)
        self.viewer_show_membrane_checkbox.setToolTip("需要载入包含脂质原子的结构和播放缓存；‘显示溶剂’只控制水。")
        self.viewer_membrane_style_combo = QComboBox()
        self.viewer_membrane_style_combo.addItems(['line','sticks','spacefill'])
        self.viewer_fit_system_button = QPushButton("显示完整体系（蛋白＋膜）")
        self.viewer_focus_button = QPushButton("聚焦配体/口袋")
        self.viewer_style_apply_button = QPushButton("应用表示方式")
        self.viewer_sync_camera_now_button = QPushButton("立即同步相机")
        self.viewer_prev_button = QPushButton("上一帧")
        self.viewer_play_button = QPushButton("播放")
        self.viewer_next_button = QPushButton("下一帧")
        self.viewer_speed_combo = QComboBox()
        self.viewer_speed_combo.addItems(["0.25x", "0.5x", "1x", "2x", "4x"])
        self.viewer_speed_combo.setCurrentText("1x")
        self.viewer_frame_slider = QSlider(Qt.Horizontal)
        self.viewer_frame_slider.setMinimum(0)
        self.viewer_frame_slider.setMaximum(0)
        self.viewer_time_label = QLabel("Frame 0 / 0 | 0.000 ns")
        self.viewer_jump_input = QLineEdit("0.0")
        self.viewer_jump_button = QPushButton("跳转到时间(ns)")

        style_layout.addWidget(QLabel("配体残基名（可空）"), 0, 0)
        style_layout.addWidget(self.viewer_ligand_name_input, 0, 1)
        style_layout.addWidget(QLabel("蛋白表示"), 1, 0)
        style_layout.addWidget(self.viewer_protein_style_combo, 1, 1)
        style_layout.addWidget(QLabel("配体表示"), 2, 0)
        style_layout.addWidget(self.viewer_ligand_style_combo, 2, 1)
        style_layout.addWidget(self.viewer_show_pocket_checkbox, 3, 0, 1, 3)
        style_layout.addWidget(self.viewer_show_protein_checkbox, 4, 0)
        style_layout.addWidget(self.viewer_show_ligand_checkbox, 4, 1)
        style_layout.addWidget(self.viewer_show_water_checkbox, 5, 0)
        style_layout.addWidget(self.viewer_show_ion_checkbox, 5, 1)
        style_layout.addWidget(self.viewer_show_membrane_checkbox, 5, 2)
        style_layout.addWidget(self.viewer_focus_button, 6, 0)
        style_layout.addWidget(self.viewer_style_apply_button, 6, 1)
        style_layout.addWidget(self.viewer_sync_camera_now_button, 6, 2)
        style_layout.addWidget(self.viewer_prev_button, 7, 0)
        style_layout.addWidget(self.viewer_play_button, 7, 1)
        style_layout.addWidget(self.viewer_next_button, 7, 2)
        style_layout.addWidget(QLabel("播放速度"), 8, 0)
        style_layout.addWidget(self.viewer_speed_combo, 8, 1)
        style_layout.addWidget(self.viewer_frame_slider, 9, 0, 1, 3)
        style_layout.addWidget(self.viewer_time_label, 10, 0, 1, 3)
        style_layout.addWidget(self.viewer_jump_input, 11, 0, 1, 2)
        style_layout.addWidget(self.viewer_jump_button, 11, 2)
        style_layout.addWidget(QLabel('膜/脂质表示'),12,0)
        style_layout.addWidget(self.viewer_membrane_style_combo,12,1,1,2)
        style_layout.addWidget(self.viewer_fit_system_button,13,0,1,3)
        controls_layout.addWidget(style_group)

        analysis_group = QGroupBox("当前帧结构信息")
        analysis_layout = QVBoxLayout(analysis_group)
        self.viewer_analyze_button = QPushButton("分析当前帧：距离 / 邻近残基 / 氢键")
        self.viewer_compare_button = QPushButton("比较当前双视角：差异口袋 / 氢键")
        self.viewer_distance_label = QLabel("当前帧距离：未分析")
        self.viewer_neighbor_text = QPlainTextEdit()
        self.viewer_neighbor_text.setReadOnly(True)
        self.viewer_neighbor_text.setPlaceholderText("口袋邻近残基将在这里显示")
        self.viewer_hbond_text = QPlainTextEdit()
        self.viewer_hbond_text.setReadOnly(True)
        self.viewer_hbond_text.setPlaceholderText("当前帧近似氢键信息将在这里显示")
        self.viewer_compare_text = QPlainTextEdit()
        self.viewer_compare_text.setReadOnly(True)
        self.viewer_compare_text.setPlaceholderText("双视角差异比较结果将在这里显示")
        analysis_layout.addWidget(self.viewer_analyze_button)
        analysis_layout.addWidget(self.viewer_compare_button)
        analysis_layout.addWidget(self.viewer_distance_label)
        analysis_layout.addWidget(QLabel("口袋邻近残基"))
        analysis_layout.addWidget(self.viewer_neighbor_text)
        analysis_layout.addWidget(QLabel("近似氢键（重原子启发式）"))
        analysis_layout.addWidget(self.viewer_hbond_text)
        analysis_layout.addWidget(QLabel("双视角差异总结"))
        analysis_layout.addWidget(self.viewer_compare_text)
        controls_layout.addWidget(analysis_group)

        export_group = QGroupBox("截图 / 导出")
        export_layout = QGridLayout(export_group)
        self.viewer_screenshot_button = QPushButton("PNG 截图")
        self.viewer_export_button = QPushButton("导出 mp4 / gif")
        self.viewer_export_format_combo = QComboBox()
        self.viewer_export_format_combo.addItems(["gif", "mp4"])
        self.viewer_export_stride_input = QLineEdit("5")
        export_layout.addWidget(self.viewer_screenshot_button, 0, 0)
        export_layout.addWidget(self.viewer_export_button, 0, 1)
        export_layout.addWidget(QLabel("格式"), 1, 0)
        export_layout.addWidget(self.viewer_export_format_combo, 1, 1)
        export_layout.addWidget(QLabel("帧步长"), 2, 0)
        export_layout.addWidget(self.viewer_export_stride_input, 2, 1)
        controls_layout.addWidget(export_group)
        controls_layout.addStretch(1)

        self.viewer_views_splitter = QSplitter(Qt.Horizontal)
        self.viewer_views_splitter.setChildrenCollapsible(True)
        self.viewer_views_splitter.setHandleWidth(8)
        self.viewer_views_container = self.viewer_views_splitter
        views_layout.addWidget(self.viewer_views_splitter)
        if WEBENGINE_AVAILABLE:
            self.viewer_primary_web = QWebEngineView()
            self.viewer_secondary_web = QWebEngineView()
            self.viewer_views_splitter.addWidget(self.viewer_primary_web)
            self.viewer_views_splitter.addWidget(self.viewer_secondary_web)
            self.viewer_views_splitter.setSizes([720, 720])
            self.viewer_primary_web_loaded = False
            self.viewer_secondary_web_loaded = False
            self.viewer_primary_web.loadFinished.connect(lambda ok: setattr(self, "viewer_primary_web_loaded", bool(ok)))
            self.viewer_secondary_web.loadFinished.connect(lambda ok: setattr(self, "viewer_secondary_web_loaded", bool(ok)))
        else:
            self.viewer_primary_web = None
            self.viewer_secondary_web = None
            msg = QLabel("当前环境缺少 PySide6.QtWebEngineWidgets，无法启用内置 3D 轨迹播放器。\n你仍可继续使用计算与分析功能。")
            msg.setWordWrap(True)
            views_layout.addWidget(msg)

        self._refresh_viewer_asset_status()
    def _viewer_assets_dir(self) -> Path:
        return Path(__file__).resolve().parent / "czy_viewer_assets"

    def _viewer_local_ngl_path(self) -> Path:
        return self._viewer_assets_dir() / "ngl.js"

    def _viewer_cdn_ngl_url(self) -> str:
        return "https://cdn.jsdelivr.net/npm/ngl@2.0.0-dev.39/dist/ngl.js"

    def _viewer_ngl_url(self) -> str:
        local = self._viewer_local_ngl_path()
        if local.exists():
            return local.resolve().as_uri()
        return self._viewer_cdn_ngl_url()

    def _refresh_viewer_asset_status(self) -> None:
        if not hasattr(self, 'viewer_asset_status_label'):
            return
        local = self._viewer_local_ngl_path()
        if local.exists():
            self.viewer_asset_status_label.setText(self._translated_block(f"NGL 资源：已找到本地离线文件\n{local}"))
        else:
            self.viewer_asset_status_label.setText(
                self._translated_block(
                    "NGL 资源：当前未找到本地 ngl.js。主程序仍可打开；若网络不可用，3D 轨迹页会提示缺少前端资源。\n"
                    f"建议放置到：{local}"
                )
            )

    def write_viewer_ngl_download_script(self) -> None:
        target_dir = self._viewer_assets_dir()
        script_path = self._current_project_path_or_home() / 'analysis' / "get_ngl_js.sh"
        script_path.parent.mkdir(parents=True, exist_ok=True)
        local_target = self._viewer_local_ngl_path()
        script = f"""#!/usr/bin/env bash
set -euo pipefail
TARGET_DIR=\"{target_dir}\"
TARGET_FILE=\"{local_target}\"
mkdir -p \"$TARGET_DIR\"
URLS=(
  \"https://cdn.jsdelivr.net/npm/ngl@2.0.0-dev.39/dist/ngl.js\"
  \"https://unpkg.com/ngl@2.0.0-dev.39/dist/ngl.js\"
)
for url in \"${{URLS[@]}}\"; do
  echo \"Trying: $url\"
  if command -v curl >/dev/null 2>&1; then
    if curl -L --fail \"$url\" -o \"$TARGET_FILE\"; then
      echo \"Saved to $TARGET_FILE\"
      exit 0
    fi
  fi
  if command -v wget >/dev/null 2>&1; then
    if wget -O \"$TARGET_FILE\" \"$url\"; then
      echo \"Saved to $TARGET_FILE\"
      exit 0
    fi
  fi
done
echo \"Failed to download ngl.js.\"
exit 1
"""
        script_path.write_text(script, encoding='utf-8')
        try:
            script_path.chmod(0o755)
        except Exception:
            pass
        self.append_log(f"[INFO] 已生成 NGL 下载脚本：{script_path}\n")
        QMessageBox.information(self, APP_NAME, f"已生成脚本：\n{script_path}\n\n运行后会把官方 ngl.js 下载到：\n{local_target}")
        self._refresh_viewer_asset_status()

    def _viewer_html_template(self) -> str:
        html = '''<!DOCTYPE html>
<html>
<head>
  <meta charset="utf-8">
  <style>
    html, body, #viewport { margin: 0; width: 100%; height: 100%; overflow: hidden; background: white; }
    #status { position: absolute; top: 8px; left: 8px; z-index: 10; background: rgba(255,255,255,0.88); padding: 4px 8px; border-radius: 6px; font: 12px sans-serif; max-width: 70%; white-space: pre-line; }
  </style>
  <script src="__NGL_SRC__"></script>
</head>
<body>
<div id="viewport"></div>
<div id="status">轨迹查看器初始化中...</div>
<script>
(function(){
  function setStatus(msg){
    var el = document.getElementById('status');
    if (el) el.innerText = msg;
  }
  if (typeof NGL === 'undefined') {
    setStatus('NGL 前端资源未加载。');
    window.CZYViewer = {
      loadFrameSet: function(){ return false; },
      loadStructureOnly: function(){ return false; },
      loadSystem: function(){ return false; },
      setFrame: function(){ return false; },
      focusLigand: function(){ return false; },
      setStyles: function(){ return false; },
      setVisibility: function(){ return false; },
      getState: function(){ return { loaded: false, nframes: 0, frame: 0 }; },
      clearAnalysisOverlays: function(){ return false; },
      updateAnalysisOverlays: function(){ return false; },
      getCameraOrientation: function(){ return null; },
      setCameraOrientation: function(){ return false; }
    };
    window.CZYViewerReady = true;
    return;
  }
  var stage = new NGL.Stage('viewport', { backgroundColor: 'white' });
  window.addEventListener('resize', function(){ stage.handleResize(); }, false);
  var component = null;
  var frameUrls = [];
  var currentFrame = 0;
  var frameLoadToken = 0;
  var proteinStyle = 'cartoon';
  var ligandStyle = 'ball+stick';
  var showPocket = true;
  var renderedFrame = -1;
  var analysisReps = [];
  var analysisComponents = [];
  var overlayContacts = 0;
  var showProtein = true;
  var showLigand = true;
  var showWater = false;
  var showIon = false;
  var showMembrane = true;
  var membraneStyle = 'line';
  var membraneAtomCount = 0;
  var membraneRepresentationCount = 0;
  var membranePlaneSele = "[DUM]";
  var membranePlaneAtomCount = 0;
  var membranePlaneRepresentationCount = 0;
  var membraneSele = __MEMBRANE_SELECTION__;
  var waterSele = 'water or [HOH] or [WAT] or [SOL] or [TIP3] or [TIP3P] or [TIP4] or [TIP4P] or [SPC] or [SPCE] or [H2O]';
  var ionSele = 'ion or [NA] or [CL] or [K] or [CA] or [MG] or [ZN] or [MN] or [FE] or [CU] or [CO] or [NI] or [CD] or [HG] or [CS] or [RB] or [LI] or [SR] or [BA] or [IOD] or [BR] or [F]';
  var defaultLigandSele = 'not polymer and not (' + waterSele + ') and not (' + ionSele + ') and not (' + membraneSele + ') and not saccharide and not [DUM]';
  var ligandSele = defaultLigandSele;

  function currentState(){
    return {
      loaded: !!component,
      renderedFrame: renderedFrame,
      busy: stage.tasks.count > 0,
      atomCount: component ? component.structure.atomStore.count : 0,
      overlayGroups: analysisReps.length,
      overlayContacts: overlayContacts,
      nframes: frameUrls.length || (component ? 1 : 0),
      frame: currentFrame,
      proteinStyle: proteinStyle,
      ligandStyle: ligandStyle,
      showPocket: showPocket,
      showProtein: showProtein,
      showLigand: showLigand,
      showWater: showWater,
      showIon: showIon,
      showMembrane: showMembrane,
      membraneStyle: membraneStyle,
      membraneAtomCount: membraneAtomCount,
      membraneRepresentationCount: membraneRepresentationCount,
      membranePlaneAtomCount: component ? membranePlaneAtomCount : 0,
      membranePlaneRepresentationCount: membranePlaneRepresentationCount
    };
  }

  function applyRepresentations(){
    if (!component) return;
    clearAnalysisOverlays();
    try { component.removeAllRepresentations(); } catch (e) {}
    membraneRepresentationCount = 0;
    membranePlaneRepresentationCount = 0;
    if (showProtein) {
      if (proteinStyle === 'surface') {
        component.addRepresentation('surface', { sele: 'protein', opacity: 0.7, colorScheme: 'chainname' });
      } else if (proteinStyle === 'backbone') {
        component.addRepresentation('backbone', { sele: 'protein', colorScheme: 'chainname' });
      } else {
        component.addRepresentation('cartoon', { sele: 'protein', colorScheme: 'chainname' });
      }
    }
    if (showLigand) {
      if (ligandStyle === 'spacefill') {
        component.addRepresentation('spacefill', { sele: ligandSele, color: 'yellow' });
      } else if (ligandStyle === 'sticks') {
        component.addRepresentation('licorice', { sele: ligandSele, color: 'yellow', multipleBond: true });
      } else {
        component.addRepresentation('ball+stick', { sele: ligandSele, color: 'yellow', multipleBond: true });
      }
    }
    if (showWater) {
      component.addRepresentation('line', { sele: waterSele, colorValue: 0xcc3333 });
    }
    if (showIon) {
      component.addRepresentation('spacefill', { sele: ionSele, radiusScale: 0.45, colorScheme: 'element' });
    }
    if (showMembrane && membraneAtomCount > 0) {
      var kind = membraneStyle === 'sticks' ? 'licorice' : membraneStyle === 'spacefill' ? 'spacefill' : 'line';
      component.addRepresentation(kind, { name:'Membrane lipids', sele:'(' + membraneSele + ') and not hydrogen', colorValue:0x4cb5c8, radiusScale:0.35, opacity:0.85 });
      component.addRepresentation('spacefill', { name:'Lipid phosphorus', sele:'(' + membraneSele + ') and _P', colorValue:0xeba43c, radiusScale:0.45 });
      component.addRepresentation('spacefill', { name:'Cholesterol oxygen', sele:'([CHL] or [CHOL] or [CLR] or [CHL1]) and _O', colorValue:0x79a647, radiusScale:0.5 });
      membraneRepresentationCount = 3;
    }
    if (showMembrane && membranePlaneAtomCount > 0) {
      component.addRepresentation('spacefill', { name:'OPM boundary markers', sele:membranePlaneSele, color:'#2593c2', radiusType:'size', radius:0.65, opacity:0.8 });
      membranePlaneRepresentationCount = 1;
    }
    if (showPocket && showProtein && showLigand) {
      try { var near = component.structure.getAtomSetWithinSelection(new NGL.Selection(ligandSele), 5); var nearResidues = component.structure.getAtomSetWithinGroup(near); component.addRepresentation('licorice', { sele: 'protein and (' + nearResidues.toSeleString() + ')', colorValue: 0x66ccff }); } catch (e) {}
    }
  }

  async function loadSingleStructure(url, ligandName, statusText){
    renderedFrame = -1;
    clearAnalysisOverlays();
    stage.removeAllComponents();
    component = null;
    var oldComponent = null;
    var loaded = await stage.loadFile(url, { defaultRepresentation: false });
    component = loaded;
    membraneAtomCount = component.structure.getAtomSet(new NGL.Selection(membraneSele)).getSize();
    membranePlaneAtomCount = component.structure.getAtomSet(new NGL.Selection(membranePlaneSele)).getSize();
    ligandSele = ligandName ? ('[' + ligandName + ']') : defaultLigandSele;
    applyRepresentations();
    if (showMembrane && (membraneAtomCount || membranePlaneAtomCount)) fitSystem();
    else { try { component.autoView('protein or (' + ligandSele + ')'); } catch (e) { try { component.autoView(); } catch (e2) {} } }
    if (oldComponent && oldComponent !== component) { try { stage.removeComponent(oldComponent); } catch (e) { try { oldComponent.dispose(); } catch (e2) {} } }
    currentFrame = 0;
    setStatus((statusText || '已加载静态结构') + ' | 脂质原子 ' + membraneAtomCount + ' | 膜平面标记 ' + membranePlaneAtomCount + ((membraneAtomCount || membranePlaneAtomCount) ? '' : '（当前文件没有膜或平面标记）'));
    await settleFrame(0);
    return currentState();
  }

  async function loadFrameSet(frameUrlList, ligandName, statusText){
    frameUrls = Array.isArray(frameUrlList) ? frameUrlList : [];
    ligandSele = ligandName ? ('[' + ligandName + ']') : defaultLigandSele;
    currentFrame = 0;
    if (!frameUrls.length) {
      component = null;
      stage.removeAllComponents();
      setStatus(statusText || '未找到帧集');
      return currentState();
    }
    await loadSingleStructure(frameUrls[0], ligandName, statusText || ('已加载帧集，共 ' + frameUrls.length + ' 帧'));
    return currentState();
  }

  async function loadStructureOnly(structureUrl, ligandName, statusText){
    frameUrls = [];
    await loadSingleStructure(structureUrl, ligandName, statusText || '已加载静态结构');
    return currentState();
  }

  async function loadSystem(structureUrl, trajUrl, ligandName){
    return loadStructureOnly(structureUrl, ligandName, '已加载静态结构（未直接使用 XTC）');
  }

  async function setFrame(i){
    if (!frameUrls.length) {
      setStatus('静态结构模式');
      return currentState();
    }
    if (i < 0) i = 0;
    if (i >= frameUrls.length) i = frameUrls.length - 1;
    currentFrame = i;
    renderedFrame = -1;
    clearAnalysisOverlays();
    var token = ++frameLoadToken;
    var oldComponent = component;
    var loaded = await stage.loadFile(frameUrls[currentFrame], { defaultRepresentation: false });
    if (token !== frameLoadToken) { try { stage.removeComponent(loaded); } catch (e) { try { loaded.dispose(); } catch (e2) {} } return currentState(); }
    component = loaded;
    membraneAtomCount = component.structure.getAtomSet(new NGL.Selection(membraneSele)).getSize();
    applyRepresentations();
    if (oldComponent && oldComponent !== component) { try { stage.removeComponent(oldComponent); } catch (e) { try { oldComponent.dispose(); } catch (e2) {} } }
    setStatus('Frame ' + currentFrame + ' / ' + Math.max(0, frameUrls.length - 1));
    await settleFrame(currentFrame);
    return currentState();
  }

  function focusLigand(){
    if (!component) return false;
    try { component.autoView(ligandSele); return true; }
    catch (e) { try { component.autoView('protein'); return true; } catch (e2) { return false; } }
  }
  function fitSystem(){
    if (!component) return false;
    var sele = 'protein or (' + ligandSele + ')';
    if (showMembrane) sele += ' or (' + membraneSele + ') or (' + membranePlaneSele + ')';
    component.autoView(sele);
    return true;
  }

  function setStyles(pStyle, lStyle, pocket){
    proteinStyle = pStyle || proteinStyle;
    ligandStyle = lStyle || ligandStyle;
    showPocket = !!pocket;
    applyRepresentations();
    return true;
  }

  function setVisibility(opts){
    opts = opts || {};
    if (typeof opts.showProtein === 'boolean') showProtein = opts.showProtein;
    if (typeof opts.showLigand === 'boolean') showLigand = opts.showLigand;
    if (typeof opts.showWater === 'boolean') showWater = opts.showWater;
    if (typeof opts.showIon === 'boolean') showIon = opts.showIon;
    if (typeof opts.showMembrane === 'boolean') showMembrane = opts.showMembrane;
    if (typeof opts.membraneStyle === 'string') membraneStyle = opts.membraneStyle;
    applyRepresentations();
    return true;
  }

  function getState(){ return currentState(); }
  async function settleFrame(frame){
    await new Promise(function(resolve){ stage.tasks.onZeroOnce(resolve); });
    await new Promise(function(resolve){ requestAnimationFrame(function(){ requestAnimationFrame(resolve); }); });
    renderedFrame = frame;
  }
  function clearAnalysisOverlays(){
    analysisReps.forEach(function(item){ try { item.owner.removeRepresentation(item.repr); } catch(e) {} });
    analysisComponents.forEach(function(item){ try { stage.removeComponent(item); } catch(e) {} });
    analysisReps = []; analysisComponents = []; overlayContacts = 0;
    return true;
  }
  function updateAnalysisOverlays(payload){
    clearAnalysisOverlays();
    if (!component) return false;
    payload = payload || {};
    (payload.groups || []).forEach(function(group){
      var ids = (group.atomIndices || []).filter(function(i){ return Number.isInteger(i) && i >= 0 && i < component.structure.atomStore.count; });
      if (!ids.length) return;
      var repr = component.addRepresentation('licorice', { sele: '@' + ids.join(','), colorValue: group.colorValue || 0x00ffff, radiusScale: 1.4 });
      analysisReps.push({owner: component, repr: repr});
    });
    var shape = new NGL.Shape('Analysis distance candidates');
    (payload.hbonds || []).forEach(function(pair, i){
      if (!Array.isArray(pair.from) || !Array.isArray(pair.to) || pair.from.length !== 3 || pair.to.length !== 3) return;
      if (!pair.from.concat(pair.to).every(Number.isFinite)) return;
      if (pair.from.every(function(v,j){ return v === pair.to[j]; })) return;
      shape.addCylinder(pair.from, pair.to, pair.color || [1,0.2,0.8], pair.radius || 0.12, 'candidate ' + i);
      overlayContacts++;
    });
    if (overlayContacts) {
      var comp = stage.addComponentFromObject(shape);
      comp.addRepresentation('buffer'); analysisComponents.push(comp);
    }
    return currentState();
  }
  function getCameraOrientation(){ try { return Array.from(stage.viewerControls.getOrientation().elements); } catch (e) { return null; } }
  function setCameraOrientation(orientation){ try { var values = Array.isArray(orientation) ? orientation : (orientation ? orientation.elements : null); if (!values || values.length !== 16) return false; var matrix = stage.viewerControls.getOrientation(); matrix.fromArray(values); stage.viewerControls.orient(matrix); return true; } catch (e) { return false; } }

  window.CZYViewer = {
    loadFrameSet: loadFrameSet,
    loadStructureOnly: loadStructureOnly,
    loadSystem: loadSystem,
    setFrame: setFrame,
    focusLigand: focusLigand,
    fitSystem: fitSystem,
    setStyles: setStyles,
    setVisibility: setVisibility,
    getState: getState,
    clearAnalysisOverlays: clearAnalysisOverlays,
    updateAnalysisOverlays: updateAnalysisOverlays,
    getCameraOrientation: getCameraOrientation,
    setCameraOrientation: setCameraOrientation
  };
  window.CZYViewerReady = true;
  setStatus('轨迹查看器就绪');
})();
</script>
</body>
</html>
'''
        from czy_docking_pipeline_module import LIPID_NAMES
        selection='('+' or '.join('['+n+']' for n in sorted(LIPID_NAMES))+') and not protein'
        return html.replace('__NGL_SRC__', self._viewer_ngl_url()).replace('__MEMBRANE_SELECTION__',json.dumps(selection))

    def _viewer_load_html(self, webview) -> None:
        if webview is None:
            return
        base = QUrl.fromLocalFile(str(Path(__file__).resolve().parent) + os.sep)
        webview.setHtml(self._viewer_html_template(), base)

    def _choose_viewer_file(self, target: QLineEdit, title: str, filter_text: str) -> None:
        start_dir = str(self._current_project_path_or_home())
        path, _ = QFileDialog.getOpenFileName(self, title, start_dir, filter_text)
        if path:
            target.setText(path)

    def _current_project_path_or_home(self) -> Path:
        raw = self.project_path_input.text().strip()
        if raw:
            return Path(raw).expanduser()
        return Path.home()

    def _viewer_resolve_input_path(self, raw: str) -> Optional[Path]:
        raw = (raw or '').strip()
        if not raw:
            return None
        path = Path(raw).expanduser()
        if not path.is_absolute():
            path = self._current_project_path_or_home() / path
        try:
            return path.resolve()
        except Exception:
            return path

    def _viewer_webview(self, slot: str):
        return self.viewer_primary_web if slot == 'primary' else self.viewer_secondary_web


    def _viewer_frame_manifest_path(self, base_dir: Optional[Path] = None) -> Path:
        if base_dir is None:
            base_dir = self._current_project_path_or_home() / 'analysis'
        return base_dir / 'playback_frames_manifest.json'

    def _viewer_selection_string(self) -> str:
        ligand_name = self.viewer_ligand_name_input.text().strip()
        return f"protein or {ligand_name}" if ligand_name else "protein or ligand"

    def _viewer_slot_frame_files(self, slot: str) -> List[Path]:
        return self.viewer_frame_files_primary if slot == 'primary' else self.viewer_frame_files_secondary

    def _viewer_slot_frame_times(self, slot: str) -> List[float]:
        return self.viewer_frame_times_ps_primary if slot == 'primary' else self.viewer_frame_times_ps_secondary

    def _viewer_load_frame_manifest(self, slot: str, structure_path: Optional[Path]) -> bool:
        analysis_dir = (structure_path.parent if structure_path is not None else (self._current_project_path_or_home() / 'analysis'))
        manifest_path = self._viewer_frame_manifest_path(analysis_dir)
        files: List[Path] = []
        times: List[float] = []
        if manifest_path.exists():
            try:
                data = json.loads(manifest_path.read_text(encoding='utf-8'))
                for rel in data.get('frame_files', []):
                    frame_path = (analysis_dir / rel).resolve()
                    if not frame_path.is_file(): raise ValueError('帧文件缺失：'+str(frame_path))
                    files.append(frame_path)
                times = [float(x) for x in data.get('times_ps', [])]
                if len(files)!=len(times) or any(not math.isfinite(t) for t in times) or any(a>b for a,b in zip(times,times[1:])):
                    raise ValueError('帧清单与实际时间数量不符，或时间无效/倒序')
            except Exception as exc:
                files=[];times=[]
                self.append_log(f"[WARN] 读取 viewer 帧清单失败：{exc}\n")
        if slot == 'primary':
            self.viewer_frame_files_primary = files
            self.viewer_frame_times_ps_primary = times
        else:
            self.viewer_frame_files_secondary = files
            self.viewer_frame_times_ps_secondary = times
        return bool(files)

    def _viewer_apply_static_or_cached_view(self, slot: str, structure: Path, traj: Optional[Path]) -> None:
        ligand_name = self.viewer_ligand_name_input.text().strip()
        self._ensure_viewer_webview_loaded(slot)
        has_manifest = self._viewer_load_frame_manifest(slot, structure)
        webview = self._viewer_webview(slot)
        if has_manifest:
            files = self._viewer_slot_frame_files(slot)
            times = self._viewer_slot_frame_times(slot)
            status_text = f"已加载帧集，共 {len(files)} 帧"
            frame_uris = [p.as_uri() for p in files]
            js = "window.CZYViewer.loadFrameSet(%s, %s, %s)" % (
                json.dumps(frame_uris), json.dumps(ligand_name), json.dumps(status_text)
            )
            self._viewer_run_js(webview, js)
            total_ps = times[-1] if times else 0.0
            if slot == 'primary':
                self.viewer_loaded_primary = True
                self.viewer_frame_count_primary = len(files)
                self.viewer_total_time_ps_primary = total_ps
                self.viewer_current_frame = 0
                self.viewer_frame_slider.setMaximum(max(0, len(files) - 1))
                self._update_viewer_time_label()
            else:
                self.viewer_loaded_secondary = True
                self.viewer_frame_count_secondary = len(files)
                self.viewer_total_time_ps_secondary = total_ps
                self.viewer_current_frame_secondary = 0
            self.append_log(f"[INFO] 轨迹查看器已加载 {slot} 视角帧集：{len(files)} 帧\n")
        else:
            status_text = '已加载静态结构（未找到预生成帧集）'
            js = "window.CZYViewer.loadStructureOnly(%s, %s, %s)" % (
                json.dumps(structure.as_uri()), json.dumps(ligand_name), json.dumps(status_text)
            )
            self._viewer_run_js(webview, js)
            if slot == 'primary':
                self.viewer_loaded_primary = True
                self.viewer_frame_count_primary = 1
                self.viewer_total_time_ps_primary = self._probe_trajectory_total_time_ps(traj) if traj and traj.exists() else 0.0
                self.viewer_current_frame = 0
                self.viewer_frame_slider.setMaximum(0)
                self._update_viewer_time_label()
            else:
                self.viewer_loaded_secondary = True
                self.viewer_frame_count_secondary = 1
                self.viewer_total_time_ps_secondary = self._probe_trajectory_total_time_ps(traj) if traj and traj.exists() else 0.0
                self.viewer_current_frame_secondary = 0
            self.append_log(f"[INFO] 轨迹查看器已加载 {slot} 静态结构；未找到帧集。\n")
        self.viewer_apply_styles()


    def fill_viewer_from_current_project(self) -> None:
        project = self._current_project_path_or_home()
        analysis_dir = project / 'analysis'
        latest = endpoint_support.read_json(analysis_dir / 'playback_latest.json')
        if latest and Path(latest.get('structure','')).is_file() and Path(latest.get('trajectory','')).is_file():
            self.viewer_primary_struct_input.setText(latest['structure'])
            self.viewer_primary_traj_input.setText(latest['trajectory'])
            return
        struct = analysis_dir / 'playback_start.pdb'
        traj = analysis_dir / 'playback.xtc'
        if not struct.exists():
            struct = project / 'md.gro'
        if not traj.exists():
            traj = project / 'md.xtc'
        self.viewer_primary_struct_input.setText(str(struct))
        self.viewer_primary_traj_input.setText(str(traj))
        self.append_log(f"[INFO] 轨迹查看器已填入当前项目文件：{struct.name} + {traj.name}\n")

    def prepare_viewer_playback_files(self) -> None:
        project = self._current_project_path_or_home()
        gmx = self.gmx_path_input.text().strip() or 'gmx'
        tpr = project / 'md.tpr'
        xtc = project / 'md.xtc'
        if not tpr.exists() or not xtc.exists():
            QMessageBox.warning(self, APP_NAME, '当前项目缺少 md.tpr 或 md.xtc，无法准备播放专用轨迹。')
            return
        index = self._ensure_index_file_for_tools()
        if index is None: return
        groups = endpoint_support.parse_index(index)
        membrane = next((g for g in groups if g['name'].lower() in {'memb','membrane','lipid','lipids','bilayer'} and g['atoms']),None)
        complex_group = next((g for g in groups if g['name']==self.complex_group_input.text().strip()),None)
        combined_id = None
        if membrane and complex_group and not set(membrane['atoms']).issubset(complex_group['atoms']):
            combined_id=len(groups)
            groups.append({'id':combined_id,'name':'Complex_Membrane (protein + ligand + lipids; no water)','atoms':sorted(set(complex_group['atoms'])|set(membrane['atoms']))})
        options = [f"{g['id']}: {g['name']} ({len(g['atoms'])} atoms)" for g in groups]
        default = next((i for i,g in enumerate(groups) if g['name']==self.complex_group_input.text().strip()),0)
        if combined_id is not None and self.viewer_show_membrane_checkbox.isChecked():default=combined_id
        choice, ok = QInputDialog.getItem(self, '选择播放原子组', '检测到膜时可选复合物＋膜，省略水；仅选 Complex 通常不含膜：', options, default, False)
        if not ok: return
        group_id = int(choice.split(':',1)[0]); selected = groups[group_id]
        if not selected['atoms'] or len(selected['atoms']) != len(set(selected['atoms'])):
            QMessageBox.warning(self, APP_NAME, '选定组为空或包含重复原子编号。')
            return
        root_analysis = project / 'analysis'
        cache_root = root_analysis / 'viewer_cache'
        cache_root.mkdir(parents=True, exist_ok=True)
        analysis_dir = Path(tempfile.mkdtemp(prefix='playback_', dir=cache_root))
        if group_id==combined_id:
            index=analysis_dir/'display_index.ndx'
            atoms=selected['atoms']
            index.write_text('[ Display_atoms ]\n'+'\n'.join(' '.join(map(str,atoms[i:i+15])) for i in range(0,len(atoms),15))+'\n')
            group_id=0
        playback_xtc = analysis_dir / 'playback.xtc'
        playback_pdb = analysis_dir / 'playback_start.pdb'
        frames_dir = analysis_dir / 'viewer_frames'
        frames_dir.mkdir(parents=True, exist_ok=True)
        frame_prefix = frames_dir / 'frame.pdb'
        cmds = [
            f"printf '%s\\n' {group_id} | {shlex.quote(gmx)} trjconv -s {shlex.quote(str(tpr))} -f {shlex.quote(str(xtc))} -n {shlex.quote(str(index))} -o playback.xtc -pbc mol",
            f"printf '%s\\n' {group_id} | {shlex.quote(gmx)} trjconv -s {shlex.quote(str(tpr))} -f {shlex.quote(str(xtc))} -n {shlex.quote(str(index))} -dump 0 -o playback_start.pdb -pbc mol",
            f"printf '%s\\n' {group_id} | {shlex.quote(gmx)} trjconv -s {shlex.quote(str(tpr))} -f {shlex.quote(str(xtc))} -n {shlex.quote(str(index))} -o viewer_frames/frame.pdb -sep -pbc mol",
        ]
        for cmd in cmds:
            self.append_log("\n" + "=" * 90 + "\n")
            self.append_log(f"[RUN] {cmd}\n")
            self.append_log(f"[DIR] {analysis_dir}\n")
            self.append_log("=" * 90 + "\n")
            from czy_workbench.execution import adapt_legacy, run_capture_checked
            proc = run_capture_checked(adapt_legacy(cmd), cwd=analysis_dir, project=project, timeout=300)
            if proc.stdout:
                self.append_log(proc.stdout)
            if proc.stderr:
                self.append_log(proc.stderr)
            if proc.returncode != 0:
                QMessageBox.critical(self, APP_NAME, self._translated_block('准备播放专用轨迹失败，请查看日志。'))
                return
        frame_files = sorted(frames_dir.glob('*.pdb'))
        frame_files.sort(key=lambda p: [int(x) if x.isdigit() else x for x in re.split(r'(\d+)', p.name)])
        times = []
        for frame_file in frame_files:
            actual_time = None
            with frame_file.open() as stream:
                for line in stream:
                    if line.startswith('TITLE'):
                        found = re.search(r'\bt\s*=\s*([-+0-9.eE]+)', line)
                        if found: actual_time = float(found[1]); break
                    if line.startswith(('ATOM','HETATM')): break
            if actual_time is None:
                QMessageBox.warning(self, APP_NAME, '缓存缺少真实帧时间，不能生成可靠的时间轴。原始文件和旧缓存已保留。')
                return
            times.append(actual_time)
        if not times or any(not math.isfinite(t) for t in times) or any(a>b for a,b in zip(times,times[1:])):
            QMessageBox.warning(self, APP_NAME, '帧时间为空、无效或发生倒退；请检查轨迹拼接。')
            return
        manifest = {
            'frame_files': [str(p.relative_to(analysis_dir)) for p in frame_files],
            'times_ps': times,
            'selection': selected['name'],
            'note': '独立播放缓存；时间直接读取 GROMACS PDB TITLE，未插值。'
        }
        self._viewer_frame_manifest_path(analysis_dir).write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding='utf-8')
        endpoint_support.write_json(root_analysis / 'playback_latest.json', {'structure':str(playback_pdb),'trajectory':str(playback_xtc),'selection':selected['name'],'frames':len(frame_files)})
        self.viewer_primary_struct_input.setText(str(playback_pdb))
        self.viewer_primary_traj_input.setText(str(playback_xtc))
        QMessageBox.information(
            self,
            APP_NAME,
            self._translated_block(f"已生成完整体系 playback 文件和帧缓存。\n帧数：{len(frame_files)}"),
        )


    def _ensure_viewer_webview_loaded(self, slot: str) -> None:
        if slot == 'primary':
            webview = self.viewer_primary_web
            attr = 'viewer_primary_web_loaded'
        else:
            webview = self.viewer_secondary_web
            attr = 'viewer_secondary_web_loaded'
        if webview is None:
            return
        if getattr(self, attr, False):
            return
        loop = QEventLoop(self)
        def _done(ok):
            setattr(self, attr, bool(ok))
            if loop.isRunning():
                loop.quit()
        webview.loadFinished.connect(_done)
        try:
            self._viewer_load_html(webview)
            QTimer.singleShot(2500, loop.quit)
            loop.exec()
        finally:
            try:
                webview.loadFinished.disconnect(_done)
            except Exception:
                pass

    def _viewer_run_js(self, webview, code: str, callback=None) -> None:
        if webview is None:
            return
        if callback is None:
            webview.page().runJavaScript(code)
        else:
            def decoded(raw):
                try:
                    callback(json.loads(raw) if isinstance(raw, str) and raw else raw)
                except (ValueError, TypeError):
                    callback(None)
            # Explicit JSON prevents Qt WebEngine from returning an empty QVariant for JS objects.
            webview.page().runJavaScript("JSON.stringify((" + code + "))", 0, decoded)

    def _viewer_set_status_from_state(self, slot: str, state: object, traj_path: Path) -> None:
        if not isinstance(state, dict):
            return
        nframes = int(state.get('nframes') or 1)
        total_time_ps = self._probe_trajectory_total_time_ps(traj_path) if traj_path.exists() else 0.0
        if slot == 'primary':
            self.viewer_loaded_primary = True
            self.viewer_frame_count_primary = max(1, nframes)
            self.viewer_total_time_ps_primary = max(0.0, total_time_ps)
            self.viewer_frame_slider.setMaximum(max(0, self.viewer_frame_count_primary - 1))
            self.viewer_current_frame = 0
            self._update_viewer_time_label()
        else:
            self.viewer_loaded_secondary = True
            self.viewer_frame_count_secondary = max(1, nframes)
            self.viewer_total_time_ps_secondary = max(0.0, total_time_ps)
        self.append_log(f"[INFO] 轨迹查看器已加载 {slot} 视角：{traj_path.name if traj_path else '(无轨迹)'}，帧数约 {nframes}\n")

    def _probe_trajectory_total_time_ps(self, traj_path: Path) -> float:
        gmx = self.gmx_path_input.text().strip() or 'gmx'
        try:
            result = subprocess.run([gmx, 'check', '-f', str(traj_path)], capture_output=True, text=True, timeout=12, check=False)
            merged = (result.stdout or '') + '\n' + (result.stderr or '')
            patterns = [r'Last frame\s+\d+\s+time\s+([0-9eE+\-.]+)', r'Read\s+\d+\s+frames,\s*time\s*([0-9eE+\-.]+)']
            for pat in patterns:
                match = re.search(pat, merged)
                if match:
                    return float(match.group(1))
        except Exception:
            pass
        return 0.0

    def load_primary_trajectory_view(self) -> None:
        if not WEBENGINE_AVAILABLE:
            QMessageBox.warning(self, APP_NAME, '当前环境缺少 Qt WebEngine，无法加载内置轨迹查看器。')
            return
        structure = self._viewer_resolve_input_path(self.viewer_primary_struct_input.text())
        traj = self._viewer_resolve_input_path(self.viewer_primary_traj_input.text())
        if structure is None:
            QMessageBox.warning(self, APP_NAME, '请先填写主视角结构文件。')
            return
        if not structure.exists():
            QMessageBox.warning(self, APP_NAME, f'主视角结构文件不存在：\n{structure}')
            return
        self._viewer_apply_static_or_cached_view('primary', structure, traj)

    def load_secondary_trajectory_view(self) -> None:
        if not WEBENGINE_AVAILABLE:
            QMessageBox.warning(self, APP_NAME, '当前环境缺少 Qt WebEngine，无法加载内置轨迹查看器。')
            return
        structure = self._viewer_resolve_input_path(self.viewer_secondary_struct_input.text())
        traj = self._viewer_resolve_input_path(self.viewer_secondary_traj_input.text())
        if structure is None:
            QMessageBox.warning(self, APP_NAME, '请先填写对比视角结构文件。')
            return
        if not structure.exists():
            QMessageBox.warning(self, APP_NAME, f'对比视角结构文件不存在：\n{structure}')
            return
        self._viewer_apply_static_or_cached_view('secondary', structure, traj)

    def viewer_apply_styles(self) -> None:
        pstyle = self.viewer_protein_style_combo.currentText()
        lstyle = self.viewer_ligand_style_combo.currentText()
        pocket = self.viewer_show_pocket_checkbox.isChecked()
        visibility = {
            'showProtein': self.viewer_show_protein_checkbox.isChecked(),
            'showLigand': self.viewer_show_ligand_checkbox.isChecked(),
            'showWater': self.viewer_show_water_checkbox.isChecked(),
            'showIon': self.viewer_show_ion_checkbox.isChecked(),
            'showMembrane': self.viewer_show_membrane_checkbox.isChecked(),
            'membraneStyle': self.viewer_membrane_style_combo.currentText(),
        }
        js_style = "(window.CZYViewer && window.CZYViewer.setStyles) ? window.CZYViewer.setStyles(%s, %s, %s) : false" % (json.dumps(pstyle), json.dumps(lstyle), 'true' if pocket else 'false')
        js_vis = "(window.CZYViewer && window.CZYViewer.setVisibility) ? window.CZYViewer.setVisibility(%s) : false" % json.dumps(visibility)
        self._viewer_run_js(self.viewer_primary_web, js_style)
        self._viewer_run_js(self.viewer_primary_web, js_vis)
        if self.viewer_sync_checkbox.isChecked() and self.viewer_loaded_secondary:
            self._viewer_run_js(self.viewer_secondary_web, js_style)
            self._viewer_run_js(self.viewer_secondary_web, js_vis)


    def _viewer_active_webviews(self):
        views = [self.viewer_primary_web] if self.viewer_primary_web else []
        if self.viewer_sync_checkbox.isChecked() and self.viewer_loaded_secondary and self.viewer_secondary_web is not None:
            views.append(self.viewer_secondary_web)
        return views

    def viewer_focus_ligand(self) -> None:
        for view in self._viewer_active_webviews():
            self._viewer_run_js(view, '(window.CZYViewer && window.CZYViewer.focusLigand) ? window.CZYViewer.focusLigand() : false')

    def viewer_fit_system(self) -> None:
        for view in self._viewer_active_webviews():
            self._viewer_run_js(view,'window.CZYViewer && window.CZYViewer.fitSystem()')

    def _viewer_total_time_ps(self, slot: str = 'primary') -> float:
        if slot == 'secondary':
            return self.viewer_total_time_ps_secondary if self.viewer_total_time_ps_secondary > 0 else float(max(0, self.viewer_frame_count_secondary - 1))
        return self.viewer_total_time_ps_primary if self.viewer_total_time_ps_primary > 0 else float(max(0, self.viewer_frame_count_primary - 1))

    def _frame_to_time_ps(self, frame: int, slot: str = 'primary') -> float:
        times=self._viewer_slot_frame_times(slot)
        if times: return times[max(0,min(int(frame),len(times)-1))]
        frame_count = self.viewer_frame_count_primary if slot == 'primary' else self.viewer_frame_count_secondary
        if frame_count <= 1:
            return 0.0
        total = self._viewer_total_time_ps(slot)
        return total * frame / max(1, frame_count - 1)

    def _update_viewer_time_label(self) -> None:
        total_frames = max(1, self.viewer_frame_count_primary)
        total_ps = self._viewer_total_time_ps('primary')
        current_ps = self._frame_to_time_ps(self.viewer_current_frame, 'primary')
        if total_ps > 0:
            self.viewer_time_label.setText(f"Frame {self.viewer_current_frame} / {total_frames - 1} | {current_ps/1000.0:.3f} ns / {total_ps/1000.0:.3f} ns")
        else:
            self.viewer_time_label.setText(f"Frame {self.viewer_current_frame} / {total_frames - 1}")

    def _viewer_clear_analysis_overlays(self) -> None:
        for view in [self.viewer_primary_web, self.viewer_secondary_web]:
            self._viewer_run_js(view, "(()=>{try{if(typeof window!=='undefined' && window.CZYViewer && typeof window.CZYViewer.clearAnalysisOverlays==='function'){return window.CZYViewer.clearAnalysisOverlays();}}catch(e){} return false;})()")

    def _on_viewer_slider_changed(self, value: int) -> None:
        self.viewer_current_frame = int(value)
        self._update_viewer_time_label()
        self._set_viewer_frame(value)

    def _set_viewer_frame(self, value: int) -> None:
        self._viewer_clear_analysis_overlays()
        js = f"(window.CZYViewer && window.CZYViewer.setFrame) ? window.CZYViewer.setFrame({int(value)}) : false"
        if self.viewer_loaded_primary:
            self._viewer_run_js(self.viewer_primary_web, js)
        if self.viewer_sync_checkbox.isChecked() and self.viewer_loaded_secondary:
            times=self._viewer_slot_frame_times('secondary')
            target=self._frame_to_time_ps(value,'primary')
            second=min(range(len(times)),key=lambda i:abs(times[i]-target)) if times else min(int(value),max(0,self.viewer_frame_count_secondary-1))
            self.viewer_current_frame_secondary=second
            self._viewer_run_js(self.viewer_secondary_web, f"(window.CZYViewer && window.CZYViewer.setFrame) ? window.CZYViewer.setFrame({second}) : false")

    def toggle_viewer_playback(self) -> None:
        if self.viewer_play_timer.isActive():
            self.viewer_play_timer.stop()
            self.viewer_play_button.setText('播放')
        else:
            if self.viewer_frame_count_primary <= 1:
                QMessageBox.information(self, APP_NAME, '请先加载一个带轨迹的主视角。')
                return
            self.viewer_play_timer.start(self._viewer_play_interval_ms())
            self.viewer_play_button.setText('暂停')

    def _viewer_play_interval_ms(self) -> int:
        speed = self.viewer_speed_combo.currentText()
        mapping = {'0.25x': 400, '0.5x': 220, '1x': 120, '2x': 60, '4x': 30}
        return mapping.get(speed, 120)

    def _viewer_play_step(self) -> None:
        if self.viewer_frame_count_primary <= 1:
            return
        nxt = self.viewer_current_frame + 1
        if nxt >= self.viewer_frame_count_primary:
            nxt = 0
        self.viewer_frame_slider.blockSignals(True)
        self.viewer_frame_slider.setValue(nxt)
        self.viewer_frame_slider.blockSignals(False)
        self.viewer_current_frame = nxt
        self._update_viewer_time_label()
        self._set_viewer_frame(nxt)

    def viewer_prev_frame(self) -> None:
        if self.viewer_frame_count_primary <= 1:
            return
        self.viewer_frame_slider.setValue(max(0, self.viewer_current_frame - 1))

    def viewer_next_frame(self) -> None:
        if self.viewer_frame_count_primary <= 1:
            return
        self.viewer_frame_slider.setValue(min(self.viewer_frame_count_primary - 1, self.viewer_current_frame + 1))

    def viewer_jump_to_time(self) -> None:
        try:
            time_ns = float(self.viewer_jump_input.text().strip())
        except Exception:
            QMessageBox.warning(self, APP_NAME, '请输入合法的时间（ns）。')
            return
        total_ps = self._viewer_total_time_ps('primary')
        if total_ps <= 0 or self.viewer_frame_count_primary <= 1:
            QMessageBox.warning(self, APP_NAME, '当前轨迹缺少总时间信息或尚未加载。')
            return
        if not math.isfinite(time_ns):
            QMessageBox.warning(self,APP_NAME,'时间必须为有限数值');return
        times=self._viewer_slot_frame_times('primary')
        frame = min(range(len(times)),key=lambda i:abs(times[i]-time_ns*1000)) if times else round((time_ns * 1000.0) / total_ps * (self.viewer_frame_count_primary - 1))
        frame = max(0, min(self.viewer_frame_count_primary - 1, frame))
        self.viewer_frame_slider.setValue(frame)

    def viewer_capture_png(self) -> None:
        if not WEBENGINE_AVAILABLE:
            return
        project = self._current_project_path_or_home()
        out_dir = project / 'analysis' / 'viewer_exports'
        out_dir.mkdir(parents=True, exist_ok=True)
        default = out_dir / f'viewer_frame_{self.viewer_current_frame:05d}.png'
        path, _ = QFileDialog.getSaveFileName(self, '保存 PNG 截图', str(default), 'PNG (*.png)')
        if not path:
            return
        self.viewer_views_container.grab().save(path)
        self.append_log(f"[INFO] 已保存轨迹查看器截图：{path}\n")

    def _viewer_wait(self, msec: int = 120) -> None:
        loop = QEventLoop(self)
        QTimer.singleShot(msec, loop.quit)
        loop.exec()

    def viewer_export_animation(self) -> None:
        from czy_viewer_exports import export_animation
        export_animation(self)

    def _snapshot_pdb_for_current_frame(self, slot: str = 'primary') -> Optional[Path]:
        files = self._viewer_slot_frame_files(slot)
        frame=getattr(self,'viewer_current_frame_secondary',0) if slot=='secondary' else self.viewer_current_frame
        if files and 0 <= frame < len(files):
            return files[frame]
        project = self._current_project_path_or_home()
        analysis_dir = project / 'analysis'
        analysis_dir.mkdir(parents=True, exist_ok=True)
        if slot == 'secondary':
            traj = Path(self.viewer_secondary_traj_input.text().strip())
            structure = Path(self.viewer_secondary_struct_input.text().strip())
            dump_ps = self._frame_to_time_ps(frame, 'secondary')
            suffix = 'secondary'
        else:
            traj = Path(self.viewer_primary_traj_input.text().strip())
            structure = Path(self.viewer_primary_struct_input.text().strip())
            dump_ps = self._frame_to_time_ps(self.viewer_current_frame, 'primary')
            suffix = 'primary'
        tpr_candidates = [project / 'md.tpr', project / 'npt.tpr', project / 'nvt.tpr', structure]
        sfile = next((p for p in tpr_candidates if p.exists()), None)
        if not traj.exists() or sfile is None:
            return None
        out = analysis_dir / f'viewer_frame_{suffix}_{self.viewer_current_frame:05d}.pdb'
        gmx = self.gmx_path_input.text().strip() or 'gmx'
        cmd = f"printf %b '0\\n' | {shlex.quote(gmx)} trjconv -s {shlex.quote(str(sfile))} -f {shlex.quote(str(traj))} -dump {dump_ps:.3f} -o {shlex.quote(str(out))}"
        from czy_workbench.execution import adapt_legacy, run_capture_checked
        proc = run_capture_checked(adapt_legacy(cmd), cwd=project, timeout=300)
        if proc.returncode != 0:
            self.append_log(proc.stdout or '')
            self.append_log(proc.stderr or '')
            return None
        return out

    def _viewer_apply_overlay_payload(self, slot: str, payload: Dict[str, Any]) -> None:
        webview = self._viewer_webview(slot)
        if webview is None:
            return
        js = "window.CZYViewer.updateAnalysisOverlays(%s)" % json.dumps(payload)
        self._viewer_run_js(webview, js)

    def _viewer_overlay_payload_from_result(self, result: Dict[str, Any]) -> Dict[str, Any]:
        atom_indices = sorted({idx for item in result.get('neighbor_items', []) for idx in item.get('atom_indices', [])})
        groups = [{'name': 'pocket', 'atomIndices': atom_indices, 'colorValue': 0x00ffff}] if atom_indices else []
        hbonds = [{'from': item['from'], 'to': item['to'], 'color': [1.0, 0.2, 0.8], 'radius': 0.12, 'sphereRadius': 0.18} for item in result.get('hbond_items', [])]
        return {'groups': groups, 'hbonds': hbonds}

    def analyze_current_viewer_frame(self) -> None:
        snap = self._snapshot_pdb_for_current_frame('primary')
        if snap is None or not snap.exists():
            QMessageBox.warning(self, APP_NAME, '无法导出当前帧结构，无法做当前帧分析。')
            return
        result = self._analyze_snapshot_pdb(snap)
        self.viewer_distance_label.setText(result['distance'])
        self.viewer_neighbor_text.setPlainText(result['neighbors'])
        self.viewer_hbond_text.setPlainText(result['hbonds'])
        self.viewer_compare_text.clear()
        self._viewer_apply_overlay_payload('primary', self._viewer_overlay_payload_from_result(result))
        self.append_log(f"[INFO] 已分析当前帧：frame={self.viewer_current_frame}，time={self._frame_to_time_ps(self.viewer_current_frame, 'primary')/1000.0:.3f} ns\n")

    def compare_current_viewer_frames(self) -> None:
        if not self.viewer_loaded_primary or not self.viewer_loaded_secondary:
            QMessageBox.information(self, APP_NAME, '请先同时加载主视角和对比视角。')
            return
        snap_primary = self._snapshot_pdb_for_current_frame('primary')
        snap_secondary = self._snapshot_pdb_for_current_frame('secondary')
        if snap_primary is None or snap_secondary is None:
            QMessageBox.warning(self, APP_NAME, '无法导出双视角当前帧结构，不能比较。')
            return
        res_primary = self._analyze_snapshot_pdb(snap_primary)
        res_secondary = self._analyze_snapshot_pdb(snap_secondary)
        pocket_primary = {item['residue_key']: item for item in res_primary.get('neighbor_items', [])}
        pocket_secondary = {item['residue_key']: item for item in res_secondary.get('neighbor_items', [])}
        shared_pocket_keys = sorted(set(pocket_primary) & set(pocket_secondary))
        unique_primary_keys = sorted(set(pocket_primary) - set(pocket_secondary))
        unique_secondary_keys = sorted(set(pocket_secondary) - set(pocket_primary))
        hbond_primary = {item['pair_key']: item for item in res_primary.get('hbond_items', [])}
        hbond_secondary = {item['pair_key']: item for item in res_secondary.get('hbond_items', [])}
        shared_hbond_keys = sorted(set(hbond_primary) & set(hbond_secondary))
        unique_primary_hbond = sorted(set(hbond_primary) - set(hbond_secondary))
        unique_secondary_hbond = sorted(set(hbond_secondary) - set(hbond_primary))
        primary_groups = []
        if shared_pocket_keys:
            primary_groups.append({'name': 'shared', 'atomIndices': sorted({idx for key in shared_pocket_keys for idx in pocket_primary[key].get('atom_indices', [])}), 'colorValue': 0x66ccff})
        if unique_primary_keys:
            primary_groups.append({'name': 'primary_unique', 'atomIndices': sorted({idx for key in unique_primary_keys for idx in pocket_primary[key].get('atom_indices', [])}), 'colorValue': 0xff8844})
        secondary_groups = []
        if shared_pocket_keys:
            secondary_groups.append({'name': 'shared', 'atomIndices': sorted({idx for key in shared_pocket_keys for idx in pocket_secondary[key].get('atom_indices', [])}), 'colorValue': 0x66ccff})
        if unique_secondary_keys:
            secondary_groups.append({'name': 'secondary_unique', 'atomIndices': sorted({idx for key in unique_secondary_keys for idx in pocket_secondary[key].get('atom_indices', [])}), 'colorValue': 0x66ff66})
        primary_hbonds = [{'from': hbond_primary[key]['from'], 'to': hbond_primary[key]['to'], 'color': ([1.0, 0.8, 0.2] if key in shared_hbond_keys else [1.0, 0.2, 0.8]), 'radius': 0.12, 'sphereRadius': 0.18} for key in hbond_primary]
        secondary_hbonds = [{'from': hbond_secondary[key]['from'], 'to': hbond_secondary[key]['to'], 'color': ([1.0, 0.8, 0.2] if key in shared_hbond_keys else [0.2, 1.0, 0.4]), 'radius': 0.12, 'sphereRadius': 0.18} for key in hbond_secondary]
        self._viewer_apply_overlay_payload('primary', {'groups': primary_groups, 'hbonds': primary_hbonds})
        self._viewer_apply_overlay_payload('secondary', {'groups': secondary_groups, 'hbonds': secondary_hbonds})
        summary_lines = [
            f"主视角口袋残基数：{len(pocket_primary)}",
            f"对比视角口袋残基数：{len(pocket_secondary)}",
            f"共享口袋残基：{len(shared_pocket_keys)}",
            f"主视角独有口袋残基：{len(unique_primary_keys)}",
            f"对比视角独有口袋残基：{len(unique_secondary_keys)}",
            "",
            f"主视角近似氢键：{len(hbond_primary)}",
            f"对比视角近似氢键：{len(hbond_secondary)}",
            f"共享近似氢键：{len(shared_hbond_keys)}",
            f"主视角独有近似氢键：{len(unique_primary_hbond)}",
            f"对比视角独有近似氢键：{len(unique_secondary_hbond)}",
        ]
        if unique_primary_keys:
            summary_lines.extend(["", "主视角独有口袋残基："] + ["  - " + pocket_primary[key]['display'] for key in unique_primary_keys[:12]])
        if unique_secondary_keys:
            summary_lines.extend(["", "对比视角独有口袋残基："] + ["  - " + pocket_secondary[key]['display'] for key in unique_secondary_keys[:12]])
        self.viewer_compare_text.setPlainText("\n".join(summary_lines))
        self.append_log(f"[INFO] 已完成双视角差异比较：frame={self.viewer_current_frame}\n")

    def _viewer_camera_sync_tick(self) -> None:
        if self.viewer_camera_sync_busy or not WEBENGINE_AVAILABLE:
            return
        if not getattr(self, 'viewer_sync_camera_checkbox', None) or not self.viewer_sync_camera_checkbox.isChecked():
            return
        if not self.viewer_loaded_primary or not self.viewer_loaded_secondary:
            return
        self.viewer_camera_sync_busy = True
        self._viewer_run_js(self.viewer_primary_web, 'window.CZYViewer.getCameraOrientation()', self._viewer_apply_camera_orientation)

    def _viewer_apply_camera_orientation(self, orientation: Any) -> None:
        try:
            if orientation is None or not self.viewer_loaded_secondary:
                return
            js = "window.CZYViewer.setCameraOrientation(%s)" % json.dumps(orientation)
            self._viewer_run_js(self.viewer_secondary_web, js)
        finally:
            self.viewer_camera_sync_busy = False

    def viewer_sync_camera_now(self) -> None:
        if not self.viewer_loaded_primary or not self.viewer_loaded_secondary:
            QMessageBox.information(self, APP_NAME, '请先同时加载主视角和对比视角。')
            return
        self._viewer_run_js(self.viewer_primary_web, 'window.CZYViewer.getCameraOrientation()', self._viewer_apply_camera_orientation)

    def _infer_plot_time_ns(self, x_value: float) -> Optional[float]:
        xlabel = (getattr(self.plot_widget, 'current_xlabel', '') or '').lower()
        title = (getattr(self.plot_widget, 'current_title', '') or '').lower()
        source = str(getattr(self.plot_widget, 'current_plot_source', '') or '').lower()
        time_markers = ['time', '(ps', '[ps', ' ps', '(ns', '[ns', ' ns']
        if not any(marker in xlabel for marker in time_markers) and 'time' not in title and 'time' not in source:
            return None
        if 'ns' in xlabel:
            return float(x_value)
        if 'ps' in xlabel or 'time' in xlabel or 'time' in title or 'time' in source:
            return float(x_value) / 1000.0
        return None

    def on_plot_time_point_clicked(self, x_value: float) -> None:
        if not getattr(self, 'plot_link_checkbox', None) or not self.plot_link_checkbox.isChecked():
            return
        time_ns = self._infer_plot_time_ns(x_value)
        if time_ns is None:
            self.plot_link_status_label.setText(f"当前图横轴不是时间：x = {x_value:.4f}，未联动轨迹。")
            return
        self.viewer_last_clicked_time_ns = time_ns
        self.viewer_jump_input.setText(f"{time_ns:.3f}")
        self.plot_link_status_label.setText(f"已从分析图点击时间点 {time_ns:.3f} ns，准备跳转轨迹。")
        if self.viewer_loaded_primary and self.viewer_frame_count_primary > 1:
            self.tabs.setCurrentWidget(self.viewer_tab)
            self.viewer_jump_to_time()
            self.append_log(f"[INFO] 已从分析图点击跳转到轨迹时间点：{time_ns:.3f} ns\n")
        else:
            self.append_log(f"[INFO] 已记录分析图点击时间点：{time_ns:.3f} ns（待轨迹加载后可跳转）\n")

    def _analyze_snapshot_pdb(self, path: Path) -> Dict[str, Any]:
        from czy_docking_pipeline_module import residue_category
        atoms: List[Dict[str, Any]] = []
        residue_to_indices: Dict[Tuple[str, str, str], List[int]] = {}
        for line in path.read_text(encoding='utf-8', errors='ignore').splitlines():
            if line.startswith('ENDMDL'): break
            if not line.startswith(('ATOM', 'HETATM')):
                continue
            try:
                serial = line[6:11].strip()
                x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
            except Exception:
                continue
            atom = line[12:16].strip()
            resn = line[17:20].strip()
            chain = (line[21].strip() or '_')
            resi = line[22:26].strip()
            elem = (line[76:78].strip() or re.sub(r'[^A-Za-z]', '', atom)[:1] or 'C').upper()
            is_water = resn in PDB_WATER_NAMES
            is_ion = resn in PDB_ION_NAMES
            is_protein = resn in PDB_STANDARD_AA | {'HSD','HSE','HSP','CYM','SEC','PYL'}
            atomindex = len(atoms)
            atom_info = {'serial': serial, 'atomindex': atomindex, 'atom': atom, 'resn': resn, 'chain': chain, 'resi': resi, 'x': x, 'y': y, 'z': z, 'elem': elem, 'protein': is_protein, 'water': is_water, 'ion': is_ion}
            atom_info['category'] = residue_category(resn,[atom])
            atoms.append(atom_info)
            residue_to_indices.setdefault((chain, resn, resi), []).append(atomindex)
        lig_name = self.viewer_ligand_name_input.text().strip().upper()
        ligand_atoms = [a for a in atoms if (a['resn'].upper() == lig_name if lig_name else a['category'] in {'unknown','cofactor'})]
        ligand_indices = {a['atomindex'] for a in ligand_atoms}
        protein_atoms = [a for a in atoms if a['protein'] and a['atomindex'] not in ligand_indices]
        if not ligand_atoms or not protein_atoms:
            return {'distance': '当前帧距离：无法识别蛋白或配体', 'neighbors': '未找到可分析的蛋白/配体原子。', 'hbonds': '未找到可分析的蛋白/配体原子。', 'neighbor_items': [], 'hbond_items': []}
        def mass(elem: str) -> float:
            return {'H': 1.008, 'C': 12.011, 'N': 14.007, 'O': 15.999, 'P': 30.974, 'S': 32.06, 'CL': 35.45, 'NA': 22.99}.get(elem.upper(), 12.0)
        def com(selected: List[Dict[str, Any]]) -> Tuple[float, float, float]:
            total = sum(mass(a['elem']) for a in selected) or 1.0
            return (sum(mass(a['elem']) * a['x'] for a in selected) / total, sum(mass(a['elem']) * a['y'] for a in selected) / total, sum(mass(a['elem']) * a['z'] for a in selected) / total)
        def dist(a: Tuple[float, float, float], b: Tuple[float, float, float]) -> float:
            return math.sqrt((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2)
        d_com = dist(com(protein_atoms), com(ligand_atoms))
        ligand_heavy = [a for a in ligand_atoms if a['elem'] != 'H']
        protein_heavy = [a for a in protein_atoms if a['elem'] != 'H']
        residue_map: Dict[Tuple[str, str, str], float] = {}
        for pa in protein_heavy:
            key = (pa['chain'], pa['resn'], pa['resi'])
            dmin = min(dist((pa['x'], pa['y'], pa['z']), (la['x'], la['y'], la['z'])) for la in ligand_heavy)
            residue_map[key] = min(dmin, residue_map.get(key, 999.0))
        near = sorted([(k, v) for k, v in residue_map.items() if v <= 5.0], key=lambda item: item[1])[:20]
        neighbor_items = []
        neighbor_lines = []
        for (chain, resn, resi), distance_value in near:
            display = f"{chain}:{resn}{resi}  min_d={distance_value:.2f} Å"
            neighbor_lines.append(display)
            neighbor_items.append({'residue_key': f"{chain}:{resn}{resi}", 'chain': chain, 'resn': resn, 'resi': resi, 'min_d': distance_value, 'display': display, 'atom_indices': residue_to_indices.get((chain, resn, resi), [])})
        if not neighbor_lines:
            neighbor_lines = ['未找到 5 Å 内口袋残基']
        hetero_p = [a for a in protein_heavy if a['elem'] in {'N', 'O', 'S'}]
        hetero_l = [a for a in ligand_heavy if a['elem'] in {'N', 'O', 'S'}]
        hb_lines = []
        hbond_items = []
        count = 0
        for pa in hetero_p:
            for la in hetero_l:
                distance_value = dist((pa['x'], pa['y'], pa['z']), (la['x'], la['y'], la['z']))
                if distance_value <= 3.5:
                    count += 1
                    pair_key = f"{pa['chain']}:{pa['resn']}{pa['resi']}/{pa['atom']}->{la['resn']}{la['resi']}/{la['atom']}"
                    display = f"{pa['chain']}:{pa['resn']}{pa['resi']}/{pa['atom']} ↔ {la['resn']}{la['resi']}/{la['atom']}  d={distance_value:.2f} Å"
                    hbond_items.append({'pair_key': pair_key, 'display': display, 'distance': distance_value, 'from': [pa['x'], pa['y'], pa['z']], 'to': [la['x'], la['y'], la['z']]})
                    if len(hb_lines) < 20:
                        hb_lines.append(display)
        if not hb_lines:
            hb_lines = ['当前帧未发现 3.5 Å 内的近似蛋白-配体氢键重原子对']
        return {'distance': f"当前帧距离：蛋白-配体 COM = {d_com:.2f} Å | 近似氢键数 = {count}", 'neighbors': '\n'.join(neighbor_lines), 'hbonds': '\n'.join(hb_lines), 'neighbor_items': neighbor_items, 'hbond_items': hbond_items}

    def _build_log_tab(self) -> None:
        _, layout = self._prepare_scrollable_tab(self.log_tab, min_width=1000)
        self.log_output = QPlainTextEdit()
        self.log_output.setReadOnly(True)
        self.log_output.setLineWrapMode(QPlainTextEdit.NoWrap)
        layout.addWidget(self.log_output)

        btn_row = QHBoxLayout()
        self.clear_log_button = QPushButton("清空日志")
        self.open_project_button = QPushButton("打开项目目录")
        btn_row.addWidget(self.clear_log_button)
        btn_row.addWidget(self.open_project_button)
        btn_row.addStretch(1)
        layout.addLayout(btn_row)

    def _connect_signals(self) -> None:
        self.stage_list.currentItemChanged.connect(self._refresh_stage_panel)
        self.preview_button.clicked.connect(self.generate_docking_command_plan)
        self.run_button.clicked.connect(self.scan_docking_complex)
        self.run_pipeline_button.clicked.connect(self.start_oneclick_docking_to_md)
        self.stop_button.clicked.connect(self.stop_current_task)

        self.project_browse_button.clicked.connect(self.choose_project_directory)
        self.project_init_button.clicked.connect(self.initialize_project_structure)
        self.pdb_browse_button.clicked.connect(self.choose_pdb_file)

        self.save_mdp_button.clicked.connect(self.save_current_mdp_text)
        self.load_mdp_button.clicked.connect(self.load_current_mdp_text)
        self.generate_mdp_button.clicked.connect(self.generate_current_stage_mdp)
        self.generate_all_mdps_button.clicked.connect(self.generate_multiple_stage_mdps)
        self.mdp_stage_combo.currentTextChanged.connect(self.load_current_mdp_text)

        self.run_analysis_button.clicked.connect(self.run_analysis_stage)
        self.apply_profile_button.clicked.connect(lambda: self.apply_analysis_profile(show_feedback=True))
        self.analysis_index_browse_button.clicked.connect(self.choose_analysis_index_file)
        self.generate_external_templates_button.clicked.connect(self.generate_external_analysis_templates)
        self.generate_extension_installers_button.clicked.connect(self.generate_extension_install_scripts)
        self.refresh_extensions_button.clicked.connect(self.refresh_system_info)
        self.open_external_templates_button.clicked.connect(self.open_external_templates_directory)
        self.external_snapshot_browse_button.clicked.connect(self.choose_external_snapshot_file)
        self.inspect_index_button.clicked.connect(self.show_index_group_inspector)
        self.run_external_mmpbsa_button.clicked.connect(self.run_external_mmpbsa)
        self.run_external_mmpbsa_ana_button.clicked.connect(self.run_external_mmpbsa_ana)
        self.run_external_apbs_button.clicked.connect(self.run_external_apbs)
        self.run_external_plip_button.clicked.connect(self.run_external_plip)
        self.run_external_pymol_button.clicked.connect(self.run_external_pymol_render)
        self.open_external_results_button.clicked.connect(self.open_external_results_directory)
        self.docking_aux_browse_button.clicked.connect(self.choose_docking_aux_file)
        self.scan_docking_button.clicked.connect(self.scan_docking_complex)
        self.export_docking_report_button.clicked.connect(self.export_docking_scan_report)
        self.generate_docking_plan_button.clicked.connect(self.generate_docking_command_plan)
        self.open_docking_wizard_button.clicked.connect(self.open_docking_pipeline_wizard)
        self.apply_docking_ligand_button.clicked.connect(self.apply_selected_docking_ligand)
        self.docking_oneclick_button.clicked.connect(self.start_oneclick_docking_to_md)
        self.workflow_apply_button.clicked.connect(lambda: self.apply_workflow_parameter_panel(regenerate_mdps=False, silent=False))
        self.workflow_regen_mdps_button.clicked.connect(lambda: self.apply_workflow_parameter_panel(regenerate_mdps=True, silent=False))
        if hasattr(self, "workflow_use_gpu_checkbox"):
            self.workflow_use_gpu_checkbox.toggled.connect(self.refresh_system_info)
        self.refresh_plot_files_button.clicked.connect(self.refresh_plot_file_list)
        self.plot_selected_button.clicked.connect(self.plot_selected_xvg)
        self.open_xvg_button.clicked.connect(self.open_existing_xvg)
        self.save_plot_button.clicked.connect(self.save_current_plot)
        self.plot_widget.on_point_clicked = self.on_plot_time_point_clicked

        self.viewer_use_current_button.clicked.connect(self.fill_viewer_from_current_project)
        self.viewer_prepare_button.clicked.connect(self.prepare_viewer_playback_files)
        self.viewer_primary_struct_browse.clicked.connect(lambda: self._choose_viewer_file(self.viewer_primary_struct_input, "选择播放结构", "Structure (*.pdb *.gro);;All Files (*)"))
        self.viewer_primary_traj_browse.clicked.connect(lambda: self._choose_viewer_file(self.viewer_primary_traj_input, "选择播放轨迹", "Trajectory (*.xtc *.trr *.dcd);;All Files (*)"))
        self.viewer_secondary_struct_browse.clicked.connect(lambda: self._choose_viewer_file(self.viewer_secondary_struct_input, "选择对比结构", "Structure (*.pdb *.gro);;All Files (*)"))
        self.viewer_secondary_traj_browse.clicked.connect(lambda: self._choose_viewer_file(self.viewer_secondary_traj_input, "选择对比轨迹", "Trajectory (*.xtc *.trr *.dcd);;All Files (*)"))
        self.viewer_load_primary_button.clicked.connect(self.load_primary_trajectory_view)
        self.viewer_load_secondary_button.clicked.connect(self.load_secondary_trajectory_view)
        self.viewer_refresh_assets_button.clicked.connect(self._refresh_viewer_asset_status)
        self.viewer_write_download_script_button.clicked.connect(self.write_viewer_ngl_download_script)
        self.viewer_play_button.clicked.connect(self.toggle_viewer_playback)
        self.viewer_sync_camera_now_button.clicked.connect(self.viewer_sync_camera_now)
        self.viewer_prev_button.clicked.connect(self.viewer_prev_frame)
        self.viewer_next_button.clicked.connect(self.viewer_next_frame)
        self.viewer_frame_slider.valueChanged.connect(self._on_viewer_slider_changed)
        self.viewer_focus_button.clicked.connect(self.viewer_focus_ligand)
        self.viewer_style_apply_button.clicked.connect(self.viewer_apply_styles)
        self.viewer_show_protein_checkbox.toggled.connect(self.viewer_apply_styles)
        self.viewer_show_ligand_checkbox.toggled.connect(self.viewer_apply_styles)
        self.viewer_show_water_checkbox.toggled.connect(self.viewer_apply_styles)
        self.viewer_show_ion_checkbox.toggled.connect(self.viewer_apply_styles)
        self.viewer_show_membrane_checkbox.toggled.connect(self.viewer_apply_styles)
        self.viewer_membrane_style_combo.currentTextChanged.connect(self.viewer_apply_styles)
        self.viewer_fit_system_button.clicked.connect(self.viewer_fit_system)
        self.viewer_show_pocket_checkbox.toggled.connect(self.viewer_apply_styles)
        self.viewer_screenshot_button.clicked.connect(self.viewer_capture_png)
        self.viewer_export_button.clicked.connect(self.viewer_export_animation)
        self.viewer_analyze_button.clicked.connect(self.analyze_current_viewer_frame)
        self.viewer_compare_button.clicked.connect(self.compare_current_viewer_frames)
        self.viewer_jump_button.clicked.connect(self.viewer_jump_to_time)

        self.clear_log_button.clicked.connect(self.log_output.clear)
        self.open_project_button.clicked.connect(self.open_project_directory)
        self.refresh_system_info_button.clicked.connect(self.refresh_system_info)
        self.show_extensions_info_button.clicked.connect(self.show_extensions_info)

        try:
            if hasattr(self, "main_tab_widget"):
                self.main_tab_widget.currentChanged.connect(lambda *_: self._reapply_runtime_translation())
        except Exception:
            pass
        try:
            if hasattr(self, "workflow_tab_widget"):
                self.workflow_tab_widget.currentChanged.connect(lambda *_: self._reapply_runtime_translation())
        except Exception:
            pass

    def _load_defaults(self) -> None:
        default_project = os.environ.get("CZY_GROMACS_DEFAULT_PROJECT", "").strip()
        default_gmx = os.environ.get("CZY_GROMACS_GMX", "").strip()
        self.project_path_input.setText(default_project)
        self.gmx_path_input.setText(default_gmx or "/home/rog/apps/gromacs-2026.1-cuda/bin/gmx")
        self.apply_analysis_profile(show_feedback=False)
        self.refresh_system_info()
        self._refresh_viewer_asset_status()
        self._apply_docking_ui_state()

    def _run_detect_command(self, command: List[str]) -> str:
        try:
            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
                timeout=6,
                check=False,
            )
            if result.returncode != 0:
                return ""
            return (result.stdout or "").strip()
        except Exception:
            return ""

    def _detect_gromacs_info(self) -> Dict[str, str]:
        gmx_path = self.gmx_path_input.text().strip() or "gmx"
        detected_path = str(Path(gmx_path).resolve()) if Path(gmx_path).is_file() else (shutil.which(gmx_path) or "")
        version_output = self._run_detect_command([detected_path or gmx_path, "--version"])

        version = "未检测到"
        gpu_backend = "未检测到"
        actual_path = detected_path or gmx_path

        for line in version_output.splitlines():
            line = line.strip()
            if line.startswith("GROMACS version:"):
                version = line.split(":", 1)[1].strip()
            elif line.startswith("GPU support:"):
                gpu_backend = line.split(":", 1)[1].strip()
            elif line.startswith("Executable:") and not detected_path:
                actual_path = line.split(":", 1)[1].strip()

        return {
            "path": actual_path,
            "version": version,
            "gpu_backend": gpu_backend,
        }

    def _detect_nvidia_gpu_info(self) -> str:
        gpu_info = self._run_detect_command([
            "nvidia-smi",
            "--query-gpu=name,driver_version",
            "--format=csv,noheader",
        ])
        if gpu_info:
            return gpu_info.splitlines()[0].strip()
        return "未检测到 NVIDIA GPU 或 nvidia-smi 不可用"

    def _fallback_detect_extensions_info(self) -> Dict[str, object]:
        candidates = []
        env_root = os.environ.get("CZY_GROMACS_EXT_ROOT", "").strip()
        if env_root:
            candidates.append(Path(env_root).expanduser())
        candidates.extend(
            [
                Path(__file__).resolve().parent / "czy_gromacs_extensions",
                Path(__file__).resolve().parent / "extensions",
                Path("/opt/czy-gromacs-view-extensions"),
                Path.home() / ".local" / "share" / "czy-gromacs-view-extensions",
            ]
        )

        found_root = None
        seen = set()
        for root in candidates:
            key = str(root)
            if key in seen:
                continue
            seen.add(key)
            if root.exists():
                found_root = root
                break

        tools = {}
        tool_specs = {
            "gmx_MMPBSA": ["gmx_MMPBSA"],
            "AmberTools": ["MMPBSA.py", "antechamber", "parmchk2"],
            "APBS": ["apbs"],
            "PDB2PQR": ["pdb2pqr30", "pdb2pqr"],
            "PLIP": ["plip"],
            "PyMOL_open_source": ["pymol"],
        }

        search_paths = []
        if found_root is not None:
            for rel in ["bin", "conda_env/bin", "venv/bin", "wrappers", "."]:
                candidate = (found_root / rel).resolve() if rel != "." else found_root.resolve()
                if candidate.exists():
                    search_paths.append(str(candidate))
        path_env = os.environ.get("PATH", "")
        if search_paths:
            path_env = os.pathsep.join(search_paths + [path_env])

        ready_count = 0
        for name, commands in tool_specs.items():
            found = ""
            for command in commands:
                located = shutil.which(command, path=path_env)
                if located:
                    found = located
                    break
            ok = bool(found)
            if ok:
                ready_count += 1
            tools[name] = {
                "available": ok,
                "path": found,
                "commands": commands,
            }

        manifest = {}
        manifest_path = ""
        if found_root is not None:
            mp = found_root / "manifest.json"
            if mp.exists():
                manifest_path = str(mp)
                try:
                    manifest = json.loads(mp.read_text(encoding="utf-8"))
                except Exception:
                    manifest = {}

        status = {
            "package_name": "CZY Gromacs View Extensions",
            "version": manifest.get("version", "未知"),
            "root": str(found_root) if found_root else "",
            "installed": bool(found_root),
            "ready_count": ready_count,
            "tool_count": len(tool_specs),
            "manifest_path": manifest_path,
            "manifest": manifest,
            "tools": tools,
            "helper_available": False,
        }
        status["categories"] = self._compute_extension_categories(status)
        return status

    def _compute_extension_categories(self, status: Dict[str, object]) -> Dict[str, bool]:
        tools = status.get("tools", {}) or {}

        def ok(name: str) -> bool:
            return bool(tools.get(name, {}).get("available"))

        return {
            "mmpbsa_ready": ok("gmx_MMPBSA") and ok("AmberTools"),
            "electrostatics_ready": ok("APBS") and ok("PDB2PQR"),
            "interaction_ready": ok("PLIP") or ok("PyMOL_open_source"),
        }

    def _detect_extensions_info(self) -> Dict[str, object]:
        _load_extension_helper()
        if EXT_HELPER_AVAILABLE and extpkg is not None:
            try:
                status = extpkg.detect_extensions()
                status["helper_available"] = True
                if hasattr(extpkg, "category_status"):
                    try:
                        status["categories"] = extpkg.category_status(status)
                    except Exception:
                        status["categories"] = self._compute_extension_categories(status)
                else:
                    status["categories"] = self._compute_extension_categories(status)
                return status
            except Exception:
                pass
        return self._fallback_detect_extensions_info()


    def refresh_system_info(self) -> None:
        gmx_info = self._detect_gromacs_info()
        gpu_name = self._detect_nvidia_gpu_info()
        self.extension_status = self._detect_extensions_info()

        backend_value = gmx_info['gpu_backend']
        if self._workflow_use_gpu_value():
            if self._is_english_ui():
                backend_value = f"{backend_value} (GPU enabled)" if backend_value not in {"", "未检测到", "Not detected"} else backend_value
            else:
                backend_value = f"{backend_value}（GPU 已启用）" if backend_value not in {"", "未检测到"} else backend_value
        else:
            if self._is_english_ui():
                backend_value = f"{backend_value} (commands use CPU mode)" if backend_value not in {"", "未检测到", "Not detected"} else "Disabled"
            else:
                backend_value = f"{backend_value}（当前命令按 CPU 模式运行）" if backend_value not in {"", "未检测到"} else "已关闭"

        self.detect_gmx_path_label.setText(self._system_label_text("gmx_path", gmx_info['path']))
        self.detect_gmx_version_label.setText(self._system_label_text("gmx_version", gmx_info['version']))
        self.detect_gpu_backend_label.setText(self._system_label_text("gpu_backend", backend_value))
        self.detect_gpu_name_label.setText(self._system_label_text("gpu_name", gpu_name))

        installed = bool(self.extension_status.get("installed"))
        ready_count = int(self.extension_status.get("ready_count", 0) or 0)
        tool_count = int(self.extension_status.get("tool_count", 0) or 0)
        helper_available = bool(self.extension_status.get("helper_available"))
        root = str(self.extension_status.get("root", "") or "")
        ext_version = ""
        manifest = self.extension_status.get("manifest", {}) or {}
        if isinstance(manifest, dict):
            ext_version = str(manifest.get("version", "") or "")
        if not ext_version:
            ext_version = str(self.extension_status.get("version", "") or "")

        if installed:
            suffix = f"{ready_count}/{tool_count} 个工具就绪"
            if self._is_english_ui():
                suffix = f"{ready_count}/{tool_count} tools ready"
            if ext_version:
                suffix += f" · {ext_version}"
            if helper_available:
                ext_value = f"Detected ({suffix})" if self._is_english_ui() else f"已检测到（{suffix}）"
            else:
                ext_value = f"Detected, but helper not loaded ({suffix})" if self._is_english_ui() else f"已检测到，但扩展助手未加载（{suffix}）"
            self.detect_extension_label.setText(self._system_label_text("extensions", ext_value))
        else:
            ext_value = "Not detected; only built-in features are available" if self._is_english_ui() else "未检测到，仅可使用主包内置功能"
            self.detect_extension_label.setText(self._system_label_text("extensions", ext_value))

        tool_bits = []
        for name, info in list(self.extension_status.get("tools", {}).items())[:6]:
            tool_bits.append(f"{name}:{'√' if info.get('available') else '×'}")
        extra = f"  |  Location: {root}" if (root and self._is_english_ui()) else (f"  |  位置：{root}" if root else "")
        tool_value = ("  ".join(tool_bits) if tool_bits else ("Not detected" if self._is_english_ui() else "未检测到")) + extra
        self.detect_extension_tools_label.setText(self._system_label_text("extension_tools", tool_value))

        self.external_extensions_status_label.setText(self.detect_extension_label.text())
        self._apply_extension_ui_state()
        self._apply_docking_ui_state()


    def _apply_extension_ui_state(self) -> None:
        installed = bool(self.extension_status.get("installed"))
        helper_available = bool(self.extension_status.get("helper_available"))
        ready_count = int(self.extension_status.get("ready_count", 0) or 0)
        tool_count = int(self.extension_status.get("tool_count", 0) or 0)
        categories = self.extension_status.get("categories", {}) or {}
        mmpbsa_ready = bool(categories.get("mmpbsa_ready"))
        electro_ready = bool(categories.get("electrostatics_ready"))
        interaction_ready = bool(categories.get("interaction_ready"))
        pymol_ready = bool(categories.get("pymol_ready"))

        can_use_extension_logic = installed and helper_available

        ext_widgets = getattr(self, "extension_only_widgets", [])
        for widget in ext_widgets:
            widget.setEnabled(can_use_extension_logic)

        capability_text = self._translated_block(
            f"MMPBSA={'√' if mmpbsa_ready else '×'}  "
            f"电势={'√' if electro_ready else '×'}  "
            f"相互作用图={'√' if interaction_ready else '×'}  "
            f"PyMOL={'√' if pymol_ready else '×'}"
        )

        # 更细粒度：真实执行按钮按能力单独控制
        self.open_external_templates_button.setEnabled(can_use_extension_logic)
        self.external_snapshot_input.setEnabled(can_use_extension_logic)
        self.external_snapshot_browse_button.setEnabled(can_use_extension_logic)
        self.external_mmpbsa_receptor_id_input.setEnabled(can_use_extension_logic)
        self.external_mmpbsa_partner_id_input.setEnabled(can_use_extension_logic)
        self.open_external_results_button.setEnabled(can_use_extension_logic)
        self.run_external_mmpbsa_button.setEnabled(can_use_extension_logic and mmpbsa_ready)
        self.run_external_mmpbsa_ana_button.setEnabled(can_use_extension_logic and mmpbsa_ready)
        self.run_external_apbs_button.setEnabled(can_use_extension_logic and electro_ready)
        self.run_external_plip_button.setEnabled(can_use_extension_logic and interaction_ready)
        self.run_external_pymol_button.setEnabled(can_use_extension_logic and pymol_ready)

        if can_use_extension_logic:
            self.generate_external_templates_button.setText(self._translated("生成外部高级分析模板"))
            self.generate_external_templates_button.setToolTip(self._translated_block(
                "扩展包与扩展助手均已检测到，可生成高级分析模板。\n"
                f"当前就绪工具：{ready_count}/{tool_count}\n"
                f"{capability_text}"
            ))
            self.external_extensions_status_label.setText(self._translated_block(
                f"{self.detect_extension_label.text()}\n"
                f"已解锁：外部高级分析模板与真实执行按钮\n"
                f"{capability_text}"
            ))
        elif installed and not helper_available:
            self.generate_external_templates_button.setText(self._translated_block("生成外部高级分析模板（扩展助手缺失）"))
            self.generate_external_templates_button.setToolTip(self._translated_block(
                "已检测到扩展安装目录，但没有加载到扩展助手脚本。\n"
                "请确认扩展包已完整安装，或把扩展助手脚本放到主程序同目录。"
            ))
            self.external_extensions_status_label.setText(self._translated_block(
                f"{self.detect_extension_label.text()}\n"
                "当前已自动禁用：外部高级分析模板与真实执行按钮（原因：扩展助手缺失）\n"
                f"{capability_text}"
            ))
        else:
            self.generate_external_templates_button.setText(self._translated_block("生成外部高级分析模板（需安装扩展包）"))
            self.generate_external_templates_button.setToolTip(self._translated_block(
                "未安装高级分析扩展包，当前按钮已禁用。安装扩展包后点击“刷新扩展检测”即可自动启用。"
            ))
            self.external_extensions_status_label.setText(self._translated_block(
                f"{self.detect_extension_label.text()}\n"
                "当前已自动禁用：外部高级分析模板与真实执行按钮\n"
                f"{capability_text}"
            ))


    def _workflow_ion_mode_value(self) -> str:
        if hasattr(self, "workflow_ion_mode_combo"):
            return self.workflow_ion_mode_combo.currentText().strip() or "中和 + 指定盐浓度"
        return "中和 + 指定盐浓度"

    def _workflow_temperature_value(self) -> str:
        if hasattr(self, "workflow_temperature_input"):
            return self.workflow_temperature_input.text().strip() or "300"
        return "300"

    def _workflow_pressure_value(self) -> str:
        if hasattr(self, "workflow_pressure_input"):
            return self.workflow_pressure_input.text().strip() or "1.0"
        return "1.0"

    def _sync_workflow_panel_from_base(self) -> None:
        if not hasattr(self, "workflow_forcefield_combo"):
            return
        self.workflow_forcefield_combo.setCurrentText(self.forcefield_combo.currentText().strip())
        self.workflow_water_combo.setCurrentText(self.water_combo.currentText().strip())
        self.workflow_box_type_combo.setCurrentText(self.box_type_combo.currentText().strip())
        self.workflow_box_distance_input.setText(self.box_distance_input.text().strip() or "1.0")
        self.workflow_positive_ion_input.setText(self.positive_ion_input.text().strip() or "NA")
        self.workflow_negative_ion_input.setText(self.negative_ion_input.text().strip() or "CL")
        self.workflow_ion_group_input.setText(self.ion_group_input.text().strip() or "SOL")
        self.workflow_salt_conc_input.setText(self.salt_conc_input.text().strip() or "0.15")
        defaults = {
            "em": self.default_mdp_values("em"),
            "nvt": self.default_mdp_values("nvt"),
            "npt": self.default_mdp_values("npt"),
            "md": self.default_mdp_values("md"),
        }
        self.workflow_em_steps_input.setText(defaults["em"].get("nsteps", "5000"))
        self.workflow_nvt_steps_input.setText(defaults["nvt"].get("nsteps", "50000"))
        self.workflow_npt_steps_input.setText(defaults["npt"].get("nsteps", "50000"))
        self.workflow_md_steps_input.setText(defaults["md"].get("nsteps", "250000"))
        self.workflow_dt_input.setText(defaults["md"].get("dt", "0.002"))
        ref_t = defaults["md"].get("ref-t", "300 300").split()[0]
        self.workflow_temperature_input.setText(ref_t)
        self.workflow_pressure_input.setText(defaults["md"].get("ref-p", "1.0").split()[0])
        self.workflow_ion_mode_combo.setCurrentText("中和 + 指定盐浓度")
        if hasattr(self, "workflow_use_gpu_checkbox"):
            self.workflow_use_gpu_checkbox.setChecked(True)

    def _workflow_mdp_overrides(self, stage_key: str) -> Dict[str, str]:
        temp = self._workflow_temperature_value()
        pressure = self._workflow_pressure_value()
        dt = self.workflow_dt_input.text().strip() if hasattr(self, "workflow_dt_input") else "0.002"
        ref_t = f"{temp} {temp}"
        overrides: Dict[str, str] = {}
        if stage_key == "em" and hasattr(self, "workflow_em_steps_input"):
            overrides["nsteps"] = self.workflow_em_steps_input.text().strip() or "5000"
        elif stage_key == "nvt":
            if hasattr(self, "workflow_nvt_steps_input"):
                overrides["nsteps"] = self.workflow_nvt_steps_input.text().strip() or "50000"
            overrides["dt"] = dt or "0.002"
            overrides["ref-t"] = ref_t
            overrides["gen-temp"] = temp
        elif stage_key == "npt":
            if hasattr(self, "workflow_npt_steps_input"):
                overrides["nsteps"] = self.workflow_npt_steps_input.text().strip() or "50000"
            overrides["dt"] = dt or "0.002"
            overrides["ref-t"] = ref_t
            overrides["ref-p"] = pressure or "1.0"
        elif stage_key == "md":
            if hasattr(self, "workflow_md_steps_input"):
                overrides["nsteps"] = self.workflow_md_steps_input.text().strip() or "250000"
            overrides["dt"] = dt or "0.002"
            overrides["ref-t"] = ref_t
            overrides["ref-p"] = pressure or "1.0"
        return {k: v for k, v in overrides.items() if str(v).strip() != ""}

    def apply_workflow_parameter_panel(self, regenerate_mdps: bool = True, silent: bool = False) -> None:
        if not hasattr(self, "workflow_forcefield_combo"):
            return
        self.forcefield_combo.setCurrentText(self.workflow_forcefield_combo.currentText().strip())
        self.water_combo.setCurrentText(self.workflow_water_combo.currentText().strip())
        self.box_type_combo.setCurrentText(self.workflow_box_type_combo.currentText().strip())
        self.box_distance_input.setText(self.workflow_box_distance_input.text().strip() or "1.0")
        self.positive_ion_input.setText(self.workflow_positive_ion_input.text().strip() or "NA")
        self.negative_ion_input.setText(self.workflow_negative_ion_input.text().strip() or "CL")
        self.ion_group_input.setText(self.workflow_ion_group_input.text().strip() or "SOL")
        self.salt_conc_input.setText(self.workflow_salt_conc_input.text().strip() or "0.15")
        project_path = self.project_path_input.text().strip()
        if regenerate_mdps and project_path:
            Path(project_path).mkdir(parents=True, exist_ok=True)
            written = []
            prepared=[]
            try:
                for stage_key in MDP_STAGE_KEYS:
                    path=Path(project_path)/self.command_builder.stage_mdp_name(stage_key)
                    values=self.default_mdp_values(stage_key)
                    from czy_workbench.mdp_parameters import merge
                    values=merge(values,self._workflow_mdp_overrides(stage_key))
                    prepared.append((path,self.generate_mdp_text_from_values(stage_key,values)))
            except (OSError,ValueError) as exc:
                QMessageBox.warning(self,"MDP 参数检查",str(exc));return
            for path,text in prepared:
                write_scientific_text(path,text,"Explicit workflow parameter template save")
                written.append(path.name)
            self.load_current_mdp_text()
            self.append_log(f"[INFO] 已按工作流参数面板重写 MDP：{', '.join(written)}\n")
            if not silent:
                QMessageBox.information(self, "参数已应用", "工作流参数已同步并重写当前项目的 MDP 文件。")
        elif not silent:
            self.append_log("[INFO] 已把工作流参数同步到当前工作流设置。\n")
            QMessageBox.information(self, "参数已应用", "工作流参数已同步到当前工作流设置。")


    def current_stage_key(self) -> str:
        item = self.stage_list.currentItem()
        if not item:
            return DOCKING_STAGES[0].key
        return str(item.data(Qt.UserRole))

    def collect_config(self) -> ProjectConfig:
        return ProjectConfig(
            project_path=self.project_path_input.text().strip(),
            pdb_file=self.pdb_input.text().strip(),
            gmx_path=self.gmx_path_input.text().strip(),
            forcefield=self.workflow_forcefield_combo.currentText().strip() if hasattr(self, "workflow_forcefield_combo") else self.forcefield_combo.currentText().strip(),
            water_model=self.workflow_water_combo.currentText().strip() if hasattr(self, "workflow_water_combo") else self.water_combo.currentText().strip(),
            box_type=self.box_type_combo.currentText().strip(),
            box_distance=self.box_distance_input.text().strip(),
            positive_ion=self.positive_ion_input.text().strip(),
            negative_ion=self.negative_ion_input.text().strip(),
            ion_group=self.ion_group_input.text().strip(),
            salt_concentration=self.salt_conc_input.text().strip(),
            ions_mdp=self.ions_mdp_input.text().strip(),
            em_mdp=self.em_mdp_input.text().strip(),
            nvt_mdp=self.nvt_mdp_input.text().strip(),
            npt_mdp=self.npt_mdp_input.text().strip(),
            md_mdp=self.md_mdp_input.text().strip(),
            analysis_energy_terms=self.energy_terms_input.toPlainText(),
            analysis_rmsd_fit_group=self.complex_group_input.text().strip(),
            analysis_rmsd_out_group=self.receptor_group_input.text().strip(),
            analysis_rmsf_group=self.pca_group_input.text().strip(),
            analysis_gyrate_group=self.bfactor_group_input.text().strip(),
            analysis_hbond_group_1=self.receptor_group_input.text().strip(),
            analysis_hbond_group_2=self.partner_group_input.text().strip(),
            analysis_profile=self.analysis_profile_combo.currentText().strip(),
            analysis_index_file=self.analysis_index_input.text().strip(),
            analysis_complex_group=self.complex_group_input.text().strip(),
            analysis_receptor_group=self.receptor_group_input.text().strip(),
            analysis_partner_group=self.partner_group_input.text().strip(),
            analysis_snapshot_group=self.snapshot_group_input.text().strip(),
            analysis_snapshot_times_ns=self.snapshot_times_input.text().strip(),
            analysis_pca_group=self.pca_group_input.text().strip(),
            analysis_bfactor_group=self.bfactor_group_input.text().strip(),
            analysis_interaction_energy_terms=self.interaction_energy_terms_input.toPlainText(),
            docking_ligand_aux_file=getattr(self, "docking_aux_input", QLineEdit()).text().strip() if hasattr(self, "docking_aux_input") else "",
            workflow_ion_mode=self.workflow_ion_mode_combo.currentText().strip() if hasattr(self, "workflow_ion_mode_combo") else "中和 + 指定盐浓度",
            workflow_em_steps=self.workflow_em_steps_input.text().strip() if hasattr(self, "workflow_em_steps_input") else "5000",
            workflow_nvt_steps=self.workflow_nvt_steps_input.text().strip() if hasattr(self, "workflow_nvt_steps_input") else "50000",
            workflow_npt_steps=self.workflow_npt_steps_input.text().strip() if hasattr(self, "workflow_npt_steps_input") else "50000",
            workflow_md_steps=self.workflow_md_steps_input.text().strip() if hasattr(self, "workflow_md_steps_input") else "250000",
            workflow_dt_ps=self.workflow_dt_input.text().strip() if hasattr(self, "workflow_dt_input") else "0.002",
            workflow_temperature_k=self.workflow_temperature_input.text().strip() if hasattr(self, "workflow_temperature_input") else "300",
            workflow_pressure_bar=self.workflow_pressure_input.text().strip() if hasattr(self, "workflow_pressure_input") else "1.0",
            workflow_use_gpu=self.workflow_use_gpu_checkbox.isChecked() if hasattr(self, "workflow_use_gpu_checkbox") else True,
        )

    def apply_config(self, cfg: ProjectConfig) -> None:
        self.project_path_input.setText(cfg.project_path)
        self.pdb_input.setText(cfg.pdb_file)
        self.gmx_path_input.setText(cfg.gmx_path)
        for combo in (self.forcefield_combo, self.workflow_forcefield_combo):
            if combo.findText(cfg.forcefield) < 0:
                combo.addItem(cfg.forcefield)
        self.forcefield_combo.setCurrentText(cfg.forcefield)
        for combo in (self.water_combo, self.workflow_water_combo):
            if combo.findText(cfg.water_model) < 0:
                combo.addItem(cfg.water_model)
        self.water_combo.setCurrentText(cfg.water_model)
        self.box_type_combo.setCurrentText(cfg.box_type)
        self.box_distance_input.setText(cfg.box_distance)
        self.positive_ion_input.setText(cfg.positive_ion)
        self.negative_ion_input.setText(cfg.negative_ion)
        self.ion_group_input.setText(cfg.ion_group)
        self.salt_conc_input.setText(cfg.salt_concentration)
        self.ions_mdp_input.setText(cfg.ions_mdp)
        self.em_mdp_input.setText(cfg.em_mdp)
        self.nvt_mdp_input.setText(cfg.nvt_mdp)
        self.npt_mdp_input.setText(cfg.npt_mdp)
        self.md_mdp_input.setText(cfg.md_mdp)
        self.energy_terms_input.setPlainText(cfg.analysis_energy_terms)
        self.analysis_profile_combo.setCurrentText(getattr(cfg, "analysis_profile", "蛋白-小分子"))
        self.analysis_index_input.setText(getattr(cfg, "analysis_index_file", ""))
        self.complex_group_input.setText(getattr(cfg, "analysis_complex_group", cfg.analysis_rmsd_fit_group or "Complex"))
        self.receptor_group_input.setText(getattr(cfg, "analysis_receptor_group", cfg.analysis_hbond_group_1 or "Protein"))
        self.partner_group_input.setText(getattr(cfg, "analysis_partner_group", cfg.analysis_hbond_group_2 or "Ligand"))
        self.snapshot_group_input.setText(getattr(cfg, "analysis_snapshot_group", "System"))
        self.snapshot_times_input.setText(getattr(cfg, "analysis_snapshot_times_ns", "0,50,100"))
        self.pca_group_input.setText(getattr(cfg, "analysis_pca_group", cfg.analysis_rmsf_group or "Backbone"))
        self.bfactor_group_input.setText(getattr(cfg, "analysis_bfactor_group", cfg.analysis_gyrate_group or "Backbone"))
        self.interaction_energy_terms_input.setPlainText(getattr(cfg, "analysis_interaction_energy_terms", "LJ-(SR)\nCoulomb-(SR)\n0"))
        if hasattr(self, "docking_aux_input"):
            self.docking_aux_input.setText(getattr(cfg, "docking_ligand_aux_file", ""))
        if hasattr(self, "workflow_ion_mode_combo"):
            self.workflow_ion_mode_combo.setCurrentText(getattr(cfg, "workflow_ion_mode", "中和 + 指定盐浓度"))
            self.workflow_em_steps_input.setText(getattr(cfg, "workflow_em_steps", "5000"))
            self.workflow_nvt_steps_input.setText(getattr(cfg, "workflow_nvt_steps", "50000"))
            self.workflow_npt_steps_input.setText(getattr(cfg, "workflow_npt_steps", "50000"))
            self.workflow_md_steps_input.setText(getattr(cfg, "workflow_md_steps", "250000"))
            self.workflow_dt_input.setText(getattr(cfg, "workflow_dt_ps", "0.002"))
            self.workflow_temperature_input.setText(getattr(cfg, "workflow_temperature_k", "300"))
            self.workflow_pressure_input.setText(getattr(cfg, "workflow_pressure_bar", "1.0"))
            if hasattr(self, "workflow_use_gpu_checkbox"):
                self.workflow_use_gpu_checkbox.setChecked(bool(getattr(cfg, "workflow_use_gpu", True)))
            self.workflow_forcefield_combo.setCurrentText(cfg.forcefield)
            self.workflow_water_combo.setCurrentText(cfg.water_model)
            self.workflow_box_type_combo.setCurrentText(cfg.box_type)
            self.workflow_box_distance_input.setText(cfg.box_distance)
            self.workflow_positive_ion_input.setText(cfg.positive_ion)
            self.workflow_negative_ion_input.setText(cfg.negative_ion)
            self.workflow_ion_group_input.setText(cfg.ion_group)
            self.workflow_salt_conc_input.setText(cfg.salt_concentration)
        self.project_config_extensions=dict(getattr(cfg,"extensions",{}))
        self.refresh_system_info()
        self._apply_docking_ui_state()
        self._refresh_stage_panel()
        endpoint_support.restore_group_controls(self)
        if (Path(cfg.project_path) / "existing_results.json").exists():
            self.tabs.setCurrentWidget(self.analysis_tab)
        if cfg.pdb_file and Path(cfg.pdb_file).is_file() and self.docking_scanner:
            try:
                candidates = self.docking_scanner.scan(cfg.pdb_file).candidate_ligands
                explicit = [g for g in candidates if g.resname == cfg.analysis_partner_group]
                if len(explicit) == 1:
                    self.viewer_ligand_name_input.setText(explicit[0].resname)
            except Exception as exc:
                self.append_log("[INFO] 查看器配体名称需手动指定：" + str(exc) + "\n")

    def save_project_config(self) -> None:
        project_path = self.project_path_input.text().strip()
        if not project_path:
            QMessageBox.warning(self, self._translated("缺少项目路径"), self._translated("请先设置项目路径。"))
            return
        os.makedirs(project_path, exist_ok=True)
        target = Path(project_path) / "project_config.json"
        from czy_workbench.settings import save_project
        config=self.collect_config();config.extensions=dict(getattr(self,"project_config_extensions",{}))
        save_project(target,config)
        self.append_log(f"[INFO] 已保存项目配置：{target}\n")
        QMessageBox.information(self, "保存成功", f"项目配置已保存到：\n{target}")

    def load_project_config(self) -> None:
        file_path, _ = QFileDialog.getOpenFileName(self, "选择 project_config.json", self.project_path_input.text().strip() or str(Path.home()), "JSON files (*.json)")
        if not file_path:
            return
        try:
            self.load_project_config_file(file_path)
            self.append_log(f"[INFO] 已读取项目配置：{file_path}\n")
        except Exception as exc:
            QMessageBox.critical(self, "读取失败", f"无法读取配置文件：\n{exc}")

    def load_project_config_file(self,file_path,project_override=None):
        from czy_workbench.settings import load_project
        config,migration=load_project(file_path,ProjectConfig)
        if project_override is not None:config.project_path=str(project_override)
        self.apply_config(config);self.last_project_config_migration=migration
        return migration

    def _apply_docking_ui_state(self) -> None:
        if not hasattr(self, "docking_status_label"):
            return
        if DOCKING_WORKFLOW_AVAILABLE:
            self.docking_status_label.setText(self._translated_block("Docking 工作流模块：已加载，可用"))
            tooltip = self._translated_block("已成功加载 docking 工作流模块，可使用扫描、命令计划和向导入口。")
        else:
            self.docking_status_label.setText(self._translated_block(
                "Docking 工作流模块：未加载。请把 czy_docking_pipeline_module.py 放到主程序同目录。\n"
                f"导入错误：{DOCKING_WORKFLOW_IMPORT_ERROR or '未知错误'}"
            ))
            tooltip = self._translated_block("未检测到 czy_docking_pipeline_module.py，新的 Docking→MD 功能将保持只读。")
        for widget_name in [
            "docking_aux_input",
            "docking_aux_browse_button",
            "scan_docking_button",
            "export_docking_report_button",
            "generate_docking_plan_button",
            "open_docking_wizard_button",
            "apply_docking_ligand_button",
            "docking_oneclick_button",
        ]:
            widget = getattr(self, widget_name, None)
            if widget is not None:
                widget.setEnabled(DOCKING_WORKFLOW_AVAILABLE)
                widget.setToolTip(tooltip)

    def choose_docking_aux_file(self) -> None:
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "选择 ligand 辅助文件",
            self.project_path_input.text().strip() or str(Path.home()),
            "Ligand files (*.sdf *.mol2);;All files (*)",
        )
        if file_path:
            self.docking_aux_input.setText(file_path)
            self.append_log(f"[INFO] 已选择辅助 ligand 文件：{file_path}\n")

    def _docking_scan_candidates_as_dicts(self) -> List[Dict[str, object]]:
        report = getattr(self, "docking_scan_report", None)
        if report is None:
            return []
        out: List[Dict[str, object]] = []
        for item in list(getattr(report, "candidate_ligands", []) or []):
            label = f"{item.resname}:{item.resid} chain={item.chain} atoms={item.atom_count}"
            out.append({
                "label": label,
                "resname": item.resname,
                "resid": item.resid,
                "chain": item.chain,
                "atom_count": item.atom_count,
                "classification": item.classification,
                "note": item.note,
            })
        return out

    def _selected_docking_ligand(self) -> Optional[Dict[str, object]]:
        candidates = self._docking_scan_candidates_as_dicts()
        if not candidates:
            return None
        table = getattr(self, "docking_scan_table", None)
        if table is not None:
            for row in range(table.rowCount()):
                item = table.item(row, 0)
                if item and item.checkState() == Qt.Checked:
                    idx = item.data(Qt.UserRole)
                    if isinstance(idx, int) and 0 <= idx < len(candidates):
                        return candidates[idx]
        if len(candidates) == 1:
            return candidates[0]
        choice = self._choose_candidate("选择真正的 ligand", "检测到多个候选小分子，请确认真正的配体：", candidates)
        return choice

    def _populate_docking_scan_table(self) -> None:
        table = self.docking_scan_table
        report = getattr(self, "docking_scan_report", None)
        table.setRowCount(0)
        if report is None:
            return
        groups = list(getattr(report, "het_groups", []) or [])
        default_checked = None
        candidate_lookup: List[int] = []
        for i, group in enumerate(groups):
            row = table.rowCount()
            table.insertRow(row)
            check_item = QTableWidgetItem()
            check_item.setFlags(check_item.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            if group.classification == "candidate_ligand":
                candidate_idx = len(candidate_lookup)
                candidate_lookup.append(i)
                check_item.setData(Qt.UserRole, candidate_idx)
                check_item.setCheckState(Qt.Checked if default_checked is None else Qt.Unchecked)
                if default_checked is None:
                    default_checked = row
            else:
                check_item.setData(Qt.UserRole, -1)
                check_item.setCheckState(Qt.Unchecked)
            table.setItem(row, 0, check_item)
            table.setItem(row, 1, QTableWidgetItem(group.classification))
            table.setItem(row, 2, QTableWidgetItem(group.resname))
            table.setItem(row, 3, QTableWidgetItem(group.resid))
            table.setItem(row, 4, QTableWidgetItem(group.chain))
            table.setItem(row, 5, QTableWidgetItem(str(group.atom_count)))
            table.setItem(row, 6, QTableWidgetItem(group.note or ""))
        table.resizeColumnsToContents()

    def scan_docking_complex(self) -> None:
        if not DOCKING_WORKFLOW_AVAILABLE or self.docking_scanner is None:
            QMessageBox.warning(self, "模块不可用", "未加载 czy_docking_pipeline_module.py，无法执行 Docking 扫描。")
            return
        pdb_path = self.pdb_input.text().strip()
        if not pdb_path:
            QMessageBox.warning(self, "缺少 PDB 文件", "请先在“项目配置”里选择 docking 后的复合物 PDB。")
            return
        if not Path(pdb_path).exists():
            QMessageBox.warning(self, "文件不存在", f"PDB 文件不存在：\n{pdb_path}")
            return
        try:
            report = self.docking_scanner.scan(pdb_path)
        except Exception as exc:
            QMessageBox.critical(self, self._translated("扫描失败"), self._translated_block(f"无法扫描复合物 PDB：\n{exc}"))
            return

        self.docking_scan_report = report
        self._populate_docking_scan_table()

        lines = [
            f"复合物 PDB：{report.pdb_path}",
            f"蛋白链：{', '.join(report.protein_chains) if report.protein_chains else '未检测到'}",
            f"ATOM 记录数：{report.total_atom_records}",
            f"HETATM 记录数：{report.total_hetatm_records}",
            f"候选 ligand 数量：{len(report.candidate_ligands)}",
        ]
        if getattr(report, "warnings", None):
            lines.append("")
            lines.append("警告：")
            lines.extend(f"- {w}" for w in report.warnings)
        candidates = self._docking_scan_candidates_as_dicts()
        if candidates:
            lines.append("")
            lines.append("候选 ligand：")
            lines.extend(f"- {c['label']}" for c in candidates)
        self.docking_scan_summary.setPlainText("\n".join(lines))
        self.append_log(f"[INFO] 已完成 Docking PDB 扫描：{pdb_path}\n")
        if len(report.candidate_ligands) == 0:
            self.append_log("[INFO] 无自动配体候选。查看已有轨迹和 MMPBSA 使用拓扑/index 的明确选择，无需重新对接；新建 Docking→MD 需先确认配体。\n")

    def export_docking_scan_report(self) -> None:
        report = getattr(self, "docking_scan_report", None)
        if report is None:
            QMessageBox.warning(self, "没有扫描结果", "请先执行“扫描当前 Docking PDB”。")
            return
        project = self.project_path_input.text().strip() or str(Path.home())
        default_path = str((Path(project) / "analysis" / "docking_scan_report.json").expanduser())
        file_path, _ = QFileDialog.getSaveFileName(self, "导出 Docking 扫描报告", default_path, "JSON files (*.json)")
        if not file_path:
            return
        Path(file_path).parent.mkdir(parents=True, exist_ok=True)
        Path(file_path).write_text(json.dumps(report.to_json_dict(), ensure_ascii=False, indent=2), encoding="utf-8")
        self.append_log(f"[INFO] 已导出 Docking 扫描报告：{file_path}\n")
        QMessageBox.information(self, "导出完成", f"已导出：\n{file_path}")

    def apply_selected_docking_ligand(self) -> None:
        ligand = self._selected_docking_ligand()
        if ligand is None:
            QMessageBox.warning(self, "未选择 ligand", "请先扫描复合物，并勾选或选择真正的 ligand。")
            return
        self.analysis_profile_combo.setCurrentText("蛋白-小分子")
        self.apply_analysis_profile(show_feedback=True)
        label = str(ligand.get("label", ""))
        self.append_log(self._translated_block(f"[INFO] 已确认真实 ligand：{label}\n"))
        QMessageBox.information(
            self,
            self._translated("已确认 ligand"),
            self._translated_block(f"当前选中的配体为：\n{label}\n\n后续 Docking→MD 规划将以它为准。"),
        )

    def _extension_root_for_docking(self) -> str:
        status = self.extension_status or self._detect_extensions_info()
        root = str(status.get("root") or "").strip()
        if root:
            return root
        return str((Path(__file__).resolve().parent / "czy_gromacs_extensions").resolve())

    def _render_docking_command_step(self, step) -> str:
        command = getattr(step, "command", "")
        shell = bool(getattr(step, "shell", False))
        if isinstance(command, (list, tuple)):
            rendered = " ".join(shell_quote(str(part)) for part in command)
        else:
            rendered = str(command)
        if shell:
            return rendered
        return rendered

    def generate_docking_command_plan(self) -> None:
        if not DOCKING_WORKFLOW_AVAILABLE or DockWorkflowPaths is None or DockWorkflowConfig is None:
            QMessageBox.warning(self, "模块不可用", "未加载 docking 工作流模块，无法生成命令计划。")
            return
        project = self.project_path_input.text().strip()
        pdb_path = self.pdb_input.text().strip()
        if not project or not pdb_path:
            QMessageBox.warning(self, "信息不完整", "请先设置项目路径和 docking 复合物 PDB。")
            return
        ligand = self._selected_docking_ligand()
        if ligand is None:
            QMessageBox.warning(self, "未确认 ligand", "请先扫描复合物，并确认真正的 ligand。")
            return

        self.apply_workflow_parameter_panel(regenerate_mdps=False, silent=True)
        os.makedirs(project, exist_ok=True)
        paths = DockWorkflowPaths(
            project_dir=project,
            complex_pdb=pdb_path,
            ligand_aux=self.docking_aux_input.text().strip() or None,
        )
        cfg = DockWorkflowConfig(
            strict_mode=True,
            auto_fix_names=True,
            remove_input_hydrogens=True,
            forcefield=self.forcefield_combo.currentText().strip(),
            water_model=self.water_combo.currentText().strip(),
            ligand_resname="LIG",
            ligand_charge=None,
            ligand_forcefield="gaff2",
            box_type=self.workflow_box_type_combo.currentText().strip() if hasattr(self, "workflow_box_type_combo") else self.box_type_combo.currentText().strip(),
            box_distance_nm=float((self.workflow_box_distance_input.text().strip() if hasattr(self, "workflow_box_distance_input") else self.box_distance_input.text().strip()) or "1.0"),
            neutralize=True,
            positive_ion=self.workflow_positive_ion_input.text().strip() if hasattr(self, "workflow_positive_ion_input") else (self.positive_ion_input.text().strip() or "NA"),
            negative_ion=self.workflow_negative_ion_input.text().strip() if hasattr(self, "workflow_negative_ion_input") else (self.negative_ion_input.text().strip() or "CL"),
        )

        preview_blocks: List[str] = []

        if DockingWorkflowPlanner is not None and hasattr(DockingWorkflowPlanner, 'build_full_pipeline_steps'):
            planner = DockingWorkflowPlanner(self._extension_root_for_docking())
            gmx_cmd = self.gmx_path_input.text().strip() or "gmx"
            steps = planner.build_full_pipeline_steps(paths, cfg, ligand, gmx_cmd=gmx_cmd)
            for step in steps:
                preview_blocks.append(f"[{step.title}]\ncd {step.cwd}\n{self._render_docking_command_step(step)}")
        else:
            try:
                commands, sequence, _, _ = self._build_oneclick_command_plan()
            except Exception as exc:
                QMessageBox.warning(self, self._translated("生成失败"), self._translated_block(f"无法生成 Docking→MD 命令计划：\n{exc}"))
                return

            for idx, command in enumerate(commands):
                stage_key, action = sequence[idx] if idx < len(sequence) else ("custom", f"Step {idx + 1}")
                stage_title = next((stage.title for stage in DOCKING_STAGES if stage.key == stage_key), stage_key)
                preview_blocks.append(f"[{stage_title} / {action}]\ncd {project}\n{command}")

        preview_lines = [
            f"项目目录：{project}",
            f"复合物 PDB：{pdb_path}",
            f"当前确认 ligand：{ligand.get('label', '')}",
            f"辅助 ligand 文件：{paths.ligand_aux or '未提供；新建配体参数前需要补充明确的化学结构文件'}",
            "",
            "严格模式：开启（检测到标准残基缺失重原子将阻止继续）",
            "计划输出文件：",
            f"- {paths.protein_only_pdb}",
            f"- {paths.ligand_only_pdb}",
            f"- {paths.protein_cleaned_pdb}",
            f"- {paths.protein_processed_gro}",
            f"- {paths.ligand_gmx_top} / {paths.ligand_gmx_gro} / {paths.ligand_itp}",
            f"- {paths.complex_gro}",
            f"- {paths.topol_top}",
            "",
            "建议命令步骤：",
            *(preview_blocks if preview_blocks else ["- 当前未生成任何步骤"]),
        ]
        self.docking_plan_preview.setPlainText(self._translated_block("\n\n".join(preview_lines)))
        self.append_log("[INFO] 已生成 Docking→MD 命令计划预览\n")

    def open_docking_pipeline_wizard(self) -> None:
        from czy_workflow_wizard import show_config_wizard
        show_config_wizard(self)

    def _reset_docking_stage_list(self) -> None:
        self.docking_stage_status = {stage.key: "pending" for stage in DOCKING_STAGES}
        self.docking_stage_notes = {}
        for row, stage in enumerate(DOCKING_STAGES):
            item = self.stage_list.item(row)
            if item is not None:
                item.setText(self._translated_block(f"○ {stage.title}\n{stage.description}"))
        self.stage_list.setCurrentRow(0)
        self._refresh_stage_panel()

    def _stage_row_for_key(self, stage_key: str) -> int:
        for idx, stage in enumerate(DOCKING_STAGES):
            if stage.key == stage_key:
                return idx
        return 0

    def _set_docking_stage_status(self, stage_key: str, status: str, note: str = "") -> None:
        self.docking_stage_status[stage_key] = status
        if note:
            self.docking_stage_notes[stage_key] = note
        row = self._stage_row_for_key(stage_key)
        item = self.stage_list.item(row)
        if item is None:
            return
        stage = DOCKING_STAGES[row]
        prefix = {"pending":"○", "running":"▶", "done":"✓", "failed":"✗", "ready":"●"}.get(status, "○")
        suffix = self.docking_stage_notes.get(stage_key, "")
        item.setText(self._translated_block(f"{prefix} {stage.title}\n{suffix or stage.description}"))
        if status in {"running", "failed", "done"}:
            self.stage_list.setCurrentRow(row)
        self._refresh_stage_panel()

    def _docking_stage_note_for(self, stage_key: str) -> str:
        notes = {
            "import_pdb": "导入并验证复合物 PDB 路径，准备当前项目目录。",
            "identify_ligand": "必须只确认 1 个真实 ligand。若检测到多个候选，会要求人工确认。",
            "clean_protein": "自动提取 protein_only.pdb，清洗命名、去掉输入氢，并执行 pdb2gmx。",
            "parameterize_ligand": "优先使用用户提供的 sdf/mol2；未提供时尝试使用 ligand_only.pdb 走 AmberTools 参数化。",
            "assemble_complex": "自动生成 ligand.itp、位置限制文件，并与蛋白合并为 complex.gro / topol.top。",
            "solvate_ions": "自动 editconf、solvate、修正 SOL 计数，并执行 genion 中和。",
            "em": "能量最小化。",
            "nvt": "恒温平衡。",
            "npt": "恒压平衡。",
            "md": "生产模拟。当前默认是测试版 md.mdp。",
            "analysis": "本版不会自动跑完整分析，但会把结果留给进阶模式分析页继续处理。",
        }
        return notes.get(stage_key, "")

    def _infer_ligand_charge(self,ligand_aux,ligand_pdb):
        from czy_workbench.core import chemical_request
        if not ligand_aux:raise ValueError('新建配体参数需要明确键级、手性和质子化状态的 SDF/MOL/标准 MOL2；不能从 PDB 原子名猜测净电荷。')
        result=chemical_request('formal_charge',path=str(Path(ligand_aux).resolve()))
        self.last_ligand_chemical_identity=result
        return int(result['formal_charge'])

    def _ensure_oneclick_mdps(self, project: str) -> None:
        for stage_key in ['genion','em','nvt','npt','md']:
            name = self.command_builder.stage_mdp_name(stage_key)
            path = Path(project) / name
            if not path.exists():
                values = self.default_mdp_values(stage_key)
                write_scientific_text(path,self.generate_mdp_text_from_values(stage_key, values),"Generate missing MDP")

    def _oneclick_extension_root(self) -> str:
        return self._extension_root_for_docking()

    def _build_oneclick_command_plan(self) -> Tuple[List[str], List[Tuple[str, str]], str, Optional[Dict[str, object]]]:
        if not DOCKING_WORKFLOW_AVAILABLE:
            raise RuntimeError('未加载 docking 工作流模块。')
        project = self.project_path_input.text().strip()
        pdb_path = self.pdb_input.text().strip()
        if not project or not pdb_path:
            raise RuntimeError('请先设置项目路径和 docking 复合物 PDB。')
        ligand = self._selected_docking_ligand()
        if ligand is None:
            raise RuntimeError('请先扫描复合物，并确认真正的 ligand。')
        candidates = self._docking_scan_candidates_as_dicts()
        checked = [c for c in candidates if ligand and c.get('label') == ligand.get('label')]
        if len(candidates) > 1 and not checked:
            raise RuntimeError('检测到多个候选 ligand，但当前没有明确确认的唯一配体。')

        ff_name = self.workflow_forcefield_combo.currentText().strip().lower()
        if not ff_name.startswith("amber"):
            raise RuntimeError("当前一键新建流程实现的是 AMBER 蛋白 + GAFF2 配体。其他力场需要一致的配体参数方案，请导入已验证体系；不能直接混用。")

        from czy_docking_pipeline_module import validate_oneclick_components
        validate_oneclick_components(pdb_path, ligand)

        os.makedirs(project, exist_ok=True)
        self._ensure_oneclick_mdps(project)
        gmx_cmd = self.gmx_path_input.text().strip() or 'gmx'
        gmx_q = shell_quote(gmx_cmd)
        ext_root = self._oneclick_extension_root()
        conda_env = shell_quote(str(Path(ext_root) / 'conda_env'))
        module_q = repr(str(Path(__file__).resolve().parent / 'czy_docking_pipeline_module.py'))
        py_q = shell_quote(sys.executable)
        paths = DockWorkflowPaths(project_dir=project, complex_pdb=pdb_path, ligand_aux=self.docking_aux_input.text().strip() or None)
        ligand_aux = paths.ligand_aux or ''
        ligand_input = ligand_aux or paths.ligand_only_pdb
        ligand_fi = Path(ligand_input).suffix.lower().lstrip('.') or 'pdb'
        ligand_charge = self._infer_ligand_charge(ligand_aux, str(Path(project) / paths.ligand_only_pdb))
        self.apply_workflow_parameter_panel(regenerate_mdps=False, silent=True)
        ff = self.workflow_forcefield_combo.currentText().strip() if hasattr(self, 'workflow_forcefield_combo') else self.forcefield_combo.currentText().strip()
        water = self.workflow_water_combo.currentText().strip() if hasattr(self, 'workflow_water_combo') else self.water_combo.currentText().strip()
        water_for_pdb2gmx = water.lower()
        from czy_workbench.water import solvent_source
        solvent_coordinates=solvent_source(gmx_cmd,ff,water,project)

        tleap_path = Path(project) / 'tleap_ligand.in'
        write_scientific_text(tleap_path,
            'source leaprc.gaff2\n'
            f'LIG = loadmol2 {paths.ligand_bcc_mol2}\n'
            f'loadamberparams {paths.ligand_frcmod}\n'
            'check LIG\n'
            f'saveamberparm LIG {paths.ligand_prmtop} {paths.ligand_inpcrd}\n'
            'savepdb LIG ligand_leap.pdb\n'
            'quit\n',
            reason='Ligand parameterization template generation'
        )

        prefix = 'export PATH="$HOME/.local/bin:$PATH" && '
        cmds: List[str] = []
        seq: List[Tuple[str, str]] = []

        extract_py = (
            'import importlib.util; '
            f"import sys, importlib.util; spec=importlib.util.spec_from_file_location('czydock', {module_q}); m=importlib.util.module_from_spec(spec); sys.modules['czydock']=m; spec.loader.exec_module(m); "
            'ex=m.StructureExtractor(); '
            f"ex.extract_protein_and_ligand({pdb_path!r}, {str(Path(project)/paths.protein_only_pdb)!r}, {str(Path(project)/paths.ligand_only_pdb)!r}, {ligand['resname']!r}, {ligand['resid']!r}, {ligand['chain']!r}); "
            'print("protein/ligand extraction done")'
        )
        cmds.append(python_script_command(extract_py, python_cmd=py_q, script_name="_extract_protein_ligand.py", expected_outputs=[dict(path=paths.protein_only_pdb,format='pdb'),dict(path=paths.ligand_only_pdb,format='pdb')]))
        seq.append(('import_pdb', '提取蛋白与配体'))

        clean_py = (
            'import importlib.util; '
            f"import sys, importlib.util; spec=importlib.util.spec_from_file_location('czydock', {module_q}); m=importlib.util.module_from_spec(spec); sys.modules['czydock']=m; spec.loader.exec_module(m); "
            'cl=m.ProteinCleaner(); '
            f"r=cl.clean({str(Path(project)/paths.protein_only_pdb)!r}, {str(Path(project)/paths.protein_cleaned_pdb)!r}, remove_h=True, auto_fix_names=True); print(r.to_json_dict())"
        )
        cmds.append(python_script_command(clean_py, python_cmd=py_q, script_name="_clean_protein.py", expected_outputs=[dict(path=paths.protein_cleaned_pdb,format='pdb')]))
        seq.append(('clean_protein', '蛋白清洗'))

        integrity_py = (
            'import importlib.util, json; '
            f"import sys, importlib.util; spec=importlib.util.spec_from_file_location('czydock', {module_q}); m=importlib.util.module_from_spec(spec); sys.modules['czydock']=m; spec.loader.exec_module(m); "
            'ck=m.ProteinIntegrityChecker(); '
            f"rep=ck.validate({str(Path(project)/paths.protein_cleaned_pdb)!r}); print(json.dumps(rep.to_json_dict(), ensure_ascii=False)); "
            '(_ for _ in ()).throw(SystemExit(rep.format_failure_message())) if not rep.passed else None'
        )
        cmds.append(python_script_command(integrity_py, python_cmd=py_q, script_name="_integrity_check.py", expected_outputs=[dict(path=paths.protein_cleaned_pdb,format='pdb',fresh=False)]))
        seq.append(('clean_protein', '严格完整性检查'))

        cmds.append(f"{gmx_q} pdb2gmx -f {shell_quote(paths.protein_cleaned_pdb)} -o {shell_quote(paths.protein_processed_gro)} -p {shell_quote(paths.protein_top)} -ff {shell_quote(ff)} -water {shell_quote(water_for_pdb2gmx)} -ignh")
        seq.append(('clean_protein', 'pdb2gmx'))

        cmds.append(prefix + f"micromamba run -p {conda_env} antechamber -i {shell_quote(ligand_input)} -fi {shell_quote(ligand_fi)} -o {shell_quote(paths.ligand_bcc_mol2)} -fo mol2 -c bcc -at gaff2 -nc {ligand_charge} -rn LIG -s 2")
        seq.append(('parameterize_ligand', 'Antechamber'))
        cmds.append(prefix + f"micromamba run -p {conda_env} parmchk2 -i {shell_quote(paths.ligand_bcc_mol2)} -f mol2 -o {shell_quote(paths.ligand_frcmod)} -s gaff2")
        seq.append(('parameterize_ligand', 'parmchk2'))
        cmds.append(prefix + f"micromamba run -p {conda_env} tleap -f {shell_quote(tleap_path.name)}")
        seq.append(('parameterize_ligand', 'tleap'))
        parmed_py=(
            'import parmed as pmd; '
            f"lig=pmd.load_file({paths.ligand_prmtop!r}, {paths.ligand_inpcrd!r}); "
            f"lig.save({paths.ligand_gmx_top!r}, format='gromacs', overwrite=True); lig.save({paths.ligand_gmx_gro!r}, format='gro', overwrite=True); print('ParmEd conversion done')"
        )
        cmds.append(python_script_command(parmed_py, python_cmd=prefix + f"micromamba run -p {conda_env} python", script_name="_parmed_convert.py", expected_outputs=[dict(path=paths.ligand_gmx_top,format='top'),dict(path=paths.ligand_gmx_gro,format='gro')]))
        seq.append(('parameterize_ligand', 'ParmEd 转 GROMACS'))

        ligand_itp_py=(
            'import importlib.util; '
            f"import sys, importlib.util; spec=importlib.util.spec_from_file_location('czydock', {module_q}); m=importlib.util.module_from_spec(spec); sys.modules['czydock']=m; spec.loader.exec_module(m); "
            f"m.make_ligand_itp_from_gmx_top({paths.ligand_gmx_top!r}, {paths.ligand_itp!r}); print('ligand.itp done')"
        )
        cmds.append(python_script_command(ligand_itp_py, python_cmd=py_q, script_name="_ligand_itp.py", expected_outputs=[dict(path=paths.ligand_itp,format='top')]))
        seq.append(('assemble_complex', '生成 ligand.itp'))
        cmds.append(f"printf '0\n' | {gmx_q} genrestr -f {shell_quote(paths.ligand_gmx_gro)} -o {shell_quote(paths.ligand_posre_itp)} -fc 1000 1000 1000")
        seq.append(('assemble_complex', '生成 posre_LIG.itp'))
        merge_py=(
            'import importlib.util; '
            f"import sys, importlib.util; spec=importlib.util.spec_from_file_location('czydock', {module_q}); m=importlib.util.module_from_spec(spec); sys.modules['czydock']=m; spec.loader.exec_module(m); "
            f"m.merge_protein_and_ligand_gro({paths.protein_processed_gro!r}, {paths.ligand_gmx_gro!r}, {paths.complex_gro!r}); "
            f"m.build_combined_topology({paths.protein_top!r}, {paths.ligand_itp!r}, {paths.topol_top!r}, ligand_mol_name='LIG'); print('complex/topology assembled')"
        )
        cmds.append(python_script_command(merge_py, python_cmd=py_q, script_name="_merge_complex.py", expected_outputs=[dict(path=paths.complex_gro,format='gro'),dict(path=paths.topol_top,format='top')]))
        seq.append(('assemble_complex', '组装 complex.gro / topol.top'))

        box_distance = self.workflow_box_distance_input.text().strip() if hasattr(self, 'workflow_box_distance_input') else (self.box_distance_input.text().strip() or '1.0')
        box_type = self.workflow_box_type_combo.currentText().strip() if hasattr(self, 'workflow_box_type_combo') else self.box_type_combo.currentText().strip()
        cmds.append(f"{gmx_q} editconf -f {shell_quote(paths.complex_gro)} -o boxed.gro -c -d {box_distance or '1.0'} -bt {shell_quote(box_type)}")
        seq.append(('solvate_ions', '建立盒子'))
        cmds.append(f"{gmx_q} solvate -cp boxed.gro -cs {shell_quote(solvent_coordinates)} -o solv.gro -p {shell_quote(paths.topol_top)}")
        seq.append(('solvate_ions', '加水'))
        repair_py=(
            'from pathlib import Path; '
            'lines=Path("solv.gro").read_text().splitlines(); n=int(lines[1].strip()); atoms=lines[2:2+n]; '
            'sol_count=len([ln for ln in atoms if ln[5:10].strip()=="SOL" and ln[10:15].strip()=="OW"]); '
            'import importlib.util; '
            f"import sys, importlib.util; spec=importlib.util.spec_from_file_location('czydock', {module_q}); m=importlib.util.module_from_spec(spec); sys.modules['czydock']=m; spec.loader.exec_module(m); "
            f"m.repair_solvent_count({paths.topol_top!r}, sol_count); print(sol_count)"
        )
        cmds.append(python_script_command(repair_py, python_cmd=py_q, script_name="_repair_solvent_count.py", expected_outputs=[dict(path=paths.topol_top,format='top')]))
        seq.append(('solvate_ions', '修正 SOL 计数'))
        cmds.append(f"{gmx_q} grompp -f {shell_quote(self.command_builder.stage_mdp_name('genion'))} -c solv.gro -p {shell_quote(paths.topol_top)} -o ions.tpr")
        seq.append(('solvate_ions', '生成 ions.tpr'))
        ion_group = self.workflow_ion_group_input.text().strip() if hasattr(self, 'workflow_ion_group_input') else (self.ion_group_input.text().strip() or 'SOL')
        ion_mode = self._workflow_ion_mode_value()
        p_ion_name = self.workflow_positive_ion_input.text().strip() if hasattr(self, 'workflow_positive_ion_input') else (self.positive_ion_input.text().strip() or 'NA')
        n_ion_name = self.workflow_negative_ion_input.text().strip() if hasattr(self, 'workflow_negative_ion_input') else (self.negative_ion_input.text().strip() or 'CL')
        salt_conc = self.workflow_salt_conc_input.text().strip() if hasattr(self, 'workflow_salt_conc_input') else (self.salt_conc_input.text().strip() or '0.15')
        genion_extra = '' if '仅中和' in ion_mode else f" -conc {shell_quote(salt_conc or '0.15')}"
        cmds.append(f"printf {shell_quote(ion_group + '\n')} | {gmx_q} genion -s ions.tpr -o solv_ions.gro -p {shell_quote(paths.topol_top)} -pname {shell_quote(p_ion_name or 'NA')} -nname {shell_quote(n_ion_name or 'CL')} -neutral{genion_extra}")
        seq.append(('solvate_ions', '加离子中和'))

        cmds.append(f"{gmx_q} grompp -f {shell_quote(self.command_builder.stage_mdp_name('em'))} -c solv_ions.gro -p {shell_quote(paths.topol_top)} -o em.tpr")
        seq.append(('em', 'EM 预处理'))
        em_gpu_flags = self._gpu_flags_for_stage("em")
        nvt_gpu_flags = self._gpu_flags_for_stage("nvt")
        npt_gpu_flags = self._gpu_flags_for_stage("npt")
        md_gpu_flags = self._gpu_flags_for_stage("md")
        cmds.append(f"{gmx_q} mdrun -deffnm em{em_gpu_flags}")
        seq.append(('em', 'EM'))
        cmds.append(f"{gmx_q} grompp -f {shell_quote(self.command_builder.stage_mdp_name('nvt'))} -c em.gro -r em.gro -p {shell_quote(paths.topol_top)} -o nvt.tpr")
        seq.append(('nvt', 'NVT 预处理'))
        cmds.append(f"{gmx_q} mdrun -deffnm nvt{nvt_gpu_flags}")
        seq.append(('nvt', 'NVT'))
        cmds.append(f"{gmx_q} grompp -f {shell_quote(self.command_builder.stage_mdp_name('npt'))} -c nvt.gro -r nvt.gro -t nvt.cpt -p {shell_quote(paths.topol_top)} -o npt.tpr")
        seq.append(('npt', 'NPT 预处理'))
        cmds.append(f"{gmx_q} mdrun -deffnm npt{npt_gpu_flags}")
        seq.append(('npt', 'NPT'))
        cmds.append(f"{gmx_q} grompp -f {shell_quote(self.command_builder.stage_mdp_name('md'))} -c npt.gro -t npt.cpt -p {shell_quote(paths.topol_top)} -o md.tpr")
        seq.append(('md', 'MD 预处理'))
        cmds.append(f"{gmx_q} mdrun -deffnm md{md_gpu_flags}")
        seq.append(('md', 'Production MD'))
        return cmds, seq, project, ligand

    def _workflow_state_path(self, project: Optional[str] = None) -> Path:
        project_dir = (project or self.last_oneclick_project or self.project_path_input.text().strip()).strip()
        if not project_dir:
            return Path.cwd() / 'workflow_state.json'
        return Path(project_dir) / 'workflow_state.json'

    def _sequence_to_state_items(self, sequence: List[Tuple[str, str]]) -> List[Dict[str, str]]:
        return [{"stage_key": stage_key, "title": title} for stage_key, title in sequence]

    def _sequence_from_state_items(self, items: object) -> List[Tuple[str, str]]:
        seq: List[Tuple[str, str]] = []
        if not isinstance(items, list):
            return seq
        for item in items:
            if isinstance(item, dict):
                seq.append((str(item.get('stage_key', '')), str(item.get('title', ''))))
            elif isinstance(item, (list, tuple)) and len(item) >= 2:
                seq.append((str(item[0]), str(item[1])))
        return seq

    def _write_workflow_state(
        self,
        *,
        status: str,
        project: Optional[str] = None,
        commands: Optional[List[str]] = None,
        sequence: Optional[List[Tuple[str, str]]] = None,
        current_index: Optional[int] = None,
        failure_message: str = '',
        exit_code: Optional[int] = None,
    ) -> None:
        if self.docking_run_mode != 'oneclick' and not project and not self.last_oneclick_project:
            return
        state_path = self._workflow_state_path(project)
        state_path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            'status': status,
            'project': project or self.last_oneclick_project or self.project_path_input.text().strip(),
            'complex_pdb': self.pdb_input.text().strip(),
            'ligand_aux': self.docking_aux_input.text().strip(),
            'commands': list(commands if commands is not None else self.last_oneclick_commands),
            'sequence': self._sequence_to_state_items(sequence if sequence is not None else self.last_oneclick_sequence),
            'current_index': int(current_index if current_index is not None else max(self.runner.current_index, 0)),
            'failure_message': failure_message,
            'exit_code': exit_code,
            'stage_status': dict(self.docking_stage_status),
            'stage_notes': dict(self.docking_stage_notes),
            'queue_label': self.queue_label.text() if hasattr(self, 'queue_label') else '',
            'current_command': self.current_command_text,
            'last_output_tail': self.current_command_output_buffer[-6000:],
            'ligand': self.last_oneclick_ligand or {},
        }
        try:
            from czy_workbench.safety import workflow_seal
            from czy_workbench.core import atomic_json
            try:
                payload['integrity'] = workflow_seal(payload['project'], asdict(self.collect_config()),
                    payload['commands'], [payload['complex_pdb'], payload['ligand_aux']])
            except (OSError, ValueError) as exc:
                payload['integrity_error'] = str(exc)
            atomic_json(state_path, payload)
        except Exception as exc:
            self.append_log(f"[WARN] 无法写入 workflow_state.json：{exc}\n")

    def _load_workflow_state(self, project: Optional[str] = None) -> Optional[Dict[str, object]]:
        state_path = self._workflow_state_path(project)
        if not state_path.exists():
            return None
        try:
            data = json.loads(state_path.read_text(encoding='utf-8'))
            if isinstance(data, dict):
                return data
        except Exception as exc:
            self.append_log(f"[WARN] 读取 workflow_state.json 失败：{exc}\n")
        return None

    def _is_resumable_workflow_state(self, state: Optional[Dict[str, object]]) -> bool:
        if not isinstance(state, dict):
            return False
        if str(state.get('status', '')) not in {'failed', 'stopped', 'running', 'planned'}:
            return False
        commands = state.get('commands')
        if not isinstance(commands, list) or not commands:
            return False
        try:
            current_index = int(state.get('current_index', 0))
        except Exception:
            return False
        return 0 <= current_index < len(commands)

    def _restore_stage_ui_from_state(self, state: Dict[str, object]) -> None:
        self._reset_docking_stage_list()
        saved_status = state.get('stage_status') if isinstance(state.get('stage_status'), dict) else {}
        saved_notes = state.get('stage_notes') if isinstance(state.get('stage_notes'), dict) else {}
        for stage in DOCKING_STAGES:
            status = str(saved_status.get(stage.key, 'pending'))
            note = str(saved_notes.get(stage.key, self._docking_stage_note_for(stage.key)))
            self._set_docking_stage_status(stage.key, status, note)

    def _ask_resume_workflow_choice(self, state: Dict[str, object]) -> str:
        status = str(state.get('status', 'failed'))
        commands = state.get('commands') if isinstance(state.get('commands'), list) else []
        try:
            current_index = int(state.get('current_index', 0))
        except Exception:
            current_index = 0
        seq = self._sequence_from_state_items(state.get('sequence'))
        stage_title = ''
        if 0 <= current_index < len(seq):
            stage_title = seq[current_index][1]
        elif 0 <= current_index < len(commands):
            stage_title = f'第 {current_index + 1} 条命令'
        failure_message = str(state.get('failure_message', '')).strip()
        status_map = {
            'failed': '上一次任务在中途报错停止。',
            'stopped': '上一次任务被手动停止。',
            'running': '检测到上一次任务可能未完整结束（例如程序关闭或崩溃）。',
            'planned': '检测到项目目录中存在尚未完成的 workflow_state.json。',
        }
        detail = status_map.get(status, '检测到项目目录中存在未完成的工作流状态。')
        if stage_title:
            detail += f"\n当前可从：{stage_title} 继续。"
        if failure_message:
            detail += f"\n记录的失败信息：{failure_message}"
        detail += "\n\n选择“从失败步骤继续”会只重跑当前失败步骤及其后续，不会从第一步重新开始。"

        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Question)
        box.setWindowTitle('发现可续跑的 Docking→MD 状态')
        box.setText(detail)
        resume_btn = box.addButton('从失败步骤继续', QMessageBox.ButtonRole.AcceptRole)
        restart_btn = box.addButton('从头重跑', QMessageBox.ButtonRole.DestructiveRole)
        cancel_btn = box.addButton('取消', QMessageBox.ButtonRole.RejectRole)
        box.exec()
        clicked = box.clickedButton()
        if clicked is resume_btn:
            return 'resume'
        if clicked is restart_btn:
            return 'restart'
        return 'cancel'

    def _start_oneclick_run(
        self,
        commands: List[str],
        sequence: List[Tuple[str, str]],
        project: str,
        ligand: Optional[Dict[str, object]],
        *,
        restore_state: Optional[Dict[str, object]] = None,
        resume_message: str = ''
    ) -> None:
        if hasattr(self,'workbench') and self.workbench.controller.busy():
            QMessageBox.warning(self, '已有计算运行中', '请先等待工作台任务结束。')
            return
        if hasattr(self.runner, 'reserve_project') and not self.runner.reserve_project(project):
            QMessageBox.warning(self, '项目正在使用', '另一本地执行器正在使用该项目，不会覆盖状态或重复执行。')
            return
        if restore_state is None:
            self._reset_docking_stage_list()
            self._set_docking_stage_status('import_pdb', 'done', '已确认项目路径与复合物 PDB')
            ligand_note = f"已确认 ligand：{(ligand or {}).get('label', '')}"
            self._set_docking_stage_status('identify_ligand', 'done', ligand_note)
            self._set_docking_stage_status('clean_protein', 'ready', self._docking_stage_note_for('clean_protein'))
        else:
            self._restore_stage_ui_from_state(restore_state)
            if sequence:
                first_stage = sequence[0][0]
                self._set_docking_stage_status(first_stage, 'ready', self._docking_stage_note_for(first_stage))

        self.last_oneclick_commands = list(commands)
        self.last_oneclick_sequence = list(sequence)
        self.last_oneclick_project = project
        self.last_oneclick_ligand = ligand or {}
        self.current_command_text = ''
        self.current_command_output_buffer = ''
        self.docking_run_mode = 'oneclick'
        self.docking_command_stage_sequence = list(sequence)
        self.queue_label.setText(f"正在执行 Docking→MD 队列：第 0 / {len(commands)} 条命令")
        if resume_message:
            self.docking_failure_hint_label.setText(resume_message)
        else:
            self.docking_failure_hint_label.setText('运行状态：运行中。若某一步失败，再次点击“一键 Docking→MD”即可选择从失败步骤继续。')
        self._write_workflow_state(status='planned', project=project, commands=commands, sequence=sequence, current_index=0)
        self.tabs.setCurrentWidget(self.log_tab)
        self.runner.run_many(commands, project)

    def _resume_oneclick_from_state(self, state: Dict[str, object]) -> None:
        from czy_workbench.safety import verify_workflow
        project = str(state.get('project') or self.project_path_input.text().strip())
        verify_workflow(state, self.project_path_input.text().strip(), asdict(self.collect_config()))
        commands = state.get('commands') if isinstance(state.get('commands'), list) else []
        seq_all = self._sequence_from_state_items(state.get('sequence'))
        current_index = int(state.get('current_index', 0))
        if not commands or current_index >= len(commands):
            raise RuntimeError('保存的 workflow_state.json 不完整，无法续跑。')
        remaining_commands = [str(cmd) for cmd in commands[current_index:]]
        remaining_seq = seq_all[current_index:] if seq_all else []
        ligand = state.get('ligand') if isinstance(state.get('ligand'), dict) else (self.last_oneclick_ligand or {})
        stage_title = remaining_seq[0][1] if remaining_seq else f'第 {current_index + 1} 条命令'
        self.append_log(f"[INFO] 检测到可续跑的 workflow_state.json，将从『{stage_title}』继续执行。\n")
        self._start_oneclick_run(
            remaining_commands,
            remaining_seq,
            project,
            ligand,
            restore_state=state,
            resume_message=f'运行状态：已按 workflow_state.json 从『{stage_title}』继续。'
        )

    def _with_grompp_maxwarn(self, command: str, maxwarn: int = 1) -> str:
        if ' grompp ' not in f' {command} ':
            return command
        if re.search(r'(?<!\S)-maxwarn\s+\d+', command):
            return re.sub(r'(?<!\S)-maxwarn\s+\d+', f'-maxwarn {maxwarn}', command)
        return f"{command} -maxwarn {maxwarn}"

    def _extract_total_charge_from_output(self, text: str) -> Optional[float]:
        m = re.search(r'System has non-zero total charge:\s*([+-]?\d+(?:\.\d+)?)', text)
        if not m:
            return None
        try:
            return float(m.group(1))
        except Exception:
            return None

    def _ligand_itp_path(self, project: Optional[str] = None) -> Path:
        project_dir = Path((project or self.last_oneclick_project or self.project_path_input.text().strip()).strip())
        if DOCKING_WORKFLOW_AVAILABLE and DockWorkflowPaths is not None and project_dir:
            try:
                paths = DockWorkflowPaths(
                    project_dir=str(project_dir),
                    complex_pdb=self.pdb_input.text().strip(),
                    ligand_aux=self.docking_aux_input.text().strip() or None,
                )
                return project_dir / paths.ligand_itp
            except Exception:
                pass
        return project_dir / 'ligand.itp'

    def _round_ligand_itp_to_integer_charge(self, ligand_itp: Path, tolerance: float = 0.01) -> Tuple[bool, str]:
        # Compatibility entry: diagnosis only; never overwrite a scientific input.
        from czy_workbench.safety import charge_diagnostic
        from uuid import uuid4
        try:
            target = ligand_itp.parent / ('charge_diagnostic_' + uuid4().hex + '.json')
            charge_diagnostic(ligand_itp, target)
            return False, '已保存电荷诊断，原文件未修改。请核对参数来源和预期电荷：' + str(target)
        except (OSError, ValueError) as exc:
            return False, str(exc)

    def _maybe_handle_grompp_charge_rounding_failure(self, exit_code: int) -> bool:
        if self.docking_run_mode == 'oneclick' and exit_code != 0 and 'System has non-zero total charge' in self.current_command_output_buffer:
            self.append_log('[WARN] 电荷警告需要检查完整日志和参数来源；不会自动加入 -maxwarn 或改写原子电荷。\n')
            source = self._ligand_itp_path(self.last_oneclick_project)
            if source.is_file():
                _, message = self._round_ligand_itp_to_integer_charge(source)
                self.append_log('[INFO] ' + message + '\n')
        return False

    def start_oneclick_docking_to_md(self) -> None:
        if (Path(self.project_path_input.text().strip()) / "existing_results.json").exists():
            QMessageBox.warning(self, "当前为已有结果分析项目", "请使用分析或轨迹查看功能。新建 MD 请另选项目目录，以保留导入的原始计算结果。")
            return
        if self.runner.is_running():
            QMessageBox.warning(self, '已有任务运行中', '当前已有任务正在执行，请等待完成或先停止。')
            return
        if not self.validate_before_run('import_pdb', check_mdp=False): return
        try:
            if getattr(self, 'docking_scan_report', None) is None or Path(self.docking_scan_report.pdb_path).resolve() != Path(self.pdb_input.text().strip()).resolve():
                self.scan_docking_complex()
            commands, sequence, project, ligand = self._build_oneclick_command_plan()
        except Exception as exc:
            QMessageBox.warning(self, '无法开始', str(exc))
            self.docking_failure_hint_label.setText(f'运行状态：{exc}')
            return

        saved_state = self._load_workflow_state(project)
        if self._is_resumable_workflow_state(saved_state):
            choice = self._ask_resume_workflow_choice(saved_state)
            if choice == 'cancel':
                return
            if choice == 'resume':
                try:
                    self._resume_oneclick_from_state(saved_state)
                    return
                except Exception as exc:
                    QMessageBox.warning(self, '续跑失败', str(exc))
                    self.append_log(f"[WARN] 根据 workflow_state.json 续跑失败，将改为从头重跑：{exc}\n")

        self._start_oneclick_run(commands, sequence, project, ligand)

    def choose_analysis_index_file(self) -> None:
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "选择自定义 index.ndx",
            self.project_path_input.text().strip() or str(Path.home()),
            "Index files (*.ndx);;All files (*)",
        )
        if file_path:
            self.analysis_index_input.setText(file_path)
            self.append_log(f"[INFO] 已选择分析 index 文件：{file_path}\n")

    def _analysis_checkbox_map(self) -> Dict[str, QCheckBox]:
        return {
            "Energy / 温度 / 压力 / 密度": self.analysis_energy_checkbox,
            "体系能量项演变（不是结合自由能）": self.analysis_interaction_energy_checkbox,
            "复合物 RMSD / VRMSD": self.analysis_complex_rmsd_checkbox,
            "受体 RMSD": self.analysis_receptor_rmsd_checkbox,
            "配体/伙伴 RMSD": self.analysis_partner_rmsd_checkbox,
            "受体 RMSF": self.analysis_receptor_rmsf_checkbox,
            "配体/伙伴 RMSF": self.analysis_partner_rmsf_checkbox,
            "复合物 Rg / Gyrate": self.analysis_complex_gyrate_checkbox,
            "受体 Rg / Gyrate": self.analysis_receptor_gyrate_checkbox,
            "配体/伙伴 Rg / Gyrate": self.analysis_partner_gyrate_checkbox,
            "小分子/伙伴-受体距离演变": self.analysis_distance_checkbox,
            "复合物 SASA": self.analysis_sasa_complex_checkbox,
            "受体 SASA": self.analysis_sasa_receptor_checkbox,
            "配体/伙伴 SASA": self.analysis_sasa_partner_checkbox,
            "Buried SASA": self.analysis_buried_sasa_checkbox,
            "轨迹构象快照": self.analysis_snapshots_checkbox,
            "氢键数量演变": self.analysis_hbond_num_checkbox,
            "氢键频率/占有率": self.analysis_hbond_occ_checkbox,
            "PCA 主成分分析": self.analysis_pca_checkbox,
            "自由能形貌 FEL": self.analysis_fel_checkbox,
            "B-Factor": self.analysis_bfactor_checkbox,
        }

    def _apply_analysis_checkbox_scheme(self, desired_checked: Iterable[str]) -> List[str]:
        desired = set(desired_checked)
        changed: List[str] = []
        for label, checkbox in self._analysis_checkbox_map().items():
            new_state = label in desired
            old_state = checkbox.isChecked()
            checkbox.setChecked(new_state)
            if old_state != new_state:
                changed.append(f"{label}→{'勾选' if new_state else '取消'}")
        return changed

    def apply_analysis_profile(self, show_feedback: bool = True) -> None:
        profile = self.analysis_profile_combo.currentText().strip()
        if profile == "蛋白-小分子":
            self.complex_group_input.setText("Complex")
            self.receptor_group_input.setText("Protein")
            self.partner_group_input.setText("Ligand")
            self.snapshot_group_input.setText("System")
            self.pca_group_input.setText("Backbone")
            self.bfactor_group_input.setText("Backbone")
            self.energy_terms_input.setPlainText("Potential\nTemperature\nPressure\nDensity\n0")
            self.interaction_energy_terms_input.setPlainText("LJ-(SR)\nCoulomb-(SR)\n0")
            scheme = [
                "Energy / 温度 / 压力 / 密度",
                "体系能量项演变（不是结合自由能）",
                "受体 RMSD",
                "配体/伙伴 RMSD",
                "受体 RMSF",
                "复合物 Rg / Gyrate",
                "受体 Rg / Gyrate",
                "小分子/伙伴-受体距离演变",
                "轨迹构象快照",
                "氢键数量演变",
                "氢键频率/占有率",
            ]
        elif profile == "蛋白-蛋白":
            self.complex_group_input.setText("Complex")
            self.receptor_group_input.setText("Receptor")
            self.partner_group_input.setText("Partner")
            self.snapshot_group_input.setText("System")
            self.pca_group_input.setText("Backbone")
            self.bfactor_group_input.setText("Backbone")
            self.energy_terms_input.setPlainText("Potential\nTemperature\nPressure\nDensity\n0")
            self.interaction_energy_terms_input.setPlainText("LJ-(SR)\nCoulomb-(SR)\n0")
            scheme = [
                "Energy / 温度 / 压力 / 密度",
                "体系能量项演变（不是结合自由能）",
                "复合物 RMSD / VRMSD",
                "受体 RMSD",
                "配体/伙伴 RMSD",
                "受体 RMSF",
                "配体/伙伴 RMSF",
                "复合物 Rg / Gyrate",
                "受体 Rg / Gyrate",
                "配体/伙伴 Rg / Gyrate",
                "小分子/伙伴-受体距离演变",
                "复合物 SASA",
                "受体 SASA",
                "配体/伙伴 SASA",
                "Buried SASA",
                "轨迹构象快照",
                "氢键数量演变",
                "氢键频率/占有率",
            ]
        elif profile == "蛋白-肽":
            self.complex_group_input.setText("Complex")
            self.receptor_group_input.setText("Protein")
            self.partner_group_input.setText("Peptide")
            self.snapshot_group_input.setText("System")
            self.pca_group_input.setText("Backbone")
            self.bfactor_group_input.setText("Backbone")
            self.energy_terms_input.setPlainText("Potential\nTemperature\nPressure\nDensity\n0")
            self.interaction_energy_terms_input.setPlainText("LJ-(SR)\nCoulomb-(SR)\n0")
            scheme = [
                "Energy / 温度 / 压力 / 密度",
                "体系能量项演变（不是结合自由能）",
                "复合物 RMSD / VRMSD",
                "受体 RMSD",
                "配体/伙伴 RMSD",
                "受体 RMSF",
                "配体/伙伴 RMSF",
                "复合物 Rg / Gyrate",
                "受体 Rg / Gyrate",
                "配体/伙伴 Rg / Gyrate",
                "小分子/伙伴-受体距离演变",
                "复合物 SASA",
                "配体/伙伴 SASA",
                "Buried SASA",
                "轨迹构象快照",
                "氢键数量演变",
                "氢键频率/占有率",
            ]
        elif profile == "小分子-小分子":
            self.complex_group_input.setText("Complex")
            self.receptor_group_input.setText("MolA")
            self.partner_group_input.setText("MolB")
            self.snapshot_group_input.setText("System")
            self.pca_group_input.setText("Complex")
            self.bfactor_group_input.setText("Complex")
            self.energy_terms_input.setPlainText("Potential\nTemperature\nPressure\nDensity\nLJ-(SR)\nCoulomb-(SR)\n0")
            self.interaction_energy_terms_input.setPlainText("LJ-(SR)\nCoulomb-(SR)\n0")
            scheme = [
                "Energy / 温度 / 压力 / 密度",
                "体系能量项演变（不是结合自由能）",
                "复合物 RMSD / VRMSD",
                "配体/伙伴 RMSD",
                "配体/伙伴 RMSF",
                "复合物 Rg / Gyrate",
                "配体/伙伴 Rg / Gyrate",
                "小分子/伙伴-受体距离演变",
                "轨迹构象快照",
            ]
        else:
            scheme = []

        changed = self._apply_analysis_checkbox_scheme(scheme)
        self.append_log(f"[INFO] 已应用分析预设：{profile}\n")
        if changed:
            preview = "；".join(changed[:8])
            if len(changed) > 8:
                preview += f"；…（共 {len(changed)} 处调整）"
            self.append_log(f"[INFO] 预设变更：{preview}\n")
        else:
            self.append_log(self._translated_block("[INFO] 当前勾选状态已与该预设一致，无需调整。\n"))
        if show_feedback:
            detail = "\n".join(changed[:12]) if changed else "当前勾选状态已与该预设一致。"
            if len(changed) > 12:
                detail += f"\n……其余 {len(changed) - 12} 项已同步调整"
            QMessageBox.information(
                self,
                self._translated("已应用体系预设"),
                self._translated_block(f"已应用 {profile} 推荐分析方案。\n\n{detail}"),
            )

    def external_templates_dir(self) -> Path:
        project_path = self.project_path_input.text().strip()
        return Path(project_path).expanduser() / "analysis" / "external_templates"

    def choose_external_snapshot_file(self) -> None:
        start_dir = str((Path(self.project_path_input.text().strip()) / "analysis").expanduser())
        if not Path(start_dir).exists():
            start_dir = str(Path.home())
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "选择外部高级分析快照 PDB",
            start_dir,
            "Snapshot/PQR (*.pdb *.pqr);;All files (*)",
        )
        if file_path:
            self.external_snapshot_input.setText(file_path)
            self.append_log(f"[INFO] 已选择外部分析快照：{file_path}\n")

    def open_external_templates_directory(self) -> None:
        base = self.external_templates_dir()
        if not base.exists():
            created = self._generate_external_templates_internal(silent=True)
            if created is None:
                return
            base = created
        QProcess.startDetached("xdg-open", [str(base)])

    def open_external_results_directory(self) -> None:
        base = Path(self.project_path_input.text().strip()) / "analysis"
        if base.exists(): QProcess.startDetached("xdg-open", [str(base)])
        else: QMessageBox.information(self, "尚无分析结果", "请先运行分析。")

    def _tool_command(self, tool_key: str, fallback: str) -> str:
        status = self.extension_status or self._detect_extensions_info()
        root = Path(str(status.get("root") or "")).expanduser()
        candidates: List[Path] = []
        if root:
            candidates.extend([
                root / "bin" / fallback,
                root / "wrappers" / fallback,
                root / "venv" / "bin" / fallback,
                root / "conda_env" / "bin" / fallback,
                root / "apbs" / "bin" / fallback,
                root / "apbs" / fallback,
            ])
        tool_info = (status.get("tools", {}) or {}).get(tool_key, {}) or {}
        tool_path = str(tool_info.get("path") or "").strip()
        if tool_path:
            candidates.insert(0, Path(tool_path))
        for candidate in candidates:
            if candidate.exists():
                return str(candidate)
        return fallback

    def _external_tool_env_prefix(self) -> str:
        status = self.extension_status or self._detect_extensions_info()
        root = Path(str(status.get("root") or "")).expanduser()
        prefix_dirs: List[Path] = []
        if root:
            for p in [
                root / "conda_env" / "bin",
                root / "venv" / "bin",
                root / "bin",
                root / "wrappers",
                root / "apbs" / "bin",
            ]:
                if p.exists():
                    prefix_dirs.append(p)

        if not prefix_dirs:
            return ""

        joined = ":".join(str(p) for p in prefix_dirs)
        return f"export PATH={shell_quote(joined)}:$PATH && "

    def _generate_external_templates_internal(self, silent: bool = False) -> Optional[Path]:
        project_path = self.project_path_input.text().strip()
        if not project_path:
            if not silent:
                QMessageBox.warning(self, self._translated("缺少项目路径"), self._translated("请先设置项目路径。"))
            return None

        self.extension_status = self._detect_extensions_info()
        self._apply_extension_ui_state()

        installed = bool(self.extension_status.get("installed"))
        helper_available = bool(self.extension_status.get("helper_available"))

        if not installed:
            if not silent:
                QMessageBox.information(
                    self,
                    "未安装扩展包",
                    "当前没有检测到高级分析扩展包。\n\n请先安装扩展包，再点击“刷新扩展检测”。",
                )
            return None

        if not helper_available or not (EXT_HELPER_AVAILABLE and extpkg is not None):
            if not silent:
                QMessageBox.warning(
                    self,
                    "扩展助手未就绪",
                    "已检测到扩展目录，但没有加载到扩展助手脚本。\n\n请确认扩展包已完整安装。",
                )
            return None

        existing = self.external_templates_dir()
        if (existing / "mmpbsa.in").exists():
            self.append_log("[INFO] 保留现有高级分析模板及手动参数：" + str(existing) + "\n")
            return existing

        receptor = self.receptor_group_input.text().strip() or "Protein"
        partner = self.partner_group_input.text().strip() or "Ligand"
        complex_group = self.complex_group_input.text().strip() or "Complex"
        index_file = self.analysis_index_input.text().strip() or "index.ndx"

        base = extpkg.generate_external_templates(
            project_path=project_path,
            receptor=receptor,
            partner=partner,
            complex_group=complex_group,
            index_file=index_file,
            extension_status=self.extension_status,
        )
        self.append_log(f"[INFO] 已生成外部高级分析模板目录：{base}\n")
        return Path(base)

    def _resolve_snapshot_source(self) -> Optional[Path]:
        text = self.external_snapshot_input.text().strip()
        if text:
            candidate = Path(text).expanduser()
            if candidate.exists():
                return candidate
        project_analysis_snapshot = Path(self.project_path_input.text().strip()).expanduser() / "analysis" / "snapshot_0ns.pdb"
        if project_analysis_snapshot.exists():
            self.external_snapshot_input.setText(str(project_analysis_snapshot))
            return project_analysis_snapshot
        return None

    def _prepare_snapshot_for_external_tools(self, base: Path) -> Optional[Path]:
        src = self._resolve_snapshot_source()
        if src is None:
            QMessageBox.warning(
                self,
                "缺少快照文件",
                "没有找到可用于 APBS/PLIP/PyMOL 的快照 PDB。\n\n"
                "请先在“Analysis”里勾选“轨迹构象快照”并运行，或手动选择一个 PDB 快照。",
            )
            return None
        dest = base / "snapshot_0ns.pdb"
        try:
            if src.resolve() != dest.resolve():
                shutil.copy2(src, dest)
            elif not dest.exists():
                shutil.copy2(src, dest)
        except Exception as exc:
            QMessageBox.critical(self, "复制快照失败", f"无法准备快照文件：\n{exc}")
            return None
        return dest


    def _parse_index_groups(self, index_path: Path) -> List[Tuple[int, str]]:
        groups: List[Tuple[int, str]] = []
        try:
            idx = 0
            for line in index_path.read_text(encoding="utf-8", errors="ignore").splitlines():
                line = line.strip()
                if line.startswith("[") and line.endswith("]"):
                    groups.append((idx, line[1:-1].strip()))
                    idx += 1
        except Exception:
            return []
        return groups

    def _blocked_group_names(self) -> set:
        return {
            "system", "protein", "protein-h", "c-alpha", "backbone", "mainchain",
            "mainchain+cb", "mainchain+h", "sidechain", "sidechain-h", "prot-masses",
            "water", "sol", "ion", "water_and_ions", "water and ions", "ions",
            "non-water", "non-protein", "solvent"
        }

    def _scan_snapshot_entities(self, snapshot: Path) -> Dict[str, object]:
        ligand_map: Dict[Tuple[str, str, str, str], Dict[str, object]] = {}
        protein_chain_residues: Dict[str, set] = {}
        try:
            lines = snapshot.read_text(encoding="utf-8", errors="ignore").splitlines()
        except Exception:
            lines = []

        for raw in lines:
            rec = raw[0:6].strip()
            if rec not in {"ATOM", "HETATM"}:
                continue
            resn = raw[17:20].strip().upper()
            chain = raw[21:22].strip() or "_"
            resi = raw[22:26].strip()
            icode = raw[26:27].strip()

            from czy_docking_pipeline_module import residue_category
            category = residue_category(resn, [raw[12:16].strip()])
            if category == "unknown":
                key = (chain, resn, resi, icode)
                item = ligand_map.setdefault(key, {"chain": chain, "resn": resn, "resi": resi, "icode": icode, "atoms": 0})
                item["atoms"] = int(item["atoms"]) + 1

            if resn in PDB_STANDARD_AA:
                protein_chain_residues.setdefault(chain, set()).add((resi, icode, resn))

        ligands: List[Dict[str, object]] = []
        for entry in ligand_map.values():
            chain = str(entry["chain"])
            resn = str(entry["resn"])
            resi = str(entry["resi"])
            icode = str(entry["icode"])
            parts = ["snapshot_0ns"]
            if chain and chain != "_":
                parts.append(f"chain {chain}")
            parts.append(f"resn {resn}")
            parts.append(f"resi {resi}{icode}" if icode else f"resi {resi}")
            ligands.append({
                "kind": "ligand",
                "label": f"{resn} chain {chain if chain != '_' else '(blank)'} resi {resi}{icode} ({entry['atoms']} atoms)",
                "selection": " and ".join(parts),
                "chain": chain,
                "resn": resn,
                "resi": resi,
                "icode": icode,
                "atoms": int(entry["atoms"]),
            })
        ligands.sort(key=lambda x: (str(x["resn"]), str(x["chain"]), str(x["resi"])))

        protein_chains: List[Dict[str, object]] = []
        for chain, residues in protein_chain_residues.items():
            protein_chains.append({
                "kind": "protein_chain",
                "label": f"chain {chain if chain != '_' else '(blank)'} ({len(residues)} residues)",
                "selection": ("snapshot_0ns and polymer.protein" + (f" and chain {chain}" if chain and chain != "_" else "")),
                "chain": chain,
                "residue_count": len(residues),
            })
        protein_chains.sort(key=lambda x: (-int(x["residue_count"]), str(x["chain"])))
        return {"ligands": ligands, "protein_chains": protein_chains}

    def _choose_candidate(self, title: str, label: str, candidates: List[Dict[str, object]]) -> Optional[Dict[str, object]]:
        if not candidates:
            return None
        if len(candidates) == 1:
            return candidates[0]
        items = [str(c["label"]) for c in candidates]
        item, ok = QInputDialog.getItem(self, title, label, items, 0, False)
        if not ok or not item:
            return None
        for c in candidates:
            if str(c["label"]) == item:
                return c
        return None

    def _resolve_partner_context(self, snapshot: Path) -> Optional[Dict[str, str]]:
        profile = self.analysis_profile_combo.currentText().strip()
        entities = self._scan_snapshot_entities(snapshot)
        ligands = list(entities.get("ligands", []) or [])
        protein_chains = list(entities.get("protein_chains", []) or [])

        if profile == "蛋白-小分子":
            choice = self._choose_candidate("选择配体", "检测到多个候选小分子，请选择真正的配体：", ligands)
            if choice is None:
                QMessageBox.warning(
                    self,
                    "未检测到小分子配体",
                    "当前体系被设置为“蛋白-小分子”，但快照 PDB 中没有检测到真实小分子配体。\n\n程序已停止运行，避免对错误文件继续计算。",
                )
                return None
            return {
                "profile": profile,
                "receptor_expr": "snapshot_0ns and polymer.protein",
                "partner_expr": str(choice["selection"]),
                "partner_label": str(choice["label"]),
            }

        if profile == "蛋白-蛋白":
            if len(protein_chains) < 2:
                QMessageBox.warning(
                    self,
                    "未检测到伙伴链",
                    "当前体系被设置为“蛋白-蛋白”，但快照 PDB 中未检测到至少两条蛋白链。\n\n程序已停止运行，避免对错误文件继续计算。",
                )
                return None
            candidates = protein_chains[1:] if len(protein_chains) > 1 else protein_chains
            choice = self._choose_candidate("选择伙伴链", "检测到多个蛋白链，请选择作为 Partner 的链：", candidates)
            if choice is None:
                return None
            chain = str(choice["chain"])
            partner_expr = "snapshot_0ns and polymer.protein" + (f" and chain {chain}" if chain and chain != "_" else "")
            receptor_expr = "snapshot_0ns and polymer.protein" + (f" and not chain {chain}" if chain and chain != "_" else "")
            return {"profile": profile, "receptor_expr": receptor_expr, "partner_expr": partner_expr, "partner_label": str(choice["label"])}

        if profile == "蛋白-肽":
            peptide_candidates = [c for c in protein_chains if int(c.get("residue_count", 0)) <= 60]
            if not peptide_candidates and len(protein_chains) >= 2:
                peptide_candidates = protein_chains[1:]
            choice = self._choose_candidate("选择肽段链", "检测到多个聚合物链，请选择作为肽段/伙伴的链：", peptide_candidates)
            if choice is None:
                QMessageBox.warning(
                    self,
                    "未检测到肽段伙伴",
                    "当前体系被设置为“蛋白-肽”，但快照 PDB 中未检测到可作为肽段/伙伴的链。\n\n程序已停止运行，避免对错误文件继续计算。",
                )
                return None
            chain = str(choice["chain"])
            partner_expr = "snapshot_0ns and polymer" + (f" and chain {chain}" if chain and chain != "_" else "")
            receptor_expr = "snapshot_0ns and polymer" + (f" and not chain {chain}" if chain and chain != "_" else "")
            return {"profile": profile, "receptor_expr": receptor_expr, "partner_expr": partner_expr, "partner_label": str(choice["label"])}

        if profile == "小分子-小分子":
            if len(ligands) < 2:
                QMessageBox.warning(
                    self,
                    "未检测到第二个小分子",
                    "当前体系被设置为“小分子-小分子”，但快照 PDB 中未检测到至少两个真实小分子。\n\n程序已停止运行，避免对错误文件继续计算。",
                )
                return None
            choice = self._choose_candidate("选择伙伴小分子", "检测到多个候选小分子，请选择作为 MolB/伙伴 的分子：", ligands)
            if choice is None:
                return None
            partner_expr = str(choice["selection"])
            partner_core = partner_expr.replace("snapshot_0ns and ", "", 1)
            receptor_expr = f"snapshot_0ns and not ({partner_core}) and not solvent"
            return {"profile": profile, "receptor_expr": receptor_expr, "partner_expr": partner_expr, "partner_label": str(choice["label"])}

        return None

    def _validate_snapshot_partner_or_stop(self, snapshot: Path) -> Optional[Dict[str, str]]:
        ctx = self._resolve_partner_context(snapshot)
        if ctx is not None:
            self.append_log(f"[INFO] 已识别伙伴实体：{ctx['partner_label']}\n")
        return ctx



    def _ensure_index_file_for_tools(self) -> Optional[Path]:
        project = Path(self.project_path_input.text().strip()).expanduser()
        index_text = self.analysis_index_input.text().strip()
        index_path = Path(index_text).expanduser() if index_text else project / "index.ndx"
        if index_path.exists():
            return index_path

        tpr_path = project / "md.tpr"
        if not tpr_path.exists():
            QMessageBox.warning(
                self,
                "缺少 md.tpr",
                "当前项目目录中不存在 md.tpr，无法自动生成 index.ndx。\n\n"
                "请先完成 MD 或手动指定现有的 index.ndx。",
            )
            return None

        gmx_cmd = self.gmx_path_input.text().strip() or "gmx"
        from czy_workbench.execution import ProjectLock
        lease=ProjectLock()
        try:
            if not lease.acquire(project):raise ValueError('已有本地计算运行中')
            self.append_log(f"[INFO] 未找到 index.ndx，正在尝试自动生成：{index_path}\n")
            result = subprocess.run(
                [gmx_cmd, "make_ndx", "-f", str(tpr_path), "-o", str(index_path)],
                input="q\n",
                text=True,
                capture_output=True,
                cwd=str(project),
            )
            if result.stdout:
                self.append_log(result.stdout)
            if result.stderr:
                self.append_log(result.stderr)
            if result.returncode != 0 or not index_path.exists():
                raise RuntimeError("gmx make_ndx 执行失败")
            self.append_log(f"[INFO] 已自动生成 index.ndx：{index_path}\n")
            return index_path
        except Exception as exc:
            QMessageBox.warning(
                self,
                "自动生成 index.ndx 失败",
                "程序已尝试自动调用 gmx make_ndx 生成 index.ndx，但没有成功。\n\n"
                f"错误信息：{exc}",
            )
            return None
        finally:lease.release()

    def _parse_index_group_details(self, index_path: Path) -> List[Dict[str, object]]:
        try:
            return [{"id":g["id"], "name":g["name"], "atom_count":len(g["atoms"])}
                    for g in endpoint_support.parse_index(index_path)]
        except Exception as exc:
            self.append_log("[ERROR] index 解析失败：" + str(exc) + "\n")
            return []

    def _candidate_index_ligand_groups(self, details: List[Dict[str, object]], receptor_id: str = "") -> List[Dict[str, object]]:
        blocked = self._blocked_group_names()
        generic_exclude = ["system", "protein", "backbone", "mainchain", "sidechain", "water", "ion", "sol", "solvent"]
        out: List[Dict[str, object]] = []
        for item in details:
            gid = str(item.get("id", ""))
            name = str(item.get("name", "")).strip()
            lname = name.lower()
            if receptor_id and gid == receptor_id:
                continue
            if not name:
                continue
            if lname in blocked:
                continue
            if any(token in lname for token in generic_exclude):
                continue
            out.append(item)
        return out

    def _parse_index_group_atoms(self, index_path: Path) -> List[Dict[str, object]]:
        try:
            return [{**g, "atom_count":len(g["atoms"])} for g in endpoint_support.parse_index(index_path)]
        except Exception as exc:
            self.append_log("[ERROR] index 解析失败：" + str(exc) + "\n")
            return []

    def _write_index_groups(self, index_path: Path, groups: List[Dict[str, object]]) -> None:
        index_path.parent.mkdir(parents=True, exist_ok=True)
        lines: List[str] = []
        for item in groups:
            lines.append(f"[ {item['name']} ]")
            atoms = [str(x) for x in item.get('atoms', [])]
            for i in range(0, len(atoms), 15):
                lines.append(" ".join(atoms[i:i+15]))
            lines.append("")
        index_path.write_text("\n".join(lines), encoding="utf-8")

    def _ensure_analysis_groups_index(self) -> Optional[Path]:
        index_path = self._ensure_index_file_for_tools()
        if index_path is None:
            return None
        groups = self._parse_index_group_atoms(index_path)
        if not groups:
            QMessageBox.warning(self, "无法读取 index.ndx", f"无法解析 index 文件：\n{index_path}")
            return None
        by_lower = {str(item.get("name", "")).strip().lower(): item for item in groups}

        def _find_group(name: str) -> Optional[Dict[str, object]]:
            key = (name or "").strip().lower()
            if not key:
                return None
            return by_lower.get(key)

        receptor_name = self.receptor_group_input.text().strip() or "Protein"
        partner_name = self.partner_group_input.text().strip() or "Ligand"
        complex_name = self.complex_group_input.text().strip() or "Complex"
        profile = self.analysis_profile_combo.currentText().strip()

        receptor_item = _find_group(receptor_name) or _find_group("Protein")
        if receptor_item is None:
            QMessageBox.warning(self, "缺少受体组", f"当前 index.ndx 中不存在受体组：{receptor_name}。")
            return None
        self.receptor_group_input.setText(str(receptor_item["name"]))

        partner_item = _find_group(partner_name)
        if partner_item is None and profile == "蛋白-小分子":
            candidates = self._candidate_index_ligand_groups(groups, receptor_id=str(receptor_item.get("id", "")))
            if len(candidates) == 1:
                partner_item = candidates[0]
            elif len(candidates) > 1:
                items = [f"{c['id']}: {c['name']} | {c.get('atom_count', 0)} atoms" for c in candidates]
                choice, ok = QInputDialog.getItem(self, "选择配体组", "检测到多个候选小分子组，请选择真正的配体组：", items, 0, False)
                if not ok or not choice:
                    return None
                selected_id = choice.split(":", 1)[0].strip()
                for c in candidates:
                    if str(c.get("id")) == selected_id:
                        partner_item = c
                        break
        if partner_item is None:
            QMessageBox.warning(self, "缺少伙伴组", f"当前 index.ndx 中不存在伙伴组：{partner_name}。")
            return None
        self.partner_group_input.setText(str(partner_item["name"]))

        complex_item = _find_group(complex_name)
        out_index = index_path
        if complex_item is None:
            combined_atoms = sorted({str(x) for x in list(receptor_item.get("atoms", [])) + list(partner_item.get("atoms", []))}, key=lambda x: int(x))
            alias_name = complex_name or "Complex"
            groups.append({"id": len(groups), "name": alias_name, "atoms": combined_atoms, "atom_count": len(combined_atoms)})
            out_index = Path(self.project_path_input.text().strip()) / "analysis" / "analysis_groups.ndx"
            self._write_index_groups(out_index, groups)
            self.complex_group_input.setText(alias_name)
            self.analysis_index_input.setText(str(out_index))
            self.append_log(f"[INFO] 已自动生成分析专用 index：{out_index}\n")
        else:
            self.complex_group_input.setText(str(complex_item["name"]))
            self.analysis_index_input.setText(str(index_path))

        final_groups = {name.lower() for _, name in self._parse_index_groups(out_index)}
        missing = []
        for required in [self.complex_group_input.text().strip(), self.receptor_group_input.text().strip(), self.partner_group_input.text().strip()]:
            if required.strip().lower() not in final_groups:
                missing.append(required)
        if missing:
            QMessageBox.warning(self, "index 组缺失", "当前 analysis index 中缺少以下组：\n- " + "\n- ".join(missing))
            return None
        return out_index

    def _validate_analysis_ready(self) -> Optional[Path]:
        project = Path(self.project_path_input.text().strip()).expanduser()
        required = [project / "md.tpr", project / "md.xtc"]
        if self.analysis_energy_checkbox.isChecked() or self.analysis_interaction_energy_checkbox.isChecked():
            required.append(project / "md.edr")
        missing = [p.name for p in required if not p.exists()]
        if missing:
            QMessageBox.warning(self, "分析输入缺失", "以下文件不存在：\n- " + "\n- ".join(missing))
            return None
        index = self._ensure_index_file_for_tools()
        if index is None:
            return None
        names = {g["name"] for g in endpoint_support.parse_index(index)}
        r = self.receptor_group_input.text().strip() or "Protein"
        l = self.partner_group_input.text().strip() or "Ligand"
        c = self.complex_group_input.text().strip() or "Complex"
        needed = set()
        for prefix, name in [("receptor", r), ("partner", l), ("complex", c)]:
            if any(getattr(self, f"analysis_{prefix}_{kind}_checkbox").isChecked()
                   for kind in (["rmsd", "gyrate"] + (["rmsf"] if prefix != "complex" else []))):
                needed.add(name)
            if getattr(self, f"analysis_sasa_{prefix}_checkbox").isChecked():
                needed.add(name)
        if self.analysis_distance_checkbox.isChecked() or self.analysis_hbond_num_checkbox.isChecked() or self.analysis_hbond_occ_checkbox.isChecked():
            needed.update([r,l])
        if self.analysis_buried_sasa_checkbox.isChecked(): needed.update([r,l,c])
        if self.analysis_pca_checkbox.isChecked() or self.analysis_fel_checkbox.isChecked(): needed.add(self.pca_group_input.text().strip() or r)
        if self.analysis_bfactor_checkbox.isChecked(): needed.add(self.bfactor_group_input.text().strip() or r)
        if self.analysis_snapshots_checkbox.isChecked(): needed.add(self.snapshot_group_input.text().strip() or "System")
        if c in needed and c not in names and r in names and l in names:
            index = self._ensure_analysis_groups_index()
            if index is None: return None
            names = {g["name"] for g in endpoint_support.parse_index(index)}
        absent = sorted(needed - names)
        if absent:
            QMessageBox.warning(self, "所选分析缺少分组", "请在分析预设与索引中选择实际组名：\n" + "\n".join(absent))
            return None
        if self.analysis_snapshots_checkbox.isChecked():
            try:
                times=parse_snapshot_times_ns(self.snapshot_times_input.text())
                first,last=endpoint_support.trajectory_bounds(self.gmx_path_input.text().strip() or 'gmx',project/'md.xtc')
                if any(not first-1e-4<=t*1000<=last+1e-4 for _,t in times):
                    raise ValueError(f'快照时间超出轨迹实际范围 {first/1000:g}–{last/1000:g} ns。请修改快照时间；不能把末帧另存成未模拟过的时间。')
            except Exception as e:
                QMessageBox.warning(self,'快照时间检查',str(e));return None
        return index

    def show_index_group_inspector(self) -> None:
        index_path = self._ensure_index_file_for_tools()
        if index_path is None:
            return

        details = self._parse_index_group_details(index_path)
        if not details:
            QMessageBox.warning(self, "无法读取 index.ndx", f"无法解析 index 文件：\n{index_path}")
            return

        receptor_id = self.external_mmpbsa_receptor_id_input.text().strip()
        partner_id = self.external_mmpbsa_partner_id_input.text().strip()
        receptor_name = ""
        partner_name = ""
        for item in details:
            if str(item.get("id")) == receptor_id:
                receptor_name = str(item.get("name", ""))
            if str(item.get("id")) == partner_id:
                partner_name = str(item.get("name", ""))

        candidates = self._candidate_index_ligand_groups(details, receptor_id=receptor_id)

        snapshot_summary_lines: List[str] = []
        snapshot = self._resolve_snapshot_source()
        if snapshot and snapshot.exists():
            entities = self._scan_snapshot_entities(snapshot)
            ligands = list(entities.get("ligands", []) or [])
            protein_chains = list(entities.get("protein_chains", []) or [])
            snapshot_summary_lines.append(f"快照文件：{snapshot}")
            snapshot_summary_lines.append(f"检测到蛋白链数：{len(protein_chains)}")
            if ligands:
                snapshot_summary_lines.append(f"检测到小分子候选：{len(ligands)}")
                for lig in ligands:
                    snapshot_summary_lines.append(f"  - {lig['label']}")
            else:
                snapshot_summary_lines.append("检测到小分子候选：0")
        else:
            snapshot_summary_lines.append("快照文件：未选择或不存在")
            snapshot_summary_lines.append("检测到小分子候选：无法判断")

        dialog = QDialog(self)
        dialog.setWindowTitle("index 组检查器")
        dialog.resize(820, 680)
        layout = QVBoxLayout(dialog)

        intro = QLabel(
            "这里显示当前 index.ndx 里的组名、原子数，以及程序推断出的候选 ligand 组。\n"
            "这个检查器不会改动轨迹或拓扑，只帮助你确认 MMPBSA / 外部高级分析到底在用哪些组。"
        )
        intro.setWordWrap(True)
        layout.addWidget(intro)

        summary = QTextEdit()
        summary.setReadOnly(True)
        summary.setPlainText(
            "\n".join([
                f"index 文件：{index_path}",
                f"当前 MMPBSA 受体组：{receptor_id} ({receptor_name or '未命名/不存在'})",
                f"当前 MMPBSA 配体/伙伴组：{partner_id} ({partner_name or '未命名/不存在'})",
                "",
                "快照检查：",
                *snapshot_summary_lines,
            ])
        )
        layout.addWidget(summary)

        lists_layout = QGridLayout()
        all_label = QLabel("index.ndx 全部分组（组号 | 组名 | 原子数）")
        cand_label = QLabel("候选 ligand/partner 组（双击可应用为 MMPBSA 配体/伙伴组）")
        all_list = QListWidget()
        candidate_list = QListWidget()

        for item in details:
            gid = int(item.get("id", -1))
            name = str(item.get("name", ""))
            atom_count = int(item.get("atom_count", 0))
            row = QListWidgetItem(f"{gid:>3} | {name} | {atom_count} atoms")
            row.setData(Qt.UserRole, gid)
            all_list.addItem(row)

        for item in candidates:
            gid = int(item.get("id", -1))
            name = str(item.get("name", ""))
            atom_count = int(item.get("atom_count", 0))
            row = QListWidgetItem(f"{gid:>3} | {name} | {atom_count} atoms")
            row.setData(Qt.UserRole, gid)
            candidate_list.addItem(row)

        lists_layout.addWidget(all_label, 0, 0)
        lists_layout.addWidget(cand_label, 0, 1)
        lists_layout.addWidget(all_list, 1, 0)
        lists_layout.addWidget(candidate_list, 1, 1)
        layout.addLayout(lists_layout)

        btn_row = QHBoxLayout()
        apply_btn = QPushButton("应用所选候选组为 MMPBSA 配体/伙伴")
        apply_receptor_btn = QPushButton("左侧所选 → 受体")
        apply_partner_btn = QPushButton("左侧所选 → 配体/伙伴")
        close_btn = QPushButton("关闭")
        btn_row.addWidget(apply_receptor_btn)
        btn_row.addWidget(apply_partner_btn)
        btn_row.addWidget(apply_btn)
        btn_row.addStretch(1)
        btn_row.addWidget(close_btn)
        layout.addLayout(btn_row)

        def _apply_selected() -> None:
            item = candidate_list.currentItem()
            if item is None:
                QMessageBox.information(dialog, "未选择组", "请先在右侧候选列表中选择一个组。")
                return
            gid = str(item.data(Qt.UserRole))
            self.external_mmpbsa_partner_id_input.setText(gid)
            self.append_log(f"[INFO] 已从 index 组检查器应用 MMPBSA 配体/伙伴组：{gid}\n")
            QMessageBox.information(dialog, "已应用", f"已将 MMPBSA 配体/伙伴组设置为：{item.text()}")

        def _apply_all(as_receptor):
            item = all_list.currentItem()
            if item is None:
                return
            field = self.external_mmpbsa_receptor_id_input if as_receptor else self.external_mmpbsa_partner_id_input
            field.setText(str(item.data(Qt.UserRole)))
            endpoint_support.write_json(endpoint_support.settings_path(self.project_path_input.text().strip()), endpoint_support.default_settings(self))
            self.append_log("[INFO] 已选择 " + ("受体：" if as_receptor else "配体/伙伴：") + item.text() + "\n")
        apply_receptor_btn.clicked.connect(lambda: _apply_all(True))
        apply_partner_btn.clicked.connect(lambda: _apply_all(False))
        apply_btn.clicked.connect(_apply_selected)
        candidate_list.itemDoubleClicked.connect(lambda *_: _apply_selected())
        close_btn.clicked.connect(dialog.accept)

        dialog.exec()

    def _validate_mmpbsa_inputs(self) -> Optional[Dict[str, object]]:
        try:
            info = endpoint_support.validate_settings(endpoint_support.default_settings(self))
            if info["backend"] == "gromacs":
                info.update(md_tpr=info["tpr"], md_xtc=info["trajectory"], topol=info["topology"], partner_id=info["ligand_id"])
            return info
        except Exception as exc:
            QMessageBox.warning(self, "MMPBSA 输入检查", str(exc))
            return None

    def _run_external_command(self, command: str, working_directory: Path, title: str) -> None:
        if self.runner.is_running():
            QMessageBox.warning(self, "已有任务在运行", "请等待当前任务完成后再运行外部高级分析。")
            return
        self.docking_run_mode = "external"
        self.external_task_title = title
        self.append_log(f"[INFO] 启动外部高级分析：{title}\n")
        self.runner.run_one(command, str(working_directory))

    def run_external_mmpbsa(self) -> None:
        endpoint_support.run(self)

    def run_external_mmpbsa_ana(self) -> None:
        endpoint_support.show_results(self)

    def open_result_report(self) -> None:
        from czy_workbench.integration import open_optional
        try:
            self.result_report_window = open_optional('result_report', self.project_path_input.text().strip(), self)
        except Exception as exc:
            QMessageBox.warning(self, "报告导出不可用", str(exc))

    def open_molecular_workbench(self) -> None:
        from czy_workbench.integration import open_optional
        try:
            self.molecular_workbench_window = open_optional('molecular_workbench', self.project_path_input.text().strip(), self)
        except Exception as exc:
            QMessageBox.warning(self, "分子准备工作流不可用", str(exc))

    def open_structure_audit(self) -> None:
        from czy_structure_audit import show_audit
        show_audit(self)

    def run_external_apbs(self) -> None:
        base = self._generate_external_templates_internal(silent=True)
        if base is None: return
        source = self._resolve_snapshot_source()
        apbs_cmd = self._tool_command("APBS", "apbs")
        if source is not None and source.suffix.lower() == ".pqr":
            target = base / "snapshot_0ns.pqr"
            if source.resolve() != target.resolve(): shutil.copy2(source, target)
            command = f"{shell_quote(apbs_cmd)} apbs.in"
        else:
            snapshot = self._prepare_snapshot_for_external_tools(base)
            if snapshot is None: return
            names={line[17:20].strip() for line in snapshot.read_text().splitlines() if line.startswith(("ATOM","HETATM"))}
            unknown=(names-(PDB_STANDARD_AA|PDB_WATER_NAMES)) | (names & {'NLN','MSE','CYX'})
            if unknown:
                QMessageBox.warning(self, "需要完整的电荷/半径参数", "输入含非标准残基：" + ", ".join(sorted(unknown)) + "。PDB2PQR 普通蛋白模板不能保证这些参数。请在快照选择框载入已参数化的 PQR，再运行 APBS。此输入模板为均匀介质电势，不自动添加膜介电层。")
                return
            pdb2pqr_cmd = self._tool_command("PDB2PQR", "pdb2pqr30")
            command = f"{shell_quote(pdb2pqr_cmd)} --ff=AMBER {shell_quote(snapshot.name)} snapshot_0ns.pqr && {shell_quote(apbs_cmd)} apbs.in"
        self._run_external_command(command, base, "APBS 均匀介质电势")

    def run_external_plip(self) -> None:
        base = self._generate_external_templates_internal(silent=True)
        if base is None:
            return
        snapshot = self._prepare_snapshot_for_external_tools(base)
        if snapshot is None:
            return
        ctx = self._validate_snapshot_partner_or_stop(snapshot)
        if ctx is None:
            return
        plip_cmd = self._tool_command("PLIP", "plip")
        exported = endpoint_support.write_interaction_pdb(snapshot, base / "plip_input.pdb")
        command = f"{shell_quote(plip_cmd)} -f {shell_quote(exported.name)} -o plip_output -x -t"
        self._run_external_command(command, base, "PLIP 相互作用分析")

    def run_external_pymol_render(self) -> None:
        base = self._generate_external_templates_internal(silent=True)
        if base is None:
            return
        snapshot = self._prepare_snapshot_for_external_tools(base)
        if snapshot is None:
            return
        ctx = self._validate_snapshot_partner_or_stop(snapshot)
        if ctx is None:
            return
        pml_path = base / "interaction_view.generated.pml"
        safe_pml = f'''load {snapshot.name}, snapshot_0ns
hide everything, all
select receptor_sel, {ctx["receptor_expr"]}
select partner_sel, {ctx["partner_expr"]}
show cartoon, receptor_sel
show surface, receptor_sel
set transparency, 0.25, receptor_sel
color cyan, receptor_sel
show sticks, partner_sel
color yellow, partner_sel
orient all
png interaction_view.png, width=1600, height=1200, dpi=300, ray=1
quit
'''
        pml_path.write_text(safe_pml, encoding="utf-8")
        pymol_cmd = self._tool_command("PyMOL_open_source", "pymol")
        command = self._external_tool_env_prefix() + f"{shell_quote(pymol_cmd)} -cq {shell_quote(pml_path.name)}"
        self._run_external_command(command, base, "PyMOL 渲染")

    def generate_external_analysis_templates(self) -> None:
        base = self._generate_external_templates_internal(silent=False)
        if base is None:
            return
        cats = self.extension_status.get("categories", {}) or {}
        msg = (
            f"已生成外部高级分析模板：\n{base}\n\n"
            f"MMPBSA 就绪：{'是' if cats.get('mmpbsa_ready') else '否'}\n"
            f"表面电势就绪：{'是' if cats.get('electrostatics_ready') else '否'}\n"
            f"相互作用图就绪：{'是' if cats.get('interaction_ready') else '否'}\n"
            f"PyMOL 渲染就绪：{'是' if cats.get('pymol_ready') else '否'}"
        )
        QMessageBox.information(self, "模板已生成", msg)


    def generate_extension_install_scripts(self) -> None:
        install_helper = _load_best_extension_helper_for_install()

        if install_helper is None:
            QMessageBox.warning(
                self,
                "扩展助手未就绪",
                "当前没有找到支持安装脚本生成功能的扩展助手。\n\n"
                "请确认同目录下存在：\n"
                "CZY_Gromacs_View_Extensions_v1_2.py",
            )
            return

        try:
            root = ""
            status = self.extension_status or self._detect_extensions_info()
            if isinstance(status, dict):
                root = str(status.get("root", "") or "")
            if not root:
                helper_file = Path(getattr(install_helper, "__file__", "")).resolve()
                root = str((helper_file.parent / "czy_gromacs_extensions").resolve())

            generated_root = install_helper.write_install_helpers(root)
            self.append_log(f"[INFO] 已生成扩展安装脚本：{generated_root}\n")
            QMessageBox.information(
                self,
                "扩展安装脚本已生成",
                f"已生成第一批真实扩展工具安装辅助脚本：\n{generated_root}\n\n"
                "建议顺序：\n"
                "1. scripts/install_python_tools.sh\n"
                "2. scripts/install_gmx_mmpbsa_conda.sh\n"
                "3. scripts/install_apbs_from_archive.sh <APBS压缩包>",
            )
            self.extension_status = self._detect_extensions_info()
            self.refresh_system_info()
        except Exception as exc:
            QMessageBox.critical(self, "生成失败", f"无法生成扩展安装脚本：\n{exc}")

    def choose_project_directory(self) -> None:
        directory = QFileDialog.getExistingDirectory(self, "选择项目目录", self.project_path_input.text().strip() or str(Path.home()))
        if directory:
            self.project_path_input.setText(directory)
            self.append_log(f"[INFO] 已选择项目目录：{directory}\n")
            self.refresh_system_info()

    def choose_pdb_file(self) -> None:
        file_path, _ = QFileDialog.getOpenFileName(self, "选择 PDB 文件", self.project_path_input.text().strip() or str(Path.home()), "PDB files (*.pdb);;All files (*)")
        if file_path:
            self.pdb_input.setText(file_path)
            self.append_log(f"[INFO] 已选择 PDB 文件：{file_path}\n")

    def initialize_project_structure(self) -> None:
        project_path = self.project_path_input.text().strip()
        if not project_path:
            QMessageBox.warning(self, self._translated("缺少项目路径"), self._translated("请先设置项目路径。"))
            return
        base = Path(project_path)
        for name in ["analysis", "backup", "notes", "Results"]:
            (base / name).mkdir(parents=True, exist_ok=True)
        self.append_log(f"[INFO] 已初始化项目目录结构：{project_path}\n")
        QMessageBox.information(self, self._translated("完成"), self._translated_block(f"已初始化目录结构：\n{project_path}"))

    def open_project_directory(self) -> None:
        project_path = self.project_path_input.text().strip()
        if not project_path:
            QMessageBox.warning(self, self._translated("缺少项目路径"), self._translated("请先设置项目路径。"))
            return
        if not os.path.isdir(project_path):
            QMessageBox.warning(self, self._translated("路径不存在"), self._translated_block(f"项目路径不存在：\n{project_path}"))
            return
        QProcess.startDetached("xdg-open", [project_path])


    def parse_existing_mdp_file(self, file_path: Path) -> Dict[str, str]:
        if not file_path.exists():
            return {}
        from czy_workbench.mdp_parameters import parse
        return parse(file_path.read_text(encoding="utf-8"))

    def default_mdp_values(self, stage_key: str) -> Dict[str, str]:
        defaults: Dict[str, Dict[str, str]] = {
            "genion": {
                "integrator": "steep",
                "nsteps": "200",
                "emtol": "1000.0",
                "emstep": "0.01",
                "cutoff-scheme": "Verlet",
                "nstlist": "20",
                "coulombtype": "Cut-off",
                "rcoulomb": "1.0",
                "vdwtype": "Cut-off",
                "rvdw": "1.0",
                "pbc": "xyz",
                "constraints": "none",
            },
            "em": {
                "integrator": "steep",
                "nsteps": "5000",
                "emtol": "1000.0",
                "emstep": "0.01",
                "cutoff-scheme": "Verlet",
                "nstlist": "20",
                "coulombtype": "PME",
                "rcoulomb": "1.0",
                "vdwtype": "Cut-off",
                "rvdw": "1.0",
                "pbc": "xyz",
                "constraints": "none",
            },
            "nvt": {
                "define": "-DPOSRES",
                "integrator": "md",
                "nsteps": "50000",
                "dt": "0.002",
                "nstxout-compressed": "1000",
                "nstenergy": "1000",
                "nstlog": "1000",
                "cutoff-scheme": "Verlet",
                "nstlist": "20",
                "coulombtype": "PME",
                "rcoulomb": "1.0",
                "vdwtype": "Cut-off",
                "rvdw": "1.0",
                "tcoupl": "V-rescale",
                "tc-grps": "Protein Non-Protein",
                "tau-t": "0.1 0.1",
                "ref-t": "300 300",
                "pcoupl": "no",
                "constraints": "h-bonds",
                "constraint-algorithm": "LINCS",
                "pbc": "xyz",
                "continuation": "no",
                "gen-vel": "yes",
                "gen-temp": "300",
                "gen-seed": "-1",
            },
            "npt": {
                "define": "-DPOSRES",
                "integrator": "md",
                "nsteps": "50000",
                "dt": "0.002",
                "nstxout-compressed": "1000",
                "nstenergy": "1000",
                "nstlog": "1000",
                "cutoff-scheme": "Verlet",
                "nstlist": "20",
                "coulombtype": "PME",
                "rcoulomb": "1.0",
                "vdwtype": "Cut-off",
                "rvdw": "1.0",
                "tcoupl": "V-rescale",
                "tc-grps": "Protein Non-Protein",
                "tau-t": "0.1 0.1",
                "ref-t": "300 300",
                "pcoupl": "C-rescale",
                "pcoupltype": "isotropic",
                "tau-p": "2.0",
                "ref-p": "1.0",
                "compressibility": "4.5e-5",
                "refcoord_scaling": "com",
                "constraints": "h-bonds",
                "constraint-algorithm": "LINCS",
                "pbc": "xyz",
                "continuation": "yes",
                "gen-vel": "no",
            },
            "md": {
                "integrator": "md",
                "nsteps": "250000",
                "dt": "0.002",
                "nstxout-compressed": "1000",
                "nstenergy": "1000",
                "nstlog": "1000",
                "cutoff-scheme": "Verlet",
                "nstlist": "20",
                "coulombtype": "PME",
                "rcoulomb": "1.0",
                "vdwtype": "Cut-off",
                "rvdw": "1.0",
                "tcoupl": "V-rescale",
                "tc-grps": "Protein Non-Protein",
                "tau-t": "0.1 0.1",
                "ref-t": "300 300",
                "pcoupl": "Parrinello-Rahman",
                "pcoupltype": "isotropic",
                "tau-p": "2.0",
                "ref-p": "1.0",
                "compressibility": "4.5e-5",
                "constraints": "h-bonds",
                "constraint-algorithm": "LINCS",
                "pbc": "xyz",
                "continuation": "yes",
                "gen-vel": "no",
            },
        }
        from czy_workbench.mdp_parameters import merge
        values=merge(defaults.get(stage_key,{}),self._workflow_mdp_overrides(stage_key))
        project_path = self.project_path_input.text().strip()
        if project_path:
            existing = Path(project_path) / self.command_builder.stage_mdp_name(stage_key)
            values=merge(values,self.parse_existing_mdp_file(existing))
        return values

    def generate_mdp_text_from_values(self, stage_key: str, values: Dict[str, str]) -> str:
        from czy_workbench.mdp_parameters import render
        return render(stage_key,values,MDP_TEMPLATE_FIELDS)

    def open_mdp_generation_dialog(self, stage_keys: List[str], only_missing: bool = False) -> bool:
        project_path = self.project_path_input.text().strip()
        if not project_path:
            QMessageBox.warning(self, self._translated("缺少项目路径"), self._translated("请先设置项目路径。"))
            return False
        os.makedirs(project_path, exist_ok=True)

        dialog = QDialog(self)
        dialog.setWindowTitle("MDP 参数设置与生成")
        dialog.resize(880, 720)
        layout = QVBoxLayout(dialog)

        intro_lines = []
        for key in stage_keys:
            intro_lines.append(f"{MDP_STAGE_TITLES.get(key, key)} → {self.command_builder.stage_mdp_name(key)}")
        intro = QLabel(
            "你可以在这里直接设置各阶段 .mdp 参数，确认后程序会自动生成对应 .mdp 文件。\n\n"
            + "\n".join(intro_lines)
        )
        intro.setWordWrap(True)
        layout.addWidget(intro)

        tabs = QTabWidget()
        editors: Dict[str, Dict[str, QLineEdit]] = {}

        for stage_key in stage_keys:
            page = QWidget()
            page_layout = QVBoxLayout(page)
            note = QLabel(
                f"<b>{MDP_STAGE_TITLES.get(stage_key, stage_key)}</b>："
                "请按你的体系需要修改参数。没有把握时，可以先用默认值。"
            )
            note.setWordWrap(True)
            page_layout.addWidget(note)

            form_widget = QWidget()
            form = QFormLayout(form_widget)
            try:
                values = self.default_mdp_values(stage_key)
            except (OSError,ValueError) as exc:
                QMessageBox.warning(self,"MDP 参数检查",str(exc));return False
            widgets: Dict[str, QLineEdit] = {}

            filename_edit = QLineEdit(self.command_builder.stage_mdp_name(stage_key))
            widgets["__filename__"] = filename_edit
            form.addRow("输出文件名", filename_edit)

            fields=list(MDP_TEMPLATE_FIELDS.get(stage_key, []))
            fields.extend(field for field in values if field not in fields)
            for field in fields:
                edit = QLineEdit(values.get(field, ""))
                widgets[field] = edit
                form.addRow(MDP_FIELD_LABELS.get(field, field), edit)

            form_scroll=QScrollArea()
            form_scroll.setWidgetResizable(True)
            form_scroll.setWidget(form_widget)
            form_scroll.setMinimumHeight(220)
            page_layout.addWidget(form_scroll,1)

            preview = QPlainTextEdit()
            preview.setReadOnly(True)
            preview.setMinimumHeight(180)

            def make_refresh(stage_key=stage_key, widgets=widgets, preview=preview):
                def _refresh():
                    values = {k: w.text().strip() for k, w in widgets.items() if not k.startswith("__")}
                    preview.setPlainText(self.generate_mdp_text_from_values(stage_key, values))
                return _refresh

            refresh_button = QPushButton("刷新该阶段 MDP 预览")
            refresh_fn = make_refresh()
            refresh_button.clicked.connect(refresh_fn)
            refresh_fn()
            page_layout.addWidget(refresh_button)
            page_layout.addWidget(preview)

            tabs.addTab(page, MDP_STAGE_TITLES.get(stage_key, stage_key))
            editors[stage_key] = widgets

        layout.addWidget(tabs)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.button(QDialogButtonBox.StandardButton.Ok).setText("生成并保存 .mdp")
        buttons.button(QDialogButtonBox.StandardButton.Cancel).setText(self._translated("Cancel"))
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        layout.addWidget(buttons)

        if dialog.exec() != QDialog.DialogCode.Accepted:
            return False

        generated_paths: List[Path] = []
        for stage_key, widgets in editors.items():
            filename = widgets["__filename__"].text().strip() or self.command_builder.stage_mdp_name(stage_key)
            values = {k: w.text().strip() for k, w in widgets.items() if not k.startswith("__")}
            mdp_text = self.generate_mdp_text_from_values(stage_key, values)
            target = Path(project_path) / filename
            target.parent.mkdir(parents=True, exist_ok=True)
            write_scientific_text(target,mdp_text,"Explicit MDP wizard save")
            {'genion':self.ions_mdp_input,'em':self.em_mdp_input,'nvt':self.nvt_mdp_input,'npt':self.npt_mdp_input,'md':self.md_mdp_input}[stage_key].setText(filename)
            generated_paths.append(target)
            if stage_key == self.mdp_stage_combo.currentText().strip():
                self.mdp_editor.setPlainText(mdp_text)

        joined = "\n".join(str(p) for p in generated_paths)
        self.append_log(f"[INFO] 已自动生成 MDP 文件：\n{joined}\n")
        QMessageBox.information(self, "MDP 已生成", f"已保存以下 MDP 文件：\n\n{joined}")
        self.load_current_mdp_text()
        return True

    def generate_current_stage_mdp(self) -> None:
        stage_key = self.mdp_stage_combo.currentText().strip()
        self.open_mdp_generation_dialog([stage_key])

    def generate_multiple_stage_mdps(self) -> None:
        self.open_mdp_generation_dialog(MDP_STAGE_KEYS)

    def ensure_mdp_files(self, stage_keys: List[str]) -> bool:
        project_path = self.project_path_input.text().strip()
        if not project_path:
            QMessageBox.warning(self, self._translated("缺少项目路径"), self._translated("请先设置项目路径。"))
            return False

        missing: List[str] = []
        missing_paths: List[str] = []
        for stage_key in stage_keys:
            if stage_key not in MDP_STAGE_KEYS:
                continue
            mdp_name = self.command_builder.stage_mdp_name(stage_key)
            mdp_path = Path(project_path) / mdp_name
            if not mdp_path.exists():
                missing.append(stage_key)
                missing_paths.append(f"{MDP_STAGE_TITLES.get(stage_key, stage_key)}：{mdp_path}")

        if not missing:
            return True

        reply = QMessageBox.question(
            self,
            "缺少 MDP 文件",
            "以下阶段缺少 .mdp 文件：\n\n"
            + "\n".join(missing_paths)
            + "\n\n是否现在打开参数设置窗口，并自动生成这些阶段的 .mdp 文件？",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.Yes,
        )
        if reply != QMessageBox.StandardButton.Yes:
            return False

        if not self.open_mdp_generation_dialog(missing, only_missing=True):
            return False

        return all((Path(project_path) / self.command_builder.stage_mdp_name(stage_key)).exists() for stage_key in missing)

    def current_mdp_filename(self) -> str:
        stage = self.mdp_stage_combo.currentText().strip()
        mapping = {
            "genion": self.ions_mdp_input.text().strip() or "ions.mdp",
            "em": self.em_mdp_input.text().strip() or "em.mdp",
            "nvt": self.nvt_mdp_input.text().strip() or "nvt.mdp",
            "npt": self.npt_mdp_input.text().strip() or "npt.mdp",
            "md": self.md_mdp_input.text().strip() or "md.mdp",
        }
        return mapping[stage]

    def save_current_mdp_text(self) -> None:
        project_path = self.project_path_input.text().strip()
        if not project_path:
            QMessageBox.warning(self, self._translated("缺少项目路径"), self._translated("请先设置项目路径。"))
            return
        os.makedirs(project_path, exist_ok=True)
        target = Path(project_path) / self.current_mdp_filename()
        write_scientific_text(target,self.mdp_editor.toPlainText(),"Explicit MDP editor save")
        self.append_log(f"[INFO] 已保存 MDP 文件：{target}\n")

    def load_current_mdp_text(self) -> None:
        project_path = self.project_path_input.text().strip()
        if not project_path:
            return
        target = Path(project_path) / self.current_mdp_filename()
        if target.exists():
            self.mdp_editor.setPlainText(target.read_text(encoding="utf-8", errors="replace"))
            self.append_log(f"[INFO] 已读取 MDP 文件：{target}\n")

    def _refresh_stage_panel(self) -> None:
        stage_key = self.current_stage_key()
        stage = next((s for s in DOCKING_STAGES if s.key == stage_key), DOCKING_STAGES[0])
        self.current_stage_title.setText(self._translated(stage.title))
        self.current_stage_desc.setText(self._translated_block(stage.description))
        status = self.docking_stage_status.get(stage_key, 'pending')
        note = self.docking_stage_notes.get(stage_key, self._docking_stage_note_for(stage_key))
        display_status = translate_status_value(status, getattr(self, 'ui_language', 'zh_CN'))
        self.command_preview.setPlainText(self._translated_block(f"当前状态：{display_status}\n\n{self.docking_plan_preview.toPlainText()[:4000]}"))
        self.stage_note.setPlainText(self._translated_block(note))

    def stage_note_for(self, stage_key: str) -> str:
        return self._translated_block(self._docking_stage_note_for(stage_key))

    def preview_current_stage_command(self) -> None:
        self.generate_docking_command_plan()
        self.tabs.setCurrentWidget(self.docking_tab)

    def validate_before_run(self, stage_key: str, check_mdp: bool = True) -> bool:
        try:
            project = self.project_path_input.text().strip()
            source = Path(self.pdb_input.text().strip()).expanduser()
            if not project or not source.is_file(): raise ValueError('请选择项目目录和存在的输入 PDB')
            if (Path(project) / 'existing_results.json').exists(): raise ValueError('已有结果项目应使用分析功能；新 MD 请选择其他目录')
            if (Path(project) / 'md.tpr').exists() and not (Path(project) / 'workflow_state.json').exists(): raise ValueError('该目录已有 MD 输入但没有本流程的续跑记录；请导入结果，或为新计算选择其他目录')
            command = self.gmx_path_input.text().strip() or 'gmx'
            if not shutil.which(command): raise ValueError('找不到可执行的 GROMACS，请刷新环境检测并设置 gmx 路径')
            for field,label in [(self.workflow_temperature_input,'温度'),(self.workflow_pressure_input,'压力'),(self.workflow_dt_input,'步长'),(self.workflow_box_distance_input,'盒边距')]:
                value=float(field.text())
                if not math.isfinite(value) or value<=0: raise ValueError(label+'必须为有限正值')
            for field in [self.workflow_em_steps_input,self.workflow_nvt_steps_input,self.workflow_npt_steps_input,self.workflow_md_steps_input]:
                value=float(field.text())
                if not math.isfinite(value) or value<=0 or not value.is_integer(): raise ValueError('阶段步数必须为正整数')
            salt=float(self.workflow_salt_conc_input.text())
            if not math.isfinite(salt) or salt<0: raise ValueError('盐浓度必须为非负有限数值')
            aux=self.docking_aux_input.text().strip()
            if aux and not Path(aux).is_file():raise ValueError('辅助配体文件不存在')
            if check_mdp and stage_key in MDP_STAGE_KEYS:
                mdp=Path(project)/self.command_builder.stage_mdp_name(stage_key)
                if not mdp.is_file(): raise ValueError('缺少阶段 MDP：'+str(mdp))
            return True
        except Exception as e:
            QMessageBox.warning(self,'运行前输入检查',str(e));return False

    def run_current_stage(self) -> None:
        self.scan_docking_complex()

    def run_pipeline_from_current_stage(self) -> None:
        self.start_oneclick_docking_to_md()

    def run_analysis_stage(self) -> None:
        self.tabs.setCurrentWidget(self.analysis_tab)
        if self.runner.is_running():
            QMessageBox.warning(self, "已有任务运行中", "当前已有任务正在执行，请等待完成或先停止。")
            return
        if not any(cb.isChecked() for cb in self._analysis_checkbox_map().values()):
            QMessageBox.information(self, "没有分析项", "请先勾选要运行的分析。")
            return
        analysis_index = self._validate_analysis_ready()
        if analysis_index is None:
            return
        self.analysis_index_input.setText(str(analysis_index))
        try: items = self.command_builder.analysis_command_items()
        except Exception as e:
            QMessageBox.warning(self,'分析参数检查',str(e));return
        if self.command_builder.use_hbond_legacy() and (self.analysis_hbond_num_checkbox.isChecked() or self.analysis_hbond_occ_checkbox.isChecked()):
            try:
                version = self._detect_gromacs_info().get("version", "未知版本")
            except Exception:
                version = "未知版本"
            self.append_log(f"[INFO] 当前 GROMACS 版本使用 hbond-legacy 兼容模式：{version}\n")
        if not items:
            QMessageBox.information(self, "没有分析项", "当前没有勾选任何分析项。")
            return
        commands = [cmd for _, cmd in items]
        self.analysis_command_labels = [label for label, _ in items]
        self.analysis_command_output_files = []
        for _, cmd in items:
            if "analysis/" in cmd:
                self.analysis_command_output_files.append(cmd)
        self.docking_run_mode = "analysis"
        self.docking_command_stage_sequence = []
        self._last_analysis_progress_index = 0
        self.queue_label.setText(f"正在执行分析队列：第 0 / {len(commands)} 项")
        self.append_log(f"[INFO] 准备开始执行 {len(commands)} 项分析。\n")
        self.runner.run_many(commands, self.project_path_input.text().strip())

    def stop_current_task(self) -> None:
        self.runner.terminate()
        self.append_log("[WARN] 已请求停止当前任务。\n")
        self.run_button.setEnabled(True)
        self.run_pipeline_button.setEnabled(True)
        if hasattr(self, 'docking_oneclick_button'):
            self.docking_oneclick_button.setEnabled(True)
        self.stop_button.setEnabled(False)
        self.queue_label.setText("Docking→MD 任务已停止")
        running_row = self.stage_list.currentRow()
        if running_row >= 0:
            key = DOCKING_STAGES[running_row].key
            self._set_docking_stage_status(key, 'failed', '用户手动停止于此阶段')
        if self.docking_run_mode == 'oneclick':
            self._write_workflow_state(status='stopped', failure_message='用户手动停止于当前阶段')
        self.docking_failure_hint_label.setText('运行状态：任务已被用户手动停止。再次点击“一键 Docking→MD”可从当前失败步骤继续。')

    def refresh_plot_file_list(self) -> None:
        project_path = Path(self.project_path_input.text().strip())
        analysis_dir = project_path / "analysis"
        self.plot_file_combo.clear()
        if analysis_dir.exists():
            for file in sorted(analysis_dir.glob("*.xvg")):
                self.plot_file_combo.addItem(file.name, str(file))
        if self.plot_file_combo.count() == 0:
            self.plot_file_combo.addItem("(没有找到 .xvg 文件)", "")

    def plot_selected_xvg(self) -> None:
        file_path = self.plot_file_combo.currentData()
        if not file_path:
            QMessageBox.information(
                self,
                self._translated("没有文件") if self._is_english_ui() else "没有文件",
                "Please refresh the analysis file list and choose a .xvg file first." if self._is_english_ui() else "请先刷新分析文件列表，并选择一个 .xvg 文件。",
            )
            return
        try:
            path = Path(file_path)
            if hasattr(self, "plot_combine_checkbox") and self.plot_combine_checkbox.isChecked():
                series = self._combined_plot_series(path)
                if len(series) >= 2:
                    title = f"{series[0][0].stem.split('_')[0].upper()} Combined"
                    self.plot_widget.plot_multiple_xvg(series, title=title)
                    self.append_log(f"[INFO] 已汇总绘制：{', '.join(p.name for p, _ in series)}\n")
                    return
            self.plot_widget.plot_xvg(path)
        except Exception as exc:
            QMessageBox.critical(
                self,
                self._translated("绘图失败") if self._is_english_ui() else "绘图失败",
                f"Cannot plot this file:\n{exc}" if self._is_english_ui() else f"无法绘制该文件：\n{exc}",
            )

    def save_current_plot(self) -> None:
        if not MATPLOTLIB_AVAILABLE:
            QMessageBox.warning(
                self,
                self._translated("无法导出") if self._is_english_ui() else "无法导出",
                "matplotlib is not available in the current environment." if self._is_english_ui() else "当前环境没有 matplotlib，不能导出图片。",
            )
            return

        source = getattr(self.plot_widget, "current_plot_source", None)
        if source is None:
            QMessageBox.information(
                self,
                self._translated("还没有图") if self._is_english_ui() else "还没有图",
                "Please plot an analysis result first, then export it." if self._is_english_ui() else "请先绘制一个分析结果，再导出图片。",
            )
            return

        default_dir = self._results_dir()
        default_dir.mkdir(parents=True, exist_ok=True)
        default_name = f"{Path(str(source)).stem}.png"
        output_path, _ = QFileDialog.getSaveFileName(
            self,
            self._translated("导出当前图片") if self._is_english_ui() else "导出当前图片",
            str(default_dir / default_name),
            "PNG 图片 (*.png);;JPG 图片 (*.jpg);;SVG 矢量图 (*.svg);;PDF 文件 (*.pdf)",
        )
        if not output_path:
            return

        try:
            self.plot_widget.save_current_figure(Path(output_path))
            self.append_log(f"[INFO] 已导出图片：{output_path}\n")
            QMessageBox.information(
                self,
                self._translated("导出成功") if self._is_english_ui() else "导出成功",
                f"The figure has been saved to:\n{output_path}" if self._is_english_ui() else f"图片已保存到：\n{output_path}",
            )
        except Exception as exc:
            QMessageBox.critical(
                self,
                self._translated("导出失败") if self._is_english_ui() else "导出失败",
                f"Cannot export the current figure:\n{exc}" if self._is_english_ui() else f"无法导出当前图片：\n{exc}",
            )

    def open_existing_xvg(self) -> None:
        start_dir = self.project_path_input.text().strip() or str(Path.home())
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "打开已有 .xvg 文件",
            start_dir,
            "XVGR/XVG files (*.xvg);;All files (*)",
        )
        if not file_path:
            return

        try:
            self.plot_widget.plot_xvg(Path(file_path))
            self.append_log(f"[INFO] 已打开分析结果文件：{file_path}\n")
        except Exception as exc:
            QMessageBox.critical(self, "打开失败", f"无法读取该 .xvg 文件：\n{exc}")

    def on_command_output(self, text: str) -> None:
        self.append_log(text)
        self.current_command_output_buffer += text
        if len(self.current_command_output_buffer) > 50000:
            self.current_command_output_buffer = self.current_command_output_buffer[-50000:]

    def on_command_started(self, command: str) -> None:
        self.current_command_text = command
        self.current_command_output_buffer = ''
        self.append_log("\n" + "=" * 90 + "\n")
        self.append_log(f"[RUN] {command}\n")
        self.append_log(f"[DIR] {self.runner.working_directory}\n")
        self.append_log("=" * 90 + "\n")
        self.run_button.setEnabled(False)
        self.run_pipeline_button.setEnabled(False)
        if hasattr(self, "docking_oneclick_button"):
            self.docking_oneclick_button.setEnabled(False)
        self.stop_button.setEnabled(True)
        if self.docking_run_mode == 'oneclick':
            self._write_workflow_state(status='running', current_index=max(self.runner.current_index, 0))
        self.tabs.setCurrentWidget(self.log_tab)

    def on_queue_progress(self, index: int, total: int) -> None:
        if self.docking_run_mode == "external":
            self.queue_label.setText("正在运行高级分析：" + getattr(self, "external_task_title", ""))
            return
        if self.docking_run_mode == "analysis":
            self.queue_label.setText(f"正在执行分析队列：第 {index} / {total} 项")
            if 0 < index <= len(self.analysis_command_labels) and index != self._last_analysis_progress_index:
                label = self.analysis_command_labels[index - 1]
                self._last_analysis_progress_index = index
                self.append_log(f"[INFO] 正在运行第 {index}/{total} 项分析：{label}\n")
            return
        self.queue_label.setText(f"正在执行 Docking→MD 队列：第 {index} / {total} 条命令")
        if self.docking_run_mode == "oneclick" and 0 < index <= len(self.docking_command_stage_sequence):
            stage_key, title = self.docking_command_stage_sequence[index - 1]
            for prev_idx in range(index - 1):
                prev_key, prev_title = self.docking_command_stage_sequence[prev_idx]
                self._set_docking_stage_status(prev_key, "done", prev_title)
            self._set_docking_stage_status(stage_key, "running", title)

    def on_command_finished(self, exit_code: int) -> None:
        prev_mode = self.docking_run_mode
        if prev_mode == 'oneclick' and getattr(self.runner, 'cancelled', False):
            self._write_workflow_state(status='stopped', exit_code=exit_code, failure_message='用户停止；未判定计算完成')
            self.run_button.setEnabled(True);self.run_pipeline_button.setEnabled(True)
            if hasattr(self, 'docking_oneclick_button'):self.docking_oneclick_button.setEnabled(True)
            self.stop_button.setEnabled(False);self.queue_label.setText('任务已停止')
            self.docking_failure_hint_label.setText('任务已停止；再次执行前需核对输入与检查点。')
            self.docking_run_mode = 'idle'
            return
        self.append_log(f"\n[DONE] 队列执行结束，退出码：{exit_code}\n")
        if prev_mode == 'oneclick' and exit_code != 0 and self._maybe_handle_grompp_charge_rounding_failure(exit_code):
            return
        self.run_button.setEnabled(True)
        self.run_pipeline_button.setEnabled(True)
        if hasattr(self, "docking_oneclick_button"):
            self.docking_oneclick_button.setEnabled(True)
        self.stop_button.setEnabled(False)
        self.queue_label.setText("当前没有运行任务")
        self.refresh_plot_file_list()
        if prev_mode == "oneclick":
            if exit_code == 0:
                for stage in ["clean_protein","parameterize_ligand","assemble_complex","solvate_ions","em","nvt","npt","md"]:
                    if self.docking_stage_status.get(stage) in {"ready","running","pending"}:
                        self._set_docking_stage_status(stage, "done", self.docking_stage_notes.get(stage, self._docking_stage_note_for(stage)))
                self._set_docking_stage_status("analysis", "ready", "MD 已完成，可切到分析与绘图继续分析。")
                self.docking_failure_hint_label.setText("运行状态：未失败。Docking→MD 已完整执行到 MD 完成。")
                self._write_workflow_state(status='completed', exit_code=0, current_index=len(self.last_oneclick_commands))
            else:
                idx = self.runner.current_index if self.runner.current_index >= 0 else 0
                if idx < len(self.docking_command_stage_sequence):
                    stage_key, title = self.docking_command_stage_sequence[idx]
                    self._set_docking_stage_status(stage_key, "failed", f"失败停在：{title}")
                    self.docking_failure_hint_label.setText(f"运行状态：当前失败于『{title}』，请查看日志尾部并修正后再次点击“一键 Docking→MD”继续。")
                    self._write_workflow_state(status='failed', current_index=idx, failure_message=f'失败停在：{title}', exit_code=exit_code)
                else:
                    self._write_workflow_state(status='failed', current_index=idx, failure_message='Docking→MD 队列执行失败', exit_code=exit_code)
        if prev_mode == "external":
            self.docking_run_mode = "idle"
            self.tabs.setCurrentWidget(self.analysis_tab)
            if endpoint_support.on_calculation_finished(self, exit_code, getattr(self, "external_task_title", "")):
                return
            if exit_code == 0:
                title = getattr(self, "external_task_title", "高级分析")
                detail = "MMPBSA 请点击“打开 MMPBSA 分析”查看能量表和曲线。" if "MMPBSA" in title else "请查看分析结果目录和执行日志。"
                self.append_log("[INFO] " + title + "完成。" + detail + "\n")
                QMessageBox.information(self, title + "完成", detail)
            else:
                QMessageBox.warning(self, "高级分析结束", f"退出码：{exit_code}。请查看执行日志和本次结果目录中的 calculation.log。")
            return
        if prev_mode == "analysis" and exit_code == 0:
            self.append_log("[INFO] 所选分析已执行完成，并已刷新 analysis/*.xvg 文件列表。\n")
            self.tabs.setCurrentWidget(self.analysis_tab)
            QMessageBox.information(self, "分析完成", "所选分析已执行完成，右侧图像列表已刷新。")
        elif prev_mode == "analysis":
            QMessageBox.warning(self, "分析结束但有报错", f"退出码不是 0：{exit_code}\n请查看日志。")
        elif exit_code == 0:
            QMessageBox.information(self, "完成", "Docking→MD 队列执行完成。请查看日志和项目目录中的输出文件。")
        else:
            QMessageBox.warning(self, "任务结束但有报错", f"退出码不是 0：{exit_code}\n请查看日志。")
        self.docking_run_mode = "idle"

    def on_command_failed(self, message: str) -> None:
        prev_mode = self.docking_run_mode
        if prev_mode == 'oneclick' and getattr(self.runner, 'cancelled', False):
            self._write_workflow_state(status='stopped', exit_code=exit_code, failure_message='用户停止；未判定计算完成')
            self.run_button.setEnabled(True);self.run_pipeline_button.setEnabled(True)
            if hasattr(self, 'docking_oneclick_button'):self.docking_oneclick_button.setEnabled(True)
            self.stop_button.setEnabled(False);self.queue_label.setText('任务已停止')
            self.docking_failure_hint_label.setText('任务已停止；再次执行前需核对输入与检查点。')
            self.docking_run_mode = 'idle'
            return
        self.append_log(f"[ERROR] {message}\n")
        self.run_button.setEnabled(True)
        self.run_pipeline_button.setEnabled(True)
        if hasattr(self, "docking_oneclick_button"):
            self.docking_oneclick_button.setEnabled(True)
        self.stop_button.setEnabled(False)
        self.queue_label.setText("当前没有运行任务")
        if prev_mode == "oneclick":
            self.docking_failure_hint_label.setText(f"运行状态：{message}")
            self._write_workflow_state(status='failed', failure_message=message, exit_code=-1)
        self.docking_run_mode = "idle"
        QMessageBox.critical(self, "执行失败", message)

    def append_log(self, text: str) -> None:
        text = self._translated_block(text)
        cursor = self.log_output.textCursor()
        cursor.movePosition(QTextCursor.MoveOperation.End)
        self.log_output.setTextCursor(cursor)
        self.log_output.insertPlainText(text)
        cursor = self.log_output.textCursor()
        cursor.movePosition(QTextCursor.MoveOperation.End)
        self.log_output.setTextCursor(cursor)

    def show_startup_changelog(self) -> None:
        try:
            dialog = QDialog(self)
            dialog.setWindowTitle(self._translated_block(f"{APP_NAME} - 更新日志"))
            dialog.resize(760, 760)

            layout = QVBoxLayout(dialog)

            title = QLabel(self._translated_block(f"<h2 style='margin:0;'>{APP_NAME}</h2><p style='margin-top:6px;'><b>{APP_VERSION}</b> · 当前为测试版</p>"))
            title.setTextFormat(Qt.RichText)
            title.setWordWrap(True)
            layout.addWidget(title)

            notes_html = "<br>".join([f"• {item}" for item in RELEASE_NOTES])
            notes = QLabel(self._translated_block(
                "<b>本版本已具备的功能：</b><br><br>"
                f"{notes_html}<br><br>"
                "<b>联系方式：</b><br>"
                f"邮箱：{CONTACT_EMAIL}<br>"
                f"WeChat：{CONTACT_WECHAT}<br><br>"
                "<b>捐赠二维码：</b>"
            ))
            notes.setTextFormat(Qt.RichText)
            notes.setWordWrap(True)
            notes.setOpenExternalLinks(False)
            layout.addWidget(notes)

            qr_label = QLabel()
            qr_label.setAlignment(Qt.AlignCenter)
            qr_pixmap = QPixmap()
            qr_pixmap.loadFromData(base64.b64decode(DONATION_QR_BASE64))
            if not qr_pixmap.isNull():
                qr_label.setPixmap(qr_pixmap.scaled(280, 280, Qt.KeepAspectRatio, Qt.SmoothTransformation))
            else:
                qr_label.setText(self._translated("二维码加载失败。"))
            layout.addWidget(qr_label)

            tips = QLabel(self._translated("你也可以在“帮助 -> 查看更新日志”中再次打开这个窗口。"))
            tips.setWordWrap(True)
            layout.addWidget(tips)

            buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok)
            buttons.accepted.connect(dialog.accept)
            layout.addWidget(buttons)

            dialog.exec()
        except Exception as exc:
            QMessageBox.warning(self, self._translated("更新日志打开失败"), self._translated_block(f"启动更新日志没有正常显示。\n\n错误信息：\n{exc}"))

    def show_extensions_info(self) -> None:
        status = self.extension_status or self._detect_extensions_info()
        lines = []
        if EXT_HELPER_AVAILABLE and extpkg is not None and hasattr(extpkg, "summary_lines"):
            try:
                lines = extpkg.summary_lines(status)
            except Exception:
                lines = []
        if not lines:
            lines = [
                f"扩展目录：{'已检测到' if status.get('installed') else '未检测到'}",
                f"扩展根目录：{status.get('root', '') or '无'}",
                f"扩展助手：{'已加载' if status.get('helper_available') else '未加载'}",
            ]
            categories = status.get("categories", {}) or {}
            lines.append(
                "功能就绪："
                f"MMPBSA={'√' if categories.get('mmpbsa_ready') else '×'}  "
                f"电势={'√' if categories.get('electrostatics_ready') else '×'}  "
                f"相互作用图={'√' if categories.get('interaction_ready') else '×'}  "
                f"PyMOL={'√' if categories.get('pymol_ready') else '×'}"
            )
            for name, info in (status.get("tools", {}) or {}).items():
                lines.append(f"- {name}: {'可用' if info.get('available') else '缺失'} {info.get('path', '')}".rstrip())

        QMessageBox.information(
            self,
            self._translated("高级扩展状态"),
            self._translated_block("高级分析扩展检测结果：\n\n" + "\n".join(lines)),
        )


    def show_about(self) -> None:
        ext_text = self.detect_extension_label.text() if hasattr(self, "detect_extension_label") else "高级扩展包：未知"
        QMessageBox.information(
            self,
            self._translated("关于"),
            self._translated_block(
                f"{APP_NAME}\n\n"
                f"版本：{APP_VERSION}\n\n"
                "面向结构建模、分子模拟与结果分析的桌面工作台，支持：\n"
                "1. 同一分子画布中的二维/三维建模、片段接枝、约束优化与构象比较\n"
                "2. CP2K 分子优化、Gaussian/ORCA 输入准备与量化结果读取\n"
                "3. GROMACS MD、CP2K QM/MM、PLUMED 与轨迹分析\n"
                "4. 统一任务日志、科研绘图、报告导出与外部工具联动\n\n"
                f"{ext_text}\n\n"
                f"邮箱：{CONTACT_EMAIL}\n"
                f"WeChat：{CONTACT_WECHAT}"
            ),
        )
from czy_workbench import install as install_workbench
install_workbench(MainWindow)


def main() -> int:
    app = QApplication(sys.argv)
    window = MainWindow()
    window.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
