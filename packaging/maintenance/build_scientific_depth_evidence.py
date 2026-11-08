"""Assemble this development snapshot's dated evidence and ongoing research plan."""
from pathlib import Path
import copy,hashlib,json
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'exports/scientific_depth_20261104'
DOC=ROOT/'docs/workbench'
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def save(path,value):Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n')
matrix=json.loads((DOC/'FEATURE-MATRIX-0.11.0.json').read_text())
matrix.update(version='0.12.0.dev3',baseline_version='0.12.0.dev2',source_baseline='backups/20261104_scientific_depth/manifest.json',
    evidence_note='Older 0.11.0 execution evidence remains dated; this snapshot does not relabel it as a fresh research validation.')
for row in matrix['features']:
    row['retained_baseline_version']='0.11.0'
    for key,state in row['validation'].items():
        if key!='code':state['scope']='保留的 0.11.0 证据，非本轮逐项重跑：'+state['scope']
    row['validation']['code']['evidence']=[dict(path=p,sha256=sha(ROOT/p),scope='本轮当前源码指纹；不据此推断科学有效性') for p in row['implementation'] if (ROOT/p).is_file()]

def feature(id,name,entry,implementation,dependencies,inputs,outputs,limitations,ui,execution,numeric=None):
    def state(status,scope,paths=()):
        return dict(status=status,scope=scope,evidence=[dict(path=p,sha256=sha(ROOT/p)) for p in paths if (ROOT/p).is_file()])
    matrix['features'].append(dict(id=id,name=name,entry=entry,implementation=implementation,dependencies=dependencies,inputs=inputs,outputs=outputs,
        limitations=limitations,todo=['扩展到明确的研究体系、更多方法/基组和独立科研审核；本轮普通分子通过不替代这些阶段'],
        validation=dict(code=state('source_discovered','当前独立实现；未并入 Ester 源码',implementation),
            ui=state('entry_verified',ui),dependencies=state('verified_for_listed_environment','当前 Linux 本机 RDKit 2026.09.1、SciPy 1.16.3、PySCF 2.14.0；其他机器未因此通过'),
            real_execution=state('executed_in_listed_scope',execution),
            numerical_benchmark=state('verified_in_listed_scope' if numeric else 'not_performed',numeric or '未完成该功能独立数值基准'),
            scientific_applicability=state('requires_project_specific_review','方法、基组、质子化/电子态、采样、误差和具体研究结论仍需按研究问题审核'))))

feature('MODEL-GEOMETRY','内坐标分支编辑与等式约束优化','分子建模 → 建模 → 几何与约束',
    ['czy_workbench/molecular_geometry.py','czy_workbench/molecular_constraints.py','czy_workbench/molecular_geometry_ui.py'],['RDKit','SciPy'],['明确化学图、按顺序原子 ID、Å/° 目标、冻结定义'],['分支新坐标、约束误差、投影梯度、能量与终止原因'],
    '直接编辑仅支持可切分的成键分支；闭环不可刚体切开。最多 32 个内坐标约束；约束数值通过不证明模型或机制正确。',
    '真实桌面编辑/撤销/保存/重开/约束与输入交接；见 desktop-second/result.json',
    '丁烷键长+扭转目标和冻结坐标实算；水三种力场受限优化。',
    '独立角度网格对照同一 MMFF94/MMFF94s/UFF 势能；能量差 <1e-4 kcal/mol。未以此验证力场物理精度。')
feature('OPEN-QUANTUM','开源分子量化计算','分子建模 → 量化计算 → PySCF',
    ['czy_workbench/electronic_backend.py','czy_workbench/electronic_worker.py','czy_workbench/molecular_ui.py'],['PySCF','NumPy','SciPy','h5py'],['显式 H–Ar 分子、总电荷、多重度、HF/PBE/B3LYP、基组、约束'],
    ['真实 SCF/梯度、优化、解析频率、Mulliken、轨道、自旋诊断、CHK/Molden/Hessian、methods.json'],
    '本路线为有限气相全电子 H–Ar；100 原子/300 基函数，解析 Hessian 限 50 原子/150 基函数。内存设置是库软设置。无重元素/ECP、溶剂、TD/NMR、IR/Raman 强度或任意 Gaussian 功能等价承诺。PySCF 原生 Windows 需 WSL。',
    '默认开源引擎；真实运行/采用/详情/JSON 拖入/取消，见 open-desktop 验证目录。',
    '真实 H2/H2O/H：HF、PBE、B3LYP、UHF、受限优化、解析 Hessian；没有调用 Gaussian。',
    'H2 HF/STO-3G 能量 1e-8 Eh 参考；解析梯度对独立能量差分；振动频率对曲率和 SI 单位参考，差约 0.008 cm-1。仅覆盖所列数值案例。')
feature('QUANTUM-SOURCES','量化来源、作业分离与受控采用','计算结果 → 导入量化输出 / 载入优化结构',
    ['czy_workbench/molecular_results.py','czy_workbench/molecular_quantum.py','czy_workbench/molecular_ui.py'],['标准 Python','已支持的原生输出格式'],['Gaussian/ORCA 有限输出、原生 PySCF JSON、来源字节'],
    ['按原生边界分离的作业、完整指数能量、SCF 诊断、校验副本、坐标来源'],
    'G/O 仍为有界简读器，32 MiB；没有因本轮实现通用波函数或全格式多 job 解析。G/O 只用文本夹具，未运行商业引擎。外部原子顺序仍需显式核对。',
    '多作业选择、源副本、电子态变更阻止采用、JSON 拖入与约束交接。',
    '真实 PySCF 结果与 CP2K 回归；G/O 正负指数、失败/截断、多作业与源变化夹具。')
feature('NORMAL-MODE-VIEW','正常模式位移预览','计算结果 → 振动预览',
    ['czy_workbench/molecular_vibrations.py','czy_workbench/ui.py'],['PySCF 正常模式','NGL/Qt WebEngine'],['与当前几何/原子顺序匹配的正常模式位移'],['可播放位移、负频率方向、显示振幅、停止恢复'],
    '显示速度/振幅是观察参数，非真实 MD 或热振幅；不修改科学坐标/撤销/保存。外部结果仅有频率数字时不能播放。',
    '真实 NGL 坐标变化与原模型/历史完全不变、停止恢复。',
    '真实 HF H2 优化+解析 Hessian 产生的模式播放。',
    '模式来源频率通过能量曲率对照；播放本身只做显示隔离验收。')
feature('CONFORMER-QUALITY','构象能量比较与优化采用质量','几何优化 / 计算结果 → 构象比较',
    ['czy_workbench/molecular_backend.py','czy_workbench/chemistry.py','czy_workbench/molecular_ui.py'],['RDKit'],['同一化学物种与力场候选、步数、立体化学'],
    ['已收敛候选相对能量、未收敛保留、来源状态、禁止混合方法'],
    '仍为单级 ETKDG+力场去重，不是完整多级搜索/布居或实验构象证明。',
    '统一默认/兼容入口；未收敛不自动采用，旧构象表与量化结果分开展示。',
    '真实力场和原有分子/手动建模回归；低步数不收敛与混方法反例。')
save(DOC/'FEATURE-MATRIX-0.12.0.dev3.json',matrix)

groups={
 'MD':['生成参数与实际运行一致，明确时间/长度/温压单位','最小化失败、约束异常、陈旧产物必须阻断后续步骤','普通教学体系跨准备/平衡/生产/分析闭环；科研体系另审平衡、守恒和采样'],
 'PREPARATION':['化学形式、键级、形式电荷、质子化、原子映射可追溯','蛋白缺失/非标残基/金属、膜上下叶、力场与参数化失败明确保留','用明确来源的普通配体/蛋白/膜样例实跑；不将准备成功当参数可信或膜平衡'],
 'DOCKING':['搜索盒与受体/配体化学形式明确','对称/重排原子映射后计算构象 RMSD；失败/边界姿势可见','对接分数、端点能量与实验亲和力独立评价'],
 'QMMM':['QM/MM 原子映射、边界、电荷/自旋、耦合参数与运行输入一致','跨 CPU/GPU/分区变化验证单位、来源与结果接回','教学试算与研究机制验证分开；不猜分区或电子态'],
 'SAMPLING':['CV 定义、单位、PBC/映射和偏置作用一致','重建、诊断、独立重复和人工科研审核保留不同状态','相关性、有效采样、FES 收敛与误差有明确依据'],
 'ANALYSIS':['统计范围、单位、质量权重、拓扑与轨迹映射明确','时间重复/重启、非有限、缺列和不兼容组合必须失败','数值参考、重复间误差与可编辑导出一致；帧数不当独立重复'],
 'LIFECYCLE':['配置/文件/工具/来源版本可复核','取消、失败、重开、恢复、源变更与无损保存实际验收','导入/打包不隐式运行；参数修订与原始证据保留'],
}
mapping={
 'MD':'MD','GPU':'MD','DOCK-IMPORT':'PREPARATION','VINA':'DOCKING','RDKIT':'PREPARATION','EDITOR':'PREPARATION','REPAIR':'PREPARATION','ORIENTATION':'PREPARATION','MEMBRANE':'PREPARATION','AMBER':'PREPARATION',
 'CP2K':'QMMM','CP2K-METHOD':'QMMM','QMMM':'QMMM','PLUMED-DRIVER':'SAMPLING','PLUMED-FES':'SAMPLING','ANALYSIS':'ANALYSIS','TRAJECTORY':'ANALYSIS','ENDPOINT':'ANALYSIS','STATISTICS':'ANALYSIS','CHEMISTRY':'ANALYSIS','UNITS':'ANALYSIS','REPORTS':'ANALYSIS'}
baseline=json.loads((DOC/'FEATURE-MATRIX-0.11.0.json').read_text())
own=[]
for row in baseline['features']:
    area=mapping.get(row['id'],'LIFECYCLE')
    own.append(dict(id=row['id'],name=row['name'],entry=row['entry'],area=area,status='pending_deep_revalidation',
        retained_evidence='docs/workbench/FEATURE-MATRIX-0.11.0.json',required_exits=groups[area],
        note='本轮共有回归不等于此功能完成独立方法基准或研究适用性审核。'))
audit=Path('/home/rog/.codex/.chatgpt-projects/g-p-69c5949dd798819190d9f294cae3c2c7/outputs/ester_study_20261104_v201/gap-audit.json')
target=json.loads(audit.read_text())['rows'] if audit.is_file() else []
delta={
 'M08':'新增真实 B/A/D 分支编辑；闭环保留拒绝，非任意约束几何编辑。',
 'M09':'新增等式约束、冻结并用、保存/重开和 PySCF/经典优化；扫描仍未完成。',
 'Q01':'新增开源 PySCF 四类真实计算；不依赖 Gaussian。',
 'Q10':'商业 Gaussian 运行不作为默认必需路线；保留格式兼容，科学功能优先开源实现。',
 'Q11':'量化 ORCA 为可选兼容，不作为所有用户的必需引擎。',
 'R01':'新增 PySCF 解析 Hessian、位移和播放；G/O 简读器仍只有频率数字。',
 'R04':'新增实际 SCF 循环、梯度和自旋诊断；完整热化学尚未完成。',
 'R05':'新增真实 MO 数据、CHK/Molden 产物；轨道/电子密度等值面查看尚未完成。',
 'R08':'新增实际 Mulliken；其他布居和电荷方法未因此完成。',
 'R15':'新增稳定 ID、电子态草稿检查、原生边界分离和来源副本；外部完整波函数配对仍待做。',
 'R18':'新增正常模式显示隔离；不是完整统一路径/轨迹工作区。',
 'W02':'新增量化来源副本和坐标出处；完整多文档资产项目仍待做。',
}
for row in target:
    row['current_snapshot_delta']=delta.get(row['id'],'未在本轮声称补齐；保留原缺口，后续按独立功能链路验收。')
    row['acceptance_policy']='入口/依赖/实际执行/数值与失败反例/完整交接/研究适用性分别说明；不得只以菜单或模板存在结项。'
plan=dict(version='0.12.0.dev3',scope='持续完善完整科研工作流；本轮是一轮有证据的实改，不是全部目标完工',
    default_direction='开源计算后端与自有建模/约束/任务/分析；商业 Gaussian 不是必需依赖',
    discovered_local_engines=dict(gaussian='/media/Project/Ubuntu/Gaussian/Gaussian_16C_Linux/g16/g16',gaussian_executed=False,system_orca='/usr/bin/orca is GNOME accessibility, not quantum ORCA'),
    stages=[
        dict(id='current',name='分子操作与开源量化基础闭环',status='implemented_in_listed_scope',exits=['几何/约束实际改坐标并优化','开源 HF/DFT 实跑与结果接回','数值差分/曲率/网格参考','失败、取消、源与设置变更、文件交接']),
        dict(id='next-original',name='原有 MD/准备/对接/QM-MM/分析逐流程深化',status='pending',exits=['按下列原有功能逐项完成方法参考和真实端到端样例；保留科研适用性边界']),
        dict(id='next-quantum',name='开源量化任务与波函数分析扩展',status='pending',exits=['方法/基组/溶剂/色散与 SCF 诊断','势能扫描/路径/激发态','轨道/密度/ESP/IR/Raman/NTO 等实际数据与可视化']),
        dict(id='next-workspace',name='多文档、长期任务和资产管理',status='pending',exits=['可恢复任务与来源资产','多文件/多电子态严格配对','SSH/Slurm 优先接开源引擎','图谱/引用与科学数据导出']),
        dict(id='next-materials',name='周期材料与输入扩展',status='pending',exits=['晶胞/对称性/超胞/晶面','ChemDraw/离线图片识别与可校改候选','每种路线独立数值与失败验收'])],
    original_features=own,target_comparison_points=target,
    non_claims=['没有把全部原有功能标成已完成独立科研验证','没有把 PySCF 几个方法称为 Gaussian 全部算法的自研替代','没有修改或运行用户原有研究项目','没有启用未验证 GPU/远端生产任务'])
save(DOC/'SCIENTIFIC-ROADMAP.json',plan)
text=['科研工作流持续完善清单 — 0.12.0.dev3\n\n默认方向：开源计算，自有交互与分析。Gaussian 不是必需依赖。\n本轮实际范围和边界见 SCIENTIFIC-DEPTH-0.12.txt；不是全部功能已完成科学验证。\n\n后续顺序\n']
for stage in plan['stages']:text.append(stage['id']+' / '+stage['name']+' / '+stage['status']+'\n'+'\n'.join('  '+v for v in stage['exits'])+'\n')
text.append('\n原有功能逐项退出条件\n')
for row in own:text.append('\n'+row['id']+' '+row['name']+'\n'+'\n'.join('  '+v for v in row['required_exits'])+'\n')
text.append('\nEster 功能差距继续保留\n')
for row in target:text.append(row['id']+' '+row['title']+'：'+row['current_snapshot_delta']+'\n')
(DOC/'SCIENTIFIC-ROADMAP.txt').write_text(''.join(text))
deps=[]
for wheel in sorted((OUT/'dependencies').glob('*.whl')):
    deps.append(dict(wheel=wheel.name,sha256=sha(wheel),bytes=wheel.stat().st_size))
save(OUT/'dependencies/installed-receipt.json',dict(added=deps,existing_numpy_rdkit_unchanged=True,scope='local runtime/workbench-env only; no Gaussian invocation'))
lines=['# Additional wheels for the existing scientific runtime; do not replace its NumPy/RDKit pins.']
for dep in deps:
    name,version=dep['wheel'].split('-')[:2];lines.append(name+'=='+version+' --hash=sha256:'+dep['sha256'])
(ROOT/'packaging/workbench/scientific-depth-requirements.txt').write_text('\n'.join(lines)+'\n')
print(json.dumps(dict(version=matrix['version'],matrix_features=len(matrix['features']),original_feature_workstreams=len(own),retained_comparison_points=len(target)),ensure_ascii=False))
