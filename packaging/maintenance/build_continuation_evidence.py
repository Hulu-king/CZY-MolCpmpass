"""Versioned bounded evidence; retain every failed model and whole-domain non-acceptance."""
import copy,datetime,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_continuation_20261104';DOC=ROOT/'docs/workbench';P='exports/research_continuation_20261104/';V='0.12.0.dev6'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def write(p,v):Path(p).write_text(json.dumps(v,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
def proof(path,scope='Bounded named evidence; historical evidence is not represented as rerun.'):
    return dict(path=path,sha256=sha(ROOT/path),scope=scope)
def level(status,scope,paths):return dict(status=status,scope=scope,evidence=[proof(path,scope) for path in paths])
def main():
    now=datetime.datetime.now(datetime.timezone.utc).isoformat();before=read(OUT/'packages-before.json');after=read(OUT/'packages-after.json');assert before==after;write(OUT/'dependency-delta.json',dict(changes=[],before_sha256=sha(OUT/'packages-before.json'),after_sha256=sha(OUT/'packages-after.json'),scope='Existing chemistry runtime; no install or upgrade performed. Qt runtime was also not modified.'))
    addendum=dict(original_protocol=proof(P+'plumed-landscape-grid/protocol.json'),host_periodic_box=dict(enabled=True,minimum=[-100,-100],maximum=[100,100],unit='natural length'),cv_distance_uses_pbc=False,dumpgrid_stride=1000000,reason='Explicit pesmd host periodic-box fields and explicit final-step grid dump were required by the installed PLUMED build. Initial failed attempts and original protocol are retained.',driver_inputs=[proof(P+'plumed-landscape-grid/'+str(seed)+'/input') for seed in [17389,28183,40751]])
    write(OUT/'plumed-protocol-addendum.json',addendum)
    matrix=read(DOC/'FEATURE-MATRIX-0.12.0.dev5.json');matrix.update(version=V,version_observed_before_work='0.12.0.dev5',source_baseline='backups/20261104_research_continuation/manifest.json',created_utc=now,previous_matrix=proof('docs/workbench/FEATURE-MATRIX-0.12.0.dev5.json'))
    for row in matrix['features']:
        for item in row['validation']['code']['evidence']:
            path=ROOT/item['path']
            if path.is_file():item['sha256']=sha(path)
        if row['id']=='OPEN-QUANTUM':
            row['limitations']='有限 H–Ar 全电子 HF/PBE/B3LYP/PBE0；DFT 积分等级可显式选择。PBE0 有非零导数、Hessian 与网格差分；四种方法的 NH3 同几何势垒均未达到预设 2 kJ/mol 误差，不能当作通用精度接受。'
            row['validation']['numerical_benchmark']=level('verified_with_retained_model_failures',row['limitations'],[P+'pbe0-method-comparison-reviewed/result.json'])
        if row['id'] in {'RDKIT','EDITOR'}:row['validation']['ui']['evidence'].append(proof(P+'regression-followup/saddle/result.json','Actual coordinate-only file -> explicit manual bonds -> saved molecule -> native TS workflow.'))
        if row['id']=='PLUMED-FES':row['validation']['numerical_benchmark']=level('bounded_exact_mathematical_model', 'Three seeded 1M-step WT-METAD and exact 2D-model marginal, not biological FES acceptance.',[P+'plumed-landscape-grid/result.json',P+'plumed-protocol-addendum.json'])
        if row['id']=='IRC':row['validation']['numerical_benchmark']=level('bounded_saddle_and_endpoint_verification','NH3 two IRC resolutions and independent endpoint Hessians; grid-5 asymmetric TS connects both ways. Quantitative B3LYP barrier fails the explicit correlated-reference model gate.',[P+'ammonia-inversion-reviewed/result.json',P+'saddle-grid-refinement/result.json'])
    features=[
        ('SCF-STABILITY','显式 SCF 内部/外部稳定性','量化 → 电子结构选项 → SCF 稳定性',['electronic_stability','electronic_options','electronic_backend'], 'regression-followup/stability-fes/result.json','scf-stability-reviewed/result.json','Gas-phase closed-shell RHF/RKS local orbital-Hessian stability, unchanged reference; H2 spin-rotation curvature sign checked independently.','No unrestricted/PCM stability, automatic orbital repair, global ground-state or method-accuracy acceptance.'),
        ('SADDLE','局部鞍点优化与迭代查看','量化 → 局部鞍点优化；结果 → 路径播放',['saddle_optimizer','electronic_saddle','molecular_path_view'], 'regression-followup/saddle/result.json','saddle-grid-refinement/result.json','Three asymmetric NH3 guesses, full gradients, stable electronic references, final Hessian, rigid transformation and two-sided IRC at grid 5. Default grid-3 rotational gate remains failed.','Local near-saddle gas-phase 2–20 atom closed-shell route, <=150 basis functions, no constraints. Global search, other mechanisms, low-curvature modes and quantitative barriers remain open.'),
        ('WEIGHTED-FES','显式 COLVAR 重加权与分块自由能','分析 → 一维重加权自由能',['weighted_fes','weighted_fes_ui'], 'regression-followup/stability-fes/result.json','weighted-fes-current/result.json','Explicit scalar CV and dimensionless log weights; 3 seeds agree with independent PLUMED and exact mathematical marginal. Plot, block errors, sampled-range/low-local-ESS marking and source exports.','No inferred log weights, radial Jacobian, binding/standard-state correction or time-independent sampling claim. Blocks need independent correlation review; no biological FES acceptance.')]
    for ident,name,entry,modules,ui,numerical,scope,limits in features:
        paths=['czy_workbench/'+name+'.py' for name in modules];matrix['features'].append(dict(id=ident,name=name,entry=entry,implementation=paths,dependencies=['Existing NumPy/PySCF 2.14.0 or Qt/Matplotlib; PLUMED 2.10.2 for independent FES benchmark'],inputs=['Explicit scientific settings and fingerprinted sources'],outputs=['Native numerical result, logs, scientific conditions and source-bound export'],limitations=limits,todo=['Broader systems, numerical convergence and independent scientific/experimental review'],validation=dict(code=level('source_discovered','Current implementation hashes.',paths),ui=level('entry_verified',scope,[P+ui]),dependencies=level('existing_environment_verified','No dependency changes.',[P+'dependency-delta.json']),real_execution=level('executed_in_listed_scope',scope,[P+numerical]),numerical_benchmark=level('bounded_numerical_checks',scope,[P+numerical]),scientific_applicability=level('whole_domain_not_accepted',limits,[]))))
    write(DOC/('FEATURE-MATRIX-'+V+'.json'),matrix)
    gaps=read(DOC/'ESTER-GAPS-0.12.0.dev5.json');gaps.update(version=V,local_evidence_index=P+'validation-summary.json',previous_audit=proof('docs/workbench/ESTER-GAPS-0.12.0.dev5.json'))
    for row in gaps['rows']:
        row['dev5_status']=row['status']
        if row['id']=='Q02':row.update(current_scope='实际 HF/PBE/B3LYP/PBE0、IEF-PCM/C-PCM、LibXC 组成及显式 PySCF DFT 积分等级；默认 3 与加密 5 有具名核验。',remaining_gap='色散、可编辑通用 SCF 参数、更多方法/态/元素和溶剂自由能适用性。')
        if row['id']=='Q04':row.update(current_scope='现有约束优化/扫描/NEB/IRC，加上局部解析 Hessian P-RFO 鞍点；三个不对称 NH3 初猜、端点 Hessian、双分辨率与旋转/网格检查。',remaining_gap='通用自动 TS 搜索、多重势能面/分叉、较大及不同机理体系、动力学/活化自由能；具名 NH3 势垒模型误差仍未通过。')
        if row['id']=='Q07':row.update(current_scope=row['current_scope']+' 新增显式气相 RHF/RKS 内部与外部 SCF 稳定性，保留未检查状态并拒绝失败参考态激发/IRC/热化学。',remaining_gap='NMR 屏蔽/耦合、开壳层/PCM 稳定性、自动参考态修复、多参考及更多分片态。')
    write(DOC/('ESTER-GAPS-'+V+'.json'),gaps)
    domains=read(DOC/'DOMAIN-ACCEPTANCE-0.12.0.dev5.json');domains.update(version=V,created_utc=now,previous_acceptance=proof('docs/workbench/DOMAIN-ACCEPTANCE-0.12.0.dev5.json'),all_domains_accepted=False)
    updates={0:('新增坐标文件显式手动连接表、保存/重读与原文件保护的实际 TS 工作流。','复杂配位/环/立体、多文档和更多连接格式。',['regression-followup/saddle/result.json']),1:('RHF/RKS 显式稳定性、PBE0 非零梯度/Hessian 与网格；四种方法的 NH3 势垒模型门槛均失败并保留。','开壳层/PCM 稳定性、自动修复、强关联/多参考/ECP/相对论与方法误差。',['scf-stability-reviewed/result.json','pbe0-method-comparison-reviewed/result.json']),3:('NH3 三个不对称初猜的局部 P-RFO 鞍点、稳定参考态、Hessian、双向 IRC 和端点极小值；加密积分网格通过旋转检查。','自动全局 TS、其他机理/分叉、真实动力学、活化自由能；B3LYP/PBE0 等定量势垒门槛未通过。',['ammonia-inversion-reviewed/result.json','saddle-grid-refinement/result.json','regression-followup/saddle/result.json']),8:('三个独立 seed 各 100 万步的 PLUMED WT-METAD，以及原生重加权，对同一解析二维势的边缘自由能通过预设误差；来源/曲线/分块导出已实测。','生物/药物/材料真实体系的 CV、时间相关性、采样独立性、收敛、Jacobian/标准态与实验适用性。',['plumed-landscape-grid/result.json','weighted-fes-current/result.json','plumed-protocol-addendum.json','regression-followup/stability-fes/result.json'])}
    for index,(verified,remaining,paths) in updates.items():
        row=domains['domains'][index];row.update(verified_scope=verified,remaining=remaining,status='partial_scope_verified',whole_domain_accepted=False);row['evidence'] += [proof(P+path) for path in paths]
    domains['reaction_barrier_model_comparison']=read(OUT/'pbe0-method-comparison-reviewed/result.json')['models'];domains['current_scientific_review_scope']='Local implementation checks and named numerical/model studies only. Neither independent human scientific review nor experiments completed.';write(DOC/('DOMAIN-ACCEPTANCE-'+V+'.json'),domains)
    scope=read(DOC/'RESEARCH-SCOPE-0.12.0.dev5.json');scope.update(version=V,updated_utc=now);scope['ester_comparison_points']['source']='docs/workbench/ESTER-GAPS-'+V+'.json'
    for index,(verified,remaining,paths) in updates.items():scope['stages'][index]['current_scope']=verified;scope['stages'][index]['current_remaining']=remaining
    write(DOC/('RESEARCH-SCOPE-'+V+'.json'),scope)
    lines=['CZY MolCpmpass '+V+' — 逐领域科研验收','全领域验收尚未完成；没有把一次接口运行、工程测试或具名小体系直接当作全领域科学接受。','本轮保留原有 30 条工作流和 Ester 源码对比 65 点；当前 54 项功能各保留六个独立证据层级。','用户明确暂不删除；所有清理目标、旧版本/证据和研究原始文件保留。','']
    for i,row in enumerate(domains['domains'],1):lines += [str(i)+'. '+row['name'],'已核对：'+row['verified_scope'],'未完成：'+row['remaining'],'独立科研审核：未完成。','']
    lines += ['NH3 电子势垒模型比较：相同 B3LYP 驻点几何/aug-cc-pVDZ，参考为 RHF-CCSD(T)。不是实验、零点、自由能或速率参考。']
    lines += [f"{row['method']}: barrier={row['electronic_barrier_kj_mol']:.6f}, error={row['same_geometry_reference_error_kj_mol']:+.6f} kJ/mol; <=2kJ/mol: {row['within_declared_2kj_mol']}" for row in domains['reaction_barrier_model_comparison']]
    (OUT/'DOMAIN-ACCEPTANCE.txt').write_text('\n'.join(lines)+'\n')
    guide='''CZY MolCpmpass 0.12.0.dev6 开发快照 — 使用与验收范围
当前为本机 Linux/CPU 有界开发验证；全领域功能、独立研究审核与真实实验验证尚未完成。原有功能、旧证据及原数据全部保留。

SCF 稳定性：量化 → 电子结构选项 → SCF 稳定性。明确选择内部或内部+外部。当前仅气相闭壳层 RHF/RKS，结果区分别显示未检查/稳定/不稳定。不自动修复参考态。不稳定参考态不能继续激发、IRC 或 RRHO。
DFT 积分网格：同一页可选 PySCF 等级 1–7；默认 3，HF 不使用 DFT 网格。所选等级存入分子档案/输入/实际方法记录。现有严格 NH3 旋转检查中等级3未通过，等级5通过，不能把该结果推广到任意体系。其他引擎不能静默忽略显式 PySCF 网格。
局部鞍点：先由化学判断、扫描或 NEB 得到附近初猜。量化任务选局部鞍点优化；在电子结构选项填写信赖半径、梯度和步数，并明确启用内部与外部 SCF 稳定性。仅限2–20原子、150基函数、气相闭壳层、无约束。初始恰好一个负曲率，每步稳定性/解析Hessian、轨道/几何条件检查；末态完整梯度与恰好一个明确虚频。有限网格Hessian反对称残差逐点评估，超过1e-4 Eh/Bohr²即停，否则取对称部分步进，原始末态Hessian保留。
鞍点结果不自动覆盖分子；可看迭代、核对后用载入计算结构。采用前再次核对源摘要，支持撤销。结果→过渡态检查与IRC继续核对两端，继承实际DFT网格和参考态设置。三种NH3初猜和双向路径通过不等于任意反应/势垒/速率已接受。
坐标文件建模：小分子XYZ/PDB/GRO打开后可进入原子/化学键编辑。连接表起初为空，手工定义真实键级/形式电荷并检查显式氢；不会按距离猜键级。该编辑器接受1–300原子，保存分子档案/SDF后再进入分子工作流，原始坐标文件不覆盖。
一维自由能：分析→一维重加权自由能，支持拖入本地COLVAR。必须有唯一FIELDS表头、严格递增time，显式选CV及无量纲对数权重列；原始偏置能不是对数权重。填写CV/时间单位、区间、带宽、周期性、网格和块数；可明确选择无偏等权。完成条件核对后计算。曲线含分块SE；时间独立性尚须核对。采样范围外/局部权重ESS<20用浅虚线，KDE有限尾部不等于采样覆盖。数值与条件页含全部曲线、原始条件/来源摘要；PNG/SVG/CSV/JSON及精确COLVAR副本导出至新目录。改条件、源文件变化、晚到结果或忙碌资源拒绝均有核对。

模型误差：NH3电子势垒相对同几何CCSD(T)/aug-cc-pVDZ，B3LYP差约-4.3767、PBE0差约-3.2004 kJ/mol，均未达到预设2 kJ/mol门槛。当前HF/PBE也未达到。未通过结果和原门槛保留；不得据此报告实验、活化自由能或反应速率。
增强采样基准：三seed各100万步，二维数学势4(x²-1)²+0.5x+0.5y²、kBT=1；PLUMED与原生重加权对同一解析边缘自由能核对。显式宿主周期盒与DUMPGRID参数见补充记录，失败尝试全保留。它不替代生物/药物自由能验收。
科研边界：详见同版DOMAIN-ACCEPTANCE；NMR、IR/Raman强度、NTO/激发态优化、强关联/ECP/相对论、共价QM/MM、蛋白膜/核酸/糖多长轨迹、对接排序/亲和力、材料声子/输运、跨平台/SSH/Slurm等仍有未完成验收门槛。
清理：用户已明确暂不删除。未调用Gaussian，未新增/升级依赖，未移动/删除旧版本、缓存清单目标和研究原数据。回退工具默认只预览，实回退仅在隔离副本验证；运行中的安装未回退。
'''
    (DOC/('RESEARCH-WORKFLOWS-'+V+'.txt')).write_text(guide)
    (DOC/('RESEARCH-WORKFLOWS-'+V+'.en.txt')).write_text('''CZY MolCpmpass 0.12.0.dev6 development snapshot — bounded Linux/CPU verification
Whole-domain features, independent research review and experimental validation remain incomplete.
Electronic options: choose internal or internal+external gas-phase closed-shell RHF/RKS stability. Unchecked remains unchecked. No orbital repair. Failed checked references cannot continue excitation, IRC or RRHO.
Explicit PySCF DFT grid levels 1–7 are saved with input, document and actual engine identity (default3; unused by HF). NH3 strict rigid-rotation check failed at grid3 and passed at grid5. Derived IRC inherits the source grid. This is not arbitrary-system grid convergence.
Local saddle task: supply a near-saddle guess with exactly one negative curvature. Explicit SCF internal+external checks required. Gas phase, 2–20 atoms, <=150 basis functions, closed shell and no constraints. Exact finite-grid analytic Hessians each step, arithmetic symmetric part with recorded raw antisymmetry bound1e-4 Eh/bohr2, full-gradient convergence and fresh final one-imaginary-mode Hessian. Result does not replace the molecule automatically. Inspect iterations, adopt deliberately with source-hash check and undo; then verify both IRC endpoints.
Coordinate-only small molecules: use the original atom/bond editor for XYZ/PDB/GRO, define bonds/formal charges explicitly. No distance-based bond-order inference. Limit1–300 atoms; original coordinate files remain unchanged.
Analysis -> 1D reweighted free energy: drop local COLVAR with a unique FIELDS header and strictly increasing time. Select scalar CV and dimensionless log weights explicitly, or explicit unbiased equal weights. Raw bias energy is not a log weight. Set units/time interval/grid/bandwidth/periodicity/blocks and review conditions. KDE curve and block SE are shown; block independence is not established. Dashed tails indicate outside sampled CV range or local weight ESS<20. Export exact source, JSON/CSV and PNG/SVG to a fresh directory. Edited settings invalidate results; changed sources refuse export; resource refusal permits retry.
Scientific model failure retained: same B3LYP NH3 stationary geometries with aug-cc-pVDZ and RHF-CCSD(T) reference. B3LYP error-4.3767 and PBE0-3.2004 kJ/mol; HF/PBE also fail the predeclared2kJ/mol bound. This is an electronic same-geometry comparison, not an experimental/ZPE/free-energy/rate reference.
FES benchmark:3 seeds x1M actual WT-METAD steps, known2D mathematical potential and exact marginal at kBT1; native estimator independently compared with PLUMED. Host-box/final-grid protocol addendum and failed attempts retained. No biological FES acceptance inferred.
See versioned DOMAIN-ACCEPTANCE for remaining NMR, IR/Raman intensities, NTO/excited-state optimization, correlated/ECP/relativistic methods, covalent QM/MM, broader biomolecular MD/docking, phonons/transport and cross-platform/remote delivery gates.
No Gaussian invocation or dependency additions/upgrades. The user explicitly deferred cleanup: original science, old evidence, caches and versions retained. Rollback is preview by default and tested only in an isolated source copy.
''')
    print(json.dumps(dict(features=len(matrix['features']),domains=len(domains['domains']),whole_domain_accepted=False)))
if __name__=='__main__':main()
