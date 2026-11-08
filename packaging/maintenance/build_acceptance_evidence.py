"""Refresh bounded method evidence without promoting it to universal research acceptance."""
import copy,datetime,hashlib,json,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_acceptance_20261104';DOC=ROOT/'docs/workbench';PREFIX='exports/research_acceptance_20261104/';OLD='exports/research_extensions_20261104/'
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text())
def write(path,value):Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n')
def proof(path,scope):return dict(path=path,sha256=sha(ROOT/path),scope=scope)
def level(status,scope,paths):return dict(status=status,scope=scope,evidence=[proof(p,scope) for p in paths])
def main():
    now=datetime.datetime.now(datetime.timezone.utc).isoformat();thermo=read(OUT/'thermo-numerical-reviewed/result.json');cp=read(OUT/'counterpoise-numerical/result.json');assert thermo['passed'] and cp['passed'];md=read(OUT/'md-ensembles/result.json') if (OUT/'md-ensembles/result.json').is_file() else None
    strict=read(OUT/'md-time-step-strict/result.json') if (OUT/'md-time-step-strict/result.json').is_file() else None
    double=read(OUT/'md-time-step-double/result.json') if (OUT/'md-time-step-double/result.json').is_file() else None
    matrix=read(DOC/'FEATURE-MATRIX-0.12.0.dev4.json');matrix.update(version='0.12.0.dev5',updated_utc=now,source_baseline='backups/20261104_research_acceptance/manifest.json',historical_matrix='docs/workbench/FEATURE-MATRIX-0.12.0.dev4.json')
    matrix['historical_initial_version_observed']=matrix['version_observed_before_work'];matrix['version_observed_before_work']='0.12.0.dev4'
    for row in matrix['features']:
        row['historical_code_validation']=copy.deepcopy(row['validation']['code']);row['validation']['code']=level('source_discovered','当前源码摘要；科学数值证据保留原来的日期和范围。',[p for p in row['implementation'] if (ROOT/p).is_file()])
    for row in matrix['features']:
        if row['id'] in {'MD','MD-DIAGNOSTICS'}:
            if md:row['validation']['real_execution']=level('executed_in_listed_scope','三初速度 TIP3P：50 ps NVT + 100 ps NPT + 500 ps 生产；成对 100 ps NVE。',[PREFIX+'md-ensembles/result.json'])
            if md and md['passed']:row['validation']['numerical_benchmark']=level('verified_in_listed_scope','所列水模型有限样本温度/动能方差、密度重复与步长测试；不是蛋白/膜采样验收。',[PREFIX+'md-ensembles/result.json'])
            if strict:row['validation']['numerical_benchmark']=level('verified_in_listed_scope' if strict['passed'] else 'requires_method_specific_check','有限水系综判据与更严格三时间步积分检查分开记录；三时间步通过='+str(strict['passed'])+'；不能扩大为全体系 MD 科研验收。',[PREFIX+'md-ensembles/result.json',PREFIX+'md-time-step-strict/result.json'])
            if double:
                row['validation']['numerical_benchmark']['scope']+=' 现有双精度构建在列出条件下通过='+str(double['passed'])+'；不改变默认混合精度的未通过结果。'
                row['validation']['numerical_benchmark']['evidence'] += [proof(PREFIX+'md-time-step-double/result.json','双精度构建的单独三时间步检查。'),proof(PREFIX+'md-precision-comparison/result.json','同一导出器、原 EDR、初态/输入匹配与构建差别说明。')]
            row['todo']=['更多体系、约束/精度/截断与 dt² 收敛','独立长轨迹、误差、重复与具体研究项目审核']
            row['validation']['ui']=level('entry_verified','实际 MDP 向导、额外研究参数保留、别名/重复拒绝、多阶段写前检查。',[PREFIX+'mdp-desktop-final/result.json'])
            if row['id']=='MD':row['implementation']=list(dict.fromkeys(row['implementation']+['czy_workbench/mdp_parameters.py']))
            if row['id']=='MD-DIAGNOSTICS':
                row['validation']['ui']=level('entry_verified','三条真实轨迹的正则动能分布、明确条件、过期条件失效和变更来源导出拒绝。',[PREFIX+'md-kinetics-desktop/result.json'])
                row['limitations']+=' 正则动能均值和宽度为相关数据的描述量，不自动推断平衡或独立样本 p 值。'
            row['validation']['code']=level('source_discovered','当前源码摘要。',[p for p in row['implementation'] if (ROOT/p).is_file()])
        if row['id']=='PUBLIC-REFERENCES':
            row['limitations']='NIST 三气相分子的熵/Cp 及 S22 三二聚体 MP2/CP 两基组已有具名数值与模型误差；非全数据库或任意体系接受。'
            row['validation']['numerical_benchmark']=level('verified_in_listed_scope',row['limitations'],[PREFIX+'thermo-numerical-reviewed/result.json',PREFIX+'counterpoise-numerical/result.json'])
    for key,name,entry,modules,scope,run,limitations,todo in [
        ('RRHO','气相热化学与标准态','分子量化结果 → 气相热化学',['thermochemistry','molecular_thermo'],'B3LYP/aug-cc-pVDZ 气相 H2O/CO2/NH3；ASE 与同显式对称数 PySCF 独立公式、Cp 差分和压力律；NIST S/Cp 误差阈值分别 2/1.5 J mol-1 K-1。','thermo-numerical-reviewed/result.json','显式转动对称数/核素/电子简并；无约束气相极小值及完整正频率。软模/受阻转子/非谐/构象及溶液标准态另需处理，非生成量。',['低频/受阻转子','非谐和构象布居','更广体系与反应自由能']),
        ('COUNTERPOISE','分片电子相互作用、MP2 与 BSSE','分子量化结果 → 分片相互作用与 BSSE',['interactions','interaction_worker','molecular_interactions'],'S22 水/氨/甲烷二聚体，中性单重态分片；规范 RHF-MP2 两级 aug-cc-pV[D/T]Z，独立显式 ghost 构造；最高基组电子相互作用误差均 <2 kJ/mol。','counterpoise-numerical/result.json','固定几何电子相互作用；片段电荷/多重度必填。MP2 仅闭壳层相互作用流程，检查点仅 SCF 参考。水/氨 DZ 模型误差超标保留；两基组不证明 CBS 或药物结合自由能。',['更多态/多分片基准','模型与基组进一步收敛','构型松弛、热和溶剂循环'])]:
        implementations=['czy_workbench/'+module+'.py' for module in modules]
        matrix['features'].append(dict(id=key,name=name,entry=entry,implementation=implementations,dependencies=['PySCF 2.14.0','NumPy','ASE for independent benchmark'],inputs=['显式来源几何、核素/质量与电子态','用户核对的方法条件'],outputs=['原生结果、原始来源和 CSV','日志与源摘要'],limitations=limitations,todo=todo,validation=dict(code=level('source_discovered','当前实现摘要。',implementations),ui=level('entry_verified','实际计算/导出/重读/拖入/过期或篡改来源处理范围。',[PREFIX+'properties-desktop-reviewed/result.json']),dependencies=level('verified_for_listed_environment','沿用既有运行环境；本轮未安装或升级依赖。',[PREFIX+'dependency-delta.json']),real_execution=level('executed_in_listed_scope',scope,[PREFIX+run]),numerical_benchmark=level('verified_in_listed_scope',scope,[PREFIX+run]),scientific_applicability=dict(status='requires_project_specific_review',scope=limitations+' 独立研究项目审核未完成。',evidence=[]))))
    write(DOC/'FEATURE-MATRIX-0.12.0.dev5.json',matrix)
    gaps=read(DOC/'ESTER-GAPS-0.12.0.dev4.json');gaps.update(version='0.12.0.dev5',local_evidence_index=PREFIX+'validation-summary.json',previous_audit=dict(path='docs/workbench/ESTER-GAPS-0.12.0.dev4.json',sha256=sha(DOC/'ESTER-GAPS-0.12.0.dev4.json')))
    for row in gaps['rows']:
        row['dev4_status']=row['status']
        if row['id']=='Q07':row.update(status='部分',current_status='部分',current_scope='显式分片电荷/多重度的真 Counterpoise 与闭壳层 MP2，相互作用及原始点读回/拖入/完整导出；三个 S22 二聚体两基组实算。',remaining_gap='NMR 屏蔽/耦合、SCF 稳定性、多参考和更多分片态仍未实现或验收。')
        if row['id']=='R04':row.update(status='部分',current_status='部分',current_scope='已有 SCF/优化诊断；新增完整气相 RRHO ZPE/H/S/G/Cp、显式温压/对称数/质量与来源导出；三个公开体系验证。',remaining_gap='低频受阻转子、非谐、构象与溶液循环、更多格式和更广体系误差验证。')
    write(DOC/'ESTER-GAPS-0.12.0.dev5.json',gaps)
    scope=read(DOC/'RESEARCH-SCOPE-0.12.0.dev4.json');scope.update(version='0.12.0.dev5',updated_utc=now);scope['ester_comparison_points']['source']='docs/workbench/ESTER-GAPS-0.12.0.dev5.json'
    changes={1:'HF/PBE/B3LYP 与限定闭壳层 MP2 相互作用；三个 S22 具名模型基准',5:'完整气相 RRHO 与三个 NIST 分子熵/Cp 已核对；NMR/转子/非谐未完成',6:'密度/轨道/ESP、片段电子相互作用与 BSSE 已实算',7:'原有输入保留修复；三种初速度水重复与成对 NVE 检查',15:'NIST 气相性质和 S22 相互作用有预设误差门槛；独立科研审查未完成'}
    for index,text in changes.items():scope['stages'][index]['current_scope']=text
    write(DOC/'RESEARCH-SCOPE-0.12.0.dev5.json',scope)
    descriptions=[
        ('手工画布/撤销/稳定身份/内坐标/来源保护的真实桌面操作通过。','复杂配位/环/立体、多文档及更多交换格式和项目几何审查。',[PREFIX+'regressions/manual/result.json',PREFIX+'desktop-release/result.json']),
        ('具名 HF/PBE/B3LYP 模型与 MP2 三个公开二聚体；基组差异和未通过结果均保留。','SCF 稳定性、强关联、相对论/ECP、更多元素/态、方法误差。',[OLD+'public-numerical-first/result.json',PREFIX+'counterpoise-numerical/result.json']),
        ('IEF-PCM/C-PCM 能量/梯度差分及静态/光学参数；尚无溶剂化自由能公开精度验收。','非静电项、显式溶剂/采样、pKa/氧化还原与完整标准态循环。',[OLD+'numerical-first/result.json']),
        ('H3 CI-NEB 力收敛与双向 IRC 步长/连接端点检查。固定 NEB 端点非极小值。','通用 TS 优化、极小值端点、弯曲/分叉路径与动力学/活化自由能。',[OLD+'neb-h3-corrected/result.json',OLD+'irc-step-refinement.json']),
        ('闭壳层垂直 TDA/TDHF/TDDFT 的响应本征值及谱测度一致性。','公开跨分子激发能误差、态跟踪、激发态结构/Hessian、NTO、非绝热和发光。',[OLD+'numerical-first/result.json',PREFIX+'regressions/extended-quantum/result.json']),
        ('H2O/CO2/NH3 在 298.15 K、1 bar 的 S/Cp 通过预设误差；独立公式/压力律/热容差分；明确 sigma。','真实 IR/Raman 强度、非谐/受阻转子、构象布居、NMR 屏蔽/耦合。',[PREFIX+'thermo-numerical-reviewed/result.json',OLD+'public-numerical-first/result.json']),
        ('实际密度/ESP/MO 网格积分与 signed surface；三公开二聚体显式分片 CP，TZ 模型误差通过。','RDG/IGM/ALIE/Hirshfeld/Bader、更广波函数格式和跨体系表面/密度收敛。',[OLD+'numerical-first/result.json',PREFIX+'counterpoise-numerical/result.json']),
        ('刚性 TIP3P 三初速度 500 ps 生产、动能分布/密度分块重复，成对 100 ps NVE；保留真实 processed MDP。' if md else '三初速度 TIP3P 与 NVE 对照仍在运行；不预判结果。','蛋白/膜/糖/核酸/药物参数身份、多长轨迹独立重复与采样收敛。',[PREFIX+'mdp-desktop-final/result.json']+([PREFIX+'md-ensembles/result.json'] if md else [])),
        ('保留原有 PLUMED 轨迹 CV 与 FES 入口及历史证据；本轮没有新增独立 FES 科研基准。','重加权正确性、自由能/误差/多重复收敛、CV 与动力学适用性。',[]),
        ('公开 181L/BNZ 已知位点三 seed 重对接，受体参考系对称 RMSD；未当作亲和力。','多受体/配体/盲位点/柔性、质子化水辅因子、排序及实验终点。',[OLD+'docking-first/result.json']),
        ('双水 QM/MM 两差分步长的 MM 刚体位移力/能量一致性。','共价边界/连接原子、区域大小/电荷自旋与参数收敛、生物反应独立机理审核。',[OLD+'qmmm-first/result.json']),
        ('公开 COD Si 晶胞导入，超胞/缺陷/表面/身份/质量与导出语义。','磁性/无序/周期连接、带电缺陷有限尺寸校正、界面吸附。',[OLD+'public-numerical-first/result.json',PREFIX+'regressions/materials/result.json']),
        ('限定 He/C/Si GTH DFT，折叠/平移与 He FFT 加密；粗网格未通过结果保留。','跨材料 k/基组/赝势/尺寸/性质收敛，自旋/金属/SOC、实验能带适用性。',[OLD+'material-numerical-first/result.json',OLD+'material-grid-refinement-summary.json']),
        ('Cu EMT 能量/力/应力独立差分及体积最小点。','一般变胞、弹性张量、声子/热输运、相图/势迁移性与材料实验验证。',[OLD+'material-numerical-first/result.json']),
        ('本机 Linux 原生桌面/导入/取消/来源/作业所有权；额外 MDP 参数及相机异步更新已修复。','Windows/WSL/SSH/Slurm 安装迁移、长期恢复、大体系性能与跨平台交付。',[PREFIX+'desktop-release/result.json',PREFIX+'properties-desktop-reviewed/result.json',PREFIX+'mdp-desktop-final/result.json']),
        ('具名公共事实参考/原始结构/许可/版本/误差，数值正确性与模型精度分开；工程测试不充当研究验收。','更多独立数据、跨体系统计、领域专家独立审核、可核对的真实实验。',[PREFIX+'thermo-numerical-reviewed/result.json',PREFIX+'counterpoise-numerical/result.json',OLD+'public-references-second/catalog.json'])]
    domains=[]
    for stage,(verified,remaining,paths) in zip(scope['stages'],descriptions):
        domains.append(dict(name=stage['name'],status='partial_scope_verified' if paths else 'no_new_independent_scientific_benchmark',whole_domain_accepted=False,verified_scope=verified,remaining=remaining,evidence=[proof(path,'限于文件内列出的模型、条件和判据；历史结果未声称重新执行。' if path.startswith(OLD) else '本轮具名证据。') for path in paths],required_exits=stage['required_exits'],independent_scientific_review=False))
    if strict:
        domains[7]['verified_scope']+=' 更严格三时间步检查通过='+str(strict['passed'])+'，原始 SD 相邻比='+str(strict.get('successive_sd_ratios'))+'。'
        domains[7]['evidence'].append(proof(PREFIX+'md-time-step-strict/result.json','严格控制条件下的三时间步判据独立记录；不掩盖失败。'))
        domains[7]['remaining']+=' 默认宽松控制不能单凭漂移降低宣称 dt² 收敛；精度/截断需单独研究。'
    if double:
        domains[7]['verified_scope']+=' 现有双精度构建在同显式三时间步条件下通过='+str(double['passed'])+'；不覆盖默认混合精度版本。'
        domains[7]['evidence'] += [proof(PREFIX+'md-time-step-double/result.json','现有双精度 CPU 普通 MD，未调用量化部分。'),proof(PREFIX+'md-precision-comparison/result.json','同一双精度导出器重读两组原 EDR；输入/初态匹配，构建和精度效果不归因为唯一因素。'),proof(PREFIX+'md-kinetics-desktop/result.json','真实三轨迹在当前原生 MD 分析窗口的分布/条件与来源检查。')]
    acceptance=dict(version='0.12.0.dev5',created_utc=now,all_domains_accepted=False,method_and_system_bounds_required=True,domains=domains,thermochemical_public_models=thermo['models'],counterpoise_public_models=cp['models'],md_current_run=md and dict(passed=md['passed'],scope=md['scope'],replicas=md['replicas'],nve_pair=md.get('nve_pair')),md_strict_time_step= strict and dict(passed=strict['passed'],protocol=strict['protocol'],checks=strict['checks'],rows=strict['rows']),cleanup=dict(status='deferred_by_explicit_user_request',decision='暂不删除，继续科研验证',live_files_deleted=False,review='exports/research_acceptance_20261104/cleanup-reviewed/REVIEW.txt'),original_workstreams=scope['original_workstreams'],ester_comparison_points=65)
    write(DOC/'DOMAIN-ACCEPTANCE-0.12.0.dev5.json',acceptance)
    if double:
        acceptance['md_double_precision_comparison']=dict(passed=double['passed'],rows=double['rows'],checks=double['checks'],scope='现有 CPU 双精度引擎的列出条件；默认混合精度严格检查仍未通过。两种构建还存在编译器/FFT/MPI 差别，不能把差异唯一归因于精度。');write(DOC/'DOMAIN-ACCEPTANCE-0.12.0.dev5.json',acceptance)
    lines=['CZY MolCpmpass 0.12.0.dev5 — 逐领域科研验收','全领域验收：未完成。以下记录当前可复核范围；未实现的方法和独立科学审查不能由工程测试替代。','清理：用户明确暂不删除；本轮未删除或移动软件目录内的清理目标、旧证据及研究原数据。','']
    for i,row in enumerate(domains,1):lines += [f'{i}. {row["name"]}', '已核对：'+row['verified_scope'],'未完成：'+row['remaining'],'证据：'+'；'.join(p['path'] for p in row['evidence']),'']
    lines+=['三公开二聚体 MP2/CP 模型误差（kJ/mol；两级均保留）：']+[f'{m["system"]} / {m["basis"]}: {m["error_kj_per_mol"]:+.6f}; <=2 kJ/mol: {m["within_declared_2kj_tolerance"]}' for m in cp['models']]
    lines+=['','气相热化学 NIST 对照，298.15 K、1 bar：']+[f'{m["system"]}: ΔS={m["entropy_error"]:+.6f}, ΔCp={m["cp_error"]:+.6f} J/(mol K); pass={m["passed_declared_model_tolerances"]}' for m in thermo['models']]
    (OUT/'DOMAIN-ACCEPTANCE.txt').write_text('\n'.join(lines)+'\n');print(json.dumps(dict(features=len(matrix['features']),domains=len(domains),all_domains_accepted=False,md_finished=md is not None)))
if __name__=='__main__':main()
