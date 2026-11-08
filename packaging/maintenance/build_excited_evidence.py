"""Versioned response/NTO evidence; model error and all-domain acceptance remain separate."""
import datetime,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_excited_20261105';DOC=ROOT/'docs/workbench';P='exports/research_excited_20261105/';V='0.12.0.dev8';OLD='0.12.0.dev7'
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text())
def write(path,value):Path(path).write_text(json.dumps(value,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
def proof(path,scope='Named bounded evidence. Historical evidence is not represented as rerun.'):return dict(path=path,sha256=sha(ROOT/path),scope=scope)
def level(status,scope,paths):return dict(status=status,scope=scope,evidence=[proof(p,scope) for p in paths])
def main():
    now=datetime.datetime.now(datetime.timezone.utc).isoformat();assert read(OUT/'packages-before.json')==read(OUT/'packages-after.json');write(OUT/'dependency-delta.json',dict(changes=[],before=proof(P+'packages-before.json'),after=proof(P+'packages-after.json'),scope='No installation/upgrade; existing Qt and scientific runtimes.'))
    regression=read(OUT/'regressions/result.json');assert regression['passed'];tda=read(OUT/'quest-tda-reviewed/result.json');td=read(OUT/'quest-td-reviewed/result.json');assert tda['numerical_passed'] and td['numerical_passed'];assert read(OUT/'nto-response-final/result.json')['numerical_passed'];assert read(OUT/'range-separated/result.json')['numerical_passed'];models=tda['models']+td['models']
    response_scope='真实气相单重TDA/完整TD直接响应（<=1200占据–虚变量）、本征残差与X/Y归一化；保留PCM/三重激发/较大空间的迭代路线。3个公开QUEST精确基态几何、6种方法×TDA/TD，最低单重激发对同基组TBE的误差分别报告。'
    response_limits='公开模型比较只有水/氨/甲醛三个体系的最低垂直单重态，不是实验吸收、全态对应/态跟踪或跨体系泛化。更多参考、激发态结构/Hessian、完整TD/溶剂NTO、非绝热/发光和光化学仍未完成。旧迭代不收敛和模型误差失败保留。'
    nto_scope='真实气相TDA：归一化X的配对SVD，全部权重/累计权重、AO度量/CO/CV/X与选定配对系数；水/氨HF和甲醛PBE0的两对NTO，独立本征分解及PySCF API、实际CUBE归一化、双网格；原生15项查看/导出/拖入/源篡改拒绝。'
    nto_limits='仅闭壳层实数气相TDA、<=150AO、一个已请求激发态、1–3非零配对。不忽略完整TD的Y，不解释为激发态密度/轨道占据/电子转移量或NTO轨道能。简并配对方向和整体相位不唯一。导出电子JSON、分析与CUBE，不声称完整SCF检查点重启。'
    matrix=read(DOC/('FEATURE-MATRIX-'+OLD+'.json'));matrix.update(version=V,version_observed_before_work=OLD,source_baseline='backups/20261105_research_excited/manifest.json',updated_utc=now,created_utc=now,previous_matrix=proof('docs/workbench/FEATURE-MATRIX-'+OLD+'.json'))
    for row in matrix['features']:
        for item in row['validation']['code']['evidence']:
            if (ROOT/item['path']).is_file():item['sha256']=sha(ROOT/item['path'])
        if row['id']=='OPEN-QUANTUM':
            row['limitations']+=' 新增CAM-B3LYP/WB97X仅开放气相闭壳层单点和垂直响应，不开放优化/Hessian/PCM或衍生路径；WB97X不是WB97X-D。'
            row['validation']['numerical_benchmark']['evidence'] += [proof(P+n) for n in ['range-separated/result.json','quest-tda-reviewed/result.json','quest-td-reviewed/result.json']]
        if row['id']=='RESPONSE':
            for name in ['czy_workbench/electronic_response.py','czy_workbench/electronic_results.py']:
                if name not in row['implementation']:row['implementation'].append(name)
            row['validation']['code']=level('source_discovered','Current implementation hashes.',row['implementation']);row['limitations']=response_limits
            row['validation']['ui']=level('entry_verified',response_scope,[P+'regressions/nto/result.json',P+'regressions/extended-quantum/result.json'])
            row['validation']['real_execution']=level('executed_in_listed_scope',response_scope,[P+'nto-response-final/result.json',P+'quest-tda-reviewed/result.json',P+'quest-td-reviewed/result.json'])
            row['validation']['numerical_benchmark']=level('verified_in_listed_scope','Independent full non-Hermitian X/Y block matrix and iterative solver comparisons; QUEST model failures retained separately.',[P+'nto-response-final/result.json',P+'quest-tda-reviewed/result.json',P+'quest-td-reviewed/result.json'])
        if row['id']=='FIELDS':row['validation']['ui']['evidence'].append(proof(P+'regressions/nto/result.json','Actual source-bound signed NTO hole and particle CUBE display.'))
    modules=['electronic_nto','nto_sources','molecular_nto'];paths=['czy_workbench/'+n+'.py' for n in modules];matrix['features'].append(dict(id='NTO',name='自然跃迁轨道配对与来源导出',entry='量化 → 电子结构选项 → 激发态/NTO；结果 → 自然跃迁轨道或吸收谱 → 查看NTO',implementation=paths,dependencies=['Existing PySCF/NumPy/Qt/NGL'],inputs=['气相闭壳层TDA、显式态编号/非零配对数、AO来源及体网格'],outputs=['全部权重/累计权重、配对系数与X/CO/CV/S、signed CUBE、源电子JSON/CSV和精确体数据'],limitations=nto_limits,todo=['完整TD/溶剂/开壳层的科学定义与独立核验','跨态对应、激发态密度/结构、更多公开体系及独立研究审核'],validation=dict(code=level('source_discovered','Current implementation hashes.',paths),ui=level('entry_verified',nto_scope,[P+'regressions/nto/result.json']),dependencies=level('verified_for_listed_environment','No dependency change.',[P+'dependency-delta.json']),real_execution=level('executed_in_listed_scope',nto_scope,[P+'nto-response-final/result.json',P+'regressions/nto/result.json']),numerical_benchmark=level('verified_in_listed_scope',nto_scope,[P+'nto-response-final/result.json']),scientific_applicability=level('requires_project_specific_review',nto_limits,[]))))
    assert len(matrix['features'])==56;write(DOC/('FEATURE-MATRIX-'+V+'.json'),matrix)
    domains=read(DOC/('DOMAIN-ACCEPTANCE-'+OLD+'.json'));domains.update(version=V,created_utc=now,all_domains_accepted=False,previous_acceptance=proof('docs/workbench/DOMAIN-ACCEPTANCE-'+OLD+'.json'));updates={1:(domains['domains'][1]['verified_scope']+' 新增长程分离CAM-B3LYP/WB97X的真实LibXC/RSH参数、非零梯度双步长差分和三体系最低激发误差。',domains['domains'][1]['remaining']+' 新长程方法未开放优化/Hessian/PCM；三体系探索性误差不当作方法普适精度。',['range-separated/result.json','quest-tda-reviewed/result.json','quest-td-reviewed/result.json']),4:(response_scope+' '+nto_scope,response_limits,['quest-tda-reviewed/result.json','quest-td-reviewed/result.json','nto-response-final/result.json','regressions/nto/result.json']),6:(domains['domains'][6]['verified_scope']+' 新增TDA自然跃迁轨道与真实空穴/粒子signed CUBE、AO度量/配对验证、完整电子结果及全部CUBE源导出。',domains['domains'][6]['remaining']+' NTO不是激发态密度或电子转移量；完整TD/PCM NTO与更广分区分析仍未完成。',['nto-response-final/result.json','regressions/nto/result.json']),15:(domains['domains'][15]['verified_scope']+' 新增QUEST#1水/氨/甲醛CC3几何与TBE、Git blob/SHA256/ODbL许可、6方法×TDA/TD最低垂直态误差，维持预设0.3eV逐体系/0.2eV MAE门槛。',domains['domains'][15]['remaining'],['public-quest/receipt.json','quest-tda-reviewed/result.json','quest-td-reviewed/result.json'])}
    for i,(verified,remaining,evidence) in updates.items():
        row=domains['domains'][i];row.update(verified_scope=verified,remaining=remaining,whole_domain_accepted=False,status='partial_scope_verified');row['evidence'] += [proof(P+n) for n in evidence]
    domains['vertical_excitation_model_comparison']=models;domains['vertical_excitation_protocol']=dict(absolute_error_limit_ev=.3,mae_limit_ev=.2,systems=['water','ammonia','formaldehyde'],reference='QUEST#1 TBE/aug-cc-pVTZ at exact CC3 ground-state geometries',experimental=False,exploratory_no_held_out_test=True);domains['current_scientific_review_scope']='Local numerical/model validation only, not independent human review or experiment.';assert all(not r['whole_domain_accepted'] for r in domains['domains']);write(DOC/('DOMAIN-ACCEPTANCE-'+V+'.json'),domains)
    gaps=read(DOC/('ESTER-GAPS-'+OLD+'.json'));gaps.update(version=V,previous_audit=proof('docs/workbench/ESTER-GAPS-'+OLD+'.json'),local_evidence_index=P+'validation-summary.json')
    for row in gaps['rows']:
        row['dev7_status']=row['status']
        if row['id']=='Q02':row['current_scope']+=' 新增长程分离CAM-B3LYP/WB97X的气相闭壳层SP/垂直响应，记录实际LibXC和短/长程HF交换。'
        if row['id']=='Q06':row.update(current_scope=response_scope+' '+nto_scope,remaining_gap=response_limits)
    write(DOC/('ESTER-GAPS-'+V+'.json'),gaps)
    scope=read(DOC/('RESEARCH-SCOPE-'+OLD+'.json'));scope.update(version=V,updated_utc=now);scope['ester_comparison_points']['source']='docs/workbench/ESTER-GAPS-'+V+'.json'
    for i,(verified,remaining,_) in updates.items():scope['stages'][i].update(current_scope=verified,current_remaining=remaining)
    write(DOC/('RESEARCH-SCOPE-'+V+'.json'),scope)
    lines=['CZY MolCpmpass '+V+' — 逐领域科研验收','全领域科研验收未完成；56项六层功能、16领域、65点Ester对比和原有30工作流保留。','清理仍按用户决定暂停，原数据/旧版/失败证据/缓存保留。','']
    for i,row in enumerate(domains['domains'],1):lines += [str(i)+'. '+row['name'],'已核对：'+row['verified_scope'],'未完成：'+row['remaining'],'独立科研审核：未完成。','']
    lines += ['QUEST最低单重垂直激发：不是实验吸收或泛化测试。']+[json.dumps(r,ensure_ascii=False) for r in models];(OUT/'DOMAIN-ACCEPTANCE.txt').write_text('\n'.join(lines)+'\n')
    guide='''CZY MolCpmpass 0.12.0.dev8 — 激发态与NTO补充
全领域科研验收、独立科学审核及实验验证未完成。本版增加有明确范围的响应求解、自然跃迁轨道和长程分离方法；旧工作流说明附后。

响应：量化任务选垂直激发，在电子结构选项→激发态选择TDA/TD、自旋、最低根数、求解器、残差阈值及迭代上限。自动模式对气相单重激发、最多1200个占据–虚变量使用直接响应矩阵；TDA为实对称本征问题，完整TD作Hermitian Casida变换并保留X/Y，要求A−B正定及正激发根，检查本征残差与自旋适配归一化。PCM/三重激发/更大空间采用迭代；显式迭代失败就保留状态/日志，不冒充收敛。默认容差1e-8 Eh、迭代100次。SCF能量/参考稳定性、响应数值收敛、模型误差和实验验证各自判断。
NTO：同页勾选，仅气相真实TDA、闭壳层参考及150AO内；明确激发态编号和1–3个非零配对。三维网格沿用体数据页。完整TD、PCM和其他任务会拒绝显式NTO请求，不静默丢掉Y。主界面切到其他任务时保留激发态草稿，但该任务的实际请求不带激发态选项。
结果→自然跃迁轨道，或吸收谱→查看自然跃迁轨道。表格显示全部权重、累计权重及哪些配对有三维网格；选中可看空穴/粒子signed CUBE。当前分子和其他结果的变化不重命名旧NTO来源。相位整体变号无物理意义，简并子空间内单个轨道不唯一。权重来自归一化TDA X的奇异值平方，和为1；不是轨道占据数、电子转移量、激发态密度或NTO轨道能。
导出NTO、电子结果与CUBE到新目录：原电子JSON精确字节、全部原始CUBE、NTO分析/权重CSV及源摘要。包含X/CO/CV/AO重叠矩阵和选定配对，可独立核对分解。拖入electronic-source.json可重读。已有源副本可在原文件变化后保留结果；副本/体数据变化或缺失时拒绝来源导出。此导出不声称包含完整SCF日志或可重启检查点；完整任务目录仍应随项目保存。导出过程中不能关闭该对话框。
长程分离：CAM-B3LYP、WB97X可填入PySCF方法名，仅开放气相闭壳层SP和垂直响应；保留实际LibXC组成、omega和短/长程HF交换比例。WB97X不是WB97X-D；没有擅加色散。两方法有非零解析梯度与双位移步长差分核对，但未开放优化/Hessian/PCM或派生反应路径。
公开基准：QUEST#1水、氨、甲醛精确CC3/aug-cc-pVTZ基态几何与同基组TBE，6方法×TDA/TD最低单重垂直激发；逐体系|误差|<=0.3eV且三体系MAE<=0.2eV。固定已发表泛函，无参数调优；三体系为探索性比较，不是独立测试集、实验吸收或跨领域精度证书。失败模型及初轮未收敛全部保留；具体数值见本轮DOMAIN-ACCEPTANCE和RESEARCH-VALIDATION。甲醛HF/6-31g参考态外部不稳定的拒绝亦保留，不用其他方法结果覆盖它。
数值核验：完整X/Y响应与独立非Hermitian块矩阵/迭代算法比较；TDA NTO与独立密度矩阵本征分解及公共PySCF API比较，AO度量归一化和实际有限CUBE双网格检查。有限网格近单位不是严格积分证明。没有激发态结构/Hessian、态跟踪、非绝热/发光动力学验收。
没有调用Gaussian或安装/升级依赖。用户暂不删除；旧版、原数据、清理清单目标和失败证据保留。Linux/CPU有界验证不等于Windows/GPU/远程交付。
'''
    guide+='\n保留的原有工作流说明（dev7范围，新增范围以上文为准）：\n'+'\n'.join((DOC/('RESEARCH-WORKFLOWS-'+OLD+'.txt')).read_text().splitlines()[2:])+'\n';(DOC/('RESEARCH-WORKFLOWS-'+V+'.txt')).write_text(guide)
    english='''CZY MolCpmpass 0.12.0.dev8 — Response and natural transition orbitals
Whole-domain, independent research and experimental acceptance remain incomplete.
Electronic-structure options -> Excited states: TDA/TD, spin, roots, eigensolver, residual tolerance and iteration limit. Auto uses direct real gas-phase singlet response up to1200 occupied–virtual variables. Full TD retains X/Y via a Hermitian Casida transform; positive A-B/roots, eigen-residual and spin-adapted metric checks are required. PCM, triplet and larger spaces use iterative response; failed convergence is retained. Default1e-8Eh/100cycles. SCF/reference stability, response convergence, model error and experiments remain separate gates.
NTO: explicit gas-phase real restricted TDA state, <=150AO,1–3 nonzero pairs. Volume grid follows Fields. Full TD/PCM/other tasks reject explicit unsupported requests; the UI preserves inactive excitation drafts when switching tasks. Results -> Natural Transition Orbitals or Spectrum -> Inspect NTO. All weights/cumulative weights are displayed; generated pairs have signed hole/particle CUBE surfaces. Normalized-X singular-value weights sum to one, not electron populations, transferred charge, excited-state density or NTO orbital energies. Global phase and degenerate orbital directions are not unique.
Export exact electronic JSON, all CUBEs, normalized X/CO/CV/AO metric, selected coefficients, analysis and CSV to a fresh directory. Drop electronic-source.json for portable readback. Changed/missing sealed sources refuse export. This export is not a full SCF checkpoint restart/log archive; retain the complete job directory with the project.
CAM-B3LYP/WB97X: gas-phase closed-shell SP and vertical response only, actual LibXC/range-separated exchange fractions recorded. WB97X is not WB97X-D. Nonzero gradients were checked at two FD steps; optimization/Hessian/PCM/derived paths remain unavailable for these added methods.
QUEST#1 exact CC3/aug-cc-pVTZ ground geometries and same-basis TBE for water/ammonia/formaldehyde,6 methods x TDA/TD, lowest singlets. Fixed gates:0.3eV per system and0.2eV MAE. Published untuned functionals; exploratory three-system comparison, not a held-out or experimental/general accuracy certificate. Failed models, initial iterative failures and rejected formaldehyde RHF/6-31g stability remain preserved.
Independent full X/Y block-matrix/iterative response comparisons; NTO vs density-matrix eigendecomposition and PySCF API, AO metric and actual finite-grid checks. No excited-state optimization/Hessian, state tracking, nonadiabatic or emission kinetics acceptance.
No Gaussian/dependency changes. Cleanup remains explicitly deferred; originals, old versions/caches and failures retained. Local Linux/CPU verification only.
''';english+='\nRetained earlier workflows (dev7 scope; additions above take precedence):\n'+'\n'.join((DOC/('RESEARCH-WORKFLOWS-'+OLD+'.en.txt')).read_text().splitlines()[2:])+'\n';(DOC/('RESEARCH-WORKFLOWS-'+V+'.en.txt')).write_text(english)
    print(json.dumps(dict(version=V,features=56,domains=16,all_domains_accepted=False,models=models)))
if __name__=='__main__':main()
