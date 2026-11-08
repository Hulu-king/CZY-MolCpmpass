"""Versioned bounded post-HF/QM-MM evidence, retaining basis and model failures."""
import datetime,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_correlated_20261104';DOC=ROOT/'docs/workbench';P='exports/research_correlated_20261104/';V='0.12.0.dev7';PREVIOUS='0.12.0.dev6'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def write(p,v):Path(p).write_text(json.dumps(v,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
def proof(path,scope='Named bounded evidence; historical sources are not represented as rerun.'):
    return dict(path=path,sha256=sha(ROOT/path),scope=scope)
def level(status,scope,paths):return dict(status=status,scope=scope,evidence=[proof(path,scope) for path in paths])
def main():
    now=datetime.datetime.now(datetime.timezone.utc).isoformat();before=read(OUT/'packages-before.json');after=read(OUT/'packages-after.json');assert before==after
    write(OUT/'dependency-delta.json',dict(changes=[],before_sha256=sha(OUT/'packages-before.json'),after_sha256=sha(OUT/'packages-after.json'),scope='Existing chemistry runtime; no package install/upgrade. Qt environment also unchanged.'))
    checks=read(OUT/'regressions/current-reviewed-result.json');assert checks['passed'];large=read(OUT/'correlated-augmented-qz-reviewed/result.json');assert large['numerical_passed'];models=large['native_model_comparison']
    basis_note='NH3 aug-DZ→aug-TZ、cc-TZ→cc-QZ 的 1 kJ/mol 基组门槛失败并保留。aug-TZ→aug-QZ 的逐方法结果单独记录，不作为 CBS/实验/自由能或高阶优化认证。'
    correlated_scope='气相闭壳层稳定 RHF 的规范 MP2/CCSD/CCSD(T) 固定几何电子能，显式冻结占据轨道；独立两电子精确矩阵、MP2 显式求和、失败参考态/未收敛拒绝，双来源能差重读与完整导出。'
    limits='H–Ar、最多30原子/30电子/150基函数；没有相关梯度/优化/密度/热化学/溶剂、开壳层/多参考/ECP/相对论。单参考诊断不是普适精度证书。218AO aug-QZ仅独立基准，不在原生入口范围。'+basis_note
    native='correlated-final/result.json';numerical=['correlated-numerical/result.json','correlated-refusals/result.json','correlated-basis-refinement-reviewed/result.json','correlated-augmented-qz-reviewed/result.json']
    matrix=read(DOC/('FEATURE-MATRIX-'+PREVIOUS+'.json'));matrix.update(version=V,version_observed_before_work=PREVIOUS,source_baseline='backups/20261104_research_correlated/manifest.json',created_utc=now,updated_utc=now,previous_matrix=proof('docs/workbench/FEATURE-MATRIX-'+PREVIOUS+'.json'))
    for row in matrix['features']:
        for item in row['validation']['code']['evidence']:
            if (ROOT/item['path']).is_file():item['sha256']=sha(ROOT/item['path'])
        if row['id']=='COUNTERPOISE':
            row['limitations']+=' 本轮修复 LibXC NumPy 整数导致的结果写入失败；He2 五方法仅验证计算/保存接口，不能作为色散模型接受。'
            row['validation']['real_execution']['evidence'].append(proof(P+'fragment-dft-records/result.json'))
            row['validation']['ui']['evidence'].append(proof(P+'regressions/scientific-properties/result.json'))
        if row['id']=='QMMM':
            scope='真实 GROMACS–CP2K double/CPU：合成乙烷共价边界精确连接映射，QM/MM边界及远端4方向、2位移步长能量-力差分13检查；固定体积原生执行与压力/FEP拒绝6检查。'
            row['limitations']='合成8原子测试仅核验链接力再分配和静电/经典合力的一致性；非可迁移乙烷力场或生物模型。当前接口缺少QM/MM virial，拒绝压力耦合；忽略B拓扑，拒绝双拓扑/FEP。QM区/边界/参数/电荷自旋/采样收敛和真实机理仍须独立验证。'
            row['validation']['numerical_benchmark']=level('verified_in_listed_scope',scope,[P+'qmmm-boundary/result.json'])
            row['validation']['real_execution']=level('executed_in_listed_scope',scope,[P+'qmmm-boundary/result.json',P+'qmmm-conditions-desktop/result.json'])
            row['validation']['ui']=level('entry_verified',scope,[P+'qmmm-conditions-desktop/result.json'])
    paths=['czy_workbench/'+n+'.py' for n in ['correlated','correlated_worker','molecular_correlated']]
    matrix['features'].append(dict(id='CORRELATED',name='关联单点与来源一致的电子能差',entry='分子画布 → 量化 → 关联单点与电子能差；拖入完整结果/能差JSON',implementation=paths,dependencies=['Existing PySCF 2.14.0 / NumPy / SciPy / h5py / Qt'],inputs=['当前明确几何、身份/核素、电荷/多重度、方法/基组、冻结占据轨道与收敛设置；或两个完整同条件结果'],outputs=['RHF/相关/(T)/总电子能、稳定性、迭代/诊断、原始日志/检查点/振幅、能差与完整双来源CSV/JSON'],limitations=limits,todo=['更广方法/体系的误差和单参考适用性','相关导数/优化/密度与独立研究审核'],validation=dict(code=level('source_discovered','Current implementation hashes.',paths),ui=level('entry_verified',correlated_scope,[P+native,P+'correlated-implicit-h-reviewed/result.json']),dependencies=level('verified_for_listed_environment','Existing chemistry and Qt environments; no dependency changes.',[P+'dependency-delta.json']),real_execution=level('executed_in_listed_scope',correlated_scope,[P+native]+[P+n for n in numerical]),numerical_benchmark=level('verified_in_listed_scope','Independent exact two-electron Hamiltonian and MP2 sums passed; model and basis gates reported separately, including failures.',[P+n for n in numerical]),scientific_applicability=level('requires_project_specific_review',limits,[]))))
    assert len(matrix['features'])==55;write(DOC/('FEATURE-MATRIX-'+V+'.json'),matrix)
    domains=read(DOC/('DOMAIN-ACCEPTANCE-'+PREVIOUS+'.json'));domains.update(version=V,created_utc=now,previous_acceptance=proof('docs/workbench/DOMAIN-ACCEPTANCE-'+PREVIOUS+'.json'),all_domains_accepted=False)
    updates={1:(correlated_scope+' '+basis_note,limits,numerical+[native,'correlated-implicit-h-reviewed/result.json']),3:('保留dev6的局部鞍点/IRC；新增同几何MP2/CCSD/CCSD(T)三方法、多基组能差与独立aug-QZ参考，逐项报告模型和基组门槛。','高阶相关重新优化/Hessian/IRC、其他机理/分叉、活化自由能/真实动力学与实验；低阶DFT原模型失败未被改写。',numerical+[native]),10:('新增真实共价C–C边界link映射，QM边界、MM边界两方向及远端MM共4方向/双步长导数核对；原生固定体积仍运行，压力/FEP设置提交前拒绝。','更广共价体系/边界方案、QM区域/嵌入/电荷自旋/参数与采样收敛、生物机理独立验证；合成8原子力检查不认证真实乙烷力场。',['qmmm-boundary/result.json','qmmm-conditions-desktop/result.json'])}
    for index,(verified,remaining,evidence) in updates.items():
        row=domains['domains'][index];row.update(verified_scope=verified,remaining=remaining,status='partial_scope_verified',whole_domain_accepted=False);row['evidence'] += [proof(P+n) for n in evidence]
    domains['correlated_same_geometry_model_comparison']=models;domains['augmented_qz_refinement']=large['basis_refinement'];domains['retained_failed_basis_refinement']=[proof(P+n) for n in ['correlated-numerical/result.json','correlated-basis-refinement/result.json','correlated-basis-refinement-reviewed/result.json']];domains['current_scientific_review_scope']='Local numerical/model checks, not independent human research or experimental acceptance.'
    assert len(domains['domains'])==16 and all(not r['whole_domain_accepted'] for r in domains['domains']);write(DOC/('DOMAIN-ACCEPTANCE-'+V+'.json'),domains)
    gaps=read(DOC/('ESTER-GAPS-'+PREVIOUS+'.json'));gaps.update(version=V,local_evidence_index=P+'validation-summary.json',previous_audit=proof('docs/workbench/ESTER-GAPS-'+PREVIOUS+'.json'))
    for row in gaps['rows']:
        row['dev6_status']=row['status']
        if row['id']=='Q01':row['current_scope']+='；独立原生MP2/CCSD/CCSD(T)固定几何关联能量与来源一致的电子能差，不借用HF性质标签。'
        if row['id']=='Q02':row['current_scope']+=' 新增气相闭壳层规范关联能量、显式冻结核/能量和振幅阈值；NH3基组和模型门槛分别记录。'
        if row['id']=='Q04':row['current_scope']+=' 同几何关联单点补充势垒误差研究；不宣称相关TS优化或IRC。'
        if row['id']=='Q07':row['current_scope']+=' 修复片段DFT结果写入，五方法真实CP点/日志保存通过；保留参考态稳定性拒绝。'
    assert len(gaps['rows'])==65;write(DOC/('ESTER-GAPS-'+V+'.json'),gaps)
    scope=read(DOC/('RESEARCH-SCOPE-'+PREVIOUS+'.json'));scope.update(version=V,updated_utc=now);scope['ester_comparison_points']['source']='docs/workbench/ESTER-GAPS-'+V+'.json'
    for index,(verified,remaining,_) in updates.items():scope['stages'][index].update(current_scope=verified,current_remaining=remaining)
    write(DOC/('RESEARCH-SCOPE-'+V+'.json'),scope)
    lines=['CZY MolCpmpass '+V+' — 逐领域科研验收','全领域科研验收未完成；16领域均有未完门槛；55项功能保留六层证据、65点Ester源码差距和原有30工作流。','用户明确暂不删除；原数据、旧版本/证据、缓存清单目标全部保留。','']
    for i,row in enumerate(domains['domains'],1):lines += [str(i)+'. '+row['name'],'已核对：'+row['verified_scope'],'未完成：'+row['remaining'],'独立科研审核：未完成。','']
    lines+=['同几何关联模型比较：'+json.dumps(models,ensure_ascii=False),'aug-TZ→aug-QZ逐方法基组门槛：'+json.dumps(large['basis_refinement'],ensure_ascii=False),'先前DZ→TZ/ccTZ→ccQZ失败和DFT误差原记录全部保留。']
    (OUT/'DOMAIN-ACCEPTANCE.txt').write_text('\n'.join(lines)+'\n')
    guide='''CZY MolCpmpass 0.12.0.dev7 开发快照 — 关联计算与QM/MM补充
本机Linux/CPU有界验证；全领域功能、独立研究审核和实验验收仍未完成。原有功能用法继续见RESEARCH-WORKFLOWS-0.12.0.dev6.txt；本补充和同版DOMAIN-ACCEPTANCE给出新增范围。

分子画布 → 量化 → 关联单点与电子能差。手工绘制后须先生成三维并补齐显式氢，未补齐会在提交前拒绝。当前分子的几何、核素与稳定身份进入新请求；手工核对电荷/单重态、方法、全电子基组、冻结最低占据轨道数和收敛设置后运行。先严格RHF收敛并做内部/外部稳定性，再算规范MP2、CCSD或CCSD(T)。CCSD能量和振幅必须收敛；不通过就保留日志/诊断并停止，不做(T)。MP2直接求和没有伪造CC迭代收敛标志。
限H–Ar、1–30原子、最多30电子和150AO；至少保留一对相关电子及虚轨道。默认全部电子参与相关，冻结核须明确填写最低占据轨道数。RHF检查点不含相关密度；振幅NPZ不是已验收的重启格式。T1定义和实际软件/实现摘要保留，但不以某一阈值自动认证方法精度。
结果显示实际方法、RHF/相关/(T)/总电子能和来源。新设置不能重命名已有结果；计算期间编辑分子不会被迟到结果覆盖。停止不自动采用能量或几何。小屏设置可滚动，结果并排显示。结果没有相关梯度、优化、密度、溶剂、ZPE/热/自由能，不可据此报告这些性质。
电子能差页选择两个完整结果，要求方法/基组/电子态/核素组成/冻结核和收敛设置一致；数值为第二个减第一个。原子映射、反应身份、驻点性质须分别核对。改选来源后旧能差失效。导出至全新目录，含两个精确结果及全部原始产物、JSON/CSV；拖入能差JSON可在目录移动后按相对来源重算重读。来源篡改拒绝；原始产物缺失时可看原结果数字，不能导出完整来源。

数值核对：两电子显式哈密顿量精确对角化与独立MP2求和通过；NH3同几何关联方法和基组误差分开评判。aug-DZ到aug-TZ与cc-TZ到cc-QZ未过预设1kJ/mol门槛，失败保留。aug-QZ218AO是独立基准，不扩大原生150AO入口。精确结果见本轮RESEARCH-VALIDATION和DOMAIN-ACCEPTANCE，不等于CBS/实验/高阶几何或活化自由能。
QM/MM：当前GROMACS–CP2K接口缺少QM/MM virial，入口拒绝压力耦合；接口忽略B态拓扑，拒绝双拓扑/FEP。固定体积NVT/NVE仍支持，输入原文件旁保留精确副本，生成的显式QM设置另存。合成8原子共价C–C边界4方向/双步长的13项力检查通过，仅接口一致性；真实研究仍须核对QM区、边界、嵌入/参数、电子态和采样。
片段相互作用：HF/PBE/B3LYP/PBE0/MP2真实五点计算写入通过；修复NumPy整数的LibXC记录序列化问题。He2接口检查不能作为色散模型接受；原有S22方法误差/基组记录继续保留。
没有调用Gaussian，依赖没有新增/升级。用户暂不删除：旧版、缓存、所有失败证据和科学原文件保留。当前Linux/CPU结果不能替代Windows、GPU、SSH/Slurm或独立研究项目交付验收。
'''
    guide+='\n保留的原有工作流说明（dev6范围，新增关联/QM/MM范围以上文为准）：\n'+'\n'.join((DOC/('RESEARCH-WORKFLOWS-'+PREVIOUS+'.txt')).read_text().splitlines()[2:])+'\n'
    (DOC/('RESEARCH-WORKFLOWS-'+V+'.txt')).write_text(guide)
    english='''CZY MolCpmpass 0.12.0.dev7 — correlated energies and QM/MM supplement
Bounded local Linux/CPU development verification; whole-domain, independent research and experimental acceptance remain incomplete. Earlier workflows retain their dev6 guide.
Molecular canvas -> Quantum -> Correlated Single Points and Electronic Energy Differences. Manually drawn implicit hydrogens must first be made explicit; otherwise submission is rejected. Review fixed geometry, isotope/atom identities, explicit charge/singlet, basis, frozen lowest occupied orbitals and convergence settings. Canonical RHF-MP2/CCSD/CCSD(T), gas phase, H–Ar, <=30 atoms/electrons and <=150 AO. Strict RHF convergence and internal/external stability precede correlation. Failed CCSD convergence stops before (T). MP2 is direct, without a fictitious iterative CC flag.
Actual reference/correlation/triples/total energies and immutable sources are displayed. Edited settings cannot rename a finished result; late jobs cannot replace edited molecular coordinates. No correlated gradients, optimization, density, solvent, thermal or free-energy properties. The checkpoint is RHF; amplitude files are not a validated restart interface. T1 is recorded with its normalization, without a universal validity certificate.
Compare two complete matching-method/basis/state/isotope/core/convergence results as second minus first. Atom mapping, reaction identity and stationary order require separate review. Editing sources invalidates old comparisons. Fresh-directory exports retain exact result bytes, logs, reference states and amplitudes for both sources. Dropping the portable comparison JSON reopens and recomputes from relative sources. Changed sources refuse export; missing artifacts do not turn numbers into complete-source exports.
Independent two-electron Hamiltonian and MP2 summation checks passed. NH3 model and basis gates are separate; augmented DZ-to-TZ and nonaugmented TZ-to-QZ basis gates failed and remain preserved. The 218-AO augmented-QZ reference is benchmark-only, beyond the native 150-AO route; no CBS, experiment, high-level geometry or activation-free-energy acceptance follows.
QM/MM: this GROMACS–CP2K route omits the QM/MM virial and ignores topology B-state parameters. Pressure coupling and dual-topology/FEP are rejected before staging; fixed-volume NVT/NVE remains available. A synthetic eight-atom covalent boundary passed four directions at two displacement steps (13 derivative/mapping checks). This is interface consistency, not a transferable force field or biological mechanism validation. QM-region, embedding, charge/spin, parameter and sampling convergence remain open.
Fragment calculations: real HF/PBE/B3LYP/PBE0/MP2 five-point records now serialize correctly; fixed LibXC NumPy-integer recording. The He2 interface check is not a dispersion-model benchmark.
No Gaussian or dependency changes. Cleanup remains explicitly deferred. Original science, previous versions, caches and failed evidence are retained. See the versioned DOMAIN-ACCEPTANCE for all sixteen unfinished domain gates.
'''
    english+='\nRetained earlier workflow instructions (dev6 scope; new correlation/QM-MM scope is stated above):\n'+'\n'.join((DOC/('RESEARCH-WORKFLOWS-'+PREVIOUS+'.en.txt')).read_text().splitlines()[2:])+'\n'
    (DOC/('RESEARCH-WORKFLOWS-'+V+'.en.txt')).write_text(english)
    print(json.dumps(dict(version=V,features=55,domains=16,all_domains_accepted=False,nh3_model_gate=models)))
if __name__=='__main__':main()
