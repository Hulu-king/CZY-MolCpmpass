"""Record dependency delta, actual outcomes, source-dated gaps and numerical refinement."""
import copy,hashlib,json,math,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_extensions_20261104';DOC=ROOT/'docs/workbench'
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def write(p,d):Path(p).write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
def main():
    before=read(OUT/'packages-before-materials.json');after=json.loads(subprocess.check_output([str(ROOT/'runtime/workbench-env/bin/python'),'-m','pip','list','--format=json'],text=True));a={r['name'].lower():r['version'] for r in before};b={r['name'].lower():r['version'] for r in after};changed=[dict(name=n,before=a[n],after=b.get(n)) for n in a if a[n]!=b.get(n)];added={n:v for n,v in b.items() if n not in a};assert not changed and added=={'ase':'3.29.0'},(changed,added)
    wheel=OUT/'dependencies/ase-3.29.0-py3-none-any.whl';write(OUT/'dependencies/packages-after-materials.json',after);write(OUT/'dependencies/installed-receipt.json',dict(added=added,changed_existing_packages=changed,before_sha256=digest(OUT/'packages-before-materials.json'),after_sha256=digest(OUT/'dependencies/packages-after-materials.json'),wheel=dict(path=str(wheel.relative_to(ROOT)),sha256=digest(wheel)),installation='Application-owned chemistry runtime, ASE only, --no-deps; no existing package upgrades',licence='ASE LGPL-2.1-or-later',source='https://pypi.org/project/ase/3.29.0/'))
    (ROOT/'packaging/workbench/research-extensions-requirements.txt').write_text('# Additional application-owned chemistry wheel. Preserve existing runtime pins.\nase==3.29.0 --hash=sha256:'+digest(wheel)+'\n')
    coarse=read(OUT/'material-numerical-first/result.json');refined=read(OUT/'material-grid-refined/result.json');study=refined['numerical_convergence'];deltas=study['differences_mev_per_atom'];assert study['passed'] is True and max(deltas[-2:])<.001
    write(OUT/'material-grid-refinement-summary.json',dict(passed=True,coarse_attempt_passed=coarse['passed'],coarse_source='material-numerical-first/result.json',coarse_failed_check=next(c for c in coarse['checks'] if not c['passed']),refined_source='material-grid-refined/result.json',levels=[r['mesh'] for r in study['rows']],successive_differences_mev_per_atom=deltas,declared_tolerance_mev_per_atom=study['tolerance_mev_per_atom'],strict_final_two_differences_below_mev_per_atom=.001,scope=study['scope'],historical_attempt_preserved=True))
    log=(OUT/'material-contracts-first.log').read_text();assert 'Ran 12 tests' in log and log.rstrip().endswith('OK');write(OUT/'material-contracts-summary.json',dict(passed=True,tests=12,log='material-contracts-first.log',sha256=digest(OUT/'material-contracts-first.log'),scope='Known scientific-file/transform failure boundaries: partial occupancy, explicit models, non-diagonal supercell constraints, mass/ID preservation, source tampering and reciprocal discontinuities.'))
    rows=[]
    for coarse_branch,fine_branch in zip(read(OUT/'irc-h3-first/result.json')['irc']['branches'],read(OUT/'irc-h3-half-step/result.json')['irc']['branches']):
        c=coarse_branch['points'][-1];f=fine_branch['points'][-1]
        def pair(point):
            xyz=point['coordinates_angstrom'];pairs=[(math.dist(xyz[i],xyz[j]),[i,j]) for i in range(3) for j in range(i+1,3)];return min(pairs)[1]
        distance=max(math.dist(a,b) for a,b in zip(c['coordinates_angstrom'],f['coordinates_angstrom']));energy=abs(c['energy_hartree']-f['energy_hartree']);good=coarse_branch['converged'] and fine_branch['converged'] and pair(c)==pair(f) and distance<.005 and energy<5e-6
        rows.append(dict(direction=coarse_branch['direction'],passed=good,coarse_bond_pair_zero_based=pair(c),fine_bond_pair_zero_based=pair(f),maximum_endpoint_coordinate_difference_angstrom=distance,endpoint_energy_difference_hartree=energy,coordinate_tolerance_angstrom=.005,energy_tolerance_hartree=5e-6))
    assert all(r['passed'] for r in rows);write(OUT/'irc-step-refinement.json',dict(passed=True,steps_sqrt_amu_angstrom=[.03,.015],same_initial_displacement=.03,comparisons=rows,scope='Finite H3 HF/STO-3G example. Endpoint bonding and energy/geometry agreement at the same force gate do not validate arbitrary curved/bifurcating paths or activation free energy.'))
    driver=read(OUT/'regressions/result.json');normalized=copy.deepcopy(driver)
    for row in normalized['suites']:
        if row.get('passed') is None:
            source=read(OUT/'regressions'/row['suite']/'result.json');row['passed']=row['returncode']==0 and not source.get('errors');row['interpretation']='Legacy harness has no passed key; success requires exit 0, nonempty completed checks and no errors.';assert row['checks']>0
    normalized.update(passed=all(r['returncode']==0 and r['passed'] for r in normalized['suites']),raw_driver_result_sha256=digest(OUT/'regressions/result.json'),raw_preserved=True);assert normalized['passed'];write(OUT/'regressions/interpreted-result.json',normalized)
    previous=Path('/home/rog/.codex/.chatgpt-projects/g-p-69c5949dd798819190d9f294cae3c2c7/outputs/ester_study_20261104_v201/gap-audit.json');old=read(previous);updates={
      'M08':('所列范围实现','B/A/D 分支编辑、环内等式约束优化与撤销已实改','更复杂约束/配位模型与跨体系审查'),
      'M09':('部分','稳定 ID 的内坐标约束跨建模/优化/PySCF 扫描；实际曲线与点采用','更广量化后端和多维扫描'),
      'I04':('所列范围实现','独立周期文档；CIF/POSCAR/extxyz、晶胞/周期轴、位点与受校验导出收据','磁性/无序/周期连接与更多交换格式'),
      'Q01':('部分','开源 PySCF 单点/优化/频率与真模式实跑，商业引擎非必需','更广方法与元素、后端一致性及生产模型验证'),
      'Q02':('部分','实际 IEF-PCM/C-PCM、静态/光学介电参数和 LibXC 组成记录','色散、可编辑 SCF/积分网格及完整方法组合目录'),
      'Q04':('部分','等式约束扫描、CI-NEB、源状态 Hessian 与双向 IRC','自动 TS 优化、更多反应/弯曲或分叉路径验证'),
      'Q05':('开源替代路线实现','自有改进切线/攀爬图像 NEB+FIRE，PySCF 真梯度和结果接回','ORCA 专属 NEB-TS 后端未接入；自有路线也未实现通用 TS 优化'),
      'Q06':('部分','闭壳层 singlet/triplet TDA/TDHF/TDDFT、非平衡 PCM 垂直激发','目标态跟踪、激发态优化/频率与更多参考类型'),
      'R01':('所列范围实现','真实正常模式位移与隔离动画，当前文档不改变；核素质量已贯通','箭头/更多格式和模式导出、强度/非谐性'),
      'R03':('部分','真实跃迁表、振子强度、UV/Vis 展宽与能量/波长转换导出','NMR 与状态/原子更广绑定'),
      'R04':('部分','SCF 循环、几何梯度/约束/驻点诊断已接回','RRHO/ZPE/焓/熵/Gibbs 和温压/低频处理'),
      'R05':('部分','实际密度/轨道 CUBE、自旋通道、正负等值面与不可变来源','更广 CHK/GBW/Molden 导入、表面资产导出'),
      'R06':('部分','真实密度/ESP 网格、单位/积分和三维查看','ALIE、表面映射与极值统计'),
      'R08':('部分','真实 Mulliken 电荷闭合、自旋平方与永久偶极诊断','Hirshfeld/IAO/NBO 等各方法适用性和参考数据'),
      'R14':('部分','原生 NEB/IRC、Hessian、源档案与路径帧严格关联','G/O 多源通用关联与不完整结果降级'),
      'R18':('部分','原生扫描图像与 NEB/IRC 独立播放和曲线','多格式通用叠合、中心帧与多电子态'),
      'P01':('所列范围实现','晶格、空间群分析、稳定身份超胞、表面/真空、空位/替位与约束','标准化/磁性/无序以及复杂周期连接'),
      'P03':('部分','公开 COD/S22/NIST/RCSB 小规模来源固定和实际结构导入','原生可检索结构库/预览与更多公开数据源'),
      'C01':('部分','实际执行方法/依赖/基组赝势摘要、公开数据 URL/许可/版本/摘要','自动组合软件/方法文献与全报告引用导出')}
    current=[]
    for original in old['rows']:
        row=copy.deepcopy(original);row['historical_local_evidence']=row.pop('local_evidence',[]);row['previous_status']=row['status'];change=updates.get(row['id']);row['current_status'],row['current_scope'],row['remaining_gap']=change or (row['status'],'保留前次范围；未因本次示例宣称补全。',row['remaining_gap']);row['status']=row['current_status'];current.append(row)
    write(DOC/'ESTER-GAPS-0.12.0.dev4.json',dict(version='0.12.0.dev4',previous_audit=dict(path=str(previous),sha256=digest(previous),local_version=old['local_version']),target_version=old['target_version'],target_source_archive=old['target_source_archive'],target_windows_runtime_executed=False,target_source_integrated=False,comparison_points=65,scope='Source-confirmed target comparison with explicitly bounded current local additions; no parity percentage or all-feature scientific completion claim.',rows=current,local_evidence_index='exports/research_extensions_20261104/validation-summary.json'))
    print(json.dumps(dict(dependency_additions=added,irc_refinement_passed=True,regressions_passed=True,ester_points=len(current))))
if __name__=='__main__':main()
