"""Scoped, hash-backed development evidence; historical claims remain dated."""
import copy,datetime,hashlib,json,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_extensions_20261104';DOC=ROOT/'docs/workbench'
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,value):Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n')
def proof(path,scope):return dict(path=str(path),sha256=sha(ROOT/path),scope=scope)
def main():
    now=datetime.datetime.now(datetime.timezone.utc).isoformat();prefix='exports/research_extensions_20261104/'
    matrix=json.loads((DOC/'FEATURE-MATRIX-0.12.0.dev3.json').read_text());matrix.update(version='0.12.0.dev4',updated_utc=now,source_baseline='backups/20261104_research_extensions/manifest.json',historical_matrix='docs/workbench/FEATURE-MATRIX-0.12.0.dev3.json')
    for row in matrix['features']:
        for level,value in row['validation'].items():value['scope']='保留先前证据，未据本次改版扩大适用范围：'+value['scope']
        row['validation']['code']=dict(status='source_discovered',scope='当前实现指纹；代码存在不代表独立科学验证。',evidence=[proof(p,'当前源码') for p in row['implementation'] if (ROOT/p).is_file()])
    def level(status,scope,paths):return dict(status=status,scope=scope,evidence=[proof(prefix+p,scope) for p in paths])
    for key,run,scope in [('MD','md-second/result.json','649 TIP3P 水的短 EM/NVT/NPT/NVE，1/.5 fs 数值漂移；不证明平衡或采样充分'),('VINA','docking-first/result.json','公开 RCSB 181L/BNZ 共晶位点重对接，3 seeds、受体参考系对称性 RMSD；不是盲对接或亲和力验证'),('QMMM','qmmm-first/result.json','双水 CPU GROMACS–CP2K：两种差分步长的 MM 水刚体位移力/能量一致；不覆盖连接原子或生物机理')]:
        row=next(r for r in matrix['features'] if r['id']==key)
        row['validation']['real_execution']=level('executed_in_listed_scope',scope,[run]);row['validation']['numerical_benchmark']=level('verified_in_listed_scope',scope,[run])
    new=[
      ('PCM','连续介质静电溶剂','分子建模 → 溶剂、激发态与体数据',['electronic_analysis','electronic_options'],['PySCF'],['介电常数、显式几何、电子态'],['PCM 能量/梯度与日志'],'numerical-first/result.json','desktop-fifth/result.json','IEF-PCM/C-PCM 分别核验；不含完整溶剂化自由能、非静电项或显式溶剂采样。',['非静电项与自由能循环','跨溶剂/温度/体系基准']),
      ('RESPONSE','TDA/TDHF/TDDFT 与吸收谱','分子建模 → 垂直激发',['electronic_analysis','molecular_spectra'],['PySCF'],['闭壳层参考、响应方法/自旋/态数'],['激发能、跃迁偶极、振子强度、CSV/谱图'],'numerical-first/result.json','desktop-fifth/result.json','垂直响应及谱的 eV/nm 测度转换；不含目标态优化、非绝热动力学、NTO 或 NMR。',['状态跟踪','激发态优化/频率','NTO 与电子空穴分析']),
      ('FIELDS','真实轨道、密度和 ESP 等值面','量化结果 → 轨道与体数据',['electronic_analysis','molecular_fields'],['PySCF','NGL'],['来源波函数、通道、轨道、网格/边距'],['CUBE、正负等值面、积分诊断'],'numerical-first/result.json','desktop-fifth/result.json','真实数值场；积分精度依赖网格/边界，整体相位任意。尚无 ALIE/RDG/IGM/Bader。',['更多波函数格式','积分/表面网格收敛','相互作用场分析']),
      ('SCAN','带来源的约束势能扫描','分子建模 → 约束势能扫描',['electronic_paths','molecular_spectra'],['PySCF','SciPy'],['B/A/D 原子顺序、范围、点数'],['逐点约束优化、曲线、来源与受控采用'],'numerical-first/result.json','desktop-fifth/result.json','逐点检查收敛，不自动称为最低反应路径或自由能。',['多维扫描','多电子态与扫描分支跟踪']),
      ('NEB','开源 CI-NEB 与独立帧查看','分子建模 → NEB 端点与路径',['neb','electronic_neb','molecular_path_view'],['PySCF'],['严格同身份/核素/电子态端点'],['逐图像能量/梯度、收敛状态、路径播放'],'neb-h3-corrected/result.json','neb-desktop-first/result.json','H3 改进切线/FIRE 数值示例收敛；固定端点不为极小值，不能把其差值称为已验证活化能。',['更可靠初始路径','TS 优化','更多反应独立基准']),
      ('IRC','解析驻点检查与双向 IRC','量化结果 → 过渡态检查与双向 IRC',['irc','electronic_irc','molecular_path_view'],['PySCF'],['同方法/态驻点、质量、步长'],['新 Hessian、两条下降路径、末端与来源'],'irc-step-refinement.json','validation-desktop-first/result.json','H3 两侧末端梯度、步长和成键配对核对；不等于反应动力学、自由能或普遍机理验证。',['更多弯曲/分叉路径','独立机理/端点审查']),
      ('MD-DIAGNOSTICS','MD 守恒量、温压和相关性诊断','分析与报告 → MD 能量与温压检查',['md_diagnostics','md_diagnostics_ui'],['GROMACS'],['显式 XVG 单位、系综、原子数/DOF'],['漂移/温压/相关诊断与来源导出'],'md-second/result.json','validation-desktop-first/result.json','按系综区分总能与扩展守恒量。短水例不代表蛋白/膜平衡或采样收敛。',['多独立重复/长轨迹','膜与复杂约束自由度']),
      ('DOCK-RMSD','保留受体坐标系的对称性重原子 RMSD','分析与报告 → 对接构象与参考比较',['docking_metrics','docking_metrics_ui'],['RDKit','Vina'],['参考/候选 SDF、明确化学形式'],['映射、RMSD、无效候选原因与源副本'],'docking-first/result.json','validation-desktop-first/result.json','181L 共晶位点重对接；无独立配体叠合，不宣称实验亲和力预测。',['多受体/配体/未知位点','质子化/水/辅因子敏感性','排序与实验量分型']),
      ('CRYSTAL-DOCUMENT','晶胞、稳定身份和周期材料编辑','晶体与材料 → 结构',['materials','materials_ui'],['ASE','spglib'],['CIF/POSCAR/extxyz/原生档案'],['超胞、空位、替位、表面、约束、导出收据'],'material-contracts-summary.json','material-desktop-release/result.json','已核对晶胞/坐标语义、超胞约束、模型选择、原子质量与导出收据；无序与磁性 CIF 不静默解析。',['明确无序建模','空间群标准化与磁对称性','周期连接编辑']),
      ('PERIODIC-DFT','开源周期 DFT 与倒空间能带','晶体与材料 → 计算',['periodic_backend','periodic_worker','periodic_analysis'],['PySCF-PBC','ASE'],['3D 中性闭壳层 He/C/Si、GTH 基组/赝势、FFT/k'],['SCF、检查点、能带路径、CSV'],'material-numerical-first/result.json','material-desktop-release/result.json','平移不变性和原胞 k/超胞 Gamma 折叠通过；首批粗网格能量未通过阈值，必须收敛检查。未验证实验能隙。',['周期梯度/一般变胞','更多元素/自旋/金属占据','低维方法/声子']),
      ('PERIODIC-CONVERGENCE','实际逐级 FFT/k 网格收敛研究','晶体与材料 → 网格收敛检查',['periodic_convergence','materials_ui'],['PySCF-PBC'],['至少三组加密网格、固定其他条件、meV/atom 阈值'],['逐级原始结果、CSV、末两次阈值结论'],'material-grid-refinement-summary.json','material-desktop-release/result.json','氦 FFT 加密后通过；能量阈值不代替性质、基组、赝势、晶胞、另一网格与模型误差检查。',['特定性质收敛','基组/赝势比较','k 网格跨材料研究']),
      ('METAL-POTENTIAL','具名 EMT 金属势、力、应力和体积优化','晶体与材料 → ASE EMT',['periodic_backend','materials'],['ASE EMT'],['支持金属、约束、优化目标'],['能量、投影/完整力、应力、优化轨迹'],'material-numerical-first/result.json','material-desktop-release/result.json','Cu 力/应力独立差分及体积最小点核对通过；不是一般反应势、磁性模型或任意变胞 DFT。',['势可迁移性/相稳定性','其他势与 EOS/弹性/热物性']),
      ('ISOTOPES-DIPOLES','核素质量与原点明确的永久偶极','分子建模 → PySCF 结果',['electronic_masses','electronic_backend','molecular_backend'],['PySCF','RDKit'],['连接表核素标记、显式电子态/原点'],['质量、模式、永久偶极分量/模长'],'public-numerical-first/result.json','regressions/open-quantum/result.json','氢/氘质量律及带电偶极平移律通过；并非偶极实验精度或同位素动力学验证。',['核素可视化编辑','更多同位素光谱','极化率/响应性质']),
      ('PUBLIC-REFERENCES','来源/许可与物理量分型的公共基准','公开隔离参考目录与现有导入入口',['materials','chemistry'],['ASE S22','COD','NIST CCCBDB','RCSB'],['固定版本公开原始输入/参考事实'],['catalog、CIF、SDF、几何/性质误差表'],'public-numerical-first/result.json','material-desktop-release/result.json','已获取并核对少量公共体系；S22 几何导入不等于实现相关/BSSE 相互作用能，NIST SRD 不一概视为 CC0。',['更多独立基准','原生可检索参考库','批次统计与科学审核'])]
    for key,name,entry,modules,deps,inputs,outputs,numerical,ui,limitations,todo in new:
        implementation=['czy_workbench/'+m+'.py' for m in modules]
        matrix['features'].append(dict(id=key,name=name,entry=entry,implementation=implementation,dependencies=deps,inputs=inputs,outputs=outputs,limitations=limitations,todo=todo,validation=dict(
            code=dict(status='source_discovered',scope='当前实现与指纹',evidence=[proof(p,'当前源码') for p in implementation]),
            ui=level('entry_verified','所列真实界面操作范围',[ui]),dependencies=dict(status='verified_for_listed_environment',scope='仅本机明确环境；迁移需重验',evidence=[proof(prefix+'dependencies/installed-receipt.json','依赖版本/轮包摘要及未升级检查')]),
            real_execution=level('executed_in_listed_scope','所列隔离普通/公开体系的真实执行',[numerical,ui]),numerical_benchmark=level('verified_in_listed_scope' if key!='PERIODIC-DFT' else 'requires_method_specific_check',limitations,[numerical]),scientific_applicability=dict(status='requires_project_specific_review',scope='方法、参数、采样、误差和具体研究问题仍须独立审核；不宣称全领域科研验收。',evidence=[]))))
    write(DOC/'FEATURE-MATRIX-0.12.0.dev4.json',matrix)
    scope=dict(version='0.12.0.dev4',updated_utc=now,objective='围绕结构文档完善化学、生物、药物与材料计算；每个方法完成输入、运行、结果、数值与项目科学验收。',scope_policy='开放扩展的有限工作目录，不把所有可能的科学功能视为可穷尽；本版不宣称完成全领域科研验证。',stages=[])
    domains=[
      ('分子建模与交互','部分深化',['显式连接/氢/电荷/核素/立体编辑','片段端口与个人库','选区变换、多文档与复杂环/配位几何']),
      ('电子结构与模型选择','有限路线实跑',['SCF 稳定性、网格/基组/ECP 与相对论覆盖','色散、长程/多参考/强关联方法','数值误差与实验性质分开评价']),
      ('溶剂与自由能','静电 PCM 已实跑',['非静电溶剂化项、标准态循环','显式溶剂构型/采样','pKa/氧化还原/反应自由能与误差']),
      ('反应路径与动力学','扫描/CI-NEB/IRC 已有示例',['TS 优化、端点极小值与 Hessian','多路径/分叉、步长/图像收敛','速率/变分/隧穿/自由能与机理实验']),
      ('激发态与光谱','垂直响应/吸收谱已实跑',['状态跟踪、激发态优化/Hessian','NTO/电子空穴、振动耦合','非绝热/发光/周期光学模型']),
      ('振动、热化学与磁共振','模式/质量已核验；更多性质待实现',['真实 IR/Raman 强度、非谐性','RRHO/低频转子、标准态与温压','NMR 屏蔽/耦合及参考约定']),
      ('波函数与密度分析','轨道/密度/ESP 已实跑',['电荷/自旋/键级与组成','BSSE/分片/相互作用能','RDG/IGM/ALIE/Bader/Hirshfeld 适用性']),
      ('经典 MD 与准备','原有流程与短数值基准',['参数/拓扑/约束与体系身份','蛋白/膜/糖/核酸/复合物平衡','长采样/独立重复/系综和步长收敛']),
      ('增强采样和统计力学','保留 PLUMED/分析；全面验证未完成',['CV 与偏置定义、可重加权性','FES 收敛/误差/重复','反应坐标和动力学适用性']),
      ('对接与药物计算','公开共晶重对接已核对',['多体系/未知位点/受体柔性','质子化/水/辅因子/参数敏感性','排序/亲和力/ADME 等与实验终点区分']),
      ('QM/MM 和多尺度','双水力差分已核对',['区域/边界/连接原子/嵌入','区域大小与电荷/自旋/参数收敛','反应与生物材料体系独立方法审核']),
      ('周期结构与缺陷','晶胞/超胞/表面/空位/替位已实做',['标准化/磁性/无序与周期连接','缺陷电荷/有限尺寸修正','表面吸附/界面/复杂材料建模']),
      ('固体电子结构','有限 PBC 路线与网格研究',['更多元素/自旋/SOC/金属占据','网格/k/基组/赝势/尺寸收敛','DOS/投影/能带与输运光学性质']),
      ('材料力学与热物性','具名 EMT 力/应力/体积例通过',['一般变胞/EOS/弹性张量','声子/虚频/热膨胀/热输运','势可迁移性、相图与有限温度稳定性']),
      ('可重复工作区与平台','本机可撤销文档/任务与结果已加强',['多文档资产与多 job 配对','Windows/WSL/SSH/Slurm/恢复与所有权','包安装/迁移/性能/大文件/取消矩阵']),
      ('公共基准与独立科研验收','首批公开参考已落盘',['公开数据许可、版本、原始证据、物理量分型','跨体系预先声明误差与统计','独立科学审核和真实实验验证'])]
    for name,status,exits in domains:scope['stages'].append(dict(name=name,current_scope=status,required_exits=exits,scientific_acceptance='pending_project_specific_and_independent_review'))
    scope['original_workstreams']=dict(count=30,source='docs/workbench/SCIENTIFIC-ROADMAP.json',status='原有范围保留，不能由本次示例一并验收');scope['ester_comparison_points']=dict(count=65,source='docs/workbench/ESTER-GAPS-0.12.0.dev4.json',status='逐项保留目标源码证据与尚缺内容，不当作产品全部功能数')
    write(DOC/'RESEARCH-SCOPE-0.12.0.dev4.json',scope)
    print(json.dumps(dict(matrix_features=len(matrix['features']),research_domains=len(scope['stages']))))
if __name__=='__main__':main()
