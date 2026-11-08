"""Unit-aware GROMACS energy diagnostics, distinct from sampling acceptance."""
from pathlib import Path
import hashlib,math,re

ALIASES={'potential':'potential','kineticen':'kinetic','totalenergy':'total','conserveden':'conserved',
    'temperature':'temperature','pressure':'pressure','density':'density','volume':'volume'}
UNITS={'potential':'kJ/mol','kinetic':'kJ/mol','total':'kJ/mol','conserved':'kJ/mol',
    'temperature':'K','pressure':'bar','density':'kg/m^3','volume':'nm^3'}

def load_energy_xvg(path):
    path=Path(path)
    if not path.is_file() or path.stat().st_size>64*1024*1024:raise ValueError('能量 XVG 不存在或超过读取上限')
    before=path.stat();raw=path.read_bytes();after=path.stat()
    if (before.st_ino,before.st_size,before.st_mtime_ns,before.st_ctime_ns)!=(after.st_ino,after.st_size,after.st_mtime_ns,after.st_ctime_ns):raise ValueError('读取期间能量文件变化，请使用已完成的稳定副本')
    text=raw.decode('utf-8');legends={int(i):name for i,name in re.findall(r'@\s+s(\d+)\s+legend\s+"([^"]+)"',text)}
    axis=re.search(r'@\s+xaxis\s+label\s+"[^"]*\((ps|ns|fs)\)"',text,re.I)
    if not axis:raise ValueError('此入口需要能明确时间单位的 GROMACS 能量 XVG（ps/ns/fs）')
    factor={'ps':1.,'ns':1000.,'fs':.001}[axis[1].lower()];rows=[]
    for line in text.splitlines():
        line=line.strip()
        if not line or line.startswith(('#','@')):continue
        if line=='&':raise ValueError('能量检查不合并多个 XVG 数据集')
        try:values=[float(v.replace('D','E').replace('d','e')) for v in line.split()]
        except ValueError as exc:raise ValueError('能量 XVG 含非数值记录') from exc
        if not all(math.isfinite(v) for v in values):raise ValueError('能量 XVG 含非有限记录')
        if len(values)!=len(legends)+1:raise ValueError('能量 XVG 列数与完整图例不匹配')
        values[0]*=factor;rows.append(values)
    if len(rows)<4 or any(b[0]<=a[0] for a,b in zip(rows,rows[1:])):raise ValueError('能量时间必须严格递增，且至少有四个采样点；不能静默拼接重启或重复时间')
    fields={}
    if sorted(legends)!=list(range(len(legends))):raise ValueError('能量图例序号不连续')
    for i,name in legends.items():
        key=ALIASES.get(re.sub('[^a-z]','',name.lower()))
        if key:
            if key in fields:raise ValueError('能量文件含重复物理量')
            fields[key]=[r[i+1] for r in rows]
    if not fields:raise ValueError('没有可识别的 GROMACS 能量/温压密度列')
    return dict(source=str(path.resolve()),sha256=hashlib.sha256(raw).hexdigest(),time_ps=[r[0] for r in rows],fields=fields,
        original_legends=legends,original_time_unit=axis[1],units={k:UNITS[k] for k in fields})

def analyze_energy(data,*,ensemble='NVE',atom_count=None,degrees_of_freedom=None,target_temperature_K=None,
                   expected_duration_ps=None,drift_limit_kj_mol_atom_ns=None,start_ps=None,end_ps=None):
    import numpy as np
    try:from .research import correlation_diagnostics
    except ImportError:from research import correlation_diagnostics
    if ensemble not in {'NVE','NVT','NPT'}:raise ValueError('请明确选择 NVE、NVT 或 NPT')
    for value,label in [(atom_count,'原子数'),(degrees_of_freedom,'自由度')]:
        if value is not None and (isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or value<=0):raise ValueError(label+'无效')
    if atom_count is not None and int(atom_count)!=atom_count:raise ValueError('原子数须为正整数')
    for value,label in [(target_temperature_K,'目标温度'),(expected_duration_ps,'预期时长'),(drift_limit_kj_mol_atom_ns,'漂移阈值')]:
        if value is not None and (isinstance(value,bool) or not math.isfinite(value) or value<=0):raise ValueError(label+'无效')
    time=np.asarray(data['time_ps']);mask=np.ones(len(time),dtype=bool)
    if start_ps is not None:mask&=time>=start_ps
    if end_ps is not None:mask&=time<=end_ps
    selected=time[mask]
    if len(selected)<4:raise ValueError('所选区间不足四个采样点')
    values={k:np.asarray(v)[mask] for k,v in data['fields'].items()};x=selected-selected.mean();denominator=float(np.vdot(x,x));checks=[]
    if ensemble=='NVE' and 'total' not in values:raise ValueError('NVE 守恒检查需要 Total Energy 列')
    summaries={}
    for key,y in values.items():
        slope=float(np.vdot(x,y-y.mean())/denominator)
        summaries[key]=dict(mean=float(y.mean()),sample_sd=float(y.std(ddof=1)),minimum=float(y.min()),maximum=float(y.max()),
            slope_per_ps=slope,unit=data['units'][key],first_last_difference=float(y[-1]-y[0]))
    span=float(selected[-1]-selected[0]);regular=bool(np.allclose(np.diff(selected),np.diff(selected)[0],rtol=1e-5,atol=1e-10))
    if expected_duration_ps is not None:checks.append(dict(name='recorded_duration',passed=abs(span-expected_duration_ps)<=max(float(np.diff(selected).max()),1e-9),recorded_ps=span,expected_ps=expected_duration_ps))
    if degrees_of_freedom is not None and {'kinetic','temperature'}<=values.keys():
        predicted=.5*degrees_of_freedom*.00831446261815324*values['temperature']
        if (predicted<=0).any():raise ValueError('温度/自由度对应的动能非正，不能进行一致性检查')
        discrepancy=float(np.max(np.abs(values['kinetic']-predicted)/predicted))
        checks.append(dict(name='kinetic_temperature_dof_consistency',passed=discrepancy<1e-4,max_relative_difference=discrepancy,
            relation='K = DOF R T / 2; GROMACS kJ/mol convention',degrees_of_freedom=degrees_of_freedom))
    conserved='total' if ensemble=='NVE' else 'conserved' if 'conserved' in values else None
    drift=None
    if conserved:
        drift=dict(quantity=conserved,slope_kj_mol_ps=summaries[conserved]['slope_per_ps'],
            slope_kj_mol_atom_ns=summaries[conserved]['slope_per_ps']*1000/atom_count if atom_count else None,
            assumption='OLS descriptive drift over the specified interval; no independent-frame uncertainty claim.')
        if drift_limit_kj_mol_atom_ns is not None:
            if not atom_count:raise ValueError('按原子归一化的漂移阈值需要明确原子数')
            checks.append(dict(name='configured_conserved_quantity_drift',passed=abs(drift['slope_kj_mol_atom_ns'])<=drift_limit_kj_mol_atom_ns,
                limit_kj_mol_atom_ns=drift_limit_kj_mol_atom_ns,observed_kj_mol_atom_ns=drift['slope_kj_mol_atom_ns']))
    elif drift_limit_kj_mol_atom_ns is not None:raise ValueError('此系综需要 Conserved En. 列才能检查扩展守恒量；不能把总能量当作 NVT/NPT 守恒量')
    temperature=None
    if target_temperature_K is not None and 'temperature' in values:
        temperature=dict(target_K=target_temperature_K,mean_K=summaries['temperature']['mean'],relative_mean_deviation=(summaries['temperature']['mean']-target_temperature_K)/target_temperature_K,
            scope='Descriptive temperature control only; no automatic equilibrium certification.')
    canonical=None
    if ensemble in {'NVT','NPT'} and degrees_of_freedom is not None and target_temperature_K is not None and 'kinetic' in values:
        kinetic=values['kinetic'];gas_constant=.00831446261815324;shape=degrees_of_freedom/2;expected_mean=shape*gas_constant*target_temperature_K;expected_variance=shape*(gas_constant*target_temperature_K)**2
        observed_variance=float(kinetic.var(ddof=1))
        canonical=dict(degrees_of_freedom=degrees_of_freedom,target_temperature_K=target_temperature_K,
            expected_kinetic_mean_kj_mol=expected_mean,observed_kinetic_mean_kj_mol=float(kinetic.mean()),
            expected_kinetic_variance_kj2_mol2=expected_variance,observed_kinetic_variance_kj2_mol2=observed_variance,
            kinetic_variance_ratio=observed_variance/expected_variance,effective_temperature_from_mean_K=float(kinetic.mean()/shape/gas_constant),
            effective_temperature_from_width_K=math.sqrt(observed_variance/shape)/gas_constant,
            reference_distribution='Gamma(shape=DOF/2, scale=R*T), canonical kinetic energy',
            automatic_acceptance=None,scope='Descriptive mean and width of correlated samples. Requires an equilibrated canonical ensemble, correct constrained DOF and temperature convention. No independent-sample p value, equilibration or sampling certificate is inferred.')
    diagnostics={k:correlation_diagnostics(list(zip(selected.tolist(),v.tolist())),0,1) for k,v in values.items() if k in {'temperature','total','conserved','density'}}
    return dict(kind='molcpmpass_md_diagnostics',schema_version=1,source=data['source'],source_sha256=data['sha256'],ensemble=ensemble,
        interval_ps=[float(selected[0]),float(selected[-1])],samples=len(selected),regular_sampling=regular,summaries=summaries,drift=drift,
        temperature_control=temperature,canonical_kinetic_diagnostics=canonical,checks=checks,configured_checks_passed=all(c['passed'] for c in checks) if checks else None,correlation_diagnostics=diagnostics,
        scientifically_validated=False,limitations=['Short-run numerical checks do not establish equilibrium, force-field accuracy or sufficient sampling.','Pressure/density means are descriptive; correlated trajectories are not independent experimental replicates.','Free energy, binding affinity and chemical mechanisms require their own scientific evidence.'])
