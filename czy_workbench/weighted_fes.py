"""Named COLVAR, stable log weights and explicit one-dimensional KDE free energies."""
import hashlib,math
from pathlib import Path

def read_colvar(path):
    import numpy as np
    path=Path(path)
    if not path.is_file() or path.stat().st_size>64*1024*1024:raise ValueError('COLVAR 不存在或超过 64 MiB 上限')
    stamp=lambda s:(s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns)
    before=stamp(path.stat());raw=path.read_bytes()
    if before!=stamp(path.stat()):raise ValueError('读取期间 COLVAR 变化，请使用已完成的稳定文件')
    names=None;rows=[]
    for line in raw.decode('utf-8').splitlines():
        if line.startswith('#! FIELDS'):
            if names is not None:raise ValueError('COLVAR 含重复字段头；不静默拼接重启或不同采样段')
            names=line.split()[2:]
            if len(set(names))!=len(names) or 'time' not in names:raise ValueError('COLVAR 字段重复或缺少明确 time 列')
        elif line.strip() and not line.startswith(('#','@')):
            if names is None:raise ValueError('需要带 #! FIELDS 的 COLVAR')
            try:row=[float(v.replace('D','E').replace('d','e')) for v in line.split()]
            except ValueError as exc:raise ValueError('COLVAR 含非数值记录') from exc
            if len(row)!=len(names) or not all(math.isfinite(v) for v in row):raise ValueError('COLVAR 记录截断、列数错误或含非有限值')
            rows.append(row)
    if not names or len(rows)<40 or len(rows)>1000000:raise ValueError('COLVAR 需要 40 至 1000000 个完整采样点')
    data=np.asarray(rows);time=data[:,names.index('time')]
    if (np.diff(time)<=0).any():raise ValueError('时间须严格递增；不能把重启或重复时间当作独立采样')
    return dict(source=str(path.resolve()),sha256=hashlib.sha256(raw).hexdigest(),fields=names,values=data,time=time)

def _lse(values,axis=None):
    import numpy as np
    maximum=np.max(values,axis=axis,keepdims=True);value=maximum+np.log(np.exp(values-maximum).sum(axis=axis,keepdims=True))
    return np.squeeze(value,axis=axis)

def estimate(x,log_weights,*,lower,upper,points,bandwidth,kbt,periodic=False,blocks=5,cv_unit,energy_unit,time_unit):
    import numpy as np
    x=np.asarray(x,dtype=float);weights=np.asarray(log_weights,dtype=float)
    if x.ndim!=1 or weights.shape!=x.shape or not 40<=len(x)<=1000000 or not np.isfinite(x).all() or not np.isfinite(weights).all() or max(abs(x))>1e12 or max(abs(weights))>1e8:raise ValueError('CV/对数权重须为完整有限的一维采样')
    if any(isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) for v in [lower,upper,bandwidth,kbt]) or not -1e12<=lower<upper<=1e12 or not 1e-8<=bandwidth<=upper-lower or not 1e-12<=kbt<=1e8:raise ValueError('网格、带宽或热能无效')
    if type(points)is not int or not 41<=points<=2001 or type(blocks)is not int or not 2<=blocks<=20 or len(x)<20*blocks:raise ValueError('网格/分块数无效，或每块不足 20 点')
    if type(periodic)is not bool or periodic and bandwidth>(upper-lower)/4:raise ValueError('周期状态须明确；周期带宽限区间长度的四分之一')
    if energy_unit not in {'kJ/mol','kcal/mol','kBT'} or energy_unit=='kBT' and kbt!=1:raise ValueError('能量单位与热能不一致')
    if any(not isinstance(v,str) or not v.strip() or len(v)>64 for v in [cv_unit,time_unit]):raise ValueError('请明确 CV 与时间的原始单位')
    grid=np.linspace(lower,upper,points,endpoint=not periodic);period=upper-lower;weights=weights-weights.max();normalizer=float(_lse(weights));ess=float(np.exp(2*normalizer-_lse(2*weights)));chunk=max(1,int(2000000/len(x)));log_norm=math.log(bandwidth*math.sqrt(2*math.pi))
    def density(sample,lw,local=False):
        output=[];local_ess=[]
        for begin in range(0,len(grid),chunk):
            delta=grid[begin:begin+chunk,None]-sample[None,:]
            if periodic:
                delta=(delta+period/2)%period-period/2;kernel=np.full(delta.shape,-np.inf)
                for image in [-2,-1,0,1,2]:kernel=np.logaddexp(kernel,-.5*((delta+image*period)/bandwidth)**2-log_norm)
            else:kernel=-.5*(delta/bandwidth)**2-log_norm
            terms=kernel+lw;total=_lse(terms,axis=1);output.extend(total-float(_lse(lw)))
            if local:local_ess.extend(np.clip(np.exp(2*total-_lse(2*terms,axis=1)),1,len(sample)))
        return np.array(output),local_ess
    log_density,local=density(x,weights,True);free=-kbt*log_density;anchor=int(np.argmin(free));free-=free[anchor];profiles=[]
    for indices in np.array_split(np.arange(len(x)),blocks):
        ld,_=density(x[indices],weights[indices]);f=-kbt*ld;profiles.append(f-f[anchor])
    profiles=np.asarray(profiles);pdf=np.exp(log_density);mass=float(pdf.sum()*period/points if periodic else np.trapezoid(pdf,grid));warnings=[]
    if ess<100:warnings.append('权重有效样本数少于 100；该指标尚未扣除时间相关性。')
    if min(local)<20:warnings.append('部分网格的局部权重有效样本数少于 20，不应把核函数的有限尾部当作采样覆盖。')
    if abs(mass-1)>.02:warnings.append('给定网格内的密度积分明显偏离 1，请核对范围、网格与带宽。')
    return dict(kind='molcpmpass_weighted_fes',schema_version=1,grid=grid.tolist(),free_energy=free.tolist(),density=pdf.tolist(),local_weight_effective_samples=local,block_profiles=profiles.tolist(),block_standard_error=(profiles.std(axis=0,ddof=1)/math.sqrt(blocks)).tolist(),reference_index=anchor,reference_coordinate=float(grid[anchor]),samples=len(x),sampled_cv_range=[float(x.min()),float(x.max())],weight_effective_samples=ess,grid_probability_mass=mass,settings=dict(lower=lower,upper=upper,points=points,bandwidth=bandwidth,kbt=kbt,periodic=periodic,blocks=blocks,cv_unit=cv_unit,energy_unit=energy_unit,time_unit=time_unit),warnings=warnings,scientifically_validated=False,
        scope='One-dimensional Gaussian KDE of the explicitly supplied log weights; periodic Gaussian images when requested. The declared CV measure is retained; no radial Jacobian, standard-state or binding correction is inferred. Block SE assumes independent block estimates, not established by this calculation. Weight ESS measures weight concentration only and does not correct time correlation.')

def from_colvar(path,*,cv_field,weight_field,start=None,stop=None,**settings):
    import numpy as np
    data=read_colvar(path);names=data['fields']
    if cv_field not in names or cv_field=='time' or weight_field is not None and (weight_field not in names or weight_field in {'time',cv_field}):raise ValueError('请选择明确且不同的 CV 与对数权重列；不要将偏置能直接当作对数权重')
    time=data['time'];mask=np.ones(len(time),dtype=bool)
    for limit,label in [(start,'起点'),(stop,'终点')]:
        if limit is not None and (isinstance(limit,bool) or not isinstance(limit,(int,float)) or not math.isfinite(limit)):raise ValueError('时间区间'+label+'无效')
    if start is not None:mask&=time>=start
    if stop is not None:mask&=time<=stop
    sample=data['values'][mask,names.index(cv_field)];weights=data['values'][mask,names.index(weight_field)] if weight_field is not None else np.zeros(len(sample));result=estimate(sample,weights,**settings);selected=time[mask]
    result.update(source=data['source'],source_sha256=data['sha256'],cv_field=cv_field,log_weight_field=weight_field,time_interval=[float(selected[0]),float(selected[-1])],input_settings=dict(cv_field=cv_field,weight_field=weight_field,start=start,stop=stop,**settings));return result
