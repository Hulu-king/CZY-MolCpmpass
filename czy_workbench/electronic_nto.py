"""Paired real TDA natural transition orbitals; no X-only approximation to full TD."""
import hashlib,math
from pathlib import Path
import numpy as np
LOADED_SHA256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

def array(value,shape,label):
    result=np.asarray(value)
    if result.shape!=shape or result.dtype.kind not in 'fi' or not np.isfinite(result).all():raise ValueError(label+'维度、实数类型或数值无效')
    return result.astype(float,copy=False)

def decompose(x,y,occupied,virtual,overlap,pairs):
    occupied=np.asarray(occupied);virtual=np.asarray(virtual)
    if occupied.ndim!=2 or virtual.ndim!=2 or occupied.shape[0]!=virtual.shape[0]:raise ValueError('NTO 参考轨道维度无效')
    nao,nocc=occupied.shape;nvir=virtual.shape[1];rank=min(nocc,nvir)
    if not 1<=nao<=150 or not nocc or not nvir or type(pairs)is not int or not 1<=pairs<=min(3,rank):raise ValueError('NTO 限150基函数、1–3对且不能超过占据/虚轨道配对数')
    occupied=array(occupied,(nao,nocc),'占据轨道');virtual=array(virtual,(nao,nvir),'虚轨道');overlap=array(overlap,(nao,nao),'AO 重叠矩阵');x=array(x,(nocc,nvir),'TDA X 振幅')
    y=np.asarray(y)
    if y.dtype.kind not in 'fi' or not np.isfinite(y).all() or np.linalg.norm(y)>1e-12:raise ValueError('NTO 当前只分析 Y=0 的真实 TDA，不忽略完整 TD 的去激发振幅')
    norm=float(np.linalg.norm(x))
    if abs(norm**2-.5)>1e-7:raise ValueError('TDA 振幅不符合闭壳层自旋适配归一化约定')
    coefficients=np.column_stack([occupied,virtual]);orth=float(np.max(np.abs(coefficients.T@overlap@coefficients-np.eye(nocc+nvir))))
    if orth>1e-7 or np.max(np.abs(overlap-overlap.T))>1e-10:raise ValueError('参考轨道未通过 AO 度量正交检查')
    normalized=x/norm;u,s,vh=np.linalg.svd(normalized,full_matrices=False)
    for j in range(rank):
        if u[np.argmax(np.abs(u[:,j])),j]<0:u[:,j]*=-1;vh[j,:]*=-1
    weights=s*s
    if weights[pairs-1]<1e-10:raise ValueError('所选NTO对权重接近零，请减少导出对数')
    reconstructed=(u*s)@vh;error=float(np.linalg.norm(normalized-reconstructed))
    if error>1e-10:raise ValueError('NTO 全配对重构未通过')
    hole=occupied@u[:,:pairs];particle=virtual@vh[:pairs,:].T
    return dict(kind='molcpmpass_tda_nto',schema_version=1,response_method='TDA',definition='SVD of normalized real spin-adapted restricted TDA X; Y=0. Weights sum to one for the orbital-pair representation, not electron populations.',occupied_orbitals=nocc,virtual_orbitals=nvir,basis_functions=nao,selected_pairs=pairs,weights=weights.tolist(),singular_values=s.tolist(),raw_x_squared_norm=norm**2,y_norm=float(np.linalg.norm(y)),normalized_x=normalized.tolist(),occupied_coefficients_ao=occupied.tolist(),virtual_coefficients_ao=virtual.tolist(),ao_overlap=overlap.tolist(),hole_coefficients_ao=hole.tolist(),particle_coefficients_ao=particle.tolist(),reference_ao_orthogonality_error=orth,full_svd_reconstruction_error=error,phase_convention='Largest absolute occupied-MO coefficient positive; hole and particle share the same sign change.',degeneracy_scope='Individual orbitals are not unique within degenerate singular-value subspaces. Global pair phase has no physical significance.',scientifically_validated=False,implementation_sha256=LOADED_SHA256,scope='Orbital-pair character of one real closed-shell gas-phase TDA state. No excited-state density, electron transfer count, state optimization, NTO orbital energies or photochemical kinetics.')

def validate(value,basis,states,fields):
    if not isinstance(value,dict) or value.get('kind')!='molcpmpass_tda_nto' or value.get('schema_version')!=1 or value.get('response_method')!='TDA' or value.get('scientifically_validated')is not False:raise ValueError('NTO 类型或适用性标志无效')
    nocc=value.get('occupied_orbitals');nvir=value.get('virtual_orbitals');pairs=value.get('selected_pairs');state=value.get('state')
    if any(type(v)is not int for v in [nocc,nvir,pairs,state]) or nocc+nvir!=basis or not 1<=basis<=150 or not 1<=state<=len(states) or not 1<=pairs<=min(3,nocc,nvir) or value.get('basis_functions')!=basis:raise ValueError('NTO 配对、基函数或激发态编号无效')
    if value.get('spin')!=states[state-1]['spin'] or isinstance(value.get('energy_ev'),bool) or not isinstance(value.get('energy_ev'),(int,float)) or not math.isfinite(value['energy_ev']) or abs(value['energy_ev']-states[state-1]['energy_ev'])>1e-9:raise ValueError('NTO 与所选激发态不一致')
    rank=min(nocc,nvir);weights=array(value.get('weights'),(rank,),'NTO 权重');singular=array(value.get('singular_values'),(rank,),'NTO 奇异值');x=array(value.get('normalized_x'),(nocc,nvir),'NTO X')
    if np.any(weights<0) or np.any(singular<0) or np.any(np.diff(weights)>1e-12) or abs(weights.sum()-1)>1e-8 or np.max(np.abs(weights-singular**2))>1e-9 or np.max(np.abs(np.linalg.svd(x,compute_uv=False)**2-weights))>1e-8:raise ValueError('NTO 权重与归一化振幅不一致')
    for key,target,tol in [('raw_x_squared_norm',.5,1e-7),('y_norm',0,1e-12),('reference_ao_orthogonality_error',0,1e-7),('full_svd_reconstruction_error',0,1e-10)]:
        v=value.get(key)
        if isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) or v<0 or abs(v-target)>tol:raise ValueError('NTO 诊断不符合计算约定')
    overlap=array(value.get('ao_overlap'),(basis,basis),'NTO AO度量');occupied=array(value.get('occupied_coefficients_ao'),(basis,nocc),'NTO参考占据轨道');virtual=array(value.get('virtual_coefficients_ao'),(basis,nvir),'NTO参考虚轨道');hole=array(value.get('hole_coefficients_ao'),(basis,pairs),'NTO空穴');particle=array(value.get('particle_coefficients_ao'),(basis,pairs),'NTO粒子');coeff=np.column_stack([occupied,virtual])
    if np.max(np.abs(overlap-overlap.T))>1e-10 or np.linalg.eigvalsh(overlap)[0]<=0 or np.max(np.abs(coeff.T@overlap@coeff-np.eye(basis)))>1e-7:raise ValueError('NTO 参考度量不一致')
    u=occupied.T@overlap@hole;v=virtual.T@overlap@particle
    if max(np.max(np.abs(u.T@u-np.eye(pairs))),np.max(np.abs(v.T@v-np.eye(pairs))),np.max(np.abs(x@v-u*singular[:pairs])),np.max(np.abs(x.T@u-v*singular[:pairs])))>1e-7 or weights[pairs-1]<1e-10:raise ValueError('NTO 轨道不是所记录跃迁矩阵的成对奇异向量')
    records=[f for f in fields if f.get('kind')=='nto']
    if len(records)!=2*pairs or len({(f.get('nto_pair'),f.get('nto_role')) for f in records})!=2*pairs:raise ValueError('NTO 三维体数据配对不完整')
    for f in records:
        pair=f.get('nto_pair')
        if type(pair)is not int or not 1<=pair<=pairs or f.get('nto_role') not in {'hole','particle'} or type(f.get('nto_state'))is not int or f['nto_state']!=state or isinstance(f.get('nto_weight'),bool) or f.get('nto_weight')!=weights[pair-1] or f.get('orbital_index_one_based')is not None:raise ValueError('NTO 体数据身份或权重不一致')
    return value

def compute(td,options):
    from pyscf.tools import cubegen
    from pyscf.data import nist
    mf=td._scf;opts=options['excited'];state=opts['nto_state'];x,y=td.xy[state-1];occ=np.asarray(mf.mo_occ);coeff=np.asarray(mf.mo_coeff)
    value=decompose(x,y,coeff[:,occ==2],coeff[:,occ==0],mf.get_ovlp(),opts['nto_pairs']);value.update(state=state,spin=opts['spin'],energy_ev=float(td.e[state-1])*nist.HARTREE2EV);records=[];n=options['fields']['grid'];margin=options['fields']['margin_bohr'];symbol='S' if opts['spin']=='singlet' else 'T'
    for pair in range(opts['nto_pairs']):
        for role,key in [('hole','hole_coefficients_ao'),('particle','particle_coefficients_ao')]:
            name=f'nto_s{state}_p{pair+1}_{role}.cube'
            if Path(name).exists():raise ValueError('NTO 体数据目标已存在')
            data=cubegen.orbital(mf.mol,name,np.asarray(value[key])[:,pair],nx=n,ny=n,nz=n,resolution=None,margin=margin)
            if not np.isfinite(data).all():raise ValueError('NTO 体网格非有限')
            axes=np.array([[float(v) for v in row.split()[1:4]] for row in Path(name).read_text().splitlines()[3:6]]);vol=abs(np.linalg.det(axes));records.append(dict(path=name,sha256=hashlib.sha256(Path(name).read_bytes()).hexdigest(),label=f'NTO {symbol}{state} · {pair+1} · {role} · w={value["weights"][pair]:.6f}',kind='nto',nto_state=state,nto_pair=pair+1,nto_role=role,nto_weight=value['weights'][pair],orbital_index_one_based=None,spin=opts['spin'],unit='bohr^-3/2',grid_shape=list(data.shape),coordinate_unit='bohr',margin_bohr=margin,min_value=float(data.min()),max_value=float(data.max()),integral_grid_rectangle=float(data.sum()*vol),squared_integral_grid_rectangle=float((data**2).sum()*vol),integral_scope='Finite grid diagnostic; NTO normalization is independently checked in the AO overlap metric.'))
    value['fields']=records;return value
