"""Bounded direct real singlet gas-phase response, with explicit eigen-residual checks."""
import hashlib,json
from pathlib import Path
import numpy as np
LOADED_SHA256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

def bounded_matrices(td, mf, working_memory_mb=128):
    """Use the original A/B kernel with smaller, instance-local XC batches.

    PySCF's get_ab sizes its grid batches from AO storage, whereas its later
    occupied/virtual products can be much larger. The batch target accounts
    for those products. It is not an OS limit or a bound on total process RSS.
    No quadrature points, weights, integrals or functional terms are omitted.
    The original mean field and its numerical integrator are not patched.
    """
    import copy

    if type(working_memory_mb) is not int or not 16 <= working_memory_mb <= 512:
        raise ValueError('响应积分临时数组预算无效')
    occupations = np.asarray(mf.mo_occ)
    if occupations.ndim != 1 or not np.all(np.isin(occupations, [0, 2])):
        raise ValueError('直接响应矩阵需要闭壳层整数占据轨道')
    nocc = int(np.count_nonzero(occupations == 2))
    nvir = int(np.count_nonzero(occupations == 0))
    dimension = nocc * nvir
    if not 1 <= dimension <= 1200 or getattr(td, 'frozen', None) is not None:
        raise ValueError('直接响应矩阵空间或冻结轨道未支持')
    record = {
        'algorithm': 'PySCF get_ab with bounded XC quadrature batches',
        'response_dimension': dimension,
        'working_array_target_mb': working_memory_mb,
        'grid_batches': 0,
        'largest_grid_batch_points': 0,
        'implementation_sha256': LOADED_SHA256,
        'scope': 'Same A/B integrals and quadrature; batch-size control only. '
                 'Working-array estimate is not a total-RSS or OS memory limit.',
    }
    if not hasattr(mf, '_numint'):
        a, b = td.get_ab()
        record['algorithm'] = 'Original PySCF get_ab; no XC quadrature'
        return a, b, record

    from pyscf.dft.numint import BLKSIZE

    integrator = copy.copy(mf._numint)
    bounded_reference = copy.copy(mf)
    bounded_reference._numint = integrator
    original_loop = integrator.block_loop
    xc_type = integrator._xc_type(mf.xc)
    components = {'LDA': 1, 'GGA': 4, 'MGGA': 5, 'HF': 1}.get(xc_type)
    if components is None or mf.do_nlc():
        raise ValueError('此直接响应积分路线未支持非局域相关或此泛函类型')
    nao = int(np.asarray(mf.mo_coeff).shape[0])
    # Include transition products, derivative temporaries and contraction copies.
    estimated_bytes_per_point = 8 * (8 * components * dimension
                                     + 4 * components * nao + components**2)
    points = working_memory_mb * 1024**2 // estimated_bytes_per_point
    batch_cap = max(BLKSIZE, (points // BLKSIZE) * BLKSIZE)
    record.update(xc_type=xc_type, grid_batch_cap_points=batch_cap,
                  estimated_transient_bytes_per_grid_point=estimated_bytes_per_point)

    def block_loop(mol, grids, nao=None, deriv=0, max_memory=2000,
                   non0tab=None, blksize=None, buf=None):
        effective_size = batch_cap if blksize is None else min(blksize, batch_cap)
        for block in original_loop(mol, grids, nao, deriv, max_memory,
                                   non0tab, effective_size, buf):
            record['grid_batches'] += 1
            record['largest_grid_batch_points'] = max(
                record['largest_grid_batch_points'], len(block[2]))
            yield block

    integrator.block_loop = block_loop
    a, b = td.get_ab(mf=bounded_reference)
    return a, b, record

def dense_solve(a,b,method,states,tolerance=1e-8):
    if isinstance(tolerance,bool) or not isinstance(tolerance,(int,float)) or not np.isfinite(tolerance) or not 1e-10<=tolerance<=1e-5:raise ValueError('响应残差阈值无效')
    a=np.asarray(a);b=np.asarray(b)
    if a.ndim!=2 or a.shape[0]!=a.shape[1] or a.shape!=b.shape or not 1<=a.shape[0]<=1200 or a.dtype.kind not in 'fi' or b.dtype.kind not in 'fi' or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError('直接响应矩阵维度或实数数据无效')
    n=len(a)
    if method not in {'TDA','TD'} or type(states)is not int or not 1<=states<=n:raise ValueError('直接响应方法或根数无效')
    if max(np.max(np.abs(a-a.T)),np.max(np.abs(b-b.T)))>1e-8:raise ValueError('响应 A/B 矩阵未通过对称性检查')
    if method=='TDA':
        roots,v=np.linalg.eigh(a);roots=roots[:states];x=v[:,:states]/np.sqrt(2.);y=np.zeros_like(x);minimum=None
    else:
        d,u=np.linalg.eigh(a-b);minimum=float(d[0])
        if minimum<=1e-8:raise ValueError('A−B 非正定；此实数稳定参考的直接 TD 路线不能继续')
        square=(u*np.sqrt(d))@u.T;inverse=(u/np.sqrt(d))@u.T;casida=square@(a+b)@square
        if np.max(np.abs(casida-casida.T))>1e-7:raise ValueError('Casida 矩阵对称性未通过')
        w,v=np.linalg.eigh((casida+casida.T)/2.);w=w[:states];v=v[:,:states]
        if np.any(w<=1e-12):raise ValueError('响应含非正或近零激发根，请检查参考态稳定性')
        roots=np.sqrt(w);plus=(square@v)/np.sqrt(roots)*np.sqrt(.5);minus=(inverse@v)*np.sqrt(roots)*np.sqrt(.5);x=(plus+minus)/2.;y=(plus-minus)/2.
    if np.any(roots<=1e-6):raise ValueError('响应含非正或近零激发根')
    residual=np.sqrt(np.sum((a@x+b@y-x*roots)**2,axis=0)+(np.sum((-b@x-a@y-y*roots)**2,axis=0) if method=='TD' else 0.))
    metric=x.T@x-y.T@y
    if np.max(residual)>tolerance or np.max(np.abs(metric-.5*np.eye(states)))>1e-8:raise ValueError('直接响应本征残差或自旋适配归一化未通过')
    return roots,x,y,dict(algorithm='dense real symmetric TDA' if method=='TDA' else 'dense Hermitian Casida transform of real gas-phase singlet A/B',iterative=False,converged=True,response_dimension=n,residual_tolerance_hartree=tolerance,residual_norms_hartree=residual.tolist(),normalization_max_error=float(np.max(np.abs(metric-.5*np.eye(states)))),minimum_a_minus_b_eigenvalue_hartree=minimum,implementation_sha256=LOADED_SHA256,scope='Bounded <=1200 occupied-virtual variables. Full TD includes X and Y; positive A-B and response roots required. Direct diagonalization is not iterative convergence or model-accuracy acceptance.')

def solve(td,mf,settings,options):
    opts=options['excited'];dimension=int(np.count_nonzero(mf.mo_occ)*np.count_nonzero(np.asarray(mf.mo_occ)==0));eligible=opts['spin']=='singlet' and options['solvent']['model']=='none' and dimension<=1200
    dense=opts['solver']=='dense' or opts['solver']=='auto' and eligible
    if dense:
        if not eligible:raise ValueError('直接响应当前限气相单重激发及1200个占据–虚轨道变量；溶剂/三重激发需迭代路线')
        print(json.dumps(dict(progress='response_matrix', method=opts['method'],
                              dimension=dimension)), flush=True)
        a, b, construction = bounded_matrices(td, mf)
        energies, x, y, record = dense_solve(
            a.reshape(dimension, dimension), b.reshape(dimension, dimension),
            opts['method'], opts['states'], opts['tolerance'])
        record['matrix_construction'] = construction
        nocc = int(np.count_nonzero(mf.mo_occ))
        nvir = len(mf.mo_occ) - nocc
        td.e = energies
        td.xy = [(x[:, i].reshape(nocc, nvir), y[:, i].reshape(nocc, nvir))
                 for i in range(len(energies))]
        td.converged = np.ones(len(energies), dtype=bool)
    else:
        energies,_=td.kernel();record=dict(algorithm='PySCF iterative response',iterative=True,requested_max_cycles=td.max_cycle,tolerance=td.conv_tol,returned_states=len(energies),state_convergence=np.asarray(td.converged).tolist(),converged=len(energies)==opts['states'] and bool(np.asarray(td.converged).all()),scope='Explicit iterative convergence flags; no dense residual checks inferred.')
    record.update(requested_solver=opts['solver'],method=opts['method'],spin=opts['spin']);Path('response_solver.json').write_text(json.dumps(record,indent=2)+'\n')
    if len(energies)!=opts['states'] or not np.asarray(td.converged).all():raise ValueError('激发态未全部收敛；求解器状态、原始日志和检查点已保留')
    return np.asarray(energies),record

def validate_excited(data):
    value=data.get('excited_states');fields=data.get('fields',[])
    if value is None:
        if any(f['kind']=='nto' for f in fields):raise ValueError('NTO体数据缺少激发态来源')
        return
    if not isinstance(value,dict) or value.get('method') not in {'TDA','TD'} or data.get('multiplicity')!=1 or value.get('reference')!=data.get('method') or data.get('calculation',{}).get('task')!='excited':raise ValueError('垂直激发来源或方法不一致')
    rows=value.get('states')
    if not isinstance(rows,list) or not 1<=len(rows)<=30:raise ValueError('垂直激发态数无效')
    conversion=value.get('energy_conversion_hartree_ev',27.21138602);photon=value.get('photon_conversion_ev_nm',1239.8419739640717)
    if any(isinstance(v,bool) or not isinstance(v,(int,float)) or not np.isfinite(v) for v in [conversion,photon]) or abs(conversion/27.211386245988-1)>1e-6 or abs(photon/1239.8419843320026-1)>1e-6:raise ValueError('激发态单位换算常数无效')
    for i,row in enumerate(rows,1):
        if not isinstance(row,dict) or row.get('state')!=i or type(row.get('state'))is not int or row.get('converged')is not True or row.get('spin') not in {'singlet','triplet'}:raise ValueError('激发态编号、自旋或收敛状态无效')
        energy,ev,wavelength,f=[row.get(k) for k in ['excitation_hartree','energy_ev','wavelength_nm','oscillator_strength_length']];dipole=np.asarray(row.get('transition_dipole_au'))
        if any(isinstance(v,bool) or not isinstance(v,(int,float)) or not np.isfinite(v) for v in [energy,ev,wavelength,f]) or min(energy,ev,wavelength)<=0 or f<0 or dipole.shape!=(3,) or dipole.dtype.kind not in 'fi' or not np.isfinite(dipole).all():raise ValueError('激发态能量、跃迁偶极或振子强度无效')
        if abs(ev-energy*conversion)>1e-7 or abs(wavelength-photon/ev)>1e-6 or abs(f-2/3*energy*float(dipole@dipole))>1e-7:raise ValueError('激发态单位或长度规范振子强度不一致')
    solver=value.get('solver')
    if solver is not None:
        if not isinstance(solver,dict) or solver.get('converged')is not True or type(solver.get('iterative'))is not bool or solver.get('method')!=value['method']:raise ValueError('激发态求解证据无效')
        if solver['iterative']:
            if solver.get('state_convergence')!=[True]*len(rows) or solver.get('returned_states')!=len(rows):raise ValueError('迭代激发态收敛证据不一致')
        else:
            residual=np.asarray(solver.get('residual_norms_hartree'));tol=solver.get('residual_tolerance_hartree');normalization=solver.get('normalization_max_error')
            if residual.shape!=(len(rows),) or residual.dtype.kind not in 'fi' or not np.isfinite(residual).all() or isinstance(tol,bool) or not isinstance(tol,(int,float)) or not 1e-10<=tol<=1e-5 or np.any(residual<0) or np.any(residual>tol) or isinstance(normalization,bool) or not isinstance(normalization,(int,float)) or not np.isfinite(normalization) or not 0<=normalization<=1e-8:raise ValueError('直接响应残差或归一化未通过')
    nto=value.get('nto')
    if nto is not None:
        if value['method']!='TDA' or value.get('solvent_response')!='vacuum':raise ValueError('NTO当前不投影完整TD或溶剂激发')
        try:from .electronic_nto import validate
        except ImportError:from electronic_nto import validate
        validate(nto,data['basis_functions'],rows,fields)
    elif any(f['kind']=='nto' for f in fields):raise ValueError('NTO体数据缺少对应分析')
