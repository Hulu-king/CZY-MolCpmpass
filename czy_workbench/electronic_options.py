"""Strict scientific options shared by input generation and electronic workers."""
import math

TASKS = {'sp', 'opt', 'freq', 'optfreq', 'excited', 'scan', 'neb', 'irc', 'ts'}

def number(value, lower, upper, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not lower <= value <= upper:
        raise ValueError(name+'超出允许范围')
    return float(value)

def integer(value, lower, upper, name):
    if type(value) is not int or not lower <= value <= upper:
        raise ValueError(name+'超出允许范围')
    return value


def normalize_scan(raw, atom_count):
    """Normalize one to three B/A/D axes without silently dropping an axis."""
    if not isinstance(raw, dict):
        raise ValueError('势能扫描需要明确坐标和范围')
    multidimensional = 'axes' in raw
    if multidimensional:
        if set(raw) - {'axes', 'traversal'} or raw.get('traversal', 'serpentine') != 'serpentine':
            raise ValueError('多维扫描须明确坐标轴并使用连续蛇形遍历，不能混用单轴字段')
        axes = raw['axes']
        if not isinstance(axes, list) or not 1 <= len(axes) <= 3:
            raise ValueError('扫描需要一至三个明确的坐标轴')
    else:
        axes = [raw]
    result = []
    seen = set()
    total = 1
    for axis in axes:
        if not isinstance(axis, dict) or set(axis) - {'kind', 'atom_indices', 'start', 'stop', 'points', 'path'}:
            raise ValueError('扫描坐标含未知字段，未忽略任何扫描维度')
        kind = axis.get('kind')
        indices = axis.get('atom_indices', [])
        if (not isinstance(kind, str) or kind not in {'B', 'A', 'D'} or not isinstance(indices, list)
                or any(type(i) is not int for i in indices)
                or len(indices) != {'B': 2, 'A': 3, 'D': 4}[kind] or len(set(indices)) != len(indices)):
            raise ValueError('扫描坐标定义无效')
        for index in indices:
            integer(index, 0, atom_count - 1, '扫描原子索引')
        key = (kind, min(tuple(indices), tuple(reversed(indices))))
        if key in seen:
            raise ValueError('扫描坐标轴重复，包括相反的原子顺序')
        seen.add(key)
        lower, upper = {'B': (.2, 20.), 'A': (.1, 179.9), 'D': (-180., 180.)}[kind]
        start = number(axis.get('start'), lower, upper, '扫描起点')
        stop = number(axis.get('stop'), lower, upper, '扫描终点')
        path = axis.get('path', 'linear')
        if path not in ('linear', 'shortest') or path == 'shortest' and kind != 'D':
            raise ValueError('最短角路径仅用于二面角；其他坐标使用线性范围')
        span = (stop - start + 180.) % 360. - 180. if path == 'shortest' else stop - start
        if abs(span) < 1e-8:
            raise ValueError('扫描起点与终点相同')
        points = integer(axis.get('points', 9), 2, 81, '扫描点数')
        total *= points
        normalized = dict(kind=kind, atom_indices=list(indices), start=start, stop=stop, points=points)
        if 'path' in axis:
            normalized['path'] = path
        result.append(normalized)
    if total > 81:
        raise ValueError('扫描网格总点数超过 81，请减少各轴点数')
    return dict(axes=result, traversal='serpentine') if multidimensional else result[0]


def scan_axes(scan):
    return scan['axes'] if 'axes' in scan else [scan]


def scan_schedule(scan):
    """Visit adjacent grid nodes and retain continuous and wrapped angles."""
    axes = scan_axes(scan)
    indices = [()]
    for axis in reversed(axes):
        indices = [(i,) + tail for i in range(axis['points'])
                   for tail in (indices if i % 2 == 0 else list(reversed(indices)))]
    schedule = []
    for node in indices:
        values = []
        targets = []
        for index, axis in zip(node, axes):
            span = axis['stop'] - axis['start']
            if axis.get('path') == 'shortest':
                span = (span + 180.) % 360. - 180.
            value = axis['start'] + span * index / (axis['points'] - 1)
            values.append(value)
            targets.append((value + 180.) % 360. - 180. if axis['kind'] == 'D' else value)
        schedule.append(dict(grid_indices=list(node), axis_values=values, targets=targets))
    return schedule


def validate_scan_constraints(scan, constraints, frozen, atom_count):
    """Reject impossible shared scopes before an electronic calculation starts."""
    try:
        from .molecular_geometry import normalize_constraints
    except ImportError:
        from molecular_geometry import normalize_constraints
    if (not isinstance(frozen, list) or any(type(i) is not int or not 0 <= i < atom_count for i in frozen)
            or len(set(frozen)) != len(frozen)):
        raise ValueError('冻结索引无效')
    if not isinstance(constraints, list):
        raise ValueError('内坐标约束格式无效')
    rows = []
    for row in constraints:
        if not isinstance(row, dict) or not isinstance(row.get('atom_indices'), list):
            raise ValueError('内坐标约束格式无效')
        indices = row['atom_indices']
        if any(type(i) is not int or not 0 <= i < atom_count for i in indices):
            raise ValueError('内坐标约束索引无效')
        rows.append(dict(kind=row.get('kind'), atom_ids=[str(i) for i in indices], target=row.get('target')))
    rows = normalize_constraints(rows, [str(i) for i in range(atom_count)])
    axes = scan_axes(scan)
    if len(rows) + len(axes) > 32:
        raise ValueError('固定与扫描内坐标合计不能超过 32 项')
    fixed = {(row['kind'], min(tuple(row['atom_ids']), tuple(reversed(row['atom_ids'])))) for row in rows}
    for axis in axes:
        indices = [str(i) for i in axis['atom_indices']]
        if (axis['kind'], min(tuple(indices), tuple(reversed(indices)))) in fixed:
            raise ValueError('扫描坐标已作为固定内坐标约束存在，请先明确移除该重复约束')
        if all(i in frozen for i in axis['atom_indices']):
            raise ValueError('扫描坐标涉及的全部原子均已冻结，不能改变该坐标')

def normalize_options(settings, atom_count):
    task = settings.get('task', 'sp')
    if task not in TASKS:raise ValueError('量化任务类型未支持')
    grid=settings.get('dft_grid_level')
    if grid is not None:integer(grid,1,7,'DFT 原子积分网格等级')
    solvent = settings.get('solvent', {})
    if not isinstance(solvent, dict):raise ValueError('溶剂设置格式无效')
    model = solvent.get('model', 'none')
    if model not in {'none', 'IEF-PCM', 'C-PCM'}:raise ValueError('未支持此连续介质模型')
    solvent = dict(model=model, epsilon=number(solvent.get('epsilon', 78.3553), 1., 1000., '静态介电常数'),
        optical_epsilon=number(solvent.get('optical_epsilon', 1.78), 1., 100., '光学介电常数'),
        surface_order=integer(solvent.get('surface_order', 29), 3, 41, '溶剂表面阶数'))
    if solvent['surface_order'] not in {3,5,7,9,11,13,15,17,19,21,23,25,27,29,31,35,41}:raise ValueError('溶剂表面阶数未支持')
    if model != 'none' and solvent['optical_epsilon'] > solvent['epsilon']:raise ValueError('光学介电常数不能大于静态介电常数')
    stability=settings.get('stability',{})
    if not isinstance(stability,dict):raise ValueError('SCF 稳定性设置格式无效')
    stability=dict(mode=stability.get('mode','none'),tolerance=number(stability.get('tolerance',1e-7),1e-10,1e-3,'稳定性本征求解阈值'),nroots=integer(stability.get('nroots',3),1,10,'稳定性求解根数'))
    if stability['mode'] not in {'none','internal','internal_external'}:raise ValueError('SCF 稳定性模式未支持')
    if stability['mode']!='none':
        if model!='none':raise ValueError('此 SCF 稳定性路线尚未核验连续介质响应，请使用明确的气相参考')
        if settings.get('multiplicity')!=1:raise ValueError('此 SCF 稳定性路线当前需要闭壳层单重态 RHF/RKS 参考')
    excited = settings.get('excited', {})
    if not isinstance(excited, dict):raise ValueError('激发态设置格式无效')
    if set(excited)-{'method','spin','states','solver','tolerance','max_cycles','nto','nto_state','nto_pairs'}:raise ValueError('激发态设置含未支持的字段')
    excited = dict(method=excited.get('method','TDA'), spin=excited.get('spin','singlet'),
        states=integer(excited.get('states',3),1,30,'激发态数'),solver=excited.get('solver','auto'),tolerance=number(excited.get('tolerance',1e-8),1e-10,1e-5,'响应残差阈值'),max_cycles=integer(excited.get('max_cycles',100),1,500,'响应迭代上限'),nto=excited.get('nto',False),nto_state=integer(excited.get('nto_state',1),1,30,'NTO激发态编号'),nto_pairs=integer(excited.get('nto_pairs',1),1,3,'NTO配对数'))
    if excited['method'] not in {'TDA','TD'} or excited['spin'] not in {'singlet','triplet'}:raise ValueError('激发态方法或自旋类型未支持')
    if excited['solver'] not in {'auto','dense','iterative'} or type(excited['nto'])is not bool:raise ValueError('响应求解器或NTO开关无效')
    if excited['nto'] and (excited['method']!='TDA' or model!='none' or excited['nto_state']>excited['states']):raise ValueError('NTO当前限气相TDA和已请求的态编号，不忽略完整TD的去激发振幅')
    if excited['nto'] and task!='excited':raise ValueError('NTO设置需要明确选择垂直激发任务，其他任务不会静默忽略')
    if task=='excited' and excited['solver']=='dense' and (model!='none' or excited['spin']!='singlet'):raise ValueError('直接响应当前仅核验气相单重激发')
    if task == 'excited' and settings.get('multiplicity') != 1:raise ValueError('当前垂直激发路线需要闭壳层单重态参考；开壳层激发需独立核验')
    fields = settings.get('fields', {})
    if not isinstance(fields, dict):raise ValueError('体数据设置格式无效')
    kinds = fields.get('kinds', [])
    if not isinstance(kinds,list) or any(not isinstance(k,str) for k in kinds) or len(set(kinds)) != len(kinds) or any(k not in {'density','homo','lumo','orbital','esp'} for k in kinds):raise ValueError('体数据类型无效')
    indices = fields.get('orbital_indices', [])
    if not isinstance(indices,list) or len(indices)>12 or any(type(i)is not int for i in indices) or len(set(indices)) != len(indices):raise ValueError('轨道序号格式无效')
    for value in indices:integer(value,1,300,'轨道序号')
    if 'orbital' in kinds and not indices:raise ValueError('请填写从 1 开始的轨道序号')
    spin = fields.get('spin','alpha')
    if spin not in {'alpha','beta'}:raise ValueError('轨道自旋通道无效')
    fields = dict(kinds=kinds,orbital_indices=indices,spin=spin,
        grid=integer(fields.get('grid',48),20,100,'各轴网格点数'),
        margin_bohr=number(fields.get('margin_bohr',5.),2.,12.,'网格边距'))
    if task=='excited' and excited['nto'] and (len(indices)+len(kinds)+2*excited['nto_pairs'])*fields['grid']**3*14>256*1024**2:raise ValueError('预计体数据超出256MiB来源副本上限，请减少轨道或降低网格')
    scan = None
    if task == 'scan':
        scan = normalize_scan(settings.get('scan'), atom_count)
        if fields['kinds']:raise ValueError('扫描暂不批量生成体网格；请选取扫描结构后单独计算体数据')
    neb=None
    if task=='neb':
        raw=settings.get('neb',{})
        if not isinstance(raw,dict):raise ValueError('NEB 参数格式无效')
        if settings.get('internal_constraints') or fields['kinds']:raise ValueError('当前 NEB 路线不混用内坐标约束或批量体数据')
        climb=raw.get('climb',True)
        if type(climb)is not bool:raise ValueError('攀爬图像设置无效')
        neb=dict(images=integer(raw.get('images',7),3,15,'NEB 总图像数'),
            steps=integer(raw.get('steps',300),1,2000,'NEB 迭代步数'),climb=climb,
            spring_ev_per_angstrom2=number(raw.get('spring_ev_per_angstrom2',.1),.001,10.,'NEB 弹簧常数'),
            force_tolerance_ev_per_angstrom=number(raw.get('force_tolerance_ev_per_angstrom',.05),.0001,1.,'NEB 力阈值'))
    irc=None
    if task=='irc':
        raw=settings.get('irc',{})
        if not isinstance(raw,dict):raise ValueError('IRC 参数格式无效')
        if settings.get('internal_constraints') or fields['kinds']:raise ValueError('当前完整 IRC 路线不混用内坐标约束或体数据')
        irc=dict(step_sqrt_amu_angstrom=number(raw.get('step_sqrt_amu_angstrom',.03),.0001,.2,'IRC 质量加权步长'),
            initial_displacement_sqrt_amu_angstrom=number(raw.get('initial_displacement_sqrt_amu_angstrom',.03),.0001,.2,'IRC 起始位移'),
            steps=integer(raw.get('steps',300),1,2000,'IRC 每侧步数'),
            gradient_tolerance_hartree_per_bohr=number(raw.get('gradient_tolerance_hartree_per_bohr',4.5e-4),1e-6,.002,'IRC 末端梯度阈值'))
    ts=None
    if task=='ts':
        raw=settings.get('ts',{})
        if not isinstance(raw,dict):raise ValueError('局部鞍点优化参数格式无效')
        if atom_count>20 or settings.get('internal_constraints') or fields['kinds'] or model!='none' or settings.get('multiplicity')!=1:raise ValueError('当前局部鞍点路线限 2–20 原子气相闭壳层，不混用约束或体数据')
        if atom_count<2 or stability['mode']!='internal_external':raise ValueError('局部鞍点路线需要明确启用内部与外部 SCF 稳定性检查')
        ts=dict(max_steps=integer(raw.get('max_steps',80),1,300,'鞍点优化步数'),trust_bohr=number(raw.get('trust_bohr',.1),.001,.5,'初始鞍点步长 / Bohr'),max_trust_bohr=number(raw.get('max_trust_bohr',.3),.001,.5,'最大鞍点步长 / Bohr'),gradient_tolerance=number(raw.get('gradient_tolerance',1e-5),1e-7,1e-4,'鞍点梯度阈值 / Eh·Bohr⁻¹'))
        if ts['trust_bohr']>ts['max_trust_bohr']:raise ValueError('初始鞍点步长不能大于最大步长')
    return dict(solvent=solvent,excited=excited,fields=fields,scan=scan,neb=neb,irc=irc,stability=stability,ts=ts,dft_grid_level=grid)
