"""Consistency checks at the native scientific-result ingestion boundary."""
import hashlib
import json
import math,re
from pathlib import Path

def validate_result(data,electrons):
    if data.get('engine')=='CP2K':return validate_cp2k_result(data)
    def scalar(value,label):
        if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value):raise ValueError(label+'不是有限数值')
        return float(value)
    def vector(value,size,label):
        if not isinstance(value,list) or len(value)!=size:raise ValueError(label+'维度不匹配')
        return [scalar(v,label) for v in value]
    def matrix(value,rows,label):
        if not isinstance(value,list) or len(value)!=rows:raise ValueError(label+'原子数不匹配')
        for row in value:vector(row,3,label)
    def boolean(value,label):
        if type(value)is not bool:raise ValueError(label+'必须是明确布尔状态')
    count=len(data['atoms']);basis=data['basis_functions']
    if data.get('scf_stability') is not None:
        try:from .electronic_stability import validate
        except ImportError:from electronic_stability import validate
        validate(data['scf_stability'],data['energy_hartree'])
    if type(basis)is not int or not 1<=basis<=300:raise ValueError('基函数数目无效')
    for name in ['normal','scf_converged','optimized','stationary_geometry']:boolean(data[name],name)
    if 'scf_failed' in data:boolean(data['scf_failed'],'scf_failed')
    if data.get('scf_failed') and data['scf_converged'] or data['normal'] and not data['scf_converged']:raise ValueError('SCF 状态标志互相矛盾')
    ids=data.get('atom_ids')
    if not isinstance(ids,list) or len(ids)!=count or any(not isinstance(i,str) or not i or len(i)>128 for i in ids) or len(set(ids))!=count:raise ValueError('原生量化原子身份无效')
    energies=data['energies']
    if not isinstance(energies,list) or not energies:raise ValueError('原生量化能量序列为空')
    for e in energies:scalar(e,'能量')
    if abs(scalar(data['energy_hartree'],'末能量')-energies[-1])>1e-8:raise ValueError('末能量与能量序列不一致')
    for atom in data['atoms']:
        for key in ['x','y','z']:scalar(atom[key],'坐标')
    if 'masses_amu' in data:
        if any(x<=0 for x in vector(data['masses_amu'],count,'原子质量')):raise ValueError('原子质量无效')
    if 'isotope_numbers' in data:
        values=data['isotope_numbers']
        if not isinstance(values,list) or len(values)!=count or any(type(x)is not int or not 0<=x<=300 for x in values) or values!=[a.get('isotope',0) for a in data['atoms']]:raise ValueError('核素记录与原子顺序不一致')
    if 'dipole' in data:
        dipole=data['dipole'];values=vector(dipole.get('vector_debye'),3,'偶极矩');vector(dipole.get('origin_angstrom'),3,'偶极矩原点')
        if abs(math.sqrt(sum(x*x for x in values))-scalar(dipole.get('magnitude_debye'),'偶极矩模长'))>1e-7:raise ValueError('偶极矩矢量与模长不一致')
    gradient=data.get('gradient_hartree_per_bohr');matrix(gradient,count,'原子梯度')
    if data['stationary_geometry'] and max(abs(x) for row in gradient for x in row)>4.5e-4*1.001:raise ValueError('驻点标志与完整梯度阈值不一致')
    charges=vector(data['mulliken_charges_e'],count,'Mulliken 电荷')
    if abs(sum(charges)-data['charge'])>1e-5:raise ValueError('Mulliken 电荷和与总电荷不一致')
    channels=data['orbitals']
    if not isinstance(channels,list) or len(channels) not in {1,2}:raise ValueError('轨道自旋通道无效')
    occupations=[]
    for row in channels:
        if not isinstance(row,dict):raise ValueError('轨道通道记录格式无效')
        if row.get('energy_unit')!='hartree':raise ValueError('轨道能量单位无效')
        vector(row.get('energies'),basis,'轨道能量');occ=vector(row.get('occupations'),basis,'轨道占据')
        if any(v < -1e-8 or v > (2. if len(channels)==1 else 1.)+1e-8 for v in occ):raise ValueError('轨道占据数无效')
        occupations.extend(occ)
    if abs(sum(occupations)-electrons)>1e-5:raise ValueError('轨道占据和与电子数不一致')
    modes=data['normal_modes'];frequencies=data['frequencies']
    if not isinstance(modes,list) or not isinstance(frequencies,list) or len(modes)!=len(frequencies):raise ValueError('正常模式与频率数量不一致')
    for frequency,mode in zip(frequencies,modes):
        if not isinstance(mode,dict):raise ValueError('正常模式记录格式无效')
        scalar(frequency,'频率');matrix(mode.get('displacements'),count,'正常模式位移')
        if abs(scalar(mode.get('frequency_cm1'),'模式频率')-frequency)>1e-5 or scalar(mode.get('reduced_mass_amu'),'模式约化质量')<=0:raise ValueError('正常模式频率或约化质量不一致')
    if data['optimized'] and (not isinstance(data.get('optimization'),dict) or data['optimization'].get('converged')is not True):raise ValueError('优化标志缺少对应的收敛证据')
    fields=data.get('fields',[])
    if not isinstance(fields,list) or len(fields)>22:raise ValueError('体数据记录无效')
    names=set()
    for field in fields:
        if not isinstance(field,dict):raise ValueError('体数据记录格式无效')
        name=field.get('path');kind=field.get('kind');unit={'density':'electron/bohr^3','orbital':'bohr^-3/2','nto':'bohr^-3/2','esp':'hartree/e'}.get(kind)
        if not isinstance(name,str) or Path(name).name!=name or not name.endswith('.cube') or name in names:raise ValueError('体数据文件名无效或重复')
        names.add(name)
        if unit is None or field.get('unit')!=unit or field.get('coordinate_unit')!='bohr':raise ValueError('体数据物理量或单位不一致')
        if not isinstance(field.get('sha256'),str) or not re.fullmatch('[0-9a-f]{64}',field['sha256']):raise ValueError('体数据指纹无效')
        shape=field.get('grid_shape')
        if not isinstance(shape,list) or len(shape)!=3 or any(type(n)is not int or not 20<=n<=100 for n in shape):raise ValueError('体数据网格维度无效')
    if data.get('scan') is not None:
        try:from .electronic_paths import validate_scan_report
        except ImportError:from electronic_paths import validate_scan_report
        validate_scan_report(data)
    try:from .electronic_response import validate_excited
    except ImportError:from electronic_response import validate_excited
    validate_excited(data)
    path=data.get('path')
    if path is not None:
        if not isinstance(path,dict):raise ValueError('路径记录格式无效')
        boolean(path.get('converged'),'路径收敛状态');frames=path.get('frames')
        if path.get('energy_unit')!='eV' or path.get('coordinate_unit')!='angstrom' or path.get('gradient_unit')!='eV/angstrom':raise ValueError('NEB 路径单位不一致')
        if not isinstance(frames,list) or not 3<=len(frames)<=15:raise ValueError('NEB 图像数无效')
        for frame in frames:
            if not isinstance(frame,dict):raise ValueError('路径图像记录格式无效')
            if frame.get('atom_ids')!=ids or len(frame.get('atoms',[]))!=count:raise ValueError('路径图像原子身份不一致')
            matrix([[a[k] for k in ('x','y','z')] for a in frame['atoms']],count,'路径坐标');scalar(frame.get('energy_hartree'),'路径能量')
        highest=path.get('highest_image')
        if type(highest)is not int or not 1<=highest<len(frames)-1 or abs(frames[highest]['energy_hartree']-data['energy_hartree'])>1e-7:raise ValueError('NEB 最高图像与当前波函数能量不一致')
    irc=data.get('irc')
    if irc is not None:
        if not isinstance(irc,dict) or not isinstance(irc.get('branches'),list) or not 1<=len(irc['branches'])<=2:raise ValueError('IRC 分支记录无效')
        boolean(irc.get('complete'),'IRC 完成状态')
        for branch in irc['branches']:
            if not isinstance(branch,dict):raise ValueError('IRC 分支格式无效')
            boolean(branch.get('converged'),'IRC 分支状态');points=branch.get('points')
            if not isinstance(points,list) or not 1<=len(points)<=2001:raise ValueError('IRC 图像数无效')
            previous=None
            for point in points:
                if not isinstance(point,dict):raise ValueError('IRC 图像格式无效')
                matrix(point.get('coordinates_angstrom'),count,'IRC 坐标');energy=scalar(point.get('energy_hartree'),'IRC 能量')
                if previous is not None and energy>=previous:raise ValueError('IRC 下降路径存在未说明的能量上升')
                previous=energy
        if irc['complete'] and (len(irc['branches'])!=2 or not all(b['converged'] for b in irc['branches'])):raise ValueError('IRC 完成状态与分支状态不一致')
    saddle=data.get('saddle_optimization')
    if saddle is not None:
        if not isinstance(saddle,dict) or saddle.get('kind')!='molcpmpass_saddle_optimization' or saddle.get('schema_version')!=1 or saddle.get('converged')is not True or saddle.get('final_hessian_first_order_verified')is not True:raise ValueError('鞍点收敛或 Hessian 分类证据无效')
        scalar(saddle.get('energy_hartree'),'鞍点能量');matrix(saddle.get('coordinates_bohr'),count,'鞍点坐标')
        if abs(saddle['energy_hartree']-data['energy_hartree'])>1e-7 or saddle.get('final_frequencies_cm1')!=frequencies:raise ValueError('鞍点与最终波函数/振动记录不一致')
        negative=[v for v in frequencies if v<0]
        if not data['stationary_geometry'] or len(negative)!=1 or negative[0]>=-20 or any(0<=v<=20 for v in frequencies) or data.get('scf_stability',{}).get('requested_checks_passed')is not True:raise ValueError('一阶鞍点需要完整驻点、稳定参考态、一个明确虚频及其余正频率')
        tolerance=scalar(saddle.get('settings',{}).get('gradient_tolerance_hartree_bohr'),'鞍点梯度阈值')
        if not 1e-7<=tolerance<=1e-4 or max(abs(v) for row in gradient for v in row)>tolerance*1.01 or scalar(saddle.get('max_gradient_hartree_bohr'),'鞍点梯度')>tolerance*1.01:raise ValueError('鞍点梯度未满足指定阈值')
        for atom,point in zip(data['atoms'],saddle['coordinates_bohr']):
            if max(abs(atom[k]-point[j]*.52917721092) for j,k in enumerate(['x','y','z']))>1e-5:raise ValueError('鞍点坐标与结果结构不一致')
        trajectory=saddle.get('trajectory')
        if not isinstance(trajectory,list) or not 1<=len(trajectory)<=301:raise ValueError('鞍点迭代轨迹无效')
        for row in trajectory:
            if not isinstance(row,dict):raise ValueError('鞍点迭代图像无效')
            matrix(row.get('coordinates_bohr'),count,'鞍点迭代坐标');scalar(row.get('energy_hartree'),'鞍点迭代能量')
        if trajectory[-1]['coordinates_bohr']!=saddle['coordinates_bohr'] or abs(trajectory[-1]['energy_hartree']-saddle['energy_hartree'])>1e-8:raise ValueError('鞍点迭代末图像与已接受结果不一致')
    return data


def validate_initial_geometry_preparation(record, source, ids, rows, frozen_ids):
    """Check a geometry-only starting guess separately from physical energy."""
    try:
        from .molecular_constraints import projected_gradient_norm
        from .molecular_geometry import constraint_observations, angular_difference
    except ImportError:
        from czy_workbench.molecular_constraints import projected_gradient_norm
        from czy_workbench.molecular_geometry import constraint_observations, angular_difference

    def finite(value):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError('初猜整理记录含非有限数值')
        return value

    if (not isinstance(record, dict) or record.get('kind') != 'closest_feasible_cartesian_start'
            or record.get('coordinate_unit') != 'angstrom' or record.get('physical_energy_included') is not False
            or record.get('source_coordinates_angstrom') != source):
        raise ValueError('初猜整理的来源、单位或物理能量声明不一致')
    for row in record['source_coordinates_angstrom']:
        for value in row:finite(value)
    prepared = record.get('prepared_coordinates_angstrom')
    if not isinstance(prepared, list) or len(prepared) != len(ids) or any(not isinstance(row, list) or len(row) != 3 for row in prepared):
        raise ValueError('初猜整理坐标维度无效')
    for row in prepared:
        for value in row:finite(value)
    if any(prepared[i] != source[i] for i, identity in enumerate(ids) if identity in frozen_ids):
        raise ValueError('初猜整理改变了原始冻结坐标')
    optimization = record.get('optimization')
    if (not isinstance(optimization, dict) or optimization.get('converged') is not True
            or optimization.get('solver_success') is not True or optimization.get('constraints_satisfied') is not True
            or optimization.get('energy_unit') != 'angstrom^2' or optimization.get('gradient_unit') != 'angstrom^2/angstrom'
            or optimization.get('projected_gradient_tolerance') != 1e-8 or optimization.get('penalty_energy_used') is not False):
        raise ValueError('初猜整理缺少独立的几何目标与收敛证据')
    observed = constraint_observations(prepared, ids, rows)
    recorded = optimization.get('constraint_observations')
    if not all(row['satisfied'] for row in observed) or not isinstance(recorded, list) or len(recorded) != len(observed):
        raise ValueError('初猜整理未满足原始内坐标约束')
    for actual, expected in zip(recorded, observed):
        if not isinstance(actual, dict) or any(actual.get(key) != expected[key] for key in ['kind', 'atom_ids', 'unit', 'tolerance', 'satisfied']):
            raise ValueError('初猜整理内坐标身份、单位或门槛不一致')
        for key in ['target', 'value', 'residual']:
            difference = (angular_difference(finite(actual.get(key)), expected[key]) if expected['kind'] == 'D'
                          else finite(actual.get(key)) - expected[key])
            if abs(difference) > 1e-7:
                raise ValueError('初猜整理记录与实际内坐标不一致')
    displacement = [[finite(value) - finite(start) for value, start in zip(row, before)]
                    for row, before in zip(prepared, source)]
    objective = .5 * sum(value ** 2 for row in displacement for value in row)
    projected = projected_gradient_norm(prepared, ids, rows, frozen_ids, displacement)
    if (abs(finite(optimization.get('energy_value')) - objective) > 1e-10
            or abs(finite(optimization.get('max_projected_gradient')) - projected) > 1e-10
            or projected > 1e-8):
        raise ValueError('初猜整理的位移目标或投影梯度与坐标不一致')


def validate_slsqp_state(optimization):
    """Check SLSQP's native status independently of physical convergence.

    A successful solver may still fail the physical acceptance checks.
    Historical results from other solvers retain their own status semantics.
    """
    if optimization.get('solver') != 'SciPy SLSQP':
        return
    status = optimization.get('solver_status')
    success = optimization.get('solver_success')
    if type(status) is not int or type(success) is not bool or success != (status == 0):
        raise ValueError('SLSQP 状态代码与成功标志不一致')


def validate_cp2k_result(data):
    """Check the declared CP2K energy/force result without inventing orbitals."""
    try:
        from .molecular_quantum import validate_state, build_input
        from .molecular_geometry import normalize_constraints, constraint_observations, angular_difference
        from .molecular_constraints import projected_gradient_norm
    except ImportError:
        from czy_workbench.molecular_quantum import validate_state, build_input
        from czy_workbench.molecular_geometry import normalize_constraints, constraint_observations, angular_difference
        from czy_workbench.molecular_constraints import projected_gradient_norm
    bohr = .52917720859

    def finite(value):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError('CP2K 结果含非有限数值')
        return value

    if (data.get('kind') != 'molcpmpass_electronic_result' or data.get('schema_version') != 1
            or data.get('engine') != 'CP2K' or data.get('cp2k_version') != 'CP2K version 2026.2'):
        raise ValueError('CP2K 结果版本或计算引擎无效')
    for key, unit in [('energy_unit', 'hartree'), ('coordinate_unit', 'angstrom'), ('frequency_unit', 'cm^-1')]:
        if data.get(key) != unit:
            raise ValueError('CP2K 结果单位无效')
    if data.get('bohr_angstrom') != bohr:
        raise ValueError('CP2K Bohr 换算常数与核验版本不一致')
    for key in ['normal', 'scf_converged', 'optimized', 'stationary_geometry']:
        if type(data.get(key)) is not bool:
            raise ValueError('CP2K 结果缺少明确的计算状态')
    if not data['normal'] or not data['scf_converged']:
        raise ValueError('CP2K 结果未完成正常能量/力评估')
    atoms = data.get('atoms')
    if not isinstance(atoms, list) or not 1 <= len(atoms) <= 500:
        raise ValueError('CP2K 结果原子数无效')
    validate_state(atoms, data.get('charge'), data.get('multiplicity'))
    ids = data.get('atom_ids')
    if (not isinstance(ids, list) or len(ids) != len(atoms)
            or any(not isinstance(i, str) or not 0 < len(i) <= 128 for i in ids) or len(set(ids)) != len(ids)):
        raise ValueError('CP2K 原子身份无效')
    source = data.get('source_atoms')
    if not isinstance(source, list) or len(source) != len(atoms):
        raise ValueError('CP2K 结果缺少原始输入坐标')
    validate_state(source, data['charge'], data['multiplicity'])
    for index, (atom, original) in enumerate(zip(atoms, source)):
        if ((atom['element'], atom.get('isotope', 0)) != (original['element'], original.get('isotope', 0))
                or atom.get('atom_id', ids[index]) != ids[index] or original.get('atom_id', ids[index]) != ids[index]):
            raise ValueError('CP2K 结果改变了源原子身份')
        for key in ('x', 'y', 'z'):
            finite(atom[key]);finite(original[key])
    source_coordinates = [[atom[key] for key in ('x', 'y', 'z')] for atom in source]
    # The force worker serializes floats; existing scan roots preserve the
    # input number types. Both encodings describe the same source geometry.
    source_digests = {
        hashlib.sha256(json.dumps(coordinates).encode()).hexdigest()
        for coordinates in (source_coordinates,
                            [[float(value) for value in row] for row in source_coordinates])
    }
    source_digest = data.get('source_coordinates_sha256')
    if not isinstance(source_digest, str) or source_digest not in source_digests:
        raise ValueError('CP2K 原始输入坐标与来源指纹不一致')
    frozen = data.get('frozen_indices_zero_based')
    if (not isinstance(frozen, list) or any(type(i) is not int or not 0 <= i < len(atoms) for i in frozen)
            or len(set(frozen)) != len(frozen)):
        raise ValueError('CP2K 冻结原子记录无效')
    for index in frozen:
        if any(atoms[index][key] != source[index][key] for key in ('x', 'y', 'z')):
            raise ValueError('CP2K 结果改变了原始冻结坐标')
    settings = data.get('calculation')
    if not isinstance(settings, dict) or settings.get('engine') != 'cp2k' or settings.get('task') not in {'sp', 'opt', 'scan'}:
        raise ValueError('CP2K 结果缺少对应的计算定义')
    step_limit = settings.get('max_steps', 200)
    if type(step_limit) is not int or not 1 <= step_limit <= 2000:
        raise ValueError('量化优化步数须为 1–2000')
    if any(settings.get(key, data[key]) != data[key] for key in ['method', 'basis', 'charge', 'multiplicity']):
        raise ValueError('CP2K 方法或电子态与计算定义不一致')
    single = dict(settings, task='sp', internal_constraints=[])
    single.pop('scan', None)
    bundle = build_input(source, single, frame_atoms=data.get('frame_atoms'))
    if data.get('projection') != bundle['metadata']:
        raise ValueError('CP2K 固定计算盒或源坐标投影与输入不一致')
    rows = []
    for row in settings.get('internal_constraints', []):
        indices = row.get('atom_indices')
        if not isinstance(indices, list) or any(type(i) is not int or not 0 <= i < len(ids) for i in indices):
            raise ValueError('CP2K 内坐标约束索引无效')
        rows.append(dict(kind=row.get('kind'), atom_ids=[ids[i] for i in indices], target=row.get('target')))
    rows = normalize_constraints(rows, ids)
    observed = constraint_observations([[atom[key] for key in ('x', 'y', 'z')] for atom in atoms], ids, rows)
    energies = data.get('energies')
    if not isinstance(energies, list) or not energies:
        raise ValueError('CP2K 能量序列缺失')
    for value in energies:
        finite(value)
    if abs(finite(data.get('energy_hartree')) - energies[-1]) > 1e-8:
        raise ValueError('CP2K 最终能量与序列不一致')
    if (type(data.get('evaluations')) is not int or data['evaluations'] < 1
            or settings['task'] != 'scan' and data['evaluations'] != len(energies)):
        raise ValueError('CP2K 实际评估次数与能量记录不一致')
    gradient = data.get('gradient_hartree_per_bohr')
    if not isinstance(gradient, list) or len(gradient) != len(atoms) or any(not isinstance(row, list) or len(row) != 3 for row in gradient):
        raise ValueError('CP2K 原子梯度维度无效')
    maximum = max(abs(finite(value)) for row in gradient for value in row)
    if data['stationary_geometry'] != (maximum <= 4.5e-4):
        raise ValueError('CP2K 驻点标志与完整梯度不一致')
    error = finite(data.get('input_coordinate_error_angstrom'))
    if not 0 <= error <= 1e-8:
        raise ValueError('CP2K 输入坐标单位未通过核验')
    identity = data.get('engine_identity', {})
    if (not isinstance(identity, dict) or identity.get('version') != data['cp2k_version']
            or identity.get('api') != 'libcp2k C' or identity.get('bohr_angstrom') != bohr
            or any(not isinstance(identity.get(key), str) or not re.fullmatch('[0-9a-f]{64}', identity[key])
                   for key in ['library_sha256', 'program_sha256'])):
        raise ValueError('CP2K 原生计算库身份记录不完整')
    optimization = data.get('optimization')
    if settings['task'] == 'opt':
        if not isinstance(optimization, dict) or type(optimization.get('converged')) is not bool:
            raise ValueError('CP2K 优化缺少实际收敛记录')
        iterations = optimization.get('iterations')
        if type(iterations) is not int or not 0 <= iterations <= step_limit:
            raise ValueError('CP2K 优化步数记录与计算上限不一致')
        if data['optimized'] != optimization['converged']:
            raise ValueError('CP2K 优化状态互相矛盾')
        validate_slsqp_state(optimization)
        if (optimization.get('energy_unit') != 'hartree' or optimization.get('gradient_unit') != 'hartree/angstrom'
                or optimization.get('penalty_energy_used') is not False
                or abs(finite(optimization.get('energy_value')) - data['energy_hartree']) > 1e-8
                or optimization.get('projected_gradient_tolerance') != 4.5e-4 / bohr):
            raise ValueError('CP2K 等式优化单位、能量或原阈值无效')
        recorded = optimization.get('constraint_observations')
        if not isinstance(recorded, list) or len(recorded) != len(observed):
            raise ValueError('CP2K 内坐标等式证据不完整')
        for actual, expected in zip(recorded, observed):
            if any(actual.get(key) != expected[key] for key in ['kind', 'atom_ids', 'unit', 'tolerance', 'satisfied']):
                raise ValueError('CP2K 内坐标身份、单位或门槛不一致')
            for key in ['target', 'value', 'residual']:
                difference = angular_difference(finite(actual.get(key)), expected[key]) if expected['kind'] == 'D' else finite(actual.get(key)) - expected[key]
                if abs(difference) > 1e-7:
                    raise ValueError('CP2K 内坐标记录与实际坐标不一致')
        projected = finite(optimization.get('max_projected_gradient'))
        actual_projected = projected_gradient_norm(
            [[atom[key] for key in ('x', 'y', 'z')] for atom in atoms], ids, rows,
            [ids[i] for i in frozen], [[value / bohr for value in row] for row in gradient])
        if abs(projected - actual_projected) > 1e-10:
            raise ValueError('CP2K 投影梯度记录与实际原子梯度不一致')
        if (optimization.get('gradient_tolerance_hartree_per_bohr') != 4.5e-4
                or abs(finite(optimization.get('projected_gradient_hartree_per_bohr')) - actual_projected * bohr) > 1e-10):
            raise ValueError('CP2K 投影梯度的 Bohr 换算或原阈值不一致')
        if abs(finite(optimization.get('energy_before')) - energies[0]) > 1e-8:
            raise ValueError('CP2K 源结构能量与首个物理评估不一致')
        if 'initial_geometry_preparation' in optimization:
            validate_initial_geometry_preparation(
                optimization['initial_geometry_preparation'],
                [[atom[key] for key in ('x', 'y', 'z')] for atom in source], ids, rows, [ids[i] for i in frozen])
        if data['optimized'] and (optimization.get('solver_success') is not True
                                  or optimization.get('constraints_satisfied') is not True
                                  or not all(row['satisfied'] for row in observed)
                                  or not 0 <= projected <= 4.5e-4 / bohr):
            raise ValueError('CP2K 约束优化未满足原始收敛门槛')
    elif settings['task'] == 'scan':
        if optimization is not None or data['optimized'] or not isinstance(data.get('scan'), dict):
            raise ValueError('CP2K 扫描根结果不是单个几何优化')
        try:from .electronic_paths import validate_scan_report
        except ImportError:from czy_workbench.electronic_paths import validate_scan_report
        validate_scan_report(data)
    elif optimization is not None or data['optimized'] or rows:
        raise ValueError('CP2K 单点结果不能声明等式优化')
    if any(data.get(key) for key in ['orbitals', 'mulliken_charges_e', 'frequencies', 'normal_modes', 'fields', 'excited_states']) or settings['task'] != 'scan' and data.get('scan'):
        raise ValueError('此 CP2K 能量/力结果未核验所声明的其他性质')
    return data
