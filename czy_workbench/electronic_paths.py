"""Serial relaxed coordinate grids with retained point-level evidence."""
import copy
import csv
import json
import math
import os
from pathlib import Path


def execute_scan(request):
    try:
        from .electronic_options import normalize_options, scan_axes, scan_schedule, validate_scan_constraints
        from .electronic_backend import execute
        from .electronic_results import validate_result
    except ImportError:
        from electronic_options import normalize_options, scan_axes, scan_schedule, validate_scan_constraints
        from electronic_backend import execute
        from electronic_results import validate_result
    settings = request['settings']
    cp2k = settings.get('engine') == 'cp2k'
    frame = None
    references = None
    if cp2k:
        try:
            from .cp2k_backend import execute
            from .molecular_quantum import build_input
        except ImportError:
            from czy_workbench.cp2k_backend import execute
            from czy_workbench.molecular_quantum import build_input
        single = dict(settings, task='sp', internal_constraints=[])
        single.pop('scan', None)
        frame = build_input(request['atoms'], single)['metadata']
    else:
        from pyscf import gto
    scan = normalize_options(settings, len(request['atoms']))['scan']
    if scan is None:
        raise ValueError('扫描定义缺失')
    frozen = request.get('frozen_indices', [])
    fixed = settings.get('internal_constraints', [])
    validate_scan_constraints(scan, fixed, frozen, len(request['atoms']))
    axes = scan_axes(scan)
    schedule = scan_schedule(scan)
    original = Path.cwd()
    if any((original / name).exists() for name in ('scan.json', 'scan.csv', 'methods.json', 'point_001')):
        raise ValueError('扫描输出已存在，请使用新的计算目录')
    atoms = copy.deepcopy(request['atoms'])
    supplied = [atom.get('atom_id') for atom in atoms]
    if any(i is not None for i in supplied) and not all(isinstance(i, str) and i for i in supplied):
        raise ValueError('原子身份不完整')
    ids = supplied if all(supplied) else [str(i) for i in range(len(atoms))]
    if len(set(ids)) != len(ids):
        raise ValueError('原子身份重复')
    defined_axes = [dict(axis, unit='angstrom' if axis['kind'] == 'B' else 'degree',
                         atom_ids=[ids[i] for i in axis['atom_indices']]) for axis in axes]
    definition = dict(
        axes=defined_axes, dimensions=len(axes), shape=[axis['points'] for axis in axes],
        traversal='serpentine', warm_start=True, warm_start_scope='geometry_only',
        interpretation='Relaxed coordinate grid on the chosen electronic surface; not a minimum-energy path, '
                       'transition-state proof, IRC, global-minimum search or activation free energy.')
    if len(axes) == 1:
        definition.update({key: defined_axes[0][key] for key in ('kind', 'atom_indices', 'unit', 'start', 'stop')})
    points = []
    last = None

    def save():
        energies = [point['energy_hartree'] for point in points if point.get('converged')]
        for point in points:
            point['relative_energy_kj_mol'] = ((point['energy_hartree'] - min(energies)) * 2625.4996394799
                                             if point.get('converged') and energies else None)
        report = dict(
            definition=definition, points=points,
            complete=len(points) == len(schedule) and all(point.get('converged') for point in points),
            atom_ids=ids, source_atoms=copy.deepcopy(request['atoms']),
            frozen_indices_zero_based=frozen, fixed_constraints=copy.deepcopy(fixed))
        if cp2k:
            report.update(engine='CP2K', coordinate_frame=frame,
                          basis_potential_references=references, bohr_angstrom=.52917720859)
        (original / 'scan.json').write_text(json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2) + '\n')
        with (original / 'scan.csv').open('w', newline='') as stream:
            writer = csv.writer(stream)
            if len(axes) == 1:
                writer.writerow(['point', 'target_' + defined_axes[0]['unit'], 'energy_hartree',
                                 'relative_energy_kJ_mol', 'converged', 'directory'])
                writer.writerows([point['point'], point['target'], point.get('energy_hartree'),
                                  point.get('relative_energy_kj_mol'), point.get('converged', False), point['directory']]
                                 for point in points)
            else:
                writer.writerow(['point'] + ['axis_' + str(i + 1) + '_' + axis['unit']
                                             for i, axis in enumerate(defined_axes)]
                                + ['energy_hartree', 'relative_energy_kJ_mol', 'converged', 'directory'])
                writer.writerows([point['point'], *point['axis_values'], point.get('energy_hartree'),
                                  point.get('relative_energy_kj_mol'), point.get('converged', False), point['directory']]
                                 for point in points)
        return report

    for index, node in enumerate(schedule):
        directory = original / f'point_{index + 1:03d}'
        directory.mkdir(exist_ok=False)
        payload = copy.deepcopy(request)
        payload['atoms'] = atoms
        payload['settings']['task'] = 'opt'
        payload['settings'].pop('scan', None)
        payload['settings']['internal_constraints'] = copy.deepcopy(fixed) + [
            dict(kind=axis['kind'], atom_indices=axis['atom_indices'], target=target)
            for axis, target in zip(axes, node['targets'])]
        (directory / 'request.json').write_text(json.dumps(payload, ensure_ascii=False, allow_nan=False, indent=2))
        point = dict(point=index + 1, target=node['axis_values'][0] if len(axes) == 1 else node['axis_values'],
                     **copy.deepcopy(node), directory=directory.name, converged=False,
                     starting_geometry_point=index if index else None)
        points.append(point)
        # Also retain the currently attempted point if native SCF aborts or
        # the user cancels before Python can catch an exception.
        save()
        try:
            os.chdir(directory)
            result = (execute(payload, frame_atoms=request['atoms'], expected_references=references)
                      if cp2k else execute(payload))
            with Path('electronic_result.json').open('x') as stream:
                json.dump(result, stream, ensure_ascii=False, allow_nan=False, indent=2)
            electrons = None if cp2k else sum(gto.charge(atom['element']) for atom in result['atoms']) - result['charge']
            validate_result(result, electrons)
            point.update(energy_hartree=result['energy_hartree'], converged=result['optimized'],
                         atoms=result['atoms'], atom_ids=result['atom_ids'],
                         constraint_observations=result['optimization']['constraint_observations'],
                         optimization=result['optimization'], scf_converged=result['scf_converged'])
            if cp2k:
                references = result['validated_references']
                point.update(projection=result['projection'], validated_references=references,
                             evaluations=result['evaluations'], gradient_hartree_per_bohr=result['gradient_hartree_per_bohr'])
            if not result['optimized']:
                raise ValueError('此扫描点优化未通过收敛检查')
            atoms = [dict(atom, atom_id=identity) for atom, identity in zip(result['atoms'], result['atom_ids'])]
            last = result
        except Exception as error:
            point['error'] = str(error)
            save()
            raise ValueError(f'扫描在第 {index + 1} 点停止：{error}；此前结果和失败点保留在 scan.json') from error
        finally:
            os.chdir(original)
        save()
        print(json.dumps(dict(progress='relaxed_scan', point=index + 1, total=len(schedule),
                              grid_indices=node['grid_indices'], target=point['target'],
                              energy_hartree=point['energy_hartree'])), flush=True)
    report = save()
    last = copy.deepcopy(last)
    last.update(calculation=settings, optimized=False, scan=report,
                energies=[point['energy_hartree'] for point in points], scientific_scope=definition['interpretation'])
    if cp2k:
        import hashlib
        last.update(source_atoms=copy.deepcopy(request['atoms']), optimization=None,
                    evaluations=sum(point['evaluations'] for point in points),
                    source_coordinates_sha256=hashlib.sha256(json.dumps(
                        [[atom[key] for key in ('x','y','z')] for atom in request['atoms']]).encode()).hexdigest())
    with (original / 'methods.json').open('x') as stream:
        json.dump(dict(task='scan', definition=definition, settings=settings,
                       engine=last['engine'], coordinate_frame=frame,
                       basis_potential_references=references,
                       point_directories=[point['directory'] for point in points]),
                  stream, ensure_ascii=False, allow_nan=False, indent=2)
    # Root wavefunction and coordinates belong to the final converged point.
    import shutil
    copied = (('cp2k.out','input.inp','evaluations.jsonl','optimized.xyz') if cp2k
              else ('pyscf.log', 'wavefunction.chk', 'wavefunction.molden', 'optimized.xyz'))
    for name in copied:
        shutil.copy2(original / points[-1]['directory'] / name, original / name)
    return last


def validate_scan_report(data, submitted_request=None):
    """Recheck saved evidence and optionally bind it to the submitted scan."""
    try:
        from .electronic_options import normalize_options, scan_axes, scan_schedule, validate_scan_constraints
        from .molecular_geometry import constraint_observations, angular_difference
    except ImportError:
        from electronic_options import normalize_options, scan_axes, scan_schedule, validate_scan_constraints
        from molecular_geometry import constraint_observations, angular_difference

    def finite(value):
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError('扫描记录含非有限数值')
        return value

    def near_vector(actual, expected):
        return (isinstance(actual, list) and len(actual) == len(expected)
                and all(abs(finite(a) - b) <= 1e-10 for a, b in zip(actual, expected)))

    report = data.get('scan')
    settings = data.get('calculation')
    if not isinstance(report, dict) or not isinstance(settings, dict) or settings.get('task') != 'scan':
        raise ValueError('扫描报告缺少对应的计算定义')
    if type(report.get('complete')) is not bool or data.get('optimized') is not False:
        raise ValueError('扫描完成与几何优化状态不一致')
    ids = data['atom_ids']
    count = len(ids)
    scan = normalize_options(settings, count)['scan']
    axes = scan_axes(scan)
    schedule = scan_schedule(scan)
    frozen = report.get('frozen_indices_zero_based', [])
    fixed = settings.get('internal_constraints', [])
    validate_scan_constraints(scan, fixed, frozen, count)
    definition = report.get('definition')
    if not isinstance(definition, dict):
        raise ValueError('扫描报告的坐标定义无效')
    if 'axes' in definition:
        if any(key not in report for key in ('source_atoms','atom_ids','frozen_indices_zero_based','fixed_constraints')):
            raise ValueError('多轴扫描格式缺少完整源结构与共有约束')
        recorded = definition['axes']
        if (not isinstance(recorded, list) or len(recorded) != len(axes)
                or definition.get('dimensions') != len(axes)
                or definition.get('shape') != [axis['points'] for axis in axes]
                or definition.get('traversal') != 'serpentine'):
            raise ValueError('扫描维度或遍历与计算输入不一致')
        for actual, expected in zip(recorded, axes):
            if (not isinstance(actual, dict)
                    or any(actual.get(key) != value for key, value in expected.items())
                    or actual.get('path','linear') != expected.get('path','linear')
                    or actual.get('atom_ids') != [ids[i] for i in expected['atom_indices']]
                    or actual.get('unit') != ('angstrom' if expected['kind'] == 'B' else 'degree')):
                raise ValueError('扫描轴身份、单位或范围与计算输入不一致')
        if len(axes)==1 and (any(definition.get(key)!=axes[0][key] for key in ('kind','atom_indices','start','stop')) or definition.get('unit')!=recorded[0]['unit']):
            raise ValueError('扫描单轴兼容字段与完整定义不一致')
    elif len(axes) != 1:
        raise ValueError('多维扫描报告缺少各轴定义')
    else:
        if (any(definition.get(key) != axes[0][key] for key in ('kind', 'atom_indices', 'start', 'stop'))
                or definition.get('unit') != ('angstrom' if axes[0]['kind'] == 'B' else 'degree')):
            raise ValueError('扫描轴定义与计算输入不一致')
    if 'atom_ids' in report and report['atom_ids'] != ids:
        raise ValueError('扫描源原子身份不一致')
    if 'fixed_constraints' in report and report['fixed_constraints'] != fixed:
        raise ValueError('扫描共有约束与计算输入不一致')
    source = report.get('source_atoms')
    reference = [(atom['element'], atom.get('isotope', 0)) for atom in data['atoms']]
    if source is not None:
        if not isinstance(source, list) or len(source) != count:
            raise ValueError('扫描源结构原子数无效')
        for identity, atom, nucleus in zip(ids, source, reference):
            if (not isinstance(atom, dict) or (atom.get('element'), atom.get('isotope', 0)) != nucleus
                    or atom.get('atom_id', identity) != identity):
                raise ValueError('扫描源核素或身份与结果不一致')
            for key in ('x', 'y', 'z'):
                finite(atom.get(key))
    if submitted_request is not None:
        submitted = submitted_request['atoms']
        requested_settings = submitted_request['settings']
        expected_ids = [atom.get('atom_id') for atom in submitted]
        if not any(identity is not None for identity in expected_ids):
            expected_ids = [str(i) for i in range(len(submitted))]
        # PySCF's root properties/digest describe the last warm-started node.
        # The scan report retains the original source for the complete grid.
        def source_key(atom):
            return (atom['element'], atom.get('isotope', 0), [atom[key] for key in ('x', 'y', 'z')])
        if (settings != requested_settings
                or data['engine'] != {'pyscf': 'PySCF', 'cp2k': 'CP2K'}.get(requested_settings.get('engine'))
                or ids != expected_ids or source is None
                or [source_key(atom) for atom in source] != [source_key(atom) for atom in submitted]
                or sorted(frozen) != sorted(submitted_request.get('frozen_indices', []))):
            raise ValueError('扫描结果的来源结构或计算设置与提交作业不一致，未采用')
    cp2k = data.get('engine') == 'CP2K'
    if cp2k:
        if set(frozen) != set(data.get('frozen_indices_zero_based', [])):
            raise ValueError('扫描冻结原子与原始输入不一致')
        try:from .molecular_quantum import build_input
        except ImportError:from czy_workbench.molecular_quantum import build_input
        single = dict(settings, task='sp', internal_constraints=[])
        single.pop('scan', None)
        frame = build_input(source, single)['metadata']
        references = report.get('basis_potential_references')
        if (not isinstance(references, list) or len(references) != 2
                or {row.get('reference') for row in references if isinstance(row, dict)} != {'BASIS_MOLOPT','GTH_POTENTIALS'}
                or any(not isinstance(row, dict) or not isinstance(row.get('source'), str)
                       or not isinstance(row.get('sha256'), str) or len(row['sha256']) != 64
                       or any(char not in '0123456789abcdef' for char in row['sha256']) for row in references)):
            raise ValueError('CP2K 扫描缺少完整基组/赝势指纹')
        if (report.get('engine') != 'CP2K' or report.get('bohr_angstrom') != .52917720859
                or report.get('coordinate_frame') != frame or data.get('projection') != frame
                or data.get('frame_atoms') != source or data.get('source_atoms') != source
                or data.get('validated_references') != report.get('basis_potential_references')):
            raise ValueError('CP2K 扫描计算盒、来源或单位在扫描点间不一致')
    points = report.get('points')
    if not isinstance(points, list) or not 1 <= len(points) <= len(schedule):
        raise ValueError('扫描点数与网格不一致')
    valid = []
    for index, (point, node) in enumerate(zip(points, schedule)):
        if (not isinstance(point, dict) or type(point.get('point')) is not int or point['point'] != index + 1
                or type(point.get('converged')) is not bool):
            raise ValueError('扫描点序号或收敛状态无效')
        if 'axes' in definition and any(key not in point for key in ('grid_indices','axis_values','targets')):
            raise ValueError('扫描点缺少实际网格与连续角路径记录')
        if 'grid_indices' in point and point['grid_indices'] != node['grid_indices']:
            raise ValueError('扫描点网格索引与遍历不一致')
        if point.get('directory') != f'point_{index + 1:03d}':
            raise ValueError('扫描点目录与序号不一致')
        for field in ('axis_values', 'targets'):
            if field in point and not near_vector(point[field], node[field]):
                raise ValueError('扫描点目标与定义不一致')
        target = point.get('target')
        target_ok = (abs(finite(target) - node['axis_values'][0]) <= 1e-10 if len(axes) == 1
                     else near_vector(target, node['axis_values']))
        if not target_ok:
            raise ValueError('扫描点目标与范围不一致')
        if not point['converged']:
            if index != len(points) - 1 or report['complete']:
                raise ValueError('扫描失败后仍有未说明的后续点')
            continue
        if cp2k:
            if (point.get('projection') != frame
                    or point.get('validated_references') != report.get('basis_potential_references')
                    or type(point.get('evaluations')) is not int or point['evaluations'] < 1):
                raise ValueError('CP2K 扫描点改变了计算盒、基组/赝势来源或评估次数')
            gradient = point.get('gradient_hartree_per_bohr')
            if not isinstance(gradient, list) or len(gradient) != count or any(not isinstance(row, list) or len(row) != 3 for row in gradient):
                raise ValueError('CP2K 扫描点缺少实际原子梯度')
            for row in gradient:
                for value in row:finite(value)
        if point.get('scf_converged', None if cp2k else True) is not True or point.get('atom_ids') != ids:
            raise ValueError('扫描点 SCF 或原子身份不一致')
        atoms = point.get('atoms')
        if not isinstance(atoms, list) or len(atoms) != count:
            raise ValueError('扫描点结构原子数无效')
        positions = []
        for atom, nucleus, identity in zip(atoms, reference, ids):
            if not isinstance(atom, dict) or (atom.get('element'), atom.get('isotope', 0)) != nucleus:
                raise ValueError('扫描点元素或核素与源结构不一致')
            if atom.get('atom_id', identity) != identity:
                raise ValueError('扫描点 SCF 或原子身份不一致')
            positions.append([finite(atom.get(key)) for key in ('x', 'y', 'z')])
        if source is not None:
            for frozen_index in frozen:
                if positions[frozen_index] != [source[frozen_index][key] for key in ('x', 'y', 'z')]:
                    raise ValueError('扫描点改变了原始冻结坐标')
        rows = [dict(kind=row['kind'], atom_ids=[ids[i] for i in row['atom_indices']], target=row['target'])
                for row in fixed]
        rows += [dict(kind=axis['kind'], atom_ids=[ids[i] for i in axis['atom_indices']], target=target)
                 for axis, target in zip(axes, node['targets'])]
        observed = constraint_observations(positions, ids, rows)
        optimization = point.get('optimization')
        if cp2k and not isinstance(optimization, dict):
            raise ValueError('扫描点缺少真实等式优化收敛证据')
        records = [point.get('constraint_observations')]
        if cp2k:
            records.append(optimization.get('constraint_observations'))
        if not all(row['satisfied'] for row in observed):
            raise ValueError('扫描点实际坐标不满足扫描或共有约束')
        for recorded in records:
            if not isinstance(recorded, list) or len(recorded) != len(observed):
                raise ValueError('扫描点约束证据不完整')
            for actual, expected in zip(recorded, observed):
                if (not isinstance(actual, dict) or actual.get('kind') != expected['kind']
                        or actual.get('atom_ids') != expected['atom_ids'] or actual.get('satisfied') is not True
                        or actual.get('unit') != expected['unit'] or actual.get('tolerance') != expected['tolerance']):
                    raise ValueError('扫描点约束身份、单位或门槛不一致')
                for key in ('value', 'target', 'residual'):
                    difference = (angular_difference(finite(actual.get(key)), expected[key])
                                  if expected['kind'] == 'D' else finite(actual.get(key)) - expected[key])
                    if abs(difference) > 1e-7:
                        raise ValueError('扫描点约束记录与实际坐标不一致')
        if optimization is not None or cp2k:
            if (not isinstance(optimization, dict) or optimization.get('converged') is not True
                    or optimization.get('solver_success') is not True
                    or optimization.get('constraints_satisfied') is not True
                    or optimization.get('penalty_energy_used') is not False
                    or optimization.get('gradient_unit') != 'hartree/angstrom'):
                raise ValueError('扫描点缺少真实等式优化收敛证据')
            tolerance = finite(optimization.get('projected_gradient_tolerance'))
            bohr = .52917720859 if cp2k else .52917721092
            if (not 0 < tolerance <= 4.5e-4 / bohr or cp2k and tolerance != 4.5e-4 / bohr
                    or not 0 <= finite(optimization.get('max_projected_gradient')) <= tolerance):
                raise ValueError('扫描点投影梯度未满足原有门槛')
            if cp2k:
                maximum = settings.get('max_steps', 200)
                iterations = optimization.get('iterations')
                if (type(maximum) is not int or not 1 <= maximum <= 2000
                        or type(iterations) is not int or not 0 <= iterations <= maximum):
                    raise ValueError('CP2K 优化步数记录与计算上限不一致')
                try:
                    from .molecular_constraints import projected_gradient_norm
                    from .electronic_results import validate_initial_geometry_preparation, validate_slsqp_state
                except ImportError:
                    from czy_workbench.molecular_constraints import projected_gradient_norm
                    from czy_workbench.electronic_results import validate_initial_geometry_preparation, validate_slsqp_state
                validate_slsqp_state(optimization)
                frozen_ids = [ids[i] for i in frozen]
                projected = projected_gradient_norm(
                    positions, ids, rows, frozen_ids, [[value / bohr for value in row] for row in gradient])
                if abs(projected - optimization['max_projected_gradient']) > 1e-10 or projected > tolerance:
                    raise ValueError('CP2K 扫描点投影梯度记录与实际原子梯度不一致')
                if (optimization.get('gradient_tolerance_hartree_per_bohr') != 4.5e-4
                        or abs(finite(optimization.get('projected_gradient_hartree_per_bohr')) - projected * bohr) > 1e-10):
                    raise ValueError('CP2K 投影梯度的 Bohr 换算或原阈值不一致')
                if (optimization.get('energy_unit') != 'hartree'
                        or abs(finite(optimization.get('energy_value')) - finite(point.get('energy_hartree'))) > 1e-8):
                    raise ValueError('CP2K 扫描点优化能量与实际能量或单位不一致')
                if 'initial_geometry_preparation' in optimization:
                    start_atoms = source if index == 0 else points[index - 1]['atoms']
                    validate_initial_geometry_preparation(
                        optimization['initial_geometry_preparation'],
                        [[atom[key] for key in ('x', 'y', 'z')] for atom in start_atoms], ids, rows, frozen_ids)
        finite(point.get('energy_hartree'))
        valid.append(point)
    if report['complete'] != (len(points) == len(schedule) and len(valid) == len(schedule)):
        raise ValueError('扫描完成标志与网格收敛状态不一致')
    if not valid:
        raise ValueError('扫描报告没有已收敛点')
    minimum = min(point['energy_hartree'] for point in valid)
    for point in valid:
        if abs(finite(point.get('relative_energy_kj_mol')) - (point['energy_hartree'] - minimum) * 2625.4996394799) > 1e-7:
            raise ValueError('扫描相对能量与原始能量不一致')
    if data['energies'] != [point['energy_hartree'] for point in valid] or abs(data['energy_hartree'] - valid[-1]['energy_hartree']) > 1e-8:
        raise ValueError('扫描波函数与末点能量不一致')
    if data['atoms'] != valid[-1]['atoms']:
        raise ValueError('扫描波函数结构与末点结构不一致')
    if cp2k and (data.get('evaluations') != sum(point['evaluations'] for point in valid)
                 or data.get('gradient_hartree_per_bohr') != valid[-1]['gradient_hartree_per_bohr']):
        raise ValueError('CP2K 扫描评估总数或末点梯度不一致')
    return report
