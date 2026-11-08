"""CP2K energy/analytic-force adapter for the existing equality optimizer.

The public C API runs only in the scientific worker process. CP2K owns the
electronic calculation; molecular_constraints owns constrained minimization.
No native GEO_OPT collective constraint is inferred from an ENERGY_FORCE run.
"""
import atexit
import copy
import ctypes
import hashlib
import json
import math
import os
from pathlib import Path
import re

# CP2K 2026.2 src/common/physcon.F uses CODATA 2006. This differs from the
# PySCF conversion and is checked against the input coordinates at runtime.
BOHR_ANGSTROM = .52917720859
LOADED_SHA256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
_runtime = None


def _sha256(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


class _Runtime:
    """One CP2K/MPI initialization for one serial scientific worker."""

    def __init__(self):
        from . import core
        program = Path(core.configuration()['cp2k']).resolve()
        path = program.parent.parent / 'lib/libcp2k.so'
        if not path.is_file():
            raise ValueError('配置的 CP2K 安装缺少已核验的 libcp2k 能量/力接口')
        os.environ['CP2K_DATA_DIR'] = str(core.configuration()['cp2k_data'])
        os.environ['GFORTRAN_UNBUFFERED_ALL'] = 'y'
        try:
            lib = ctypes.CDLL(str(path))
            double_pointer = ctypes.POINTER(ctypes.c_double)
            signatures = {
                'cp2k_init': [], 'cp2k_finalize': [],
                'cp2k_get_version': [ctypes.c_char_p, ctypes.c_int],
                'cp2k_create_force_env': [ctypes.POINTER(ctypes.c_int), ctypes.c_char_p, ctypes.c_char_p],
                'cp2k_destroy_force_env': [ctypes.c_int],
                'cp2k_get_natom': [ctypes.c_int, ctypes.POINTER(ctypes.c_int)],
                'cp2k_set_positions': [ctypes.c_int, double_pointer, ctypes.c_int],
                'cp2k_get_positions': [ctypes.c_int, double_pointer, ctypes.c_int],
                'cp2k_calc_energy_force': [ctypes.c_int],
                'cp2k_get_forces': [ctypes.c_int, double_pointer, ctypes.c_int],
                'cp2k_get_potential_energy': [ctypes.c_int, double_pointer],
            }
            for name, signature in signatures.items():
                function = getattr(lib, name)
                function.argtypes = signature
                function.restype = None
        except (OSError, AttributeError) as error:
            raise ValueError('配置的 CP2K 动态库不能提供已核验的 C 接口：' + str(error)) from error
        version = ctypes.create_string_buffer(256)
        lib.cp2k_get_version(version, len(version))
        self.version = version.value.decode('utf-8')
        if not re.fullmatch(r'CP2K version 2026\.2', self.version):
            raise ValueError('此能量/力适配当前核验 CP2K 2026.2，其他版本须先验证接口和单位')
        self.identity = dict(version=self.version, library_path=str(path), library_sha256=_sha256(path),
                             program_path=str(program), program_sha256=_sha256(program),
                             api='libcp2k C', bohr_angstrom=BOHR_ANGSTROM,
                             constants='CP2K CODATA 2006',
                             adapter_source_sha256=LOADED_SHA256,
                             documentation='https://github.com/cp2k/cp2k/blob/67b5da876dd6a76b8b021d5a04d1c81ba79a4c50/src/start/libcp2k.h')
        self.lib = lib
        lib.cp2k_init()
        self.closed = False
        atexit.register(self.close)

    def close(self):
        if not self.closed:
            self.lib.cp2k_finalize()
            self.closed = True


def _get_runtime():
    global _runtime
    if _runtime is None:
        _runtime = _Runtime()
    if _runtime.closed:
        raise ValueError('此进程的 CP2K/MPI 已结束，请在新的科学计算进程中执行')
    return _runtime


def finalize_runtime():
    """Finish MPI before the worker writes a successful structured result."""
    if _runtime is not None:
        _runtime.close()


class Potential:
    """Hartree energy and Hartree/angstrom gradient in a fixed source cell."""

    def __init__(self, atoms, settings, *, frame_atoms=None, expected_references=None):
        from .molecular_quantum import build_input
        from . import core
        self.source = copy.deepcopy(atoms)
        self.frame_atoms = copy.deepcopy(atoms if frame_atoms is None else frame_atoms)
        settings = dict(settings, task='sp', internal_constraints=[])
        settings.pop('scan', None)
        self.bundle = build_input(atoms, settings, frame_atoms=self.frame_atoms)
        self.references = core.validate_cp2k_references(
            self.bundle['text'], [], core.configuration()['cp2k_data'])
        if expected_references is not None and self.references != expected_references:
            raise ValueError('CP2K 扫描期间基组或赝势来源已变化，未继续计算')
        self.environment = ctypes.c_int()
        self.last = None
        self.evaluations = []
        self.runtime = None
        self.closed = False
        if any(Path(name).exists() for name in ('input.inp', 'cp2k.out', 'evaluations.jsonl')):
            raise ValueError('CP2K 科学输出已存在，请使用新的计算目录')
        with Path('input.inp').open('x') as stream:
            stream.write(self.bundle['text'])

    def _create(self):
        from .molecular_quantum import validate_state
        validate_state(self.source, self.bundle['metadata']['charge'], self.bundle['metadata']['multiplicity'])
        self.runtime = _get_runtime()
        lib = self.runtime.lib
        lib.cp2k_create_force_env(ctypes.byref(self.environment), b'input.inp', b'cp2k.out')
        count = ctypes.c_int()
        lib.cp2k_get_natom(self.environment, ctypes.byref(count))
        if count.value != len(self.source):
            raise ValueError('CP2K 力环境的原子数与源结构不一致')
        coordinates = (ctypes.c_double * (3 * count.value))()
        lib.cp2k_get_positions(self.environment, coordinates, len(coordinates))
        shift = self.bundle['metadata']['coordinate_translation_angstrom']
        expected = [float(atom[key]) + shift[j] for atom in self.source
                    for j, key in enumerate(('x', 'y', 'z'))]
        self.input_coordinate_error = max(abs(raw * BOHR_ANGSTROM - value)
                                          for raw, value in zip(coordinates, expected))
        if self.input_coordinate_error > 1e-8:
            raise ValueError('CP2K 接口的输入坐标/Bohr 单位读回未通过原阈值')

    def evaluate(self, positions):
        from .quality import cp2k_method
        if self.closed:
            raise ValueError('CP2K 力环境已关闭，请创建新的评估环境')
        key = tuple(float(value) for value in positions)
        if len(key) != 3 * len(self.source) or any(not math.isfinite(value) or abs(value) > 10000 for value in key):
            raise ValueError('CP2K 能量/力坐标维度或数值无效')
        if key == self.last:
            return
        shift = self.bundle['metadata']['coordinate_translation_angstrom']
        cell = self.bundle['metadata']['cell_angstrom']
        translated = [value + shift[i % 3] for i, value in enumerate(key)]
        if any(not 1. < value < cell[i % 3] - 1. for i, value in enumerate(translated)):
            raise ValueError('优化试探坐标超出固定非周期计算盒；保留失败记录，请检查初始结构和约束')
        if self.runtime is None:
            self._create()
        log = Path('cp2k.out')
        offset = log.stat().st_size
        lib = self.runtime.lib
        values = (ctypes.c_double * len(key))(*(value / BOHR_ANGSTROM for value in translated))
        lib.cp2k_set_positions(self.environment, values, len(values))
        lib.cp2k_calc_energy_force(self.environment)
        energy = ctypes.c_double()
        force = (ctypes.c_double * len(key))()
        lib.cp2k_get_potential_energy(self.environment, ctypes.byref(energy))
        lib.cp2k_get_forces(self.environment, force, len(force))
        with log.open('rb') as stream:
            stream.seek(offset)
            observation = stream.read().decode('utf-8', errors='replace')
        status = cp2k_method(observation, {'run_type': 'ENERGY_FORCE'})
        if status['status'] != 'passed' or status['scf_converged_observations'] != 1:
            raise ValueError('CP2K 当前能量/力评估缺少唯一收敛的 SCF 记录，未采用此评估')
        gradient = tuple(-value / BOHR_ANGSTROM for value in force)
        if not math.isfinite(energy.value) or any(not math.isfinite(value) for value in gradient):
            raise ValueError('CP2K 能量或解析梯度非有限')
        record = dict(index=len(self.evaluations) + 1, energy_hartree=energy.value,
                      coordinates_angstrom=[list(key[i:i + 3]) for i in range(0, len(key), 3)],
                      gradient_hartree_per_bohr=[[-force[j] for j in range(i, i + 3)]
                                                for i in range(0, len(key), 3)],
                      scf_converged=True, log_byte_range=[offset, log.stat().st_size])
        with Path('evaluations.jsonl').open('a') as stream:
            stream.write(json.dumps(record, allow_nan=False) + '\n')
        self.evaluations.append(record)
        self.last, self.energy, self.gradient = key, energy.value, gradient
        print(json.dumps(dict(progress='cp2k_energy_force', evaluation=len(self.evaluations),
                              energy_hartree=energy.value)), flush=True)

    def CalcEnergy(self, positions):
        self.evaluate(positions)
        return self.energy

    def CalcGrad(self, positions):
        self.evaluate(positions)
        return self.gradient

    def close(self):
        if self.environment.value:
            self.runtime.lib.cp2k_destroy_force_env(self.environment)
            self.environment.value = 0
        self.closed = True


def execute(request, *, frame_atoms=None, expected_references=None):
    from .molecular_constraints import minimize_equalities
    from .molecular_geometry import normalize_constraints, constraint_observations
    from . import core
    atoms = request['atoms']
    settings = request['settings']
    task = settings.get('task')
    if settings.get('engine') != 'cp2k' or task not in {'sp', 'opt'}:
        raise ValueError('此 CP2K 能量/力适配接受明确的单点或等式约束优化请求')
    supplied = [atom.get('atom_id') for atom in atoms]
    if any(identity is not None for identity in supplied) and not all(isinstance(i, str) and 0 < len(i) <= 128 for i in supplied):
        raise ValueError('原子身份不完整')
    ids = supplied if all(supplied) else [str(i) for i in range(len(atoms))]
    if len(set(ids)) != len(ids):
        raise ValueError('原子身份重复')
    frozen = request.get('frozen_indices', [])
    if (not isinstance(frozen, list) or any(type(i) is not int or not 0 <= i < len(ids) for i in frozen)
            or len(set(frozen)) != len(frozen)):
        raise ValueError('冻结原子索引无效')
    numeric = settings.get('internal_constraints', [])
    if not isinstance(numeric, list):
        raise ValueError('内坐标约束格式无效')
    rows = []
    for row in numeric:
        if not isinstance(row, dict) or not isinstance(row.get('atom_indices'), list):
            raise ValueError('内坐标约束格式无效')
        indices = row['atom_indices']
        if any(type(i) is not int or not 0 <= i < len(ids) for i in indices):
            raise ValueError('内坐标约束索引无效')
        rows.append(dict(kind=row.get('kind'), atom_ids=[ids[i] for i in indices], target=row.get('target')))
    rows = normalize_constraints(rows, ids)
    if rows and task != 'opt':
        raise ValueError('单点不执行内坐标约束，请明确解除约束或选择优化')
    maximum = settings.get('max_steps', 200)
    if type(maximum) is not int or not 1 <= maximum <= 2000:
        raise ValueError('量化优化步数须为 1–2000')
    xyz = [[float(atom[key]) for key in ('x', 'y', 'z')] for atom in atoms]
    for row, observed in zip(rows, constraint_observations(xyz, ids, rows)):
        if all(ids.index(identity) in frozen for identity in row['atom_ids']) and not observed['satisfied']:
            raise ValueError('约束目标与全部已冻结的端点冲突')
    if task == 'opt' and len(frozen) == len(ids):
        raise ValueError('没有可优化的坐标')
    potential = Potential(atoms, settings, frame_atoms=frame_atoms, expected_references=expected_references)
    optimization = None
    try:
        final = xyz
        if task == 'opt':
            final, optimization = minimize_equalities(
                potential, xyz, ids, rows, [ids[i] for i in frozen], maximum,
                gradient_tolerance=4.5e-4 / BOHR_ANGSTROM,
                energy_unit='hartree', solver_ftol=1e-10)
            optimization.update(energy_before=potential.evaluations[0]['energy_hartree'],
                                gradient_tolerance_hartree_per_bohr=4.5e-4,
                                projected_gradient_hartree_per_bohr=optimization['max_projected_gradient'] * BOHR_ANGSTROM)
        flat = [value for point in final for value in point]
        energy = potential.CalcEnergy(flat)
        gradient = [value * BOHR_ANGSTROM for value in potential.CalcGrad(flat)]
        metadata = potential.bundle['metadata']
        result = dict(
            kind='molcpmpass_electronic_result', schema_version=1, engine='CP2K',
            cp2k_version=potential.runtime.version, engine_identity=potential.runtime.identity,
            normal=True, scf_converged=True, optimized=bool(optimization and optimization['converged']),
            stationary_geometry=max(abs(value) for value in gradient) <= 4.5e-4,
            atoms=[dict(atom, **dict(zip(('x', 'y', 'z'), point))) for atom, point in zip(atoms, final)],
            atom_ids=ids, source_atoms=copy.deepcopy(atoms), frozen_indices_zero_based=frozen,
            frame_atoms=potential.frame_atoms, validated_references=potential.references,
            energy_hartree=energy, energies=[item['energy_hartree'] for item in potential.evaluations],
            gradient_hartree_per_bohr=[gradient[i:i + 3] for i in range(0, len(gradient), 3)],
            energy_unit='hartree', coordinate_unit='angstrom', frequency_unit='cm^-1',
            bohr_angstrom=BOHR_ANGSTROM, frequencies=[], normal_modes=[],
            method=metadata['method'], basis=metadata['basis'], charge=metadata['charge'],
            multiplicity=metadata['multiplicity'], calculation=copy.deepcopy(settings),
            optimization=optimization, projection=metadata,
            evaluations=len(potential.evaluations), input_coordinate_error_angstrom=potential.input_coordinate_error,
            source_coordinates_sha256=hashlib.sha256(json.dumps(xyz).encode()).hexdigest(),
            scientific_scope='Nonperiodic PBE/GPW with declared GTH potentials and fixed source cell. '
                             'Analytic CP2K forces and shared SLSQP equality optimization; not native GEO_OPT '
                             'collective constraints. No Hessian, orbital population or field data inferred. '
                             'Basis/grid, model accuracy, minimum character and research applicability require separate assessment.')
    finally:
        potential.close()
    parsed = core.parse_cp2k_output('cp2k.out')
    if not parsed['program_ended'] or parsed['scf_failure'] or parsed['aborted'] or parsed['invalid_energy_tokens']:
        raise ValueError('CP2K 力环境未正常关闭或存在计算失败；保留原始日志，不采用结果')
    with Path('optimized.xyz').open('x') as stream:
        stream.write(str(len(atoms)) + '\nCP2K source-order coordinates; angstrom\n')
        stream.write('\n'.join(atom['element'] + ' ' + ' '.join(f'{value:.12f}' for value in point)
                               for atom, point in zip(atoms, final)) + '\n')
    methods = dict(engine_identity=result['engine_identity'], settings=settings,
                   source_atoms=atoms, final_atoms=result['atoms'], atom_ids=ids,
                   frozen_indices_zero_based=frozen, internal_constraints=rows,
                   coordinate_unit='angstrom', energy_unit='hartree',
                   gradient_unit='hartree/bohr', projection=metadata,
                   frame_atoms=potential.frame_atoms,
                   validated_references=potential.references,
                   input_sha256=_sha256('input.inp'), output_sha256=_sha256('cp2k.out'),
                   evaluations_sha256=_sha256('evaluations.jsonl'),
                   scope=result['scientific_scope'])
    with Path('methods.json').open('x') as stream:
        json.dump(methods, stream, ensure_ascii=False, allow_nan=False, indent=2)
    return result
