"""Scientific ingestion/preflight regressions; numerical proof is in the benchmark."""
import contextlib
import copy
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import subprocess
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from czy_workbench.cp2k_backend import execute, Potential
from czy_workbench.electronic_results import validate_result
from czy_workbench.molecular_quantum import read_quantum_output, build_input


def _impossible_saved_gth_state():
    """Never-executed input for testing rejection; not a computed Br2 result."""
    path = Path(__file__).with_name('fixtures') / 'cp2k-h2-equality-2026.2.json'
    result = json.loads(path.read_text())
    for key in ['atoms', 'source_atoms']:
        for atom in result[key]:
            atom['element'] = 'Br'
    result['multiplicity'] = result['calculation']['multiplicity'] = result['projection']['multiplicity'] = 71
    result['projection']['atom_order'] = ['Br', 'Br']
    result['scientific_scope'] = 'NEVER_EXECUTED synthetic impossible GTH state for an EXPECTED_REFUSAL test; not physical evidence.'
    return result


def _closest_geometry_reference(xyz, ids, rows, frozen_ids, max_steps):
    """Known quadratic objective for checking archived preparation evidence."""
    from czy_workbench.molecular_constraints import minimize_equalities
    origin = tuple(float(value) for point in xyz for value in point)

    class CartesianDisplacement:
        def CalcEnergy(self, positions):
            return .5 * sum((value - start) ** 2 for value, start in zip(positions, origin))

        def CalcGrad(self, positions):
            return tuple(value - start for value, start in zip(positions, origin))

    return minimize_equalities(
        CartesianDisplacement(), xyz, ids, rows, frozen_ids, max_steps,
        gradient_tolerance=1e-8, energy_unit='angstrom^2', solver_ftol=1e-12)


class IndependentCurvatureReference(unittest.TestCase):
    def test_coupled_atomic_unit_quadratic_preserves_order_frozen_atoms_and_negative_curvature(self):
        import numpy as np
        from constraint_reference import central_gradient_hessian_reference
        from czy_workbench.cp2k_backend import BOHR_ANGSTROM

        hessian = np.diag(np.arange(1., 10.))
        hessian[7, 7] = -.5
        hessian[0, 3] = hessian[3, 0] = .2
        hessian[3, 4] = hessian[4, 3] = .4
        linear = np.linspace(-.3, .4, 9)
        xyz = np.array([[.4, -.2, .1], [1., .1, -.3], [-.2, .9, .2]])
        original = xyz.copy()
        free = [8, 3, 7, 5, 4, 6]
        samples = []

        def evaluate(positions):
            samples.append(positions.copy())
            bohr = positions.ravel() / BOHR_ANGSTROM
            return (float(.5 * bohr @ hessian @ bohr + linear @ bohr),
                    ((hessian @ bohr + linear) / BOHR_ANGSTROM).reshape(3, 3))

        for step in [.002, .001]:
            record = central_gradient_hessian_reference(
                evaluate, xyz, free, step, bohr_angstrom=BOHR_ANGSTROM)
            np.testing.assert_allclose(record['raw_hessian_hartree_per_bohr_squared'],
                                       hessian[np.ix_(free, free)], rtol=0, atol=1e-9)
            expected_gradient = (hessian @ (xyz.ravel() / BOHR_ANGSTROM) + linear)[free]
            np.testing.assert_allclose(record['energy_difference_gradient_hartree_per_bohr'],
                                       expected_gradient, rtol=0, atol=1e-9)
            self.assertLess(np.linalg.eigvalsh(record['raw_hessian_hartree_per_bohr_squared'])[0], 0)
            self.assertEqual(free, record['free_components'])
        self.assertEqual(26, len(samples))
        self.assertTrue(all(np.array_equal(p[0], original[0]) for p in samples))
        np.testing.assert_array_equal(samples[-1], original)
        np.testing.assert_array_equal(xyz, original)

    def test_nonfinite_force_cannot_become_a_curvature_result(self):
        import numpy as np
        from constraint_reference import central_gradient_hessian_reference
        with self.assertRaisesRegex(ValueError, 'invalid energy or gradient'):
            central_gradient_hessian_reference(
                lambda xyz: (0., np.full_like(xyz, np.nan)), [[0., 0., 0.]],
                [0], .001, bohr_angstrom=.52917720859)


class IndependentWaterCurvatureReference(unittest.TestCase):
    def test_geometric_hessians_match_independent_scalar_differences_in_all_nine_coordinates(self):
        import numpy as np
        from constraint_reference import water_internal_coordinate_derivatives

        xyz = np.array([[.2, -.1, .3], [1.11, .23, -.16], [-.24, .86, .51]])
        values, jacobian, hessians = water_internal_coordinate_derivatives(xyz)

        def scalar_coordinates(flat):
            positions = flat.reshape(3, 3)
            first, second = positions[1:] - positions[0]
            a, b = np.linalg.norm(first), np.linalg.norm(second)
            return np.array([a, b, math.acos(float(first @ second)/(a*b))])

        flat = xyz.ravel()
        basis = np.eye(9)
        jacobian_fd = np.column_stack([
            (scalar_coordinates(flat+1e-6*e)-scalar_coordinates(flat-1e-6*e))/2e-6
            for e in basis])
        np.testing.assert_allclose(values, scalar_coordinates(flat), atol=1e-14, rtol=0)
        np.testing.assert_allclose(jacobian, jacobian_fd, atol=3e-10, rtol=0)
        step = 2e-4
        finite = np.empty((3, 9, 9))
        for i in range(9):
            for j in range(9):
                finite[:, i, j] = (
                    scalar_coordinates(flat+step*basis[i]+step*basis[j])
                    - scalar_coordinates(flat+step*basis[i]-step*basis[j])
                    - scalar_coordinates(flat-step*basis[i]+step*basis[j])
                    + scalar_coordinates(flat-step*basis[i]-step*basis[j]))/(4*step**2)
        np.testing.assert_allclose(hessians, finite, atol=3e-7, rtol=0)
        for direction in np.tile(np.eye(3), (3, 1)).T:
            np.testing.assert_allclose(hessians @ direction, 0, atol=2e-15, rtol=0)
        # Oxygen derivatives remain explicit despite translational invariance;
        # no frozen atom or rigid mode is silently removed by the oracle.
        self.assertEqual(hessians.shape, (3, 9, 9))
        self.assertGreater(float(np.max(abs(hessians[:, :3]))), .1)

    def test_degenerate_geometry_cannot_produce_a_curvature_reference(self):
        from constraint_reference import water_internal_coordinate_derivatives
        for coordinates in ([[0, 0, 0], [1, 0, 0], [-1, 0, 0]],
                            [[0, 0, 0], [0, 0, 0], [0, 1, 0]],
                            [[0, 0, 0], [1, 0, 0], [0, float('nan'), 0]]):
            with self.subTest(coordinates=coordinates), self.assertRaises(ValueError):
                water_internal_coordinate_derivatives(coordinates)


class IndependentWaterForceReference(unittest.TestCase):
    def project(self, xyz, gradient):
        from constraint_reference import water_bond_angle_tangent_gradient
        return water_bond_angle_tangent_gradient(xyz, gradient)

    def test_known_normal_forces_vanish_and_free_bond_force_is_retained(self):
        import numpy as np
        xyz = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        normal = np.array([[100., -200., 300.], [2., -3., 0.], [-3., 0., 0.]])
        # Allow floating-point QR roundoff, far below the unchanged force gate.
        np.testing.assert_allclose(self.project(xyz, normal), 0., atol=1e-14)
        tangent = np.array([[0., 0., 0.], [0., 0., .25], [0., .7, -.3]])
        np.testing.assert_allclose(self.project(xyz, normal + tangent), tangent, atol=1e-14)

    def test_analytic_projection_matches_independent_coordinate_differences(self):
        import numpy as np
        xyz = np.array([[.3, -.2, .4], [1.1, .1, .8], [-.1, .9, .6]])
        gradient = np.array([[7., 9., -2.], [.3, -.5, .7], [-.8, .1, -.2]])

        def coordinates(free):
            first, second = free.reshape(2, 3) - xyz[0]
            return np.array([np.linalg.norm(first),
                             np.arccos(np.dot(first, second)
                                       / (np.linalg.norm(first) * np.linalg.norm(second)))])

        free = xyz[1:].ravel().copy()
        delta = np.eye(6) * 1e-6
        jacobian = np.column_stack([(coordinates(free + step) - coordinates(free - step))
                                    / 2e-6 for step in delta])
        raw = gradient[1:].ravel()
        multipliers = np.linalg.lstsq(jacobian.T, raw, rcond=None)[0]
        expected = np.zeros((3, 3))
        expected[1:] = (raw - jacobian.T @ multipliers).reshape(2, 3)
        np.testing.assert_allclose(self.project(xyz, gradient), expected, rtol=0, atol=2e-9)

    def test_projected_vectors_follow_proper_rotation_and_translation_without_mutation(self):
        import numpy as np
        xyz = np.array([[.3, -.2, .4], [1.1, .1, .8], [-.1, .9, .6]])
        gradient = np.array([[7., 9., -2.], [.3, -.5, .7], [-.8, .1, -.2]])
        original_xyz, original_gradient = xyz.copy(), gradient.copy()
        rotation = np.array([[0., -1., 0.], [0., 0., 1.], [-1., 0., 0.]])
        self.assertAlmostEqual(1., np.linalg.det(rotation))
        reference = self.project(xyz, gradient)
        actual = self.project(xyz @ rotation.T + [3., -4., 5.], gradient @ rotation.T)
        np.testing.assert_allclose(actual, reference @ rotation.T, rtol=0, atol=2e-15)
        np.testing.assert_array_equal(xyz, original_xyz)
        np.testing.assert_array_equal(gradient, original_gradient)

    def test_malformed_or_undefined_geometries_cannot_supply_stationarity_proof(self):
        import numpy as np
        xyz = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]
        for invalid_xyz, gradient in [
                (xyz[:2], np.zeros((3, 3))), (xyz, np.zeros((2, 3))),
                ([[0., 0., 0.], [0., 0., 0.], [0., 1., 0.]], np.zeros((3, 3))),
                ([[0., 0., 0.], [1., 0., 0.], [-1., 0., 0.]], np.zeros((3, 3))),
                ([[0., 0., 0.], [1., 0., 0.], [float('nan'), 1., 0.]], np.zeros((3, 3))),
                (xyz, np.full((3, 3), float('inf')))]:
            with self.subTest(xyz=invalid_xyz, gradient=gradient):
                with self.assertRaises(ValueError):
                    self.project(invalid_xyz, gradient)


class ScanSubmissionSource(unittest.TestCase):
    def setUp(self):
        self.fixture = Path(__file__).with_name('fixtures') / 'pyscf-h2-scan-source.json'
        self.result = read_quantum_output(self.fixture)
        self.request = json.loads(self.fixture.with_suffix('.request.json').read_text())

    def replay_completion(self, request):
        """Replay an archived result notification; no controller or engine is run."""
        from types import SimpleNamespace
        from czy_workbench.molecular_ui import MolecularWorkspace
        notices = []
        previous = object()
        display = SimpleNamespace(setText=lambda text:None, text=lambda:'archived notification replay')
        controller = SimpleNamespace(busy=lambda:False, records=[dict(
            id='archived-notification-replay', status='process_succeeded', directory=str(self.fixture.parent))])
        source = copy.deepcopy(self.result)
        workspace = SimpleNamespace(
            wb=SimpleNamespace(controller=controller, notice=notices.append),
            job=dict(id='archived-notification-replay', operation='pyscf', stamp=('replay', 'source'),
                     quantum_draft={}, bundle=dict(text=json.dumps(request), metadata=dict(task='scan'))),
            result_status=display, optimization_status=display, external_result=previous,
            show_result_kind=lambda kind:None, update_quantum_summary=lambda:None,
            tabs=SimpleNamespace(setCurrentIndex=lambda index:None))
        with patch('czy_workbench.molecular_ui.read_quantum_output', return_value=source):
            MolecularWorkspace.job_changed(workspace)
        return workspace, previous, source, notices

    def test_archived_scan_cannot_replace_result_for_a_different_submitted_geometry(self):
        submitted = copy.deepcopy(self.request)
        submitted['atoms'][1]['x'] += .1
        workspace, previous, source, notices = self.replay_completion(submitted)
        self.assertIs(previous, workspace.external_result)
        self.assertEqual(1, len(notices))
        self.assertIn('扫描结果的来源结构', notices[0])

    def test_archived_scan_notification_for_its_actual_submission_is_still_accepted(self):
        origin = json.loads(self.fixture.with_suffix('.provenance.json').read_text())
        self.assertEqual(origin['result_sha256'], hashlib.sha256(self.fixture.read_bytes()).hexdigest())
        self.assertEqual(origin['request_sha256'], hashlib.sha256(self.fixture.with_suffix('.request.json').read_bytes()).hexdigest())
        workspace, previous, source, notices = self.replay_completion(self.request)
        self.assertIs(source, workspace.external_result)
        self.assertEqual([], notices)

    def test_same_elements_do_not_substitute_for_source_ids_isotopes_freeze_or_settings(self):
        from czy_workbench.electronic_paths import validate_scan_report
        for mutate in [lambda r:r['atoms'][0].update(atom_id='different-source-id'),
                       lambda r:r['atoms'][0].update(isotope=2),
                       lambda r:r.update(frozen_indices=[0]),
                       lambda r:r['settings'].update(max_steps=499),
                       lambda r:r['settings'].update(engine='cp2k')]:
            submitted = copy.deepcopy(self.request)
            mutate(submitted)
            with self.subTest(submitted=submitted):
                with self.assertRaisesRegex(ValueError, '扫描结果的来源结构'):
                    validate_scan_report(self.result, submitted)

    def test_original_cp2k_submission_accepts_equal_integer_float_coordinates(self):
        from czy_workbench.electronic_paths import validate_scan_report
        result = read_quantum_output(self.fixture.with_name('cp2k-h2-scan-2026.2.json'))
        request = dict(atoms=copy.deepcopy(result['scan']['source_atoms']),
                       settings=copy.deepcopy(result['calculation']),
                       frozen_indices=list(result['scan']['frozen_indices_zero_based']))
        for atom in request['atoms']:
            for key in ('x', 'y', 'z'):
                if float(atom[key]).is_integer():
                    atom[key] = int(atom[key])
        before = copy.deepcopy((result, request))
        validate_scan_report(result, request)
        self.assertEqual(before, (result, request))


class GTHStatePreflight(unittest.TestCase):
    def request(self, elements, charge, multiplicity, engine='cp2k'):
        return dict(atoms=[dict(element=element, x=float(i), y=0., z=0.)
                           for i, element in enumerate(elements)],
                    settings=dict(engine=engine, task='sp', method='PBE',
                                  basis='DZVP-MOLOPT-SR-GTH' if engine=='cp2k' else 'sto-3g',
                                  charge=charge, multiplicity=multiplicity, threads=2))

    def test_frozen_core_electrons_cannot_supply_requested_spin(self):
        for elements, charge, multiplicity in [(['Br'], 0, 36), (['I'], 0, 54),
                                                 (['C', 'Br'], 0, 42)]:
            with self.subTest(elements=elements, multiplicity=multiplicity):
                request=self.request(elements, charge, multiplicity)
                original=copy.deepcopy(request)
                with self.assertRaisesRegex(ValueError, 'GTH.*价电子'):
                    build_input(request['atoms'], request['settings'])
                self.assertEqual(original, request)

    def test_removing_the_entire_valence_or_core_is_refused(self):
        for element, charge, multiplicity in [('C', 4, 1), ('C', 5, 2), ('O', 7, 2)]:
            with self.subTest(element=element, charge=charge):
                request=self.request([element], charge, multiplicity)
                with self.assertRaisesRegex(ValueError, 'GTH.*价电子'):
                    build_input(request['atoms'], request['settings'])

    def test_admissible_charged_open_shell_and_upper_spin_bounds_are_retained(self):
        for elements, charge, multiplicity in [(['Br'], 0, 2), (['Br'], 0, 8),
                                               (['C'], 3, 2), (['O'], -1, 2),
                                               (['C', 'O'], 0, 1), (['Br', 'Br'], 0, 15),
                                               (['C', 'Br'], 1, 11)]:
            with self.subTest(elements=elements, charge=charge, multiplicity=multiplicity):
                request=self.request(elements, charge, multiplicity)
                original=copy.deepcopy(request)
                bundle=build_input(request['atoms'], request['settings'])
                self.assertIn(f'CHARGE {charge}\n', bundle['text'])
                self.assertIn(f'MULTIPLICITY {multiplicity}\n', bundle['text'])
                self.assertEqual(original, request)

    def test_the_gth_limit_does_not_replace_all_electron_state_validation(self):
        from czy_workbench.molecular_quantum import validate_state
        for engine in ['pyscf', 'gaussian', 'orca']:
            with self.subTest(engine=engine):
                request=self.request(['Br'], 0, 36, engine)
                self.assertEqual(35, validate_state(request['atoms'], 0, 36))
                self.assertEqual(engine, build_input(request['atoms'], request['settings'])['metadata']['engine'])

    def test_direct_worker_refuses_before_any_force_environment_or_output(self):
        request=self.request(['Br'], 0, 36)
        original=copy.deepcopy(request)
        with tempfile.TemporaryDirectory() as temporary:
            with contextlib.chdir(temporary), patch('czy_workbench.cp2k_backend._get_runtime') as runtime:
                with self.assertRaisesRegex(ValueError, 'GTH.*价电子'):
                    execute(request)
                runtime.assert_not_called()
                self.assertEqual([], list(Path(temporary).iterdir()))
        self.assertEqual(original, request)

    def test_saved_result_cannot_bypass_the_registered_gth_state_preflight(self):
        fixture = Path(__file__).with_name('fixtures') / 'cp2k-h2-equality-2026.2.json'
        source_hash = hashlib.sha256(fixture.read_bytes()).hexdigest()
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / 'NEVER_EXECUTED-impossible-Br2-EXPECTED-REFUSAL.json'
            path.write_text(json.dumps(_impossible_saved_gth_state()))
            before = path.read_bytes()
            with self.assertRaisesRegex(ValueError, 'GTH.*价电子'):
                read_quantum_output(path)
            self.assertEqual(before, path.read_bytes())
        self.assertEqual(source_hash, hashlib.sha256(fixture.read_bytes()).hexdigest())


class FeasibleInitialGeometry(unittest.TestCase):
    def _run_in_scientific_environment(self):
        if importlib.util.find_spec('scipy') is not None:
            return False
        from czy_workbench import core
        program = core.configuration()['chemical_python']
        self.assertNotEqual(Path(program).resolve(), Path(sys.executable).resolve(),
                            'The configured scientific environment needs SciPy')
        selected = type(self).__name__ + '.' + self._testMethodName
        process = subprocess.run(
            [program, '-B', str(Path(__file__).resolve()), selected], cwd=ROOT,
            env=core.environment(program, threads=2), text=True, capture_output=True, timeout=30)
        self.assertEqual(0, process.returncode, process.stdout + process.stderr)
        return True

    def test_feasible_start_keeps_frozen_atoms_and_still_needs_physical_relaxation(self):
        if self._run_in_scientific_environment():
            return
        from czy_workbench.molecular_constraints import minimize_equalities
        theta = math.radians(110.)
        xyz = [[0., 0., 0.], [.98, 0., 0.], [1.1 * math.cos(theta), 1.1 * math.sin(theta), 0.]]
        original = copy.deepcopy(xyz)
        ids = ['O', 'H1', 'H2']
        rows = [dict(kind='A', atom_ids=['H1', 'O', 'H2'], target=105.)]
        prepared, geometry = _closest_geometry_reference(xyz, ids, rows, ['O', 'H1'], 100)
        self.assertTrue(geometry['converged'])
        self.assertEqual(original, xyz)
        self.assertEqual(original[:2], prepared[:2])
        self.assertGreater(math.dist(prepared[0], prepared[2]), 1.09)
        target = [.97 * math.cos(math.radians(105.)), .97 * math.sin(math.radians(105.)), 0.]

        class HarmonicPotential:
            def CalcEnergy(self, positions):
                return .5 * sum((value - goal) ** 2 for value, goal in zip(positions[6:], target))

            def CalcGrad(self, positions):
                return [0.] * 6 + [value - goal for value, goal in zip(positions[6:], target)]

        final, physical = minimize_equalities(
            HarmonicPotential(), prepared, ids, rows, ['O', 'H1'], 100,
            gradient_tolerance=1e-8, energy_unit='hartree', solver_ftol=1e-12)
        self.assertTrue(physical['converged'])
        self.assertFalse(physical['penalty_energy_used'])
        self.assertEqual(original[:2], final[:2])
        self.assertAlmostEqual(.97, math.dist(final[0], final[2]), delta=1e-8)
        self.assertLess(physical['energy_value'], 1e-16)

    def test_conflict_and_iteration_limit_cannot_be_reported_as_a_feasible_start(self):
        if self._run_in_scientific_environment():
            return
        xyz = [[0., 0., 0.], [.8, 0., 0.]]
        rows = [dict(kind='B', atom_ids=['a', 'b'], target=.85)]
        with self.assertRaisesRegex(ValueError, '冻结.*冲突'):
            _closest_geometry_reference(xyz, ['a', 'b'], rows, ['a', 'b'], 100)
        _, limited = _closest_geometry_reference(xyz, ['a', 'b'], rows, ['a'], 1)
        self.assertFalse(limited['converged'])
        self.assertEqual([[0., 0., 0.], [.8, 0., 0.]], xyz)

    def test_three_axes_and_wrapped_torsions_keep_the_original_fixed_centers(self):
        if self._run_in_scientific_environment():
            return
        from czy_workbench.molecular_geometry import angular_difference, coordinate_value
        angle = math.radians(110.)
        xyz = [[0., 0., 0.], [.98, 0., 0.], [1.1 * math.cos(angle), 1.1 * math.sin(angle), 0.]]
        rows = [dict(kind='B', atom_ids=['O', h], target=.96) for h in ['H1', 'H2']]
        rows.append(dict(kind='A', atom_ids=['H1', 'O', 'H2'], target=105.))
        prepared, report = _closest_geometry_reference(xyz, ['O', 'H1', 'H2'], rows, ['O'], 100)
        self.assertTrue(report['converged'])
        self.assertTrue(all(row['satisfied'] for row in report['constraint_observations']))
        self.assertEqual(xyz[0], prepared[0])

        angle, torsion = math.radians(101.), math.radians(170.)
        ids = ['H1', 'O1', 'O2', 'H2']
        xyz = [[.96 * math.cos(angle), .96 * math.sin(angle), 0.], [0., 0., 0.], [1.45, 0., 0.],
               [1.45 - .96 * math.cos(angle), .96 * math.sin(angle) * math.cos(torsion),
                .96 * math.sin(angle) * math.sin(torsion)]]
        fixed = [dict(kind='B', atom_ids=pair, target=value) for pair, value in
                 [(['H1', 'O1'], .96), (['O1', 'O2'], 1.45), (['O2', 'H2'], .96)]]
        fixed += [dict(kind='A', atom_ids=group, target=101.) for group in
                  [['H1', 'O1', 'O2'], ['O1', 'O2', 'H2']]]
        for target in [-180., -170.]:
            before = copy.deepcopy(xyz)
            xyz, report = _closest_geometry_reference(
                xyz, ids, fixed + [dict(kind='D', atom_ids=ids, target=target)], ['O1', 'O2'], 100)
            self.assertTrue(report['converged'])
            self.assertTrue(all(row['satisfied'] for row in report['constraint_observations']))
            self.assertEqual(before[1:3], xyz[1:3])
            self.assertLess(abs(angular_difference(coordinate_value(xyz, 'D', [0, 1, 2, 3]), target)), 1e-3)

    def test_preparation_metadata_cannot_replace_physical_energy_or_change_the_source(self):
        if self._run_in_scientific_environment():
            return
        original = json.loads((Path(__file__).with_name('fixtures') / 'cp2k-h2-equality-2026.2.json').read_text())
        ids = original['atom_ids']
        source = [[atom[key] for key in ('x', 'y', 'z')] for atom in original['source_atoms']]
        rows = [dict(kind=row['kind'], atom_ids=[ids[i] for i in row['atom_indices']], target=row['target'])
                for row in original['calculation']['internal_constraints']]
        frozen_ids = [ids[i] for i in original['frozen_indices_zero_based']]
        prepared, optimization = _closest_geometry_reference(source, ids, rows, frozen_ids, 100)
        record = dict(kind='closest_feasible_cartesian_start', coordinate_unit='angstrom', physical_energy_included=False,
                      source_coordinates_angstrom=source, prepared_coordinates_angstrom=prepared, optimization=optimization)
        original['optimization']['initial_geometry_preparation'] = record
        validate_result(copy.deepcopy(original), None)
        mutations = [lambda r:r.update(physical_energy_included=True),
                     lambda r:r.update(coordinate_unit='bohr'),
                     lambda r:r['source_coordinates_angstrom'][0].__setitem__(0, .1),
                     lambda r:r['source_coordinates_angstrom'][0].__setitem__(0, False),
                     lambda r:r['prepared_coordinates_angstrom'][0].__setitem__(0, 1e-12),
                     lambda r:r['optimization'].update(energy_unit='hartree'),
                     lambda r:r['optimization'].update(energy_value=1.),
                     lambda r:r['optimization'].update(max_projected_gradient=1.),
                     lambda r:r['optimization'].update(projected_gradient_tolerance=1e-3),
                     lambda r:r['optimization'].update(converged=False)]
        for index, mutate in enumerate(mutations):
            data = copy.deepcopy(original)
            mutate(data['optimization']['initial_geometry_preparation'])
            with self.subTest(mutation=index), self.assertRaises(ValueError):
                validate_result(data, None)


class CP2KAdapterContracts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path = Path(__file__).with_name('fixtures') / 'cp2k-h2-equality-2026.2.json'
        cls.result = json.loads(cls.path.read_text())

    def test_exact_executed_fixture_remains_constrained_not_fully_stationary(self):
        origin = json.loads(self.path.with_suffix('.provenance.json').read_text())
        self.assertEqual(origin['source_sha256'], hashlib.sha256(self.path.read_bytes()).hexdigest())
        result = read_quantum_output(self.path)
        self.assertEqual('CP2K', result['engine'])
        self.assertTrue(result['optimized'])
        self.assertTrue(result['adoption_eligible'])
        self.assertFalse(result['stationary_geometry'])
        self.assertNotIn('orbitals', result)
        self.assertNotIn('mulliken_charges_e', result)

    def test_pyscf_bohr_and_relaxed_gradient_threshold_cannot_relabel_cp2k_proof(self):
        for mutate in [lambda r:r.update(bohr_angstrom=.52917721092),
                       lambda r:r['optimization'].update(projected_gradient_tolerance=.01),
                       lambda r:r['optimization'].update(gradient_tolerance_hartree_per_bohr=.001),
                       lambda r:r['optimization'].update(projected_gradient_hartree_per_bohr=.001),
                       lambda r:r['engine_identity'].update(bohr_angstrom=.52917721092)]:
            result = copy.deepcopy(self.result)
            mutate(result)
            with self.assertRaises(ValueError):
                validate_result(result, None)

    def test_recorded_projected_gradient_is_checked_against_actual_free_atom_forces(self):
        data = copy.deepcopy(self.result)
        data['gradient_hartree_per_bohr'][1][1] = 1.
        with self.assertRaisesRegex(ValueError, '投影梯度'):
            validate_result(data, None)
        # Constrained reaction forces and frozen components are excluded
        # by the same projection, rather than by weakening its threshold.
        data = copy.deepcopy(self.result)
        data['gradient_hartree_per_bohr'][0][1] = 1.
        data['gradient_hartree_per_bohr'][1][0] += 1.
        validate_result(data, None)

    def test_original_energy_must_match_the_first_physical_evaluation(self):
        data = copy.deepcopy(self.result)
        data['optimization']['energy_before'] = 0.
        with self.assertRaisesRegex(ValueError, '首个物理评估'):
            validate_result(data, None)

    def test_source_coordinate_digest_is_required_and_must_match_the_saved_source(self):
        for digest in [None, True, {}, '0' * 64, self.result['source_coordinates_sha256'].upper()]:
            with self.subTest(digest=digest):
                data = copy.deepcopy(self.result)
                data['source_coordinates_sha256'] = digest
                with self.assertRaisesRegex(ValueError, '原始输入坐标.*来源指纹'):
                    validate_result(data, None)
        data = copy.deepcopy(self.result)
        del data['source_coordinates_sha256']
        with self.assertRaisesRegex(ValueError, '原始输入坐标.*来源指纹'):
            validate_result(data, None)

    def test_fixed_frame_cannot_hide_a_changed_nonfrozen_source_coordinate(self):
        data = copy.deepcopy(self.result)
        data['frame_atoms'] = copy.deepcopy(data['source_atoms'])
        validate_result(copy.deepcopy(data), None)
        data['source_atoms'][1]['x'] += .1
        with self.assertRaisesRegex(ValueError, '原始输入坐标.*来源指纹'):
            validate_result(data, None)

    def test_existing_scan_number_encodings_keep_the_same_source_geometry(self):
        path = self.path.with_name('cp2k-h2-scan-2026.2.json')
        for task in ['opt', 'scan']:
            data = copy.deepcopy(self.result) if task == 'opt' else json.loads(path.read_text())
            for atom in data['source_atoms']:
                for key in ['x', 'y', 'z']:
                    if atom[key].is_integer():
                        atom[key] = int(atom[key])
            source = [[atom[key] for key in ['x', 'y', 'z']] for atom in data['source_atoms']]
            for coordinates in [source, [[float(value) for value in row] for row in source]]:
                with self.subTest(task=task, coordinates=coordinates):
                    data['source_coordinates_sha256'] = hashlib.sha256(json.dumps(coordinates).encode()).hexdigest()
                    validate_result(copy.deepcopy(data), None)

    def test_native_input_cannot_coerce_a_noninteger_optimization_limit(self):
        settings = dict(self.result['calculation'], internal_constraints=[])
        original = copy.deepcopy(settings)
        for maximum in [True, False, '20', 20.5, None, 0, -1, 2001, float('inf')]:
            with self.subTest(maximum=maximum):
                with self.assertRaisesRegex(ValueError, '量化优化步数'):
                    build_input(self.result['source_atoms'], dict(settings, max_steps=maximum))
        for maximum in [1, 37, 1234, 2000]:
            with self.subTest(maximum=maximum):
                bundle = build_input(self.result['source_atoms'], dict(settings, max_steps=maximum))
                self.assertIn(f'    MAX_ITER {maximum}\n', bundle['text'])
        settings.pop('max_steps')
        self.assertIn('    MAX_ITER 200\n', build_input(self.result['source_atoms'], settings)['text'])
        self.assertEqual(original, dict(settings, max_steps=original['max_steps']))

    def test_saved_result_requires_an_exact_supported_iteration_budget(self):
        for maximum in [True, False, '30', 30.5, None, 0, -1, 2001]:
            with self.subTest(maximum=maximum):
                data = copy.deepcopy(self.result)
                data['calculation']['max_steps'] = maximum
                with self.assertRaisesRegex(ValueError, '量化优化步数'):
                    validate_result(data, None)
        legacy = copy.deepcopy(self.result)
        legacy['calculation'].pop('max_steps')
        validate_result(legacy, None)

    def test_recorded_native_iterations_cannot_exceed_the_declared_budget(self):
        for iterations in [None, True, 2.0, -1, self.result['calculation']['max_steps'] + 1]:
            with self.subTest(iterations=iterations):
                data = copy.deepcopy(self.result)
                data['optimization']['iterations'] = iterations
                with self.assertRaisesRegex(ValueError, '优化步数记录'):
                    validate_result(data, None)

    def test_frozen_or_target_changes_in_actual_geometry_are_rejected(self):
        for mutate in [lambda r:r['atoms'][0].update(y=1e-12),
                       lambda r:r['atoms'][1].update(x=.87),
                       lambda r:r['calculation']['internal_constraints'][0].update(target=.87),
                       lambda r:r.update(stationary_geometry=True),
                       lambda r:r['projection']['cell_angstrom'].__setitem__(0, 20.)]:
            result = copy.deepcopy(self.result)
            mutate(result)
            with self.assertRaises(ValueError):
                validate_result(result, None)

    def test_invalid_scientific_requests_fail_before_loading_a_library(self):
        request = dict(atoms=copy.deepcopy(self.result['source_atoms']),
                       settings=copy.deepcopy(self.result['calculation']), frozen_indices=[0])
        invalid = [dict(frozen_indices=[0, 1]), dict(frozen_indices=[0, 0]),
                   dict(settings=dict(request['settings'], internal_constraints=[
                       dict(kind='B', atom_indices=[0, 1], target=.85),
                       dict(kind='B', atom_indices=[1, 0], target=.85)])),
                   dict(settings=dict(request['settings'], solvent=dict(model='IEF-PCM')))]
        for extra in invalid:
            with self.subTest(extra=extra), tempfile.TemporaryDirectory() as folder, contextlib.chdir(folder):
                with patch('czy_workbench.cp2k_backend._get_runtime') as runtime:
                    with self.assertRaises(ValueError):
                        execute(dict(request, **extra))
                    runtime.assert_not_called()
                self.assertFalse(Path('cp2k.out').exists())

    def test_native_constraint_input_remains_closed_pending_full_route_validation(self):
        with self.assertRaisesRegex(ValueError, '尚未核验内坐标'):
            build_input(self.result['source_atoms'], self.result['calculation'], [0])

    def test_closed_force_environment_cannot_start_another_native_call(self):
        potential = object.__new__(Potential)
        potential.closed = True
        with patch('czy_workbench.cp2k_backend._get_runtime') as runtime:
            with self.assertRaisesRegex(ValueError, '力环境已关闭'):
                potential.CalcEnergy([0., 0., 0., .9, 0., 0.])
            runtime.assert_not_called()

    def test_unhashable_identity_is_a_scientific_refusal(self):
        result = copy.deepcopy(self.result)
        result['atom_ids'][0] = []
        with self.assertRaises(ValueError):
            validate_result(result, None)

    def test_scan_warm_start_uses_the_original_cell_and_translation(self):
        atoms = copy.deepcopy(self.result['source_atoms'])
        settings = dict(self.result['calculation'], task='sp', internal_constraints=[])
        original = build_input(atoms, settings)
        changed = copy.deepcopy(atoms)
        changed[1]['x'] = .85
        automatic = build_input(changed, settings)
        self.assertNotEqual(original['metadata']['cell_angstrom'], automatic['metadata']['cell_angstrom'])
        fixed = build_input(changed, settings, frame_atoms=atoms)
        self.assertEqual(original['metadata'], fixed['metadata'])
        self.assertNotEqual(original['text'], fixed['text'])

    def test_fixed_cell_source_cannot_change_nuclear_or_atom_identity(self):
        atoms = copy.deepcopy(self.result['source_atoms'])
        settings = dict(self.result['calculation'], task='sp', internal_constraints=[])
        for mutate in [lambda frame:frame[1].update(element='He'),
                       lambda frame:frame[1].update(atom_id='another-H'),
                       lambda frame:frame[1].update(x=float('nan'))]:
            frame = copy.deepcopy(atoms)
            mutate(frame)
            with self.assertRaises(ValueError):
                build_input(atoms, settings, frame_atoms=frame)

    def test_outside_fixed_cell_refuses_before_library_initialization(self):
        atoms = copy.deepcopy(self.result['source_atoms'])
        outside = copy.deepcopy(atoms)
        outside[1]['x'] = 40.
        settings = dict(self.result['calculation'], task='sp', internal_constraints=[])
        with tempfile.TemporaryDirectory() as folder, contextlib.chdir(folder):
            potential = Potential(outside, settings, frame_atoms=atoms)
            with patch('czy_workbench.cp2k_backend._get_runtime') as runtime:
                with self.assertRaisesRegex(ValueError, '超出固定非周期计算盒'):
                    potential.CalcEnergy([atom[key] for atom in outside for key in ('x', 'y', 'z')])
                runtime.assert_not_called()
            potential.close()
            self.assertFalse(Path('cp2k.out').exists())

    def test_actual_scan_retains_one_frame_and_real_evaluation_counts(self):
        path = self.path.with_name('cp2k-h2-scan-2026.2.json')
        result = read_quantum_output(path)
        self.assertTrue(result['scan']['complete'])
        self.assertFalse(result['adoption_eligible'])
        self.assertEqual(4, result['evaluations'])
        self.assertEqual([.8, .85], [point['target'] for point in result['scan']['points']])
        self.assertTrue(all(point['projection'] == result['projection'] for point in result['scan']['points']))
        self.assertTrue(all(point['validated_references'] == result['validated_references'] for point in result['scan']['points']))

    def test_actual_scan_refuses_cell_reference_and_gradient_annotation_changes(self):
        original = json.loads(self.path.with_name('cp2k-h2-scan-2026.2.json').read_text())
        mutations = [lambda r:r['scan']['points'][0]['projection']['cell_angstrom'].__setitem__(0, 16.),
                     lambda r:r['scan']['points'][0]['validated_references'][0].update(sha256='0'*64),
                     lambda r:r['scan']['points'][0]['optimization'].update(projected_gradient_tolerance=4.5e-4/.52917721092),
                     lambda r:r['scan']['points'][0]['gradient_hartree_per_bohr'][1].__setitem__(1, 1.),
                     lambda r:r['scan']['points'][0]['optimization'].update(projected_gradient_hartree_per_bohr=.001),
                     lambda r:r['scan']['points'][0]['optimization'].update(energy_value=0.),
                     lambda r:r['scan']['points'][0]['optimization'].update(energy_unit='kcal/mol'),
                     lambda r:r.update(evaluations=2),
                     lambda r:r['gradient_hartree_per_bohr'][0].__setitem__(0, .01)]
        for mutate in mutations:
            result = copy.deepcopy(original)
            mutate(result)
            with self.assertRaises(ValueError):
                validate_result(result, None)

    def test_every_converged_cp2k_scan_point_needs_its_native_optimization_evidence(self):
        original = json.loads(self.path.with_name('cp2k-h2-scan-2026.2.json').read_text())
        for index in range(len(original['scan']['points'])):
            for missing in ['null', 'absent']:
                with self.subTest(point=index, missing=missing):
                    data = copy.deepcopy(original)
                    point = data['scan']['points'][index]
                    if missing == 'null':
                        point['optimization'] = None
                    else:
                        del point['optimization']
                    with self.assertRaisesRegex(ValueError, '扫描点缺少真实等式优化收敛证据'):
                        validate_result(data, None)

    def test_every_cp2k_scan_point_obeys_the_declared_native_iteration_budget(self):
        original = json.loads(self.path.with_name('cp2k-h2-scan-2026.2.json').read_text())
        for index in range(len(original['scan']['points'])):
            for iterations in [None, True, 2.0, -1, original['calculation']['max_steps'] + 1]:
                with self.subTest(point=index, iterations=iterations):
                    data = copy.deepcopy(original)
                    data['scan']['points'][index]['optimization']['iterations'] = iterations
                    with self.assertRaisesRegex(ValueError, '优化步数记录.*计算上限'):
                        validate_result(data, None)

    def test_slsqp_native_status_and_success_must_agree_for_opt_and_scan_points(self):
        scan = json.loads(self.path.with_name('cp2k-h2-scan-2026.2.json').read_text())
        for location in ['opt', 0, 1]:
            for status, success in [(None, True), (True, True), (0., True), (9, True), (0, False)]:
                with self.subTest(location=location, status=status, success=success):
                    data = copy.deepcopy(self.result if location == 'opt' else scan)
                    optimization = (data['optimization'] if location == 'opt'
                                    else data['scan']['points'][location]['optimization'])
                    optimization.update(solver_status=status, solver_success=success)
                    if location == 'opt' and not success:
                        data['optimized'] = optimization['converged'] = False
                    with self.assertRaises(ValueError):
                        validate_result(data, None)

    def test_scan_point_scf_and_atom_labels_cannot_conflict_with_the_declared_identities(self):
        original = json.loads(self.path.with_name('cp2k-h2-scan-2026.2.json').read_text())
        for index in range(len(original['scan']['points'])):
            for case in ['scf-absent', 'scf-null', 'scf-integer', 'atom-label']:
                with self.subTest(point=index, case=case):
                    data = copy.deepcopy(original)
                    point = data['scan']['points'][index]
                    if case == 'scf-absent':
                        del point['scf_converged']
                    elif case == 'scf-null':
                        point['scf_converged'] = None
                    elif case == 'scf-integer':
                        point['scf_converged'] = 1
                    else:
                        point['atoms'][1]['atom_id'] = 'another-H'
                    with self.assertRaisesRegex(ValueError, '扫描点 SCF 或原子身份不一致'):
                        validate_result(data, None)

    def test_scan_optimizer_constraint_records_are_rechecked_against_actual_geometry(self):
        original = json.loads(self.path.with_name('cp2k-h2-scan-2026.2.json').read_text())
        for index in range(len(original['scan']['points'])):
            for field, value in [('target', .9), ('tolerance', 1.), ('residual', .1), ('value', False)]:
                with self.subTest(point=index, field=field):
                    data = copy.deepcopy(original)
                    data['scan']['points'][index]['optimization']['constraint_observations'][0][field] = value
                    with self.assertRaises(ValueError):
                        validate_result(data, None)

    def test_scan_root_and_report_must_retain_the_same_original_frozen_atoms(self):
        original = json.loads(self.path.with_name('cp2k-h2-scan-2026.2.json').read_text())
        for location in ['root', 'report']:
            with self.subTest(location=location):
                data = copy.deepcopy(original)
                (data if location == 'root' else data['scan'])['frozen_indices_zero_based'] = []
                with self.assertRaisesRegex(ValueError, '扫描冻结原子与原始输入不一致'):
                    validate_result(data, None)

    def test_quantum_execution_deadline_has_explicit_finite_minute_bounds(self):
        from types import SimpleNamespace
        from czy_workbench.molecular_ui import MolecularWorkspace
        def seconds(options):
            return MolecularWorkspace.quantum_runtime_seconds(SimpleNamespace(quantum_options=options))
        self.assertEqual(3600, seconds({}))
        self.assertEqual(60, seconds(dict(run_time_limit_minutes=1)))
        self.assertEqual(86400, seconds(dict(run_time_limit_minutes=1440)))
        for value in [0, -1, 1441, True, None, '60', 60.5, float('inf'), float('nan')]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                seconds(dict(run_time_limit_minutes=value))

    def test_execution_budget_does_not_enter_the_scientific_engine_settings(self):
        from types import SimpleNamespace
        from czy_workbench.molecular_ui import MolecularWorkspace
        def control(value, method):
            return SimpleNamespace(**{method:lambda:value})
        workspace=SimpleNamespace(
            total_charge=control('0','text'),multiplicity=control('1','text'),
            engine=control('pyscf','currentData'),quantum_task=control('sp','currentData'),
            quantum_method=control('HF','text'),basis=control('sto-3g','text'),
            threads=control(2,'value'),max_steps=control(5000,'value'),
            quantum_max_steps=control(20,'value'),
            quantum_options=dict(run_time_limit_minutes=90))
        settings=MolecularWorkspace.quantum_settings(workspace)
        self.assertNotIn('run_time_limit_minutes',settings)
        self.assertEqual(5400,MolecularWorkspace.quantum_runtime_seconds(workspace))

    def test_force_field_steps_cannot_change_quantum_input_or_saved_draft(self):
        from types import SimpleNamespace
        from czy_workbench.molecular_ui import MolecularWorkspace
        def control(value, method):
            return SimpleNamespace(**{method:lambda:value})
        workspace=SimpleNamespace(
            total_charge=control('0','text'),multiplicity=control('1','text'),
            engine=control('pyscf','currentData'),quantum_task=control('opt','currentData'),
            quantum_method=control('HF','text'),basis=control('sto-3g','text'),
            threads=control(2,'value'),max_steps=control(5000,'value'),
            quantum_max_steps=control(1987,'value'),quantum_options={})
        before=MolecularWorkspace.quantum_draft(workspace)
        self.assertEqual(1987,MolecularWorkspace.quantum_settings(workspace)['max_steps'])
        self.assertEqual(1987,before['max_steps'])
        workspace.max_steps=control(3,'value')
        self.assertEqual(before,MolecularWorkspace.quantum_draft(workspace))
        self.assertEqual(1987,MolecularWorkspace.quantum_settings(workspace)['max_steps'])
        workspace.quantum_max_steps=control(17,'value')
        self.assertNotEqual(before,MolecularWorkspace.quantum_draft(workspace))
        self.assertEqual(17,MolecularWorkspace.quantum_settings(workspace)['max_steps'])
        self.assertEqual(3,workspace.max_steps.value())

    def test_invalid_archived_quantum_steps_refuse_before_document_replacement(self):
        from types import SimpleNamespace
        from czy_workbench.molecular_ui import MolecularWorkspace
        notices=[]
        def replace():
            self.fail('Invalid quantum settings reached document replacement')
        workspace=SimpleNamespace(wb=SimpleNamespace(notice=notices.append),
                                  page=SimpleNamespace(history=SimpleNamespace(confirm_replace=replace)))
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'invalid.molcpmpass.json'
            for value in [0,-1,2001,True,None,'20',20.5]:
                payload=dict(kind='molcpmpass_molecule',schema_version=1,coordinate_unit='angstrom',
                             molecule=dict(atom_ids=['a'],coordinates=[[0.,0.,0.]]),
                             quantum=dict(max_steps=value))
                path.write_text(json.dumps(payload))
                digest=hashlib.sha256(path.read_bytes()).hexdigest()
                with self.subTest(value=value):
                    self.assertFalse(MolecularWorkspace.open_document(workspace,path))
                    self.assertIn('量化优化步数',notices[-1])
                    self.assertEqual(digest,hashlib.sha256(path.read_bytes()).hexdigest())
            for value in [None,[],True,20]:
                payload['quantum']=value
                path.write_text(json.dumps(payload))
                with self.subTest(quantum=value):
                    self.assertFalse(MolecularWorkspace.open_document(workspace,path))
                    self.assertIn('量化设置须为对象',notices[-1])

    def test_electronic_options_refuse_closed_or_stale_drafts_before_any_write(self):
        from types import SimpleNamespace
        from czy_workbench.molecular_quantum_options import QuantumOptionsDialog
        for condition, message in [('closed', '已关闭'), ('geometry', '已变化'), ('settings', '已变化')]:
            notices = []
            options = dict(run_time_limit_minutes=90)
            workspace = SimpleNamespace(
                wb=SimpleNamespace(notice=notices.append), quantum_options=options,
                stamp=lambda:('document', 'current'), quantum_draft=lambda:dict(method='PBE'))
            dialog = SimpleNamespace(
                workspace=workspace, closed=condition=='closed',
                source_stamp=('document', 'previous' if condition=='geometry' else 'current'),
                source_draft=dict(method='HF' if condition=='settings' else 'PBE'))
            with self.subTest(condition=condition):
                QuantumOptionsDialog.save(dialog)
                self.assertEqual(1, len(notices))
                self.assertIn(message, notices[0])
                self.assertIs(options, workspace.quantum_options)
                self.assertEqual(dict(run_time_limit_minutes=90), options)


if __name__ == '__main__':
    unittest.main(verbosity=2)
