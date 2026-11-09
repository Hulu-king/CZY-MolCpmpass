"""Finite public-structure force-field workflows through existing native owners.

The GUI, worker, scope reader, adoption, history and archive are real. The
sequential oracle uses direct RDKit and retained finite-difference helpers;
it does not minimize, import the application backend, or certify experiments.
"""
import argparse
import copy
from dataclasses import replace
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback


def digest(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def write(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, allow_nan=False,
                                    indent=2) + '\n', encoding='utf-8')


def load_helper(path):
    spec = importlib.util.spec_from_file_location('retained_numerical_helpers', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def molecular_oracle(request_path, result_path, output, helper_path):
    """No application import; evaluate the full bare potential at exact points."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem, rdCIPLabeler
    helper = load_helper(helper_path)
    request = json.loads(Path(request_path).read_text())
    result = json.loads(Path(result_path).read_text())

    def molecule(block, coordinates):
        mol = Chem.MolFromMolBlock(block, removeHs=False, sanitize=False)
        if mol is None:
            raise ValueError('Oracle cannot read molecular graph')
        for atom, flag in zip(mol.GetAtoms(), request['no_implicit_hydrogens']):
            atom.SetNoImplicit(flag)
        Chem.SanitizeMol(mol)
        for index, point in enumerate(coordinates):
            mol.GetConformer().SetAtomPosition(index, point)
        Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
        rdCIPLabeler.AssignCIPLabels(mol)
        return mol

    before = molecule(request['molblock'], request['coordinates'])
    xyz = [[atom[k] for k in ('x', 'y', 'z')] for atom in result['atoms']]
    after = molecule(result['molblock'], xyz)
    signatures = [helper.graph_signature(mol) for mol in (before, after)]
    cips = [{str(a.GetIdx()): a.GetProp('_CIPCode') for a in mol.GetAtoms()
             if a.HasProp('_CIPCode')} for mol in (before, after)]
    method = request['method']
    if method == 'UFF':
        fields = [AllChem.UFFGetMoleculeForceField(
            mol, ignoreInterfragInteractions=False) for mol in (before, after)]
    elif method in {'MMFF94', 'MMFF94s'}:
        properties = [AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=method)
                      for mol in (before, after)]
        if any(value is None for value in properties):
            raise ValueError('Oracle has no complete parameters for ' + method)
        fields = [AllChem.MMFFGetMoleculeForceField(
            mol, prop, ignoreInterfragInteractions=False)
            for mol, prop in zip((before, after), properties)]
    else:
        raise ValueError('Oracle requires an explicit supported force field')
    if any(field is None for field in fields):
        raise ValueError('Oracle cannot construct the complete ' + method + ' field')
    for field in fields:
        field.Initialize()
    flat = tuple(value for point in xyz for value in point)
    e0 = fields[0].CalcEnergy(tuple(v for p in request['coordinates'] for v in p))
    # Energy immediately precedes gradient at this point: native distance cache.
    e1 = fields[1].CalcEnergy(flat)
    gradient = list(fields[1].CalcGrad(flat))
    samples = helper.finite_difference_samples(fields[1].CalcEnergy, flat, 1e-5)
    comparison = helper.gradient_comparison(gradient, samples, 1e-5, 1e-5)
    fields[1].CalcEnergy(flat)
    gradient_returned = list(fields[1].CalcGrad(flat))
    ids = request['atom_ids']
    fixed = result['optimization']['optimization_scope']['fixed_atom_ids']
    moving_indices = [i for i in range(len(flat)) if ids[i // 3] not in fixed]
    movable_max = max(abs(gradient[i]) for i in moving_indices)
    metadata = result['optimization']
    errors = dict(energy_before=abs(e0 - metadata['energy_before']),
                  energy_after=abs(e1 - metadata['energy_after']),
                  movable_max_gradient=abs(movable_max - metadata['max_gradient_component']))
    checks = dict(
        explicit_method_and_energy_unit_match_request=(metadata['method'] == method and
                                                       metadata['energy_unit'] == 'kcal/mol'),
        graph_and_geometry_perceived_stereo_preserved=signatures[0] == signatures[1] and cips[0] == cips[1],
        metadata_agrees_at_1e_minus_8=all(value <= 1e-8 for value in errors.values()),
        finite_difference_agrees=comparison['all_components_within_absolute_tolerance'],
        full_potential_did_not_increase=e1 <= e0 + 1e-8,
        matched_point_cache_reproduces_gradient=gradient == gradient_returned,
        all_values_finite=all(math.isfinite(v) for v in (e0, e1, *gradient)),
    )
    write(output, dict(rdkit_version=rdBase.rdkitVersion, method=method,
        request_sha256=digest(request_path),
        result_sha256=digest(result_path), energy_unit='kcal/mol', gradient_unit='kcal/mol/angstrom',
        energy_before=e0, energy_after=e1, coordinates_angstrom=xyz,
        full_bare_gradient=gradient, movable_component_indices_0based=moving_indices,
        raw_movable_max_gradient=movable_max,
        raw_gradient_within_1e_minus_4_diagnostic_only=movable_max <= 1e-4,
        raw_gradient_is_not_a_new_native_success_policy=True,
        metadata_absolute_errors=errors, graph_signatures=signatures, cip_labels=cips,
        step_angstrom=1e-5, finite_difference_scalar_energies=samples,
        finite_difference_comparison=comparison, checks=checks, passed=all(checks.values())))
    return 0 if all(checks.values()) else 2


def native_workflows(args):
    source = Path(args.source).resolve()
    protocol_path = Path(args.protocol).resolve()
    protocol = json.loads(protocol_path.read_text())
    method = protocol['method']
    assert method in {'UFF', 'MMFF94', 'MMFF94s'}
    matrix_path = Path(protocol['matrix_path'])
    assert digest(matrix_path) == protocol['matrix_sha256']
    assert digest(Path(__file__)) == protocol['driver_sha256']
    assert digest(args.numerical_helper) == protocol['numerical_helper_sha256']
    matrix = json.loads(matrix_path.read_text())
    assert len(matrix['molecules']) == 16 and protocol['scopes'] == ['whole', 'selection', 'outside']
    out = Path(args.output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    os.environ['CZY_MOLCPMPASS_SESSION_ROOT'] = str(out / 'sessions')
    sys.path.insert(0, str(source))
    from PySide6.QtCore import QEventLoop, QTimer, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QToolBar
    from czy_workbench import core
    from czy_workbench.molecular_geometry import validate_optimization_scope_result
    from czy_workbench.standalone import create_window
    assert Path(core.__file__).resolve() == source / 'czy_workbench/core.py'
    core.SETTINGS = out / 'settings.json'
    app = QApplication([])
    project = out / 'project'
    project.mkdir()
    window, _ = create_window(app, str(project), native_only=True,
                              preferences=out / 'preferences.json')
    window.resize(1440, 960)
    window.show()
    wb = window.workbench
    page = wb.structure
    studio = wb.molecular_workspace
    notices = []
    wb.notice = notices.append
    report = dict(protocol_sha256=digest(protocol_path), cases=[], negative_controls=[], fatal_error=None,
                  application_source=str(source), method=method,
                  scope='Native local Linux force-field workflows; not domain, model or experimental acceptance')

    def pump():
        loop = QEventLoop()
        QTimer.singleShot(25, loop.quit)
        loop.exec()

    def idle():
        return not wb.pending and not wb.controller.busy() and not wb.window.runner.is_running() and studio.job is None

    def wait(predicate, seconds=60):
        deadline = time.monotonic() + seconds
        while time.monotonic() < deadline:
            pump()
            if predicate():
                return
        raise TimeoutError(dict(notices=notices[-8:], controller_busy=wb.controller.busy(),
                                job=studio.job, pending=len(wb.pending)))

    def save_progress():
        report['controller_records'] = copy.deepcopy(wb.controller.records)
        report['notices'] = list(notices)
        write(out / 'progress.json', report)

    def require(case, name, value):
        case['checks'][name] = bool(value)
        if not value:
            raise AssertionError(name)

    def capture(path):
        value = dict(state=page.history.capture(), quantum_draft=studio.quantum_draft(),
                     request=studio.current_request('model_info'),
                     history_position=page.history.position, history_length=len(page.history.entries),
                     dirty=page.history.dirty)
        write(path, value)
        return value

    def prepare_fixture(molecule, case, max_steps):
        path = Path(molecule['fixture_path'])
        require(case, 'derived_public_fixture_unchanged', digest(path) == molecule['fixture_sha256'])
        # Fixture teardown only; a test must not answer the prior unsaved dialog.
        page.history.mark_saved()
        require(case, 'native_file_router_accepts_fixture', wb.desktop.open_paths([path]))
        wait(idle)
        ids = list(page.chemical_graph['atom_ids'])
        require(case, 'import_preserves_public_nuclei_and_coordinates',
                len(ids) == molecule['nuclei'] and
                [[a.x, a.y, a.z] for a in page.model.atoms] == molecule['coordinates_angstrom'])
        anchor = molecule['frozen_index_0based']
        original_names = [a.name for a in page.model.atoms]
        studio.select_atom_ids([ids[anchor]])
        studio.freeze(True)
        page.model.replace([replace(a, serial=1001 + 7*i, name=a.element + 'Q' + str(i+1),
                                    residue='PUB', chain='B', resid='42', qm=i in {anchor, len(ids)-1})
                            for i, a in enumerate(page.model.atoms)])
        require(case, 'nondefault_names_are_actual_witnesses',
                all(a.name != old for a, old in zip(page.model.atoms, original_names)))
        draft = studio.quantum_draft()
        draft.update(engine='pyscf', task='opt', charge_text='-', multiplicity_text='1?',
                     method='method pending', basis='basis pending', threads=2, max_steps=37, options={})
        studio.restore_quantum_draft(draft)
        studio.method.setCurrentIndex(studio.method.findData(method))
        studio.max_steps.setValue(max_steps)
        return ids, draft

    def run_oracle(case, request_path, result_path, case_dir):
        oracle_path = case_dir / 'oracle.json'
        command = [core.configuration()['chemical_python'], '-B', str(Path(__file__).resolve()),
                   '--oracle', str(request_path), str(result_path), str(oracle_path),
                   '--numerical-helper', str(Path(args.numerical_helper).resolve())]
        with (case_dir/'oracle.stdout').open('w') as stdout, (case_dir/'oracle.stderr').open('w') as stderr:
            completed = subprocess.run(command, env=core.environment(command[0]),
                                       stdout=stdout, stderr=stderr, timeout=60)
        case['oracle_exit_code'] = completed.returncode
        require(case, 'sequential_full_potential_energy_and_gradient_oracle_passed', completed.returncode == 0)
        oracle = json.loads(oracle_path.read_text())
        case['raw_movable_max_gradient'] = oracle['raw_movable_max_gradient']
        return oracle

    def optimization_button(scope):
        host = studio.method.parentWidget()
        toolbars = host.findChildren(QToolBar)
        if scope in {'whole', 'stop'}:
            toolbar = next(bar for bar in toolbars if len(bar.actions()) == 3
                           and studio.optimize_selection_action not in bar.actions()
                           and bar.actions()[0].text() == '优化当前分子')
            action = toolbar.actions()[2 if scope == 'stop' else 0]
        else:
            action = studio.optimize_selection_action if scope == 'selection' else studio.optimize_outside_action
            toolbar = next(bar for bar in toolbars if action in bar.actions())
        button = toolbar.widgetForAction(action)
        for index in range(studio.tabs.count()):
            scroll = studio.tabs.widget(index)
            if scroll.widget().isAncestorOf(button):
                studio.tabs.setCurrentIndex(index)
                scroll.ensureWidgetVisible(button)
                break
        app.setActiveWindow(window)
        window.raise_()
        pump()
        if not button.isVisible() or not button.isEnabled():
            raise AssertionError('Actual optimization button is unavailable: ' + scope)
        return button

    def refuse_tampering(case, result, request):
        variants = {}
        bad = copy.deepcopy(result)
        fixed = result['optimization']['optimization_scope']['fixed_atom_ids'][0]
        index = request['atom_ids'].index(fixed)
        bad['atoms'][index]['x'] += 1e-6
        variants['fixed_coordinate'] = bad
        bad = copy.deepcopy(result)
        bad['atom_ids'] = list(reversed(bad['atom_ids']))
        variants['atom_identity_order'] = bad
        bad = copy.deepcopy(result)
        bad['optimization']['interaction_scope'] = 'fragment_only'
        variants['interaction_scope'] = bad
        bad = copy.deepcopy(result)
        bad['coordinate_provenance']['source_coordinates_angstrom'][0][0] += .001
        variants['source_coordinates'] = bad
        for name, value in variants.items():
            try:
                validate_optimization_scope_result(value, request)
            except ValueError:
                require(case, 'strict_reader_refuses_' + name, True)
            else:
                require(case, 'strict_reader_refuses_' + name, False)

    try:
        wait(lambda: len(wb.settings.results) == 9 and idle())
        for molecule in matrix['molecules']:
            for scope_name in protocol['scopes']:
                case = dict(record_index=molecule['record_index'], name=molecule['name'], scope=scope_name,
                            checks={}, status='started', notices_start=len(notices))
                report['cases'].append(case)
                case_dir = out / ('%02d-%s' % (molecule['record_index'], scope_name))
                case_dir.mkdir()
                try:
                    path = Path(molecule['fixture_path'])
                    ids, draft = prepare_fixture(molecule, case, protocol['max_steps'])
                    anchor = molecule['frozen_index_0based']
                    selected = [ids[i] for i in molecule['selected_indices_0based']]
                    studio.select_atom_ids(selected)
                    require(case, 'table_selection_has_declared_atom_identities', set(studio.selected_ids()) == set(selected))
                    before = capture(case_dir / 'before.json')
                    expected_movable = None if scope_name == 'whole' else selected if scope_name == 'selection' else [i for i in ids if i not in selected]
                    initial_records = len(wb.controller.records)
                    button = optimization_button(scope_name)
                    case['button_text'] = button.text()
                    QTest.mouseClick(button, Qt.LeftButton)
                    wait(lambda: len(wb.controller.records) == initial_records + 1 or (idle() and len(notices) > case['notices_start']), 10)
                    require(case, 'one_actual_native_job_submitted', len(wb.controller.records) == initial_records + 1)
                    record = wb.controller.records[-1]
                    case['job_id'] = record['id']
                    case['job_directory'] = record['directory']
                    save_progress()
                    # Follow this same child; its existing controller deadline is 300 seconds.
                    wait(idle, 350)
                    record = wb.controller.records[-1]
                    case['job_terminal_status'] = record['status']
                    directory = Path(record['directory'])
                    request_path = directory / 'molecule_request.json'
                    result_path = directory / 'molecule_result.json'
                    request = json.loads(request_path.read_text())
                    require(case, 'submitted_scope_and_full_coordinates_match_ui',
                            request['coordinates'] == before['request']['coordinates'] and
                            request.get('movable_atom_ids') == expected_movable and
                            request['frozen_ids'] == [ids[anchor]] and request['atom_ids'] == ids and
                            request['method'] == method and request['max_steps'] == protocol['max_steps'])
                    require(case, 'native_process_succeeded', record['status'] == 'process_succeeded')
                    result = json.loads(result_path.read_text())
                    validated = validate_optimization_scope_result(result, request)
                    require(case, 'native_scope_reader_accepts_result', bool(validated))
                    require(case, 'native_optimizer_returned_convergence',
                            result['optimization']['converged'] and result['optimization_returncode'] == 0)
                    after = capture(case_dir / 'after-adoption.json')
                    require(case, 'native_result_adopted_exact_full_precision_coordinates',
                            [[a.x, a.y, a.z] for a in page.model.atoms] ==
                            [[a[k] for k in ('x', 'y', 'z')] for a in result['atoms']])
                    require(case, 'stable_graph_identity_charge_isotope_and_frozen_scope', all(
                            page.chemical_graph.get(k) == before['state']['chemical_graph'].get(k)
                            for k in ['atom_ids','graph_fingerprint','bonds','formal_charges','isotope_numbers','frozen_atom_ids']))
                    require(case, 'live_labels_and_qm_annotations_preserved', all(
                            all(getattr(a, k) == b[k] for k in ['serial','name','residue','chain','resid','qm'])
                            for a, b in zip(page.model.atoms, before['state']['atoms'])))
                    require(case, 'unfinished_complete_quantum_draft_preserved', studio.quantum_draft() == draft)
                    provenance = page.chemical_graph['coordinate_provenance']
                    require(case, 'adoption_pins_exact_result_bytes',
                            provenance['result_path'] == str(result_path) and provenance['result_sha256'] == digest(result_path))
                    refuse_tampering(case, result, request)
                    run_oracle(case, request_path, result_path, case_dir)
                    page.history.undo_action.trigger()
                    require(case, 'native_undo_restores_complete_live_capture', page.history.capture() == before['state'] and studio.quantum_draft() == draft)
                    capture(case_dir / 'after-undo.json')
                    page.history.redo_action.trigger()
                    require(case, 'native_redo_restores_complete_optimized_capture', page.history.capture() == after['state'] and studio.quantum_draft() == draft)
                    capture(case_dir / 'after-redo.json')
                    archive = studio.save_document(case_dir / 'optimized.molcpmpass.json')
                    require(case, 'complete_current_state_save_succeeded_and_is_clean', archive is not None and not page.history.dirty)
                    payload = json.loads(archive.read_text())
                    require(case, 'archive_retains_current_request_draft_marks_and_original_source',
                            payload['molecule'] == after['request'] and payload['quantum'] == draft and
                            payload['qm_atom_ids'] == after['request']['protected_ids'] and payload['source'] == str(path))
                    require(case, 'ordinary_history_remains_session_only_per_approved_contract', 'crop_history' not in payload)
                    archive_sha = digest(archive)
                    require(case, 'native_archive_open_accepted', wb.desktop.open_paths([archive]))
                    wait(idle)
                    reopened = capture(case_dir / 'after-reopen.json')
                    require(case, 'reopen_preserves_complete_supported_current_request_and_draft',
                            reopened['request'] == after['request'] and reopened['quantum_draft'] == draft)
                    require(case, 'reopen_preserves_full_precision_atoms_and_labels', reopened['state']['atoms'] == after['state']['atoms'])
                    require(case, 'archive_open_sets_its_own_path_and_clean_single_state_history',
                            page.source == archive and not page.history.dirty and len(page.history.entries) == 1)
                    require(case, 'source_and_saved_archive_bytes_unchanged', digest(path) == molecule['fixture_sha256'] and digest(archive) == archive_sha)
                    if molecule['record_index'] == matrix['screenshot_record_index'] and scope_name == 'whole':
                        window.grab().save(str(case_dir / 'reopened-native-window.png'))
                    case['status'] = 'passed'
                except Exception:
                    case['status'] = 'failed'
                    case['traceback'] = traceback.format_exc()
                    try:
                        capture(case_dir / 'after-failure.json')
                    except Exception:
                        case['capture_error'] = traceback.format_exc()
                    write(case_dir / 'failure.json', case)
                    if not idle():
                        # Never submit a replacement job after an observation timeout.
                        raise
                finally:
                    write(case_dir / 'case.json', case)
                    save_progress()
                    print(json.dumps({k:case.get(k) for k in ['record_index','name','scope','status','job_terminal_status']},ensure_ascii=False),flush=True)
        for control in protocol['negative_controls']:
            case = dict(name=control['name'], kind=control['kind'], checks={}, status='started')
            report['negative_controls'].append(case)
            case_dir = out / ('negative-' + control['kind'])
            case_dir.mkdir()
            try:
                if 'matrix_record_index' in control:
                    molecule = matrix['molecules'][control['matrix_record_index']]
                else:
                    descriptor = Path(control['fixture_descriptor'])
                    require(case, 'stress_fixture_descriptor_unchanged', digest(descriptor) == control['fixture_descriptor_sha256'])
                    molecule = json.loads(descriptor.read_text())
                ids, draft = prepare_fixture(molecule, case, control['max_steps'])
                before = capture(case_dir / 'before.json')
                entries = copy.deepcopy(page.history.entries)
                write(case_dir / 'history-before.json', entries)
                token = page._document_token
                initial_records = len(wb.controller.records)
                start_button = optimization_button('whole')
                callback = None
                if control['kind'] == 'cancel_continuous':
                    stop_button = optimization_button('stop')
                    streamed = []
                    def stop_after_native_entry(text):
                        streamed.append(text)
                        observed = ''.join(streamed)
                        if 'stop_observation' in case or '"iteration_budget_used": 0' not in observed:
                            return
                        pid = int(wb.controller.process.processId())
                        case['stop_observation'] = dict(pid=pid,
                            actual_child_alive=pid > 0 and Path('/proc', str(pid)).exists(),
                            native_entry_progress_observed=True,
                            completion_already_observed=('"completed": true' in observed or
                                ('"iteration_budget_used": ' + str(control['max_steps'])) in observed))
                        if case['stop_observation']['actual_child_alive'] and not case['stop_observation']['completion_already_observed']:
                            QTest.mouseClick(stop_button, Qt.LeftButton)
                            case['stop_observation']['actual_stop_button_clicked'] = True
                    callback = stop_after_native_entry
                    wb.controller.output.connect(callback)
                try:
                    QTest.mouseClick(start_button, Qt.LeftButton)
                    wait(lambda: len(wb.controller.records) == initial_records + 1, 10)
                    case['job_id'] = wb.controller.records[-1]['id']
                    case['job_directory'] = wb.controller.records[-1]['directory']
                    save_progress()
                    wait(idle, 350)
                finally:
                    if callback is not None:
                        wb.controller.output.disconnect(callback)
                record = wb.controller.records[-1]
                directory = Path(record['directory'])
                case['job_terminal_status'] = record['status']
                request_path = directory / 'molecule_request.json'
                result_path = directory / 'molecule_result.json'
                request = json.loads(request_path.read_text())
                require(case, 'negative_request_uses_exact_live_source_and_budget',
                        request['coordinates'] == before['request']['coordinates'] and
                        request['atom_ids'] == ids and request['method'] == method and
                        request['max_steps'] == control['max_steps'])
                after = capture(case_dir / 'after-refusal.json')
                write(case_dir / 'history-after-refusal.json', page.history.entries)
                require(case, 'nonadopted_result_preserves_complete_live_document',
                        after['state'] == before['state'] and after['request'] == before['request'] and
                        after['quantum_draft'] == draft and after['dirty'] == before['dirty'] and
                        page._document_token == token)
                require(case, 'nonadopted_result_preserves_entire_history_and_position',
                        page.history.entries == entries and after['history_position'] == before['history_position'])
                if control['kind'] == 'iteration_limit':
                    require(case, 'real_worker_finished_without_false_optimizer_success', record['status'] == 'process_succeeded')
                    result = json.loads(result_path.read_text())
                    validate_optimization_scope_result(result, request)
                    require(case, 'one_step_result_is_explicit_nonconvergence',
                            result['optimization_returncode'] == 1 and not result['optimization']['converged'] and
                            result['preparation_state'] == 'iteration_limit' and not result['coordinate_provenance']['optimized'])
                    require(case, 'actual_partial_coordinates_differ_from_retained_current_source',
                            [[a[k] for k in ('x','y','z')] for a in result['atoms']] != request['coordinates'])
                    require(case, 'native_ui_keeps_failed_result_available',
                            studio.last_result['optimization_returncode'] == 1 and
                            studio.last_result['atom_ids'] == ids and result_path.is_file())
                    run_oracle(case, request_path, result_path, case_dir)
                else:
                    observed = case.get('stop_observation', {})
                    require(case, 'real_native_entry_and_live_child_precede_stop_click',
                            observed.get('actual_child_alive') and observed.get('actual_stop_button_clicked') and
                            not observed.get('completion_already_observed'))
                    require(case, 'actual_stop_command_cancels_child_without_completed_result',
                            record['status'] == 'cancelled' and record['returncode'] != 0 and not result_path.exists())
                    require(case, 'continuous_call_did_not_emit_completion_after_cancellation',
                            '"completed": true' not in (directory/'execution.log').read_text())
                archive = studio.save_document(case_dir / 'retained-current.molcpmpass.json')
                require(case, 'retained_source_state_is_still_savable', archive is not None and not page.history.dirty)
                payload = json.loads(archive.read_text())
                require(case, 'saved_current_state_is_source_not_failed_or_cancelled_geometry',
                        payload['molecule'] == before['request'] and payload['quantum'] == draft)
                require(case, 'native_reopens_retained_current_state', wb.desktop.open_paths([archive]))
                wait(idle)
                reopened = capture(case_dir / 'after-reopen.json')
                require(case, 'negative_path_reopen_preserves_exact_source_and_draft',
                        reopened['request'] == before['request'] and reopened['quantum_draft'] == draft and
                        reopened['state']['atoms'] == before['state']['atoms'])
                case['status'] = 'passed'
            except Exception:
                case['status'] = 'failed'
                case['traceback'] = traceback.format_exc()
                write(case_dir / 'failure.json', case)
                if not idle():
                    raise
            finally:
                write(case_dir / 'case.json', case)
                save_progress()
                print(json.dumps({k:case.get(k) for k in ['name','kind','status','job_terminal_status']},ensure_ascii=False),flush=True)
        report['passed'] = (len(report['cases']) == 48 and all(c['status'] == 'passed' for c in report['cases'])
                            and len(report['negative_controls']) == 2 and
                            all(c['status'] == 'passed' for c in report['negative_controls']))
    except Exception:
        report['fatal_error'] = traceback.format_exc()
        report['passed'] = False
    finally:
        report['active_job_at_exit'] = copy.deepcopy(studio.job)
        report['controller_busy_at_exit'] = wb.controller.busy()
        report['live_child_pid_at_exit'] = int(wb.controller.process.processId())
        save_progress()
        write(out / 'result.json', report)
        if idle():
            page.history.mark_saved()
            window.close()
            app.quit()
    return 0 if report['passed'] else 2


def restart_diagnostic(args):
    """Post-failure R0: change only native call boundaries on two fixed inputs."""
    protocol_path = Path(args.diagnose_restarts[0]).resolve()
    out = Path(args.diagnose_restarts[1]).resolve()
    protocol = json.loads(protocol_path.read_text())
    assert digest(__file__) == protocol['driver_sha256']
    assert digest(args.numerical_helper) == protocol['numerical_helper_sha256']
    source = Path(args.source).resolve()
    sys.path.insert(0, str(source))
    from czy_workbench import molecular_backend as backend
    from czy_workbench.molecular_geometry import optimization_scope
    assert Path(backend.__file__).resolve() == source / 'czy_workbench/molecular_backend.py'
    out.mkdir(parents=True, exist_ok=False)
    records = []
    for control in protocol['cases']:
        request_path = Path(control['request_path'])
        old_path = Path(control['archived_result_path'])
        assert digest(request_path) == control['request_sha256']
        assert digest(old_path) == control['archived_result_sha256']
        request = json.loads(request_path.read_text())
        archived = json.loads(old_path.read_text())
        assert request['max_steps'] == 1000 and request['method'] == 'UFF'
        assert not request.get('internal_constraints')
        scope = optimization_scope(request['atom_ids'], request['frozen_ids'], request.get('movable_atom_ids'))
        row = dict(name=control['name'], policies={})
        for policy in ['existing_chunks_50', 'continuous_native_call']:
            mol = backend._molecule(request)
            field, method = backend._forcefield(mol, request['method'])
            for identity in scope['fixed_atom_ids']:
                field.AddFixedPoint(request['atom_ids'].index(identity))
            field.Initialize()
            e0 = field.CalcEnergy()
            trace = []
            started = time.perf_counter()
            if policy == 'existing_chunks_50':
                status, allocated = 1, 0
                while status and allocated < 1000:
                    count = min(50, 1000 - allocated)
                    status = field.Minimize(maxIts=count, forceTol=1e-4, energyTol=1e-6)
                    allocated += count
                    trace.append(dict(allocated_iteration_budget=allocated,
                                      native_status=status, energy_kcal_mol=field.CalcEnergy()))
            else:
                status = field.Minimize(maxIts=1000, forceTol=1e-4, energyTol=1e-6)
                allocated = 1000
                trace.append(dict(allocated_iteration_budget=allocated,
                                  native_status=status, energy_kcal_mol=field.CalcEnergy()))
            wall = time.perf_counter() - started
            e1 = field.CalcEnergy()
            gradient = list(field.CalcGrad())
            xyz = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
            raw_max = max(abs(v) for i, v in enumerate(gradient)
                          if request['atom_ids'][i // 3] not in scope['fixed_atom_ids'])
            metadata = dict(method=method, energy_unit='kcal/mol', energy_before=e0, energy_after=e1,
                            max_gradient_component=raw_max, converged=status == 0,
                            optimization_scope=scope)
            result = backend.describe(mol, optimization=metadata, optimization_returncode=status)
            stem = '%02d-%s' % (control['record_index'], policy)
            result_path = out / (stem + '-result.json')
            oracle_path = out / (stem + '-oracle.json')
            write(result_path, result)
            oracle_exit = molecular_oracle(request_path, result_path, oracle_path, args.numerical_helper)
            item = dict(native_status=status, iteration_budget_allocated=allocated,
                        minimize_only_wall_seconds=wall, energy_before=e0, energy_after=e1,
                        raw_movable_max_gradient=raw_max, coordinates_angstrom=xyz,
                        exact_fixed_coordinates=all(xyz[i] == request['coordinates'][i]
                            for i, identity in enumerate(request['atom_ids']) if identity in scope['fixed_atom_ids']),
                        native_call_trace=trace, direct_numerical_consistency_passed=oracle_exit == 0,
                        result_path=str(result_path), result_sha256=digest(result_path),
                        oracle_path=str(oracle_path), oracle_sha256=digest(oracle_path))
            row['policies'][policy] = item
        a, b = [row['policies'][key] for key in ['existing_chunks_50', 'continuous_native_call']]
        expected_xyz = [[atom[k] for k in ('x', 'y', 'z')] for atom in archived['atoms']]
        row['checks'] = dict(
            baseline_reproduces_archived_native_status=a['native_status'] == archived['optimization_returncode'],
            baseline_reproduces_exact_archived_coordinates=a['coordinates_angstrom'] == expected_xyz,
            baseline_reproduces_archived_energy=abs(a['energy_after'] - archived['optimization']['energy_after']) <= 1e-8,
            both_exact_start_energy=all(abs(v['energy_before'] - archived['optimization']['energy_before']) <= 1e-8 for v in [a, b]),
            both_exact_fixed_coordinates=a['exact_fixed_coordinates'] and b['exact_fixed_coordinates'],
            both_full_potential_and_finite_difference_checks=a['direct_numerical_consistency_passed'] and b['direct_numerical_consistency_passed'],
            continuous_native_call_converged=b['native_status'] == 0,
            continuous_final_energy_not_worse=b['energy_after'] <= a['energy_after'] + 1e-8,
            continuous_raw_movable_gradient_not_worse=b['raw_movable_max_gradient'] <= a['raw_movable_max_gradient'],
        )
        row['passed'] = all(row['checks'].values())
        records.append(row)
        write(out / 'progress.json', records)
    passed = all(row['passed'] for row in records)
    write(out / 'result.json', dict(protocol_sha256=digest(protocol_path), cases=records,
        passed=passed, production_code_changed=False, original_48_workflow_gate_passed=False,
        scope='Two post-failure source-call-boundary controls only; no UI adoption, product integration, scientific/model/experimental acceptance or timing statistics.'))
    return 0 if passed else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source')
    parser.add_argument('--protocol')
    parser.add_argument('--output')
    parser.add_argument('--oracle', nargs=3, metavar=('REQUEST', 'RESULT', 'OUTPUT'))
    parser.add_argument('--diagnose-restarts', nargs=2, metavar=('PROTOCOL', 'OUTPUT'))
    parser.add_argument('--numerical-helper', required=True)
    args = parser.parse_args()
    if args.oracle:
        return molecular_oracle(*args.oracle, args.numerical_helper)
    if args.diagnose_restarts:
        if not args.source:
            parser.error('Restart diagnostic requires --source')
        return restart_diagnostic(args)
    if not all((args.source, args.protocol, args.output)):
        parser.error('Native workflows require --source, --protocol and --output')
    return native_workflows(args)


if __name__ == '__main__':
    raise SystemExit(main())
