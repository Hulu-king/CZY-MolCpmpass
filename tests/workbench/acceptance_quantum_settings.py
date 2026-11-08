"""Native quantum settings, input currency and portable archive ownership.

This exercises real Qt controls and the real molecular file reader. It does not
start an energy calculation; numerical engine acceptance is tested separately.
"""
import argparse
import copy
import hashlib
import inspect
import json
import os
from pathlib import Path
import sys
import time
import traceback
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
parser = argparse.ArgumentParser()
parser.add_argument('--output', required=True)
args = parser.parse_args()
out = Path(args.output).resolve()
out.mkdir(parents=True, exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT'] = str(out / 'sessions')

from PySide6.QtCore import QEventLoop, QTimer, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QDialogButtonBox, QLabel, QFileDialog, QToolBar
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.molecular_quantum import build_input

core.SETTINGS = out / 'settings.json'
app = QApplication([])
window, _ = create_window(app, native_only=True, preferences=out / 'preferences.json')
window.resize(1440, 960)
window.show()
window.raise_()
window.activateWindow()
wb = window.workbench
page = wb.structure
workspace = wb.molecular_workspace
notices = []
wb.notice = notices.append
result = dict(checks=[], errors=[], qt_platform=app.platformName(),
              energy_calculations_started=False)
workspace_source = Path(inspect.getfile(type(workspace))).resolve()
result['workspace_source'] = dict(path=str(workspace_source),
                                  sha256=hashlib.sha256(workspace_source.read_bytes()).hexdigest())
generator_source = Path(inspect.getfile(build_input)).resolve()
result['generator_source'] = dict(path=str(generator_source),
                                  sha256=hashlib.sha256(generator_source.read_bytes()).hexdigest())


def pump():
    loop = QEventLoop()
    QTimer.singleShot(25, loop.quit)
    loop.exec()


def wait(predicate, seconds=60):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        pump()
        if predicate():
            return
    raise TimeoutError(repr(notices))


def idle():
    return not wb.pending and not wb.controller.busy() and not workspace.job


def check(name, condition):
    if not condition:
        raise AssertionError(name + ': ' + repr(notices))
    result['checks'].append(name)
    core.atomic_json(out / 'progress.json', result)


def enter_steps(widget, value):
    workspace.tabs.currentWidget().ensureWidgetVisible(widget)
    pump()
    widget.setFocus()
    widget.selectAll()
    QTest.keyClicks(widget, str(value))
    QTest.keyClick(widget, Qt.Key_Return)
    pump()


try:
    wait(lambda: len(wb.settings.results) == 9 and idle())
    wb.navigate('structure')
    page.accept_molecule(core.chemical_request('from_smiles', smiles='[H][H]'), reset_history=True)
    wait(idle)
    workspace.engine.setCurrentIndex(workspace.engine.findData('pyscf'))
    workspace.quantum_task.setCurrentIndex(workspace.quantum_task.findData('opt'))
    workspace.quantum_method.setText('HF')
    workspace.basis.setText('sto-3g')
    workspace.total_charge.setText('0')
    workspace.multiplicity.setText('1')
    workspace.tabs.setCurrentIndex(2)
    enter_steps(workspace.quantum_max_steps, 37)
    workspace.max_steps.setValue(5000)
    check('visible quantum step control has its own explicit supported range',
          workspace.quantum_max_steps.minimum() == 1 and workspace.quantum_max_steps.maximum() == 2000
          and workspace.quantum_max_steps.isVisible() and workspace.quantum_max_steps.value() == 37)
    bundle = workspace.make_quantum()
    check('typed quantum steps reach the actual generated input without force-field clipping',
          json.loads(bundle['text'])['settings']['max_steps'] == 37
          and workspace.quantum_draft()['max_steps'] == 37 and workspace.max_steps.value() == 5000)
    page.history.mark_saved()
    draft = copy.deepcopy(workspace.quantum_draft())
    workspace.max_steps.setValue(4123)
    check('force-field steps neither change quantum input nor dirty its saved document',
          workspace.quantum_draft() == draft and not page.history.dirty
          and workspace.make_quantum()['text'] == bundle['text'])
    before = page.history.capture()
    records = len(wb.controller.records)
    enter_steps(workspace.quantum_max_steps, 38)
    check('an edited quantum step budget marks the document unsaved', page.history.dirty)
    workspace.start_quantum(bundle)
    check('cached input cannot launch after a quantum step edit',
          len(wb.controller.records) == records and idle() and page.history.capture() == before
          and notices and '先前的计算设置' in notices[-1])
    enter_steps(workspace.quantum_max_steps, 37)
    workspace.show_quantum_options()
    dialog = workspace.options_dialog
    dialog.tabs.setCurrentIndex(dialog.tabs.count() - 1)
    dialog.time_limit.setValue(90)
    QTest.mouseClick(dialog.findChild(QDialogButtonBox).button(QDialogButtonBox.Save), Qt.LeftButton)
    pump()
    check('run-time deadline is saved separately from scientific engine settings',
          workspace.quantum_runtime_seconds() == 5400
          and 'run_time_limit_minutes' not in workspace.quantum_settings())
    source = workspace.current_request('model_info')
    source_atoms = page.history.capture()['atoms']
    saved_draft = copy.deepcopy(workspace.quantum_draft())
    saved = workspace.save_document(out / 'molecule.molcpmpass.json')
    check('portable archive stores the visible quantum steps and deadline', saved is not None
          and json.loads(saved.read_text())['quantum'] == saved_draft)
    digest = core.sha256(saved)
    workspace.quantum_max_steps.setValue(19)
    workspace.quantum_options = {}
    workspace.max_steps.setValue(4123)
    page.history.mark_saved()
    check('saved archive opens through the real molecular reader', workspace.open_document(saved))
    wait(idle)
    restored = dict(quantum=workspace.quantum_draft(),
                    force_field_steps=workspace.max_steps.value(),
                    molecule=workspace.current_request('model_info'),
                    atoms=page.history.capture()['atoms'], dirty=page.history.dirty,
                    archive_hash_preserved=core.sha256(saved) == digest)
    core.atomic_json(out / 'archive-roundtrip.json',
                     dict(before=dict(quantum=saved_draft, molecule=source, atoms=source_atoms),
                          after=restored))
    check('archive restores quantum settings without overwriting force-field steps',
          workspace.quantum_draft() == saved_draft and workspace.max_steps.value() == 4123
          and restored['molecule'] == source and restored['atoms'] == source_atoms and not page.history.dirty
          and core.sha256(saved) == digest)
    legacy = json.loads(saved.read_text())
    legacy['quantum']['max_steps'] = 1234
    legacy_path = out / 'schema1-existing-max-steps.molcpmpass.json'
    core.atomic_json(legacy_path, legacy)
    check('existing schema-1 max_steps field remains readable', workspace.open_document(legacy_path))
    wait(idle)
    check('existing archive steps retain their exact value and parameter owner',
          workspace.quantum_max_steps.value() == 1234 and workspace.max_steps.value() == 4123
          and json.loads(workspace.make_quantum()['text'])['settings']['max_steps'] == 1234)
    workspace.quantum_max_steps.setValue(37)
    current_body = page.history.capture()
    current_draft = copy.deepcopy(workspace.quantum_draft())
    current_position = page.history.position
    for index, value in enumerate([0, -1, 2001, True, None, '20', 20.5]):
        invalid = copy.deepcopy(legacy)
        invalid['quantum']['max_steps'] = value
        invalid_path = out / ('invalid-steps-' + str(index) + '.molcpmpass.json')
        core.atomic_json(invalid_path, invalid)
        invalid_digest = core.sha256(invalid_path)
        check('invalid archived quantum step value refuses before changing the current document: ' + repr(value),
              not workspace.open_document(invalid_path) and idle()
              and page.history.capture() == current_body and page.history.position == current_position
              and workspace.quantum_draft() == current_draft and workspace.max_steps.value() == 4123
              and core.sha256(invalid_path) == invalid_digest and '量化优化步数' in notices[-1])
    invalid['quantum'] = None
    invalid_path = out / 'invalid-quantum-object.molcpmpass.json'
    core.atomic_json(invalid_path, invalid)
    check('a malformed quantum settings section cannot partially replace the molecule',
          not workspace.open_document(invalid_path) and idle()
          and page.history.capture() == current_body and page.history.position == current_position
          and workspace.quantum_draft() == current_draft and '量化设置须为对象' in notices[-1])
    source_body = page.history.capture()
    workspace.tabs.setCurrentIndex(2)
    export_toolbar, export_action = next(
        (bar, action) for bar in workspace.tabs.currentWidget().findChildren(QToolBar)
        for action in bar.actions() if action.text() == '导出输入')
    export_button = export_toolbar.widgetForAction(export_action)
    for engine, suffix in [('gaussian', 'gjf'), ('orca', 'inp')]:
        workspace.engine.setCurrentIndex(workspace.engine.findData(engine))
        for steps in [37, 1234]:
            enter_steps(workspace.quantum_max_steps, steps)
            destination = out / (engine + '-' + str(steps) + '.' + suffix)
            workspace.tabs.currentWidget().ensureWidgetVisible(export_button)
            pump()
            with patch.object(QFileDialog, 'getSaveFileName', return_value=(str(destination), '')):
                QTest.mouseClick(export_button, Qt.LeftButton)
            pump()
            check('native export action writes the visible optimization budget: ' + engine + '/' + str(steps),
                  destination.is_file() and destination.read_text() == workspace.quantum_preview.toPlainText()
                  and (('MaxCycles=' + str(steps)) if engine == 'gaussian' else ('MaxIter ' + str(steps))) in destination.read_text())
            sidecar = json.loads(Path(str(destination) + '.molecule.json').read_text())
            check('exported budget and source proof agree without launching an engine: ' + engine + '/' + str(steps),
                  sidecar['max_steps'] == steps and sidecar['input_sha256'] == core.sha256(destination)
                  and sidecar['source_molecule'] == workspace.current_request('model_info')
                  and page.history.capture() == source_body and len(wb.controller.records) == records and idle())
    workspace.tabs.currentWidget().ensureWidgetVisible(workspace.quantum_max_steps)
    pump()
    window.grab().save(str(out / 'quantum-settings-zh.png'))
    window.presentation.set_language('en', persist=False)
    pump()
    check('the quantum step label translates in the actual desktop',
          any(label.text() == 'Quantum optimization step limit' for label in window.findChildren(QLabel)))
    workspace.tabs.currentWidget().ensureWidgetVisible(workspace.quantum_max_steps)
    pump()
    window.grab().save(str(out / 'quantum-settings-en.png'))
    run_button = export_toolbar.widgetForAction(workspace.run_quantum_action)
    for element, charge, multiplicity, valid_charge, valid_multiplicity in [
            ('Br', 0, 36, 0, 2), ('C', 5, 2, 3, 2)]:
        page.accept_molecule(core.chemical_request('from_smiles', smiles='[' + element + ']'),
                             reset_history=True)
        wait(idle)
        workspace.engine.setCurrentIndex(workspace.engine.findData('cp2k'))
        workspace.quantum_task.setCurrentIndex(workspace.quantum_task.findData('sp'))
        workspace.quantum_method.setText('PBE')
        workspace.basis.setText('DZVP-MOLOPT-SR-GTH')
        workspace.total_charge.setText(str(charge))
        workspace.multiplicity.setText(str(multiplicity))
        workspace.tabs.setCurrentIndex(2)
        before = page.history.capture()
        before_draft = copy.deepcopy(workspace.quantum_draft())
        destination = out / ('invalid-gth-' + element + '.inp')
        count = len(notices)
        workspace.tabs.currentWidget().ensureWidgetVisible(export_button)
        pump()
        with patch.object(QFileDialog, 'getSaveFileName', return_value=(str(destination), '')) as choose:
            QTest.mouseClick(export_button, Qt.LeftButton)
        pump()
        check('native export refuses the impossible GTH state before selecting or writing a file: ' + element,
              len(notices) == count + 1 and 'GTH' in notices[-1] and '价电子' in notices[-1]
              and not choose.called and not destination.exists() and page.history.capture() == before
              and workspace.quantum_draft() == before_draft and idle())
        workspace.tabs.currentWidget().ensureWidgetVisible(run_button)
        pump()
        count = len(notices)
        QTest.mouseClick(run_button, Qt.LeftButton)
        pump()
        check('native run refuses the impossible GTH state without a job or molecular edit: ' + element,
              len(notices) == count + 1 and 'GTH' in notices[-1] and '价电子' in notices[-1]
              and len(wb.controller.records) == records and page.history.capture() == before
              and workspace.quantum_draft() == before_draft and idle() and core.sha256(saved) == digest)
        workspace.total_charge.setText(str(valid_charge))
        workspace.multiplicity.setText(str(valid_multiplicity))
        valid = workspace.make_quantum()
        check('explicitly corrected GTH state retains the requested charge and spin: ' + element,
              f'CHARGE {valid_charge}\n' in valid['text']
              and f'MULTIPLICITY {valid_multiplicity}\n' in valid['text']
              and page.history.capture() == before and len(wb.controller.records) == records and idle())
    check('the GTH input error is available in the actual English catalogue',
          window.presentation.english('所选 GTH 赝势的价电子数与电荷或多重度不匹配，请核对电子态')
          == 'The GTH valence electron count is incompatible with the charge or multiplicity; check the electronic state.')
    from test_cp2k_adapter import _impossible_saved_gth_state
    fixture = Path(__file__).with_name('fixtures') / 'cp2k-h2-equality-2026.2.json'
    source_hash = core.sha256(fixture)
    before = page.history.capture()
    before_draft = copy.deepcopy(workspace.quantum_draft())
    with patch.object(wb, 'plot'):
        imported = workspace.import_quantum_output(str(fixture))
    check('an executed CP2K reference can be imported with its exact source snapshot',
          imported is not None and imported['optimized'] and imported['source_sha256'] == source_hash
          and core.sha256(imported['source_proof']['snapshot_path']) == source_hash
          and page.history.capture() == before and len(wb.controller.records) == records and idle())
    scan_fixture = fixture.with_name('cp2k-h2-scan-2026.2.json')
    scan_source_hash = core.sha256(scan_fixture)
    with patch.object(wb, 'plot'):
        imported = workspace.import_quantum_output(str(scan_fixture))
    check('an executed CP2K scan imports complete point evidence without becoming a single optimized geometry',
          imported is not None and imported['scan']['complete'] and not imported['adoption_eligible']
          and imported['source_sha256'] == scan_source_hash
          and core.sha256(imported['source_proof']['snapshot_path']) == scan_source_hash
          and page.history.capture() == before and len(wb.controller.records) == records and idle())
    parent = Path(imported['source_proof']['snapshot_path']).parent.parent
    prior_snapshots = sorted(path.name for path in parent.iterdir())
    invalid = out / 'NEVER_EXECUTED-impossible-Br2-EXPECTED-REFUSAL.json'
    core.atomic_json(invalid, _impossible_saved_gth_state())
    invalid_hash = core.sha256(invalid)
    count = len(notices)
    rejected = workspace.import_quantum_output(str(invalid))
    check('imported impossible GTH state cannot replace a valid result or the current molecule',
          rejected is None and workspace.external_result is imported
          and len(notices) == count + 1 and 'GTH' in notices[-1] and '价电子' in notices[-1]
          and page.history.capture() == before and workspace.quantum_draft() == before_draft
          and core.sha256(fixture) == source_hash and core.sha256(invalid) == invalid_hash
          and len(wb.controller.records) == records and idle())
    check('a refused scientific result creates no accepted source snapshot',
          sorted(path.name for path in parent.iterdir()) == prior_snapshots)
    for case in ['digest-mismatch', 'fixed-frame-source-change', 'scan-point-step-limit', 'scan-point-missing-proof',
                 'scan-point-scf-missing', 'scan-point-atom-id', 'scan-point-native-status',
                 'scan-point-constraint-copy', 'scan-point-frozen-input', 'opt-native-status']:
        altered = json.loads((scan_fixture if case.startswith('scan-point') else fixture).read_text())
        if case == 'digest-mismatch':
            altered['source_coordinates_sha256'] = '0' * 64
            expected_error = '来源指纹'
        elif case == 'fixed-frame-source-change':
            altered['frame_atoms'] = copy.deepcopy(altered['source_atoms'])
            altered['source_atoms'][1]['x'] += .1
            expected_error = '来源指纹'
        elif case == 'scan-point-step-limit':
            altered['scan']['points'][0]['optimization']['iterations'] = altered['calculation']['max_steps'] + 1
            expected_error = '优化步数记录'
        elif case == 'scan-point-missing-proof':
            altered['scan']['points'][0]['optimization'] = None
            expected_error = '扫描点缺少真实等式优化收敛证据'
        elif case == 'scan-point-scf-missing':
            del altered['scan']['points'][0]['scf_converged']
            expected_error = '扫描点 SCF 或原子身份不一致'
        elif case == 'scan-point-atom-id':
            altered['scan']['points'][0]['atoms'][1]['atom_id'] = 'another-H'
            expected_error = '扫描点 SCF 或原子身份不一致'
        elif case == 'scan-point-native-status':
            altered['scan']['points'][0]['optimization']['solver_status'] = 9
            expected_error = 'SLSQP 状态代码与成功标志不一致'
        elif case == 'scan-point-constraint-copy':
            altered['scan']['points'][0]['optimization']['constraint_observations'][0]['target'] = .9
            expected_error = '扫描点约束记录与实际坐标不一致'
        elif case == 'scan-point-frozen-input':
            altered['frozen_indices_zero_based'] = []
            expected_error = '扫描冻结原子与原始输入不一致'
        else:
            altered['optimization']['solver_status'] = 9
            expected_error = 'SLSQP 状态代码与成功标志不一致'
        altered['scientific_scope'] = ('NEVER_EXECUTED altered saved metadata for EXPECTED_REFUSAL; '
                                       'not a new physical calculation.')
        invalid = out / ('NEVER_EXECUTED-' + case + '-EXPECTED-REFUSAL.json')
        core.atomic_json(invalid, altered)
        invalid_hash = core.sha256(invalid)
        count = len(notices)
        rejected = workspace.import_quantum_output(str(invalid))
        check('inconsistent CP2K source or scan proof cannot replace an imported result: ' + case,
              rejected is None and workspace.external_result is imported
              and len(notices) == count + 1 and expected_error in notices[-1]
              and page.history.capture() == before and workspace.quantum_draft() == before_draft
              and len(wb.controller.records) == records and idle()
              and core.sha256(fixture) == source_hash and core.sha256(scan_fixture) == scan_source_hash
              and core.sha256(invalid) == invalid_hash
              and sorted(path.name for path in parent.iterdir()) == prior_snapshots)
    check('the source coordinate error is available in the actual English catalogue',
          window.presentation.english('CP2K 原始输入坐标与来源指纹不一致')
          == 'The original CP2K input coordinates do not match their recorded source fingerprint.')
    check('native solver and frozen-source errors are available in the actual English catalogue',
          window.presentation.english('SLSQP 状态代码与成功标志不一致')
          == 'The SLSQP status code and success flag disagree.'
          and window.presentation.english('扫描冻结原子与原始输入不一致')
          == "The scan's frozen atoms do not match the original input.")
    stale_export = out / 'stale-during-file-choice.inp'
    old_steps = workspace.quantum_max_steps.value()
    count = len(notices)
    def change_settings_during_export(*args, **kwargs):
        workspace.quantum_max_steps.setValue(17 if old_steps != 17 else 18)
        return str(stale_export), ''
    with patch.object(QFileDialog, 'getSaveFileName', side_effect=change_settings_during_export):
        workspace.export_quantum()
    stale_observation = dict(input_exists=stale_export.exists(),
                             sidecar_exists=Path(str(stale_export) + '.molecule.json').exists(),
                             notices=notices[count:])
    workspace.quantum_max_steps.setValue(old_steps)

    raw_source = out / 'geometry-only-source.xyz'
    raw_source.write_text('2\nGeometry-only export control; no energy calculation.\nH 0 0 0\nH 0.9 0 0\n')
    raw_hash = core.sha256(raw_source)
    page.history.mark_saved()
    if not page.load(str(raw_source)):
        raise AssertionError('The real XYZ reader refused the geometry-only export control')
    wait(idle)
    workspace.engine.setCurrentIndex(workspace.engine.findData('pyscf'))
    workspace.quantum_method.setText('HF')
    workspace.basis.setText('sto-3g')
    workspace.total_charge.setText('0')
    workspace.multiplicity.setText('1')
    workspace.quantum_task.setCurrentIndex(workspace.quantum_task.findData('opt'))
    workspace.quantum_options = {}
    raw_body = page.history.capture()
    raw_draft = workspace.quantum_draft()
    raw_bundle = workspace.make_quantum()
    raw_export = out / 'geometry-only-request.json'
    count = len(notices)
    with patch.object(QFileDialog, 'getSaveFileName', return_value=(str(raw_export), '')):
        workspace.export_quantum()
    raw_sidecar = Path(str(raw_export) + '.molecule.json')
    source_proof = json.loads(raw_sidecar.read_text()) if raw_sidecar.exists() else None
    result['export_observations'] = dict(stale=stale_observation,
        geometry_only=dict(input_exists=raw_export.exists(), sidecar_exists=raw_sidecar.exists(),
                           notices=notices[count:], original_source_sha256=raw_hash))
    core.atomic_json(out / 'export-observations.json', result['export_observations'])
    check('changed settings during file choice cannot export an obsolete quantum input',
          not stale_observation['input_exists'] and not stale_observation['sidecar_exists']
          and len(stale_observation['notices']) == 1
          and '选择导出位置期间' in stale_observation['notices'][0])
    check('an unparsed XYZ exports exact quantum input with an explicit coordinate source',
          not page.molblock and page.chemical_graph is None and len(notices) == count
          and raw_export.read_bytes() == raw_bundle['text'].encode('utf-8')
          and source_proof is not None
          and source_proof['input_sha256'] == core.sha256(raw_export)
          and source_proof['source_molecule'] == dict(operation='explicit_quantum_source', atoms=raw_bundle['source_atoms'])
          and page.history.capture() == raw_body and workspace.quantum_draft() == raw_draft
          and core.sha256(raw_source) == raw_hash)
    check('the export currency error is available in the actual English catalogue',
          window.presentation.english('选择导出位置期间分子或计算设置已变化，请重新生成输入')
          == 'The molecule or calculation settings changed while choosing the export location; regenerate the input.')
    check('settings validation has started no energy jobs', len(wb.controller.records) == records and idle())
    result['passed'] = True
except BaseException:
    result['passed'] = False
    result['errors'].append(traceback.format_exc())
    window.grab().save(str(out / 'failure.png'))
finally:
    for name in ['options_dialog', 'scan_options_dialog']:
        dialog = getattr(workspace, name, None)
        if dialog:
            dialog.close()
    core.atomic_json(out / 'result.json', result)
    page.history.mark_saved()
    window.close()
    app.processEvents()

print(json.dumps(dict(passed=result['passed'], checks=len(result['checks']), errors=result['errors']), ensure_ascii=False))
raise SystemExit(not result['passed'])
