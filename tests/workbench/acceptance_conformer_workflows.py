"""Native conformer custody, source expansion and stereo on public structures.

Endpoint oracles use direct RDKit plus retained scalar derivative helpers.
This checks molecular custody, not sampling completeness or experimental populations.
"""
import argparse
import copy
from dataclasses import replace
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + '\n')


def oracle(args):
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem
    result_path, output = map(Path, args.oracle)
    result = json.loads(result_path.read_text())
    spec = importlib.util.spec_from_file_location('scalar_helpers', args.numerical_helper)
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    frames = []
    for frame in result['frames']:
        candidate = frame['result']
        mol = Chem.MolFromMolBlock(candidate['molblock'], removeHs=False)
        xyz = [[a[k] for k in ('x', 'y', 'z')] for a in candidate['atoms']]
        for index, point in enumerate(xyz):
            mol.GetConformer().SetAtomPosition(index, point)
        method = frame['method']
        if method == 'UFF':
            field = AllChem.UFFGetMoleculeForceField(mol, ignoreInterfragInteractions=False)
        elif method in {'MMFF94', 'MMFF94s'}:
            prop = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=method)
            field = AllChem.MMFFGetMoleculeForceField(mol, prop, ignoreInterfragInteractions=False)
        else:
            raise ValueError('An explicit supported method is required')
        field.Initialize()
        flat = tuple(v for point in xyz for v in point)
        energy = field.CalcEnergy(flat)
        gradient = list(field.CalcGrad(flat))
        samples = helper.finite_difference_samples(field.CalcEnergy, flat, 1e-5)
        comparison = helper.gradient_comparison(gradient, samples, 1e-5, 1e-5)
        checks = dict(endpoint_energy_matches=abs(energy-frame['energy']) <= 1e-8,
                      candidate_energy_matches=abs(energy-candidate['optimization']['energy_after']) <= 1e-8,
                      method_and_unit=method == candidate['optimization']['method'] and frame['unit'] == 'kcal/mol',
                      derivatives_match=comparison['all_components_within_absolute_tolerance'])
        frames.append(dict(id=frame['id'], coordinates_angstrom=xyz, energy_kcal_mol=energy,
                           full_bare_gradient=gradient, raw_max_gradient_diagnostic=max(map(abs, gradient)),
                           finite_difference_scalar_energies=samples, comparison=comparison, checks=checks))
    passed = all(all(f['checks'].values()) for f in frames)
    write(output, dict(result_sha256=digest(result_path), rdkit_version=rdBase.rdkitVersion,
                       frames=frames, passed=passed, independent_energy_before_replay=False,
                       scope='Exported endpoints only; no raw-force success policy or population acceptance.'))
    return 0 if passed else 2


def expanded_source_graph(candidate, source):
    """Permit only source-preserving ordinary terminal-H additions."""
    ids, old = candidate['atom_ids'], source['atom_ids']
    if ids[:len(old)] != old or len(set(ids)) != len(ids):
        return False, {}
    for key in ('formal_charges', 'isotope_numbers'):
        if candidate[key][:len(old)] != source[key]:
            return False, {}
    if [a['element'] for a in candidate['atoms'][:len(old)]] != [a['element'] for a in source['atoms']]:
        return False, {}
    if [b for b in candidate['bonds'] if b['a'] <= len(old) and b['b'] <= len(old)] != source['bonds']:
        return False, {}
    parents = {}
    for index in range(len(old), len(ids)):
        bonds = [b for b in candidate['bonds'] if index+1 in (b['a'], b['b'])]
        if (candidate['atoms'][index]['element'] != 'H' or candidate['formal_charges'][index]
                or candidate['isotope_numbers'][index] or candidate['atom_properties'][index]['radical_electrons']
                or len(bonds) != 1 or bonds[0]['order'] != '1' or bonds[0]['kind'] != 'covalent'):
            return False, {}
        bond = bonds[0]
        other = bond['b'] if bond['a'] == index+1 else bond['a']
        if not 1 <= other <= len(old):
            return False, {}
        parents[ids[index]] = old[other-1]
    return True, parents


def chemical_origin(args):
    """Reconstruct source chemistry and measure actual endpoint stereochemistry."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdCIPLabeler
    request_path, result_path, reference_path, output = map(Path, args.chemical_origin)
    request = json.loads(request_path.read_text())
    result = json.loads(result_path.read_text())
    reference = json.loads(reference_path.read_text())
    source = Chem.MolFromMolBlock(request['molblock'], removeHs=False, sanitize=False)
    assert source is not None and source.GetNumAtoms() == len(request['atom_ids'])
    if 'no_implicit_hydrogens' in request:
        for atom, value in zip(source.GetAtoms(), request['no_implicit_hydrogens']):
            atom.SetNoImplicit(value)
    Chem.SanitizeMol(source)
    expanded = Chem.AddHs(source)
    expected_key = reference['InChIKey']
    source_key = Chem.MolToInchiKey(source)

    def graph(mol):
        return dict(atoms=[(a.GetSymbol(), a.GetFormalCharge(), a.GetIsotope(), a.GetNumRadicalElectrons())
                           for a in mol.GetAtoms()],
                    bonds=[(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetBondType()), b.GetIsAromatic())
                           for b in mol.GetBonds()])

    expected_properties = [dict(isotope=a.GetIsotope(), radical_electrons=a.GetNumRadicalElectrons(),
                                explicit_hydrogens=a.GetNumExplicitHs(), no_implicit=a.GetNoImplicit(),
                                aromatic=a.GetIsAromatic()) for a in expanded.GetAtoms()]
    frames = []
    for frame in result['frames']:
        candidate = frame['result']
        mol = Chem.MolFromMolBlock(candidate['molblock'], removeHs=False)
        assert mol is not None
        ids = candidate['atom_ids']
        coordinates = [[a[k] for k in ('x', 'y', 'z')] for a in candidate['atoms']]
        assert mol.GetNumAtoms() == len(ids) == len(coordinates)
        for i, point in enumerate(coordinates):
            mol.GetConformer().SetAtomPosition(i, point)
        mol.GetConformer().Set3D(True)
        for atom in mol.GetAtoms():
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            if atom.HasProp('_CIPCode'):
                atom.ClearProp('_CIPCode')
        for bond in mol.GetBonds():
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            if bond.HasProp('_CIPCode'):
                bond.ClearProp('_CIPCode')
        Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
        rdCIPLabeler.AssignCIPLabels(mol)
        key = Chem.MolToInchiKey(mol)
        centers = [dict(atom=a.GetIdx()+1, CIP=a.GetProp('_CIPCode'))
                   for a in mol.GetAtoms() if a.HasProp('_CIPCode')]
        stereo_bonds = [dict(a=b.GetBeginAtomIdx()+1, b=b.GetEndAtomIdx()+1, CIP=b.GetProp('_CIPCode'))
                        for b in mol.GetBonds() if b.HasProp('_CIPCode') and b.GetProp('_CIPCode') in {'E', 'Z'}]
        fingerprint = None
        if len(ids) == expanded.GetNumAtoms():
            atoms = [(identity, atom.GetSymbol(), atom.GetFormalCharge(), atom.GetIsotope())
                     for identity, atom in zip(ids, expanded.GetAtoms())]
            bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble(), b.GetIsAromatic())
                     for b in expanded.GetBonds()]
            fingerprint = hashlib.sha256(json.dumps([atoms, bonds], sort_keys=True).encode()).hexdigest()
        checks = dict(source_identity_matches_primary_reference=source_key == expected_key,
                      original_ID_prefix_preserved=ids[:len(request['atom_ids'])] == request['atom_ids'],
                      expanded_graph_matches_original_source=graph(mol) == graph(expanded),
                      reported_fingerprint_matches_expanded_source=candidate['graph_fingerprint'] == fingerprint,
                      reported_atom_properties_match_expanded_source=candidate['atom_properties'] == expected_properties,
                      reported_elements_match_actual_structure=[a['element'] for a in candidate['atoms']] == [a.GetSymbol() for a in mol.GetAtoms()],
                      reported_charge_isotope_match_actual_structure=(candidate['formal_charges'] == [a.GetFormalCharge() for a in mol.GetAtoms()]
                          and candidate['isotope_numbers'] == [a.GetIsotope() for a in mol.GetAtoms()]),
                      full_precision_coordinate_stereo_matches_primary_reference=key == expected_key,
                      reported_centers_match_actual_coordinates=candidate['stereocenters'] == centers,
                      reported_EZ_match_actual_coordinates=candidate['double_bond_stereo'] == stereo_bonds)
        frames.append(dict(frame_id=frame['id'], actual_InChIKey=key,
                           actual_centers=centers, actual_EZ=stereo_bonds, checks=checks))
    passed = bool(frames) and all(all(f['checks'].values()) for f in frames)
    write(output, dict(source_request_sha256=digest(request_path), result_sha256=digest(result_path),
                       primary_reference_sha256=digest(reference_path), primary_CID=reference['CID'],
                       expected_InChIKey=expected_key, source_InChIKey=source_key, rdkit_version=rdBase.rdkitVersion,
                       source_atoms=source.GetNumAtoms(), expanded_atoms=expanded.GetNumAtoms(),
                       frames=frames, passed=passed, new_energy_or_optimizer_calls=0,
                       scope='Owner source reconstruction and actual coordinate stereo only; not independent scientific, forcefield or experimental accuracy.'))
    return 0 if passed else 2


def native(args):
    source = Path(args.source).resolve()
    protocol_path = Path(args.protocol)
    protocol = json.loads(protocol_path.read_text())
    assert digest(__file__) == protocol['driver_sha256']
    assert digest(args.numerical_helper) == protocol['numerical_helper_sha256']
    fixture = Path(protocol['fixture_path'])
    assert digest(fixture) == protocol['fixture_sha256']
    out = Path(args.output).resolve()
    out.mkdir(exist_ok=False)
    os.environ['CZY_MOLCPMPASS_SESSION_ROOT'] = str(out/'sessions')
    sys.path.insert(0, str(source))
    from PySide6.QtCore import QEventLoop, QTimer, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QToolBar
    from czy_workbench import core
    from czy_workbench.standalone import create_window
    assert Path(core.__file__).resolve() == source/'czy_workbench/core.py'
    core.SETTINGS = out/'settings.json'
    app = QApplication([])
    project = out/'project'
    project.mkdir()
    window, _ = create_window(app, str(project), native_only=True, preferences=out/'preferences.json')
    window.resize(1440, 960)
    window.show()
    wb = window.workbench
    page, studio = wb.structure, wb.molecular_workspace
    notices, cases = [], []
    wb.notice = notices.append

    def pump():
        loop = QEventLoop()
        QTimer.singleShot(25, loop.quit)
        loop.exec()

    def idle():
        return not wb.pending and not wb.controller.busy() and not wb.window.runner.is_running() and studio.job is None

    def wait(predicate, seconds=350):
        deadline = time.monotonic()+seconds
        while time.monotonic() < deadline:
            pump()
            if predicate():
                return
        raise TimeoutError('Existing child observation timed out; do not resubmit: '+repr(notices[-4:]))

    def capture(path):
        value = dict(state=page.history.capture(), quantum_draft=studio.quantum_draft(),
                     request=studio.current_request('model_info'), history=copy.deepcopy(page.history.entries),
                     position=page.history.position)
        write(path, value)
        return value

    def button(text):
        # The desktop reparents the stage panels outside MolecularWorkspace.
        hosts = [studio.method.parentWidget(), studio.result_table.parentWidget()]
        toolbar, action = next((bar, a) for host in hosts for bar in host.findChildren(QToolBar)
                               for a in bar.actions() if a.text() == text)
        widget = toolbar.widgetForAction(action)
        for index in range(studio.tabs.count()):
            scroll = studio.tabs.widget(index)
            if scroll.widget().isAncestorOf(widget):
                studio.tabs.setCurrentIndex(index)
                scroll.ensureWidgetVisible(widget)
                break
        app.setActiveWindow(window)
        window.raise_()
        pump()
        assert widget.isVisible() and widget.isEnabled(), text
        return widget

    def check(case, name, condition):
        case['checks'][name] = bool(condition)
        write(out/'progress.json', dict(cases=cases, notices=notices, records=wb.controller.records))
        if not condition and not protocol.get('collect_failed_checks'):
            raise AssertionError(name)

    fatal = None
    try:
        wait(lambda: len(wb.settings.results) == 9 and idle())
        for method in protocol['methods']:
            for steps in protocol['step_budgets']:
                case = dict(method=method, max_steps=steps, checks={}, status='started')
                cases.append(case)
                directory = out/(method+'-'+str(steps))
                directory.mkdir()
                page.history.mark_saved()
                assert wb.desktop.open_paths([fixture])
                wait(idle)
                marked = ({i for i, a in enumerate(page.model.atoms) if a.element in protocol['qm_source_elements']}
                          if 'qm_source_elements' in protocol else {0, len(page.model.atoms)-1})
                page.model.replace([replace(a, serial=1001+7*i, name=a.element+'Q'+str(i+1),
                                            residue='PUB', chain='B', resid='42', qm=i in marked)
                                    for i, a in enumerate(page.model.atoms)])
                draft = studio.quantum_draft()
                draft.update(engine='pyscf', task='opt', charge_text='-', multiplicity_text='1?',
                             method='method pending', basis='basis pending', threads=2, max_steps=37, options={})
                studio.restore_quantum_draft(draft)
                studio.method.setCurrentIndex(studio.method.findData(method))
                studio.max_steps.setValue(steps)
                studio.conformer_count.setValue(protocol['count'])
                studio.seed.setValue(protocol['seed'])
                before = capture(directory/'before.json')
                count = len(wb.controller.records)
                QTest.mouseClick(button('构象搜索与能量比较'), Qt.LeftButton)
                wait(lambda: len(wb.controller.records) == count+1)
                wait(idle)
                record = wb.controller.records[-1]
                case.update(job_id=record['id'], job_directory=record['directory'], job_status=record['status'])
                check(case, 'actual_native_process_succeeded', record['status'] == 'process_succeeded')
                result_path = Path(record['directory'])/'molecule_result.json'
                result = json.loads(result_path.read_text())
                check(case, 'result_display_did_not_adopt', page.history.capture() == before['state'] and studio.quantum_draft() == draft)
                keys = ['atom_ids', 'graph_fingerprint', 'bonds', 'atom_properties', 'formal_charges', 'isotope_numbers']
                if protocol.get('chemical_reference_path'):
                    check(case, 'all_exported_frames_keep_source_graph_with_ordinary_H_expansion', bool(result['frames']) and all(
                        expanded_source_graph(f['result'], before['state']['chemical_graph'])[0] for f in result['frames']))
                else:
                    check(case, 'all_exported_frames_keep_canonical_graph', bool(result['frames']) and all(
                        all(f['result'][k] == before['state']['chemical_graph'][k] for k in keys) for f in result['frames']))
                check(case, 'real_success_or_iteration_limit_retained', all(
                    f['converged'] == (steps != 1) and f['result']['optimization_returncode'] == (1 if steps == 1 else 0)
                    for f in result['frames']))
                if protocol.get('minimum_converged_frames'):
                    check(case, 'declared_multiframe_case_has_multiple_real_converged_frames',
                          sum(f['converged'] for f in result['frames']) >= protocol['minimum_converged_frames'])
                notice_count = len(notices)
                QTest.mouseClick(button('采用选中构象'), Qt.LeftButton)
                after = capture(directory/'after-adoption-attempt.json')
                if steps == 1:
                    check(case, 'nonconverged_adoption_refuses_complete_document_and_history',
                          after == before and len(notices) > notice_count and '未收敛' in notices[-1])
                    check(case, 'nonconverged_frames_have_no_relative_energy', all(
                        f['relative_energy'] is None and not f['comparison_eligible'] for f in result['frames']))
                else:
                    selected = result['frames'][0]['result']
                    check(case, 'adopts_exact_full_precision_selected_frame',
                          [[a.x, a.y, a.z] for a in page.model.atoms] == [[a[k] for k in ('x','y','z')] for a in selected['atoms']])
                    check(case, 'preserves_actual_labels_qm_and_incomplete_draft', studio.quantum_draft() == draft and all(
                        all(a[k] == b[k] for k in ['serial','name','residue','chain','resid','qm'])
                        for a,b in zip(after['state']['atoms'], before['state']['atoms'])))
                    if protocol.get('chemical_reference_path'):
                        valid, parents = expanded_source_graph(selected, before['state']['chemical_graph'])
                        old_marks = {i: a['qm'] for i, a in zip(before['state']['chemical_graph']['atom_ids'], before['state']['atoms'])}
                        new_marks = {i: a['qm'] for i, a in zip(after['state']['chemical_graph']['atom_ids'], after['state']['atoms'])}
                        check(case, 'new_hydrogens_inherit_actual_parent_QM_partition', valid and bool(parents)
                              and all(new_marks.get(i) == old_marks[parent] for i, parent in parents.items()))
                    first = after
                    if protocol.get('minimum_converged_frames'):
                        studio.result_table.selectRow(len(result['frames'])-1)
                        QTest.mouseClick(button('采用选中构象'), Qt.LeftButton)
                        after = capture(directory/'after-second-frame-adoption.json')
                        selected = result['frames'][-1]['result']
                        check(case, 'same_batch_second_frame_adopts_exact_new_coordinates',
                              [[a.x,a.y,a.z] for a in page.model.atoms] == [[a[k] for k in ('x','y','z')] for a in selected['atoms']]
                              and after['state'] != first['state'] and studio.quantum_draft() == draft)
                        page.history.undo_action.trigger()
                        check(case, 'undo_second_frame_restores_first_frame',
                              capture(directory/'after-first-undo.json')['state'] == first['state'] and studio.quantum_draft() == draft)
                    page.history.undo_action.trigger()
                    check(case, 'native_undo_exact_source', capture(directory/'after-undo.json')['state'] == before['state'] and studio.quantum_draft() == draft)
                    page.history.redo_action.trigger()
                    check(case, 'native_redo_exact_adopted_state', capture(directory/'after-redo.json')['state'] == first['state'] and studio.quantum_draft() == draft)
                    if protocol.get('minimum_converged_frames'):
                        page.history.redo_action.trigger()
                        check(case, 'redo_second_frame_restores_second_frame',
                              capture(directory/'after-second-redo.json')['state'] == after['state'] and studio.quantum_draft() == draft)
                archive = studio.save_document(directory/'current.molcpmpass.json')
                check(case, 'native_save_succeeds', archive is not None and not page.history.dirty)
                assert wb.desktop.open_paths([archive])
                wait(idle)
                reopened = capture(directory/'after-reopen.json')
                check(case, 'native_reopen_exact_request_atoms_and_draft', reopened['request'] == after['request']
                      and reopened['state']['atoms'] == after['state']['atoms'] and reopened['quantum_draft'] == draft)
                if protocol.get('chemical_reference_path'):
                    reference = Path(protocol['chemical_reference_path'])
                    assert digest(reference) == protocol['chemical_reference_sha256']
                    command = [core.configuration()['chemical_python'], '-B', str(Path(__file__).resolve()),
                               '--chemical-origin', str(Path(record['directory'])/'molecule_request.json'), str(result_path),
                               str(reference), str(directory/'chemical-origin.json'), '--numerical-helper', args.numerical_helper]
                    with (directory/'chemical-origin.stdout').open('wb') as stdout, (directory/'chemical-origin.stderr').open('wb') as stderr:
                        completed = subprocess.run(command, stdout=stdout, stderr=stderr,
                                                   env=core.environment(command[0]), timeout=60)
                    check(case, 'actual_source_chemistry_and_coordinate_stereo_matches_primary_reference', completed.returncode == 0)
                command = [core.configuration()['chemical_python'], '-B', str(Path(__file__).resolve()),
                           '--oracle', str(result_path), str(directory/'oracle.json'),
                           '--numerical-helper', args.numerical_helper]
                with (directory/'oracle.stdout').open('wb') as stdout, (directory/'oracle.stderr').open('wb') as stderr:
                    completed = subprocess.run(command, stdout=stdout, stderr=stderr,
                                               env=core.environment(command[0]), timeout=60)
                check(case, 'sequential_endpoint_potential_and_scalar_derivatives', completed.returncode == 0)
                case['status'] = 'passed' if all(case['checks'].values()) else 'failed'
                window.grab().save(str(directory/'reopened-native-window.png'))
                write(directory/'case.json', case)
    except Exception:
        fatal = traceback.format_exc()
        if cases:
            cases[-1]['status'] = 'failed'
            cases[-1]['traceback'] = fatal
    report = dict(protocol_sha256=digest(protocol_path), cases=cases, fatal_error=fatal, notices=notices,
                  records=wb.controller.records, passed=(fatal is None and len(cases) == len(protocol['methods'])*len(protocol['step_budgets'])
                                                        and all(case['status'] == 'passed' for case in cases)),
                  formal_integration_admitted=False, scientific_acceptance=False,
                  active_child_at_exit=not idle())
    write(out/'result.json', report)
    if idle():
        # This isolated fixture is already captured, including any failure.
        page.history.mark_saved()
        window.close()
    return 0 if report['passed'] else 2


def replay_custody(args):
    """Replay a real completed run in Qt; never launch a replacement worker."""
    source = Path(args.source).resolve()
    protocol = json.loads(Path(args.protocol).read_text())
    assert digest(__file__) == protocol['driver_sha256']
    original = Path(protocol['original_job_directory'])
    capture_path = Path(protocol['original_source_capture'])
    assert digest(capture_path) == protocol['original_source_capture_sha256']
    original_hashes = {name: digest(original/name) for name in protocol['original_files']}
    assert original_hashes == protocol['original_files']
    original_record = json.loads((original/'run.json').read_text())
    original_request = json.loads((original/'molecule_request.json').read_text())
    assert original_record['status'] == 'process_succeeded'
    assert original_request['operation'] == 'model_conformers'
    retained = json.loads(capture_path.read_text())
    out = Path(args.output).resolve()
    out.mkdir(exist_ok=False)
    os.environ['CZY_MOLCPMPASS_SESSION_ROOT'] = str(out/'sessions')
    sys.path.insert(0, str(source))
    from PySide6.QtCore import QEventLoop, QTimer, Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QToolBar
    from czy_workbench import core
    from czy_workbench.standalone import create_window
    assert Path(core.__file__).resolve() == source/'czy_workbench/core.py'
    core.SETTINGS = out/'settings.json'
    app = QApplication([])
    project = out/'project'
    project.mkdir()
    window, _ = create_window(app, str(project), native_only=True, preferences=out/'preferences.json')
    window.resize(1440, 960)
    window.show()
    wb = window.workbench
    page, studio = wb.structure, wb.molecular_workspace
    notices, cases = [], []
    wb.notice = notices.append

    def pump():
        loop = QEventLoop()
        QTimer.singleShot(25, loop.quit)
        loop.exec()

    def idle():
        return not wb.pending and not wb.controller.busy() and not wb.window.runner.is_running() and studio.job is None

    def wait(predicate):
        deadline = time.monotonic()+60
        while time.monotonic() < deadline:
            pump()
            if predicate():
                return
        raise TimeoutError('Completed-run replay observation timed out; no worker resubmission')

    def capture():
        return dict(state=page.history.capture(), quantum_draft=studio.quantum_draft(),
                    history=copy.deepcopy(page.history.entries), position=page.history.position,
                    coordinate_draft=copy.deepcopy(studio.coordinate_draft),
                    coordinate_cells=[[row, column, value] for (row, column), value
                                      in sorted(page.model.coordinate_draft.items())])

    def rebase(value, destination):
        if isinstance(value, str):
            return str(destination)+value[len(str(original)):] if value.startswith(str(original)) else value
        if isinstance(value, list):
            return [rebase(v, destination) for v in value]
        if isinstance(value, dict):
            return {k: rebase(v, destination) for k, v in value.items()}
        return value

    fatal = None
    try:
        wait(lambda: len(wb.settings.results) == 9 and idle())
        for definition in protocol['cases']:
            name = definition['name']
            directory = out/name
            directory.mkdir()
            for filename in protocol['original_files']:
                (directory/filename).write_bytes((original/filename).read_bytes())
            record = rebase(copy.deepcopy(original_record), directory)
            record['id'] += '-replay-'+name
            record['completed_run_replay_only'] = True
            result_path = directory/'molecule_result.json'
            request_path = directory/'molecule_request.json'
            result = json.loads(result_path.read_text())
            if name == 'changed_coordinates_stale_digest':
                result['frames'][0]['result']['atoms'][0]['x'] += .25
            elif name == 'inconsistent_method_coherent_digest':
                result['frames'][0]['method'] = 'UFF'
            elif name == 'inconsistent_energy_coherent_digest':
                result['frames'][0]['energy'] += 10.
            elif name == 'atom_element_molblock_disagreement_coherent_digest':
                for frame in result['frames']:
                    atom = frame['result']['atoms'][0]
                    atom['element'] = 'N' if atom['element'] != 'N' else 'O'
            elif name == 'formal_charge_molblock_disagreement_coherent_digest':
                for frame in result['frames']:
                    frame['result']['formal_charges'][0] += 1
            elif name == 'bond_molblock_disagreement_coherent_digest':
                for frame in result['frames']:
                    bond = frame['result']['bonds'][0]
                    assert bond['kind'] == 'covalent' and bond['order'] == '2'
                    bond.update(order='1', rdkit_type='SINGLE')
            elif name == 'isotope_source_substitution_coherent_digest':
                # The GUI environment intentionally has no RDKit dependency.
                # Load the explicitly prepared parser-only chemical fixture.
                altered = Path(protocol['isotope_substitution_result'])
                assert digest(altered) == protocol['isotope_substitution_result_sha256']
                result = json.loads(altered.read_text())
                assert result['atom_ids'] == original_request['atom_ids']
                assert all(frame['result']['isotope_numbers'][0] == 18 for frame in result['frames'])
            elif name == 'changed_staged_input':
                request = json.loads(request_path.read_text())
                request['method'] = 'UFF'
                write(request_path, request)
            delayed = {'changed_result_after_display', 'changed_input_after_display',
                       'changed_cache_after_display', 'prepare_commit_refusal'}
            if name not in {'unchanged_control', 'changed_staged_input', 'stale_live_source_control'} | delayed:
                write(result_path, result)
            if name.endswith('_coherent_digest'):
                artifacts = list(record['output_artifacts'])
                for step in record['completed_steps']:
                    artifacts += step.get('output_validation', {}).get('artifacts', [])
                for artifact in artifacts:
                    if artifact['path'] == 'molecule_result.json':
                        artifact.update(sha256=digest(result_path), size=result_path.stat().st_size)
            write(directory/'replay-record.json', record)
            if studio.coordinate_draft is not None:
                studio.cancel_coordinate_edits()
            page.history.restoring = True
            try:
                page.history.restore_state(copy.deepcopy(retained['state']))
                studio.restore_quantum_draft(copy.deepcopy(retained['quantum_draft']))
            finally:
                page.history.restoring = False
            page.history.entries = []
            page.history.position = -1
            page.history.record(quantum_draft=studio.quantum_draft())
            studio.frames = []
            studio.frame_stamp = None
            studio.computed_signature = None
            before = capture()
            write(directory/'before.json', before)
            assert before['state'] == retained['state']
            record['completed_run_replay_original_molecular_source'] = copy.deepcopy(record['molecular_source'])
            record['molecular_source'].update(document_token=studio.stamp()[0], fingerprint=studio.stamp()[1])
            write(directory/'replay-record.json', record)
            studio.job = dict(id=record['id'], operation='model_conformers', stamp=studio.stamp(),
                              request=copy.deepcopy(original_request))
            wb.controller.records.append(record)
            notice_start = len(notices)
            # Exercise the existing connected completion receiver with real
            # terminal data. No QProcess, optimizer or fabricated native run.
            wb.controller.changed.emit()
            wait(lambda: studio.job is None)
            displayed = capture()
            if name == 'stale_live_source_control':
                atom = page.model.atoms[0]
                assert page.model.setData(page.model.index(0, 7), atom.x+.125)
            if name == 'changed_result_after_display':
                altered = json.loads(result_path.read_text())
                altered['frames'][0]['result']['atoms'][0]['x'] += .25
                write(result_path, altered)
            elif name == 'changed_input_after_display':
                altered = json.loads(request_path.read_text())
                altered['method'] = 'UFF'
                write(request_path, altered)
            elif name == 'changed_cache_after_display':
                studio.frames[0]['energy'] += 10.
            original_prepare = studio.prepare_commit
            if name == 'prepare_commit_refusal':
                def refuse_commit(_):
                    raise ValueError('Controlled refusal before document commit')
                studio.prepare_commit = refuse_commit
            signature_before = studio.computed_signature
            status_before = studio.optimization_status.text()
            attempt_source = capture()
            write(directory/'before-adoption-attempt.json', attempt_source)
            enabled = studio.adopt_conformer_action.isEnabled()
            clicked = False
            if enabled:
                host = studio.result_table.parentWidget()
                toolbar = next(bar for bar in host.findChildren(QToolBar)
                               if studio.adopt_conformer_action in bar.actions())
                button = toolbar.widgetForAction(studio.adopt_conformer_action)
                for index in range(studio.tabs.count()):
                    scroll = studio.tabs.widget(index)
                    if scroll.widget().isAncestorOf(button):
                        studio.tabs.setCurrentIndex(index)
                        scroll.ensureWidgetVisible(button)
                        break
                app.setActiveWindow(window)
                window.raise_()
                pump()
                assert button.isVisible()
                QTest.mouseClick(button, Qt.LeftButton)
                clicked = True
            after = capture()
            studio.prepare_commit = original_prepare
            write(directory/'after-adoption-attempt.json', after)
            changed = after['state'] != attempt_source['state']
            if definition['expected_adoption']:
                passed = changed and [[a[k] for k in ('x','y','z')] for a in after['state']['atoms']] == [
                    [a[k] for k in ('x','y','z')] for a in result['frames'][0]['result']['atoms']]
            else:
                passed = after == attempt_source and (not enabled or len(notices) > notice_start)
            if name == 'prepare_commit_refusal':
                passed = passed and studio.computed_signature == signature_before and studio.optimization_status.text() == status_before
            ordinary = {}
            if definition['expected_adoption'] and passed:
                page.history.undo_action.trigger()
                undo = capture()
                ordinary['native_undo_exact_source'] = undo['state'] == before['state'] and undo['quantum_draft'] == before['quantum_draft']
                write(directory/'after-undo.json', undo)
                page.history.redo_action.trigger()
                redo = capture()
                ordinary['native_redo_exact_adopted'] = redo['state'] == after['state'] and redo['quantum_draft'] == after['quantum_draft']
                write(directory/'after-redo.json', redo)
                request_before_save = studio.current_request('model_info')
                archive = studio.save_document(directory/'current.molcpmpass.json')
                ordinary['native_save_clean'] = archive is not None and not page.history.dirty
                assert archive is not None and wb.desktop.open_paths([archive])
                wait(idle)
                reopened = capture()
                ordinary['native_reopen_exact_state_and_draft'] = (studio.current_request('model_info') == request_before_save
                    and reopened['state']['atoms'] == after['state']['atoms'] and reopened['quantum_draft'] == after['quantum_draft'])
                write(directory/'after-reopen.json', reopened)
                passed = passed and all(ordinary.values())
            case = dict(name=name, expected_adoption=definition['expected_adoption'], passed=passed,
                        document_changed=changed, complete_document_draft_history_unchanged=after == attempt_source,
                        result_display_changed_document=displayed != before,
                        action_enabled=enabled, actual_QTest_adoption_click=clicked,
                        result_hash_matches_original_receipt=digest(result_path) == original_hashes['molecule_result.json'],
                        staged_input_hash_matches_original_receipt=digest(request_path) == original_hashes['molecule_request.json'],
                        notices=notices[notice_start:], optimization_status=studio.optimization_status.text(),
                        selected_frame_energy=studio.frames[0]['energy'] if studio.frames else None,
                        selected_frame_method=studio.frames[0]['method'] if studio.frames else None,
                        ordinary_current_state_checks=ordinary,
                        computed_signature_changed=studio.computed_signature != signature_before)
            cases.append(case)
            write(directory/'case.json', case)
            write(out/'progress.json', dict(cases=cases, new_scientific_jobs=0))
    except Exception:
        fatal = traceback.format_exc()
    unchanged = all(digest(original/name) == sha for name, sha in original_hashes.items())
    report = dict(protocol_sha256=digest(args.protocol), cases=cases, fatal_error=fatal,
                  original_files_unchanged=unchanged, new_scientific_jobs=0,
                  actual_replayed_terminal_receivers=len(cases),
                  passed=fatal is None and unchanged and len(cases) == len(protocol['cases']) and all(c['passed'] for c in cases),
                  scope='Actual Qt completed-run replay of copied genuine records; not a new native worker or independent scientific acceptance.',
                  formal_integration_admitted=False, scientific_acceptance=False)
    write(out/'result.json', report)
    if idle():
        # The recorded stale-source control deliberately creates an unapplied
        # coordinate draft in this disposable fixture, outside saved history.
        if studio.coordinate_draft is not None:
            studio.cancel_coordinate_edits()
        page.history.mark_saved()
        window.close()
    return 0 if report['passed'] else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source')
    parser.add_argument('--protocol')
    parser.add_argument('--output')
    parser.add_argument('--oracle', nargs=2)
    parser.add_argument('--chemical-origin', nargs=4)
    parser.add_argument('--replay-custody', action='store_true')
    parser.add_argument('--numerical-helper', required=True)
    args = parser.parse_args()
    if args.chemical_origin:
        return chemical_origin(args)
    return oracle(args) if args.oracle else replay_custody(args) if args.replay_custody else native(args)


if __name__ == '__main__':
    raise SystemExit(main())
