"""Real canvas stereo construction, document history, source protection and E/Z."""
import argparse
import copy
import json
import math
import os
from pathlib import Path
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
parser = argparse.ArgumentParser()
parser.add_argument('--output', required=True)
output = Path(parser.parse_args().output).resolve()
output.mkdir(parents=True, exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT'] = str(output / 'sessions')

from PySide6.QtCore import QEventLoop, QTimer, QPointF, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QFileDialog,QInputDialog
from czy_workbench import core
from czy_workbench.molecular_stereo import depiction_wedges
from czy_workbench.molecular_quantum import read_quantum_output
from czy_workbench.standalone import create_window
from tests.workbench.test_stereo import ConstrainedStereoConstruction

core.SETTINGS = output / 'settings.json'
app = QApplication([])
window, _ = create_window(app, native_only=True, preferences=output / 'preferences.json')
window.resize(1440, 960)
window.show()
wb = window.workbench
page = wb.structure
studio = wb.molecular_workspace
notices = []
wb.notice = notices.append
wb.plot = lambda *args, **kwargs: None  # An unrelated modal energy plot is outside this workflow.
result = dict(checks=[], errors=[])


def pump():
    loop = QEventLoop()
    QTimer.singleShot(30, loop.quit)
    loop.exec()


def idle():
    return (not wb.pending and not studio.drawing_busy and not studio.draw_queue
            and not wb.controller.busy() and not studio.job)


def wait(predicate, seconds=60):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        pump()
        if predicate():
            return
    raise TimeoutError(str(notices))


def check(name, condition):
    if not condition:
        raise AssertionError(name + ': ' + str(notices))
    result['checks'].append(name)
    core.atomic_json(output / 'progress.json', result)


def point(x, y):
    return studio.canvas.mapFromScene(QPointF(x * 65, -y * 65))


def drag(start, finish):
    target = studio.canvas.viewport()
    QTest.mousePress(target, Qt.LeftButton, Qt.NoModifier, start)
    QTest.mouseMove(target, finish, 70)
    QTest.mouseRelease(target, Qt.LeftButton, Qt.NoModifier, finish)
    wait(idle)


def atom_point(index):
    return point(*studio.canvas.positions[index])


def configuration():
    return page.chemical_graph['stereocenters'][0]['CIP']


def coordinates():
    return [[a.x, a.y, a.z] for a in page.model.atoms]


def nuclide(index,value,*,accept=True,change=None):
    page.pick(index+1)
    def answer():
        dialog=app.activeModalWidget()
        if not isinstance(dialog,QInputDialog):raise AssertionError('missing native nuclide input dialog')
        dialog.setIntValue(value)
        if change:change()
        dialog.accept() if accept else dialog.reject()
    QTimer.singleShot(100,answer);studio.isotope_action.trigger();wait(idle)


def hydrogen_frequency(task):
    studio.engine.setCurrentIndex(studio.engine.findData('pyscf'));studio.quantum_method.setText('HF')
    studio.basis.setText('sto-3g');studio.total_charge.setText('0');studio.multiplicity.setText('1');studio.threads.setValue(2)
    studio.quantum_task.setCurrentIndex(studio.quantum_task.findData(task));studio.start_quantum();wait(idle,180)
    electronic=copy.deepcopy(studio.external_result);record=wb.controller.records[-1]
    if record['status']!='process_succeeded' or len(electronic['frequencies'])!=1 or not electronic['stationary_geometry']:
        raise AssertionError('real hydrogen frequency calculation did not pass: '+str(notices))
    path=Path(record['directory'])/'electronic_result.json'
    return electronic,dict(path=str(path),sha256=core.sha256(path),record_id=record['id'])


try:
    wait(lambda: len(wb.settings.results) == 9 and idle())
    page.history.mark_saved()
    studio.new_molecule()
    studio.element.setCurrentText('C')
    QTest.mouseClick(studio.canvas.viewport(), Qt.LeftButton, Qt.NoModifier, point(0, 0))
    wait(idle)
    for element, position in [('F', (-1.5, 0)), ('Cl', (1., 1.)), ('O', (1., -1.))]:
        studio.element.setCurrentText(element)
        drag(atom_point(0), point(*position))
    ids = list(page.chemical_graph['atom_ids'])
    check('blank canvas builds the stereogenic molecule without SMILES or a template',
          len(ids) == 4 and page.chemical_graph['properties']['formula'] == 'CH2ClFO')
    before = page.history.position
    studio.drag_mode.setCurrentIndex(7)
    drag(atom_point(0), atom_point(1))
    solid = configuration()
    original_coordinates = coordinates()
    check('physical solid-wedge drag constructs real three-dimensional chirality in one undo step',
          solid in {'R', 'S'} and page.history.position == before + 1
          and page.chemical_graph['atom_ids'] == ids
          and page.chemical_graph['stereo_edit']['method'] == 'out_of_plane_branch_rotation')
    check('the solid wedge is a real triangle in the scene and current geometry is labelled unoptimized',
          sum(item.data(2) == 'wedge' for item in studio.canvas.scene().items()) == 1
          and page.chemical_graph['coordinate_provenance']['optimized'] is False)
    window.grab().save(str(output / 'solid.png'))
    document = studio.save_document(output / 'manual.molcpmpass.json')
    digest = core.sha256(document)
    studio.drag_mode.setCurrentIndex(8)
    drag(atom_point(0), atom_point(1))
    opposite = configuration()
    check('physical hashed-wedge drag changes the stereoisomer and draws actual hatch segments',
          opposite != solid and sum(item.data(2) == 'dash' for item in studio.canvas.scene().items()) == 7)
    window.grab().save(str(output / 'hashed.png'))
    page.history.move(-1)
    check('undo restores the exact configuration, coordinates and wedge preference',
          configuration() == solid and coordinates() == original_coordinates
          and depiction_wedges(page.chemical_graph)[frozenset((0, 1))]['style'] == 'wedge')
    page.history.move(1)
    check('redo restores the opposite stereoisomer', configuration() == opposite)
    page.history.mark_saved()
    check('native molecular document reopens', studio.open_document(document))
    wait(idle)
    check('reopened document retains source IDs, geometry, configuration and selected wedge bond',
          page.chemical_graph['atom_ids'] == ids and coordinates() == original_coordinates
          and configuration() == solid and not page.history.dirty
          and page.chemical_graph['stereo_bond_preferences'][0]['neighbor_id'] == ids[1])
    # Selecting another wedge bond is a display preference if its direction
    # encodes the same stereoisomer. It must still be saved and undoable.
    geometry = page.history.geometry_signature()
    drawing = copy.deepcopy(page.chemical_graph)
    drawing['stereo_bond_preferences'] = [dict(center_id=ids[0], neighbor_id=ids[2])]
    style = depiction_wedges(drawing)[frozenset((0, 2))]['style']
    studio.drag_mode.setCurrentIndex(7 if style == 'wedge' else 8)
    studio.view_tabs.setCurrentIndex(1)
    drag(atom_point(0), atom_point(2))
    check('a preference-only stereo edit keeps real geometry but marks the document unsaved',
          configuration() == solid and coordinates() == original_coordinates
          and page.history.geometry_signature() == geometry and page.history.dirty)
    page.history.move(-1)
    check('undo of a preference-only edit restores the saved document state', not page.history.dirty)
    for i in range(len(ids)):
        page.pick(i + 1, additive=i > 0)
    studio.freeze(True)
    page.pick(1)
    studio.stereo_configuration.setCurrentText('S' if solid == 'R' else 'R')
    previous = coordinates()
    studio.stereo_action.trigger()
    wait(idle)
    check('native stereo edit refuses to move frozen atoms', coordinates() == previous and any('冻结' in n for n in notices))
    studio.freeze(False)
    studio.stereo_action.trigger()
    wait(idle)
    check('the R/S control performs the requested real configuration after unfreezing', configuration() != solid)
    wanted = configuration()
    studio.generate_3d()
    wait(idle)
    check('three-dimensional construction adds explicit H while preserving manually chosen stereochemistry',
          len(page.model.atoms) == 6 and page.chemical_graph['atom_ids'][:4] == ids
          and configuration() == wanted)
    project = output / 'project'
    project.mkdir()
    window.project_path_input.setText(str(project))
    explicit_ids = list(page.chemical_graph['atom_ids'])
    studio.method.setCurrentText('MMFF94')
    studio.max_steps.setValue(2000)
    studio.start_model_job('model_optimize')
    wait(idle)
    check('the manually selected stereoisomer completes a real force-field optimization without changing identity',
          wb.controller.records[-1]['status'] == 'process_succeeded'
          and page.chemical_graph['optimization']['converged'] is True
          and page.chemical_graph['optimization']['stereochemistry_preserved'] is True
          and page.chemical_graph['atom_ids'] == explicit_ids and configuration() == wanted)
    optimized_coordinates = coordinates()
    studio.engine.setCurrentIndex(studio.engine.findData('pyscf'))
    studio.quantum_method.setText('HF')
    studio.basis.setText('sto-3g')
    studio.total_charge.setText('0')
    studio.multiplicity.setText('1')
    studio.quantum_task.setCurrentIndex(studio.quantum_task.findData('sp'))
    studio.start_quantum()
    wait(idle, 180)
    electronic = studio.external_result
    record = wb.controller.records[-1]
    check('the manually built and optimized stereoisomer runs a real open electronic calculation',
          record['status'] == 'process_succeeded' and electronic['scf_converged']
          and electronic['atom_ids'] == explicit_ids and configuration() == wanted
          and coordinates() == optimized_coordinates)
    quantum_source = Path(record['directory']) / 'electronic_result.json'
    quantum_hash = core.sha256(quantum_source)
    reloaded = read_quantum_output(quantum_source)
    check('the electronic result rereads with the same atom identities, energy and original bytes',
          reloaded['atom_ids'] == explicit_ids and reloaded['energy_hartree'] == electronic['energy_hartree']
          and core.sha256(quantum_source) == quantum_hash)
    check('editing and reopening never overwrite the saved source', core.sha256(document) == digest)
    page.history.mark_saved()
    studio.tabs.setCurrentIndex(0)
    page.smiles.setText('F/C=C/Cl')
    page.build_molecule()
    wait(idle)
    studio.view_tabs.setCurrentIndex(1)
    page.pick(2)
    page.pick(3, additive=True)
    studio.stereo_configuration.setCurrentText('Z')
    studio.stereo_action.trigger()
    wait(idle)
    check('the native E/Z control changes the real double-bond configuration and updates its depiction',
          page.chemical_graph['double_bond_stereo'] == [dict(a=2, b=3, CIP='Z')]
          and any(getattr(item, 'text', lambda: '')() == 'Z' for item in studio.canvas.scene().items()))
    check('the summary reports the current E/Z state without stale atom-CIP labels',
          'E/Z:' in page.summary.toolTip() and solid not in page.summary.toolTip().split('E/Z:')[0])
    window.grab().save(str(output / 'double.png'))
    # Explicit reconstruction stays separate from the rigid branch editor.
    page.history.mark_saved();studio.new_molecule()
    source=core.chemical_request('from_smiles',smiles='C1CCC/C=C\\CC1')
    page.accept_molecule(source,reset_history=True);studio.show_stereo_rebuild();dialog=studio.stereo_rebuild_dialog
    before_coordinates=coordinates();ids=list(source['atom_ids'])
    checkpoint=studio.save_document(output/'cyclic-source.molcpmpass.json');checkpoint_hash=core.sha256(checkpoint)
    dialog.table.item(0,0).setCheckState(Qt.Checked);dialog.table.cellWidget(0,4).setCurrentText('E')
    dialog.count.setValue(32);dialog.steps.setValue(500);dialog.seed.setValue(20261105)
    QTest.mouseClick(dialog.run,Qt.LeftButton);wait(lambda:wb.controller.busy())
    QTest.mouseClick(dialog.stop,Qt.LeftButton);wait(idle)
    check('a real ring reconstruction task cancels without changing the source or undo state',
          wb.controller.records[-1]['status']=='cancelled' and coordinates()==before_coordinates
          and core.sha256(checkpoint)==checkpoint_hash)
    dialog.count.setValue(4);QTest.mouseClick(dialog.run,Qt.LeftButton);wait(idle)
    check('retrying the native reconstruction builds the requested closed-ring E geometry with original atom identities',
          wb.controller.records[-1]['status']=='process_succeeded' and page.chemical_graph['atom_ids']==ids
          and page.chemical_graph['double_bond_stereo']==[dict(a=5,b=6,CIP='E')]
          and page.chemical_graph['stereo_edit']['optimization']['converged'])
    oracle=ConstrainedStereoConstruction()
    check('independent three-dimensional readback matches the public trans-cyclooctene identity',
          oracle.independent_identity(page.chemical_graph)['inchi_key']=='URYYVOIYTNXXBN-OWOJBTEDSA-N')
    rebuilt_coordinates=coordinates();page.history.move(-1);wait(idle)
    check('one undo restores the entire original ring geometry and Z identity',
          coordinates()==before_coordinates and page.chemical_graph['double_bond_stereo']==[dict(a=5,b=6,CIP='Z')])
    page.history.move(1);wait(idle)
    check('redo restores every rebuilt coordinate and keeps the same graph identities',coordinates()==rebuilt_coordinates and page.chemical_graph['atom_ids']==ids)
    constructed=studio.save_document(output/'cyclic-rebuilt.molcpmpass.json');constructed_hash=core.sha256(constructed)
    provenance=copy.deepcopy(page.chemical_graph['coordinate_provenance'])
    page.history.mark_saved();studio.new_molecule();studio.open_document(constructed);wait(idle)
    check('reconstruction archives retain exact geometry, targets and hashed native calculation provenance',
          coordinates()==rebuilt_coordinates and page.chemical_graph['coordinate_provenance']==provenance
          and core.sha256(provenance['result_path'])==provenance['result_sha256']
          and core.sha256(constructed)==constructed_hash and core.sha256(checkpoint)==checkpoint_hash)
    dialog.hide();studio.engine.setCurrentIndex(studio.engine.findData('pyscf'));studio.quantum_method.setText('HF')
    studio.basis.setText('sto-3g');studio.total_charge.setText('0');studio.multiplicity.setText('1');studio.threads.setValue(2)
    studio.quantum_task.setCurrentIndex(studio.quantum_task.findData('sp'));studio.start_quantum();wait(idle,180)
    check('the rebuilt ring enters the existing real HF workflow with explicit charge/spin and unchanged geometry',
          wb.controller.records[-1]['status']=='process_succeeded' and studio.external_result['scf_converged']
          and studio.external_result['atom_ids']==ids and coordinates()==rebuilt_coordinates)
    studio.show_stereo_rebuild();dialog.table.item(0,0).setCheckState(Qt.Checked)
    dialog.table.cellWidget(0,4).setCurrentText('Z');dialog.count.setValue(16)
    QTest.mouseClick(dialog.run,Qt.LeftButton)
    page.pick(1);studio.freeze(True);wait(idle)
    check('a finished reconstruction cannot overwrite a molecule edited while its real worker was running',
          wb.controller.records[-1]['status']=='process_succeeded' and coordinates()==rebuilt_coordinates
          and page.chemical_graph['double_bond_stereo']==[dict(a=5,b=6,CIP='E')]
          and page.chemical_graph['frozen_atom_ids']==[ids[0]]
          and any('立体重建结果已保留' in value for value in notices))
    page.history.mark_saved();studio.new_molecule();source=core.chemical_request('from_smiles',smiles='C1CC[C@H]2CCCC[C@H]2C1')
    page.accept_molecule(source,reset_history=True);studio.show_stereo_rebuild();dialog.count.setValue(4)
    check('the native table exposes the actual coupled lowercase r/s markers',
          dialog.table.rowCount()==2 and dialog.table.item(0,3).text()=='s' and dialog.table.item(1,3).text()=='s')
    dialog.table.item(0,0).setCheckState(Qt.Checked);dialog.table.cellWidget(0,4).setCurrentText('r')
    QTest.mouseClick(dialog.run,Qt.LeftButton);wait(idle)
    check('native decalin reconstruction can change a coupled r/s target while preserving the other local orientation',
          wb.controller.records[-1]['status']=='process_succeeded'
          and oracle.independent_identity(page.chemical_graph)['inchi_key']=='NNBZCPXTIHJBJL-MGCOHNPYSA-N'
          and oracle.orientation(source,8)*oracle.orientation(page.chemical_graph,8)>0
          and len(page.chemical_graph['stereo_edit']['descriptor_relabels'])==1)
    page.history.mark_saved();studio.new_molecule()
    source=core.chemical_request('from_smiles',smiles='C[C@@]12CC[C@@H](C1(C)C)C[C@H]2O')
    page.accept_molecule(source,reset_history=True);studio.show_stereo_rebuild()
    for row in range(dialog.table.rowCount()):
        dialog.table.item(row,0).setCheckState(Qt.Checked);dialog.table.cellWidget(row,4).setCurrentText('S')
    dialog.grab().save(str(output/'cage-rebuild-dialog.png'))
    QTest.mouseClick(dialog.run,Qt.LeftButton);wait(idle)
    check('multiple native cage targets construct the public opposite isoborneol enantiomer in one transaction',
          wb.controller.records[-1]['status']=='process_succeeded' and page.chemical_graph['atom_ids']==source['atom_ids']
          and oracle.independent_identity(page.chemical_graph)['inchi_key']=='DTGKSKDOIYIVQL-OYNCUSHFSA-N')
    dialog.hide();studio.view_tabs.setCurrentIndex(0);pump();window.grab().save(str(output/'cage-rebuilt-3d.png'))
    page.history.mark_saved();studio.new_molecule();count=len(notices);studio.isotope_action.trigger()
    check('the nuclide command requires a real molecular connection table',len(notices)==count+1 and '连接表' in notices[-1])
    source=core.chemical_request('from_smiles',smiles='[H][H]')
    page.accept_molecule(source,reset_history=True);studio.view_tabs.setCurrentIndex(1);studio.show_h.setChecked(False)
    check('an unlabeled hydrogen molecule remains visible when ordinary terminal hydrogens are hidden',
          {item.data(0) for item in studio.canvas.scene().items() if item.data(0) is not None}=={1,2})
    initial=coordinates();before=page.history.position;nuclide(0,2,accept=False)
    check('cancelling the actual nuclide dialog leaves geometry, labels and history untouched',
          coordinates()==initial and page.chemical_graph['isotope_numbers']==[0,0] and page.history.position==before)
    page.mark(True);studio.freeze(True);ids=list(page.chemical_graph['atom_ids'])
    nuclide(0,1);nuclide(1,1)
    check('native nuclide edits preserve IDs, coordinates, frozen selection and QM marks',
          page.chemical_graph['isotope_numbers']==[1,1] and page.chemical_graph['atom_ids']==ids
          and coordinates()==initial and page.chemical_graph['frozen_atom_ids']==[ids[0]] and page.model.atoms[0].qm)
    before=page.history.position;nuclide(1,1)
    check('confirming an unchanged nuclide does not create an artificial edit',page.history.position==before)
    count=len(notices);nuclide(0,13)
    check('the native dialog rejects an unregistered hydrogen isotope instead of inventing an integer mass',
          len(notices)==count+1 and '已登记' in notices[-1] and page.chemical_graph['isotope_numbers']==[1,1])
    count=len(notices);nuclide(0,2,change=lambda:studio.freeze(False))
    check('a document change while the modal nuclide input is open invalidates the old request',
          len(notices)==count+1 and '输入期间分子已变化' in notices[-1]
          and page.chemical_graph['isotope_numbers']==[1,1] and not page.chemical_graph['frozen_atom_ids'])
    baseline,baseline_record=hydrogen_frequency('optfreq');optimized_hydrogen=coordinates()
    check('explicit protium reaches the real native optimization and complete normal-mode calculation',
          baseline['optimized'] and baseline['isotope_numbers']==[1,1]
          and all(abs(m-1.00782503223)<1e-7 for m in baseline['masses_amu']))
    document=studio.save_document(output/'protium.molcpmpass.json');document_hash=core.sha256(document)
    nuclide(0,2);page.pick(1)
    check('the selected atom inspector reports tabulated deuterium mass and the real isotope remains visible',
          '2H' in page.measurement.text() and '2.01410178' in page.measurement.text()
          and coordinates()==optimized_hydrogen and page.chemical_graph['isotope_numbers']==[2,1])
    page.history.move(-1);wait(idle)
    check('one undo restores the previous nuclide without changing the optimized geometry',
          page.chemical_graph['isotope_numbers']==[1,1] and coordinates()==optimized_hydrogen)
    page.history.move(1);wait(idle)
    check('redo restores deuterium while retaining every optimized coordinate',
          page.chemical_graph['isotope_numbers']==[2,1] and coordinates()==optimized_hydrogen)
    changed=studio.save_document(output/'hydrogen-deuteride.molcpmpass.json');changed_hash=core.sha256(changed)
    page.history.mark_saved();studio.new_molecule();studio.open_document(changed);wait(idle)
    check('nuclide archives reopen with exact isotope, mass, coordinate and QM identity',
          page.chemical_graph['isotope_numbers']==[2,1] and page.chemical_graph['atom_ids']==ids
          and coordinates()==optimized_hydrogen and page.model.atoms[0].qm
          and core.sha256(changed)==changed_hash and core.sha256(document)==document_hash)
    count=len(notices);studio.engine.setCurrentIndex(studio.engine.findData('cp2k'))
    studio.total_charge.setText('0');studio.multiplicity.setText('1');studio.preview_quantum()
    check('an engine without isotope-mass projection refuses the isotope-labeled molecule',len(notices)==count+1 and '同位素' in notices[-1])
    count=len(notices);old_ligand=window.docking_aux_input.text();studio.send_to_md()
    check('the unverified MD isotope-to-topology route cannot silently drop explicit nuclides',
          len(notices)==count+1 and '核素到拓扑质量' in notices[-1] and window.docking_aux_input.text()==old_ligand)
    hd,hd_record=hydrogen_frequency('freq');nuclide(1,2);d2,d2_record=hydrogen_frequency('freq')
    m1,m2=1.00782503223,2.01410177812
    hd_expected=math.sqrt((m1/2)/(m1*m2/(m1+m2)));d2_expected=math.sqrt(m1/m2)
    ratios=dict(HD_over_H2=hd['frequencies'][0]/baseline['frequencies'][0],D2_over_H2=d2['frequencies'][0]/baseline['frequencies'][0],
                expected_HD_over_H2=hd_expected,expected_D2_over_H2=d2_expected)
    check('actual HD and D2 frequencies follow the independent reduced-mass ratios',
          abs(ratios['HD_over_H2']-hd_expected)<1e-8 and abs(ratios['D2_over_H2']-d2_expected)<1e-8
          and hd['isotope_numbers']==[2,1] and d2['isotope_numbers']==[2,2])
    check('mass substitution leaves clamped-nuclei electronic energy and geometry unchanged',
          max(abs(q['energy_hartree']-baseline['energy_hartree']) for q in [hd,d2])<1e-10
          and coordinates()==optimized_hydrogen and all(abs(m-m2)<1e-7 for m in d2['masses_amu']))
    result['isotope_frequency']=dict(ratios=ratios,H2=baseline_record,HD=hd_record,D2=d2_record,
        scope='HF/STO-3G isotope mass projection; not experimental frequency accuracy')
    destination=output/'deuterium.sdf';save_dialog=QFileDialog.getSaveFileName
    QFileDialog.getSaveFileName=lambda *args,**kwargs:(str(destination),'SDF')
    try:page.save()
    finally:QFileDialog.getSaveFileName=save_dialog
    reread=core.chemical_request('load',path=str(destination))
    check('SDF readback retains explicit isotope masses and never overwrites the original work archives',
          reread['isotope_numbers']==[2,2] and all(abs(m-m2)<1e-7 for m in reread['atomic_masses_amu'])
          and core.sha256(document)==document_hash and core.sha256(changed)==changed_hash)
    page.pick(1);window.grab().save(str(output/'isotope-mass-inspector.png'))
    window.presentation.set_language('en', persist=False)
    pump()
    check('stereo drawing modes have English names', studio.drag_mode.itemText(7) == 'Solid wedge'
          and studio.drag_mode.itemText(8) == 'Hashed wedge')
    check('the explicit reconstruction controls use the existing English interface',dialog.run.text()=='Rebuild current component from targets')
    check('the isotope command and selected mass follow the existing English interface',
          studio.isotope_action.text()=='Set atom nuclide…' and page.measurement.text().startswith('Atom 1: 2H'))
except BaseException:
    result['errors'].append(traceback.format_exc())
    window.grab().save(str(output / 'failure.png'))
finally:
    result['passed'] = not result['errors']
    result['notices'] = notices
    core.atomic_json(output / 'result.json', result)
    page.history.mark_saved()
    window.close()
    app.processEvents()

print(json.dumps(result))
raise SystemExit(not result['passed'])
