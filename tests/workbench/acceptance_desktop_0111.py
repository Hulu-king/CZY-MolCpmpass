"""Real Qt/NGL desktop interaction acceptance using isolated teaching files."""
from pathlib import Path
import argparse
import json
import math
import os
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
parser = argparse.ArgumentParser()
parser.add_argument('--output', required=True)
args = parser.parse_args()
out = Path(args.output).resolve()
out.mkdir(parents=True, exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT'] = str(out/'sessions')
from PySide6.QtCore import QEventLoop, QMimeData, QPoint, QPointF, Qt, QTimer, QUrl
from PySide6.QtGui import QCloseEvent, QDragEnterEvent, QDropEvent, QKeySequence
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QFileDialog, QInputDialog, QMessageBox, QLineEdit
from czy_workbench import core
from czy_workbench.desktop import dihedral_degrees, file_kind
from czy_workbench.standalone import create_window

core.SETTINGS = out/'tools.json'
results = {'checks': [], 'errors': [], 'scientific_simulations_started': False}
notices = []
app = QApplication([])
project = out/'中文 teaching project'
project.mkdir()
w, module = create_window(app, str(project), native_only=True, preferences=out/'preferences.json')
w.resize(1440, 960)
w.show()
wb = w.workbench
page = wb.structure
wb.notice = notices.append


def pump(seconds=.05):
    loop = QEventLoop()
    QTimer.singleShot(max(1, int(seconds*1000)), loop.quit)
    loop.exec()


def wait(predicate, seconds=45):
    deadline = time.monotonic()+seconds
    while time.monotonic() < deadline:
        pump()
        if predicate():
            return
    raise TimeoutError('Desktop acceptance timed out')


def check(name, value):
    if not value:
        raise AssertionError(name)
    results['checks'].append(name)
    core.atomic_json(out/'progress.json', results)


def js(expression):
    response = []
    page.web.page().runJavaScript(expression, response.append)
    wait(lambda: bool(response), 15)
    return response[0]


try:
    wait(lambda: len(wb.settings.results) == 9 and not wb.pending)
    check('native startup and all original backend probes remain available', w.molcpmpass_integration['mode'] == 'native')
    fixture = project/'四原子 model.xyz'
    fixture.write_text('4\nCartesian torsion teaching fixture\nC 1 0 0\nC 0 0 0\nC 0 1 0\nC 0 1 1\n')
    bad = project/'bad.xyz'
    bad.write_text('2\ninvalid\nC 0 0\n')
    source_hash = core.sha256(fixture)
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(fixture))])
    target = page.web
    enter = QDragEnterEvent(QPoint(10,10), Qt.CopyAction, mime, Qt.LeftButton, Qt.NoModifier)
    QApplication.sendEvent(target, enter)
    drop = QDropEvent(QPointF(10,10), Qt.CopyAction, mime, Qt.LeftButton, Qt.NoModifier)
    QApplication.sendEvent(target, drop)
    check('real Qt drop over the 3D browser routes a Unicode path to structure', enter.isAccepted() and drop.isAccepted() and len(page.model.atoms) == 4 and page.source == fixture)
    wait(lambda: js('window.loaded===true') is True)
    check('offline NGL renders the imported atoms', js('window.renderedAtoms') == 4)
    check('toolbar exists and defaults give more width to the 3D viewport', page.splitter.sizes()[1] > page.splitter.sizes()[0])
    before = page.history.signature(page.history.capture())
    page.load(bad)
    check('invalid structure preserves current model and source', page.history.signature(page.history.capture()) == before and bool(notices))
    js('bridge.selectAtom(4,false);bridge.selectAtom(1,true);bridge.selectAtom(2,true);bridge.selectAtom(3,true);true')
    wait(lambda: len(page._measurement_order) == 4)
    check('real WebChannel additive picks preserve explicit measurement order', page._measurement_order == [3,0,1,2] and '二面角' in page.measurement.text())
    check('selection highlights are present in the actual NGL scene', js('window.modelComponent.reprList.some(r=>r.name==="selection")') is True)
    check('signed torsion agrees with a right-angle Cartesian reference', abs(dihedral_degrees([[1,0,0],[0,0,0],[0,1,0],[0,1,1]])+90) < 1e-9)
    try:
        dihedral_degrees([[0,0,0],[1,0,0],[2,0,0],[3,0,0]])
        degenerate = False
    except ValueError:
        degenerate = True
    check('collinear torsion is rejected as undefined', degenerate)
    original = page.model.atoms[0].x
    w.raise_()
    w.activateWindow()
    page.table.setFocus()
    wait(lambda: app.focusWidget() is page.table and app.activeWindow() is w)
    page.model.setData(page.model.index(0,7), original+.25)
    wb.molecular_workspace.apply_coordinate_edits();wait(lambda:not wb.pending and wb.molecular_workspace.coordinate_draft is None)
    check('coordinate edit enters bounded history and marks geometry dirty', page.history.dirty and page.history.position > 0)
    QTest.keySequence(page.table, QKeySequence('Ctrl+Z'))
    pump()
    check('real Ctrl+Z in atom table restores the original coordinate', page.model.atoms[0].x == original and not page.history.dirty)
    QTest.keySequence(page.table, QKeySequence('Ctrl+Shift+Z'))
    pump()
    check('real redo restores the edited coordinate', page.model.atoms[0].x == original+.25)
    page.history.move(-1)
    page.pick(1)
    page.mark(True)
    page.history.move(-1)
    check('QM marks participate in undo', page.model.atoms[0].qm is False)
    page.smiles.setFocus()
    page.smiles.clear()
    position = page.history.position
    QTest.keyClicks(page.smiles, 'CCO')
    QTest.keySequence(page.smiles, QKeySequence('Ctrl+Z'))
    check('text field undo is not stolen by structure undo', page.smiles.text() == '' and page.history.position == position)
    page.model.setData(page.model.index(0,7), original+.4)
    wb.molecular_workspace.apply_coordinate_edits();wait(lambda:not wb.pending and wb.molecular_workspace.coordinate_draft is None)
    question = QMessageBox.question
    QMessageBox.question = lambda *a,**k: QMessageBox.Cancel
    try:
        current = page.history.signature(page.history.capture())
        opened = wb.desktop.open_paths([str(fixture)])
        close = QCloseEvent()
        QApplication.sendEvent(w, close)
        check('unsaved replacement and close can both be cancelled', not opened and not close.isAccepted() and current == page.history.signature(page.history.capture()))
    finally:
        QMessageBox.question = question
    page.history.move(-1)
    page.history.mark_saved()
    # Change the real camera, then ensure a representation rebuild retains it.
    wait(lambda: js('window.loaded===true') is True)
    camera = json.loads(js('(()=>{let m=stage.viewerControls.getOrientation();m.elements[12]+=1.25;stage.viewerControls.orient(m);return JSON.stringify(stage.viewerControls.getOrientation().elements)})()'))
    generation = js('loadGeneration')
    page.style.setCurrentIndex(2)
    wait(lambda: js('window.loaded===true && loadGeneration>'+str(generation)) is True)
    after = json.loads(js('JSON.stringify(stage.viewerControls.getOrientation().elements)'))
    check('NGL camera survives a display-style rebuild', max(abs(a-b) for a,b in zip(camera,after)) < 1e-6)
    # A slow structure load must preserve camera moves made while it is pending.
    js('window.originalLoadFile=stage.loadFile.bind(stage);window.loadHeld=false;stage.loadFile=async(...args)=>{window.loadHeld=true;await new Promise(resolve=>window.releaseLoad=resolve);return window.originalLoadFile(...args)}')
    generation=js('loadGeneration')
    page.style.setCurrentIndex(1)
    wait(lambda: js('window.loadHeld===true') is True)
    camera=json.loads(js('(()=>{let m=stage.viewerControls.getOrientation();m.elements[13]+=2.5;stage.viewerControls.orient(m);return JSON.stringify(stage.viewerControls.getOrientation().elements)})()'))
    js('stage.loadFile=window.originalLoadFile;window.releaseLoad()')
    wait(lambda: js('window.loaded===true && loadGeneration>'+str(generation)) is True)
    after=json.loads(js('JSON.stringify(stage.viewerControls.getOrientation().elements)'))
    check('camera moves during a pending display rebuild are retained',max(abs(a-b) for a,b in zip(camera,after))<1e-6)
    # The command palette is exercised through actual Qt keys and its modal loop.
    wb.navigate('overview')
    def choose_structure():
        dialog = wb.desktop.palette
        field = dialog.findChild(QLineEdit)
        QTest.keyClicks(field, 'structure')
        QTest.keyClick(field, Qt.Key_Return)
    QTimer.singleShot(150, choose_structure)
    QTest.keySequence(w, QKeySequence('Ctrl+K'))
    check('real command palette search and Enter navigate to structure', wb.stack.currentIndex() == wb.pages['structure'])
    routes_ok = True
    for target in ['legacy:'+str(i) for i in range(6)]+['overview','structure','qmmm','plumed','tasks','settings']:
        wb.navigate(target)
        routes_ok &= (wb.original_tabs.currentIndex() == int(target.split(':')[1]) and wb.stack.currentIndex() == wb.pages['legacy']) if target.startswith('legacy:') else wb.stack.currentIndex() == wb.pages[target]
    check('all original navigation routes remain accessible', routes_ok)
    cp2k = project/'water.inp'
    cp2k.write_text('&GLOBAL\n RUN_TYPE ENERGY\n&END GLOBAL\n')
    orca = project/'orca.inp'
    orca.write_text('! B3LYP def2-SVP\n* xyz 0 1\nH 0 0 0\nH 0 0 1\n*\n')
    plumed = project/'plumed.dat'
    plumed.write_text('d: DISTANCE ATOMS=1,2\nPRINT ARG=d FILE=COLVAR\n')
    check('input routing distinguishes CP2K, PLUMED and unsupported ORCA', file_kind(cp2k) == 'qmmm' and file_kind(plumed) == 'plumed' and file_kind(orca) is None)
    check('CP2K and PLUMED drop routing only loads input text', wb.desktop.open_paths([cp2k]) and wb.desktop.open_paths([plumed]) and not wb.controller.busy() and not w.runner.is_running())
    trajectory = project/'teaching.xtc'
    trajectory.write_bytes(b'fixture is never loaded or executed')
    topology = project/'teaching.pdb'
    topology.write_text(core.pdb_text(page.model.atoms))
    check('unique trajectory pair only fills the existing viewer fields', wb.desktop.open_paths([trajectory, topology]) and w.viewer_primary_traj_input.text() == str(trajectory) and w.viewer_primary_struct_input.text() == str(topology))
    old_choose = QInputDialog.getItem
    QInputDialog.getItem = lambda *a,**k: ('', False)
    try:
        check('ambiguous multiple files can be cancelled without replacement', wb.desktop.open_paths([fixture, topology]) is False)
    finally:
        QInputDialog.getItem = old_choose
    remote = QMimeData()
    remote.setUrls([QUrl('https://example.invalid/remote.pdb')])
    event = QDragEnterEvent(QPoint(10,10), Qt.CopyAction, remote, Qt.LeftButton, Qt.NoModifier)
    QApplication.sendEvent(page.web, event)
    check('URL drops cannot navigate the embedded browser or fetch remote files', not event.isAccepted() and page.source == fixture)
    # Real chemistry preparation, not a scientific simulation.
    molecule = core.chemical_request('from_smiles', smiles='CCO')
    sdf = project/'ethanol.sdf'
    sdf.write_text(molecule['molblock']+'\n$$$$\n')
    sdf_hash = core.sha256(sdf)
    before = page.history.signature(page.history.capture())
    pending = []
    async_call = wb.async_call
    wb.async_call = lambda function, done, **k: pending.append(done)
    try:
        page.load(sdf)
        page.load(fixture)
        latest = page.history.signature(page.history.capture())
        pending[0](molecule)
        check('late asynchronous load cannot replace a newer document', page.history.signature(page.history.capture()) == latest and page.source == fixture)
    finally:
        wb.async_call = async_call
    page.load(sdf)
    wait(lambda: not wb.pending and page.source == sdf)
    check('real RDKit import retains bonds and all ethanol atoms', bool(page.molblock) and len(page.model.atoms) == 9)
    page.optimize()
    wait(lambda: not wb.pending and not wb.controller.busy() and not wb.molecular_workspace.job)
    check('real small-molecule optimization is undoable', page.history.position > 0 and bool(page.chemical_graph.get('optimization_method')))
    page.history.move(-1)
    check('undo restores the original chemical graph and coordinates', page.molblock == molecule['molblock'])
    save_dialog = QFileDialog.getSaveFileName
    saved = project/'edited_new.xyz'
    QFileDialog.getSaveFileName = lambda *a,**k: (str(saved), 'XYZ')
    try:
        page.save()
    finally:
        QFileDialog.getSaveFileName = save_dialog
    check('save produces a new structure without altering source files', saved.is_file() and core.sha256(fixture) == source_hash and not page.history.dirty)
    wb.navigate('structure')
    wait(lambda: js('window.loaded===true') is True)
    w.resize(1440,960)
    pump(.2)
    w.grab().save(str(out/'structure-desktop.png'))
    w.resize(1024,768)
    pump(.2)
    check('1024-pixel window keeps canvas, atom rows and toolbars usable', w.width() == 1024 and page.toolbar.width() <= page.width() and page.web.width() > 200 and page.web.height() >= 220 and page.table.height() >= 120)
    w.grab().save(str(out/'structure-compact.png'))
    wb.desktop.toggle_navigation()
    wb.desktop.toggle_atoms()
    wb.project_toggle.setChecked(False)
    wb.desktop.save_layout()
    stored = wb.desktop.path.read_bytes()
    wb.navigation.show()
    page.atom_panel.show()
    wb.desktop.restore_layout()
    check('hidden panels and recent paths restore from separate preferences', wb.navigation.isHidden() and page.atom_panel.isHidden() and str(sdf) in wb.desktop.recent)
    wb.desktop.reset_layout()
    wb.desktop.restore_layout()
    check('layout reset and separate preference round trip preserve scientific configuration', not wb.navigation.isHidden() and not page.atom_panel.isHidden() and not wb.project_toggle.isChecked() and not (project/'project_config.json').exists())
    wb.desktop.show_palette  # Presence checked through real search above.
    w.presentation.set_language('en', persist=True)
    pump(.4)
    check('new command labels participate in English presentation', wb.desktop.commands['fit'][0].text() == 'Fit model')
    check('English QM controls remain available through compact toolbar overflow', len(page.qm_toolbar.actions()) == 3 and page.qm_toolbar.width() <= page.atom_panel.width())
    w.grab().save(str(out/'structure-english.png'))
    w.presentation.set_language('zh_CN', persist=True)
    about = []
    information = QMessageBox.information
    QMessageBox.information = lambda *a,**k: about.append(a[2])
    try:
        w.show_about()
    finally:
        QMessageBox.information = information
    check('About describes the expanded molecular workbench positioning', bool(about) and 'QM/MM' in about[0] and 'PLUMED' in about[0] and '结构建模' in about[0])
    check('source fixture hashes remain unchanged at completion', core.sha256(fixture) == source_hash and core.sha256(sdf) == sdf_hash)
    results['notices'] = notices
except BaseException:
    results['errors'].append(traceback.format_exc())
finally:
    page.history.mark_saved()
    wait(lambda: not wb.pending)
    core.atomic_json(out/'result.json', results)
    print(json.dumps(results, ensure_ascii=False))
    w.close()
    app.processEvents()
raise SystemExit(bool(results['errors']))
