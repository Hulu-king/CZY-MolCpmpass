"""Native clipboard/cut/archive transfer over real molecular workers.

An external coordinator must preserve a nonempty user clipboard in memory.
No clipboard payload from before this test is logged or written to evidence.
"""
import argparse,copy,json,os,sys,time,traceback
from dataclasses import asdict
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True)
parser.add_argument('--clipboard-preserved',action='store_true');args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(exist_ok=False,parents=True)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import QEventLoop,QTimer,Qt,QMimeData,QPoint
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import QApplication,QFileDialog,QLineEdit,QStyle,QStyleOptionComboBox,QPushButton,QLabel
from PySide6.QtTest import QTest
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.molecular_fragments import MIME
core.SETTINGS=out/'settings.json';app=QApplication([]);project=out/'project';project.mkdir()
w,_=create_window(app,str(project),native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();w.raise_();w.activateWindow()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];wb.notice=notices.append
result=dict(checks=[],errors=[],clipboard_external_preservation=args.clipboard_preserved)
clipboard_used=False
def pump(t=.05):
    loop=QEventLoop();QTimer.singleShot(max(1,int(t*1000)),loop.quit);loop.exec()
def wait(predicate,seconds=60):
    end=time.monotonic()+seconds
    while time.monotonic()<end:
        pump()
        if predicate():return
    raise TimeoutError(str(notices[-3:]))
def idle():return not wb.pending and not wb.controller.busy() and not s.drawing_busy and not s.draw_queue
def check(name,value):
    if not value:raise AssertionError(name)
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def rows():return [asdict(a) for a in p.model.atoms]
def build(smiles):
    p.history.mark_saved();p.smiles.setText(smiles);p.build_molecule();wait(idle)
def keys(sequence):
    s.view_tabs.setCurrentIndex(1);s.canvas.setFocus();pump(.05);QTest.keySequence(s.canvas,QKeySequence(sequence));pump(.05)
def packet():return json.loads(bytes(app.clipboard().mimeData().data(MIME)).decode('utf-8'))
def copy_all():
    s.select_atom_ids(p.chemical_graph['atom_ids']);keys('Ctrl+C');wait(idle)
    wait(lambda:bool(app.clipboard().mimeData() and app.clipboard().mimeData().hasFormat(MIME)))
def paste_dialog():
    keys('Ctrl+V');wait(lambda:s.fragment_dialog is not None and s.fragment_dialog.isVisible());wait(idle)
    return s.fragment_dialog
def graph_metadata():
    return {k:copy.deepcopy(p.chemical_graph.get(k)) for k in ['atom_ids','bonds','isotope_numbers','frozen_atom_ids','internal_constraints','geometry_centers','stereo_bond_preferences','layout2d','coordinate_provenance']}
try:
    wait(lambda:len(wb.settings.results)==9 and idle());pump(.3)
    original=app.clipboard().mimeData();initial_count=len(original.formats()) if original else 0
    result['clipboard_initial_format_count']=initial_count
    if initial_count and not args.clipboard_preserved:raise RuntimeError('Native clipboard is nonempty; external preservation is required before this test may modify it.')
    clipboard_used=True
    build('[2H][13CH2][C@H](F)Cl')
    for i,a in enumerate(p.model.atoms):
        a.name='label-'+str(i);a.chain='B';a.residue='LIG';a.resid='20A';a.serial=201+i;a.qm=i==2
    ids=list(p.chemical_graph['atom_ids']);p.chemical_graph['frozen_atom_ids']=ids[:1]
    p.chemical_graph['internal_constraints']=[dict(kind='B',atom_ids=ids[:2],target=((p.model.atoms[0].x-p.model.atoms[1].x)**2+(p.model.atoms[0].y-p.model.atoms[1].y)**2+(p.model.atoms[0].z-p.model.atoms[1].z)**2)**.5)]
    p.model.geometryChanged.emit();s.total_charge.setText('0');s.multiplicity.setText('1')
    archive=s.save_document(out/'source.molcpmpass.json');original_hash=core.sha256(archive)
    source=rows();source_graph=graph_metadata();before=p.history.position;signature=s.stamp()
    copy_all();source_packet=packet()
    check('canvas Ctrl+C copies exact stable identities, explicit nuclei and table labels through the actual native clipboard',
          source_packet['selected_ids']==ids and source_packet['source']['atom_metadata'][0]['name']=='label-0'
          and source_packet['source']['protected_ids']==[ids[2]] and source_packet['source']['frozen_ids']==ids[:1])
    check('copy is read-only for source rows, graph, history, archive bytes and saved state',
          rows()==source and graph_metadata()==source_graph and p.history.position==before and s.stamp()==signature and core.sha256(archive)==original_hash and not p.history.dirty)
    text=p.smiles.text();p.smiles.setText('text-control-only');p.smiles.selectAll();p.smiles.setFocus();QTest.keySequence(p.smiles,QKeySequence.Copy);pump(.1)
    check('Ctrl+C in the molecular text entry keeps ordinary text editing and does not invoke selection copy',
          app.clipboard().text()=='text-control-only' and not app.clipboard().mimeData().hasFormat(MIME))
    p.smiles.setText(text);copy_all()
    # A table delegate must also keep its own text shortcut.
    p.table.scrollTo(p.proxy.mapFromSource(p.model.index(0,7)))
    p.table.edit(p.proxy.mapFromSource(p.model.index(0,7)));pump(.1)
    delegate=p.table.findChild(QLineEdit)
    check('the original coordinate table opens a native line editor',delegate is not None and delegate.isVisible())
    delegate.selectAll();delegate.setFocus();selected_text=delegate.selectedText();QTest.keySequence(delegate,QKeySequence.Copy);pump(.1)
    check('Ctrl+C in a coordinate delegate copies its numeric text rather than a molecule',app.clipboard().text()==selected_text and not app.clipboard().mimeData().hasFormat(MIME))
    QTest.keyClick(delegate,Qt.Key_Escape);copy_all()
    build('[He]');p.model.atoms[0].name='target-He';p.model.atoms[0].serial=201;p.model.atoms[0].chain='T';p.model.atoms[0].residue='GAS';p.model.atoms[0].resid='7';p.model.atoms[0].qm=True
    p.chemical_graph['frozen_atom_ids']=p.chemical_graph['atom_ids'][:];p.model.geometryChanged.emit()
    target=rows();target_graph=graph_metadata();before=p.history.position;dialog=paste_dialog()
    check('real Ctrl+V opens the initial-placement dialog without modifying the target',rows()==target and p.history.position==before and dialog.apply_button.isEnabled())
    QTest.mouseClick(dialog.cancel_button,Qt.LeftButton);pump(.1)
    check('cancelling native paste preserves complete target rows and metadata',rows()==target and graph_metadata()==target_graph and p.history.position==before)
    dialog=paste_dialog();w.presentation.set_language('en',persist=False);pump(.1)
    check('the real paste dialog translates without changing scientific values',dialog.windowTitle()=='Paste fragment' and dialog.apply_button.text()=='Paste into current molecule' and dialog.translation[0].value()!=0)
    check('the active cancellation button and the coordinate-axis conventions are unambiguous in English',
          dialog.cancel_button.text()=='Cancel' and dialog.cancel_button.isEnabled()
          and sum(label.text()=='X' for label in dialog.placement.findChildren(QLabel))==3
          and any(label.text().startswith('The rotation center') for label in dialog.placement.findChildren(QLabel)))
    dialog.grab().save(str(out/'paste-english.png'));w.presentation.set_language('zh_CN',persist=False)
    QTest.mouseClick(dialog.apply_button,Qt.LeftButton);wait(lambda:p.history.position>before);wait(idle)
    joined=rows();joined_graph=graph_metadata();new_ids=p.chemical_graph['atom_ids'][1:]
    check('one native paste appends fresh isotope/stereo identities while target rows and frozen state stay exact',
          p.history.position==before+1 and joined[0]==target[0] and not set(new_ids)&set(ids)
          and all(new[k]==old[k] for new,old in zip(joined[1:],source) for k in ['name','chain','residue','resid','element','qm'])
          and len({a['serial'] for a in joined})==len(joined) and len(joined_graph['frozen_atom_ids'])==2
          and len(joined_graph['internal_constraints'])==1 and set(s.selected_ids())==set(new_ids))
    check('graph-changing paste requires explicit electronic state and leaves source archive bytes intact',not s.total_charge.text() and not s.multiplicity.text() and core.sha256(archive)==original_hash)
    p.history.move(-1);pump(.1)
    check('one undo removes the entire pasted body and restores the original target graph and row labels',rows()==target and graph_metadata()==target_graph)
    p.history.move(1);pump(.1)
    check('redo restores every pasted row, isotope, constraint and identity exactly',rows()==joined and graph_metadata()==joined_graph)
    s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1');s.threads.setValue(2);s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
    joined_archive=s.save_document(out/'joined.molcpmpass.json');joined_hash=core.sha256(joined_archive)
    count=len(notices);s.start_quantum();wait(idle)
    check('the existing single-point entry still refuses an internally constrained document instead of silently dropping its constraints',
          s.external_result is None and len(notices)==count+1 and '内坐标约束' in notices[-1] and graph_metadata()==joined_graph)
    s.show_geometry_tools();geometry=s.geometry_dialog;geometry.table.selectRow(0)
    remove=next(b for b in geometry.findChildren(QPushButton) if b.text()=='删除选中约束')
    QTest.mouseClick(remove,Qt.LeftButton);geometry.hide();pump(.1)
    quantum_graph=graph_metadata()
    check('the normal geometry tools explicitly remove the SP-inapplicable constraint while keeping every atom unchanged',
          not quantum_graph['internal_constraints'] and rows()==joined)
    s.start_quantum();wait(idle,180)
    check('the pasted isotope body completes actual native two-thread HF and keeps editor geometry and metadata unchanged',
          s.external_result['scf_converged'] and s.external_result['atom_ids']==p.chemical_graph['atom_ids']
          and 13 in s.external_result['isotope_numbers'] and 2 in s.external_result['isotope_numbers'] and rows()==joined and graph_metadata()==quantum_graph)
    result['actual_hf']=dict(energy_hartree=s.external_result['energy_hartree'],source=s.external_result['source'])
    build('O');p.history.mark_saved();s.open_document(joined_archive);wait(idle)
    check('portable joined archive reopens exact source and target labels, fresh identities and all constraints/QM/frozen state',rows()==joined and graph_metadata()==joined_graph and core.sha256(joined_archive)==joined_hash)
    s.select_atom_ids(new_ids);before=p.history.position;source_stamp=s.stamp();source_dirty=p.history.dirty
    extracted=out/'extracted.molcpmpass.json'
    with patch.object(QFileDialog,'getSaveFileName',return_value=(str(extracted),'')):
        keys('Ctrl+Shift+C');wait(lambda:extracted.is_file());wait(idle)
    exported=json.loads(extracted.read_text())
    check('native extraction creates a separate existing-format work archive and leaves the source editor and saved state unchanged',
          exported['kind']=='molcpmpass_molecule' and len(exported['molecule']['atom_ids'])==len(source)
          and not set(exported['molecule']['atom_ids'])&set(new_ids)
          and rows()==joined and p.history.position==before and s.stamp()==source_stamp and p.history.dirty==source_dirty
          and not exported['quantum']['charge_text'] and not exported['quantum']['multiplicity_text'] and not exported['quantum']['options'])
    # Explicit capping plus an explicit external-constraint choice.
    build('[13CH3]CO');cap_ids=list(p.chemical_graph['atom_ids']);p.model.atoms[0].name='methyl-carbon';p.model.atoms[0].chain='C';p.model.atoms[0].residue='LIG';p.model.atoms[0].resid='9';p.model.atoms[0].qm=True
    p.chemical_graph['frozen_atom_ids']=cap_ids[:1]
    a,b=p.model.atoms[:2];p.chemical_graph['internal_constraints']=[dict(kind='B',atom_ids=cap_ids[:2],target=((a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2)**.5)]
    p.model.geometryChanged.emit();s.select_atom_ids(cap_ids[:1]);cap_source=rows();cap_graph=graph_metadata();before=p.history.position
    keys('Ctrl+Shift+C');wait(lambda:s.fragment_dialog is not None);wait(idle);dialog=s.fragment_dialog
    check('a cut extraction waits for explicit boundary handling and external-constraint acknowledgement',len(dialog.policies)==1 and not dialog.apply_button.isEnabled() and dialog.discard.isVisible())
    dialog.policies[0].setFocus();QTest.keyClick(dialog.policies[0],Qt.Key_Down);pump(.05)
    check('choosing an ordinary H cap does not silently discard a crossing constraint',dialog.policies[0].currentData()=='cap_hydrogen' and not dialog.apply_button.isEnabled() and dialog.lengths[0].value()==1.09)
    QTest.mouseClick(dialog.discard,Qt.LeftButton,pos=QPoint(12,dialog.discard.height()//2))
    check('acknowledging the external constraint enables only the declared cap operation',dialog.apply_button.isEnabled())
    capped_path=out/'capped.molcpmpass.json'
    with patch.object(QFileDialog,'getSaveFileName',return_value=(str(capped_path),'')):
        QTest.mouseClick(dialog.apply_button,Qt.LeftButton);wait(lambda:capped_path.is_file());wait(idle)
    check('cut extraction leaves the entire parent rows, graph and history unchanged',rows()==cap_source and graph_metadata()==cap_graph and p.history.position==before)
    count=len(notices);s.select_atom_ids(cap_ids[:1])
    keys('Ctrl+Shift+C');wait(lambda:s.fragment_dialog is not None);wait(idle);dialog=s.fragment_dialog
    dialog.policies[0].setCurrentIndex(1);dialog.discard.setChecked(True)
    with patch.object(QFileDialog,'getSaveFileName',return_value=(str(joined_archive),'')):
        QTest.mouseClick(dialog.apply_button,Qt.LeftButton);pump(.1)
    check('extraction refuses an existing archive path without modifying either the original file or source editor',
          core.sha256(joined_archive)==joined_hash and rows()==cap_source and p.history.position==before
          and len(notices)==count+1 and '已存在' in notices[-1])
    if s.fragment_dialog:QTest.mouseClick(s.fragment_dialog.cancel_button,Qt.LeftButton)
    cap_archive=json.loads(capped_path.read_text());check('the new archive records the actual H cap and explicit discarded constraint with labels and fresh frozen/QM identity',
          len(cap_archive['molecule']['coordinates'])==5 and len(cap_archive['molecule']['coordinate_provenance']['discarded_external_constraints'])==1
          and cap_archive['molecule']['atom_metadata'][0]['name']=='methyl-carbon' and len(cap_archive['qm_atom_ids'])==1)
    p.history.mark_saved();s.open_document(capped_path);wait(idle);cap_rows=rows();frozen_origin=[cap_rows[0][k] for k in ('x','y','z')]
    s.method.setCurrentIndex(s.method.findData('MMFF94'));s.max_steps.setValue(500);s.start_model_job('model_optimize');wait(lambda:idle() and s.job is None,120)
    check('the extracted cap completes actual native MMFF94 with exact frozen carbon, atom labels and nuclear identity',
          s.last_result['optimization']['converged'] and p.chemical_graph['isotope_numbers'][0]==13
          and [rows()[0][k] for k in ('x','y','z')]==frozen_origin and rows()[0]['name']=='methyl-carbon' and rows()[0]['qm']
          and all(rows()[i][k]==cap_rows[i][k] for i in range(5) for k in ['name','chain','residue','resid','serial']))
    # Unsupported cuts are visible; no fake canonical molecule is created.
    build('c1ccccc1');s.select_atom_ids(p.chemical_graph['atom_ids'][:3]);keys('Ctrl+Shift+C');wait(lambda:s.fragment_dialog is not None);wait(idle);dialog=s.fragment_dialog
    check('aromatic boundary data reaches the real dialog and remains explicitly unresolved',len(dialog.policies)==2 and not dialog.apply_button.isEnabled() and all(c.count()==1 for c in dialog.policies))
    QTest.mouseClick(dialog.cancel_button,Qt.LeftButton);copy_all()
    build('[He]');before=p.history.position;dialog=paste_dialog();p.model.atoms[0].x+=.02;p.model.geometryChanged.emit();changed=rows();count=len(notices)
    QTest.mouseClick(dialog.apply_button,Qt.LeftButton);pump(.1)
    check('a changed target cannot accept an old modal placement',rows()==changed and p.history.position==before+1 and len(notices)==count+1 and '已变化' in notices[-1])
    dialog=paste_dialog();before=p.history.position;count=len(notices);QTest.mouseClick(dialog.apply_button,Qt.LeftButton)
    check('paste actually starts an existing resource-owning asynchronous worker',bool(wb.pending))
    p.model.atoms[0].y+=.03;p.model.geometryChanged.emit();changed=rows();wait(idle)
    check('a late real paste result cannot overwrite a newer source edit',rows()==changed and p.history.position==before+1 and len(notices)==count+1 and '旧结果' in notices[-1])
    data=QMimeData();data.setText('not-a-molecular-selection');app.clipboard().setMimeData(data);before=p.history.position;count=len(notices);keys('Ctrl+V');pump(.1)
    check('foreign clipboard text cannot replace or partially edit the current molecule',rows()==changed and p.history.position==before and len(notices)==count+1)
    data=QMimeData();data.setData(MIME,json.dumps(source_packet).encode('utf-8'));app.clipboard().setMimeData(data)
    p.history.mark_saved();s.new_molecule();wait(idle);before=p.history.position;dialog=paste_dialog()
    QTest.mouseClick(dialog.apply_button,Qt.LeftButton);wait(lambda:len(p.model.atoms)==len(source));wait(idle)
    check('actual paste into a new empty document preserves the complete copied rows and nuclear state with fresh identity',
          all(a[k]==b[k] for a,b in zip(rows(),source) for k in ['x','y','z','name','chain','residue','resid','serial','qm'])
          and not set(p.chemical_graph['atom_ids'])&set(ids) and len(p.chemical_graph['internal_constraints'])==1)
    p.history.move(-1);pump(.1)
    check('one undo of empty-document paste restores the genuinely empty document',not p.model.atoms and p.history.position==before)
    check('all scientific source and successful extraction archives retain their original bytes',core.sha256(archive)==original_hash and core.sha256(joined_archive)==joined_hash)
    result['notices']=notices;w.grab().save(str(out/'last-native-state.png'))
except BaseException:result['errors'].append(traceback.format_exc());result['notices']=notices
finally:
    if wb.controller.busy():wb.controller.stop();wait(lambda:not wb.controller.busy())
    wait(lambda:not wb.pending)
    if s.fragment_dialog:s.fragment_dialog.close()
    if clipboard_used:app.clipboard().clear();pump(.1)
    p.history.mark_saved();core.atomic_json(out/'result.json',result);print(json.dumps(result,ensure_ascii=False));w.close();app.processEvents()
raise SystemExit(bool(result['errors']))
