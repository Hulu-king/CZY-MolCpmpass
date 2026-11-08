"""Native directed connections, typed archives, graph editor and 3D overlays.

This checks molecular construction, not a metal electronic-structure model.
Includes real geometric sites and ligand controls over the same document.
"""
import argparse
import copy
import json
import math
import os
from pathlib import Path
import sys
import time
import traceback

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True)
out=Path(parser.parse_args().output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import QEventLoop,QTimer,QPoint,QPointF,Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QFileDialog,QTableWidget,QStyle,QStyleOptionComboBox
from czy_workbench import core
from czy_workbench.standalone import create_window
from tests.workbench.test_bond_semantics import cisplatin,independent
from tests.workbench.test_manual_builder import independent_ring_readback

core.SETTINGS=out/'tools.json'
app=QApplication([])
w,_=create_window(app,native_only=True,preferences=out/'preferences.json')
w.resize(1440,960);w.show()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace
notices=[];wb.notice=notices.append
result=dict(checks=[],errors=[],scope='Typed molecular construction and native I/O; no metal QM or parameter accuracy acceptance')


def pump():
    loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()


def idle():
    return not wb.pending and not s.drawing_busy and not s.draw_queue and not wb.controller.busy()


def wait(predicate,seconds=60):
    deadline=time.monotonic()+seconds
    while time.monotonic()<deadline:
        pump()
        if predicate():return
    raise TimeoutError(str(notices))


def check(name,condition):
    if not condition:raise AssertionError(name+': '+str(notices))
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)


def combo_text_fits(combo):
    option=QStyleOptionComboBox();combo.initStyleOption(option)
    text_rect=combo.style().subControlRect(QStyle.CC_ComboBox,option,QStyle.SC_ComboBoxEditField,combo)
    return text_rect.width()>=combo.fontMetrics().horizontalAdvance(combo.currentText())


def js(code):
    values=[];p.web.page().runJavaScript(code,values.append)
    wait(lambda:bool(values),20);return values[0]


def web_click(hit):
    target=p.web.focusProxy() or p.web
    target.setFocus();pump()
    point=QPoint(round(hit['x']),round(hit['y']))
    QTest.mouseMove(target,point,50);pump()
    QTest.mouseClick(target,Qt.LeftButton,Qt.NoModifier,point,50)


def point(x,y):return s.canvas.mapFromScene(QPointF(x*65,-y*65))


def click(x,y):
    QTest.mouseClick(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point(x,y));wait(idle)


def drag(a,b):
    target=s.canvas.viewport();QTest.mousePress(target,Qt.LeftButton,Qt.NoModifier,a)
    QTest.mouseMove(target,b,70);QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,b);wait(idle)


def editor_roundtrip():
    def accept():
        dialog=app.activeModalWidget()
        bonds=next(table for table in dialog.findChildren(QTableWidget) if table.columnCount()==3)
        check('the original graph table exposes directed arrows rather than single-bond numbers',
              any(bonds.item(row,2).text()=='->' for row in range(bonds.rowCount())))
        dialog.accept()
    QTimer.singleShot(100,accept);p.edit_graph();wait(idle)


try:
    wait(lambda:len(wb.settings.results)==9 and idle())
    p.history.mark_saved();s.new_molecule()
    check('the drawing element selector contains the existing 118-element catalogue',s.element.count()==118 and s.element.findText('Pt')>=0)
    s.element.setCurrentText('N');click(0,0)
    QTest.keyClick(s.canvas,Qt.Key_Escape)
    s.element.setCurrentText('Pt');click(2,0)
    ids=list(p.chemical_graph['atom_ids'])
    check('manual N and Pt placement creates no guessed metal hydride',p.chemical_graph['implicit_hydrogens_by_atom']==[3,0])
    p.pick(2);s.edit('charge',charge=2);wait(idle)
    s.view_tabs.setCurrentIndex(1);s.drag_mode.setCurrentIndex(3);s.bond_order.setCurrentIndex(0)
    drag(point(*s.canvas.positions[0]),point(*s.canvas.positions[1]))
    covalent=copy.deepcopy(p.chemical_graph);before=p.history.position;count=len(notices)
    s.bond_order.setCurrentIndex(4)
    a,b=s.canvas.positions[:2];click((a[0]+b[0])/2,(a[1]+b[1])/2)
    check('a plain bond click cannot guess the donor/acceptor direction or change chemistry',
          len(notices)==count+1 and p.history.position==before and p.chemical_graph['bonds']==covalent['bonds'])
    before=p.history.position;drag(point(*s.canvas.positions[0]),point(*s.canvas.positions[1]))
    graph=copy.deepcopy(p.chemical_graph)
    check('a physical donor-to-acceptor drag creates one true directed coordination edit',
          len(graph['bonds'])==1 and graph['bonds'][0]['kind']=='dative' and graph['bonds'][0]['order'] is None
          and graph['bonds'][0]['a']==1 and graph['bonds'][0]['b']==2 and graph['implicit_hydrogens_by_atom']==[3,0]
          and p.history.position==before+1 and graph['atom_ids']==ids)
    check('the 2D coordination link has a separate line and actual arrowhead',
          sum(item.data(2)=='dative' for item in s.canvas.scene().items())==2)
    p.history.move(-1);check('undo restores the original covalent connection and H population',
          p.chemical_graph['bonds']==covalent['bonds'] and p.chemical_graph['implicit_hydrogens_by_atom']==[2,0]
          and p.chemical_graph['atom_ids']==ids)
    p.history.move(1);check('redo retains the actual directed bond type',p.chemical_graph['bonds']==graph['bonds'])
    s.view_tabs.setCurrentIndex(0)
    wait(lambda:js('window.loaded===true && window.renderedMolecularLinks.length===1') is True)
    check('real NGL displays the original two atoms with zero fabricated covalent bonds and one arrow buffer',
          js('window.modelComponent.structure.atomCount===2 && window.modelComponent.structure.bondCount===0 && window.molecularLinksComponent.reprList.length>0') is True)
    s.drag_mode.setCurrentIndex(1);before=p.history.position
    preview=js('(()=>{stage.transformAtom=window.modelComponent.structure.getAtomProxy(0);stage.transformComponent=window.modelComponent;stage.mouseObserver.buttons=1;stage.mouseObserver.key=0;stage.mouseObserver.signals.dragged.dispatch(12,6);const a=window.modelComponent.structure.getAtomProxy(0),b=window.modelComponent.structure.getAtomProxy(1),l=window.renderedMolecularLinks[0];return JSON.stringify({editing:window.dragEdit!==null,from:l.from,expected:[a.x+.18*(b.x-a.x),a.y+.18*(b.y-a.y),a.z+.18*(b.z-a.z)]});})()')
    preview=json.loads(preview)
    check('a real NGL drag preview moves the arrow buffer while leaving document coordinates uncommitted',
          preview['editing'] and max(abs(a-b) for a,b in zip(preview['from'],preview['expected']))<1e-8
          and p.history.position==before and [[a.x,a.y,a.z] for a in p.model.atoms]==[[a[k] for k in ('x','y','z')] for a in graph['atoms']])
    js('document.dispatchEvent(new KeyboardEvent("keydown",{key:"Escape"}));window.dispatchEvent(new MouseEvent("mouseup"));true')
    check('cancelling that preview restores the arrow and preserves the typed document',
          js('window.dragEdit===null') is True and p.history.position==before and p.chemical_graph['bonds']==graph['bonds'])
    editor_roundtrip()
    check('graph-table acceptance preserves the ammonia donor and directed type',
          p.chemical_graph['bonds']==graph['bonds'] and p.chemical_graph['implicit_hydrogens_by_atom']==[3,0])
    archive=s.save_document(out/'manual-dative.molcpmpass.json');source_hash=core.sha256(archive)
    p.history.mark_saved();s.new_molecule();s.open_document(archive);wait(idle)
    check('archive reopen retains canonical V3000 and atom identities without touching source bytes',
          'V3000' in p.molblock and p.chemical_graph['atom_ids']==ids and p.chemical_graph['bonds']==graph['bonds']
          and core.sha256(archive)==source_hash)
    s.view_tabs.setCurrentIndex(0);s.drag_mode.setCurrentIndex(5)
    wait(lambda:js('window.loaded===true && window.renderedMolecularLinks.length===1') is True)
    hit=js('(()=>{const l=window.renderedMolecularLinks[0],v=new NGL.Vector3(...l.from).add(new NGL.Vector3(...l.to)).multiplyScalar(.5);const xy=stage.viewerControls.getPositionOnCanvas(v);const p=stage.pickingControls.pick(xy.x,xy.y);return JSON.stringify({x:xy.x,y:stage.viewer.height-xy.y,type:p&&p.type,name:p&&p.object&&p.object.name});})()')
    hit=json.loads(hit);result['physical_arrow_pick']=hit
    check('the NGL picking buffer identifies the directed arrow itself',hit.get('name')=='molecular-link:1:2')
    before=p.history.position;web_click(hit)
    wait(lambda:idle() and p.history.position>before,15)
    check('an actual 3D eraser click deletes the picked directed connection',p.chemical_graph['bonds']==[] and p.chemical_graph['atom_ids']==ids)
    p.history.move(-1);wait(idle)
    # Explicit user coordinates are the fixture's geometry; no optimization is claimed.
    complex_graph=cisplatin();p.history.mark_saved();s.new_molecule();s.commit(complex_graph)
    complex_ids=list(p.chemical_graph['atom_ids']);original=independent(p.chemical_graph)
    editor_roundtrip()
    check('the original editor preserves isotope, formal charge, explicit H and all four donor directions',
          p.chemical_graph['atom_ids']==complex_ids and independent(p.chemical_graph)==original
          and p.chemical_graph['isotope_numbers'][:2]==[195,15]
          and sum(b['kind']=='dative' for b in p.chemical_graph['bonds'])==4)
    s.view_tabs.setCurrentIndex(0);s.drag_mode.setCurrentIndex(0)
    wait(lambda:js('window.loaded===true && window.renderedMolecularLinks.length===4') is True)
    check('the real complex viewer has eleven atoms, exactly six covalent N-H bonds and four arrows',
          js('window.modelComponent.structure.atomCount===11 && window.modelComponent.structure.bondCount===6 && window.renderedMolecularLinks.every(l=>l.b===1)') is True)
    base_coordinates=[[a.x,a.y,a.z] for a in p.model.atoms]
    vectors=[[.25,0.,0.] if i==1 else [0.,0.,0.] for i in range(len(base_coordinates))]
    preview=dict(stamp=s.stamp()[1],base=base_coordinates,vector=vectors,scale=1.)
    moved=js('(()=>{const ok=window.showNormalMode('+json.dumps(preview)+');const a=window.modelComponent.structure.getAtomProxy(1),b=window.modelComponent.structure.getAtomProxy(0),l=window.renderedMolecularLinks.find(l=>l.a===2);return JSON.stringify({ok,from:l.from,expected:[a.x+.18*(b.x-a.x),a.y+.18*(b.y-a.y),a.z+.18*(b.z-a.z)]});})()')
    moved=json.loads(moved)
    check('the existing vibration viewer updates coordination arrows with a synthetic display displacement',
          moved['ok'] and max(abs(a-b) for a,b in zip(moved['from'],moved['expected']))<1e-8)
    js('window.stopNormalMode();true')
    check('ending that display preview preserves canonical molecule coordinates and identity',
          [[a.x,a.y,a.z] for a in p.model.atoms]==base_coordinates and p.chemical_graph['atom_ids']==complex_ids
          and js('window.normalModePreview===null') is True)
    w.grab().save(str(out/'coordination-3d.png'))
    destination=out/'isotope-complex.sdf';dialog=QFileDialog.getSaveFileName
    QFileDialog.getSaveFileName=lambda *a,**k:(str(destination),'SDF')
    try:p.save()
    finally:QFileDialog.getSaveFileName=dialog
    reread=core.chemical_request('load',path=str(destination))
    check('SDF export uses the canonical typed V3000 graph rather than its viewer projection',
          'V3000' in destination.read_text() and independent(reread)==original
          and sum(b['kind']=='dative' for b in reread['bonds'])==4 and core.sha256(archive)==source_hash)
    s.view_tabs.setCurrentIndex(1);pump();w.grab().save(str(out/'coordination-2d.png'))
    # The new controls are used through their real native widgets and picking buffers.
    p.history.mark_saved();s.new_molecule();s.show_coordination_tools();d=s.coordination_dialog
    QTest.mouseClick(d.define_button,Qt.LeftButton);wait(idle)
    check('the geometry dialog creates one real carbon and four editable tetrahedral sites',
          len(p.model.atoms)==1 and len(p.chemical_graph['geometry_centers'][0]['slots'])==4
          and d.center.currentData()==p.chemical_graph['atom_ids'][0])
    d.grab().save(str(out/'geometry-sites-dialog.png'))
    center=d.center.currentData();bare=copy.deepcopy(p.chemical_graph)
    d.hide();s.view_tabs.setCurrentIndex(0);s.drag_mode.setCurrentIndex(0)
    wait(lambda:js('window.loaded===true && window.renderedGeometryPorts.length===4') is True)
    check('3D geometric handles do not add dummy atoms or bonds to the molecular viewer',
          js('window.modelComponent.structure.atomCount===1 && window.modelComponent.structure.bondCount===0') is True)
    hit=json.loads(js('(()=>{for(const port of window.renderedGeometryPorts){const xy=stage.viewerControls.getPositionOnCanvas(new NGL.Vector3(...port.position)),p=stage.pickingControls.pick(xy.x,xy.y);if(p&&p.object&&p.object.name===port.name)return JSON.stringify({site:port.site,name:p.object.name,x:xy.x,y:stage.viewer.height-xy.y});}return "null";})()'))
    check('a real geometry handle has an independently identifiable 3D picking primitive',bool(hit))
    web_click(hit)
    wait(lambda:d.isVisible() and d.table.currentRow()==hit['site'])
    check('an actual 3D handle click selects its center and exact site',d.center.currentData()==center)
    d.hide();s.view_tabs.setCurrentIndex(1);pump()
    handle=next(item for item in s.canvas.scene().items() if item.data(3)==[center,2])
    QTest.mouseClick(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,s.canvas.mapFromScene(handle.sceneBoundingRect().center()))
    wait(lambda:d.isVisible() and d.table.currentRow()==2)
    check('an actual 2D handle click opens the same geometry dialog without adding atoms',len(p.model.atoms)==1)
    count=len(notices);p.save();s.send_to_md();s.preview_quantum();s.start_model_job('model_optimize')
    check('unfinished construction is refused at native structure export, MD, quantum and optimization entrances',
          len(notices)==count+4 and all('未连接' in message for message in notices[count:]))
    pending=s.save_document(out/'unfinished-sites.molcpmpass.json');pending_hash=core.sha256(pending)
    p.history.mark_saved();s.new_molecule();s.open_document(pending);wait(idle)
    check('unfinished work archives preserve exact site definitions and source bytes',
          p.chemical_graph['geometry_centers']==bare['geometry_centers'] and core.sha256(pending)==pending_hash and not p.history.dirty)
    d.center.setCurrentIndex(d.center.findData(center));before=p.history.position
    QTest.mouseClick(d.fill_button,Qt.LeftButton);wait(idle)
    methane=copy.deepcopy(p.chemical_graph)
    check('the one native H-fill action makes actual methane and one undo transaction',
          p.chemical_graph['properties']['formula']=='CH4' and len(p.model.atoms)==5 and p.history.position==before+1
          and all(slot['occupant_id'] for slot in p.chemical_graph['geometry_centers'][0]['slots']))
    p.history.move(-1);wait(idle)
    check('undo returns to the single carbon with four genuine open sites',len(p.model.atoms)==1 and p.chemical_graph['geometry_centers']==bare['geometry_centers'])
    p.history.move(1);wait(idle)
    p.history.mark_saved();before_coordinates=[[a.x,a.y,a.z] for a in p.model.atoms]
    QTest.mouseClick(d.clear_button,Qt.LeftButton);wait(idle)
    check('removing only editing metadata marks the document dirty without deleting or moving atoms',
          p.history.dirty and p.chemical_graph['geometry_centers']==[] and [[a.x,a.y,a.z] for a in p.model.atoms]==before_coordinates)
    p.history.move(-1);wait(idle)
    project=out/'geometry-project';project.mkdir();w.project_path_input.setText(str(project));d.hide()
    s.method.setCurrentText('MMFF94');s.max_steps.setValue(2000);s.start_model_job('model_optimize');wait(idle)
    check('site-built methane completes the existing real force-field optimization with retained identities and site definitions',
          wb.controller.records[-1]['status']=='process_succeeded' and p.chemical_graph['optimization']['converged']
          and p.chemical_graph['atom_ids']==methane['atom_ids'] and p.chemical_graph['geometry_centers']==methane['geometry_centers'])
    s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('HF');s.basis.setText('sto-3g')
    s.total_charge.setText('0');s.multiplicity.setText('1');s.threads.setValue(2)
    s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));s.start_quantum();wait(idle,180)
    check('the site-built and optimized organic molecule enters the existing open quantum engine with explicit charge and spin',
          wb.controller.records[-1]['status']=='process_succeeded' and s.external_result['scf_converged']
          and s.external_result['atom_ids']==methane['atom_ids'])
    p.history.mark_saved();s.new_molecule();s.show_coordination_tools();d.center.setCurrentIndex(0)
    d.element.setCurrentText('Pt');d.charge.setValue(2);d.geometry.setCurrentIndex(d.geometry.findData('square_planar'))
    d.profile.setCurrentIndex(d.profile.findData('in'));d.apply_profile()
    QTest.mouseClick(d.define_button,Qt.LeftButton);wait(idle)
    metal=p.chemical_graph['atom_ids'][0]
    for site,name,length in [(0,'ammonia',2.05),(2,'ammonia',2.05),(1,'chloride',2.3),(3,'chloride',2.3)]:
        d.table.selectRow(site);d.table.cellWidget(site,2).setValue(length)
        d.attachment.setCurrentIndex(d.attachment.findData('ligand:'+name))
        QTest.mouseClick(d.attach_button,Qt.LeftButton);wait(idle)
    complex_built=copy.deepcopy(p.chemical_graph);definition=complex_built['geometry_centers'][0]
    check('the native ports construct explicit ammonia and chloride ligands with four correctly directed donor edges',
          len(p.model.atoms)==11 and len(complex_built['bonds'])==10
          and sum(b['kind']=='dative' for b in complex_built['bonds'])==4 and complex_built['properties']['formal_charge']==0)
    old_smiles=independent(complex_built)['smiles'];occupants=[slot['occupant_id'] for slot in definition['slots']]
    occupants[1],occupants[2]=occupants[2],occupants[1]
    for site,identity in enumerate(occupants):
        combo=d.table.cellWidget(site,3);combo.setCurrentIndex(combo.findData(identity))
    QTest.mouseClick(d.reorient_button,Qt.LeftButton);wait(idle)
    check('native cis/trans ligand reassignment changes actual geometry and keeps typed connections and identities',
          p.chemical_graph['atom_ids']==complex_built['atom_ids'] and p.chemical_graph['bonds']==complex_built['bonds']
          and independent(p.chemical_graph)['smiles']!=old_smiles)
    p.history.move(-1);wait(idle);p.pick(complex_built['atom_ids'].index(occupants[1])+1);s.freeze(True)
    for site,identity in enumerate(occupants):
        combo=d.table.cellWidget(site,3);combo.setCurrentIndex(combo.findData(identity))
    before=p.history.position;count=len(notices);QTest.mouseClick(d.reorient_button,Qt.LeftButton);wait(idle)
    check('native ligand reorientation cannot move a frozen ligand',p.history.position==before and len(notices)==count+1 and '冻结' in notices[-1])
    s.freeze(False)
    n_ids=[slot['occupant_id'] for site,slot in enumerate(definition['slots']) if site in (0,2)]
    points=[[p.model.atoms[complex_built['atom_ids'].index(identity)].__getattribute__(k) for k in ('x','y','z')] for identity in n_ids]
    p.chemical_graph['internal_constraints']=[dict(kind='B',atom_ids=n_ids,target=math.dist(*points))]
    p.model.geometryChanged.emit()
    for site,identity in enumerate(occupants):
        combo=d.table.cellWidget(site,3);combo.setCurrentIndex(combo.findData(identity))
    before=p.history.position;count=len(notices);QTest.mouseClick(d.reorient_button,Qt.LeftButton);wait(idle)
    check('native ligand reorientation enforces an existing interligand distance constraint',
          p.history.position==before and len(notices)==count+1 and '约束' in notices[-1])
    p.chemical_graph['internal_constraints']=[];p.model.geometryChanged.emit()
    built_archive=s.save_document(out/'site-built-complex.molcpmpass.json');built_hash=core.sha256(built_archive)
    before_sites=copy.deepcopy(p.chemical_graph['geometry_centers']);before_xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    p.history.mark_saved();s.new_molecule();s.open_document(built_archive);wait(idle)
    check('the constructed metal complex archive retains site roles, exact coordinates, identities and source bytes',
          p.chemical_graph['geometry_centers']==before_sites and [[a.x,a.y,a.z] for a in p.model.atoms]==before_xyz
          and p.chemical_graph['atom_ids']==complex_built['atom_ids'] and core.sha256(built_archive)==built_hash)
    d.hide();s.view_tabs.setCurrentIndex(0)
    wait(lambda:js('window.loaded===true && window.renderedMolecularLinks.length===4 && window.renderedGeometryPorts.length===0') is True)
    check('completed coordination sites leave only actual atoms and the four explicit 3D donor arrows',js('window.modelComponent.structure.atomCount===11') is True)
    w.grab().save(str(out/'geometry-coordination-3d.png'))
    p.history.mark_saved();s.new_molecule();s.show_coordination_tools();d.center.setCurrentIndex(0)
    d.element.setCurrentText('Fe');d.charge.setValue(3);d.geometry.setCurrentIndex(d.geometry.findData('octahedral'))
    d.profile.setCurrentIndex(d.profile.findData('in'));d.apply_profile()
    QTest.mouseClick(d.define_button,Qt.LeftButton);wait(idle)
    for site in range(6):
        d.table.selectRow(site);d.table.cellWidget(site,2).setValue(2.30)
        d.attachment.setCurrentIndex(d.attachment.findData('ligand:chloride'))
        QTest.mouseClick(d.attach_button,Qt.LeftButton);wait(idle)
    check('native octahedral construction produces seven real atoms and six incoming directed ligands with declared charge',
          len(p.model.atoms)==7 and len(p.chemical_graph['bonds'])==6
          and all(b['kind']=='dative' and b['b']==1 for b in p.chemical_graph['bonds'])
          and p.chemical_graph['properties']['formal_charge']==-3
          and all(slot['occupant_id'] for slot in p.chemical_graph['geometry_centers'][0]['slots']))
    d.hide()
    w.presentation.set_language('en',persist=False);pump()
    check('the English connection label still distinguishes directed coordination',s.bond_order.itemText(4)=='Dative bond (donor → acceptor)')
    check('the new site controls and geometry catalogue follow the existing English interface',
          d.fill_button.text()=='Fill single-bond sites with H'
          and d.geometry.itemText(d.geometry.findData('octahedral'))=='Octahedral · 6 sites')
    w.presentation.set_language('zh_CN',persist=False);d.hide();p.history.mark_saved();s.new_molecule()
    s.show_coordination_tools();d.center.setCurrentIndex(0);d.element.setCurrentText('C');d.charge.setValue(0)
    d.profile.setCurrentIndex(d.profile.findData('aromatic'));d.apply_profile()
    QTest.mouseClick(d.define_button,Qt.LeftButton);wait(idle)
    d.h_length.setValue(1.09);QTest.mouseClick(d.fill_button,Qt.LeftButton);wait(idle)
    pending_aromatic=copy.deepcopy(p.chemical_graph);before=p.history.position;count=len(notices)
    check('an unfinished aromatic profile contains real C/H and two metadata sites, never isolated aromatic atoms or bonds',
          len(p.model.atoms)==2 and len(pending_aromatic['bonds'])==1
          and not any(a['aromatic'] for a in pending_aromatic['atom_properties'])
          and [slot['bond'] for slot in pending_aromatic['geometry_centers'][0]['slots'] if slot['occupant_id'] is None]==['1.5','1.5'])
    d.table.selectRow(0);d.attachment.setCurrentIndex(d.attachment.findData('atom'));d.atom_element.setCurrentText('C')
    QTest.mouseClick(d.attach_button,Qt.LeftButton);wait(idle)
    check('a native single-ended aromatic attachment refuses before changing atoms, geometry or history',
          len(notices)==count+1 and '完整环内' in notices[-1] and p.history.position==before
          and p.chemical_graph['atom_ids']==pending_aromatic['atom_ids'] and p.chemical_graph['bonds']==pending_aromatic['bonds'])
    count=len(notices);p.save();s.send_to_md();s.preview_quantum();s.start_model_job('model_optimize')
    check('unfinished aromatic sites refuse structure export, MD, quantum and optimization rather than becoming an implicit molecule',
          len(notices)==count+4 and not wb.controller.busy() and p.history.position==before)
    unfinished=s.save_document(out/'unfinished-aromatic.molcpmpass.json');unfinished_hash=core.sha256(unfinished)
    d.hide();p.history.mark_saved();s.new_molecule();s.open_document(unfinished);wait(idle)
    check('an unfinished aromatic archive preserves metadata, exact coordinates and the incomplete-computation boundary',
          p.chemical_graph['geometry_centers']==pending_aromatic['geometry_centers']
          and [[a.x,a.y,a.z] for a in p.model.atoms]==[[a[k] for k in ('x','y','z')] for a in pending_aromatic['atoms']]
          and core.sha256(unfinished)==unfinished_hash)
    s.view_tabs.setCurrentIndex(0);wait(lambda:js('window.loaded===true && window.renderedGeometryPorts.length===2') is True)
    check('the actual NGL scene renders two empty aromatic sites while retaining only the two real atoms',
          js('window.modelComponent.structure.atomCount===2') is True)
    p.history.mark_saved();s.new_molecule();s.drag_mode.setCurrentIndex(6)
    s.ring_template.setCurrentIndex(s.ring_template.findData('benzene'))
    s.ring_connection.setCurrentIndex(s.ring_connection.findData('attach'));s.ring_port.setCurrentIndex(0);click(0,0)
    s.generate_3d();wait(idle);p.pick(1);s.edit('isotope',isotope=13);wait(idle)
    aromatic_source=copy.deepcopy(p.chemical_graph);aromatic_xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    aromatic_archive=s.save_document(out/'aromatic-source.molcpmpass.json');aromatic_hash=core.sha256(aromatic_archive)
    p.pick(1);s.show_coordination_tools();d.center.setCurrentIndex(d.center.findData(aromatic_source['atom_ids'][0]))
    d.profile.setCurrentIndex(d.profile.findData('aromatic'));d.apply_profile()
    before=p.history.position;QTest.mouseClick(d.read_button,Qt.LeftButton)
    rows=d.slots()
    check('reading existing aromatic connections fills actual typed neighbors and lengths without a molecular edit',
          [slot['bond'] for slot in rows]==['1.5','1.5','1'] and all(slot['occupant_id'] for slot in rows)
          and p.history.position==before and p.chemical_graph['bonds']==aromatic_source['bonds']
          and [[a.x,a.y,a.z] for a in p.model.atoms]==aromatic_xyz
          and all(abs(slot['length']-math.dist(aromatic_xyz[0],aromatic_xyz[aromatic_source['atom_ids'].index(slot['occupant_id'])]))<1e-8 for slot in rows))
    QTest.mouseClick(d.define_button,Qt.LeftButton);wait(idle);bound_aromatic=copy.deepcopy(p.chemical_graph)
    check('binding a real aromatic center preserves canonical graph, isotope, layout and coordinate provenance in one edit',
          p.history.position==before+1 and bound_aromatic['bonds']==aromatic_source['bonds']
          and bound_aromatic['atom_ids']==aromatic_source['atom_ids'] and bound_aromatic['isotope_numbers'][0]==13
          and bound_aromatic['layout2d']==aromatic_source['layout2d'] and [[a.x,a.y,a.z] for a in p.model.atoms]==aromatic_xyz
          and bound_aromatic['coordinate_provenance']==aromatic_source['coordinate_provenance']
          and bound_aromatic['geometry_edit']['coordinates_changed'] is False)
    p.history.move(-1)
    check('undo removes only the aromatic site definition while retaining the original molecule',
          not p.chemical_graph.get('geometry_centers') and p.chemical_graph['bonds']==aromatic_source['bonds'])
    p.history.move(1)
    check('redo restores exact aromatic roles and occupant identities',
          p.chemical_graph['geometry_centers']==bound_aromatic['geometry_centers'])
    d.load_center();occupants=[slot['occupant_id'] for slot in bound_aromatic['geometry_centers'][0]['slots']]
    for row,identity in enumerate([occupants[1],occupants[0],occupants[2]]):
        combo=d.table.cellWidget(row,3);combo.setCurrentIndex(combo.findData(identity))
    before=p.history.position;count=len(notices);QTest.mouseClick(d.reorient_button,Qt.LeftButton);wait(idle)
    check('an aromatic ring cannot be torn apart by the existing rigid ligand reassignment control',
          p.history.position==before and len(notices)==count+1 and '闭环或螯合' in notices[-1]
          and [[a.x,a.y,a.z] for a in p.model.atoms]==aromatic_xyz)
    d.load_center();hydrogen=occupants[2];p.pick(aromatic_source['atom_ids'].index(hydrogen)+1);s.freeze(True)
    d.table.selectRow(2);d.table.cellWidget(2,2).setValue(1.52)
    d.attachment.setCurrentIndex(d.attachment.findData('fragment:methyl'))
    before=p.history.position;count=len(notices);QTest.mouseClick(d.attach_button,Qt.LeftButton);wait(idle)
    check('native substitution cannot consume the protected H on an aromatic single-bond site',
          p.history.position==before and len(notices)==count+1 and '占用' in notices[-1]
          and hydrogen in p.chemical_graph['atom_ids'])
    s.freeze(False);d.table.selectRow(2);d.table.cellWidget(2,2).setValue(1.52)
    QTest.mouseClick(d.attach_button,Qt.LeftButton);wait(idle)
    substituted=copy.deepcopy(p.chemical_graph);readback=independent_ring_readback(substituted,'C[13c]1ccccc1')
    retained=dict(zip(aromatic_source['atom_ids'],aromatic_xyz))
    check('a real aromatic single-site methyl substitution yields the independently defined labeled toluene graph',
          len(p.model.atoms)==15 and substituted['properties']['formula']=='C7H8' and readback['actual']==readback['reference']
          and sum(b['kind']=='aromatic' for b in substituted['bonds'])==6 and hydrogen not in substituted['atom_ids']
          and abs(math.dist([getattr(p.model.atoms[0],k) for k in ('x','y','z')],
              [getattr(p.model.atoms[substituted['atom_ids'].index(substituted['geometry_centers'][0]['slots'][2]['occupant_id'])],k) for k in ('x','y','z')])-1.52)<1e-8
          and substituted['geometry_centers'][0]['slots'][2]['length']==1.52
          and all([a.x,a.y,a.z]==retained[identity] for identity,a in zip(substituted['atom_ids'],p.model.atoms) if identity in retained)
          and all(slot['occupant_id'] for slot in substituted['geometry_centers'][0]['slots']))
    substituted_archive=s.save_document(out/'aromatic-substituted.molcpmpass.json');substituted_hash=core.sha256(substituted_archive)
    d.hide();p.history.mark_saved();s.new_molecule();s.open_document(substituted_archive);wait(idle)
    check('aromatic role and isotope metadata survive archive reopen with exact source geometry',
          p.chemical_graph['geometry_centers']==substituted['geometry_centers']
          and p.chemical_graph['atom_ids']==substituted['atom_ids'] and p.chemical_graph['bonds']==substituted['bonds']
          and p.chemical_graph['preparation_state']==substituted['preparation_state']
          and [[a.x,a.y,a.z] for a in p.model.atoms]==[[a[k] for k in ('x','y','z')] for a in substituted['atoms']]
          and core.sha256(substituted_archive)==substituted_hash)
    destination=out/'aromatic-substituted.sdf';save_dialog=QFileDialog.getSaveFileName
    QFileDialog.getSaveFileName=lambda *a,**k:(str(destination),'SDF')
    try:p.save()
    finally:QFileDialog.getSaveFileName=save_dialog
    readback=independent_ring_readback(dict(molblock=destination.read_text().split('$$$$')[0]),'C[13c]1ccccc1')
    check('native SDF export retains actual cyclic aromatic bonds and the selected 13C nucleus',readback['actual']==readback['reference'])
    s.method.setCurrentText('MMFF94');s.max_steps.setValue(2000);s.start_model_job('model_optimize');wait(idle,120)
    check('the aromatic-site substituted molecule completes real force-field optimization without losing site identity',
          s.last_result['optimization']['converged'] and p.chemical_graph['atom_ids']==substituted['atom_ids']
          and p.chemical_graph['geometry_centers']==substituted['geometry_centers'])
    s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('HF');s.basis.setText('sto-3g')
    s.total_charge.setText('0');s.multiplicity.setText('1');s.threads.setValue(2)
    s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));s.start_quantum();wait(idle,180)
    check('the complete native aromatic modeling chain reaches actual two-thread HF with its original atom identities and nuclide',
          wb.controller.records[-1]['status']=='process_succeeded' and s.external_result['scf_converged']
          and s.external_result['atom_ids']==substituted['atom_ids'] and s.external_result['isotope_numbers'][0]==13
          and core.sha256(aromatic_archive)==aromatic_hash and core.sha256(substituted_archive)==substituted_hash
          and core.sha256(unfinished)==unfinished_hash)
    s.view_tabs.setCurrentIndex(0);w.grab().save(str(out/'aromatic-substituted-3d.png'))
    s.show_coordination_tools();d.center.setCurrentIndex(d.center.findData(substituted['atom_ids'][0]))
    w.presentation.set_language('en',persist=False);pump()
    check('the aromatic role, connection reader and preset use the existing translated native interface',
          d.read_button.text()=='Read existing center connections'
          and d.profile.itemText(d.profile.findData('aromatic'))=='Aromatic: two aromatic + one single bond'
          and d.table.cellWidget(0,1).currentText()=='Aromatic bond')
    check('the full translated geometry and aromatic connection preset fit their controls',
          all(combo_text_fits(combo) for combo in [d.geometry,d.profile]))
    d.grab().save(str(out/'aromatic-sites-english.png'));w.presentation.set_language('zh_CN',persist=False);d.hide()
    result['source_archive']=dict(path=str(archive),sha256=source_hash)
except BaseException:
    result['errors'].append(traceback.format_exc())
finally:
    result['notices']=notices
    if wb.controller.busy():wb.controller.stop();wait(lambda:not wb.controller.busy())
    wait(lambda:not wb.pending)
    w.grab().save(str(out/'last-state.png'));p.history.mark_saved()
    core.atomic_json(out/'result.json',result);print(json.dumps(result,ensure_ascii=False));w.close();app.processEvents()
raise SystemExit(bool(result['errors']))
