"""Manual construction with real Qt mouse gestures and real RDKit workers."""
import argparse,copy,json,math,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import Qt,QEventLoop,QTimer,QPoint,QPointF,QItemSelectionModel
from PySide6.QtGui import QKeySequence,QAction
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QFileDialog,QLabel,QComboBox
from czy_workbench import core
from czy_workbench.standalone import create_window
from tests.workbench.test_manual_builder import independent_ring_readback
core.SETTINGS=out/'settings.json'
app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json')
w.resize(1440,960);w.show();w.raise_();w.activateWindow()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];wb.notice=notices.append
result={'checks':[],'errors':[],'typed_smiles':False};operations=[]
original_request=core.chemical_request
def chemical_request(operation,**kwargs):
    operations.append(operation);return original_request(operation,**kwargs)
core.chemical_request=chemical_request

def pump(seconds=.04):
    loop=QEventLoop();QTimer.singleShot(max(1,int(seconds*1000)),loop.quit);loop.exec()
def wait(predicate,seconds=60):
    deadline=time.monotonic()+seconds
    while time.monotonic()<deadline:
        pump()
        if predicate():return
    raise TimeoutError('manual builder: '+repr(notices))
def idle():return not wb.pending and not s.drawing_busy and not s.draw_queue and not wb.controller.busy()
def check(name,condition):
    if not condition:raise AssertionError(name)
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def js(code):
    response=[];p.web.page().runJavaScript(code,response.append);wait(lambda:bool(response),20);return response[0]
def point(x,y):return s.canvas.mapFromScene(QPointF(x*65,-y*65))
def click(x,y):
    QTest.mouseClick(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point(x,y));wait(idle)
def atom_point(index):return point(*s.canvas.positions[index])
def atom_click(index):
    QTest.mouseClick(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,atom_point(index));wait(idle)
def new():
    p.history.mark_saved();s.new_molecule();s.bond_order.setCurrentIndex(0);s.ring_connection.setCurrentIndex(0);pump(.1);s.canvas.setFocus()
def formula():return (p.chemical_graph or {}).get('properties',{}).get('formula')
def drag(a,b):
    QTest.mousePress(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,a)
    QTest.mouseMove(s.canvas.viewport(),b,70);QTest.mouseRelease(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,b);wait(idle)

try:
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    w.project_path_input.clear();new()
    check('new molecule opens an empty drawing canvas with no project or SMILES required',not p.model.atoms and s.view_tabs.currentIndex()==1 and s.drag_mode.currentIndex()==2 and not w.project_path_input.text())
    s.element.setCurrentText('He');click(0,0)
    p.model.atoms[0].serial=2;p.model.atoms[0].name='existing-He';p.model.atoms[0].qm=True
    p.chemical_graph['frozen_atom_ids']=list(p.chemical_graph['atom_ids'])
    old=copy.deepcopy(vars(p.model.atoms[0]));old_id=p.chemical_graph['atom_ids'][0]
    p.model.geometryChanged.emit();pump(.1);p.history.reset()
    QTest.keyClick(s.canvas,Qt.Key_Escape);s.element.setCurrentText('Ne');click(4,2)
    result['custom_serial_addition']=dict(atoms=[copy.deepcopy(vars(a)) for a in p.model.atoms],
        provenance=copy.deepcopy(p.chemical_graph.get('coordinate_provenance')))
    check('manual atom addition preserves custom existing labels and assigns a distinct new serial',
        len(p.model.atoms)==2 and vars(p.model.atoms[0])==old and p.chemical_graph['atom_ids'][0]==old_id
        and p.chemical_graph['frozen_atom_ids']==[old_id] and len({a.serial for a in p.model.atoms})==2
        and bool(p.chemical_graph['coordinate_provenance']['atom_serial_remapping']))
    after=p.history.capture();p.history.move(-1)
    check('manual serial remapping is one undo transaction and redo restores the exact labeled molecule',
        len(p.model.atoms)==1 and vars(p.model.atoms[0])==old)
    p.history.move(1)
    check('redo retains allocated serials and original frozen and QM state',p.history.capture()==after)
    new()
    s.element.setCurrentText('C');click(0,0);click(1.5,0);s.element.setCurrentText('O');click(3,1)
    check('three real canvas clicks build ethanol from scratch',formula()=='C2H6O' and len(p.model.atoms)==3 and len(p.chemical_graph['bonds'])==2)
    check('manual construction never calls the SMILES builder','from_smiles'not in operations)
    ids=list(p.chemical_graph['atom_ids']);layout=list(p.chemical_graph['layout2d'])
    s.drag_mode.setCurrentIndex(3);s.bond_order.setCurrentIndex(1);atom_click(0);atom_click(1)
    check('clicking two atoms changes the selected bond to a double bond',formula()=='C2H4O' and p.chemical_graph['atom_ids']==ids)
    s.canvas.setFocus();QTest.keySequence(s.canvas,QKeySequence('Ctrl+Z'));pump(.1)
    check('one canvas undo restores the previous bond and molecule',formula()=='C2H6O')
    QTest.keySequence(s.canvas,QKeySequence('Ctrl+Shift+Z'));pump(.1)
    check('canvas redo restores the double bond',formula()=='C2H4O')
    p.history.move(-1)
    s.drag_mode.setCurrentIndex(4);s.element.setCurrentText('N');atom_click(2)
    check('click replacement updates chemical valence and retains the atom ID',formula()=='C2H7N' and p.chemical_graph['atom_ids']==ids)
    p.history.move(-1);s.drag_mode.setCurrentIndex(5)
    a,b=s.canvas.positions[1],s.canvas.positions[2];click((a[0]+b[0])/2,(a[1]+b[1])/2)
    check('eraser click removes a bond without losing its atoms',len(p.model.atoms)==3 and len(p.chemical_graph['bonds'])==1 and p.chemical_graph['properties']['fragments']==2)
    p.history.move(-1);s.drag_mode.setCurrentIndex(2);s.bond_order.setCurrentIndex(0);s.element.setCurrentText('C');atom_click(1);click(1.5,-1.5)
    check('clicking an existing atom then blank space creates a branch',formula()=='C3H8O' and len(p.model.atoms)==4)
    # Queue rapid clicks instead of losing them while a worker is returning.
    new();s.element.setCurrentText('C')
    for x,y in [(0,0),(1.5,0),(3,1)]:QTest.mouseClick(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point(x,y))
    wait(idle)
    check('rapid consecutive clicks are queued in order',formula()=='C3H8' and len(p.model.atoms)==3)
    # A cancelled preview cannot enter the graph or undo history.
    before=p.history.position;first=atom_point(2);finish=point(4,0)
    QTest.mousePress(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,first);QTest.mouseMove(s.canvas.viewport(),finish,50)
    QTest.keyClick(s.canvas,Qt.Key_Escape);QTest.mouseRelease(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,finish);pump(.2)
    check('Esc cancels a pending bond stroke',p.history.position==before and len(p.model.atoms)==3)
    new();s.element.setCurrentText('C')
    for i in range(6):click(1.5*math.cos(i*math.pi/3),1.5*math.sin(i*math.pi/3))
    check('a manually drawn six-carbon chain has the expected hydrogen count',formula()=='C6H14')
    drag(atom_point(5),atom_point(0))
    check('a real drag closes the chain into a six-membered ring',formula()=='C6H12' and len(p.chemical_graph['bonds'])==6)
    new();s.drag_mode.setCurrentIndex(6);s.ring_template.setCurrentIndex(0);click(0,0)
    check('one template click places a chemically aromatic benzene ring',formula()=='C6H6' and all(float(b['order'])==1.5 for b in p.chemical_graph['bonds']))
    s.drag_mode.setCurrentIndex(2);s.element.setCurrentText('O');atom_click(0);click(-1.5,0)
    check('an atom can be attached directly to the ring without explicit H selection',formula()=='C6H6O')
    document=s.save_document(out/'hand-drawn.molcpmpass.json');saved_layout=p.chemical_graph['layout2d'];saved_ids=list(p.chemical_graph['atom_ids'])
    new();p.history.mark_saved();s.open_document(document);wait(idle)
    check('saved drawing restores exact layout, connectivity and stable IDs',saved_layout==p.chemical_graph['layout2d'] and saved_ids==p.chemical_graph['atom_ids'])
    s.generate_3d();wait(idle)
    wait(lambda:js('window.loaded===true')is True)
    check('the hand-drawn graph generates a complete 3D phenol molecule',formula()=='C6H6O' and len(p.model.atoms)==13 and p.chemical_graph['properties']['implicit_hydrogens']==0 and s.view_tabs.currentIndex()==0)
    # Save standard SDF without requiring a calculation project.
    save_dialog=QFileDialog.getSaveFileName;destination=out/'phenol.sdf'
    QFileDialog.getSaveFileName=lambda *a,**k:(str(destination),'SDF')
    try:p.save()
    finally:QFileDialog.getSaveFileName=save_dialog
    check('the manually built 3D molecule exports SDF without a project directory',destination.is_file() and not w.project_path_input.text())
    # Real 3D construction: pick a visible terminal H, then replace it by C.
    s.drag_mode.setCurrentIndex(2);s.element.setCurrentText('C');pump(.2)
    visible=js('(()=>{const c=window.modelComponent;for(let i=0;i<c.structure.atomCount;i++){const a=c.structure.getAtomProxy(i);if(a.element!=="H")continue;const p=stage.viewerControls.getPositionOnCanvas(a.positionToVector3().applyMatrix4(c.matrix));const hit=stage.pickingControls.pick(p.x,p.y);if(hit&&hit.atom&&hit.atom.index===i)return JSON.stringify([i,p.x,stage.viewer.height-p.y]);}return "";})()')
    if not visible:raise AssertionError('No visible hydrogen for physical 3D picking')
    index,x,y=json.loads(visible);identity=p.chemical_graph['atom_ids'][index];target=p.web.focusProxy()or p.web
    QTest.mouseClick(target,Qt.LeftButton,Qt.NoModifier,QPoint(round(x),round(y)));wait(idle)
    check('an actual 3D click replaces a terminal H with the selected carbon fragment',formula()=='C7H8O' and p.model.atoms[p.chemical_graph['atom_ids'].index(identity)].element=='C')
    # Empty 3D scene also supports an initial atom.
    new();s.view_tabs.setCurrentIndex(0);s.element.setCurrentText('N');pump(.3)
    target=p.web.focusProxy()or p.web
    QTest.mouseClick(target,Qt.LeftButton,Qt.NoModifier,QPoint(target.width()//2,target.height()//2));wait(idle)
    check('a blank 3D view accepts the first atom and supplies its hydrogens',formula()=='H3N' and len(p.model.atoms)==4 and p.chemical_graph['properties']['implicit_hydrogens']==0)
    p.history.mark_saved();s.new_molecule();s.drag_mode.setCurrentIndex(6);s.ring_template.setCurrentIndex(0);click(0,0)
    s.element.setCurrentText('O');s.drag_mode.setCurrentIndex(2);atom_click(0);click(-1.5,0)
    s.generate_3d();wait(idle);wait(lambda:js('window.loaded===true')is True)
    project=out/'calculation';project.mkdir();w.project_path_input.setText(str(project));s.max_steps.setValue(1000)
    s.start_model_job('model_optimize');wait(lambda:idle()and s.job is None,120)
    check('a manually built molecule reaches real force-field optimization',s.last_result['optimization']['converged'] and s.last_result['optimization']['energy_after']<=s.last_result['optimization']['energy_before'])
    w.resize(1440,960);s.tabs.setCurrentIndex(0);pump(.3);w.grab().save(str(out/'manual-3d.png'))
    s.view_tabs.setCurrentIndex(1);pump(.2);w.grab().save(str(out/'manual-2d.png'))
    w.resize(1024,768);pump(.3)
    check('drawing controls and canvas remain usable at 1024 pixels',w.width()==1024 and p.web.height()>=220 and s.element.isVisible() and s.drag_mode.isVisible())
    w.grab().save(str(out/'manual-compact.png'))
    def texts():
        values=[]
        for action in w.findChildren(QAction):values.append(action.text())
        for label in w.findChildren(QLabel):values.append(label.text())
        values.extend(wb.original_tabs.tabText(i)for i in range(wb.original_tabs.count()))
        return values
    check('Chinese interface uses Advanced Mode instead of Expert Mode',any('进阶模式'in t for t in texts()) and not any('专家'in t for t in texts()))
    w.presentation.set_language('en',persist=False);pump(.2)
    check('English mode and modeling labels translate consistently',any('Advanced Mode'in t for t in texts()) and not any('Expert'in t for t in texts()) and s.drag_mode.itemText(2)=='Draw atoms/bonds')
    w.grab().save(str(out/'manual-english.png'));w.presentation.set_language('zh_CN',persist=False)
    check('switching back restores the Chinese mode name',any('进阶模式'in t for t in texts())and s.drag_mode.itemText(2)=='绘制原子/键')
    w.resize(1440,960)
    new();s.drag_mode.setCurrentIndex(6);s.ring_template.setCurrentIndex(s.ring_template.findData('cyclohexane'));click(0,0)
    original_ids=list(p.chemical_graph['atom_ids']);original_xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    s.ring_template.setCurrentIndex(s.ring_template.findData('cyclopentane'))
    s.ring_connection.setCurrentIndex(s.ring_connection.findData('spiro'))
    before=p.history.position;atom_click(0)
    spiro_xyz=[[a.x,a.y,a.z] for a in p.model.atoms];spiro_ids=list(p.chemical_graph['atom_ids'])
    check('a real shared-atom canvas click constructs spiro[4.5]decane in one edit with only four new atoms',
          formula()=='C10H18' and len(p.model.atoms)==10 and len(p.chemical_graph['bonds'])==11
          and p.history.position==before+1 and spiro_ids[:6]==original_ids and spiro_xyz[:6]==original_xyz
          and p.chemical_graph['ring_edit']['shared_atom_ids']==original_ids[:1])
    p.history.move(-1)
    check('spiro undo restores the full original ring and its geometry',formula()=='C6H12'
          and p.chemical_graph['atom_ids']==original_ids and [[a.x,a.y,a.z] for a in p.model.atoms]==original_xyz)
    p.history.move(1)
    check('spiro redo restores the exact shared identity and real three-dimensional placement',
          p.chemical_graph['atom_ids']==spiro_ids and [[a.x,a.y,a.z] for a in p.model.atoms]==spiro_xyz)
    spiro_doc=s.save_document(out/'spiro.molcpmpass.json');spiro_hash=core.sha256(spiro_doc)
    new();s.open_document(spiro_doc);wait(idle)
    check('spiro save and reopen preserves connectivity, exact coordinates and unoptimized provenance',
          formula()=='C10H18' and p.chemical_graph['atom_ids']==spiro_ids
          and [[a.x,a.y,a.z] for a in p.model.atoms]==spiro_xyz
          and p.chemical_graph['coordinate_provenance']['optimized'] is False and core.sha256(spiro_doc)==spiro_hash)
    check('initial ring geometry is explicitly identified before any embedding or optimization',
          '尚未优化' in s.identity.toolTip())
    w.grab().save(str(out/'spiro.png'))
    new();s.drag_mode.setCurrentIndex(6);s.ring_template.setCurrentIndex(s.ring_template.findData('benzene'));click(0,0)
    source_ids=list(p.chemical_graph['atom_ids']);source_xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    s.ring_connection.setCurrentIndex(s.ring_connection.findData('spiro'));before=p.history.position;atom_click(0)
    check('an impossible aromatic spiro attachment is refused without an undo entry or a changed graph',
          formula()=='C6H6' and p.history.position==before and p.chemical_graph['atom_ids']==source_ids)
    s.ring_connection.setCurrentIndex(s.ring_connection.findData('fused'))
    s.ring_template.setCurrentIndex(s.ring_template.findData('furan'));s.ring_port.setCurrentIndex(3)
    a,b=s.canvas.positions[:2];mid=[(a[k]+b[k])/2 for k in (0,1)]
    before=p.history.position;click(*mid)
    check('a fused oxygen-to-carbon port mismatch refuses rather than silently replacing the source element',
          p.history.position==before and p.chemical_graph['atom_ids']==source_ids and formula()=='C6H6')
    p.table.selectAll();s.freeze(True)
    check('the source scaffold can be explicitly frozen before adding a fused ring',set(p.chemical_graph['frozen_atom_ids'])==set(source_ids))
    s.ring_port.setCurrentIndex(1);s.ring_reverse.setChecked(True)
    # Physical drag begins at the selected shared bond and chooses its outward side.
    center=[sum(point[k] for point in s.canvas.positions)/6 for k in (0,1)]
    outward=[mid[k]+(mid[k]-center[k]) for k in (0,1)]
    before=p.history.position;drag(point(*mid),point(*outward))
    fused_ids=list(p.chemical_graph['atom_ids']);fused_xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    check('a real bond-to-side drag constructs benzofuran through the chosen reversed C-C template port',
          formula()=='C8H6O' and len(p.model.atoms)==9 and len(p.chemical_graph['bonds'])==10
          and p.history.position==before+1 and fused_ids[:6]==source_ids and fused_xyz[:6]==source_xyz
          and p.chemical_graph['ring_edit']['template_port']==1 and p.chemical_graph['ring_edit']['reversed'] is True
          and p.chemical_graph['frozen_atom_ids']==source_ids)
    p.history.move(-1);check('fused undo restores the aromatic source graph and its frozen marks',
          formula()=='C6H6' and p.chemical_graph['frozen_atom_ids']==source_ids)
    p.history.move(1);check('fused redo restores the exact geometry and atom identities',
          p.chemical_graph['atom_ids']==fused_ids and [[a.x,a.y,a.z] for a in p.model.atoms]==fused_xyz)
    s.freeze(False)
    fused_doc=s.save_document(out/'benzofuran.molcpmpass.json');fused_hash=core.sha256(fused_doc)
    new();s.open_document(fused_doc);wait(idle)
    check('fused heterocycle reopens without duplicating the shared edge or changing source bytes',
          formula()=='C8H6O' and p.chemical_graph['atom_ids']==fused_ids
          and [[a.x,a.y,a.z] for a in p.model.atoms]==fused_xyz and len(p.chemical_graph['bonds'])==10
          and core.sha256(fused_doc)==fused_hash)
    w.grab().save(str(out/'benzofuran-2d.png'))
    s.generate_3d();wait(idle)
    check('the fused heterocycle generates real explicit-H three-dimensional geometry',formula()=='C8H6O'
          and len(p.model.atoms)==15 and p.chemical_graph['atom_ids'][:9]==fused_ids
          and p.chemical_graph['properties']['implicit_hydrogens']==0)
    generated_ids=list(p.chemical_graph['atom_ids']);s.method.setCurrentText('MMFF94');s.max_steps.setValue(2000)
    s.start_model_job('model_optimize');wait(lambda:idle()and s.job is None,120)
    check('the hand-fused benzofuran completes actual MMFF94 optimization with conserved identities and source archives',
          s.last_result['optimization']['converged'] and p.chemical_graph['atom_ids']==generated_ids
          and s.last_result['optimization']['energy_after']<=s.last_result['optimization']['energy_before']
          and core.sha256(fused_doc)==fused_hash and core.sha256(spiro_doc)==spiro_hash)
    w.grab().save(str(out/'benzofuran-3d.png'))
    w.presentation.set_language('en',persist=False);pump(.2)
    check('ring template and connection controls translate without changing chemical port data',
          s.ring_template.itemText(s.ring_template.findData('furan'))=='Furan'
          and s.ring_connection.itemText(2)=='Share a bond (fused)' and s.ring_port.currentData()==1)
    s.ring_connection.setCurrentIndex(2);pump(.1)
    check('translated ring names and shared-edge port labels have enough display width',
          all(combo.width()>=combo.fontMetrics().horizontalAdvance(combo.currentText())+24
              for combo in [s.ring_template,s.ring_connection,s.ring_port]))
    w.grab().save(str(out/'rings-english.png'));w.presentation.set_language('zh_CN',persist=False)
    new();s.drag_mode.setCurrentIndex(6)
    s.ring_template.setCurrentIndex(s.ring_template.findData('cyclopentadiene'));s.ring_port.setCurrentIndex(0);click(0,0)
    readback=independent_ring_readback(p.chemical_graph,'C1C=CC=C1')
    check('a blank canvas click creates actual nonaromatic 1,3-cyclopentadiene with two double bonds',
          formula()=='C5H6' and readback['actual']==readback['reference'] and readback['aromatic_atoms']==0
          and sorted(readback['orders'])==[1.,1.,1.,2.,2.])
    diene_ids=list(p.chemical_graph['atom_ids']);diene_xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    diene_doc=s.save_document(out/'cyclopentadiene.molcpmpass.json');diene_hash=core.sha256(diene_doc)
    new();s.open_document(diene_doc);wait(idle)
    check('the nonaromatic alternating ring reopens with exact identities, geometry and source bytes',
          formula()=='C5H6' and p.chemical_graph['atom_ids']==diene_ids
          and [[a.x,a.y,a.z] for a in p.model.atoms]==diene_xyz and core.sha256(diene_doc)==diene_hash
          and p.chemical_graph['coordinate_provenance']['ring_edit']['template']=='cyclopentadiene')
    s.generate_3d();wait(idle);s.method.setCurrentText('MMFF94');s.max_steps.setValue(2000)
    diene_h_ids=list(p.chemical_graph['atom_ids']);s.start_model_job('model_optimize');wait(lambda:idle()and s.job is None,120)
    check('canvas-built cyclopentadiene completes real explicit-H embedding and MMFF94 optimization',
          len(p.model.atoms)==11 and p.chemical_graph['atom_ids']==diene_h_ids
          and p.chemical_graph['atom_ids'][:5]==diene_ids and s.last_result['optimization']['converged']
          and s.last_result['optimization']['energy_after']<=s.last_result['optimization']['energy_before'])
    destination=out/'cyclopentadiene.sdf';QFileDialog.getSaveFileName=lambda *a,**k:(str(destination),'SDF')
    try:p.save()
    finally:QFileDialog.getSaveFileName=save_dialog
    sdf_readback=independent_ring_readback(dict(molblock=destination.read_text().split('$$$$')[0]),'C1C=CC=C1')
    check('native SDF export independently retains the C5H6 diene graph after real optimization',
          sdf_readback['actual']==sdf_readback['reference'] and sdf_readback['formula']=='C5H6'
          and core.sha256(diene_doc)==diene_hash)
    w.grab().save(str(out/'cyclopentadiene-3d.png'))
    new();s.drag_mode.setCurrentIndex(6);s.ring_template.setCurrentIndex(s.ring_template.findData('cyclohexane'));click(0,0)
    s.generate_3d();wait(idle);s.view_tabs.setCurrentIndex(1);s.drag_mode.setCurrentIndex(6)
    source=copy.deepcopy(p.chemical_graph);source_xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    protected_h=next(b['b']-1 for b in source['bonds'] if b['a']==1 and source['atoms'][b['b']-1]['element']=='H')
    p.pick(protected_h+1);s.freeze(True)
    s.ring_template.setCurrentIndex(s.ring_template.findData('cyclopentadiene'))
    s.ring_connection.setCurrentIndex(s.ring_connection.findData('fused'));s.ring_port.setCurrentIndex(0)
    check('shared-edge ports visibly distinguish the template double and single bonds',
          s.ring_port.itemText(0)=='C1=C2' and s.ring_port.itemText(1)=='C2—C3')
    a,b=s.canvas.positions[:2];mid=[(a[k]+b[k])/2 for k in (0,1)]
    before=p.history.position;notice_count=len(notices);click(*mid)
    check('a frozen H required by shared-double promotion refuses the native edit atomically',
          len(notices)==notice_count+1 and '化学价已满' in notices[-1]
          and p.history.position==before and p.chemical_graph['atom_ids']==source['atom_ids']
          and p.chemical_graph['bonds']==source['bonds'] and [[a.x,a.y,a.z] for a in p.model.atoms]==source_xyz)
    s.freeze(False);p.table.clearSelection()
    for index in range(6):
        p.table.selectionModel().select(p.table.model().index(index,0),QItemSelectionModel.Select|QItemSelectionModel.Rows)
    s.freeze(True);frozen=list(p.chemical_graph['frozen_atom_ids']);before=p.history.position
    click(*mid);fused=copy.deepcopy(p.chemical_graph)
    readback=independent_ring_readback(fused,'C1CCC2=C(C1)C=CC2')
    old_by_id=dict(zip(source['atom_ids'],source_xyz))
    check('a physical shared-edge click promotes exactly the chosen single edge and consumes four ordinary H',
          readback['actual']==readback['reference'] and formula()=='C9H12'
          and fused['ring_edit']['shared_bond_edit']==dict(atom_ids=source['atom_ids'][:2],before=1.,template=2.,after=2.)
          and len(fused['removed_atom_ids'])==4 and p.history.position==before+1
          and set(fused['frozen_atom_ids'])==set(source['atom_ids'][:6])
          and all([a.x,a.y,a.z]==old_by_id[i] for i,a in zip(fused['atom_ids'],p.model.atoms) if i in old_by_id))
    p.history.move(-1)
    check('undo restores the source single edge, explicit H and frozen scaffold',
          p.chemical_graph['atom_ids']==source['atom_ids'] and p.chemical_graph['bonds']==source['bonds']
          and p.chemical_graph['frozen_atom_ids']==frozen and [[a.x,a.y,a.z] for a in p.model.atoms]==source_xyz)
    p.history.move(1)
    check('redo restores the declared double promotion and exact retained source coordinates',
          p.chemical_graph['bonds']==fused['bonds'] and p.chemical_graph['atom_ids']==fused['atom_ids'])
    fused_doc=s.save_document(out/'fused-diene.molcpmpass.json');fused_hash=core.sha256(fused_doc)
    new();s.open_document(fused_doc);wait(idle)
    check('the shared-double archive reopens with no duplicate edge and its frozen source identities',
          p.chemical_graph['bonds']==fused['bonds']
          and p.chemical_graph['coordinate_provenance']['ring_edit']==fused['ring_edit']
          and p.chemical_graph['frozen_atom_ids']==frozen and core.sha256(fused_doc)==fused_hash)
    w.grab().save(str(out/'fused-diene-2d.png'))
    new();s.drag_mode.setCurrentIndex(6);s.ring_template.setCurrentIndex(s.ring_template.findData('benzene'));click(0,0)
    benzene_ids=list(p.chemical_graph['atom_ids']);benzene_xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    s.ring_template.setCurrentIndex(s.ring_template.findData('cyclopentadiene'))
    s.ring_connection.setCurrentIndex(s.ring_connection.findData('fused'));s.ring_port.setCurrentIndex(0)
    a,b=s.canvas.positions[:2];mid=[(a[k]+b[k])/2 for k in (0,1)];click(*mid)
    readback=independent_ring_readback(p.chemical_graph,'C1C=CC2=CC=CC=C21')
    check('fusion onto a benzene edge constructs public-reference indene while retaining its delocalized shared edge',
          formula()=='C9H8' and readback['actual']==readback['reference'] and len(p.chemical_graph['bonds'])==10
          and p.chemical_graph['atom_ids'][:6]==benzene_ids and [[a.x,a.y,a.z] for a in p.model.atoms][:6]==benzene_xyz
          and p.chemical_graph['ring_edit']['shared_bond_edit']['after']==1.5)
    indene_doc=s.save_document(out/'indene.molcpmpass.json');indene_hash=core.sha256(indene_doc)
    s.generate_3d();wait(idle);indene_ids=list(p.chemical_graph['atom_ids'])
    s.start_model_job('model_optimize');wait(lambda:idle()and s.job is None,120)
    check('the hand-fused indene completes real explicit-H embedding and MMFF94 without changing source archives',
          len(p.model.atoms)==17 and p.chemical_graph['atom_ids']==indene_ids
          and s.last_result['optimization']['converged']
          and s.last_result['optimization']['energy_after']<=s.last_result['optimization']['energy_before']
          and all(core.sha256(path)==sha for path,sha in [(diene_doc,diene_hash),(fused_doc,fused_hash),(indene_doc,indene_hash)]))
    w.grab().save(str(out/'indene-3d.png'))
    w.presentation.set_language('en',persist=False);pump(.2)
    check('the added diene preset has a usable translated name and its exact chemical port data',
          s.ring_template.currentText()=='1,3-Cyclopentadiene' and s.ring_port.itemText(0)=='C1=C2'
          and s.ring_template.currentData()=='cyclopentadiene')
    w.grab().save(str(out/'diene-english.png'));w.presentation.set_language('zh_CN',persist=False)
    result['operations']=operations;result['notices']=notices
except BaseException:
    result['errors'].append(traceback.format_exc());result['notices']=notices
    result['last_graph']=p.chemical_graph;result['operations']=operations
finally:
    if wb.controller.busy():wb.controller.stop();wait(lambda:not wb.controller.busy())
    wait(lambda:not wb.pending);w.grab().save(str(out/'last-state.png'))
    p.history.mark_saved();core.atomic_json(out/'result.json',result);print(json.dumps(result,ensure_ascii=False));w.close();app.processEvents()
raise SystemExit(bool(result['errors']))
