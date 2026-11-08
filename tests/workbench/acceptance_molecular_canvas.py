"""Physical mouse/keyboard, small-screen layout and cancellation acceptance."""
import argparse,copy,json,math,os,sys,threading,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True)
parser.add_argument('--viewport-source',nargs=2,metavar=('SMALL_ARCHIVE','LARGE_ARCHIVE'),
                    help='Reuse two retained archives for display-only load ordering, resize and camera checks')
parser.add_argument('--coordinate-frames',action='store_true',help='Exercise the actual center, principal-axis and matrix controls')
parser.add_argument('--improper-transforms',action='store_true',help='Exercise explicit mirror and inversion with source-bound stereo and history')
parser.add_argument('--atom-order',action='store_true',help='Exercise source-bound atom order and scan/NEB draft mapping')
args=parser.parse_args()
if sum(bool(v) for v in (args.viewport_source,args.coordinate_frames,args.improper_transforms,args.atom_order))>1:parser.error('Choose one native workflow')
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import QEventLoop,QTimer,QPoint,QPointF,Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QTableWidget,QStyle,QStyleOptionComboBox,QGraphicsEllipseItem
from czy_workbench import core
from czy_workbench.standalone import create_window
core.SETTINGS=out/'settings.json';app=QApplication([]);project=out/'project';project.mkdir()
w,_=create_window(app,str(project),native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];wb.notice=notices.append
result={'checks':[],'errors':[]}
def pump(t=.05):
    loop=QEventLoop();QTimer.singleShot(max(1,int(t*1000)),loop.quit);loop.exec()
def wait(predicate,seconds=60):
    deadline=time.monotonic()+seconds
    while time.monotonic()<deadline:
        pump()
        if predicate():return
    raise TimeoutError(str(notices))
def js(code):
    response=[];p.web.page().runJavaScript(code,response.append);wait(lambda:bool(response),15);return response[0]
def check(name,value):
    if not value:raise AssertionError(name)
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def build(smiles):
    p.history.mark_saved();p.smiles.setText(smiles);p.build_molecule();wait(lambda:not wb.pending);wait(lambda:js('window.loaded===true') is True)
def idle():return not wb.pending and not wb.controller.busy() and not s.drawing_busy and not s.draw_queue
def viewer_points():
    return json.loads(js('''(()=>{const rect=stage.viewer.renderer.domElement.getBoundingClientRect(),points=[];
        window.modelComponent.structure.eachAtom(a=>{const v=stage.viewerControls.getPositionOnCanvas(
            a.positionToVector3().applyMatrix4(window.modelComponent.matrix));
            points.push([rect.left+v.x*rect.width/stage.viewer.width,
                         rect.bottom-v.y*rect.height/stage.viewer.height]);});return JSON.stringify(points);})()'''))
def viewer_xyz():
    return json.loads(js('''(()=>{const rows=[];window.modelComponent.structure.eachAtom(a=>rows.push([a.x,a.y,a.z]));
        return JSON.stringify(rows);})()'''))
def rectangle3d(indices,modifiers=Qt.NoModifier,cancel=False,change_source=False):
    points=viewer_points();chosen=[points[i] for i in indices]
    lo=[math.floor(min(v[k] for v in chosen))-5 for k in (0,1)]
    hi=[math.ceil(max(v[k] for v in chosen))+5 for k in (0,1)]
    expected=[p.chemical_graph['atom_ids'][i] for i,v in enumerate(points)
              if all(lo[k]<=v[k]<=hi[k] for k in (0,1))]
    target=p.web.focusProxy() or p.web;target.setFocus()
    a,b=QPoint(*lo),QPoint(*hi)
    QTest.mousePress(target,Qt.LeftButton,modifiers,a);QTest.mouseMove(target,b,70);pump(.05)
    if cancel:QTest.keyClick(target,Qt.Key_Escape);pump(.05)
    if change_source:
        p.chemical_graph['layout2d'][0][0]+=.01;p.model.geometryChanged.emit();pump(.1)
    QTest.mouseRelease(target,Qt.LeftButton,modifiers,b);pump(.15)
    return expected
def start_viewer_drag(index,offset=QPoint(34,-22)):
    target=p.web.focusProxy() or p.web;target.setFocus();point=QPoint(*map(round,viewer_points()[index]))
    QTest.mouseMove(target,point);QTest.mousePress(target,Qt.LeftButton,Qt.NoModifier,point);pump(.08)
    QTest.mouseMove(target,point+offset,100);pump(.12)
    return target,point+offset
def drawn_centers():
    return {int(item.data(0))-1:[item.rect().center().x()+item.pos().x(),item.rect().center().y()+item.pos().y()]
            for item in s.canvas.scene().items() if isinstance(item,QGraphicsEllipseItem) and item.data(0) is not None}
def wedge_styles():
    return {tuple(item.data(1)):item.data(2) for item in s.canvas.scene().items()
            if item.data(2) in ('wedge','dash')}
def dative_line():
    item=next(item for item in s.canvas.scene().items() if item.data(2)=='dative'
              and item.data(1)==[2,1] and hasattr(item,'line'))
    line=item.line();return [[line.x1(),line.y1()],[line.x2(),line.y2()]]
def site_centers():
    return {tuple(item.data(3)):[item.rect().center().x()+item.pos().x(),item.rect().center().y()+item.pos().y()]
            for item in s.canvas.scene().items() if isinstance(item,QGraphicsEllipseItem) and item.data(3) is not None}
def start_layout_drag(index,offset=QPoint(44,-26)):
    canvas=s.canvas;point=canvas.mapFromScene(QPointF(canvas.positions[index][0]*65,-canvas.positions[index][1]*65))
    end=point+offset;start=canvas.coordinates(point);finish=canvas.coordinates(end)
    canvas.setFocus();QTest.mousePress(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point)
    QTest.mouseMove(canvas.viewport(),end,80);pump(.06)
    return canvas.viewport(),end,[b-a for a,b in zip(start,finish)]
def rectangle(indices,modifiers=Qt.NoModifier,cancel=False,change_source=False):
    positions=[s.canvas.positions[i] for i in indices]
    lo=[min(v[k] for v in positions)-.55 for k in (0,1)];hi=[max(v[k] for v in positions)+.55 for k in (0,1)]
    a=s.canvas.mapFromScene(QPointF(lo[0]*65,-hi[1]*65));b=s.canvas.mapFromScene(QPointF(hi[0]*65,-lo[1]*65))
    target=s.canvas.viewport();s.canvas.setFocus()
    QTest.mousePress(target,Qt.LeftButton,modifiers,a);QTest.mouseMove(target,b,70);pump(.05)
    if cancel:QTest.keyClick(s.canvas,Qt.Key_Escape)
    if change_source:
        p.chemical_graph['layout2d'][0][0]+=.01;p.model.geometryChanged.emit()
    QTest.mouseRelease(target,Qt.LeftButton,modifiers,b);wait(idle)
def run_viewport_workflow():
    """Exercise actual NGL loads in the adverse order without recomputing molecules."""
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    archives=[Path(name).resolve() for name in args.viewport_source]
    payloads=[json.loads(path.read_text(encoding='utf-8')) for path in archives]
    digests=[core.sha256(path) for path in archives]
    check('the retained display controls contain three and500 real atoms',
          [len(data['molecule']['atom_ids']) for data in payloads]==[3,500])
    original=core.chemical_request;entered=threading.Event();release=threading.Event()
    operations=[];hold=[False]
    def guarded(operation,**kwargs):
        operations.append(operation)
        if operation!='model_info':raise AssertionError('Unexpected computation: '+operation)
        if hold[0]:
            entered.set()
            if not release.wait(15):raise TimeoutError('Display-only archive read gate')
        return original(operation,**kwargs)
    def ready():
        return js('window.loaded===true&&window.documentToken==='+str(p._document_token)
                  +'&&window.modelToken==='+str(p._view_token)) is True
    def orientation():
        return json.loads(js('JSON.stringify(stage.viewerControls.getOrientation().elements)'))
    def same_view(expected):
        return max(abs(a-b) for a,b in zip(expected,orientation()))<1e-10
    def observation(name):
        metric=json.loads(js('''(()=>{const c=window.modelComponent,v=stage.viewer,
            rect=v.renderer.domElement.getBoundingClientRect(),points=[];
            c.structure.eachAtom(a=>{const q=stage.viewerControls.getPositionOnCanvas(
                a.positionToVector3().applyMatrix4(c.matrix));points.push([q.x,q.y]);});
            return JSON.stringify({atom_count:window.renderedAtoms,atom_ids:window.atomIds,
                document_token:window.documentToken,model_token:window.modelToken,
                stage:[v.width,v.height],rect:[rect.width,rect.height],
                buffer:[v.renderer.domElement.width,v.renderer.domElement.height],dpr:devicePixelRatio,
                bounds:[Math.min(...points.map(a=>a[0])),Math.max(...points.map(a=>a[0])),
                        Math.min(...points.map(a=>a[1])),Math.max(...points.map(a=>a[1]))],
                outside:points.filter(a=>a[0]<0||a[0]>rect.width||a[1]<0||a[1]>rect.height).length,
                orientation:stage.viewerControls.getOrientation().elements});})()'''))
        metric.update(name=name,window=[w.width(),w.height()],web=[p.web.width(),p.web.height()])
        result.setdefault('viewport_observations',[]).append(metric)
        w.grab().save(str(out/(name+'.png')));core.atomic_json(out/'progress.json',result)
        return metric
    core.chemical_request=guarded
    try:
        s.view_tabs.setCurrentIndex(0);s.tabs.setCurrentIndex(1)
        p.history.mark_saved();check('the small retained archive uses the normal file route',wb.desktop.open_paths([archives[0]]))
        wait(lambda:not wb.pending);wait(ready);pump(.2)
        # An old scheduled refresh may run after the open request advances the
        # view token, but before its new molecular data arrive.
        hold[0]=True;p.history.mark_saved()
        check('the large retained archive uses the same normal file route',wb.desktop.open_paths([archives[1]]))
        wait(entered.is_set);p.render();wait(ready)
        check('the pending archive still displays the previous three-atom document',js('window.renderedAtoms')==3)
        js('''(()=>{const original=stage.loadFile.bind(stage);window.viewportLoadGate={hold:true,held:false,calls:0};
            stage.loadFile=async function(...args){const gate=window.viewportLoadGate;gate.calls++;
                const c=await original(...args);if(gate.hold){gate.hold=false;gate.held=true;
                    await new Promise(resolve=>gate.release=resolve);}return c;};return true;})()''')
        release.set();wait(lambda:not wb.pending)
        wait(lambda:js('window.viewportLoadGate.held===true') is True)
        # The existing120ms geometry timer issues the preserving second render.
        # Let it finish before releasing the superseded initial fit/load.
        wait(lambda:js('window.loaded===true&&window.renderedAtoms===500&&window.viewportLoadGate.calls>=2') is True)
        js('window.viewportLoadGate.release();true');pump(.25)
        wait(ready)
        check('the actual superseded parse and scheduled refresh both executed',js('window.viewportLoadGate.calls>=2') is True)
        initial=observation('viewport-large-after-load-order')
        check('the surviving500-atom scene fits after an initial load is superseded',initial['outside']==0)
        source=copy.deepcopy(p.history.capture());position=p.history.position
        check('display loading preserves all archive coordinates and generation provenance',
              [[a.x,a.y,a.z] for a in p.model.atoms]==payloads[1]['molecule']['coordinates']
              and p.chemical_graph['coordinate_provenance']==payloads[1]['molecule']['coordinate_provenance'])
        check('the complete rendered atom identity and coordinates match the document',
              initial['atom_ids']==p.chemical_graph['atom_ids'] and len(viewer_xyz())==500
              and max(abs(a-b) for xyz,atom in zip(viewer_xyz(),p.model.atoms)
                      for a,b in zip(xyz,(atom.x,atom.y,atom.z)))<.001)
        fitted=orientation();w.resize(1024,768);pump(.3);compact=observation('viewport-large-compact')
        check('a1024x768 resize keeps every fitted atom inside the correctly sized canvas',
              compact['outside']==0 and compact['stage']==compact['rect']==compact['web']
              and compact['buffer']==[round(v*compact['dpr']) for v in compact['stage']])
        check('ordinary resizing preserves the fitted camera',same_view(fitted))
        w.raise_();w.activateWindow();s.drag_mode.setCurrentIndex(0)
        target=p.web.focusProxy() or p.web;target.setFocus();pump(.1)
        start=QPoint(25,90);end=start+QPoint(35,25)
        QTest.mousePress(target,Qt.LeftButton,Qt.NoModifier,start)
        QTest.mouseMove(target,end,100);QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.2)
        check('a physical canvas gesture changes the camera',not same_view(fitted))
        rotated=orientation()
        QTest.mousePress(target,Qt.RightButton,Qt.NoModifier,start)
        QTest.mouseMove(target,end,100);QTest.mouseRelease(target,Qt.RightButton,Qt.NoModifier,end);pump(.2)
        check('a physical pan moves the camera center',orientation()[12:15]!=rotated[12:15])
        user_view=orientation();p.pick(1);p.render();wait(ready);pump(.2)
        check('selection and representation refresh preserve the user camera',same_view(user_view))
        w.resize(1440,960);pump(.2);s.view_tabs.setCurrentIndex(1);pump(.1)
        s.view_tabs.setCurrentIndex(0);pump(.2)
        check('window resizing and drawing-tab round trip preserve the user camera',same_view(user_view))
        target=p.web.focusProxy() or p.web;target.setFocus()
        fit_actions=[];wb.desktop.commands['fit'][0].triggered.connect(lambda:fit_actions.append(True))
        QTest.keySequence(target,QKeySequence('Ctrl+0'));pump(.3)
        centered=observation('viewport-large-keyboard-centered')
        check('the actual model-centering shortcut restores a complete fitted scene',
              fit_actions and centered['outside']==0 and not same_view(user_view)
              and max(abs(a-b) for a,b in zip(orientation()[12:15],fitted[12:15]))<1e-10)
        check('all view operations preserve complete document data and undo history',p.history.capture()==source and p.history.position==position)
        check('display acceptance invokes only model_info and submits no scientific worker',operations and set(operations)=={'model_info'} and not wb.controller.records)
        check('both original archives remain byte-identical',all(core.sha256(path)==digest for path,digest in zip(archives,digests)))
        result['viewport_archives']=[dict(path=str(path),sha256=digest) for path,digest in zip(archives,digests)]
    finally:
        release.set();core.chemical_request=original
        js('window.viewportLoadGate&&window.viewportLoadGate.release&&window.viewportLoadGate.release();true')
        result['viewport_chemical_operations']=operations
        result['viewport_worker_records']=len(wb.controller.records)
        result['viewport_archives_unchanged']=all(core.sha256(path)==digest for path,digest in zip(archives,digests))

def run_standard_workflow():
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    build('O');s.drag_mode.setCurrentIndex(1);p.fit_view();pump(.3)
    w.raise_();w.activateWindow();target=p.web.focusProxy() or p.web;target.setFocus();pump(.2)
    value=js('(()=>{const a=window.modelComponent.structure.getAtomProxy(0);const v=stage.viewerControls.getPositionOnCanvas(a.positionToVector3().applyMatrix4(window.modelComponent.matrix));const rect=stage.viewer.renderer.domElement.getBoundingClientRect();return JSON.stringify([v.x+rect.left,rect.top+rect.height-v.y]);})()')
    x,y=json.loads(value);point=QPoint(round(x),round(y));before=p.model.atoms[0].x,p.model.atoms[0].y,p.model.atoms[0].z;history=p.history.position
    QTest.mouseMove(target,point);QTest.mousePress(target,Qt.LeftButton,Qt.NoModifier,point);pump(.1)
    # Keep this positive gesture away from the H sites. The historical shorter
    # gesture is now correctly refused when it produces a <0.15 A overlap.
    displacement=QPoint(64,0)
    QTest.mouseMove(target,point+displacement,100);pump(.15)
    check('a physical mouse drag previews an atom without changing document coordinates',js('window.dragEdit!==null') is True and before==(p.model.atoms[0].x,p.model.atoms[0].y,p.model.atoms[0].z))
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,point+displacement);wait(lambda:p.history.position>history)
    check('physical mouse release commits one coordinate edit',p.history.position==history+1 and before!=(p.model.atoms[0].x,p.model.atoms[0].y,p.model.atoms[0].z))
    QTest.keySequence(target,QKeySequence('Ctrl+Z'));pump(.2)
    check('canvas Ctrl+Z restores document coordinates',before==(p.model.atoms[0].x,p.model.atoms[0].y,p.model.atoms[0].z))
    # A representative molecule makes 2D/3D layout inspection more useful.
    build('CC(=O)Oc1ccccc1C(=O)O');s.drag_mode.setCurrentIndex(0);s.tabs.setCurrentIndex(0)
    w.resize(1440,960);pump(.3);w.grab().save(str(out/'canvas-desktop.png'))
    w.resize(1024,768);pump(.3)
    check('1024 screen shows the SMILES entry and primary modeling toolbars',w.width()==1024 and p.web.height()>=220 and p.smiles.isVisible() and s.tabs.height()>=195)
    check('small screen keeps atom-table tools below the table rather than overlapping',p.table.geometry().bottom()<p.qm_toolbar.geometry().top())
    check('canvas tabs and drag-mode selector have separate horizontal space',s.view_tabs.tabBar().geometry().right()<s.drag_mode.geometry().left())
    w.grab().save(str(out/'canvas-compact.png'))
    s.view_tabs.setCurrentIndex(1);pump(.2);w.grab().save(str(out/'canvas-2d.png'))
    w.presentation.set_language('en',persist=False);pump(.2)
    check('all main workflow tabs and the drag selector translate to English',s.tabs.tabText(0)=='Model' and s.tabs.tabText(2)=='Quantum calculation' and s.drag_mode.itemText(0)=='Select')
    w.grab().save(str(out/'canvas-english.png'));w.presentation.set_language('zh_CN',persist=False)
    p.pick(1);p.mark(True);s.freeze(True);s.total_charge.setText('0');s.multiplicity.setText('1')
    ids=list(p.chemical_graph['atom_ids']);coords=[[a.x,a.y,a.z] for a in p.model.atoms]
    def edit_original_table():
        dialog=app.activeModalWidget();table=next(t for t in dialog.findChildren(QTableWidget) if t.columnCount()==5)
        table.item(0,2).setText(str(coords[0][0]+.02));dialog.accept()
    QTimer.singleShot(100,edit_original_table);p.edit_graph();wait(lambda:not wb.pending)
    result['original_editor_observation']={'ids':p.chemical_graph['atom_ids'],'expected_ids':ids,'qm':p.model.atoms[0].qm,'frozen':p.chemical_graph.get('frozen_atom_ids'),'x':p.model.atoms[0].x,'expected_x':coords[0][0]+.02,'notices':list(notices)}
    check('the original atom/bond dialog also keeps stable identities and frozen/QM state',p.chemical_graph['atom_ids']==ids and p.model.atoms[0].qm and p.chemical_graph['frozen_atom_ids']==[ids[0]] and abs(p.model.atoms[0].x-coords[0][0]-.02)<1e-12)
    p.history.move(-1)
    check('undo restores the original table edit together with graph and constraints',coords==[[a.x,a.y,a.z] for a in p.model.atoms] and p.chemical_graph['frozen_atom_ids']==[ids[0]])
    document=s.save_document(out/'aspirin.molcpmpass.json')
    check('saving a portable molecule preserves explicit IDs, coordinates, QM and frozen state',document.is_file() and not p.history.dirty)
    digest=core.sha256(document);build('O')
    check('changing the molecular graph requires explicit electronic state again',not s.total_charge.text() and not s.multiplicity.text())
    p.history.mark_saved();check('portable molecular document opens through common file routing',wb.desktop.open_paths([document]))
    wait(lambda:not wb.pending)
    check('reopening a molecule restores the same atoms, coordinates, constraints and quantum settings',p.chemical_graph['atom_ids']==ids and coords==[[a.x,a.y,a.z] for a in p.model.atoms] and p.model.atoms[0].qm and p.chemical_graph['frozen_atom_ids']==[ids[0]] and s.total_charge.text()=='0' and s.multiplicity.text()=='1')
    malformed=out/'invalid.molcpmpass.json';data=json.loads(document.read_text());data['molecule']['frozen_ids']=['unknown'];malformed.write_text(json.dumps(data))
    signature=p.history.geometry_signature()
    check('invalid frozen identities cannot replace the active document or alter the saved original',not wb.desktop.open_paths([malformed]) and p.history.geometry_signature()==signature and core.sha256(document)==digest)
    s.start_model_job('model_optimize');target=p.model.atoms[1].x+.01;p.model.setData(p.model.index(1,7),target);s.apply_coordinate_edits()
    wait(lambda:not wb.pending and not wb.controller.busy() and not s.job and s.coordinate_draft is None)
    check('late optimization energies are explicitly labelled as source-state results',p.model.atoms[1].x==target and '旧' in s.optimization_status.text())
    # Guard rapid double-submission, then cancel a real worker with no apply.
    build('CCCCCCCCCCCCCCCCCCCC');signature=p.history.geometry_signature();s.conformer_count.setValue(100)
    s.start_model_job('model_conformers');identity=s.job['id'];count=len(wb.controller.records)
    s.start_model_job('model_optimize')
    check('a second submission cannot replace the tracked active job',s.job['id']==identity and len(wb.controller.records)==count and any('已有本地任务' in n for n in notices))
    QTimer.singleShot(100,s.stop_job);wait(lambda:not wb.controller.busy() and not s.job)
    check('cancelling a real worker preserves the molecule and records cancellation',wb.controller.records[-1]['status']=='cancelled' and p.history.geometry_signature()==signature)
    build('[13CH3][C@H](F)Cl');w.resize(1440,960);s.view_tabs.setCurrentIndex(1);s.drag_mode.setCurrentIndex(0);pump(.15)
    source=copy.deepcopy(p.chemical_graph);xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    visible=sorted(s.canvas.visible_indices);visible_ids=[source['atom_ids'][i] for i in visible]
    before=p.history.position;signature=p.history.geometry_signature();rectangle(visible)
    check('a physical rectangle selects all visible atom centers without changing coordinates or document history',
          set(s.selected_ids())==set(visible_ids) and p.history.position==before and p.history.geometry_signature()==signature)
    s.select_atom_ids(visible_ids[:1]);rectangle(visible[-1:],Qt.ControlModifier)
    check('Ctrl-rectangle adds atoms through the same stable-ID table selection',
          set(s.selected_ids())=={visible_ids[0],visible_ids[-1]} and p.history.position==before)
    selected=list(s.selected_ids());rectangle(visible,cancel=True)
    check('Esc cancels a physical rectangle without changing the existing selection',s.selected_ids()==selected and p.history.position==before)
    count=len(notices);rectangle(visible,change_source=True)
    check('a document change during a rectangle discards stale selection while preserving the actual edit',
          len(notices)==count+1 and '框选期间' in notices[-1] and p.history.position==before+1
          and p.history.geometry_signature()==signature)
    p.history.move(-1);rectangle(sorted(s.canvas.visible_indices));s.show_geometry_tools(tab=1);g=s.geometry_dialog
    check('the native transform dialog reports the explicit selection with terminal-H expansion',
          g.tabs.currentIndex()==1 and g.transform_button.isEnabled() and '8 个原子' in g.transform_selection.text())
    g.hide();s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('HF');s.basis.setText('sto-3g')
    s.total_charge.setText('0');s.multiplicity.setText('1');s.threads.setValue(2);s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
    original_archive=s.save_document(out/'rigid-source.molcpmpass.json');original_hash=core.sha256(original_archive)
    s.start_quantum();wait(idle,180);first_energy=s.external_result['energy_hartree'];first_quantum=copy.deepcopy(s.external_result)
    check('the selected chiral labeled molecule completes a real baseline HF calculation before any transform',
          s.external_result['scf_converged'] and s.external_result['atom_ids']==source['atom_ids'])
    s.show_geometry_tools(tab=1);selected=list(s.selected_ids());before=p.history.position
    for field,value in zip(g.translation,[1.2,-.7,2.1]):field.setValue(value)
    g.angle.setValue(90);QTest.mouseClick(g.transform_button,Qt.LeftButton);wait(idle)
    after_xyz=[[a.x,a.y,a.z] for a in p.model.atoms];center=[sum(v[k] for v in xyz)/len(xyz) for k in range(3)]
    expected=[[center[0]-(v[1]-center[1])+1.2,center[1]+(v[0]-center[0])-.7,v[2]+2.1] for v in xyz]
    transformed=copy.deepcopy(p.chemical_graph)
    check('the native selected-body operation changes actual coordinates by the independently defined proper rotation and translation',
          p.history.position==before+1 and max(abs(a-b) for u,v in zip(after_xyz,expected) for a,b in zip(u,v))<1e-8
          and transformed['atom_ids']==source['atom_ids'] and transformed['bonds']==source['bonds']
          and transformed['isotope_numbers']==source['isotope_numbers'] and transformed['stereocenters']==source['stereocenters']
          and transformed['layout2d']==source['layout2d'])
    p.history.move(-1)
    check('one undo restores every source coordinate and the original isotope/graph',xyz==[[a.x,a.y,a.z] for a in p.model.atoms] and p.chemical_graph['bonds']==source['bonds'])
    p.history.move(1);s.select_atom_ids(selected)
    check('redo restores the exact whole selection transform and provenance',
          after_xyz==[[a.x,a.y,a.z] for a in p.model.atoms] and p.chemical_graph['coordinate_provenance']==transformed['coordinate_provenance'])
    for field in g.translation:field.setValue(0)
    g.angle.setValue(0);before=p.history.position;count=len(notices);QTest.mouseClick(g.transform_button,Qt.LeftButton);wait(idle)
    check('an identity transform is a true no-op with no undo entry',p.history.position==before and len(notices)==count+1 and '未产生编辑' in notices[-1])
    g.scope.setCurrentIndex(g.scope.findData('all'));p.pick(1);s.freeze(True)
    g.translation[0].setValue(1.);before=p.history.position;count=len(notices);QTest.mouseClick(g.transform_button,Qt.LeftButton);wait(idle)
    check('the native proper-transform entry refuses movement of a frozen selected atom atomically',
          p.history.position==before and len(notices)==count+1 and '冻结' in notices[-1] and after_xyz==[[a.x,a.y,a.z] for a in p.model.atoms])
    s.freeze(False);g.translation[0].setValue(0);g.hide()
    s.start_quantum();wait(idle,180);second_energy=s.external_result['energy_hartree']
    check('real HF after the proper coordinate transform retains energy to the declared 1e-7 hartree gate and original identities',
          s.external_result['scf_converged'] and s.external_result['atom_ids']==source['atom_ids']
          and abs(first_energy-second_energy)<=1e-7 and s.external_result['isotope_numbers'][0]==13
          and core.sha256(original_archive)==original_hash)
    result['rigid_hf_invariance']=dict(before_hartree=first_energy,after_hartree=second_energy,
        difference_hartree=abs(first_energy-second_energy),before_result=first_quantum['source'],after_result=s.external_result['source'])
    s.show_geometry_tools(tab=1);signature=p.history.geometry_signature();before=p.history.position
    display_before=s.display_stamp();strict_before=s.stamp();energy=s.external_result['energy_hartree']
    g.layout_translation[0].setValue(1.1);g.layout_translation[1].setValue(-.5);g.layout_angle.setValue(30);g.layout_scale.setValue(1.2)
    QTest.mouseClick(g.layout_button,Qt.LeftButton);pump(.1)
    check('group drawing scale/rotation changes only 2D layout with one history entry and keeps actual quantum results current',
          p.history.position==before+1 and p.history.geometry_signature()==signature and s.display_stamp()==display_before
          and s.stamp()!=strict_before and p.chemical_graph['layout2d']!=source['layout2d']
          and s.external_result['energy_hartree']==energy and '当前分子已修改' not in s.quantum_summary.toPlainText()
          and p.chemical_graph['stereocenters']==source['stereocenters'])
    check('result-adoption guards still use the strict whole-document stamp after a drawing-only edit',s.external_result['_stamp']!=s.stamp())
    final_layout=copy.deepcopy(p.chemical_graph['layout2d']);g.hide();archive=s.save_document(out/'rigid-and-layout.molcpmpass.json');digest=core.sha256(archive)
    build('O');p.history.mark_saved();s.open_document(archive);wait(idle)
    check('the shared work archive reopens the exact transformed XYZ, drawing positions, nuclide and proper-transform provenance',
          p.chemical_graph['atom_ids']==source['atom_ids'] and after_xyz==[[a.x,a.y,a.z] for a in p.model.atoms]
          and p.chemical_graph['layout2d']==final_layout and p.chemical_graph['coordinate_provenance']==transformed['coordinate_provenance']
          and core.sha256(archive)==digest and core.sha256(original_archive)==original_hash)
    s.show_geometry_tools(tab=1);w.presentation.set_language('en',persist=False);pump(.1)
    check('the new scope and transform controls translate without changing their scientific values',
          g.transform_button.text()=='Apply 3D transform' and g.layout_button.text()=='Apply drawing layout'
          and g.scope.itemText(g.scope.findData('all'))=='Entire molecule'
          and g.transform_selection.text().startswith('Selected '))
    option=QStyleOptionComboBox();g.origin_mode.initStyleOption(option)
    edit_rect=g.origin_mode.style().subControlRect(QStyle.CC_ComboBox,option,QStyle.SC_ComboBoxEditField,g.origin_mode)
    check('the complete rotation-origin convention is readable in the actual styled control',
          edit_rect.width()>=g.origin_mode.fontMetrics().horizontalAdvance(g.origin_mode.currentText()))
    g.grab().save(str(out/'selection-transform-english.png'));w.presentation.set_language('zh_CN',persist=False);g.hide()
    s.view_tabs.setCurrentIndex(1);w.grab().save(str(out/'transformed-layout-2d.png'))
    build('O');s.select_atom_ids(p.chemical_graph['atom_ids'][:2]);s.show_geometry_tools();g=s.geometry_dialog
    QTest.mouseClick(g.add_button,Qt.LeftButton);pump(.05);g.target.setValue(g.target.value()+.2)
    before=p.history.position;signature=p.history.geometry_signature();count=len(notices)
    QTest.mouseClick(g.apply_button,Qt.LeftButton);wait(idle)
    check('the original direct branch UI now refuses violation of its existing B constraint without altering current work',
          p.history.position==before and p.history.geometry_signature()==signature and len(notices)==count+1 and '已有内坐标约束' in notices[-1])
    g.hide()
    # Original 3D dragging now uses the shared geometry owner, including the
    # existing B constraint. Preview buffers restore before the worker replies.
    s.view_tabs.setCurrentIndex(0);s.drag_mode.setCurrentIndex(1);p.fit_view();wait(lambda:js('window.loaded') is True);pump(.2)
    signature=p.history.geometry_signature();source_graph=copy.deepcopy(p.chemical_graph)
    rendered=viewer_xyz();before=p.history.position;count=len(notices)
    target,end=start_viewer_drag(0)
    check('a constrained physical atom drag remains a preview until release',
          js('window.dragEdit!==null') is True and p.history.geometry_signature()==signature)
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);wait(lambda:len(notices)>count or p.history.position>before);wait(idle)
    check('the original constrained 3D drag refuses atomically and restores every renderer coordinate',
          p.history.position==before and p.history.geometry_signature()==signature
          and p.chemical_graph==source_graph and len(notices)==count+1 and '已有内坐标约束' in notices[-1]
          and viewer_xyz()==rendered and js('window.dragEdit===null') is True)
    result['raw_drag_constraint_replay']={'source':s.current_request('model_geometry'),
        'history_unchanged':p.history.position==before,'notice':notices[-1],
        'retained_baseline':'rigid-selection-drag-baseline/result.json',
        'scope':'Fresh native physical gesture on the same explicit water B-constraint case; not a literal replay of an old source stamp.'}
    build('[13CH3][C@H](F)Cl');s.drag_mode.setCurrentIndex(9);p.fit_view();pump(.2)
    source=copy.deepcopy(p.chemical_graph);xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    signature=p.history.geometry_signature();before=p.history.position
    camera=js('JSON.stringify(Array.from(stage.viewerControls.getOrientation().elements))')
    expected=rectangle3d(list(range(len(xyz))))
    check('a physical 3D rectangle selects all projected real atoms with stable identities and no document edit',
          s.selected_ids()==expected and len(expected)==len(xyz) and p.history.position==before
          and p.history.geometry_signature()==signature)
    s.select_atom_ids(source['atom_ids'][:1]);expected=rectangle3d([3],Qt.ControlModifier)
    check('Ctrl-add in 3D preserves the camera and adds projected atoms through the existing table selection',
          set(s.selected_ids())==set(source['atom_ids'][:1]+expected)
          and js('JSON.stringify(Array.from(stage.viewerControls.getOrientation().elements))')==camera)
    selected=list(s.selected_ids());rectangle3d(list(range(len(xyz))),cancel=True)
    check('Esc cancels the physical 3D rectangle without changing selection or history',
          s.selected_ids()==selected and p.history.position==before and js('window.rectangleEdit===null') is True)
    rectangle3d(list(range(len(xyz))),change_source=True)
    check('a source change cancels the active 3D rectangle and cannot adopt the old projection',
          s.selected_ids()==selected and p.history.position==before+1 and p.history.geometry_signature()==signature)
    p.history.move(-1);wait(lambda:js('window.loaded') is True);pump(.2)
    rectangle3d(list(range(len(xyz))));s.drag_mode.setCurrentIndex(10);pump(.1)
    rendered=viewer_xyz();before=p.history.position;target,end=start_viewer_drag(0)
    preview=viewer_xyz();delta=[b-a for a,b in zip(rendered[0],preview[0])]
    check('a real 3D group drag previews every selected atom with one translation while source coordinates remain exact',
          js('window.dragEdit&&window.dragEdit.kind')=='group' and max(map(abs,delta))>1e-3
          and max(abs((b-a)-d) for u,v in zip(rendered,preview) for a,b,d in zip(u,v,delta))<1e-6
          and xyz==[[a.x,a.y,a.z] for a in p.model.atoms] and p.history.position==before)
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);wait(lambda:p.history.position>before);wait(idle)
    moved=[[a.x,a.y,a.z] for a in p.model.atoms]
    check('release applies the preview displacement to full-precision source coordinates in one undo transaction',
          p.history.position==before+1 and max(abs((b-a)-d) for u,v in zip(xyz,moved) for a,b,d in zip(u,v,delta))<1e-8
          and all(p.chemical_graph[k]==source[k] for k in ('atom_ids','bonds','isotope_numbers','stereocenters','layout2d')))
    p.history.move(-1);wait(lambda:js('window.loaded') is True);pump(.15)
    check('undo restores the complete native group drag exactly',xyz==[[a.x,a.y,a.z] for a in p.model.atoms])
    p.history.move(1);wait(lambda:js('window.loaded') is True);pump(.15)
    check('redo restores all full-precision translated atoms exactly',moved==[[a.x,a.y,a.z] for a in p.model.atoms])
    s.select_atom_ids(source['atom_ids']);pump(.1);rendered=viewer_xyz();before=p.history.position
    target,end=start_viewer_drag(0);QTest.keyClick(target,Qt.Key_Escape);pump(.08)
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.15)
    check('Esc restores every group-preview buffer without submitting coordinates or history',
          viewer_xyz()==rendered and p.history.position==before and moved==[[a.x,a.y,a.z] for a in p.model.atoms])
    target,end=start_viewer_drag(0);s.select_atom_ids(source['atom_ids'][:1]);pump(.1)
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.15)
    check('changing the group during a live drag cancels the old preview without committing it',
          viewer_xyz()==rendered and p.history.position==before and moved==[[a.x,a.y,a.z] for a in p.model.atoms])
    s.select_atom_ids(source['atom_ids']);s.freeze(True);wait(lambda:js('window.loaded') is True);pump(.15)
    rendered=viewer_xyz();before=p.history.position;target,end=start_viewer_drag(0)
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.15)
    check('a frozen group cannot begin a native coordinate preview or submit a move',
          viewer_xyz()==rendered and p.history.position==before and js('window.dragEdit===null') is True)
    s.freeze(False);s.select_atom_ids(source['atom_ids']);wait(lambda:js('window.loaded') is True);pump(.15)
    archive=s.save_document(out/'group-drag.molcpmpass.json');digest=core.sha256(archive)
    build('O');p.history.mark_saved();s.open_document(archive);wait(idle)
    check('portable archive reopen retains native group-drag coordinates, identity and provenance without modifying its source',
          moved==[[a.x,a.y,a.z] for a in p.model.atoms] and p.chemical_graph['atom_ids']==source['atom_ids']
          and p.chemical_graph['coordinate_provenance']['kind']=='rigid_transform' and core.sha256(archive)==digest)
    s.update_mode_hint();w.presentation.set_language('en',persist=False);pump(.1)
    check('native rectangle and group-drag modes and their complete guidance translate',
          s.drag_mode.itemText(9)=='Rectangle select' and s.drag_mode.itemText(10)=='Move selection'
          and s.model_note.text().startswith('Move selection:'))
    option=QStyleOptionComboBox();s.drag_mode.initStyleOption(option)
    edit_rect=s.drag_mode.style().subControlRect(QStyle.CC_ComboBox,option,QStyle.SC_ComboBoxEditField,s.drag_mode)
    check('the complete active group-drag mode name fits the actual styled selector',
          edit_rect.width()>=s.drag_mode.fontMetrics().horizontalAdvance(s.drag_mode.currentText()))
    w.grab().save(str(out/'group-drag-english.png'));w.presentation.set_language('zh_CN',persist=False)
    # Terminal isotope H is a real member of a selected carbon body; an
    # unselected disconnected atom must remain exact through the same gesture.
    build('[2H][13CH3].[Ne]');s.drag_mode.setCurrentIndex(10);p.fit_view();pump(.2)
    ids=p.chemical_graph['atom_ids'];carbon=next(i for i,a in enumerate(p.model.atoms) if a.element=='C')
    spectator=next(i for i,a in enumerate(p.model.atoms) if a.element=='Ne')
    s.select_atom_ids([ids[carbon]]);pump(.1);source=copy.deepcopy(p.chemical_graph)
    xyz=[[a.x,a.y,a.z] for a in p.model.atoms];before=p.history.position;rendered=viewer_xyz()
    target,end=start_viewer_drag(carbon,QPoint(64,0));preview=viewer_xyz()
    effective=json.loads(js('JSON.stringify(window.dragEdit.selected_atom_ids)'))
    check('native selection dragging includes real terminal isotope H and excludes the disconnected spectator',
          ids[0] in effective and len(effective)==5 and ids[spectator] not in effective
          and preview[spectator]==rendered[spectator] and xyz==[[a.x,a.y,a.z] for a in p.model.atoms])
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);wait(lambda:p.history.position>before);wait(idle)
    check('native partial-component dragging keeps the spectator coordinates, nuclides and stable graph exact',
          xyz[spectator]==[p.model.atoms[spectator].x,p.model.atoms[spectator].y,p.model.atoms[spectator].z]
          and p.history.position==before+1 and p.chemical_graph['isotope_numbers']==source['isotope_numbers']
          and p.chemical_graph['bonds']==source['bonds'] and s.selected_ids()==[ids[carbon]])
    # A genuinely depth-occluded pair is selected by projection, independent
    # of the frontmost picking hit. This is a declared synthetic geometry.
    build('[He].[Ne]');s.drag_mode.setCurrentIndex(9)
    for atom,z in zip(p.model.atoms,(-1.,1.)):atom.x=0.;atom.y=0.;atom.z=z
    p.model.geometryChanged.emit();wait(lambda:js('window.loaded') is True);pump(.2)
    js('stage.viewer.rotationGroup.quaternion.set(0,0,0,1);stage.viewer.rotationGroup.updateMatrix();window.fitModel();stage.viewer.requestRender();')
    pump(.2);points=viewer_points();before=p.history.position
    check('the explicit depth fixture has two different atoms at the same screen projection',
          math.dist(points[0],points[1])<1e-4 and p.model.atoms[0].z!=p.model.atoms[1].z)
    rectangle3d([0]);check('a physical 3D rectangle includes depth-occluded atoms rather than only the frontmost picking hit',
          s.selected_ids()==p.chemical_graph['atom_ids'] and p.history.position==before)
    build('[2H][13CH3].[Ne]');s.view_tabs.setCurrentIndex(1);s.drag_mode.setCurrentIndex(10)
    s.canvas.show_hydrogens=True;s.select_atom_ids([p.chemical_graph['atom_ids'][1]]);s.freeze(True);pump(.1)
    source=copy.deepcopy(p.chemical_graph);xyz=[[a.x,a.y,a.z] for a in p.model.atoms]
    effective=s.drag_selection();indices=[source['atom_ids'].index(i) for i in effective]
    before=p.history.position;strict=s.stamp();display=s.display_stamp();painted=drawn_centers()
    view=s.canvas.transform();bounds=s.canvas.sceneRect();target,end,delta=start_layout_drag(1)
    preview=drawn_centers();screen_delta=[delta[0]*65,-delta[1]*65]
    check('a physical 2D group drag previews the actual frozen isotope body and terminal H while the spectator stays fixed',
          max(abs(preview[i][k]-painted[i][k]-(screen_delta[k] if i in indices else 0))
              for i in painted for k in (0,1))<1e-8 and max(map(abs,screen_delta))>1
          and s.canvas.transform()==view and s.canvas.sceneRect()==bounds)
    check('the complete source document, XYZ, history and result display stamp stay exact throughout the layout preview',
          p.chemical_graph==source and xyz==[[a.x,a.y,a.z] for a in p.model.atoms]
          and p.history.position==before and s.stamp()==strict and s.display_stamp()==display)
    s.canvas.grab().save(str(out/'layout-group-preview.png'))
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);wait(idle)
    expected=copy.deepcopy(source['layout2d'])
    for i in indices:expected[i]=[v+d for v,d in zip(expected[i],delta)]
    updated=copy.deepcopy(p.chemical_graph);updated.pop('layout2d');unchanged=copy.deepcopy(source);unchanged.pop('layout2d')
    check('release commits exactly the previewed layout displacement with one undo step and no scientific changes',
          p.history.position==before+1 and p.chemical_graph['layout2d']==expected and updated==unchanged
          and xyz==[[a.x,a.y,a.z] for a in p.model.atoms] and s.display_stamp()==display)
    p.history.move(-1);pump(.1)
    check('one undo restores every source drawing coordinate and frozen nucleus exactly',
          p.chemical_graph==source and xyz==[[a.x,a.y,a.z] for a in p.model.atoms])
    p.history.move(1);pump(.1)
    check('redo restores the exact full group drawing displacement',p.chemical_graph['layout2d']==expected)
    s.select_atom_ids([source['atom_ids'][1]]);pump(.1);before=p.history.position;painted=drawn_centers()
    target,end,_=start_layout_drag(1);QTest.keyClick(s.canvas,Qt.Key_Escape);pump(.05)
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.1)
    check('Esc restores the actual group drawing without a hidden layout commit',
          drawn_centers()==painted and p.history.position==before and p.chemical_graph['layout2d']==expected)
    target,end,_=start_layout_drag(1);s.select_atom_ids([source['atom_ids'][2]]);pump(.05)
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.1)
    check('changing selection during a 2D group preview cancels the previous gesture without moving the new selection',
          drawn_centers()==painted and p.history.position==before and p.chemical_graph['layout2d']==expected)
    s.select_atom_ids([source['atom_ids'][1]]);target,end,_=start_layout_drag(1)
    s.drag_mode.setCurrentIndex(0);QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.1)
    check('changing mode restores all moved drawing graphics and preserves source history',
          drawn_centers()==painted and p.history.position==before)
    s.drag_mode.setCurrentIndex(10);target,end,_=start_layout_drag(1);p.table.setFocus();pump(.08)
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.1)
    check('losing canvas focus cancels the actual 2D group preview and cannot commit later',
          drawn_centers()==painted and p.history.position==before and p.chemical_graph['layout2d']==expected)
    target,end,_=start_layout_drag(1);p.chemical_graph['layout2d'][2][0]+=.02;p.model.geometryChanged.emit();pump(.08)
    changed=copy.deepcopy(p.chemical_graph);positions=drawn_centers();QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.1)
    check('a source edit during a 2D group preview survives while the old preview is discarded',
          p.chemical_graph==changed and drawn_centers()==positions and p.history.position==before+1
          and xyz==[[a.x,a.y,a.z] for a in p.model.atoms])
    p.history.move(-1);s.select_atom_ids([source['atom_ids'][1]]);pump(.1)
    archive=s.save_document(out/'layout-group.molcpmpass.json');digest=core.sha256(archive)
    target,end,_=start_layout_drag(1);build('O');new_graph=copy.deepcopy(p.chemical_graph);before=p.history.position
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.1)
    check('replacing a document during a layout preview cannot apply the old body to the new molecule',
          p.chemical_graph==new_graph and p.history.position==before)
    p.history.mark_saved();s.open_document(archive);wait(idle)
    check('the shared portable archive reopens the exact group layout, coordinates, frozen isotope and source bytes',
          p.chemical_graph['layout2d']==expected and xyz==[[a.x,a.y,a.z] for a in p.model.atoms]
          and p.chemical_graph['atom_ids']==source['atom_ids'] and p.chemical_graph['isotope_numbers']==source['isotope_numbers']
          and p.chemical_graph['frozen_atom_ids']==source['frozen_atom_ids'] and core.sha256(archive)==digest)
    build('[13CH3][C@H](F)Cl');s.select_atom_ids([p.chemical_graph['atom_ids'][2]]);pump(.1)
    source=copy.deepcopy(p.chemical_graph);styles=wedge_styles();painted=drawn_centers();before=p.history.position
    # Moving the F drawing across the Cl/H line reverses this drawing's
    # projected parity; the actual tetrahedral molecule must stay unchanged.
    layout=source['layout2d'];a,b=layout[3],layout[7];vector=[b[k]-a[k] for k in (0,1)]
    normal=[-vector[1],vector[0]];length=math.hypot(*normal);normal=[v/length for v in normal]
    distance=sum((layout[2][k]-a[k])*normal[k] for k in (0,1))
    reflected=[layout[2][k]-2*distance*normal[k] for k in (0,1)]
    start=s.canvas.mapFromScene(QPointF(layout[2][0]*65,-layout[2][1]*65))
    end=s.canvas.mapFromScene(QPointF(reflected[0]*65,-reflected[1]*65))
    target,end,delta=start_layout_drag(2,end-start)
    check('temporary partial-group drawing recomputes actual wedge parity while preserving the real stereoisomer',
          styles and wedge_styles()!=styles and p.chemical_graph==source and p.history.position==before
          and drawn_centers()[1]==painted[1] and drawn_centers()[2]!=painted[2])
    QTest.keyClick(s.canvas,Qt.Key_Escape);QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.08)
    check('cancelling a temporary wedge-parity change restores the original depiction exactly',
          wedge_styles()==styles and drawn_centers()==painted and p.chemical_graph==source)
    from tests.workbench.test_bond_semantics import cisplatin
    p.history.mark_saved();s.new_molecule();s.commit(cisplatin());s.view_tabs.setCurrentIndex(1);s.drag_mode.setCurrentIndex(10)
    s.select_atom_ids([p.chemical_graph['atom_ids'][1]]);pump(.1)
    source=copy.deepcopy(p.chemical_graph);painted=drawn_centers();arrow=dative_line();before=p.history.position
    target,end,delta=start_layout_drag(1);preview=drawn_centers();moved_arrow=dative_line()
    axis=[preview[0][k]-preview[1][k] for k in (0,1)];length=math.hypot(*axis);axis=[v/length for v in axis]
    line_axis=[moved_arrow[1][k]-moved_arrow[0][k] for k in (0,1)];line_length=math.hypot(*line_axis)
    check('a partial ligand layout preview redraws the actual donor-to-acceptor arrow toward the fixed center',
          moved_arrow!=arrow and preview[0]==painted[0]
          and sum(a*b/line_length for a,b in zip(axis,line_axis))>1-1e-12
          and p.chemical_graph==source and p.history.position==before)
    QTest.keyClick(s.canvas,Qt.Key_Escape);QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.08)
    check('cancelling a ligand drawing preview restores the actual arrow geometry and typed graph',
          dative_line()==arrow and drawn_centers()==painted and p.chemical_graph==source)
    from tests.workbench.test_geometry_sites import create
    p.history.mark_saved();s.new_molecule();s.commit(create());s.view_tabs.setCurrentIndex(1);s.drag_mode.setCurrentIndex(10)
    s.select_atom_ids(p.chemical_graph['atom_ids']);pump(.1)
    source=copy.deepcopy(p.chemical_graph);sites=site_centers();before=p.history.position
    target,end,delta=start_layout_drag(0);preview=site_centers();shift=[delta[0]*65,-delta[1]*65]
    check('actual editing-site graphics follow their selected center during a layout preview without becoming atoms',
          len(sites)==4 and max(abs(preview[key][k]-sites[key][k]-shift[k]) for key in sites for k in (0,1))<1e-8
          and len(p.model.atoms)==1 and p.chemical_graph==source and p.history.position==before)
    w.resize(1280,900);pump(.1);QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.08)
    check('resizing the active canvas cancels the entire drawing preview and restores site graphics',
          site_centers()==sites and p.chemical_graph==source and p.history.position==before)
def run_coordinate_frame_workflow():
    """Same native geometry owner; every real request and response is retained."""
    from czy_workbench.molecular_geometry import coordinate_value
    calls=out/'geometry-calls';calls.mkdir();original=core.chemical_request;records=[]
    release=threading.Event();started=threading.Event();delay=[False]
    def audited(operation,**kwargs):
        if operation!='model_geometry':return original(operation,**kwargs)
        number=len(records)+1;payload=dict(operation=operation,**kwargs);snapshot=copy.deepcopy(payload)
        records.append(dict(number=number));core.atomic_json(calls/f'{number:03d}-request.json',payload)
        if delay[0]:started.set();assert release.wait(10),'Native source-change control was not released'
        try:
            value=original(operation,**kwargs);core.atomic_json(calls/f'{number:03d}-response.json',dict(value=value))
            assert payload==snapshot;return value
        except Exception as exc:
            core.atomic_json(calls/f'{number:03d}-response.json',dict(error=str(exc)));raise
    def points():return [[a.x,a.y,a.z] for a in p.model.atoms]
    def center(values,masses):
        total=math.fsum(masses)
        return [math.fsum(m*x[k] for m,x in zip(masses,values))/total for k in range(3)]
    def click_transform():
        g.transform_scroll.ensureWidgetVisible(g.transform_button);pump(.04)
        assert not g.transform_button.visibleRegion().isEmpty(),'Apply is clipped from the actual viewport'
        QTest.mouseClick(g.transform_button,Qt.LeftButton)
    core.chemical_request=audited
    try:
        build('[2H][13C@H](F)Cl');ids=list(p.chemical_graph['atom_ids'])
        p.model.setData(p.model.index(0,0),Qt.Checked,Qt.CheckStateRole)
        source_points=points();graph=p.chemical_graph
        graph['internal_constraints']=[dict(kind=kind,atom_ids=ids[:count],
            target=coordinate_value(source_points,kind,list(range(count)))) for kind,count in [('B',2),('A',3),('D',4)]]
        p.model.geometryChanged.emit();source=copy.deepcopy(graph);qm=[a.qm for a in p.model.atoms]
        source_archive=s.save_document(out/'frame-source.molcpmpass.json');source_hash=core.sha256(source_archive)
        s.select_atom_ids(ids[1:2]);s.show_geometry_tools(tab=1);g=s.geometry_dialog
        g.scope.setCurrentIndex(g.scope.findData('all'));g.transform_mode.setCurrentIndex(g.transform_mode.findData('center'))
        g.mass_weighted.setChecked(True);target=[1.125,-2.25,3.375]
        for field,value in zip(g.center_target,target):field.setValue(value)
        before=copy.deepcopy(p.history.capture());position=p.history.position;masses=source['atomic_masses_amu']
        initial=center(source_points,masses);click_transform();wait(idle)
        expected=[[x[k]+target[k]-initial[k] for k in range(3)] for x in source_points]
        check('the actual mass-center control translates full-precision isotope coordinates to the requested target',
              max(abs(x-y) for a,b in zip(points(),expected) for x,y in zip(a,b))<1e-10
              and p.history.position==position+1 and [a.qm for a in p.model.atoms]==qm)
        check('center adoption retains real source graph, NoImplicit flags, stereo, layout and all B/A/D definitions',
              all(p.chemical_graph[k]==source[k] for k in ('atom_ids','bonds','atom_properties','formal_charges',
                  'isotope_numbers','stereocenters','layout2d','internal_constraints'))
              and p.chemical_graph['coordinate_provenance']['last_change']['coordinate_frame']['mass_weighted'])
        after=copy.deepcopy(p.history.capture());p.history.move(-1)
        check('one native center undo restores the complete scientific source',p.history.capture()==before)
        p.history.move(1);check('one native center redo restores its exact coordinates and frame record',p.history.capture()==after)
        count=len(notices);position=p.history.position;click_transform();wait(idle)
        check('centering again at the same target is a genuine no-op',p.history.capture()==after
              and p.history.position==position and len(notices)==count+1 and '未产生编辑' in notices[-1])
        g.transform_mode.setCurrentIndex(g.transform_mode.findData('principal_axes'))
        g.origin_mode.setCurrentIndex(g.origin_mode.findData('center'));before=copy.deepcopy(p.history.capture())
        position=p.history.position;click_transform();wait(idle)
        last=p.chemical_graph['coordinate_provenance']['last_change'];frame=last['coordinate_frame'];actual=points()
        centroid=center(actual,masses);relative=[[x[k]-centroid[k] for k in range(3)] for x in actual]
        tensor=[[math.fsum(m*v[i]*v[j] for m,v in zip(masses,relative)) for j in range(3)] for i in range(3)]
        scale=max(1.,max(abs(v) for row in tensor for v in row))
        check('actual inertia-axis adoption diagonalizes the independent mass tensor while preserving the center',
              p.history.position==position+1 and max(abs(centroid[k]-target[k]) for k in range(3))<1e-10
              and max(abs(tensor[i][j]) for i in range(3) for j in range(3) if i!=j)<1e-12*scale
              and frame['moment_unit']=='u*angstrom^2' and frame['mass_weighted']
              and all(p.chemical_graph[k]==source[k] for k in ('bonds','atom_properties','stereocenters','internal_constraints')))
        after=copy.deepcopy(p.history.capture());p.history.move(-1)
        check('principal-axis undo restores the entire prior mass-centered source',p.history.capture()==before)
        p.history.move(1);check('principal-axis redo restores the same eigenspace and gauge record',p.history.capture()==after)
        archive=s.save_document(out/'principal-frame.molcpmpass.json');digest=core.sha256(archive);expected=points()
        provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance']);build('O');p.history.mark_saved()
        s.open_document(archive);wait(idle)
        s.show_geometry_tools(tab=1)
        check('portable reopen restores the actual matrix, mass convention, nuclides and QM identities',points()==expected
              and p.chemical_graph['coordinate_provenance']==provenance and [a.qm for a in p.model.atoms]==qm
              and core.sha256(archive)==digest and '主惯性矩' in g.frame_report.toPlainText())
        w.presentation.set_language('en',persist=False);pump(.08)
        check('the actual persisted inertia report and coordinate modes translate with their units unchanged',
              g.transform_mode.itemText(g.transform_mode.findData('center'))=='Move center'
              and 'Principal moments of inertia' in g.frame_report.toPlainText() and 'u·Å²' in g.frame_report.toPlainText())
        w.resize(1024,768);g.resize(820,560);pump(.08);g.transform_scroll.ensureWidgetVisible(g.frame_report);pump(.06)
        core.atomic_json(out/'compact-coordinate-layout.json',dict(dialog=[g.width(),g.height()],
            viewport=[g.transform_scroll.viewport().width(),g.transform_scroll.viewport().height()],
            content_width=g.transform_scroll.widget().width(),horizontal_max=g.transform_scroll.horizontalScrollBar().maximum()))
        check('the actual English principal controls fit the compact viewport without horizontal clipping',
              g.transform_scroll.horizontalScrollBar().maximum()==0
              and all(0<=field.mapTo(g.transform_scroll.viewport(),QPoint(0,0)).x()
                      and field.mapTo(g.transform_scroll.viewport(),QPoint(field.width()-1,0)).x()<g.transform_scroll.viewport().width()
                      for field in g.origin)
              and g.frame_report.visibleRegion().boundingRect().height()>=6*g.frame_report.fontMetrics().lineSpacing())
        g.grab().save(str(out/'principal-frame-en.png'));w.presentation.set_language('zh_CN',persist=False)
        g.transform_mode.setCurrentIndex(g.transform_mode.findData('rigid'))
        g.rotation_input.setCurrentIndex(g.rotation_input.findData('matrix'))
        matrix=[[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]]
        for fields,values in zip(g.matrix,matrix):
            for field,value in zip(fields,values):field.setValue(value)
        for field,value in zip(g.translation,[.5,-.25,.75]):field.setValue(value)
        g.origin_mode.setCurrentIndex(g.origin_mode.findData('explicit'))
        for field in g.origin:field.setValue(0.)
        pump(.06);g.transform_scroll.ensureWidgetVisible(g.matrix_host);pump(.06)
        check('all nine actual matrix fields fit the same compact viewport',
              g.transform_scroll.horizontalScrollBar().maximum()==0
              and all(0<=field.mapTo(g.transform_scroll.viewport(),QPoint(0,0)).x()
                      and field.mapTo(g.transform_scroll.viewport(),QPoint(field.width()-1,0)).x()<g.transform_scroll.viewport().width()
                      for row in g.matrix for field in row))
        original_points=points();position=p.history.position;click_transform();wait(idle)
        expected=[[-x[1]+.5,x[0]-.25,x[2]+.75] for x in original_points]
        check('the real nine-field matrix control applies the independent active column-vector transform',
              p.history.position==position+1 and max(abs(x-y) for a,b in zip(points(),expected) for x,y in zip(a,b))<1e-10
              and p.chemical_graph['coordinate_provenance']['last_change']['rotation']==matrix)
        p.pick(1);s.freeze(True);before=copy.deepcopy(p.history.capture());position=p.history.position;count=len(notices)
        click_transform();wait(idle)
        check('the same matrix control refuses frozen-atom movement atomically',p.history.capture()==before
              and p.history.position==position and len(notices)==count+1 and '冻结' in notices[-1])
        s.freeze(False)
        for fields,values in zip(g.matrix,[[-1.,0,0],[0,1.,0],[0,0,1.]]):
            for field,value in zip(fields,values):field.setValue(value)
        before=copy.deepcopy(p.history.capture());count=len(notices);click_transform();wait(idle)
        check('a determinant-minus-one matrix cannot silently enter the proper-rotation control',
              p.history.capture()==before and len(notices)==count+1 and '正交旋转' in notices[-1])
        g.rotation_input.setCurrentIndex(g.rotation_input.findData('axis'));g.angle.setValue(31.)
        before=copy.deepcopy(p.history.capture());position=p.history.position;count=len(notices)
        delay[0]=True;click_transform();wait(started.is_set,5)
        current=p.model.atoms[0].qm;p.model.setData(p.model.index(0,0),Qt.Unchecked if current else Qt.Checked,Qt.CheckStateRole)
        changed=copy.deepcopy(p.history.capture());release.set();wait(idle);delay[0]=False
        check('a source change during a real geometry request keeps the actual edit and rejects the stale result',
              changed!=before and p.history.capture()==changed and p.history.position==position+1
              and len(notices)==count+1 and '未采用过期' in notices[-1])
        build('[H][2H]');s.show_geometry_tools(tab=1);g.scope.setCurrentIndex(g.scope.findData('all'))
        g.transform_mode.setCurrentIndex(g.transform_mode.findData('rigid'));g.rotation_input.setCurrentIndex(g.rotation_input.findData('axis'))
        for field,value in zip(g.axis,[1.,2.,3.]):field.setValue(value)
        g.angle.setValue(37.);click_transform();wait(idle)
        g.transform_mode.setCurrentIndex(g.transform_mode.findData('principal_axes'));g.mass_weighted.setChecked(True)
        g.origin_mode.setCurrentIndex(g.origin_mode.findData('center'));click_transform();wait(idle)
        frame=p.chemical_graph['coordinate_provenance']['last_change']['coordinate_frame']
        check('the actual linear isotope molecule reports nonunique principal axes and its laboratory gauge',
              frame['axes_distinct'] is False and frame['laboratory_gauge_used']
              and '主轴存在简并' in g.frame_report.toPlainText() and '实验室坐标轴约定' in g.frame_report.toPlainText())
        pump(.08);g.transform_scroll.ensureWidgetVisible(g.frame_report);pump(.06);g.grab().save(str(out/'linear-principal-zh.png'))
        w.presentation.set_language('en',persist=False);pump(.08);g.transform_scroll.ensureWidgetVisible(g.frame_report);pump(.06)
        check('the degenerate-direction distinction remains explicit in English',
              'Principal axes are degenerate' in g.frame_report.toPlainText() and 'laboratory-axis convention' in g.frame_report.toPlainText())
        check('mass units and the degenerate-direction notice remain readable on the compact screen',
              g.transform_scroll.horizontalScrollBar().maximum()==0 and 'u·Å²' in g.frame_report.toPlainText()
              and g.frame_report.visibleRegion().boundingRect().height()>=6*g.frame_report.fontMetrics().lineSpacing())
        g.grab().save(str(out/'linear-principal-en.png'))
        check('all original scientific source archives remain byte-identical',core.sha256(source_archive)==source_hash and core.sha256(archive)==digest)
        malformed=json.loads(archive.read_text());malformed['molecule']['coordinate_provenance']['last_change']['coordinate_frame']['moment_unit']=[]
        malformed_path=out/'malformed-frame-record.molcpmpass.json';core.atomic_json(malformed_path,malformed)
        p.history.mark_saved();s.open_document(malformed_path);wait(idle);g.refresh()
        check('an actual archive with a malformed frame unit retains its molecule without crashing the inspector',
              p.chemical_graph['atom_ids']==ids and g.frame_report.toPlainText()=='The coordinate-operation record is incomplete.'
              and core.sha256(archive)==digest)
        result['coordinate_frames']=dict(actual_geometry_requests=len(records),source_archive=str(source_archive),
            principal_archive=str(archive),scientific_acceptance=False,physical_optimization=False)
    finally:
        release.set();core.chemical_request=original


def run_improper_workflow():
    """Real controls, source-derived stereo, portable history and historical fields."""
    wait(lambda:len(wb.settings.results)==9 and idle())
    from czy_workbench.molecular_geometry import coordinate_value
    from czy_workbench.molecular_coordination import port_descriptors
    calls=out/'geometry-calls';calls.mkdir();original=core.chemical_request;records=[]
    release=threading.Event();started=threading.Event();delay=[False]
    def audited(operation,**kwargs):
        if operation!='model_geometry':return original(operation,**kwargs)
        number=len(records)+1;payload=dict(operation=operation,**kwargs);saved=copy.deepcopy(payload)
        records.append(number);core.atomic_json(calls/f'{number:03d}-request.json',payload)
        if delay[0]:started.set();assert release.wait(10),'Pending geometry request was not released'
        try:
            value=original(operation,**kwargs);core.atomic_json(calls/f'{number:03d}-response.json',dict(value=value))
            assert payload==saved;return value
        except Exception as exc:
            core.atomic_json(calls/f'{number:03d}-response.json',dict(error=str(exc)));raise
    def points():return [[a.x,a.y,a.z] for a in p.model.atoms]
    def click():
        g.transform_scroll.ensureWidgetVisible(g.transform_button);pump(.04)
        assert not g.transform_button.visibleRegion().isEmpty(),'The actual apply button is clipped'
        assert g.transform_button.isEnabled(),g.transform_selection.text()
        QTest.mouseClick(g.transform_button,Qt.LeftButton);wait(idle)
    def mode(value):g.transform_mode.setCurrentIndex(g.transform_mode.findData(value))
    def source_request(source):
        return dict(molblock=source['molblock'],atom_ids=source['atom_ids'],
            coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],
            no_implicit_hydrogens=[a['no_implicit'] for a in source['atom_properties']],
            layout2d=source['layout2d'],geometry_centers=source.get('geometry_centers',[]))
    def adopt(source):
        s.commit(source);wait(idle);g.refresh();p.history.mark_saved()
    core.chemical_request=audited
    try:
        build('[2H][13C@H](F)Cl');ids=list(p.chemical_graph['atom_ids']);p.model.setData(p.model.index(0,0),Qt.Checked,Qt.CheckStateRole)
        graph=p.chemical_graph;xyz=points();source=copy.deepcopy(graph);qm=[a.qm for a in p.model.atoms]
        source_archive=s.save_document(out/'improper-source.molcpmpass.json');source_hash=core.sha256(source_archive)
        s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('HF');s.basis.setText('sto-3g')
        s.total_charge.setText('0');s.multiplicity.setText('1');s.threads.setValue(2);s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
        s.show_quantum_options();options=s.options_dialog
        options.fields['density'].setChecked(True);options.grid.setValue(20);options.save()
        s.start_quantum();wait(idle,180);assert s.external_result is not None,notices
        first=copy.deepcopy(s.external_result)
        check('a real isotope/chiral source completes HF and a density CUBE before reflection',
              first['scf_converged'] and first['fields'] and first['atom_ids']==ids)
        s.show_geometry_tools(tab=1);g=s.geometry_dialog;g.scope.setCurrentIndex(g.scope.findData('all'))
        # Leave a weighted choice checked: it must not enter mirror/invert requests.
        mode('center');g.mass_weighted.setChecked(True);mode('mirror');g.origin_mode.setCurrentIndex(g.origin_mode.findData('center'))
        for field,value in zip(g.mirror_normal,[0.,0.,1.]):field.setValue(value)
        before=copy.deepcopy(p.history.capture());position=p.history.position;center=[math.fsum(a[k] for a in xyz)/len(xyz) for k in range(3)]
        click();after=copy.deepcopy(p.history.capture());last=p.chemical_graph['coordinate_provenance']['last_change']
        expected=[[a[0],a[1],2*center[2]-a[2]] for a in xyz]
        check('the actual mirror control changes full-precision coordinates around the geometric plane and adds one history entry',
              p.history.position==position+1 and max(abs(a-b) for x,y in zip(points(),expected) for a,b in zip(x,y))<1e-10
              and last['mode']=='mirror' and 'mass_weighted' not in json.loads((calls/'001-request.json').read_text())['rigid_transform'])
        check('mirror adoption retains identities, isotopes, NoImplicit, QM, bonds and drawing',
              all(p.chemical_graph[k]==source[k] for k in ('atom_ids','bonds','isotope_numbers','atom_properties','layout2d'))
              and [a.qm for a in p.model.atoms]==qm and p.chemical_graph['stereocenters']!=source['stereocenters'])
        core.atomic_json(out/'mirror-inspection.json',dict(report=g.frame_report.toPlainText(),model_note=s.model_note.text()))
        check('the live inspector distinguishes actual orthogonal matrix, CIP changes and reversed labelled volume',
              '实际正交变换矩阵' in g.frame_report.toPlainText() and '原子 CIP 变化: 1' in g.frame_report.toPlainText()
              and '有向局部体积反号: 1' in g.frame_report.toPlainText() and '未执行能量优化' in s.model_note.text())
        check('the old real quantum result is explicitly historical after an actual mirror',
              '当前分子已修改' in s.quantum_summary.toPlainText() and s.external_result==first)
        s.show_fields();field=s.field_dialog;wait(lambda:field.ready)
        loaded=[]
        def field_ready():
            field.web.page().runJavaScript('window.fieldLoaded===true',loaded.append)
            return bool(loaded and loaded[-1])
        wait(field_ready,30)
        rendered=[]
        field.web.page().runJavaScript('''JSON.stringify((()=>{const a=[];const c=stage.compList.find(c=>c.structure);
            c.structure.eachAtom(p=>a.push([p.x,p.y,p.z]));return a;})())''',rendered.append)
        wait(lambda:bool(rendered));rendered=json.loads(rendered[0])
        field_source=[[a[k] for k in ('x','y','z')] for a in first['atoms']]
        check('the retained CUBE opens in its separate calculation-source view with original atoms, never over the edited molecule',
              field.result['atoms']==first['atoms'] and field.result['atoms']!=p.chemical_graph['atoms']
              and len(rendered)==len(field_source) and max(abs(a-b) for x,y in zip(rendered,field_source) for a,b in zip(x,y))<=.00051
              and max(abs(a-b) for x,y in zip(viewer_xyz(),points()) for a,b in zip(x,y))<=.00051
              and '显示计算来源结构' in field.note.text())
        field.grab().save(str(out/'historical-density.png'));field.close();g.raise_()
        p.history.move(-1);check('one mirror undo restores the entire original scientific document',p.history.capture()==before)
        p.history.move(1);check('one mirror redo restores exact coordinates and stored stereo observations',p.history.capture()==after)
        archive=s.save_document(out/'mirrored.molcpmpass.json');digest=core.sha256(archive);mirrored=points()
        g.hide();s.quantum_options.setdefault('fields',{})['kinds']=[];s.start_quantum();wait(idle,180)
        second=copy.deepcopy(s.external_result)
        check('real HF at the mirrored geometry retains energy under the fixed 1e-7 hartree gate',
              second['scf_converged'] and abs(first['energy_hartree']-second['energy_hartree'])<=1e-7)
        result['improper_energy']=dict(method='HF',basis='sto-3g',before=first['energy_hartree'],after=second['energy_hartree'],
            difference_hartree=abs(first['energy_hartree']-second['energy_hartree']),scientific_acceptance=False)
        build('O');p.history.mark_saved();s.open_document(archive);wait(idle);s.show_geometry_tools(tab=1)
        check('portable reopen restores actual improper coordinates, source-derived stereo, QM and readable provenance',
              points()==mirrored and [a.qm for a in p.model.atoms]==qm and '原子 CIP 变化: 1' in g.frame_report.toPlainText()
              and '未执行能量优化' in s.model_note.text() and core.sha256(archive)==digest)
        w.resize(1024,768);g.resize(820,560);mode('mirror');pump(.08)
        g.transform_scroll.ensureWidgetVisible(g.frame_report);pump(.06);g.grab().save(str(out/'mirror-zh.png'))
        w.presentation.set_language('en',persist=False);pump(.1);g.transform_scroll.ensureWidgetVisible(g.frame_report);pump(.06)
        check('the compact English mirror view keeps controls and source observations readable without horizontal overflow',
              g.transform_scroll.horizontalScrollBar().maximum()==0 and g.origin_caption.text()=='Point on mirror plane'
              and 'Actual orthogonal transformation matrix' in g.frame_report.toPlainText()
              and 'Atom CIP changes: 1' in g.frame_report.toPlainText() and not g.mass_weighted.isVisible())
        g.grab().save(str(out/'mirror-en.png'));w.presentation.set_language('zh_CN',persist=False)
        constraints=[dict(kind=k,atom_ids=ids[:n],target=coordinate_value(points(),k,list(range(n)))) for k,n in [('B',2),('A',3)]]
        p.chemical_graph['internal_constraints']=constraints;p.model.geometryChanged.emit()
        mode('invert');g.origin_mode.setCurrentIndex(g.origin_mode.findData('explicit'))
        for field,value in zip(g.origin,[.5,-.25,.75]):field.setValue(value)
        before_points=points();position=p.history.position;click()
        check('the actual inversion control uses its explicit center and hides mirror-only and mass inputs',
              p.history.position==position+1 and not g.mirror_host.isVisible() and not g.mass_weighted.isVisible()
              and max(abs(b-(2*o-a)) for x,y in zip(before_points,points()) for a,b,o in zip(x,y,[.5,-.25,.75]))<1e-10
              and p.chemical_graph['internal_constraints']==constraints)
        p.pick(1);s.freeze(True);before=copy.deepcopy(p.history.capture());count=len(notices);click()
        check('a real inversion refuses frozen-coordinate motion with no partial document adoption',
              p.history.capture()==before and len(notices)==count+1 and '冻结' in notices[-1])
        s.freeze(False);mode('mirror')
        for field in g.mirror_normal:field.setValue(0.)
        before=copy.deepcopy(p.history.capture());count=len(notices);click()
        check('a zero mirror normal is refused atomically through the actual control',p.history.capture()==before
              and len(notices)==count+1 and '非零有限' in notices[-1])
        fixture=json.loads((ROOT/'tests/workbench/fixtures/mirror-pseudo-decalin.json').read_text())
        adopt(core.chemical_request('model_info',**fixture['request']));old=copy.deepcopy(p.chemical_graph['stereocenters'])
        mode('mirror');g.origin_mode.setCurrentIndex(g.origin_mode.findData('center'))
        for field,value in zip(g.mirror_normal,[1.,-2.,3.]):field.setValue(value)
        click();text=g.frame_report.toPlainText()
        check('actual pseudoasymmetric r/r labels remain unchanged while the native inspector reports two local reversals',
              [row['CIP'] for row in old]==['r','r'] and p.chemical_graph['stereocenters']==old
              and '原子 CIP 变化: 0' in text and '有向局部体积反号: 2' in text)
        pseudo=s.save_document(out/'mirrored-pseudo.molcpmpass.json');g.grab().save(str(out/'pseudo-zh.png'))
        build('F/C=C/Cl');ids=list(p.chemical_graph['atom_ids']);xyz=points();axis=[b-a for a,b in zip(xyz[1],xyz[2])]
        norm=math.sqrt(sum(a*a for a in axis));axis=[a/norm for a in axis];normal=[a-b for a,b in zip(xyz[0],xyz[1])]
        along=sum(a*b for a,b in zip(normal,axis));normal=[a-along*b for a,b in zip(normal,axis)]
        p.chemical_graph['frozen_atom_ids']=ids[1:];p.model.geometryChanged.emit();s.select_atom_ids(ids[:1])
        g.scope.setCurrentIndex(g.scope.findData('selection'));g.include_h.setChecked(False);mode('mirror')
        g.origin_mode.setCurrentIndex(g.origin_mode.findData('explicit'))
        for field,value in zip(g.origin,xyz[1]):field.setValue(value)
        for field,value in zip(g.mirror_normal,normal):field.setValue(value)
        before=copy.deepcopy(p.history.capture());old=copy.deepcopy(p.chemical_graph['double_bond_stereo']);click()
        check('a real partial mirror changes boundary E/Z while preserving every frozen outside coordinate',
              points()[1:]==xyz[1:] and p.chemical_graph['double_bond_stereo']!=old
              and '双键构型变化: 1' in g.frame_report.toPlainText() and '局部选区' in g.frame_report.toPlainText())
        p.history.move(-1);s.select_atom_ids(ids[:1])
        p.chemical_graph['internal_constraints']=[dict(kind='D',atom_ids=ids[:4],target=coordinate_value(xyz,'D',[0,1,2,3]))]
        p.model.geometryChanged.emit();before=copy.deepcopy(p.history.capture());count=len(notices);click()
        check('the same partial mirror refuses a retained incompatible dihedral rather than clearing it',
              p.history.capture()==before and len(notices)==count+1 and '已有内坐标约束' in notices[-1])
        # Both an entirely open metal site and a partial tetrahedron retain real virtual directions.
        for element,geometry,bonds,charge in [('Fe','octahedral',['in']*6,3),('C','tetrahedral',['1']*4,0)]:
            created=core.chemical_request('model_coordination',action='create',element=element,charge=charge,geometry=geometry,
                position=[0.,0.,0.],slots=[dict(bond=b,length=1.5,occupant_id=None) for b in bonds])
            if element=='C':
                for index in (1,3):created=core.chemical_request('model_coordination',**source_request(created),action='attach',
                    center_id=created['atom_ids'][0],site=index,length=1.09,attachment=dict(type='atom',element='H',charge=0))
            adopt(created);s.select_atom_ids(created['atom_ids'][:1]);s.freeze(True)
            p.model.setData(p.model.index(0,0),Qt.Checked,Qt.CheckStateRole);g.scope.setCurrentIndex(g.scope.findData('all'))
            old_ports=port_descriptors(p.chemical_graph);mode('invert')
            for field in g.origin:field.setValue(0.)
            click();new_ports=port_descriptors(p.chemical_graph)
            check('actual '+element+' open/partial site inversion preserves frozen QM center and transforms every virtual direction',
                  points()[0]==[0.,0.,0.] and p.model.atoms[0].qm and len(old_ports)==len(new_ports)
                  and all(min(sum((a+b)**2 for a,b in zip(port['direction'],other['direction'])) for other in new_ports)<1e-24 for port in old_ports)
                  and '几何位点重排: 1' in g.frame_report.toPlainText())
            s.save_document(out/(element+'-site-inverted.molcpmpass.json'))
        build('O');g.scope.setCurrentIndex(g.scope.findData('all'));mode('mirror')
        g.origin_mode.setCurrentIndex(g.origin_mode.findData('explicit'))
        for field,value in zip(g.origin,[0.,0.,0.]):field.setValue(value)
        for field,value in zip(g.mirror_normal,[0.,0.,1.]):field.setValue(value)
        # Deliberately flattened unlabelled source: the reflection changes nothing.
        for atom in p.model.atoms:atom.z=0.
        p.model.geometryChanged.emit();before=copy.deepcopy(p.history.capture());position=p.history.position;count=len(notices);click()
        check('a real planar mirror no-op adds no history or false operation provenance',p.history.capture()==before
              and p.history.position==position and len(notices)==count+1 and '未产生编辑' in notices[-1])
        build('[2H][13C@H](F)Cl')
        for atom in p.model.atoms:atom.x=atom.y=atom.z=0.
        p.model.geometryChanged.emit();before=copy.deepcopy(p.history.capture());count=len(notices);click()
        check('a declared but collapsed chiral source is refused instead of losing its known stereo',p.history.capture()==before
              and len(notices)==count+1 and '已知立体构型' in notices[-1])
        build('O');mode('invert');before=copy.deepcopy(p.history.capture());position=p.history.position;count=len(notices)
        delay[0]=True;g.transform_scroll.ensureWidgetVisible(g.transform_button);QTest.mouseClick(g.transform_button,Qt.LeftButton)
        wait(started.is_set,5);p.model.setData(p.model.index(0,0),Qt.Checked,Qt.CheckStateRole)
        edited=copy.deepcopy(p.history.capture());release.set();wait(idle);delay[0]=False
        check('a source change during the real inversion request keeps the edit and discards the stale result',
              edited!=before and p.history.capture()==edited and p.history.position==position+1
              and len(notices)==count+1 and '未采用过期' in notices[-1])
        malformed=json.loads(archive.read_text());malformed['molecule']['coordinate_provenance']['last_change']['stereochemistry']['atom_CIP_changes'][0]['after']=[]
        path=out/'malformed-improper.molcpmpass.json';core.atomic_json(path,malformed);p.history.mark_saved();s.open_document(path);wait(idle);g.refresh()
        check('malformed stored stereo metadata cannot crash the live archive inspector',
              g.frame_report.toPlainText()=='坐标操作记录不完整' and core.sha256(archive)==digest)
        check('every retained original source archive remains unchanged',core.sha256(source_archive)==source_hash and core.sha256(archive)==digest)
        result['improper_transforms']=dict(actual_geometry_requests=len(records),source_archive=str(source_archive),
            mirrored_archive=str(archive),pseudo_archive=str(pseudo),scientific_acceptance=False,physical_optimization=False)
    finally:
        release.set();core.chemical_request=original


def run_atom_order_workflow():
    from czy_workbench.molecular_geometry import coordinate_value
    from czy_workbench.molecular_coordination import port_descriptors
    wait(lambda:len(wb.settings.results)==9 and idle())
    calls=out/'geometry-calls';calls.mkdir();records=[];original=core.chemical_request
    started=threading.Event();release=threading.Event();delay=[False]
    def audited(operation,**kwargs):
        if operation!='model_geometry':return original(operation,**kwargs)
        number=len(records)+1;payload=dict(operation=operation,**kwargs);saved=copy.deepcopy(payload)
        records.append(number);core.atomic_json(calls/f'{number:03d}-request.json',payload)
        if delay[0]:started.set();assert release.wait(10),'Pending reorder was not released'
        try:
            value=original(operation,**kwargs);core.atomic_json(calls/f'{number:03d}-response.json',dict(value=value))
            assert payload==saved;return value
        except Exception as exc:
            core.atomic_json(calls/f'{number:03d}-response.json',dict(error=str(exc)));raise
    def points():return [[a.x,a.y,a.z]for a in p.model.atoms]
    def atoms_by_id():
        graph=p.chemical_graph
        return {i:dict(atom={k:getattr(a,k)for k in ('serial','name','chain','residue','resid','element','x','y','z','qm')},
            properties=graph['atom_properties'][n],isotope=graph['isotope_numbers'][n],drawing=graph['layout2d'][n])
            for n,(i,a)in enumerate(zip(graph['atom_ids'],p.model.atoms))}
    def apply():
        assert g.order_apply.isEnabled(),g.order_status.text();QTest.mouseClick(g.order_apply,Qt.LeftButton);wait(idle)
    def input_drafts():
        s.quantum_task.setCurrentIndex(s.quantum_task.findData('scan'));scan=json.loads(s.make_quantum()['text'])
        s.quantum_task.setCurrentIndex(s.quantum_task.findData('neb'));neb=json.loads(s.make_quantum()['text'])
        s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));return scan,neb
    core.chemical_request=audited
    try:
        build('[2H][13C@H](F)Cl');ids=list(p.chemical_graph['atom_ids'])
        p.model.setData(p.model.index(0,0),Qt.Checked,Qt.CheckStateRole);s.select_atom_ids(ids[:1]);s.freeze(True)
        for n,a in enumerate(p.model.atoms):a.name='nucleus-'+str(n);a.serial=300-n;a.chain='A';a.residue='LABEL';a.resid='7'
        p.model.geometryChanged.emit();s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('HF');s.basis.setText('sto-3g')
        s.total_charge.setText('0');s.multiplicity.setText('1');s.threads.setValue(2);s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
        s.show_quantum_options();options=s.options_dialog;options.fields['density'].setChecked(True);options.grid.setValue(20);options.save()
        archive=s.save_document(out/'order-source.molcpmpass.json');digest=core.sha256(archive)
        s.start_quantum();wait(idle,180);assert s.external_result is not None,notices
        first=copy.deepcopy(s.external_result);source_files={first['source']:core.sha256(first['source'])}
        for f in first['fields']:
            from czy_workbench.molecular_fields import checked_field_path
            path,_=checked_field_path(first,f);source_files[str(path)]=core.sha256(path)
        check('a real isotope/chiral source completes HF and density with explicit charge/spin before reordering',
              first['scf_converged']and'当前分子已修改'not in s.quantum_summary.toPlainText())
        s.show_geometry_tools(tab=2);g=s.geometry_dialog;initial=atoms_by_id();before=copy.deepcopy(p.history.capture());draft=s.quantum_draft();position=p.history.position
        g.raise_();g.activateWindow();pump(.15);g.order_table.selectRow(1);g.order_table.setFocus();pump(.05)
        QTest.keySequence(g.order_table,QKeySequence('Alt+Down'));pump(.05)
        core.atomic_json(out/'shortcut-observation.json',dict(dialog_active=g.isActiveWindow(),table_focus=g.order_table.hasFocus(),
            current_row=g.order_table.currentRow(),original=ids,pending=g.order_pending))
        check('the actual Alt+Down shortcut previews an arbitrary complete permutation without editing the molecule',
              g.order_pending==[ids[0],ids[2],ids[1],*ids[3:]]and p.history.capture()==before and p.history.position==position)
        QTest.keySequence(g.order_table,QKeySequence('Alt+Up'));pump(.05)
        check('returning the preview to its current order disables Apply and creates no history',not g.order_apply.isEnabled()and p.history.capture()==before)
        g.order_sort.setCurrentIndex(g.order_sort.findData('serial'));QTest.mouseClick(g.order_sort_button,Qt.LeftButton)
        check('explicit serial-label sorting previews the independently expected order without changing coordinates',
              g.order_pending==ids[::-1]and p.history.capture()==before)
        QTest.mouseClick(g.order_reset,Qt.LeftButton)
        check('Reset restores the complete current order without a document edit',g.order_pending==ids and not g.order_apply.isEnabled()and p.history.capture()==before)
        QTest.mouseClick(g.order_reverse,Qt.LeftButton);apply();after=copy.deepcopy(p.history.capture())
        check('native Apply changes the real atom/molecular-graph order exactly once while retaining all per-ID source data',
              p.chemical_graph['atom_ids']==ids[::-1]and p.history.position==position+1 and atoms_by_id()==initial
              and p.chemical_graph['frozen_atom_ids']==ids[:1]and s.selected_ids()==ids[:1])
        check('charge, spin, quantum options and the live reorder/source distinction survive a real permutation',
              s.quantum_draft()==draft and'仅调整原子顺序'in s.model_note.text()
              and'当前分子已修改'in s.quantum_summary.toPlainText()and s.external_result==first)
        check('the actual committed old-to-new mapping is inspectable',
              p.chemical_graph['coordinate_provenance']['last_change']['old_to_new_index']==list(range(len(ids)))[::-1]
              and'旧序号 → 新序号'in g.order_report.toPlainText())
        g.order_table.setFocus();QTest.keySequence(g.order_table,QKeySequence('Ctrl+Z'));pump(.08)
        check('table Ctrl+Z restores the exact complete source document and electronic draft',p.history.capture()==before and s.quantum_draft()==draft)
        QTest.keySequence(g.order_table,QKeySequence('Ctrl+Shift+Z'));pump(.08)
        check('table Ctrl+Shift+Z restores the exact reordered document without losing charge or options',p.history.capture()==after and s.quantum_draft()==draft)
        reordered=s.save_document(out/'reordered.molcpmpass.json');reordered_hash=core.sha256(reordered)
        s.quantum_options['fields']['kinds']=[];g.hide();s.start_quantum();wait(idle,180);second=copy.deepcopy(s.external_result)
        check('real HF after atom permutation retains the fixed 1e-7 hartree energy gate',second['scf_converged']and abs(first['energy_hartree']-second['energy_hartree'])<=1e-7)
        result['reorder_HF']=dict(before=first['energy_hartree'],after=second['energy_hartree'],difference_hartree=abs(first['energy_hartree']-second['energy_hartree']),scientific_acceptance=False)
        build('O');p.history.mark_saved();s.open_document(reordered);wait(idle);s.show_geometry_tools(tab=2)
        check('portable reopen preserves the actual atom order, full labels, freeze/QM and electronic state',
              p.chemical_graph['atom_ids']==ids[::-1]and atoms_by_id()==initial and s.quantum_draft()==draft and core.sha256(reordered)==reordered_hash)
        w.resize(1024,768);g.resize(820,560);pump(.1);g.grab().save(str(out/'atom-order-zh.png'))
        w.presentation.set_language('en',persist=False);pump(.12)
        check('the bilingual compact atom-order table and controls fit without horizontal overflow',
              g.tabs.tabText(2)=='Atom order'and g.order_apply.text()=='Apply atom order'
              and g.order_table.horizontalScrollBar().maximum()==0 and'Last atom reorder'in g.order_report.toPlainText())
        g.grab().save(str(out/'atom-order-en.png'));w.presentation.set_language('zh_CN',persist=False)
        s.select_atom_ids(ids[:1]);s.freeze(False);s.quantum_options['fields']['kinds']=[]
        endpoint_base=s.save_document(out/'endpoint-base.molcpmpass.json');endpoint=json.loads(endpoint_base.read_text())
        endpoint['molecule']['coordinates'][0][0]+=.01;endpoint_path=out/'endpoint.molcpmpass.json';core.atomic_json(endpoint_path,endpoint);endpoint_hash=core.sha256(endpoint_path)
        s.show_neb_options();neb_dialog=s.neb_options_dialog;neb_dialog.load_endpoint(endpoint_path);wait(idle);neb_dialog.save()
        current=list(p.chemical_graph['atom_ids']);axes=[dict(kind=k,atom_indices=list(range(n)),start=a,stop=b,points=2)
            for k,n,a,b in [('B',2,1.,1.2),('A',3,95.,105.),('D',4,-30.,30.)]]
        s.quantum_options.update(scan=dict(axes=axes,traversal='serpentine'),scan_atom_ids=[current[:2],current[:3],current[:4]])
        original_inputs=input_drafts();old_options=copy.deepcopy(s.quantum_options);old_draft=s.quantum_draft();old_document=copy.deepcopy(p.history.capture())
        g.refresh_order();g.order_table.selectRow(0);QTest.mouseClick(g.order_down,Qt.LeftButton);expected=list(g.order_pending);apply()
        new_options=copy.deepcopy(s.quantum_options);new_document=copy.deepcopy(p.history.capture());new_draft=s.quantum_draft();new_inputs=input_drafts()
        check('actual single-document multiaxis scan input follows the same stable atoms after native reordering',
              all([expected[i]for i in axis['atom_indices']]==group for axis,group in zip(new_inputs[0]['settings']['scan']['axes'],old_options['scan_atom_ids']))
              and s.quantum_options['scan_atom_ids']==old_options['scan_atom_ids'])
        check('the actual NEB input reorders endpoint nuclei by ID while keeping the original endpoint file/hash',
              [a['atom_id']for a in new_inputs[1]['end_atoms']]==expected
              and {a['atom_id']:a for a in original_inputs[1]['end_atoms']}=={a['atom_id']:a for a in new_inputs[1]['end_atoms']}
              and s.quantum_options['neb']['endpoint_sha256']==endpoint_hash and core.sha256(endpoint_path)==endpoint_hash)
        p.history.move(-1);check('undo remaps all scan axes and NEB endpoint rows back with the complete electronic draft',
              p.history.capture()==old_document and s.quantum_options==old_options and s.quantum_draft()==old_draft)
        p.history.move(1);check('redo restores the exact remapped document and quantum draft',p.history.capture()==new_document and s.quantum_draft()==new_draft)
        saved=s.save_document(out/'reordered-scan-neb.molcpmpass.json');saved_hash=core.sha256(saved);build('O');p.history.mark_saved();s.open_document(saved);wait(idle)
        check('portable scan/NEB reopen preserves all bound settings and the original immutable endpoint',
              s.quantum_draft()==new_draft and p.chemical_graph['atom_ids']==expected and core.sha256(saved)==saved_hash and core.sha256(endpoint_path)==endpoint_hash)
        # Invalid draft definitions must refuse both forward adoption and undo atomically.
        valid=copy.deepcopy(s.quantum_options);s.quantum_options['scan_atom_ids'][0].reverse();bad=copy.deepcopy(s.quantum_options)
        before=copy.deepcopy(p.history.capture());position=p.history.position;count=len(notices);g.refresh_order();QTest.mouseClick(g.order_reverse,Qt.LeftButton);apply()
        check('an inconsistent scan draft refuses actual reordered-result adoption without losing its settings',
              p.history.capture()==before and p.history.position==position and s.quantum_options==bad and len(notices)==count+1 and'原子编号'in notices[-1])
        # Restore a real undo target first, then make the current draft invalid.
        s.quantum_options=valid;QTest.mouseClick(g.order_reset,Qt.LeftButton);QTest.mouseClick(g.order_reverse,Qt.LeftButton);apply()
        s.quantum_options['scan_atom_ids'][0].reverse();bad=copy.deepcopy(s.quantum_options);before=copy.deepcopy(p.history.capture());position=p.history.position;count=len(notices)
        p.history.move(-1)
        check('an inconsistent draft also blocks undo before any document or settings mutation',
              p.history.capture()==before and p.history.position==position and s.quantum_options==bad and len(notices)==count+1)
        s.quantum_options=copy.deepcopy(new_options)
        # Rebind to the current order from the last valid source before the source-change control.
        from czy_workbench.molecular_quantum import remap_quantum_atom_order
        s.quantum_options=remap_quantum_atom_order(new_options,expected,p.chemical_graph)
        g.refresh_order();QTest.mouseClick(g.order_reverse,Qt.LeftButton);before=copy.deepcopy(p.history.capture());position=p.history.position;count=len(notices)
        delay[0]=True;QTest.mouseClick(g.order_apply,Qt.LeftButton);wait(started.is_set,5)
        old=p.model.atoms[0].qm;p.model.setData(p.model.index(0,0),Qt.Unchecked if old else Qt.Checked,Qt.CheckStateRole)
        edited=copy.deepcopy(p.history.capture());release.set();wait(idle);delay[0]=False
        check('a source edit during the actual reorder request discards its stale result and keeps the real edit',
              edited!=before and p.history.capture()==edited and p.history.position==position+1 and len(notices)==count+1 and'未采用过期'in notices[-1])
        created=core.chemical_request('model_coordination',action='create',element='Fe',charge=3,geometry='octahedral',position=[0.,0.,0.],
            slots=[dict(bond='in',length=2.,occupant_id=None)for _ in range(6)])
        created=core.chemical_request('model_coordination',molblock=created['molblock'],atom_ids=created['atom_ids'],coordinates=[[a[k]for k in('x','y','z')]for a in created['atoms']],
            layout2d=created['layout2d'],geometry_centers=created['geometry_centers'],action='attach',center_id=created['atom_ids'][0],site=0,length=2.,attachment=dict(type='atom',element='N',charge=0))
        s.commit(created);wait(idle);center_id=created['atom_ids'][0];s.select_atom_ids([center_id]);s.freeze(True)
        p.model.setData(p.model.index(0,0),Qt.Checked,Qt.CheckStateRole);source=atoms_by_id();centers=copy.deepcopy(p.chemical_graph['geometry_centers']);ports=port_descriptors(p.chemical_graph)
        constraints=[dict(kind='B',atom_ids=created['atom_ids'][:2],target=math.dist(*points()[:2]))];p.chemical_graph['internal_constraints']=constraints;p.model.geometryChanged.emit()
        g.refresh_order();QTest.mouseClick(g.order_reverse,Qt.LeftButton);apply()
        check('native dative/open-site reorder preserves frozen/QM nuclei, bond constraint, center frame, slots and all virtual ports',
              atoms_by_id()==source and p.chemical_graph['geometry_centers']==centers and port_descriptors(p.chemical_graph)==ports
              and p.chemical_graph['internal_constraints']==constraints and p.chemical_graph['frozen_atom_ids']==[center_id])
        # The graph/model API accepts500 nuclei, independently of the old300-atom graph editor.
        bulk_ids=['bulk-'+str(i)for i in range(500)];bulk_points=[[float(2*(i%10)),float(2*((i//10)%10)),float(2*(i//100))]for i in range(500)]
        block='Native atom-order limit\n  CZY           3D\n\n500  0  0  0  0  0  0  0  0  0999 V2000\n'
        for x,y,z in bulk_points:block+=f'{x:10.4f}{y:10.4f}{z:10.4f} He  0  0  0  0  0  0  0  0  0  0  0  0\n'
        block+='M  END\n';bulk=core.chemical_request('model_info',molblock=block,atom_ids=bulk_ids,coordinates=bulk_points,no_implicit_hydrogens=[True]*500)
        s.commit(bulk);wait(idle);g.refresh_order();source=atoms_by_id();before=copy.deepcopy(p.history.capture());position=p.history.position
        QTest.mouseClick(g.order_reverse,Qt.LeftButton)
        check('the actual500-nucleus compact table previews every stable ID without changing the source',
              g.order_table.rowCount()==500 and g.order_pending==bulk_ids[::-1]and p.history.capture()==before and g.order_table.horizontalScrollBar().maximum()==0)
        apply();pump(.08)
        row=g.order_table.currentRow();visible=g.order_table.visualRect(g.order_table.model().index(row,0))
        check('the actual500-nucleus order applies in one edit with every per-ID datum intact and the selected row fully visible',
              p.history.position==position+1 and p.chemical_graph['atom_ids']==bulk_ids[::-1]and atoms_by_id()==source
              and row>=0 and g.order_table.viewport().rect().contains(visible))
        g.grab().save(str(out/'atom-order-500.png'))
        malformed=json.loads(reordered.read_text());malformed['molecule']['coordinate_provenance']['last_change']['old_to_new_index'][0]=[]
        path=out/'malformed-order.molcpmpass.json';core.atomic_json(path,malformed);p.history.mark_saved();s.open_document(path);wait(idle);g.refresh_order()
        check('malformed historical numbering metadata cannot crash the real portable-document inspector',
              g.order_report.toPlainText()=='原子重排记录不完整'and core.sha256(reordered)==reordered_hash)
        check('all original molecular, endpoint and calculation-source files remain byte-identical',
              core.sha256(archive)==digest and core.sha256(reordered)==reordered_hash and core.sha256(endpoint_path)==endpoint_hash
              and all(core.sha256(path)==h for path,h in source_files.items()))
        result['atom_order']=dict(actual_geometry_requests=len(records),source_archive=str(archive),reordered_archive=str(reordered),
            scan_neb_archive=str(saved),endpoint_archive=str(endpoint_path),NEB_or_scan_computation_performed=False,scientific_acceptance=False)
    finally:release.set();core.chemical_request=original


try:
    if args.atom_order:run_atom_order_workflow()
    elif args.improper_transforms:run_improper_workflow()
    elif args.coordinate_frames:run_coordinate_frame_workflow()
    elif args.viewport_source:run_viewport_workflow()
    else:run_standard_workflow()
    result['notices']=notices
except BaseException:result['errors'].append(traceback.format_exc())
finally:
    result['notices']=notices
    if wb.controller.busy():wb.controller.stop();wait(lambda:not wb.controller.busy())
    wait(lambda:not wb.pending);w.grab().save(str(out/'last-state.png'));p.history.mark_saved()
    core.atomic_json(out/'result.json',result);print(json.dumps(result,ensure_ascii=False));w.close();app.processEvents()
raise SystemExit(bool(result['errors']))
