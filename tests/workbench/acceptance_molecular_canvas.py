"""Physical mouse/keyboard, small-screen layout and cancellation acceptance."""
import argparse,copy,json,math,os,sys,threading,time,traceback,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True)
parser.add_argument('--viewport-source',nargs=2,metavar=('SMALL_ARCHIVE','LARGE_ARCHIVE'),
                    help='Reuse two retained archives for display-only load ordering, resize and camera checks')
parser.add_argument('--coordinate-frames',action='store_true',help='Exercise the actual center, principal-axis and matrix controls')
parser.add_argument('--improper-transforms',action='store_true',help='Exercise explicit mirror and inversion with source-bound stereo and history')
parser.add_argument('--atom-order',action='store_true',help='Exercise source-bound atom order and scan/NEB draft mapping')
parser.add_argument('--crop-history',action='store_true',help='Exercise actual crop owner and full electronic checkpoints before native crop UI exposure')
parser.add_argument('--crop-interface',action='store_true',help='Exercise physical Cartesian crop bounds, typed cut policies, candidate review and portable history')
parser.add_argument('--crop-custody',action='store_true',help='Probe bounded-history source custody and atomic refusal after an actual adoption/refresh fault')
parser.add_argument('--save-export-contract',action='store_true',help='Probe frozen and electronic-state custody through actual geometry exports and complete document reopen')
parser.add_argument('--save-snapshot',action='store_true',help='Probe actual complete-save snapshot consistency while a queued state update arrives during destination selection')
parser.add_argument('--persistence-boundaries',action='store_true',help='Probe unparsed, large-MD and periodic persistence boundaries and actual coordinate/index pairing')
args=parser.parse_args()
if sum(bool(v) for v in (args.viewport_source,args.coordinate_frames,args.improper_transforms,args.atom_order,args.crop_history,args.crop_interface,args.crop_custody,args.save_export_contract,args.save_snapshot,args.persistence_boundaries))>1:parser.error('Choose one native workflow')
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
result={'checks':[],'errors':[],'input_scope':'Actual Qt widgets/Chromium and QTest mouse/key events with explicit Qt application focus; external compositor/hardware/platform acceptance remains open.'}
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
    app.processEvents();app.setActiveWindow(w);wait(w.isActiveWindow,2)
    s.canvas.setFocus();pump(.03);assert s.canvas.hasFocus(),'The physical group gesture requires real canvas focus'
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
    s.drag_mode.setCurrentIndex(10);target,end,_=start_layout_drag(1)
    def focus_observation():
        focus=app.focusWidget()
        return dict(focus_class=type(focus).__name__ if focus else None,canvas_focus=s.canvas.hasFocus(),table_focus=p.table.hasFocus(),window_active=w.isActiveWindow(),canvas_visible=s.canvas.isVisible(),table_visible=p.table.isVisible(),table_enabled=p.table.isEnabled(),pending=len(wb.pending),press=s.canvas.press is not None,group_press=bool(s.canvas.press and "group_ids"in s.canvas.press),preview=s.canvas.group_layout is not None,painted=drawn_centers(),history_position=p.history.position,layout=copy.deepcopy(p.chemical_graph['layout2d']))
    observations=dict(before=focus_observation());p.table.setFocus();pump(.08);observations['after_focus']=focus_observation()
    QTest.mouseRelease(target,Qt.LeftButton,Qt.NoModifier,end);pump(.1);observations['after_release']=focus_observation()
    core.atomic_json(out/'group-focus-observation.json',observations)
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


def run_crop_history_workflow():
    from czy_workbench.molecular_fragments import encode_crop_history,decode_crop_history
    wait(lambda:len(wb.settings.results)==9 and idle())
    python=core.executable(core.configuration()['chemical_python'])
    source=json.loads(subprocess.check_output([python,'-B','-c',
        'import json;from tests.workbench.test_selection_transform import CartesianCrop;print(json.dumps(CartesianCrop.ethane()))'],cwd=ROOT,text=True))
    core.atomic_json(out/'analytical-ethane-source.json',source)
    p.accept_molecule(source,reset_history=True);wait(lambda:js('window.loaded===true')is True)
    s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
    s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1');s.threads.setValue(2)
    s.start_quantum();wait(idle,180);assert s.external_result and s.external_result['scf_converged'],notices
    calculated=copy.deepcopy(s.external_result);calculated_hash=core.sha256(calculated['source'])
    ids=p.chemical_graph['atom_ids'];points=[[a.x,a.y,a.z]for a in p.model.atoms]
    s.engine.setCurrentIndex(s.engine.findData('cp2k'));s.quantum_task.setCurrentIndex(s.quantum_task.findData('scan'))
    s.total_charge.setText('0');s.multiplicity.setText('1');s.quantum_max_steps.setValue(1987)
    s.quantum_options=dict(run_time_limit_minutes=90,dft_grid_level=3,solvent=dict(model='ddCOSMO',epsilon=78.3553),
        scan=dict(kind='B',atom_indices=[0,1],values=[1.54,1.6]),scan_atom_ids=ids[:2],
        neb=dict(end_atoms=[dict(atom_id=i,element=a.element,x=a.x,y=a.y,z=a.z,isotope=0)for i,a in zip(ids,p.model.atoms)],
            endpoint_source=dict(path=calculated['source'],sha256=calculated_hash)))
    p.chemical_graph['frozen_atom_ids']=ids[:1];p.model.geometryChanged.emit()
    original_archive=s.save_document(out/'crop-origin.molcpmpass.json');original_hash=core.sha256(original_archive)
    p.history.reset();before=p.history.capture();draft=copy.deepcopy(s.quantum_draft());position=p.history.position
    calls=out/'geometry-calls';calls.mkdir();original=core.chemical_request;records=[]
    hold=[False];started=threading.Event();release=threading.Event()
    hold_document=[False];document_started=threading.Event();document_release=threading.Event()
    def audited(operation,**kwargs):
        if operation=='model_document'and hold_document[0]:
            document_started.set();assert document_release.wait(10),'Pending document was not released'
        if operation!='model_geometry':return original(operation,**kwargs)
        number=len(records)+1;records.append(number);request=dict(operation=operation,**kwargs)
        core.atomic_json(calls/f'{number:03d}-request.json',request)
        if hold[0]and kwargs.get('structure_transform',{}).get('phase')=='apply':
            started.set();assert release.wait(10),'Pending crop was not released'
        value=original(operation,**kwargs);core.atomic_json(calls/f'{number:03d}-response.json',value);return value
    def prepare(minimum=None,maximum=None,actions=None):
        request=s.current_request('model_info');request['operation']='model_geometry'
        request['structure_transform']=dict(mode='crop',phase='preview',minimum=minimum or[-10.]*3,
            maximum=maximum or[0.,10.,10.],boundary_actions=actions if actions is not None else[dict(port=0,action='cap_hydrogen',length_angstrom=1.09,qm=True)])
        value=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})
        preview=value['crop_preview'];assert preview['ready'],preview.get('candidate_error')
        request['structure_transform'].update(phase='apply',preview_digest=preview['preview_digest'])
        return request,preview
    core.chemical_request=audited
    try:
        request,preview=prepare();check('real crop preview leaves structure, settings and history untouched',p.history.capture()==before and s.quantum_draft()==draft and p.history.position==position)
        s.quick_request(request);wait(idle);after=p.history.capture();after_draft=s.quantum_draft()
        cap=preview['caps'][0];cap_index=p.chemical_graph['atom_ids'].index(cap['atom_id'])
        expected=copy.deepcopy(draft);expected['charge_text']='';expected['multiplicity_text']=''
        for key in ('scan','scan_atom_ids','neb'):expected['options'].pop(key)
        check('owner crop is exactly one transaction with the actual reviewed candidate and explicit cap QM',
            p.history.position==position+1 and p.model.atoms[cap_index].qm and len(p.model.atoms)==5
            and {k:v for k,v in p.chemical_graph.items()if k not in ('geometry_edit','coordinate_provenance')}==preview['candidate'])
        check('removing atoms clears charge, spin, scan and NEB while preserving nonpositional choices',after_draft==expected and s.quantum_bundle is None and not s.quantum_preview.toPlainText())
        check('old real HF result and its immutable source stay historical after crop',s.external_result==calculated and core.sha256(calculated['source'])==calculated_hash and '当前分子已修改'in s.quantum_summary.toPlainText())
        p.history.move(-1)
        check('Undo restores the exact original structure and every electronic draft field',p.history.capture()==before and s.quantum_draft()==draft)
        p.history.move(1)
        check('Redo restores the exact cropped structure and invalidated draft',p.history.capture()==after and s.quantum_draft()==after_draft and p.model.atoms[cap_index].qm)
        s.engine.setCurrentIndex(s.engine.findData('orca'));s.quantum_method.setText('custom-method');s.basis.setText('custom-basis')
        s.total_charge.setText('-');s.multiplicity.setText(' ');s.threads.setValue(3);s.quantum_max_steps.setValue(17)
        s.quantum_options=dict(run_time_limit_minutes=123,scan=dict(kind='B',atom_indices=[0,1],values=[1.,1.1]),scan_atom_ids=p.chemical_graph['atom_ids'][:2])
        revised=s.quantum_draft();stamp=s.stamp();p.history.move(-1)
        check('checkpoint restoration does not confuse changed engine defaults with original method and basis',s.quantum_draft()==draft and p.history.capture()==before)
        p.history.move(1)
        check('leaving a checkpoint retains later unfinished text and changed settings for redo',s.quantum_draft()==revised and p.history.capture()==after and s.stamp()[1]==stamp[1])
        crop_archive=s.save_document(out/'cropped-current.molcpmpass.json');crop_hash=core.sha256(crop_archive)
        p.history.mark_saved();s.open_document(crop_archive);wait(idle)
        check('portable reopen restores all current electronic draft fields including unfinished text',s.quantum_draft()==revised and p.chemical_graph['atom_ids']==after['chemical_graph']['atom_ids'] and [a.qm for a in p.model.atoms]==[a['qm']for a in after['atoms']])
        opened=p.history.capture();opened_draft=s.quantum_draft();p.history.move(-1)
        check('reopened archive can Undo to the exact original structure and full original electronic draft',p.history.capture()==before and s.quantum_draft()==draft)
        p.history.move(1)
        check('reopened archive Redo restores the complete cropped state and later edited draft',p.history.capture()==opened and s.quantum_draft()==opened_draft)
        p.history.move(-1);redo_archive=s.save_document(out/'crop-with-redo.molcpmpass.json');p.history.mark_saved();s.open_document(redo_archive);wait(idle)
        check('saving before a crop retains its redo position after reopen',p.history.position==0 and len(p.history.entries)==2 and s.quantum_draft()==draft)
        portable_origin=p.history.capture()
        p.history.move(1)
        check('portable redo includes later electronic edits',s.quantum_draft()==revised and p.chemical_graph['atom_ids']==after['chemical_graph']['atom_ids'])
        order=s.current_request('model_info');order['operation']='model_geometry';order['structure_transform']=dict(mode='reorder',atom_ids=list(reversed(p.chemical_graph['atom_ids'])))
        prior_order=list(p.chemical_graph['atom_ids']);prior_position=p.history.position;prior_count=len(p.history.entries);prior_capture=p.history.capture();prior_draft=s.quantum_draft();notice_count=len(notices)
        s.quick_request(order);wait(idle)
        check('an unsupported scan draft explicitly refuses reorder without changing source settings or history',
            p.history.capture()==prior_capture and s.quantum_draft()==prior_draft and p.history.position==prior_position
            and len(p.history.entries)==prior_count and len(notices)==notice_count+1 and '扫描坐标含未知字段'in notices[-1])
        # Canonical scan dimensions are required for an actual positional remap; keep the earlier passive invalid-draft archive unchanged.
        valid_options=copy.deepcopy(s.quantum_options);valid_options['scan']=dict(kind='B',atom_indices=[0,1],start=1.,stop=1.1,points=2)
        s.quantum_options=valid_options;notice_count=len(notices)
        s.quick_request(order);wait(idle);reordered=p.history.capture();reordered_draft=s.quantum_draft()
        check('interleaved reorder is actually adopted with reversed identities one new entry and no refusal',
            p.chemical_graph['atom_ids']==list(reversed(prior_order)) and p.history.position==prior_position+1
            and len(p.history.entries)==prior_count+1 and len(notices)==notice_count
            and s.quantum_options['scan']['atom_indices']==[p.chemical_graph['atom_ids'].index(i)for i in valid_options['scan_atom_ids']])
        second,second_preview=prepare();s.quick_request(second);wait(idle);second_state=p.history.capture();second_draft=s.quantum_draft()
        twice=s.save_document(out/'two-crops-and-reorder.molcpmpass.json');twice_hash=core.sha256(twice);p.history.mark_saved();s.open_document(twice);wait(idle)
        check('the reopened two-crop archive contains a real separate reorder checkpoint',len(p.history.entries)==4 and p.history.position==3
            and p.history.entries[2][1]['chemical_graph']['atom_ids']==list(reversed(prior_order)))
        p.history.move(-1)
        check('multiple crops preserve the interleaved exact reordered source and settings after reopening',p.history.capture()==reordered and s.quantum_draft()==reordered_draft)
        p.history.move(-1);p.history.move(-1)
        check('all retained crop history can return to the opened original source',p.history.capture()==portable_origin and s.quantum_draft()==draft)
        p.history.move(1);p.history.move(1);p.history.move(1)
        check('the complete retained redo chain returns to the second crop',p.chemical_graph==second_state['chemical_graph'] and s.quantum_draft()==second_draft and core.sha256(twice)==twice_hash)
        p.history.mark_saved();s.open_document(crop_archive);wait(idle)
        current=p.history.capture();current_draft=s.quantum_draft();current_position=p.history.position
        for field,value in [('engine','missing'),('task','missing'),('threads',True),('options',[]),('unexpected',0)]:
            malformed=json.loads(crop_archive.read_text());malformed['quantum'][field]=value
            path=out/('invalid-'+field+'.molcpmpass.json');core.atomic_json(path,malformed)
            check('invalid archived '+field+' refuses before document replacement',s.open_document(path)is False and p.history.capture()==current and s.quantum_draft()==current_draft and p.history.position==current_position)
        malformed=json.loads(crop_archive.read_text());table=decode_crop_history(malformed['crop_history']);table['states'][0]['chemical_graph']['properties']['formula']='tampered';malformed['crop_history']=encode_crop_history(table)
        path=out/'invalid-history-graph.molcpmpass.json';core.atomic_json(path,malformed);p.history.mark_saved();s.open_document(path);wait(idle)
        check('a tampered historical molecular graph refuses before replacing any live state',p.history.capture()==current and s.quantum_draft()==current_draft and p.history.position==current_position)
        hold_document[0]=True;document_started.clear();document_release.clear();p.history.mark_saved();s.open_document(crop_archive);wait(document_started.is_set,5)
        s.total_charge.setText('3');document_release.set();wait(idle);hold_document[0]=False
        check('an actual delayed document read refuses newly edited quantum settings',p.history.capture()==current and s.total_charge.text()=='3'and '计算设置已变化'in notices[-1])
        s.restore_quantum_draft(current_draft)
        baseline_atoms=copy.deepcopy(current['atoms']);p.model.atoms[0].name+='-later-edit';p.model.geometryChanged.emit()
        ordinary_state=p.history.capture();ordinary_draft=copy.deepcopy(current_draft)
        ordinary_draft.update(engine='pyscf',task='sp',charge_text='-',multiplicity_text=' ',method='user-method-after-edit',basis='user-basis-after-edit',threads=4,max_steps=19,options=dict(run_time_limit_minutes=74))
        s.restore_quantum_draft(ordinary_draft);p.history.move(-1)
        check('Undo from a later ordinary edit restores the cropped checkpoint and its complete draft',
            [vars(a)for a in p.model.atoms]==baseline_atoms and s.quantum_draft()==current_draft)
        p.history.move(1)
        check('Redo retains every later electronic draft field after leaving a noncheckpoint edit',
            p.history.capture()==ordinary_state and s.quantum_draft()==ordinary_draft)
        ordinary_archive=s.save_document(out/'crop-ordinary-electronic-draft.molcpmpass.json');p.history.mark_saved();s.open_document(ordinary_archive);wait(idle)
        p.history.move(-1);p.history.move(1)
        check('later ordinary edit electronic drafts survive actual portable save reopen Undo and Redo',
            [vars(a)for a in p.model.atoms]==ordinary_state['atoms']and s.quantum_draft()==ordinary_draft)
        p.history.mark_saved();s.open_document(original_archive);wait(idle);p.history.reset()
        request,preview=prepare();applied=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})
        for kind in ('candidate','qm'):
            changed=copy.deepcopy(applied)
            if kind=='candidate':changed['atoms'][-1]['x']+=.001
            else:changed['geometry_edit']['preview']['caps'][0]['qm']=False
            saved=p.history.capture();settings=s.quantum_draft();position=p.history.position
            check('altered '+kind+' receipt refuses atomically before any history entry',s.commit(changed)is False and p.history.capture()==saved and s.quantum_draft()==settings and p.history.position==position)
        p.model.atoms[0].name='changed-after-preview';p.model.geometryChanged.emit();saved=p.history.capture();position=p.history.position;settings=s.quantum_draft()
        check('stale source receipt refuses rather than replacing later labels',s.commit(copy.deepcopy(applied))is False and p.history.capture()==saved and s.quantum_draft()==settings and p.history.position==position)
        request,preview=prepare(minimum=[-100.]*3,maximum=[100.]*3,actions=[])
        no_op=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})
        check('whole-source crop is a real no-op without clearing settings or adding undo',s.commit(no_op)is True and p.history.capture()==saved and p.history.position==position and s.quantum_draft()==settings)
        request,preview=prepare();hold[0]=True;s.quick_request(request);wait(started.is_set,5)
        s.total_charge.setText('2');release.set();wait(idle);hold[0]=False
        check('an actual delayed crop refuses changed electronic settings before adopting its result',
            p.history.capture()==saved and p.history.position==position and s.total_charge.text()=='2'and '计算设置已变化'in notices[-1])
        settings=s.quantum_draft()
        oversized=copy.deepcopy(applied);oversized['coordinate_provenance']['capacity_control']='x'*(32*1024*1024)
        try:p.history.check_crop_capacity(oversized,settings,settings)
        except ValueError:rejected=True
        else:rejected=False
        check('full before/after byte-budget overflow refuses without mutating current history',rejected and p.history.capture()==saved and p.history.position==position)
        del oversized
        large=json.loads(subprocess.check_output([python,'-B','-c','import json;from tests.workbench.test_selection_transform import PortableCropDocument;print(json.dumps(PortableCropDocument().capacity_document()))'],cwd=ROOT,text=True))
        large_archive=out/'capacity500-crop.molcpmpass.json';core.atomic_json(large_archive,large);p.history.mark_saved();s.open_document(large_archive);wait(idle)
        check('a real500source crop archive opens its251nucleus current state',len(p.model.atoms)==251 and all(a.element=='He'for a in p.model.atoms))
        p.history.move(-1);check('portable Undo restores all500 stable source identities',len(p.model.atoms)==500 and p.chemical_graph['atom_ids']==['history-capacity-'+str(n)for n in range(500)])
        p.history.move(1)
        for _ in range(46):p.model.atoms[0].qm=not p.model.atoms[0].qm;p.model.geometryChanged.emit()
        retained=len(p.history.entries);long_archive=s.save_document(out/'capacity500-long-history.molcpmpass.json');long_hash=core.sha256(long_archive)
        p.history.mark_saved();s.open_document(long_archive);wait(idle)
        check('the actual bounded500source history is saved and reopened completely within the archive limit',
            retained==48 and len(p.history.entries)==48 and p.history.position==47 and long_archive.stat().st_size<16*1024*1024)
        for _ in range(47):p.history.move(-1)
        check('the compressed48state native history restores its complete500nucleus origin',len(p.model.atoms)==500 and s.total_charge.text()=='0'and s.multiplicity.text()=='1')
        for _ in range(47):p.history.move(1)
        check('all retained native redo steps survive compression without changing the archive',len(p.model.atoms)==251 and p.history.position==47 and core.sha256(long_archive)==long_hash)
        small=s.quantum_draft()
        import hashlib,base64
        incompressible=base64.b64encode(hashlib.shake_256(b'archive-capacity-fixture').digest(7*1024*1024)).decode('ascii')
        s.quantum_options=dict(fields=dict(note=incompressible));history_overflow=out/'must-not-create-history-overflow.molcpmpass.json'
        s.save_document(history_overflow)
        check('the complete retained-history byte limit refuses without dropping older states',not history_overflow.exists()and len(p.history.entries)==48 and p.history.position==47 and '32 MiB'in notices[-1])
        s.restore_quantum_draft(small);p.history.mark_saved();s.open_document(large_archive);wait(idle)
        small=s.quantum_draft();s.quantum_options=dict(fields=dict(note=incompressible))
        oversized_archive=out/'must-not-create-oversized.molcpmpass.json';position=p.history.position;capture=p.history.capture();s.save_document(oversized_archive)
        check('full serialized archive overflow creates no file and preserves the live dirty document',not oversized_archive.exists()and p.history.capture()==capture and p.history.position==position and p.history.dirty and '16 MiB'in notices[-1])
        s.restore_quantum_draft(small)
        check('all saved originals and real calculated source bytes remain unchanged',core.sha256(original_archive)==original_hash and core.sha256(crop_archive)==crop_hash and core.sha256(calculated['source'])==calculated_hash and s.external_result==calculated)
        result['crop_history']=dict(actual_geometry_requests=len(records),source_archive=str(original_archive),cropped_archive=str(crop_archive),scientific_acceptance=False,native_crop_UI_exposed=False,portable_origin_undo_pending=False)
    finally:release.set();document_release.set();core.chemical_request=original


def run_crop_interface_workflow():
    from czy_workbench.molecular_fragments import decode_crop_history
    wait(lambda:len(wb.settings.results)==9 and idle())
    python=core.executable(core.configuration()['chemical_python'])
    source=json.loads(subprocess.check_output([python,'-B','-c',
        'import json;from tests.workbench.test_selection_transform import CartesianCrop;print(json.dumps(CartesianCrop.ethane()))'],cwd=ROOT,text=True))
    ids=source['atom_ids'];source['frozen_atom_ids']=ids[:2]
    source['internal_constraints']=[dict(kind='B',atom_ids=ids[:2],target=1.54),dict(kind='B',atom_ids=[ids[0],ids[2]],target=1.09)]
    p.accept_molecule(source,reset_history=True);wait(lambda:js('window.loaded===true')is True)
    s.total_charge.setText('0');s.multiplicity.setText('1');s.quantum_options=dict(run_time_limit_minutes=91)
    p.history.reset();before=p.history.capture();draft=s.quantum_draft();position=p.history.position
    s.show_geometry_tools(tab=3);g=s.geometry_dialog
    observations=[]
    def observe(stage,widget=None):
        def describe(value):
            return None if value is None else dict(kind=type(value).__name__,visible=value.isVisible(),is_dialog=value is g,is_owner=value is w)
        ancestors=[];ancestor=g.parentWidget()
        while ancestor is not None:
            ancestors.append(describe(ancestor));ancestor=ancestor.parentWidget()
        value=dict(stage=stage,dialog_visible=g.isVisible(),dialog_hidden=g.isHidden(),dialog_active=g.isActiveWindow(),dialog_result=g.result(),modality=int(g.windowModality().value),ancestors=ancestors,active=describe(app.activeWindow()),modal=describe(app.activeModalWidget()),popup=describe(app.activePopupWidget()),focus=describe(app.focusWidget()),tab=g.tabs.currentIndex(),busy=g.crop_busy,prepared=g.crop_prepared is not None,binding_current=g.crop_binding==g.crop_identity()if g.crop_binding is not None else False)
        if widget is not None:value['control']=dict(kind=type(widget).__name__,text=widget.text()if hasattr(widget,'text')else'',visible=widget.isVisible(),enabled=widget.isEnabled(),focused=widget.hasFocus())
        observations.append(value);core.atomic_json(out/'dialog-lifecycle.json',observations)
    def focus_control(widget):
        app.processEvents();app.setActiveWindow(g);g.crop_scroll.ensureWidgetVisible(widget);widget.setFocus();pump(.03)
        if not g.isActiveWindow()or not widget.hasFocus():observe('key-focus-precondition',widget)
        assert g.isActiveWindow()and widget.hasFocus(),'The Qt key event requires a focused dialog control'
    def key(widget,value,modifiers=Qt.NoModifier):
        focus_control(widget);QTest.keyClick(widget,value,modifiers);pump(.04)
    def click(button):
        g.crop_scroll.ensureWidgetVisible(button);pump(.04)
        point=QPoint(10,button.height()//2)if button is g.crop_ack else button.rect().center()
        visible=g.isVisible()and button.isVisible()and button.isEnabled()and g.crop_scroll.viewport().rect().contains(button.mapTo(g.crop_scroll.viewport(),point))
        if not visible:observe('mouse-target-precondition',button)
        assert visible,'The mouse target must be visible and enabled inside the scroll viewport'
        QTest.mouseClick(button,Qt.LeftButton,pos=point);pump(.04)
    def preview():click(g.crop_preview_button);wait(idle);wait(lambda:not g.crop_busy)
    def ack():click(g.crop_ack);assert g.crop_ack.isChecked()
    def left_bounds():
        s.select_atom_ids([ids[0],*ids[2:5]]);click(g.crop_selection)
    def ready_cap():
        cut,combo,length,qm=g.crop_fields[0];combo.setCurrentIndex(combo.findData('cap_hydrogen'));length.setText('1.09');qm.setCurrentIndex(qm.findData(True));preview()
        assert g.crop_prepared is not None,(g.crop_status.text(),notices)
    points=[[a.x,a.y,a.z]for a in p.model.atoms]
    click(g.crop_all)
    check('whole-source bounds retain full binary coordinate precision',all(float(g.crop_minimum[k].text())==min(v[k]for v in points)and float(g.crop_maximum[k].text())==max(v[k]for v in points)for k in range(3)))
    left_bounds();preview()
    check('selection bounds are inclusive and do not add atoms or terminal hydrogens',g.crop_preview['kept_atom_ids']==[ids[0],*ids[2:5]]and p.history.capture()==before and s.quantum_draft()==draft)
    check('unresolved cut exposes full frozen QM and lost-constraint impacts without Apply',len(g.crop_fields)==1 and not g.crop_apply.isEnabled()and len(g.crop_preview['lost_constraints'])==1 and g.crop_preview['removed_frozen_atom_ids']==ids[1:2]and g.crop_preview['removed_qm_atom_ids']==ids[1:2])
    cut,combo,length,qm=g.crop_fields[0];combo.setCurrentIndex(combo.findData('cap_hydrogen'));length.setText('1.09');preview()
    core.atomic_json(out/'qm-choice-observation.json',dict(status=g.crop_status.text(),enabled=g.crop_preview_button.isEnabled(),busy=g.crop_busy,pending=len(wb.pending),qm=qm.currentData(),action=combo.currentData(),prepared=g.crop_prepared is not None,same_source=p.history.capture()==before,notices=notices));g.grab().save(str(out/'qm-choice.png'))
    check('new H needs an explicit QM decision before candidate creation',g.crop_prepared is None and 'QM'in g.crop_status.text()and p.history.capture()==before)
    qm.setCurrentIndex(qm.findData(True));preview()
    check('the actual checked candidate remains read-only until acknowledgement',g.crop_prepared is not None and not g.crop_apply.isEnabled()and len(g.crop_canvas.draw_data[0]['atoms'])==5 and p.history.capture()==before and s.quantum_draft()==draft and p.history.position==position)
    wait(lambda:js('Boolean(window.cropPreview&&window.cropPreview.component)')is True,15)
    rendered=json.loads(js('JSON.stringify(window.cropPreview.component.structure.atomStore.count)'))
    check('the main native viewer renders the actual five-nucleus candidate and highlighted new H',rendered==5 and js('window.cropPreview.component.reprList.some(r=>r.name==="crop-caps")')is True and js('window.modelComponent.structure.atomCount')==8)
    QTest.mouseClick(g.tabs.tabBar(),Qt.LeftButton,pos=g.tabs.tabBar().tabRect(1).center());pump(.06)
    check('switching to another geometry tool cancels the crop view and restores the unchanged original',g.crop_prepared is None and js('window.cropPreview===null')is True and p.history.capture()==before and s.quantum_draft()==draft)
    QTest.mouseClick(g.tabs.tabBar(),Qt.LeftButton,pos=g.tabs.tabBar().tabRect(3).center());preview();wait(lambda:js('Boolean(window.cropPreview&&window.cropPreview.component)')is True,15)
    g.crop_scroll.ensureWidgetVisible(g.crop_canvas);pump(.06);g.grab().save(str(out/'native-candidate-2d.png'));w.grab().save(str(out/'native-candidate-3d.png'));QTest.mouseClick(g.crop_canvas.viewport(),Qt.LeftButton,pos=g.crop_canvas.viewport().rect().center());QTest.keyClick(g.crop_canvas,Qt.Key_Delete)
    check('candidate mouse and Delete gestures cannot edit the live document',p.history.capture()==before and s.quantum_draft()==draft)
    ack();check('review acknowledgement enables only the current ready candidate',g.crop_apply.isEnabled())
    key(g.crop_minimum[0],Qt.Key_Return);pump(.1)
    check('plain Enter in a bound field never applies a crop',p.history.capture()==before and p.history.position==position)
    length.setText('1.10');pump(.1)
    check('changed cut controls clear acknowledgement Apply and the viewer overlay',not g.crop_ack.isChecked()and not g.crop_apply.isEnabled()and js('window.cropPreview===null')is True)
    length.setText('1.09');preview();prepared=copy.deepcopy(g.crop_prepared);ack();key(g.crop_apply,Qt.Key_Return,Qt.ControlModifier);wait(idle)
    after=p.history.capture();after_draft=s.quantum_draft()
    check('Ctrl Enter applies exactly one crop with preserved source labels and explicit cap QM',len(p.model.atoms)==5 and p.history.position==position+1 and after_draft['charge_text']==''and after_draft['multiplicity_text']==''and p.model.atoms[-1].qm)
    archive=s.save_document(out/'native-cropped.molcpmpass.json');assert archive,notices
    payload=json.loads(archive.read_text());history=decode_crop_history(payload['crop_history'])
    check('read-only prospective history and entire encoded byte count exactly match the real saved document',history==prepared['history']and archive.stat().st_size==prepared['archive_bytes'])
    focus_control(g.crop_preview_button)
    undo_observation=dict(before=dict(dialog_active=g.isActiveWindow(),owner_active=w.isActiveWindow(),focus_class=type(app.focusWidget()).__name__ if app.focusWidget() else None,button_focus=g.crop_preview_button.hasFocus(),button_visible=g.crop_preview_button.isVisible(),position=p.history.position))
    key(g.crop_preview_button,Qt.Key_Z,Qt.ControlModifier);pump(.06)
    undo_observation['after']=dict(position=p.history.position,same_structure=p.history.capture()==before,same_draft=s.quantum_draft()==draft,dialog_active=g.isActiveWindow(),button_focus=g.crop_preview_button.hasFocus())
    core.atomic_json(out/'crop-undo-observation.json',undo_observation)
    check('native crop Undo restores full original geometry labels and electronic settings',p.history.capture()==before and s.quantum_draft()==draft)
    key(g.crop_preview_button,Qt.Key_Z,Qt.ControlModifier|Qt.ShiftModifier);pump(.06);check('native crop Redo restores the exact reviewed current state',p.history.capture()==after and s.quantum_draft()==after_draft)
    p.history.mark_saved();s.open_document(archive);wait(idle);p.history.move(-1)
    check('saved native crop reopens with its exact original state and draft available through Undo',p.history.capture()==before and s.quantum_draft()==draft)
    click(g.crop_all);preview();ack();old_count=len(p.history.entries);old_position=p.history.position;click(g.crop_apply)
    check('whole-source native crop is a no-op with no settings invalidation or extra history',p.history.capture()==before and s.quantum_draft()==draft and len(p.history.entries)==old_count and p.history.position==old_position)
    left_bounds();preview();ready_cap();ack();s.total_charge.setText('2');pump(.05)
    check('editing charge invalidates an otherwise ready preview immediately',g.crop_prepared is None and not g.crop_ack.isChecked()and not g.crop_apply.isEnabled())
    s.restore_quantum_draft(draft);preview();ready_cap();s.quantum_options=dict(run_time_limit_minutes=92)
    check('advanced settings replacement invalidates the same preview without polling',g.crop_prepared is None and not g.crop_apply.isEnabled())
    s.restore_quantum_draft(draft)
    import base64,hashlib
    left_bounds();preview();ready_cap()
    for raw_size,expected_limit in ((3*1024*1024,'16 MiB'),(9*1024*1024,'32 MiB')):
        note=base64.b64encode(hashlib.shake_256(b'native-crop-preflight-capacity').digest(raw_size)).decode('ascii')
        s.quantum_options=dict(fields=dict(note=note));current=p.history.capture();count=len(p.history.entries);preview()
        core.atomic_json(out/('capacity-'+str(raw_size)+'.json'),dict(expected_limit=expected_limit,status=g.crop_status.text(),prepared=g.crop_prepared is not None,enabled=g.crop_apply.isEnabled(),same_source=p.history.capture()==current,same_history_count=len(p.history.entries)==count))
        check('native owner refuses prospective '+expected_limit+' overflow before enabling Apply',
            g.crop_prepared is None and not g.crop_apply.isEnabled()and expected_limit in g.crop_status.text()
            and p.history.capture()==current and len(p.history.entries)==count)
        s.restore_quantum_draft(draft)
    del note
    original=core.chemical_request;hold=[False];started=threading.Event();release=threading.Event()
    def delayed(operation,**kwargs):
        if hold[0]and operation=='model_geometry'and kwargs.get('structure_transform',{}).get('phase')=='preview':started.set();assert release.wait(10)
        return original(operation,**kwargs)
    core.chemical_request=delayed
    try:
        for change in ('controls','settings','source','hide'):
            hold[0]=True;started.clear();release.clear();click(g.crop_preview_button);wait(started.is_set,5)
            if change=='controls':g.crop_maximum[1].setText('9')
            elif change=='settings':s.total_charge.setText('3')
            elif change=='source':p.model.atoms[0].name='late-source-label';p.model.geometryChanged.emit()
            else:QTest.keyClick(g,Qt.Key_Escape)
            current=p.history.capture();settings=s.quantum_draft();release.set();wait(idle);hold[0]=False
            check('delayed native preview refuses later '+change,g.crop_prepared is None and p.history.capture()==current and s.quantum_draft()==settings)
            if not g.isVisible():s.show_geometry_tools(tab=3)
            observe('after-delayed-'+change)
    finally:release.set();core.chemical_request=original
    g.crop_minimum[0].setText('nan');preview();check('nonfinite bounds refuse without replacing the current source',g.crop_prepared is None and '10000'in g.crop_status.text())
    for f in g.crop_minimum:f.setText('9000')
    for f in g.crop_maximum:f.setText('9001')
    preview();check('an empty crop cannot delete the complete source',g.crop_preview['kept_atom_ids']==[]and g.crop_prepared is None and not g.crop_apply.isEnabled())
    open_source=copy.deepcopy(source);open_source['frozen_atom_ids']=[];open_source['internal_constraints']=[]
    p.accept_molecule(open_source,reset_history=True);wait(lambda:js('window.loaded===true')is True);click(g.crop_all);g.crop_maximum[0].setText('0');preview()
    cut,combo,length,qm=g.crop_fields[0];combo.setCurrentIndex(combo.findData('open'));preview()
    check('an uncapped cut needs an explicit atom charge and unpaired-electron count',g.crop_prepared is None and len(g.crop_states)==1)
    charge,radical=g.crop_states[ids[0]];charge.setText('0');radical.setText('1');preview()
    check('native open-state preview contains the actual declared methyl radical without an added cap',g.crop_prepared is not None and g.crop_prepared['result']['atom_properties'][0]['radical_electrons']==1 and not g.crop_preview['caps'])
    observe('open-state-ready',g.crop_ack)
    ack();click(g.crop_apply);check('native open-state Apply retains the explicit radical and all retained nuclei',len(p.model.atoms)==4 and p.chemical_graph['atom_properties'][0]['radical_electrons']==1)
    code="import json;from tests.workbench.test_geometry_sites import create,request;s=create('Fe','octahedral',['in']*6,charge=3);s=request(s,action='attach',center_id=s['atom_ids'][0],site=0,length=2.,attachment=dict(type='atom',element='N',charge=0));print(json.dumps(s))"
    metal=json.loads(subprocess.check_output([python,'-B','-c',code],cwd=ROOT,text=True));frame=copy.deepcopy(metal['geometry_centers'][0]['frame'])
    p.accept_molecule(metal,reset_history=True);wait(lambda:js('window.loaded===true')is True)
    for field in g.crop_minimum:field.setText('-.1')
    for field in g.crop_maximum:field.setText('.1')
    preview();cut,combo,length,qm=g.crop_fields[0]
    check('directed coordination cut exposes Detach and never offers ordinary H capping',cut['connection']['kind']=='dative'and combo.findData('detach')>=0 and combo.findData('cap_hydrogen')<0)
    combo.setCurrentIndex(combo.findData('detach'));charge,radical=g.crop_states[metal['atom_ids'][0]];charge.setText('3');radical.setText('1');preview()
    check('native detached metal preview preserves its proper frame and reports the vacated geometry site',g.crop_prepared is not None and g.crop_prepared['result']['geometry_centers'][0]['frame']==frame and len(g.crop_preview['geometry_center_changes'])==1 and '几何位点的前后变化'in g.crop_report.toPlainText())
    ack();click(g.crop_apply);check('native directed detach produces the reviewed explicit Fe state and vacant site',len(p.model.atoms)==1 and p.chemical_graph['formal_charges']==[3]and p.chemical_graph['geometry_centers'][0]['slots'][0]['occupant_id']is None)
    large=json.loads(subprocess.check_output([python,'-B','-c','import json;from tests.workbench.test_selection_transform import PortableCropDocument;print(json.dumps(PortableCropDocument().capacity_document()))'],cwd=ROOT,text=True))
    req=large['molecule']['coordinate_provenance']['source'];bulk=core.chemical_request('model_info',**{k:v for k,v in req.items()if k!='operation'})
    p.accept_molecule(bulk,reset_history=True);s.total_charge.setText('0');s.multiplicity.setText('1');p.history.reset();source500=p.history.capture()
    wait(lambda:js('window.loaded===true')is True);click(g.crop_all);g.crop_maximum[0].setText('0');preview()
    check('the real500source native interface prepares its251nucleus candidate within both unchanged capacity limits',g.crop_prepared is not None and len(g.crop_prepared['result']['atoms'])==251 and g.crop_prepared['archive_bytes']<16*1024*1024 and len(p.model.atoms)==500)
    wait(lambda:js('Boolean(window.cropPreview&&window.cropPreview.component&&window.cropPreview.component.structure.atomCount===251)')is True,20)
    check('the native viewer displays the actual251nucleus candidate while its500nucleus source remains intact',js('window.modelComponent.structure.atomCount')==500 and p.history.capture()==source500)
    from PySide6.QtGui import QWheelEvent
    from PySide6.QtWidgets import QGraphicsSimpleTextItem
    focus_control(g.crop_canvas);g.crop_scroll.ensureWidgetVisible(g.crop_canvas);pump(.08);scale=g.crop_canvas.transform().m11()
    atoms=[item for item in g.crop_canvas.scene().items()if isinstance(item,QGraphicsEllipseItem)and item.data(0)is not None]
    center=g.crop_canvas.viewport().rect().center();atom=min(atoms,key=lambda item:(g.crop_canvas.mapFromScene(item.sceneBoundingRect().center())-center).manhattanLength())
    point=g.crop_canvas.viewport().mapTo(g.crop_scroll.widget(),g.crop_canvas.mapFromScene(atom.sceneBoundingRect().center()))
    g.crop_scroll.ensureVisible(point.x(),point.y(),45,45);pump(.08)
    observe('zoom-scroll-ready',g.crop_canvas)
    core.atomic_json(out/'zoom-scroll.json',dict(value=g.crop_scroll.verticalScrollBar().value(),maximum=g.crop_scroll.verticalScrollBar().maximum(),canvas_y=g.crop_canvas.y(),canvas_height=g.crop_canvas.height(),viewport_height=g.crop_scroll.viewport().height(),point=[point.x(),point.y()]))
    wheel_observations=[]
    for _ in range(20):
        point=g.crop_canvas.mapFromScene(atom.sceneBoundingRect().center());QTest.mouseMove(g.crop_canvas.viewport(),point);pump(.015)
        delivered=g.crop_canvas.mapFromScene(atom.sceneBoundingRect().center())
        before_view=dict(point=[delivered.x(),delivered.y()],scale=g.crop_canvas.transform().m11(),viewport=[g.crop_canvas.viewport().width(),g.crop_canvas.viewport().height()],scroll=[g.crop_canvas.horizontalScrollBar().value(),g.crop_canvas.verticalScrollBar().value()],pan=str(g.crop_canvas.pan),press=str(g.crop_canvas.press))
        event=QWheelEvent(QPointF(point),QPointF(g.crop_canvas.viewport().mapToGlobal(point)),QPoint(),QPoint(0,120),Qt.NoButton,Qt.NoModifier,Qt.ScrollUpdate,False)
        app.sendEvent(g.crop_canvas.viewport(),event)
        actual=g.crop_canvas.mapFromScene(atom.sceneBoundingRect().center())
        outer_visible=g.crop_scroll.viewport().rect().contains(g.crop_canvas.viewport().mapTo(g.crop_scroll.viewport(),actual))
        wheel_observations.append(dict(before=[point.x(),point.y()],after=[actual.x(),actual.y()],before_delivery=before_view,after_viewport=[g.crop_canvas.viewport().width(),g.crop_canvas.viewport().height()],after_scroll=[g.crop_canvas.horizontalScrollBar().value(),g.crop_canvas.verticalScrollBar().value()],pixel_drift=(actual-point).manhattanLength(),visible=g.crop_canvas.viewport().rect().contains(actual),outer_visible=outer_visible))
    pump(.08);visible=g.crop_canvas.viewport().rect().contains(g.crop_canvas.mapFromScene(atom.sceneBoundingRect().center()))
    labels=[item for item in g.crop_canvas.scene().items()if isinstance(item,QGraphicsSimpleTextItem)and item.data(0)==atom.data(0)and item.text()=='He']
    label_pixels=g.crop_canvas.transform().m11()*labels[0].boundingRect().height()if len(labels)==1 else 0
    label_visible=len(labels)==1 and g.crop_canvas.viewport().rect().contains(g.crop_canvas.mapFromScene(labels[0].sceneBoundingRect()).boundingRect())
    if label_visible:
        rect=g.crop_canvas.mapFromScene(labels[0].sceneBoundingRect()).boundingRect()
        label_visible=all(g.crop_scroll.viewport().rect().contains(g.crop_canvas.viewport().mapTo(g.crop_scroll.viewport(),point))for point in (rect.topLeft(),rect.bottomRight()))
    core.atomic_json(out/'zoom-observation.json',dict(before_scale=scale,after_scale=g.crop_canvas.transform().m11(),chosen_atom=atom.data(0),atom_visible=visible,label_visible=label_visible,label_height_pixels=label_pixels,wheel_steps=wheel_observations))
    g.grab().save(str(out/'native-crop-500-zoom.png'))
    check('a large fitted candidate can actually zoom to inspect visible atom labels without editing the source',g.crop_canvas.transform().m11()>scale and visible and label_visible and label_pixels>12 and all(v['visible']and v['outer_visible']and v['pixel_drift']<=2 for v in wheel_observations)and p.history.capture()==source500)
    w.resize(980,700);g.resize(790,570);g.move(30,30);g.crop_scroll.ensureWidgetVisible(g.crop_apply);pump(.15)
    check('compact crop form keeps bottom review and Apply reachable through scrolling',g.crop_scroll.verticalScrollBar().maximum()>0 and g.crop_scroll.viewport().rect().contains(g.crop_apply.mapTo(g.crop_scroll.viewport(),g.crop_apply.rect().center())))
    g.grab().save(str(out/'native-crop-500-zh.png'));w.presentation.set_language('en',persist=False);pump(.1)
    check('bilingual native crop labels preserve the complete candidate and explicit decisions',g.tabs.tabText(3)=='Spatial crop'and g.crop_apply.text()=='Apply crop'and g.crop_prepared is not None)
    g.grab().save(str(out/'native-crop-500-en.png'));w.presentation.set_language('zh_CN',persist=False);ack();click(g.crop_apply)
    check('actual500source native Apply retains251nuclei and Undo restores every source identity',len(p.model.atoms)==251)
    p.history.move(-1);check('all500 stable identities and original coordinates survive native crop Undo',p.history.capture()==source500)
    p.history.move(1);large_path=s.save_document(out/'native-crop-500.molcpmpass.json');p.history.mark_saved();s.open_document(large_path);wait(idle);p.history.move(-1)
    check('native500source crop remains portable back to its complete original source',p.history.capture()==source500)
    result['crop_interface']=dict(source500_transport_only=True,scientific_acceptance=False,native_crop_UI_exposed=True)


def run_crop_custody_workflow():
    wait(lambda:len(wb.settings.results)==9 and idle())
    python=core.executable(core.configuration()['chemical_python'])
    source=json.loads(subprocess.check_output([python,'-B','-c',
        'import json;from tests.workbench.test_selection_transform import CartesianCrop;print(json.dumps(CartesianCrop.ethane()))'],cwd=ROOT,text=True))
    source_path=out/'custody-source.sdf';source_path.write_text(source['molblock']+'\n$$$$\n')
    source_hash=core.sha256(source_path)
    def reset_source():
        p.accept_molecule(copy.deepcopy(source),source_path,reset_history=True);s.refresh()
        s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
        s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1')
        s.threads.setValue(2);s.quantum_max_steps.setValue(33)
        s.quantum_options=dict(run_time_limit_minutes=91,solvent=dict(model='ddCOSMO',epsilon=78.3553))
        p.history.reset();wait(lambda:js('window.loaded===true')is True)
    def candidate():
        request=s.current_request('model_info');request['operation']='model_geometry'
        request['structure_transform']=dict(mode='crop',phase='preview',minimum=[-10.]*3,maximum=[0.,10.,10.],
            boundary_actions=[dict(port=0,action='cap_hydrogen',length_angstrom=1.09,qm=True)])
        preview=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})['crop_preview']
        assert preview['ready'],preview.get('candidate_error')
        request['structure_transform'].update(phase='apply',preview_digest=preview['preview_digest'])
        return core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})
    def snapshot():
        history=p.history
        return copy.deepcopy(dict(state=history.capture(),quantum=s.quantum_draft(),entries=history.entries,
            position=history.position,restoring=history.restoring,dirty=history.dirty,
            saved={key:value for key,value in vars(history).items()if key.startswith('saved_')},
            selected=s.selected_ids(),filter=p.filter.text(),
            electronic_graph=s.electronic_graph,electronic_atom_ids=s.electronic_atom_ids,
            quantum_bundle=s.quantum_bundle,quantum_preview=s.quantum_preview.toPlainText(),
            scan_adoption_result=s.scan_adoption_result,scan_adoption_stamp=s.scan_adoption_stamp))
    reset_source();check('custody source starts as an actual saved clean document',not p.history.dirty and len(p.model.atoms)==8)
    from PySide6.QtWidgets import QMessageBox
    QM_baseline=s.save_document(out/'QM-baseline.molcpmpass.json');assert QM_baseline,notices
    baseline_hash=core.sha256(QM_baseline);original_QM=p.model.atoms[0].qm;changed_QM=not original_QM
    geometry=p.history.geometry_signature();assert p.model.setData(p.model.index(0,0),Qt.Checked if changed_QM else Qt.Unchecked,Qt.CheckStateRole)
    pending_QM=snapshot();question={}
    def cancel_QM_question():
        box=app.activeModalWidget();question['dialog_visible']=isinstance(box,QMessageBox)and box.isVisible()
        if not isinstance(box,QMessageBox):return
        button=box.button(QMessageBox.Cancel);question['cancel_default']=box.defaultButton()==button
        if button is not None and button.isVisible()and button.isEnabled():
            box.grab().save(str(out/'QM-unsaved-cancel-dialog.png'));QTest.mouseClick(button,Qt.LeftButton);question['cancel_clicked']=True
        else:box.reject()
    timer=QTimer();timer.setSingleShot(True);timer.timeout.connect(cancel_QM_question);timer.start(60)
    replacement=p.history.confirm_replace();timer.stop()
    core.atomic_json(out/'QM-unsaved-question.json',dict(**question,replacement_allowed=replacement,
        dirty=p.history.dirty,geometry_unchanged=p.history.geometry_signature()==geometry,document_unchanged=snapshot()==pending_QM))
    check('an actual native Cancel decision protects an unsaved QM edit without changing geometry identity or document state',
        replacement is False and all(question.get(k)for k in ('dialog_visible','cancel_default','cancel_clicked'))
        and p.history.dirty and p.history.geometry_signature()==geometry and snapshot()==pending_QM)
    from unittest.mock import patch
    geometry_export=out/'geometry-without-QM-state.sdf'
    with patch('czy_workbench.ui.QFileDialog.getSaveFileName',return_value=(str(geometry_export),'SDF (*.sdf)')):p.save()
    core.atomic_json(out/'QM-geometry-export.json',dict(geometry_exported=geometry_export.exists(),dirty=p.history.dirty,
        original_work_document_unchanged=core.sha256(QM_baseline)==baseline_hash,
        original_QM_ids=json.loads(QM_baseline.read_text())['qm_atom_ids'],
        current_QM_ids=[i for i,a in zip(p.chemical_graph['atom_ids'],p.model.atoms)if a.qm]))
    check('an actual geometry-only SDF export does not acknowledge unsaved QM document changes',
        geometry_export.is_file()and p.history.dirty and core.sha256(QM_baseline)==baseline_hash)
    w.presentation.set_language('en',persist=False);pump(.05);geometry_formats=[]
    for suffix in ('pdb','xyz'):
        path=out/('geometry-without-QM-state.'+suffix)
        with patch('czy_workbench.ui.QFileDialog.getSaveFileName',return_value=(str(path),suffix)):p.save()
        pump(.04);geometry_formats.append(dict(format=suffix,written=path.is_file(),dirty=p.history.dirty,status=wb.status.text()))
    core.atomic_json(out/'QM-geometry-export-English.json',geometry_formats)
    check('native PDB and XYZ exports also preserve the unsaved QM mask and explain it in English',
        all(row['written']and row['dirty']and'QM atom selection'in row['status']for row in geometry_formats))
    w.presentation.set_language('zh_CN',persist=False)
    p.history.move(-1);check('native Undo to the saved QM mask clears the unsaved state',p.model.atoms[0].qm==original_QM and not p.history.dirty)
    p.history.move(1);check('native Redo restores the unsaved QM edit',p.model.atoms[0].qm==changed_QM and p.history.dirty)
    QM_archive=s.save_document(out/'saved-QM-region.molcpmpass.json');assert QM_archive,notices
    saved_QM_ids=json.loads(QM_archive.read_text())['qm_atom_ids']
    assert p.model.setData(p.model.index(0,0),Qt.Checked if original_QM else Qt.Unchecked,Qt.CheckStateRole)
    check('changing an explicitly saved QM assignment also requires saving',p.history.dirty and p.model.atoms[0].qm==original_QM)
    p.history.move(-1);check('Undo back to the explicitly saved QM assignment is clean',p.model.atoms[0].qm==changed_QM and not p.history.dirty)
    assert s.open_document(QM_archive)is not False;wait(idle)
    check('actual archive reopen restores the saved QM atom identity and clean baseline',
        p.source==QM_archive and p.model.atoms[0].qm==changed_QM and not p.history.dirty
        and [i for i,a in zip(p.chemical_graph['atom_ids'],p.model.atoms)if a.qm]==saved_QM_ids and core.sha256(source_path)==source_hash)
    reset_source()
    assert s.commit(candidate()),notices
    s.total_charge.setText('0');s.multiplicity.setText('1')
    observations=[];archives={}
    origin_context=copy.deepcopy(p.chemical_graph['coordinate_provenance'])
    for step in range(51):
        if step:assert p.model.setData(p.model.index(0,0),Qt.Unchecked if p.model.atoms[0].qm else Qt.Checked,Qt.CheckStateRole)
        if step not in (0,48,49,50):continue
        history=p.history
        observation=dict(QM_checkbox_edits=step,history_states=len(history.entries),position=history.position,
            crop_receipts=sum('crop_receipt'in row[1]for row in history.entries),
            source_path=str(p.source),dirty_before_save=history.dirty,full_crop_provenance_unchanged=p.chemical_graph['coordinate_provenance']==origin_context)
        archive=s.save_document(out/('after-'+str(step)+'-QM-edits.molcpmpass.json'));assert archive,notices
        data=json.loads(archive.read_text());archives[step]=archive
        observation.update(archive=str(archive),archive_bytes=archive.stat().st_size,
            crop_history_exported='crop_history'in data,archive_source=data['source'])
        observations.append(observation)
    core.atomic_json(out/'capacity-observations.json',observations)
    check('ordinary QM checkbox edits retain at most50states and never rewrite the complete crop provenance',
        all(row['history_states']<=50 and row['full_crop_provenance_unchanged']for row in observations))
    sources=[]
    assert s.open_document(archives[0])is not False;wait(idle)
    sources.append(dict(stage='reopened-cropped',source=str(p.source),atoms=len(p.model.atoms)))
    p.history.move(-1);sources.append(dict(stage='Undo-origin',source=str(p.source),atoms=len(p.model.atoms)))
    p.history.move(1);sources.append(dict(stage='Redo-cropped',source=str(p.source),atoms=len(p.model.atoms)))
    again=s.save_document(out/'reopened-resaved.molcpmpass.json');assert again,notices
    core.atomic_json(out/'source-attribution-observations.json',dict(states=sources,first_archive_source=json.loads(archives[0].read_text())['source'],
        resaved_archive_source=json.loads(again.read_text())['source'],original_SDF_unchanged=core.sha256(source_path)==source_hash))
    check('actual save reopen Undo Redo retains the complete eight-to-five atom crop chain',
        [row['atoms']for row in sources]==[5,8,5]and core.sha256(source_path)==source_hash)
    assert s.open_document(archives[49])is not False;wait(idle)
    core.atomic_json(out/'partial-origin-reopen.json',dict(history_states=len(p.history.entries),
        crop_receipts=sum('crop_receipt'in row[1]for row in p.history.entries),message=s.model_note.text(),source=str(p.source)))
    check('reopen after49edits identifies the actual partial crop history without inventing its evicted origin',
        p.source==archives[49]and len(p.history.entries)==50 and '较早裁切只保留来源记录'in s.model_note.text())
    assert s.open_document(archives[50])is not False;wait(idle)
    core.atomic_json(out/'evicted-origin-reopen.json',dict(history_states=len(p.history.entries),
        crop_receipts=sum('crop_receipt'in row[1]for row in p.history.entries),source=str(p.source),
        full_crop_provenance_unchanged=p.chemical_graph['coordinate_provenance']==origin_context))
    check('reopen after50edits retains complete crop provenance while accurately exposing the one remaining current state',
        p.source==archives[50]and len(p.history.entries)==1 and p.chemical_graph['coordinate_provenance']==origin_context)
    fault_observations=[]
    for mode in ('accept_before','refresh_once','refresh_always','record_after','model_before_once','model_after_once'):
        reset_source()
        for _ in range(2):assert p.model.setData(p.model.index(0,0),Qt.Unchecked if p.model.atoms[0].qm else Qt.Checked,Qt.CheckStateRole)
        p.history.move(-1);p.history.mark_saved()
        s.select_atom_ids(source['atom_ids'][:2]);p.filter.setText('C');p.smiles.setText('unfinished builder draft')
        s.quantum_preview.setPlainText('Existing input draft; no calculation was run.')
        before=snapshot();cut=candidate();prepared=s.prepare_commit(cut)
        check(mode+': complete crop preparation preserves the source, redo branch and input draft',snapshot()==before and not prepared['no_change'])
        core.atomic_json(out/(mode+'-before.json'),before)
        original_accept=p.accept_molecule;original_refresh=s.refresh;original_record=p.history.record;original_replace=p.model.replace
        fault=dict(accept_completed=False,injections=0,model_replace_calls=0,model_replace_completed=0)
        def fail():fault['injections']+=1;raise RuntimeError('intentional crop custody fault: '+mode)
        def accepted(*args,**kwargs):
            if mode=='accept_before':fail()
            value=original_accept(*args,**kwargs);fault['accept_completed']=True;return value
        def refresh(*args,**kwargs):
            if fault['accept_completed']and(mode=='refresh_always'or mode=='refresh_once'and not fault['injections']):fail()
            return original_refresh(*args,**kwargs)
        def recorded(*args,**kwargs):
            value=original_record(*args,**kwargs)
            if mode=='record_after'and kwargs.get('crop_receipt')is not None:fail()
            return value
        def replaced(*args,**kwargs):
            fault['model_replace_calls']+=1
            if mode=='model_before_once'and fault['model_replace_calls']==1:fail()
            value=original_replace(*args,**kwargs);fault['model_replace_completed']+=1
            if mode=='model_after_once'and fault['model_replace_calls']==1:fail()
            return value
        p.accept_molecule=accepted;s.refresh=refresh;p.history.record=recorded;p.model.replace=replaced;returned=None;error=None
        try:returned=s.commit(cut)
        except Exception as exc:error=type(exc).__name__+': '+str(exc)
        finally:p.accept_molecule=original_accept;s.refresh=original_refresh;p.history.record=original_record;p.model.replace=original_replace
        immediate=snapshot();pump(.1);settled=snapshot()
        wait(lambda:js('Boolean(window.loaded&&window.modelComponent&&window.modelComponent.structure.atomCount===8&&window.documentToken==='+str(p._document_token)+')')is True,20)
        rendered=viewer_xyz();rendered_ids=json.loads(js('JSON.stringify(window.atomIds)'))
        render_error=max(abs(value-atom[key])for xyz,atom in zip(rendered,before['state']['atoms'])for value,key in zip(xyz,('x','y','z')))
        check(mode+': actual Chromium redraw restores all eight stable identities and coordinates within the existing display precision',
            len(rendered)==8 and rendered_ids==before['state']['chemical_graph']['atom_ids']and render_error<.001)
        core.atomic_json(out/(mode+'-after-immediate.json'),immediate);core.atomic_json(out/(mode+'-after-settled.json'),settled)
        observation=dict(mode=mode,**fault,returned=returned,error=error,
            source_atoms=len(before['state']['atoms']),after_atoms=len(settled['state']['atoms']),
            complete_state_unchanged=before==immediate==settled,changed_fields=[k for k in before if before[k]!=settled[k]],
            source_file_unchanged=core.sha256(source_path)==source_hash,rendered_atom_ids=rendered_ids,
            maximum_render_error_angstrom=render_error,viewer_document_token=p._document_token)
        fault_observations.append(observation)
    core.atomic_json(out/'fault-observations.json',fault_observations)
    result['crop_custody']=dict(actual_native_document_owner=True,physical_input_exercised=False,
        fault_injection=True,fault_observations=fault_observations,capacity_observations=observations,scientific_acceptance=False)
    check('all six faults occur at their declared boundaries and leave the original file immutable',
        all(row['injections']and(row['mode']in ('accept_before','model_before_once','model_after_once')or row['accept_completed'])and row['source_file_unchanged']for row in fault_observations)
        and next(row for row in fault_observations if row['mode']=='refresh_always')['injections']>=2
        and all(not row['accept_completed']and row['injections']==1 and row['model_replace_calls']==2
            and row['model_replace_completed']==(1 if row['mode']=='model_before_once'else 2)
            for row in fault_observations if row['mode']in ('model_before_once','model_after_once')))
    check('all failed crop adoptions preserve complete structure draft redo history dirty selection filter and electronic state',
        all(row['complete_state_unchanged']and row['returned']is False and row['error']is None for row in fault_observations))


def run_repeated_crop_custody_workflow():
    """Five genuine graph changes, then the unchanged bounded-history policy."""
    from hashlib import sha256
    python=core.executable(core.configuration()['chemical_python'])
    source=json.loads(subprocess.check_output([python,'-B','-c',
        'import json;from tests.workbench.test_selection_transform import CartesianCrop;print(json.dumps(CartesianCrop.octane()))'],cwd=ROOT,text=True))
    core.atomic_json(out/'analytic-octane.json',source)
    source_path=out/'octane-source.sdf';source_path.write_text(source['molblock']+'\n$$$$\n');source_hash=core.sha256(source_path)
    p.accept_molecule(copy.deepcopy(source),source_path,reset_history=True);s.refresh()
    s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
    s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1')
    s.threads.setValue(2);s.quantum_max_steps.setValue(33)
    s.quantum_options=dict(run_time_limit_minutes=90,solvent=dict(model='ddCOSMO',epsilon=78.3553));p.history.reset()
    origin=s.save_document(out/'octane-origin.molcpmpass.json');assert origin,notices
    origin_hash=core.sha256(origin);expected=[dict(state=p.history.capture(),quantum=s.quantum_draft())];observations=[]
    check('the independent analytic C8H18 parent has26explicit atoms and a real complete baseline',
        len(p.model.atoms)==26 and p.chemical_graph['properties']['formula']=='C8H18'and not p.history.dirty)
    def lineage(provenance):
        rows=[]
        while isinstance(provenance,dict)and provenance.get('kind')=='cartesian_crop':
            parent=provenance['source'];context=provenance['source_quantum_context']
            rows.append(dict(source_atoms=len(parent['atom_ids']),quantum=copy.deepcopy(context['quantum']),
                source_sha256=provenance['source_sha256'],exact_source_hash_matches=sha256(json.dumps(parent,ensure_ascii=False,allow_nan=False,sort_keys=True).encode()).hexdigest()==context['source_sha256']==provenance['source_sha256']))
            provenance=parent.get('coordinate_provenance')
        return rows
    for step in range(1,6):
        row=dict(step=step,source_atoms=len(p.model.atoms));observations.append(row);core.atomic_json(out/'octane-crops.json',observations)
        before=p.history.capture();before_draft=s.quantum_draft();position=p.history.position
        carbons=sorted(a.x for a in p.model.atoms if a.element=='C');cutoff=sum(carbons[-2:])/2
        request=s.current_request('model_info');request['operation']='model_geometry'
        request['structure_transform']=dict(mode='crop',phase='preview',minimum=[-10.]*3,maximum=[cutoff,10.,10.])
        try:
            inspection=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})['crop_preview']
            request['structure_transform']['boundary_actions']=[dict(port=cut['port'],action='cap_hydrogen',length_angstrom=1.09,qm=bool(step%2))for cut in inspection['cut_bonds']]
            preview=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})['crop_preview']
            row.update(cut_bonds=len(preview['cut_bonds']),ready=preview['ready'],candidate_error=preview['candidate_error'])
            core.atomic_json(out/('octane-'+str(step)+'-preview.json'),preview)
            check('octane crop'+str(step)+': explicit single carbon cut preview leaves the full live draft/history unchanged',
                preview['ready']and len(preview['cut_bonds'])==1 and p.history.capture()==before and s.quantum_draft()==before_draft and p.history.position==position)
            request['structure_transform'].update(phase='apply',preview_digest=preview['preview_digest'])
            candidate=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})
            adopted=s.commit(candidate);row['adopted']=adopted;core.atomic_json(out/'octane-crops.json',observations)
            check('octane crop'+str(step)+': actual owner commits one graph change and invalidates charge/spin',
                adopted is True and p.history.position==position+1 and s.total_charge.text()==s.multiplicity.text()=='')
            carbon_count=8-step;cap=preview['caps'][0];identity=p.chemical_graph['atom_ids'];old={i:a for i,a in zip(before['chemical_graph']['atom_ids'],before['atoms'])}
            retained=[(i,a)for i,a in zip(identity,p.model.atoms)if i in old]
            check('octane crop'+str(step)+': saturated formula, surviving identities/coordinates and explicit cap QM remain exact',
                len(p.model.atoms)==3*carbon_count+2 and p.chemical_graph['properties']['formula']=='C'+str(carbon_count)+'H'+str(2*carbon_count+2)
                and p.model.atoms[identity.index(cap['atom_id'])].qm==bool(step%2)
                and all(all(getattr(a,key)==old[i][key]for key in ('x','y','z','qm','name','chain','residue','resid'))for i,a in retained)
                and p.chemical_graph['frozen_atom_ids']==source['frozen_atom_ids']and p.chemical_graph['internal_constraints']==source['internal_constraints'])
            contexts=lineage(p.chemical_graph['coordinate_provenance']);row.update(lineage=contexts,atoms=len(p.model.atoms))
            check('octane crop'+str(step)+': every complete parent and the precise pre-crop electronic draft remain hash-bound',
                len(contexts)==step and all(c['exact_source_hash_matches']for c in contexts)and contexts[0]['quantum']==before_draft)
            s.total_charge.setText('0');s.multiplicity.setText('1');s.quantum_max_steps.setValue(33+step);s.quantum_options['run_time_limit_minutes']=90+step
            archive=s.save_document(out/('octane-after-'+str(step)+'.molcpmpass.json'))
            row.update(archive=str(archive)if archive else None,archive_bytes=archive.stat().st_size if archive else None,
                retained_states=len(p.history.entries),retained_history_bytes=sum(e[2]for e in p.history.entries))
            core.atomic_json(out/'octane-crops.json',observations)
            check('octane crop'+str(step)+': actual complete document saves below unchanged limits',archive is not None and archive.is_file()and not p.history.dirty)
            expected.append(dict(state=p.history.capture(),quantum=s.quantum_draft()))
        except BaseException:
            row.update(error=traceback.format_exc(),live_atoms=len(p.model.atoms),history_position=p.history.position)
            core.atomic_json(out/'octane-crops.json',observations);raise
    final_archive=Path(observations[-1]['archive']);digest=core.sha256(final_archive)
    assert s.open_document(final_archive)is not False;wait(idle)
    check('five real crop receipts reopen as the complete six-state chain',len(p.history.entries)==6 and sum('crop_receipt'in e[1]for e in p.history.entries)==5)
    restored=[]
    for index in range(5,-1,-1):
        if index<5:p.history.move(-1)
        actual=p.history.capture();wanted=copy.deepcopy(expected[index]['state']);wanted['source']=str(final_archive)if index==5 else str(source_path)
        restored.append(dict(step=index,atoms=len(p.model.atoms),source=str(p.source),exact_structure=actual==wanted,exact_draft=s.quantum_draft()==expected[index]['quantum']))
        check('actual archive Undo reaches exact octane crop state'+str(index),restored[-1]['exact_structure']and restored[-1]['exact_draft'])
    for _ in range(5):p.history.move(1)
    check('actual Redo returns to the final saved crop and unchanged archive',not p.history.dirty and s.quantum_draft()==expected[5]['quantum']and core.sha256(final_archive)==digest)
    core.atomic_json(out/'octane-restored-states.json',restored)
    complete_provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance']);capacity=[];archives={}
    for edits in range(51):
        if edits:assert p.model.setData(p.model.index(0,0),Qt.Unchecked if p.model.atoms[0].qm else Qt.Checked,Qt.CheckStateRole)
        if edits not in (0,44,45,49,50):continue
        archive=s.save_document(out/('octane-capacity-'+str(edits)+'.molcpmpass.json'));assert archive,notices
        data=json.loads(archive.read_text());archives[edits]=archive
        capacity.append(dict(QM_edits=edits,history_states=len(p.history.entries),crop_receipts=sum('crop_receipt'in e[1]for e in p.history.entries),
            exported_history='crop_history'in data,archive=str(archive),archive_bytes=archive.stat().st_size,
            full_five_parent_provenance_unchanged=p.chemical_graph['coordinate_provenance']==complete_provenance))
    core.atomic_json(out/'octane-capacity.json',capacity)
    check('five-crop history obeys50states while preserving every full parent and its electronic context',all(c['history_states']<=50 and c['full_five_parent_provenance_unchanged']for c in capacity))
    def QM_readback(archive):
        from czy_workbench.molecular_fragments import decode_crop_history
        identities=p.chemical_graph['atom_ids'];data=json.loads(archive.read_text());file_cache=None
        if 'crop_history'in data:
            saved_history=decode_crop_history(data['crop_history']);graph=saved_history['states'][saved_history['position']]['chemical_graph']
            file_cache=[identity for identity,atom in zip(graph['atom_ids'],graph['atoms'])if atom['qm']]
        return dict(saved_QM_ids=data['qm_atom_ids'],file_cached_graph_QM_ids=file_cache,file_protected_QM_ids=data['molecule']['protected_ids'],
            Qt_model_QM_ids=[identity for row,identity in enumerate(identities)if p.model.data(p.model.index(row,0),Qt.CheckStateRole)==Qt.Checked],
            cached_graph_QM_ids=[identity for identity,atom in zip(identities,p.chemical_graph['atoms'])if atom['qm']])
    assert s.open_document(archives[49])is not False;wait(idle)
    partial=dict(history_states=len(p.history.entries),crop_receipts=sum('crop_receipt'in e[1]for e in p.history.entries),message=s.model_note.text(),lineage=lineage(p.chemical_graph['coordinate_provenance']),QM_readback=QM_readback(archives[49]))
    core.atomic_json(out/'octane-partial-reopen.json',partial)
    check('actual partial-history reopen identifies lost Undo origins without losing the five parent contexts',partial['history_states']==50 and partial['crop_receipts']==1 and len(partial['lineage'])==5 and '较早裁切只保留来源记录'in partial['message'])
    check('actual partial-history Qt readback honors saved live QM membership despite a genuinely stale graph cache',
        partial['QM_readback']['Qt_model_QM_ids']==partial['QM_readback']['saved_QM_ids']==partial['QM_readback']['file_protected_QM_ids']
        and partial['QM_readback']['saved_QM_ids']!=partial['QM_readback']['file_cached_graph_QM_ids'])
    assert s.open_document(archives[50])is not False;wait(idle)
    evicted=dict(history_states=len(p.history.entries),crop_receipts=sum('crop_receipt'in e[1]for e in p.history.entries),message=s.model_note.text(),lineage=lineage(p.chemical_graph['coordinate_provenance']),QM_readback=QM_readback(archives[50]))
    core.atomic_json(out/'octane-evicted-reopen.json',evicted)
    check('actual reopen after complete receipt eviction retains five full parents with one current state',evicted['history_states']==1 and evicted['crop_receipts']==0 and len(evicted['lineage'])==5 and p.chemical_graph['coordinate_provenance']==complete_provenance)
    check('actual ordinary archive Qt readback also restores the explicitly saved QM identities after receipt eviction',evicted['QM_readback']['Qt_model_QM_ids']==evicted['QM_readback']['saved_QM_ids']==evicted['QM_readback']['file_protected_QM_ids'])
    check('all original octane sources and the final five-crop archive remain byte-identical',core.sha256(source_path)==source_hash and core.sha256(origin)==origin_hash and core.sha256(final_archive)==digest)
    from czy_workbench.molecular_fragments import encode_crop_history,decode_crop_history
    def corrupt_deepest_parent(provenance):
        while isinstance(provenance,dict)and provenance.get('kind')=='cartesian_crop':
            parent=provenance['source'];earlier=parent.get('coordinate_provenance')
            if not isinstance(earlier,dict)or earlier.get('kind')!='cartesian_crop':parent['coordinates'][0][0]+=.25;return
            provenance=earlier
        raise AssertionError('The witness must change an actual retained parent without changing its digest')
    def saved_state():
        return copy.deepcopy(dict(document=p.history.capture(),quantum=s.quantum_draft(),entries=p.history.entries,
            position=p.history.position,dirty=p.history.dirty,saved={k:v for k,v in vars(p.history).items()if k.startswith('saved_')}))
    tamper=[]
    for label,original in [('retained-history',final_archive),('evicted-history',archives[50])]:
        original_digest=core.sha256(original);data=json.loads(original.read_text());corrupt_deepest_parent(data['molecule']['coordinate_provenance'])
        if 'crop_history'in data:
            history=decode_crop_history(data['crop_history'])
            for state in history['states']:
                if state.get('chemical_graph',{}).get('coordinate_provenance',{}).get('kind')=='cartesian_crop':corrupt_deepest_parent(state['chemical_graph']['coordinate_provenance'])
            data['crop_history']=encode_crop_history(history)
        target=out/(label+'-tampered-parent.molcpmpass.json');core.atomic_json(target,data)
        before=saved_state();count=len(notices);returned=s.open_document(target);wait(idle)
        tamper.append(dict(case=label,target=str(target),open_returned=returned,document_unchanged=saved_state()==before,
            loaded_tampered_file=p.source==target,notices=notices[count:],original_unchanged=core.sha256(original)==original_digest,
            loaded_lineage=lineage(p.chemical_graph['coordinate_provenance'])))
        core.atomic_json(out/'octane-parent-tamper.json',tamper)
        check(label+': the generated tamper input never changes its original archive',tamper[-1]['original_unchanged'])
    result['repeated_crop_custody']=dict(crops=observations,restored=restored,capacity=capacity,tamper=tamper,
        scientific_calculation_run=False,scientific_acceptance=False,physical_crop_dialog_exercised=False)
    check('the retained-history route refuses the changed parent without replacing the live document',tamper[0]['document_unchanged']and not tamper[0]['loaded_tampered_file']and bool(tamper[0]['notices']))
    check('the ordinary archive route also refuses changed historical parent data after receipt eviction',tamper[1]['document_unchanged']and not tamper[1]['loaded_tampered_file']and bool(tamper[1]['notices']))

    # A backend-native crop predates the optional UI quantum-context attachment.
    # Keep this valid no-context control separate from altered failure inputs.
    from czy_workbench.molecular_fragments import _encoded
    legacy_request=copy.deepcopy(json.loads(origin.read_text())['molecule'])
    legacy_request.pop('operation',None)
    first_preview=json.loads((out/'octane-1-preview.json').read_text())
    legacy_request['structure_transform']=dict(mode='crop',phase='apply',
        **{key:copy.deepcopy(first_preview[key])for key in ('minimum','maximum','boundary_actions','atom_states','preview_digest')})
    legacy_candidate=core.chemical_request('model_geometry',**legacy_request)
    legacy_provenance=legacy_candidate['coordinate_provenance']
    check('the real chemical backend emits a complete hash-consistent crop source without an optional quantum context',
        legacy_provenance['kind']=='cartesian_crop'and 'source_quantum_context'not in legacy_provenance
        and sha256(_encoded(legacy_provenance['source'])).hexdigest()==legacy_provenance['source_sha256'])
    p.accept_molecule(copy.deepcopy(legacy_candidate),source_path,reset_history=True);s.refresh()
    legacy_path=s.save_document(out/'backend-no-context-valid.molcpmpass.json');assert legacy_path,notices
    legacy_hash=core.sha256(legacy_path);legacy_data=json.loads(legacy_path.read_text())
    assert 'crop_history'not in legacy_data
    legacy_quantum=s.quantum_draft();legacy_coordinates=[[a.x,a.y,a.z]for a in p.model.atoms]
    returned=s.open_document(legacy_path);wait(idle)
    valid=dict(open_returned=returned,loaded=p.source==legacy_path,dirty=p.history.dirty,
        same_coordinates=[[a.x,a.y,a.z]for a in p.model.atoms]==legacy_coordinates,
        same_quantum=s.quantum_draft()==legacy_quantum,
        same_provenance=p.chemical_graph.get('coordinate_provenance')==legacy_provenance)
    check('an unchanged backend-native no-context ordinary archive reopens with exact coordinates, draft and source lineage',
        valid['open_returned']is True and valid['loaded']and not valid['dirty']
        and valid['same_coordinates']and valid['same_quantum']and valid['same_provenance'])
    legacy_observations=dict(valid=valid,invalid=[])
    for with_context in (True,False):
        data=copy.deepcopy(legacy_data);provenance=data['molecule']['coordinate_provenance']
        if with_context:
            provenance['source_quantum_context']=dict(schema_version=1,
                source_sha256=provenance['source_sha256'],quantum=copy.deepcopy(legacy_quantum))
        provenance['source']['coordinates'][0][0]+=.25
        target=out/('changed-parent-'+('with'if with_context else'without')+'-context.molcpmpass.json')
        core.atomic_json(target,data);before=saved_state();count=len(notices)
        returned=s.open_document(target);wait(idle)
        loaded_provenance=p.chemical_graph.get('coordinate_provenance',{})
        row=dict(with_context=with_context,open_returned=returned,loaded=p.source==target,
            document_unchanged=saved_state()==before,dirty=p.history.dirty,notices=notices[count:],
            input_source_hash_matches=sha256(_encoded(provenance['source'])).hexdigest()==provenance['source_sha256'],
            loaded_source_hash_matches=sha256(_encoded(loaded_provenance.get('source'))).hexdigest()==loaded_provenance.get('source_sha256'))
        legacy_observations['invalid'].append(row)
    legacy_observations.update(original_archive_unchanged=core.sha256(legacy_path)==legacy_hash,
        original_structure_unchanged=core.sha256(source_path)==source_hash,
        historical_version_file_tested=False,scientific_acceptance=False)
    core.atomic_json(out/'legacy-context-observations.json',legacy_observations)
    result['legacy_context_custody']=legacy_observations
    check('the no-context controls and corrupted copies preserve their actual original archive and source structure',
        legacy_observations['original_archive_unchanged']and legacy_observations['original_structure_unchanged'])
    modern,legacy=legacy_observations['invalid']
    check('the paired present-context control rejects the changed source before replacing the current document',
        modern['open_returned']is False and modern['document_unchanged']and not modern['loaded']
        and bool(modern['notices'])and modern['input_source_hash_matches']is False)
    check('ordinary archives must reject a stale stored crop source digest even when optional quantum context is absent',
        legacy['open_returned']is False and legacy['document_unchanged']and not legacy['loaded']
        and bool(legacy['notices'])and legacy['input_source_hash_matches']is False)


def run_save_export_contract_workflow():
    """Counterexamples only: exercise existing owners, without changing their policy."""
    wait(lambda:len(wb.settings.results)==9 and idle())
    from unittest.mock import patch
    python=core.executable(core.configuration()['chemical_python'])
    source=json.loads(subprocess.check_output([python,'-B','-c',
        'import json;from tests.workbench.test_selection_transform import CartesianCrop;print(json.dumps(CartesianCrop.ethane()))'],cwd=ROOT,text=True))
    source_path=out/'export-contract-source.sdf';source_path.write_text(source['molblock']+'\n$$$$\n')
    source_hash=core.sha256(source_path);observations=[]
    commands=[dict(key=key,label=action.text(),shortcut=action.shortcut().toString(),
                   shortcut_context=str(action.shortcutContext()),callback=getattr(callback,'__qualname__',repr(callback)))
              for key,(action,callback,*_)in wb.desktop.commands.items()]
    core.atomic_json(out/'shortcut-owners.json',dict(commands=commands,
        ctrl_s_owners=[row for row in commands if row['shortcut']=='Ctrl+S'],
        source_scope='Live QAction registrations, not physical shortcut dispatch or platform acceptance.'))
    def value(case):
        return copy.deepcopy(p.chemical_graph.get('frozen_atom_ids',[]))if case=='frozen'else s.quantum_draft()
    def saved_value(path,case):
        data=json.loads(path.read_text());return data['molecule']['frozen_ids']if case=='frozen'else data['quantum']
    for case in ('frozen','electronic'):
        for suffix in ('sdf','pdb','xyz'):
            stem=case+'-'+suffix
            p.accept_molecule(copy.deepcopy(source),source_path,reset_history=True);s.refresh()
            s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
            s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1')
            s.threads.setValue(2);s.quantum_max_steps.setValue(33);s.quantum_options={}
            p.history.reset();wait(lambda:js('window.loaded===true')is True)
            baseline=s.save_document(out/(stem+'-baseline.molcpmpass.json'));assert baseline,notices
            baseline_hash=core.sha256(baseline);before=value(case);geometry=p.history.geometry_signature()
            check(stem+': a complete real baseline file matches the clean live state',not p.history.dirty and saved_value(baseline,case)==before)
            if case=='frozen':
                identity=p.chemical_graph['atom_ids'][0];s.select_atom_ids([identity])
                s.freeze(identity not in p.chemical_graph.get('frozen_atom_ids',[]))
            else:s.basis.setText('def2-svp'if s.basis.text()!='def2-svp'else'sto-3g')
            changed=value(case);dirty_before=p.history.dirty
            check(stem+': the real owner changes only the intended scientific state and marks it unsaved',
                changed!=before and dirty_before and p.history.geometry_signature()==geometry)
            target=out/(stem+'-geometry.'+suffix)
            with patch('czy_workbench.ui.QFileDialog.getSaveFileName',return_value=(str(target),suffix)):p.save()
            observation=dict(case=case,format=suffix,baseline=str(baseline),baseline_sha256=baseline_hash,
                initial_value=before,changed_value=changed,dirty_before_export=dirty_before,dirty_after_export=p.history.dirty,
                export_written=target.is_file(),export_sha256=core.sha256(target)if target.is_file()else None,
                live_value_retained=value(case)==changed,original_file_unchanged=core.sha256(baseline)==baseline_hash,
                status=wb.status.text(),pending_draft_or_calculation=False)
            check(stem+': actual geometry export leaves the live state and original complete file intact',
                observation['export_written']and observation['live_value_retained']and observation['original_file_unchanged'])
            complete=s.save_document(out/(stem+'-changed.molcpmpass.json'));assert complete,notices
            complete_hash=core.sha256(complete)
            check(stem+': complete document saving actually serializes the changed scientific state',
                saved_value(complete,case)==changed and not p.history.dirty)
            assert s.open_document(baseline)is not False;wait(idle)
            observation['baseline_reopen_restores_original_value']=value(case)==before
            assert s.open_document(complete)is not False;wait(idle)
            observation.update(changed_document=str(complete),changed_document_sha256=complete_hash,
                changed_reopen_restores_changed_value=value(case)==changed,
                complete_files_unchanged_after_reopen=core.sha256(baseline)==baseline_hash and core.sha256(complete)==complete_hash)
            observations.append(observation);core.atomic_json(out/'export-observations.json',observations)
            check(stem+': both complete files really reopen with distinct exact scientific state',
                observation['baseline_reopen_restores_original_value']and observation['changed_reopen_restores_changed_value']
                and observation['complete_files_unchanged_after_reopen'])
    result['save_export_contract']=dict(observations=observations,scientific_calculation_run=False,
        scientific_acceptance=False,source_file_unchanged=core.sha256(source_path)==source_hash)
    check('the analytic source remains byte-identical after all six native round trips',core.sha256(source_path)==source_hash)
    check('all geometry-only exports retain the unsaved scientific work-document state',
        all(row['dirty_after_export']for row in observations))

    code="import json;from tests.workbench.test_geometry_sites import create,request;s=create('Fe','octahedral',['in']*6,charge=3)\nfor site in range(6):s=request(s,action='attach',center_id=s['atom_ids'][0],site=site,length=2.,attachment=dict(type='atom',element='N',charge=0))\nprint(json.dumps(s))"
    metal=json.loads(subprocess.check_output([python,'-B','-c',code],cwd=ROOT,text=True))
    metal_path=out/'site-source.sdf';metal_path.write_text(metal['molblock']+'\n$$$$\n')
    p.accept_molecule(metal,metal_path,reset_history=True);s.refresh()
    s.basis.setText('sto-3g');s.total_charge.setText('');s.multiplicity.setText('')
    site_archive=s.save_document(out/'site-baseline.molcpmpass.json');assert site_archive
    s.basis.setText('def2-svp');omissions=[]
    for language in ('zh_CN','en'):
        w.presentation.set_language(language,persist=False);pump(.08);target=out/('site-'+language+'.pdb')
        with patch('czy_workbench.ui.QFileDialog.getSaveFileName',return_value=(str(target),'PDB')):p.save()
        status=wb.status.text();omissions.append(dict(language=language,status=status,dirty=p.history.dirty,written=target.is_file()))
        check(language+': geometry export reports both unsaved document changes and omitted site definitions',
            target.is_file()and p.history.dirty and all(token in status for token in
                (('未保存','位点定义')if language=='zh_CN'else('unsaved','site definitions'))))
    core.atomic_json(out/'site-and-dirty-notices.json',omissions)
    def saved_state():
        return copy.deepcopy(dict(document=p.history.capture(),quantum=s.quantum_draft(),entries=p.history.entries,
            position=p.history.position,saved={k:v for k,v in vars(p.history).items()if k.startswith('saved_')}))
    shortcut_observations=[];wb.navigate('structure');w.raise_();w.activateWindow()
    for language in ('zh_CN','en'):
        w.presentation.set_language(language,persist=False);pump(.1)
        for host_name,host,tab in [('canvas',s.canvas,1),('atom-table',p.table,0),('3d-view',p.web,0)]:
            s.view_tabs.setCurrentIndex(tab);p.atom_panel.show();pump(.1)
            target=(host.focusProxy()or host);target.setFocus();pump(.1)
            focus=app.focusWidget();assert focus is not None and(host is focus or host.isAncestorOf(focus)),host_name
            for sequence in ('Ctrl+S','Ctrl+Alt+S','Ctrl+Shift+S'):
                calls=[];before=saved_state()
                def canceled_chooser(*args,**kwargs):calls.append(args[1]);return '',''
                with patch('czy_workbench.ui.QFileDialog.getSaveFileName',side_effect=canceled_chooser):
                    QTest.keySequence(focus,QKeySequence(sequence));pump(.18)
                expected='导出几何'if sequence=='Ctrl+Shift+S'else'保存分子工作档案'
                row=dict(language=language,host=host_name,sequence=sequence,focus_class=type(focus).__name__,
                    actual_titles=calls,expected_title=expected,unchanged=saved_state()==before)
                shortcut_observations.append(row);core.atomic_json(out/'focused-save-shortcuts.json',shortcut_observations)
                check(language+'/'+host_name+'/'+sequence+': focused key opens exactly the intended canceled dialog without changing the document',calls==[expected]and row['unchanged'])
    outside=[('qmmm',wb.qmmm.index)]
    if hasattr(wb,'materials')and'materials'in wb.pages:outside.append(('materials',wb.materials.web))
    for page_name,host in outside:
        wb.navigate(page_name);pump(.1);target=host.focusProxy()or host;target.setFocus();pump(.1);calls=[]
        with patch('czy_workbench.ui.QFileDialog.getSaveFileName',side_effect=lambda *args,**kwargs:(calls.append(args[1])or('',''))):
            QTest.keySequence(app.focusWidget(),QKeySequence('Ctrl+S'));pump(.18)
        check('Ctrl+S has no molecular-save dispatch from the '+page_name+' page',not calls)
    core.atomic_json(out/'save-shortcut-scope.json',dict(materials_page_tested=any(name=='materials'for name,_ in outside),
        action_context=str(wb.desktop.commands['molecular_save'][0].shortcutContext()),
        shortcuts=[key.toString()for key in wb.desktop.commands['molecular_save'][0].shortcuts()],
        physical_system_file_dialog_tested=False))
    wb.navigate('structure');w.presentation.set_language('zh_CN',persist=False)


def run_save_snapshot_workflow():
    """Queued real owner edits around the chooser and actual output close."""
    wait(lambda:len(wb.settings.results)==9 and idle())
    from unittest.mock import patch
    python=core.executable(core.configuration()['chemical_python'])
    source=json.loads(subprocess.check_output([python,'-B','-c',
        'import json;from tests.workbench.test_selection_transform import CartesianCrop;print(json.dumps(CartesianCrop.ethane()))'],cwd=ROOT,text=True))
    source_path=out/'snapshot-source.sdf';source_path.write_text(source['molblock']+'\n$$$$\n')
    source_hash=core.sha256(source_path);observations=[]
    for mode in ('unchanged_control','quantum_change','geometry_result','history_only_fault','post_write'):
        p.accept_molecule(copy.deepcopy(source),source_path,reset_history=True);s.refresh()
        s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
        s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1')
        s.threads.setValue(2);s.quantum_max_steps.setValue(33);s.quantum_options={};p.history.reset()
        if mode=='history_only_fault':
            request=s.current_request('model_info');request.pop('operation')
            request['structure_transform']=dict(mode='crop',phase='preview',minimum=[-10.]*3,maximum=[0.,10.,10.],
                boundary_actions=[dict(port=0,action='cap_hydrogen',length_angstrom=1.09,qm=True)])
            preview=core.chemical_request('model_geometry',**request)['crop_preview'];assert preview['ready']
            request['structure_transform'].update(phase='apply',preview_digest=preview['preview_digest'])
            assert s.commit(core.chemical_request('model_geometry',**request))
            s.total_charge.setText('0');s.multiplicity.setText('1')
        baseline=s.save_document(out/(mode+'-baseline.molcpmpass.json'));assert baseline,notices
        baseline_hash=core.sha256(baseline);initial=copy.deepcopy(s.current_request('model_info'));initial_draft=s.quantum_draft()
        candidate=None
        if mode=='geometry_result':
            request=s.current_request('model_geometry');point=copy.deepcopy(request['coordinates'][2]);point[0]+=.12
            request['coordinate_updates']=[dict(atom_id=request['atom_ids'][2],position=point)]
            candidate=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})
        target=out/(mode+'-selected.molcpmpass.json');boundary={};initial_stamp=s.stamp()
        def queued_update():
            try:
                if mode=='history_only_fault':
                    signature,state,size=p.history.entries[0];state=copy.deepcopy(state)
                    state['quantum_draft']['basis']='def2-svp'
                    p.history.entries[0]=(signature,state,len(json.dumps(state,sort_keys=True,allow_nan=False).encode()))
                    boundary.update(changed=True,current_stamp_unchanged=s.stamp()==initial_stamp)
                elif candidate is None:
                    s.basis.setText('def2-svp');boundary['changed']=s.quantum_draft()!=initial_draft
                else:boundary['changed']=s.commit(copy.deepcopy(candidate))is True and s.current_request('model_info')!=initial
            except Exception:boundary['error']=traceback.format_exc()
            finally:boundary['completed']=True
        def choose_destination(*_,**__):
            boundary['entered']=True
            if mode not in ('unchanged_control','post_write'):
                QTimer.singleShot(0,queued_update);wait(lambda:boundary.get('completed',False),20)
            return str(target),'MolCpmpass (*.molcpmpass.json)'
        real_open=Path.open
        class AfterClose:
            def __init__(self,stream):self.stream=stream
            def __enter__(self):return self.stream.__enter__()
            def __exit__(self,*args):
                value=self.stream.__exit__(*args);boundary['closed_actual_file']=target.is_file()
                QTimer.singleShot(0,queued_update);wait(lambda:boundary.get('completed',False),20)
                return value
        def open_with_update(path,*args,**kwargs):
            stream=real_open(path,*args,**kwargs)
            return AfterClose(stream)if mode=='post_write'and path==target and args and args[0]=='x'else stream
        with patch('czy_workbench.molecular_ui.QFileDialog.getSaveFileName',side_effect=choose_destination), \
                patch.object(Path,'open',open_with_update),patch.object(p.history,'mark_saved',wraps=p.history.mark_saved)as mark:
            saved=s.save_document();mark_calls=mark.call_count
        live=s.current_request('model_info');draft=s.quantum_draft();data=json.loads(target.read_text())if target.is_file()else None
        row=dict(mode=mode,boundary=boundary,target_written=target.is_file(),returned_path=str(saved)if saved else None,
            dirty_after_save=p.history.dirty,mark_saved_calls=mark_calls,
            live_coordinates=live['coordinates'],initial_coordinates=initial['coordinates'],
            saved_coordinates=data['molecule']['coordinates']if data else None,
            coordinate_snapshot_matches_live=data is not None and data['molecule']['coordinates']==live['coordinates'],
            quantum_snapshot_matches_live=data is not None and data['quantum']==draft,
            frozen_quantum_preserved=data is not None and data['quantum']==initial_draft,
            original_baseline_unchanged=core.sha256(baseline)==baseline_hash,
            input_scope='Chooser replaced by nested Qt event processing; real live edits/serializer/files. Post-write callback follows actual stream close. Historical-entry mutation is controlled fault injection, not a new valid archive or physical system-dialog/production-engine acceptance.')
        observations.append(row);core.atomic_json(out/'snapshot-observations.json',observations)
        check(mode+': actual destination handling preserves the original complete file',boundary.get('entered')and row['original_baseline_unchanged'])
        if mode=='unchanged_control':
            check('unchanged control writes the exact current document and alone acknowledges this complete save',
                row['target_written']and saved==target and mark_calls==1 and not p.history.dirty
                and row['coordinate_snapshot_matches_live']and row['quantum_snapshot_matches_live'])
        else:
            check(mode+': actual queued change occurs and never acknowledges a stale save',
                boundary.get('changed')and not boundary.get('error')and saved is None and mark_calls==0)
            if mode=='post_write':
                check('a change after actual file close preserves the written frozen snapshot and leaves current edits unsaved',
                    boundary.get('closed_actual_file')and row['target_written']and row['frozen_quantum_preserved']
                    and not row['quantum_snapshot_matches_live']and row['dirty_after_save'])
            else:check(mode+': changed chooser state refuses before file creation',not row['target_written'])
            if mode=='history_only_fault':check('exported-history-only mutation is detected even when the current document stamp is unchanged',boundary['current_stamp_unchanged'])
    p.accept_molecule(copy.deepcopy(source),source_path,reset_history=True);s.refresh();p.history.reset()
    p.model.coordinate_draft[(0,7)]='unfinished';before=copy.deepcopy(p.model.coordinate_draft)
    with patch('czy_workbench.molecular_ui.QFileDialog.getSaveFileName')as chooser:
        pending=s.save_document();chooser_count=chooser.call_count
    check('pending model-only coordinates refuse before opening the chooser and retain the draft',
        pending is None and chooser_count==0 and p.model.coordinate_draft==before and p.history.dirty)
    p.model.coordinate_draft.clear();p.source=out/'missing-origin.molcpmpass.json';missing=p.source
    saved=s.save_document(missing)
    check('complete saving never reuses a source pathname even if its original file is missing',saved is None and not missing.exists())
    check('the original analytic source remains byte-identical',core.sha256(source_path)==source_hash)
    result['save_snapshot']=dict(observations=observations,scientific_calculation_run=False,scientific_acceptance=False)


def run_persistence_boundary_workflow():
    """Synthetic I/O and identity witnesses; no force field or MD calculation."""
    wait(lambda:len(wb.settings.results)==9 and idle())
    from unittest.mock import patch
    python=core.executable(core.configuration()['chemical_python'])
    source=json.loads(subprocess.check_output([python,'-B','-c',
        'import json;from tests.workbench.test_selection_transform import CartesianCrop;print(json.dumps(CartesianCrop.ethane()))'],cwd=ROOT,text=True))
    atoms=[core.Atom(**row)for row in source['atoms']];boundaries=[];indices=[];original_hashes={}
    from PySide6.QtWidgets import QDialog,QLineEdit,QComboBox,QLabel,QDialogButtonBox
    qmmm=wb.qmmm
    for name,value in [('coordinate','retained-system.gro'),('topology','retained-system.top'),('mdp','retained.mdp'),('index','retained.ndx'),
            ('qm_group','RetainedQM'),('qm_charge','-2'),('qm_multiplicity','3'),('qm_plumed','retained-plumed.dat')]:getattr(qmmm,name).setText(value)
    qmmm.qm_method.setCurrentIndex(1);qmmm.editor.setPlainText('retained custom QM/MM input');qmmm.threads.setValue(2)
    def context():
        return copy.deepcopy(dict(fields={name:getattr(qmmm,name).text()for name in
            ('coordinate','topology','mdp','index','qm_group','qm_charge','qm_multiplicity','qm_plumed')},
            method=qmmm.qm_method.currentIndex(),editor=qmmm.editor.toPlainText(),threads=qmmm.threads.value(),
            input_source=str(qmmm.input_source)if qmmm.input_source else None,assets=qmmm.assets))
    original_context=context()
    def state():
        return copy.deepcopy(dict(document=p.history.capture(),draft=s.quantum_draft(),dirty=p.history.dirty,
            entries=p.history.entries,position=p.history.position,
            saved={key:value for key,value in vars(p.history).items()if key.startswith('saved_')}))
    def valid_draft():
        s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
        s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1')
        s.threads.setValue(2);s.quantum_max_steps.setValue(33);s.quantum_options={}
    unparsed=out/'unparsed.xyz';unparsed.write_text(core.xyz_text(atoms))
    large=out/'synthetic-MD-501.pdb'
    large.write_text(core.pdb_text([core.Atom(n+1,n+1,'C','C','SYN','A',str(n+1),3.*(n%20),3.*((n//20)%20),3.*(n//400))for n in range(501)]))
    periodic=out/'periodic-source.pdb';periodic.write_text('CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1           1\n'+core.pdb_text(atoms))
    original_hashes={str(path):core.sha256(path)for path in (unparsed,large,periodic)}
    for mode,path,count in [('unparsed',unparsed,8),('large_MD',large,501),('periodic',periodic,8)]:
        p.history.mark_saved();assert p.load(path);wait(idle)
        check(mode+': the real coordinate-file route loads the declared atom count without invented connectivity',
            len(p.model.atoms)==count and p.molblock is None and p.chemical_graph is None)
        extra={}
        if mode=='periodic':
            extra['CRYST1_present_in_source']=path.read_text().startswith('CRYST1')
            # Isolate the existing explicit-periodic-metadata guard after observing
            # that the actual simple-coordinate route has no molecular graph.
            graph=copy.deepcopy(source);graph.update(cell_angstrom=[[20.,0.,0.],[0.,20.,0.],[0.,0.,20.]],pbc=[True]*3)
            p.accept_molecule(graph,path,reset_history=True);s.refresh()
            extra['explicit_graph_metadata_injected_for_guard_only']=True
        valid_draft();p.history.reset()
        assert p.model.setData(p.model.index(0,0),Qt.Unchecked if p.model.atoms[0].qm else Qt.Checked,Qt.CheckStateRole)
        before=state();notice_count=len(notices);target=out/(mode+'-unsupported.molcpmpass.json')
        with patch('czy_workbench.molecular_ui.QFileDialog.getSaveFileName',return_value=(str(target),'MolCpmpass'))as chooser:
            returned=s.save_document();chooser_calls=chooser.call_count
        observation=dict(mode=mode,atoms=count,target_written=target.exists(),returned_path=str(returned)if returned else None,
            complete_state_preserved=state()==before,chooser_calls=chooser_calls,notices=notices[notice_count:],source_sha256=core.sha256(path),
            complete_save_shortcut_enabled=wb.desktop.commands['molecular_save'][0].isEnabled(),**extra)
        check(mode+': unsupported complete save refuses without writing or acknowledging scientific changes',
            returned is None and not target.exists()and chooser_calls==0 and observation['complete_state_preserved']and bool(observation['notices']))
        geometry=out/(mode+'-geometry.pdb')
        with patch('czy_workbench.ui.QFileDialog.getSaveFileName',return_value=(str(geometry),'PDB')):p.save()
        observation.update(geometry_written=geometry.is_file(),geometry_status=wb.status.text(),
            geometry_contains_CRYST1=geometry.is_file()and any(line.startswith('CRYST1')for line in geometry.read_text().splitlines()),
            source_unchanged=core.sha256(path)==original_hashes[str(path)])
        check(mode+': geometry export is a separate real artifact and leaves the source file intact',observation['geometry_written']and observation['source_unchanged'])
        boundaries.append(observation);core.atomic_json(out/'persistence-boundaries.json',boundaries)
    paired=out/'paired-original.pdb';paired.write_text(core.pdb_text(atoms));original_hashes[str(paired)]=core.sha256(paired)
    def export_index(label,mode='existing_coordinate',fmt='pdb',cancel=False,late=False):
        target=out/(label+'.ndx');before=state();notice_count=len(notices);dialog_observation={}
        expected_state=[before]
        def choose():
            dialog=app.activeModalWidget()
            try:
                assert isinstance(dialog,QDialog)and dialog.objectName()=='QMExportDialog'
                field=dialog.findChild(QLineEdit,'qm_export_path');mode_field=dialog.findChild(QComboBox,'qm_export_mode')
                format_field=dialog.findChild(QComboBox,'qm_export_format');preview=dialog.findChild(QLabel,'qm_export_preview')
                buttons=dialog.findChild(QDialogButtonBox,'qm_export_buttons');field.setText(str(target))
                mode_field.setCurrentIndex(mode_field.findData(mode));format_field.setCurrentIndex(format_field.findData(fmt));pump(.05)
                ok=buttons.button(QDialogButtonBox.Ok)
                dialog_observation.update(visible=dialog.isVisible(),preview=preview.text(),ok_enabled=ok.isEnabled(),
                    mode=mode_field.currentData(),coordinate_format=format_field.currentData(),title=dialog.windowTitle())
                if late:
                    s.basis.setText('def2-svp'if s.basis.text()!='def2-svp'else'sto-3g');expected_state[0]=state();dialog_observation['late_change']=True
                button=buttons.button(QDialogButtonBox.Cancel)if cancel or not ok.isEnabled()else ok
                assert button.isVisible()and button.isEnabled()
                QTest.mouseClick(button,Qt.LeftButton)
            except Exception:
                dialog_observation['error']=traceback.format_exc()
                if isinstance(dialog,QDialog):dialog.reject()
        timer=QTimer();timer.setSingleShot(True);timer.timeout.connect(choose);timer.start(60)
        p.save_qm();timer.stop();positions=[];mapping_path=Path(str(target)+'.mapping.json')
        metadata=json.loads(mapping_path.read_text())if target.is_file()and mapping_path.is_file()else None
        if target.is_file():
            active=False
            for line in target.read_text().splitlines():
                if line.startswith('['):active=line.strip()=='[ QMatoms ]'
                elif active:positions.extend(map(int,line.split()))
        coordinate_error=None;source_atoms=[];coordinate_path=Path(metadata['source'])if metadata else None
        if coordinate_path:
            try:source_atoms=core.load_simple_atoms(coordinate_path)
            except (ValueError,OSError,IndexError)as exc:coordinate_error=type(exc).__name__+': '+str(exc)
        selected=[a for a in p.model.atoms if a.qm];matched=bool(positions)and len(positions)==len(selected);mapped=[]
        precision=8 if metadata and metadata['coordinate_format']=='xyz'else 3
        for position,atom in zip(positions,selected):
            origin=source_atoms[position-1]if 1<=position<=len(source_atoms)else None
            compatible=origin is not None and origin.element==atom.element and all(getattr(origin,k)==float(format(getattr(atom,k),'.'+str(precision)+'f'))for k in ('x','y','z'))
            matched=matched and compatible;mapped.append(dict(position=position,live_element=atom.element,
                source_element=origin.element if origin else None,coordinate_match=compatible))
        whole=bool(source_atoms)and len(source_atoms)==len(p.model.atoms)and all(a.element==b.element and
            all(getattr(b,k)==float(format(getattr(a,k),'.'+str(precision)+'f'))for k in ('x','y','z'))for a,b in zip(p.model.atoms,source_atoms))
        row=dict(case=label,source=str(p.source),source_suffix=p.source.suffix,source_sha256=core.sha256(p.source),
            mode=mode,format=fmt,export_written=target.is_file(),positions=positions,mapping=mapped,source_coordinate_error=coordinate_error,
            selected_source_positions_match_live=matched,whole_vector_matches_live=whole,document_state_unchanged=state()==expected_state[0],
            context_unchanged=context()==original_context,dialog=dialog_observation,notices=notices[notice_count:],status=wb.status.text(),
            metadata=metadata,coordinate_file=str(coordinate_path)if coordinate_path else None)
        indices.append(row);core.atomic_json(out/'index-source-pairing.json',indices)
        check(label+': actual export dialog is visible and completes without a test-driver error',dialog_observation.get('visible')and not dialog_observation.get('error'))
        check(label+': artifact export leaves the scientific document and all populated QM/MM settings unchanged',row['document_state_unchanged']and row['context_unchanged'])
        if mode=='paired'and not cancel and not late and dialog_observation.get('ok_enabled'):
            paths=core._qm_bundle_paths(target,fmt)
            check(label+': both output names are visible before acceptance and all4real files exist',
                paths['coordinate'].name in dialog_observation['preview']and paths['index'].name in dialog_observation['preview']and all(p.is_file()for p in paths.values()))
        return row
    p.history.mark_saved();assert p.load(unparsed);wait(idle);valid_draft();p.history.reset()
    check('the actual simple-coordinate route has unknown current-model metadata despite a readable nonperiodic origin',
        p.chemical_graph is None and core.source_snapshot(unparsed)['periodic_record']is False)
    assert p.model.setData(p.model.index(0,0),Qt.Checked,Qt.CheckStateRole)
    unknown=export_index('unparsed-unknown-current-model','paired','xyz')
    unknown_paths=core._qm_bundle_paths(out/'unparsed-unknown-current-model.ndx','xyz')
    check('unknown current-model periodicity disables paired export before any output reservation',
        not unknown['dialog']['ok_enabled']and not any(path.exists()for path in unknown_paths.values())
        and '尚不能确认当前结构的周期信息'in unknown['dialog']['preview'])
    original=export_index('unparsed-original-index-control','existing_coordinate','xyz')
    check('the same unparsed document can still export an index against its verified unchanged coordinates',
        original['export_written']and original['whole_vector_matches_live']and original['selected_source_positions_match_live'])
    p.accept_molecule(copy.deepcopy(source),paired,reset_history=True);s.refresh();valid_draft()
    for n in range(len(p.model.atoms)):assert p.model.setData(p.model.index(n,0),Qt.Checked if n==0 else Qt.Unchecked,Qt.CheckStateRole)
    baseline=export_index('original-coordinate-control')
    check('the original coordinate source really pairs the selected carbon with its emitted position',baseline['export_written']and baseline['selected_source_positions_match_live'])
    request=s.current_request('model_geometry');request['structure_transform']=dict(mode='reorder',atom_ids=list(reversed(request['atom_ids'])))
    reordered=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})
    assert s.commit(reordered)is True,notices
    check('the actual owner adopts reversed stable identities without rewriting the original coordinate source',
        p.chemical_graph['atom_ids']==list(reversed(source['atom_ids']))and p.source==paired and core.sha256(paired)==original_hashes[str(paired)])
    refused=export_index('reordered-live-coordinate-source')
    check('reordered atoms cannot export an index against the old coordinate order',not refused['export_written']and not refused['dialog']['ok_enabled']and bool(refused['dialog']['preview']))
    w.presentation.set_language('en',persist=False);pump(.08)
    paired_result=export_index('reordered-current-pair','paired')
    check('a reordered current snapshot produces a correct complete coordinate-index pair in English',paired_result['export_written']and paired_result['whole_vector_matches_live']and paired_result['selected_source_positions_match_live']and'Current coordinates'in paired_result['status'])
    w.presentation.set_language('zh_CN',persist=False)
    archive=s.save_document(out/'reordered-complete.molcpmpass.json');assert archive,notices
    assert s.open_document(archive)is not False;wait(idle)
    check('the actual complete archive route changes the current source to the opened work document',p.source==archive)
    refused=export_index('reopened-work-document-source')
    check('a work archive is never silently treated as an existing coordinate source',not refused['export_written']and not refused['dialog']['ok_enabled'])
    current=export_index('reopened-current-pair','paired','xyz')
    check('a reopened archive pairs current coordinates and keeps JSON only as origin',current['export_written']and current['whole_vector_matches_live']
        and current['metadata']['origin_source']==str(archive)and current['metadata']['source']!=str(archive))
    canceled=export_index('canceled-pair','paired',cancel=True)
    check('actual Cancel creates no coordinate or selection output',not canceled['export_written']and not core._qm_bundle_paths(out/'canceled-pair.ndx','pdb')['coordinate'].exists())
    late=export_index('late-document-change','paired',late=True)
    check('a real draft change while the selection dialog is open refuses before writing any files',not late['export_written']and bool(late['notices']))
    result['persistence_boundaries']=dict(boundaries=boundaries,indices=indices,scientific_acceptance=False,
        synthetic_capacity_fixture=True,scientific_calculation_run=False,coordinate_precision='actual PDB3/XYZ8 decimal projection; no broad tolerance',all_QMMM_context_preserved=context()==original_context)
    check('all original synthetic coordinate files remain byte-identical',all(core.sha256(path)==digest for path,digest in original_hashes.items()))
    check('no exported QM index claims a coordinate source that disagrees with its selected live atoms',
        all(not row['export_written']or row['selected_source_positions_match_live']and row['whole_vector_matches_live']for row in indices))


try:
    focus_before=w.isActiveWindow();app.processEvents();app.setActiveWindow(w);wait(w.isActiveWindow,2)
    core.atomic_json(out/'window-focus.json',dict(activation_method='Explicit Qt application focus for QTest; compositor not accepted',active_before=focus_before,active_after=w.isActiveWindow(),focus_class=type(app.focusWidget()).__name__ if app.focusWidget() else None))
    if args.persistence_boundaries:run_persistence_boundary_workflow()
    elif args.save_snapshot:run_save_snapshot_workflow()
    elif args.save_export_contract:run_save_export_contract_workflow()
    elif args.crop_custody:
        run_crop_custody_workflow();run_repeated_crop_custody_workflow()
    elif args.crop_interface:run_crop_interface_workflow()
    elif args.crop_history:run_crop_history_workflow()
    elif args.atom_order:run_atom_order_workflow()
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
