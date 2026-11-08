"""Real desktop interactions and ordinary molecular calculations, isolated outputs."""
import argparse,copy,json,math,os,sys,time,traceback,threading
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);parser.add_argument('--reuse-cp2k',action='store_true')
parser.add_argument('--cp2k-evidence',type=Path,help='Reuse the explicitly named completed CP2K regression; record its original provenance')
args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import Qt,QTimer,QEventLoop,QPoint
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QPushButton,QInputDialog,QMessageBox,QStyle,QStyleOptionComboBox,QCheckBox
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.molecular_geometry import coordinate_value,constraint_observations
core.SETTINGS=out/'settings.json'
app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json')
w.resize(1440,960);w.show();w.activateWindow()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];wb.notice=notices.append
plots=[];wb.plot=lambda *a,**k:plots.append(a)
result={'checks':[],'errors':[],'research_originals_modified':False,'production_scientific_validation':False}
requests=out/'native-requests';requests.mkdir();request_lock=threading.Lock();request_count=0
original_request=core.chemical_request
def audited_request(operation,**kwargs):
    global request_count
    if operation not in {'model_geometry','model_optimize'}:return original_request(operation,**kwargs)
    with request_lock:request_count+=1;ordinal=request_count
    payload=dict(operation=operation,**kwargs);before=copy.deepcopy(payload)
    core.atomic_json(requests/('%03d-request.json'%ordinal),payload)
    try:
        reply=original_request(operation,**kwargs);core.atomic_json(requests/('%03d-response.json'%ordinal),dict(value=reply))
        assert payload==before;return reply
    except Exception as error:
        core.atomic_json(requests/('%03d-response.json'%ordinal),dict(error=str(error)));raise
core.chemical_request=audited_request
def pump():
    loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
def wait(predicate,seconds=90):
    deadline=time.monotonic()+seconds
    while time.monotonic()<deadline:
        pump()
        if predicate():return
    raise TimeoutError(repr(notices))
def idle():return not wb.pending and not wb.controller.busy() and s.job is None and not s.drawing_busy
def check(name,condition):
    if not condition:raise AssertionError(name+': '+repr(notices))
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def xyz():return [[a.x,a.y,a.z] for a in p.model.atoms]
def select(indices):
    for i,n in enumerate(indices):p.pick(n+1,additive=i>0)
    pump()
def click(widget):
    if isinstance(widget,QCheckBox):QTest.mouseClick(widget,Qt.LeftButton,pos=QPoint(10,widget.height()//2))
    else:QTest.mouseClick(widget,Qt.LeftButton)
    pump()
def load(smiles):
    source=core.chemical_request('from_smiles',smiles=smiles);p.accept_molecule(source,reset_history=True);pump();return source
def reset_geometry(d):
    if d.lock_definition.isChecked():click(d.lock_definition)
    d.side.setCurrentIndex(d.side.findData('last'))
    for mode in d.side_modes.values():mode.setCurrentIndex(mode.findData('branch'))
    d.refresh()
def current_edit():return p.chemical_graph['coordinate_provenance']['last_change']
def last_response():return json.loads(sorted(requests.glob('*-response.json'))[-1].read_text())['value']
try:
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    project=out/'teaching_project';project.mkdir();w.project_path_input.setText(str(project));wb.navigate('structure')
    source=load('[13CH3]CCC');old=xyz();ids=list(p.chemical_graph['atom_ids'])
    select([0,1]);s.show_geometry_tools();d=s.geometry_dialog;d.side.setCurrentIndex(d.side.findData('both'))
    snapshot=copy.deepcopy(p.history.capture());stamp=s.stamp();position=p.history.position
    check('untouched target uses actual source precision rather than the spinbox projection',d.target_value()==coordinate_value(old,'B',[0,1]))
    click(d.apply_button);wait(idle)
    check('untouched balanced edit leaves document history and source stamp exact',p.history.capture()==snapshot and s.stamp()==stamp and p.history.position==position and '未产生编辑' in notices[-1])
    for kind,count,delta in [('B',2,.06),('A',3,7.),('D',4,23.)]:
        select(list(range(count)));before=xyz();initial=coordinate_value(before,kind,list(range(count)))
        target=(initial+delta+180)%360-180 if kind=='D' else initial+delta
        d.target.setValue(target);target=d.target.value();position=p.history.position
        click(d.apply_button);wait(idle);meta=current_edit();after=xyz()
        check('actual balanced '+kind+' reaches target and retains equal geometric fractions',abs((coordinate_value(after,kind,list(range(count)))-target+180)%360-180)<1e-8 and meta['fractions']=={'first':.5,'last':.5})
        check('balanced '+kind+' adopted scientific fields equal the actual worker reply',all(p.chemical_graph[k]==last_response()[k] for k in ('atom_ids','bonds','isotope_numbers','formal_charges')) and after==[[a[k] for k in ('x','y','z')] for a in last_response()['atoms']])
        check('balanced '+kind+' keeps each side rigid and anchors exact',all(abs(math.dist(before[ids.index(a)],before[ids.index(b)])-math.dist(after[ids.index(a)],after[ids.index(b)]))<1e-11 for group in meta['side_atom_ids'].values() for a in group for b in group) and all(before[ids.index(i)]==after[ids.index(i)] for i in meta['anchor_ids']))
        p.history.move(-1);check('balanced '+kind+' is one undo transaction',xyz()==before and p.history.position==position)
        p.history.move(1);check('balanced '+kind+' redo restores the accepted geometry exactly',xyz()==after)
    reset_geometry(d);source=load('C1CCCCC1');old=xyz();ids=source['atom_ids']
    select([0]);s.freeze(True);select([0,1]);d.side.setCurrentIndex(d.side.findData('both'));d.target.setValue(math.dist(*old[:2])+.04)
    snapshot=copy.deepcopy(p.history.capture());position=p.history.position;count=len(notices);click(d.apply_button);wait(idle)
    check('cyclic automatic split refuses without changing source or history',len(notices)==count+1 and '闭环' in notices[-1] and p.history.capture()==snapshot and p.history.position==position)
    for mode in d.side_modes.values():mode.setCurrentIndex(mode.findData('endpoint'))
    target=d.target.value();click(d.apply_button);wait(idle)
    check('explicit ring endpoint edit transfers all change away from frozen first endpoint',current_edit()['fractions']=={'first':0.,'last':1.} and xyz()[0]==old[0] and xyz()[2:]==old[2:] and abs(math.dist(*xyz()[:2])-target)<1e-8 and bool(current_edit()['boundary_connection_changes']))
    click(d.add_button);ring_constraints=copy.deepcopy(p.chemical_graph['internal_constraints'])
    d.table.selectRow(0)
    for _ in range(22):pump()
    check('periodic language presentation preserves the user constraint-row selection',[i.row() for i in d.table.selectionModel().selectedRows()]==[0])
    optimize=next(b for b in d.findChildren(QPushButton) if b.text()=='按这些约束优化');click(optimize);wait(idle)
    meta=s.last_result['optimization']
    check('actual ring constrained optimization converges without penalty energy or moving frozen endpoint',meta['converged'] and not meta['penalty_energy_used'] and meta['max_projected_gradient']<1e-3 and xyz()[0]==old[0] and all(r['satisfied'] for r in constraint_observations(xyz(),ids,ring_constraints)))
    ring_points=xyz();saved=s.save_document(out/'endpoint-ring.molcpmpass.json');p.history.mark_saved();s.new_molecule()
    check('endpoint-edited constrained ring archive reopens through the actual document loader',s.open_document(saved));wait(idle)
    check('ring archive retains full coordinates constraints and frozen identities',xyz()==ring_points and p.chemical_graph['internal_constraints']==ring_constraints and p.chemical_graph['frozen_atom_ids']==ids[:1] and p.chemical_graph['atom_ids']==ids)
    from tests.workbench.test_fragment_graft import chelate_pair
    reset_geometry(d);source,_,_,_=chelate_pair();p.accept_molecule(source,reset_history=True);pump();old=xyz();ids=source['atom_ids']
    roots=[i for i,a in enumerate(source['atoms']) if a['element']=='N'];metal=len(ids)-1
    select([metal]);s.freeze(True);select([roots[0],metal,roots[1]])
    d.side.setCurrentIndex(d.side.findData('both'));click(d.lock_definition);measured=list(d.locked_definition[1])
    for label,root in zip(('first','last'),roots):select([root]);click(d.side_capture[label])
    check('locked internal coordinate survives independent physical side capture with terminal H',d.selection_definition()[1]==measured and all(d.side_modes[k].currentData()=='selection' and len(v)>1 for k,v in d.side_groups.items()))
    target=d.selection_definition()[3]+5.;d.target.setValue(target);target=d.target.value();click(d.apply_button);wait(idle)
    check('real chelate group angle edit preserves directed connections and frozen metal',abs(coordinate_value(xyz(),'A',[roots[0],metal,roots[1]])-target)<1e-8 and xyz()[metal]==old[metal] and p.chemical_graph['bonds']==source['bonds'] and p.chemical_graph['formal_charges']==source['formal_charges'])
    check('chelate selected groups come from the actual native request',current_edit()['side_atom_ids']==d.side_groups and bool(current_edit()['boundary_connection_changes']))
    before=copy.deepcopy(p.history.capture());click(optimize);wait(idle);record=copy.deepcopy(wb.controller.records[-1])
    core.atomic_json(out/'chelate-unsupported-optimization.json',record)
    check('metal geometry is not accepted as unsupported MMFF energy optimization',record['status']=='process_failed' and record['returncode']==1 and p.history.capture()==before and '配位' in d.status.text() and '未采用' in d.status.text())
    w.presentation.set_language('en',persist=False);pump()
    option=QStyleOptionComboBox();d.side.initStyleOption(option)
    text_rect=d.side.style().subControlRect(QStyle.CC_ComboBox,option,QStyle.SC_ComboBoxEditField,d.side)
    check('balanced English control and side guidance translate and fit the actual styled text area',d.side.currentText()=='Move both sides equally' and d.side.fontMetrics().horizontalAdvance(d.side.currentText())<=text_rect.width() and d.lock_definition.text()=='Keep this coordinate while selecting side atoms')
    widgets=[d.target,d.side,d.apply_button,d.add_button]
    check('English geometry controls do not overlap adjacent input or action buttons',all(a.geometry().right()<b.geometry().left() for a,b in zip(widgets,widgets[1:])))
    for label,mode in d.side_modes.items():
        option=QStyleOptionComboBox();mode.initStyleOption(option)
        rect=mode.style().subControlRect(QStyle.CC_ComboBox,option,QStyle.SC_ComboBoxEditField,mode)
        check(label+' explicit selection mode fits its styled English control',mode.fontMetrics().horizontalAdvance(mode.currentText())<=rect.width())
    check('optimization refusal explains the actual unsupported connection in English','dative or zero-order' in d.status.text() and 'not adopted' in d.status.text())
    d.grab().save(str(out/'balanced-geometry-en.png'));w.presentation.set_language('zh_CN',persist=False);pump()
    reset_geometry(d)
    collision=core.chemical_request('edit_graph',atoms=[dict(element=e,charge=0,x=x,y=0.,z=0.,properties=dict(no_implicit=True)) for e,x in [('H',0.),('H',.74),('He',1.)]],bonds=[dict(a=1,b=2,kind='covalent',order='1')],add_hydrogens=False)
    p.accept_molecule(collision,reset_history=True);pump();select([0,1]);snapshot=copy.deepcopy(p.history.capture())
    for side,target in [('last',1.),('both',1.26)]:
        d.side.setCurrentIndex(d.side.findData(side));d.target.setValue(target);count=len(notices);click(d.apply_button);wait(idle)
        check('native '+side+' edit refuses actual H-He overlap without changing the document',len(notices)==count+1 and '重合' in notices[-1] and p.history.capture()==snapshot)
    reset_geometry(d);source=load('CCCC');old=xyz();ids=list(p.chemical_graph['atom_ids']);select([0,1])
    d.target.setValue(1.7);click(d.apply_button);wait(idle)
    check('real dialog edits a branch bond to 1.7 angstrom',abs(coordinate_value(xyz(),'B',[0,1])-1.7)<1e-8)
    p.history.move(-1);check('one undo restores the entire old geometry',xyz()==old)
    p.history.move(1);select([0,1]);d.target.setValue(1.7);click(d.add_button)
    select([0,1,2,3]);d.target.setValue(60);click(d.add_button)
    select([0]);s.freeze(True);select([0,1,2,3]);frozen=xyz()[0]
    check('constraints and freezes share stable original atom identities',len(p.chemical_graph['internal_constraints'])==2 and p.chemical_graph['atom_ids']==ids)
    optimize=next(b for b in d.findChildren(QPushButton) if b.text()=='按这些约束优化');click(optimize);wait(idle)
    meta=s.last_result['optimization']
    check('real desktop job converges on exact bond and torsion targets',meta['converged'] and meta['constraints_satisfied'] and meta['max_projected_gradient']<1e-3)
    check('frozen coordinate stays bit-for-bit identical after constrained optimization',xyz()[0]==frozen)
    core.atomic_json(out/'constrained-optimization.json',s.last_result)
    s.engine.setCurrentIndex(s.engine.findData('orca'));s.total_charge.setText('0');s.multiplicity.setText('1')
    bundle=s.preview_quantum();check('ORCA input includes internal and Cartesian constraints',bundle and '{ D 0 1 2 3' in bundle['text'] and '{ C 0 C }' in bundle['text'])
    s.engine.setCurrentIndex(s.engine.findData('gaussian'));bundle=s.preview_quantum()
    check('Gaussian uses current constrained geometry and one-based ModRedundant identities',bundle and 'D 1 2 3 4 F' in bundle['text'])
    s.engine.setCurrentIndex(s.engine.findData('cp2k'));count=len(notices);s.preview_quantum()
    check('unsupported CP2K internal constraints are blocked instead of dropped',len(notices)==count+1 and '内坐标' in notices[-1])
    count=len(notices);s.send_to_md();check('MD handoff cannot silently discard modeling constraints',len(notices)==count+1 and '约束' in notices[-1])
    saved=s.save_document(out/'constrained.molcpmpass.json');check('saved document marks all geometry and constraints saved',saved and not p.history.dirty)
    s.total_charge.setText('2');check('changing only the electronic-state draft is an unsaved document change',p.history.dirty)
    p.history.mark_saved();s.new_molecule();check('portable constrained document can be reopened',s.open_document(saved));wait(idle)
    check('constraints, freezes, method and electronic state restore together',len(p.chemical_graph['internal_constraints'])==2 and p.chemical_graph['frozen_atom_ids']==ids[:1] and s.total_charge.text()=='0' and not p.history.dirty)
    select([0,1,2,3]);d.refresh();w.grab().save(str(out/'geometry-main.png'));d.grab().save(str(out/'geometry-tools.png'))
    d.hide()
    if args.reuse_cp2k or args.cp2k_evidence:
        previous=args.cp2k_evidence.resolve() if args.cp2k_evidence else out.parent/'desktop-first';evidence=json.loads((previous/'progress.json').read_text())
        expected=['real CP2K water optimization still completes and reads back','CP2K round trip retains the frozen oxygen','changed charge draft prevents automatic adoption of an older CP2K geometry']
        assert all(name in evidence['checks'] for name in expected)
        runs=list(previous.glob('teaching_project/workbench_runs/*cp2k*/run.json'))
        assert len(runs)==2 and all(json.loads(f.read_text())['status']=='process_succeeded' for f in runs)
        result['reused_cp2k_execution_evidence']=[str(f) for f in runs]
        result['reused_cp2k_parent']=str(previous)
    else:
        # Real CP2K ordinary water regression, with a separate source/settings race.
        source=load('O');s.engine.setCurrentIndex(s.engine.findData('cp2k'));s.total_charge.setText('0');s.multiplicity.setText('1')
        select([0]);s.freeze(True);before=xyz();s.start_quantum();wait(idle,180)
        check('real CP2K water optimization still completes and reads back',s.external_result and s.external_result['normal'] and s.external_result['optimized'])
        check('CP2K round trip retains the frozen oxygen',math.dist(before[0],xyz()[0])<2e-5)
        run=copy.deepcopy(wb.controller.records[-1]);core.atomic_json(out/'cp2k-record.json',run)
        p.history.mark_saved();source=load('O');s.total_charge.setText('0');s.multiplicity.setText('1');before=xyz();s.start_quantum();s.total_charge.setText('2');wait(idle,180)
        check('changed charge draft prevents automatic adoption of an older CP2K geometry',xyz()==before and any('计算设置已修改' in n for n in notices))
    # Explicitly selected output jobs keep their own bytes and state.
    p.history.mark_saved();load('O');s.total_charge.setText('0');s.multiplicity.setText('1')
    sample='O   R   C   A\nFINAL SINGLE POINT ENERGY -7.512345D+01\nTHE OPTIMIZATION HAS CONVERGED\nCARTESIAN COORDINATES (ANGSTROEM)\n--------------------------\nO 0 0 0\nH 0 0 0.97\nH 0.94 0 -0.25\n\nORCA TERMINATED NORMALLY\n'
    f=out/'two-jobs.out';f.write_text(sample+'O   R   C   A\nFINAL SINGLE POINT ENERGY -76.0\n')
    original=QInputDialog.getItem;QInputDialog.getItem=lambda *a,**k:(a[3][0],True)
    try:parsed=s.import_quantum_output(str(f))
    finally:QInputDialog.getItem=original
    check('multi-job import adopts explicitly selected job data without mixing the tail',parsed and parsed['selected_job_index']==0 and parsed['energies']==[-75.12345] and len(parsed['jobs'])==2)
    proof=parsed['source_proof'];f.write_text('original later changed by a test fixture')
    check('import retains an independent immutable source snapshot',Path(proof['snapshot_path']).is_file() and core.sha256(Path(proof['snapshot_path']))==proof['sha256'])
    s.total_charge.setText('2');before=xyz();s.adopt_external()
    check('external result cannot be applied after electronic-state change',xyz()==before and '计算设置已变化' in notices[-1])
    s.total_charge.setText('0');original=QMessageBox.question;QMessageBox.question=lambda *a,**k:QMessageBox.Yes
    try:s.adopt_external();wait(idle)
    finally:QMessageBox.question=original
    check('selected output geometry keeps source checksum and user mapping confirmation',p.chemical_graph.get('coordinate_provenance',{}).get('source_sha256')==proof['sha256'])
    saved=s.save_document(out/'adopted.molcpmpass.json');check('coordinate provenance is included in portable molecule state',json.loads(saved.read_text())['molecule']['coordinate_provenance']['source_sha256']==proof['sha256'])
    result['notices']=notices;result['passed']=True
except Exception:
    result['errors'].append(traceback.format_exc());result['passed']=False;w.grab().save(str(out/'failure.png'))
    if s.geometry_dialog:
        s.geometry_dialog.grab().save(str(out/'failure-geometry.png'))
        result['geometry_controls']=dict(visible=s.geometry_dialog.isVisible(),lock_enabled=s.geometry_dialog.lock_definition.isEnabled(),lock_checked=s.geometry_dialog.lock_definition.isChecked(),selection=s.geometry_dialog.selection.text())
finally:
    core.atomic_json(out/'result.json',result)
    p.history.mark_saved();w.close();app.processEvents()
if not result.get('passed'):raise SystemExit(1)
