"""Native coordinate drafts, shared geometry gates and source/result custody."""
import argparse,copy,json,math,os,sys,time,traceback,threading
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import Qt,QEventLoop,QTimer,QPoint
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QLineEdit,QMessageBox,QFileDialog
import numpy as np
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.molecular_geometry import coordinate_value
from tests.workbench.test_fragment_transfer import source_request
core.SETTINGS=out/'settings.json';app=QApplication([]);project=out/'project';project.mkdir()
w,_=create_window(app,str(project),native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();w.raise_();w.activateWindow()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];wb.notice=notices.append
result=dict(checks=[],errors=[],qt_platform=app.platformName(),launches=[])
requests=out/'native-requests';requests.mkdir();request_lock=threading.Lock();request_count=0
original_request=core.chemical_request;original_async=wb.async_call
def audited_request(operation,**kwargs):
    global request_count
    if operation!='model_geometry':return original_request(operation,**kwargs)
    with request_lock:request_count+=1;ordinal=request_count
    payload=dict(operation=operation,**kwargs);before=copy.deepcopy(payload)
    core.atomic_json(requests/('%03d-request.json'%ordinal),payload)
    try:
        reply=original_request(operation,**kwargs);core.atomic_json(requests/('%03d-response.json'%ordinal),dict(value=reply))
        assert payload==before;return reply
    except Exception as error:
        core.atomic_json(requests/('%03d-response.json'%ordinal),dict(error=str(error)));raise
def audited_async(function,done,resource=True):
    if 'drain_coordinate_edits.<locals>.calculate' in function.__qualname__:
        result['launches'].append(dict(controller_busy=wb.controller.busy(),other_pending=bool(wb.pending),resource=resource))
    return original_async(function,done,resource)
core.chemical_request=audited_request;wb.async_call=audited_async
def pump(t=.02):
    loop=QEventLoop();QTimer.singleShot(max(1,int(t*1000)),loop.quit);loop.exec()
def wait(predicate,seconds=60):
    until=time.monotonic()+seconds
    while time.monotonic()<until:
        pump()
        if predicate():return
    raise TimeoutError(str(notices[-5:])+str(s.coordinate_error))
def idle():return not wb.pending and not wb.controller.busy() and s.job is None and s.coordinate_worker is None
def check(name,value):
    if not value:raise AssertionError(name)
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def click(button):QTest.mouseClick(button,Qt.LeftButton);pump(.01)
def adopt(graph):
    s.cancel_coordinate_edits();p.history.mark_saved();p.accept_molecule(copy.deepcopy(graph));p.history.reset();p.filter.clear();pump(.03)
def xyz():return [[a.x,a.y,a.z] for a in p.model.atoms]
def draft_points(points):
    for row,point in enumerate(points):
        for axis,value in enumerate(point):
            if value!=getattr(p.model.atoms[row],'xyz'[axis]):assert p.model.setData(p.model.index(row,axis+7),value)
def apply_success():
    click(s.coordinate_apply);wait(lambda:idle() and s.coordinate_draft is None)
def apply_failure(fragment):
    click(s.coordinate_apply);wait(lambda:idle() and bool(s.coordinate_error))
    check('shared final geometry rejects '+fragment,fragment in s.coordinate_error)
def escape():p.table.setFocus();QTest.keyClick(p.table,Qt.Key_Escape);pump(.03)
def answer_cancel():
    dialog=app.activeModalWidget()
    if isinstance(dialog,QMessageBox):click(dialog.button(QMessageBox.Cancel))
    else:QTimer.singleShot(20,answer_cancel)
try:
    wait(lambda:len(wb.settings.results)==9 and idle())
    wb.navigate('structure');wb.desktop.focus_atoms();p.splitter.setSizes([500,900]);w.raise_();w.activateWindow();wait(lambda:p.table.isVisible())
    source=core.chemical_request('from_smiles',smiles='[2H]O');ids=source['atom_ids'];points=[[a[k] for k in ('x','y','z')] for a in source['atoms']]
    center=next(i for i,a in enumerate(source['atoms']) if a['element']=='O')
    for i,a in enumerate(source['atoms']):a.update(name='table-'+str(i),chain='B',residue='LIG',resid='8A',serial=41+i)
    source['frozen_atom_ids']=[ids[center]];source['atoms'][center]['qm']=True
    source['internal_constraints']=[dict(kind='B',atom_ids=ids[:2],target=math.dist(*points[:2]))]
    adopt(source);original=p.history.capture();stamp=s.stamp();core.atomic_json(out/'source-initial.json',original)
    value=p.model.data(p.model.index(center,7),Qt.EditRole)
    check('EditRole retains complete floating precision without changing compact display',float(value)==points[center][0] and p.model.data(p.model.index(center,7),Qt.DisplayRole)==format(points[center][0],'.5f'))
    p.model.setData(p.model.index(center,7),value)
    check('confirming the untouched full-precision cell is an exact no-op',s.coordinate_draft is None and s.stamp()==stamp and p.history.capture()==original and p.history.position==0)
    for invalid in (True,float('nan'),float('inf'),'bad','10000'):
        check('invalid coordinate input is rejected '+str(invalid),not p.model.setData(p.model.index(center,7),invalid) and s.coordinate_draft is None and p.history.capture()==original)
    p.filter.setText('O');pump(.04);index=p.proxy.index(0,7);check('actual filtered table maps to original oxygen identity',p.proxy.mapToSource(index).row()==center)
    p.table.scrollTo(index);pump(.04);p.table.setCurrentIndex(index);p.table.setFocus();QTest.keyClick(p.table,Qt.Key_F2)
    wait(lambda:any(c.isVisible() for c in p.table.findChildren(QLineEdit)),5)
    editor=next(c for c in p.table.findChildren(QLineEdit) if c.isVisible());QTest.keyClick(editor,Qt.Key_A,Qt.ControlModifier);QTest.keyClicks(editor,repr(points[center][0]+.2));QTest.keyClick(editor,Qt.Key_Return);pump(.03)
    check('physical delegate entry stages only a visible draft without moving frozen source or history',s.coordinate_draft is not None and p.model.coordinate_draft[(center,7)]==points[center][0]+.2 and p.history.capture()==original and p.history.position==0 and p.history.dirty)
    with patch.object(QFileDialog,'getSaveFileName',side_effect=AssertionError('Unconfirmed draft reached file picker')):p.save()
    check('unconfirmed coordinates cannot silently export the confirmed body',notices[-1]=='请先应用或取消原子表中的坐标修改')
    try:s.current_request('model_optimize');raise AssertionError('Unconfirmed draft reached model calculation')
    except ValueError:pass
    apply_failure('冻结')
    check('failed frozen edit retains correction draft and exact source graph/marks/constraint',s.coordinate_draft is not None and p.history.capture()==original and p.history.position==0)
    w.presentation.set_language('en',persist=False);pump(.04)
    check('pending table controls, reason and cell hint translate without changing draft or source',s.coordinate_apply.text()=='Apply coordinates' and s.coordinate_cancel.text()=='Cancel edits' and 'unfreeze it explicitly' in s.coordinate_status.text() and p.model.data(p.model.index(center,7),Qt.ToolTipRole).startswith('Unapplied coordinates') and p.history.capture()==original)
    w.resize(1024,768);pump(.1)
    core.atomic_json(out/'compact-geometry.json',dict(window=[w.width(),w.height()],table_viewport=[p.table.viewport().width(),p.table.viewport().height()],table_height=p.table.height(),table_minimum=p.table.minimumHeight(),row_height=p.table.verticalHeader().defaultSectionSize(),controls=[s.coordinate_controls.width(),s.coordinate_controls.height()],table_bottom=p.table.geometry().bottom(),controls_top=s.coordinate_controls.geometry().top(),qm_toolbar_visible=p.qm_toolbar.isVisible(),measurement_visible=p.measurement.isVisible()))
    check('pending coordinate controls fit a compact screen without hiding Apply or Cancel',w.width()==1024 and w.height()==768 and p.table.height()>=p.table.minimumHeight() and p.table.viewport().height()>=p.table.verticalHeader().defaultSectionSize() and p.table.geometry().bottom()<s.coordinate_controls.geometry().top() and all(b.isVisible() and s.coordinate_controls.rect().contains(b.mapTo(s.coordinate_controls,QPoint(0,0))) and s.coordinate_controls.rect().contains(b.mapTo(s.coordinate_controls,QPoint(b.width()-1,b.height()-1))) and w.rect().contains(b.mapTo(w,QPoint(b.width()-1,b.height()-1))) for b in (s.coordinate_apply,s.coordinate_cancel)))
    w.grab().save(str(out/'table-draft-compact-english.png'));w.resize(1440,960);pump(.05)
    s.coordinate_controls.grab().save(str(out/'table-draft-english.png'));w.presentation.set_language('zh_CN',persist=False)
    QTimer.singleShot(20,answer_cancel);w.close();pump(.04)
    check('closing cannot discard a pending coordinate draft without the existing dirty confirmation',w.isVisible() and s.coordinate_draft is not None and p.history.capture()==original)
    p.table.scrollTo(index);p.table.setCurrentIndex(index);p.table.setFocus();QTest.keyClick(p.table,Qt.Key_F2);wait(lambda:any(c.isVisible() for c in p.table.findChildren(QLineEdit)),5)
    editor=next(c for c in p.table.findChildren(QLineEdit) if c.isVisible());QTest.keyClick(editor,Qt.Key_A,Qt.ControlModifier);QTest.keyClicks(editor,repr(points[center][0]+.3));QTest.keyClick(editor,Qt.Key_Escape);pump(.03)
    check('Escape in an active cell editor cancels its typing while retaining the earlier coordinate draft',s.coordinate_draft is not None and p.model.coordinate_draft[(center,7)]==points[center][0]+.2 and p.history.capture()==original)
    escape();check('table Escape cancels failed draft without an undo entry and restores QM controls',s.coordinate_draft is None and p.history.capture()==original and p.history.position==0 and p.qm_toolbar.isVisible())
    for smiles,kind,count in [('O','B',2),('O','A',3),('CCCC','D',4)]:
        graph=core.chemical_request('from_smiles',smiles=smiles);coords=[[a[k] for k in ('x','y','z')] for a in graph['atoms']]
        graph['internal_constraints']=[dict(kind=kind,atom_ids=graph['atom_ids'][:count],target=coordinate_value(coords,kind,list(range(count))))]
        adopt(graph);before=p.history.capture();candidate=copy.deepcopy(coords);candidate[count-1]=[v+d for v,d in zip(candidate[count-1],[.17,-.12,.09])]
        draft_points(candidate);apply_failure('已有内坐标约束')
        check('native '+kind+' refusal is atomic and retains its full original source',p.history.capture()==before and p.history.position==0 and s.coordinate_draft is not None)
        click(s.coordinate_cancel)
    for smiles in ('[C@H](F)(Cl)Br','F/C=C/Cl'):
        graph=core.chemical_request('from_smiles',smiles=smiles);adopt(graph);before=p.history.capture();coords=np.array(xyz())
        if '@' in smiles:
            fixed=coords[[2,3,4]];normal=np.cross(fixed[1]-fixed[0],fixed[2]-fixed[0]);normal/=np.linalg.norm(normal);index=1
            coords[index]-=2*np.dot(coords[index]-fixed[0],normal)*normal
        else:
            index=0;axis=coords[2]-coords[1];axis/=np.linalg.norm(axis);vector=coords[0]-coords[1];coords[0]=coords[1]+2*np.dot(vector,axis)*axis-vector
        draft_points(coords.tolist());apply_failure('立体构型');check('defined stereo cannot be inverted through the native table '+smiles,p.history.capture()==before);click(s.coordinate_cancel)
    graph=copy.deepcopy(source);graph['frozen_atom_ids']=[ids[0]];graph['internal_constraints'].append(dict(kind='A',atom_ids=ids,target=coordinate_value(points,'A',[0,1,2])))
    adopt(graph);before=p.history.capture();origin=np.array(points[0]);matrix=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
    candidate=((np.array(points)-origin)@matrix.T+origin).tolist();draft_points(candidate)
    check('cooperative coordinate edits preserve confirmed body until their common Apply',p.history.capture()==before and len(p.model.coordinate_draft)>1)
    apply_success();joined=p.history.capture();actual=p.chemical_graph;core.atomic_json(out/'adopted-constrained-rotation.json',actual)
    check('one native full-precision update preserves analytic rotation, frozen isotope, QM, labels and B/A constraints',np.max(np.abs(np.array(xyz())-candidate))<1e-14 and xyz()[0]==points[0] and actual['frozen_atom_ids']==[ids[0]] and actual['isotope_numbers']==graph['isotope_numbers'] and p.model.atoms[center].qm and p.model.atoms[center].name==graph['atoms'][center]['name'] and actual['internal_constraints']==graph['internal_constraints'] and actual['coordinate_provenance']['kind']=='coordinate_update' and p.history.position==1)
    p.history.move(-1);pump(.03);undo=p.history.capture();p.history.move(1);pump(.03)
    check('coordinate Apply is one exact source/graph/mark undo and redo',undo==before and p.history.capture()==joined)
    archive=out/'coordinate-edit.molcpmpass.json';s.save_document(str(archive));digest=core.sha256(archive);p.history.mark_saved();s.open_document(str(archive));wait(idle)
    check('actual work archive reopens accepted coordinates, stable identities, constraints and provenance',core.sha256(archive)==digest and xyz()==candidate and p.chemical_graph['atom_ids']==ids and p.chemical_graph['internal_constraints']==graph['internal_constraints'] and p.chemical_graph['coordinate_provenance']['kind']=='coordinate_update')
    graph=core.chemical_request('from_smiles',smiles='CCO');adopt(graph);s.method.setCurrentText('MMFF94');s.max_steps.setValue(1000);s.start_model_job('model_optimize');wait(idle,120)
    check('real native optimization supplies an actual current energy before table editing',s.last_result['optimization']['converged'] and s.computed_signature==p.history.geometry_signature())
    s.total_charge.setText('0');s.multiplicity.setText('1');s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));cached_parsed=s.make_quantum();core.atomic_json(out/'cached-parsed-input.json',cached_parsed)
    row=1;target=p.model.atoms[row].x+.01;p.model.setData(p.model.index(row,7),target);apply_success()
    check('accepted table coordinates invalidate actual previous optimization energy',p.model.atoms[row].x==target and s.computed_signature!=p.history.geometry_signature() and '旧分子状态' in s.optimization_status.text())
    count=len(wb.controller.records);s.start_quantum(cached_parsed)
    check('accepted coordinate edits cannot relabel an earlier parsed quantum input as a current source',s.job is None and len(wb.controller.records)==count and notices[-1]=='量化输入来自先前的分子状态，请重新生成输入')
    history=p.history.position;s.start_model_job('model_optimize');target=p.model.atoms[row].x+.01;p.model.setData(p.model.index(row,7),target);click(s.coordinate_apply)
    check('Apply during a real job queues validation without changing confirmed coordinates or spawning a second worker',s.coordinate_apply_requested and s.coordinate_worker is None and wb.controller.busy())
    wait(lambda:idle() and s.coordinate_draft is None,120)
    check('queued table edit survives late optimization without being overwritten',p.model.atoms[row].x==target and p.history.position==history+1 and any('未覆盖编辑' in n for n in notices))
    check('all actual coordinate validators launch through the free existing resource owner',result['launches'] and all(not r['controller_busy'] and not r['other_pending'] and r['resource'] for r in result['launches']))
    before=p.history.capture();p.model.setData(p.model.index(row,7),target+.01);click(s.coordinate_apply);check('actual table validator is live before cancellation',s.coordinate_worker is not None);click(s.coordinate_cancel);wait(idle)
    check('cancel during actual geometry validation discards the valid late reply',s.coordinate_draft is None and p.history.capture()==before)
    p.model.setData(p.model.index(row,7),target+.02);click(s.coordinate_apply);p.table.selectRow(row);p.mark(True);changed=p.history.capture();wait(idle)
    check('actual source/QM change rejects a late coordinate result without losing the newer edit',s.coordinate_draft is None and p.history.capture()==changed and p.model.atoms[row].qm and p.model.atoms[row].x==target)
    raw=out/'raw-source.pdb';core.export_structure(raw,p.model.atoms,None);raw_hash=core.sha256(raw);p.history.mark_saved();p.load(str(raw));wait(idle)
    check('raw coordinate source has no invented molecular connectivity',not p.molblock and not p.chemical_graph)
    p.model.setData(p.model.index(0,0),Qt.Checked,Qt.CheckStateRole);before=p.history.capture()
    s.total_charge.setText('0');s.multiplicity.setText('1');s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));cached=s.make_quantum();core.atomic_json(out/'cached-raw-input.json',cached)
    target=p.model.atoms[0].x+.125;p.model.setData(p.model.index(0,7),target);count=len(wb.controller.records);s.start_quantum(cached)
    check('a cached real raw-coordinate input cannot bypass pending-edit validation',not wb.controller.busy() and s.job is None and len(wb.controller.records)==count and notices[-1]=='请先应用或取消原子表中的坐标修改')
    apply_success()
    count=len(wb.controller.records);s.start_quantum(cached)
    check('applied raw coordinate edits also reject their earlier cached source stamp',s.job is None and len(wb.controller.records)==count and notices[-1]=='量化输入来自先前的分子状态，请重新生成输入')
    check('raw coordinate edits reuse geometry validation and retain metadata/QM without changing source bytes',not p.molblock and not p.chemical_graph and p.model.atoms[0].x==target and p.model.atoms[0].qm and core.sha256(raw)==raw_hash and p.source==raw)
    changed=p.history.capture();p.history.move(-1);pump(.03);undo=p.history.capture();p.history.move(1);pump(.03)
    check('raw table edit is one exact undo/redo with the original file preserved',undo==before and p.history.capture()==changed and core.sha256(raw)==raw_hash)
    exported=out/'raw-edited.xyz'
    with patch.object(QFileDialog,'getSaveFileName',return_value=(str(exported),'')):p.save()
    atoms=core.load_simple_atoms(exported)
    check('real raw export reads back edited geometry without altering its original source',max(abs(a.x-b.x) for a,b in zip(atoms,p.model.atoms))<1e-9 and core.sha256(raw)==raw_hash)
    w.grab().save(str(out/'coordinate-table-final.png'));core.atomic_json(out/'final-source.json',p.history.capture())
except Exception:
    result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
    core.chemical_request=original_request;wb.async_call=original_async
    result['notices']=notices;result['actual_coordinate_requests']=request_count;core.atomic_json(out/'result.json',result)
    try:s.cancel_coordinate_edits();wait(idle);p.history.mark_saved();w.close();pump(.03)
    except Exception:pass
raise SystemExit(1 if result['errors'] else 0)
