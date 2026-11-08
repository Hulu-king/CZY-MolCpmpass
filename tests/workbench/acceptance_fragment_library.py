"""Real native catalog/store/transfer/owner flow; no clipboard access required."""
import argparse,copy,json,math,os,sys,time,traceback,threading
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import Qt,QEventLoop,QTimer,QPoint
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QMessageBox,QFileDialog,QPushButton,QToolBar
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.molecular_fragment_library import LibraryStore
from czy_workbench.molecular_fragments_ui import FragmentConflictDialog
from tests.workbench.test_fragment_graft import hydrogen,aromatic_pair
from tests.workbench.test_manual_builder import independent_ring_readback
from tests.workbench.test_geometry_sites import create,attach,request as site_request
from tests.workbench.test_fragment_templates import named_aromatic_pair
from czy_workbench.molecular_fragment_library import empty_library,make_entry,put_entry
core.SETTINGS=out/'settings.json';app=QApplication([]);project=out/'project';project.mkdir()
w,_=create_window(app,str(project),native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();w.raise_();w.activateWindow()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];wb.notice=notices.append
result=dict(checks=[],errors=[],qt_platform=app.platformName(),display=os.environ.get('DISPLAY'),
    explicit_clipboard_io=False,file_picker_responses_supplied_for_fixture_paths=True)
requests=out/'native-requests';requests.mkdir();request_lock=threading.Lock();request_count=0;original_chemical_request=core.chemical_request
def audited_request(operation,**kwargs):
    global request_count
    if operation!='model_fragment':return original_chemical_request(operation,**kwargs)
    with request_lock:request_count+=1;number=request_count
    stem='%03d-%s'%(number,kwargs.get('action','unknown'))
    core.atomic_json(requests/(stem+'-request.json'),dict(operation=operation,**kwargs))
    try:
        value=original_chemical_request(operation,**kwargs)
        core.atomic_json(requests/(stem+'-response.json'),dict(value=value));return value
    except Exception as error:
        core.atomic_json(requests/(stem+'-response.json'),dict(error=str(error)));raise
core.chemical_request=audited_request
def pump(t=.05):
    loop=QEventLoop();QTimer.singleShot(max(1,int(t*1000)),loop.quit);loop.exec()
def wait(predicate,seconds=60):
    until=time.monotonic()+seconds
    while time.monotonic()<until:
        pump()
        if predicate():return
    raise TimeoutError(str(notices[-4:]))
def idle():return not wb.pending and not wb.controller.busy() and s.job is None
def settled(dialog):return idle() and not dialog.busy
def check(name,value):
    if not value:raise AssertionError(name)
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def click(button):QTest.mouseClick(button,Qt.LeftButton);pump(.04)
def text(field,value):
    field.setFocus();QTest.keyClick(field,Qt.Key_A,Qt.ControlModifier);QTest.keyClicks(field,value);pump(.03)
def choose(combo,value):
    index=next(i for i in range(combo.count()) if combo.itemData(i)==value)
    popup=app.activePopupWidget()
    if popup is not None:QTest.keyClick(popup,Qt.Key_Escape);wait(lambda:app.activePopupWidget() is None,5)
    window=combo.window();before=dict(requested=value,window_visible=window.isVisible(),window_active=window.isActiveWindow(),enabled=combo.isEnabled(),visible=combo.isVisible())
    try:
        window.raise_();window.activateWindow();wait(lambda:window.isVisible() and window.isActiveWindow() and combo.isEnabled() and combo.isVisible(),5)
        QTest.mouseClick(combo,Qt.LeftButton,Qt.NoModifier,QPoint(combo.width()//2,combo.height()//2));wait(lambda:combo.view().isVisible(),5)
        QTest.keyClick(combo.view(),Qt.Key_Home)
        for _ in range(index):QTest.keyClick(combo.view(),Qt.Key_Down)
        QTest.keyClick(combo.view(),Qt.Key_Return);wait(lambda:not combo.view().isVisible() and combo.currentData()==value,5)
    except Exception:
        core.atomic_json(out/'popup-diagnostic.json',dict(before=before,actual=combo.currentData(),window_active=window.isActiveWindow(),popup_visible=combo.view().isVisible(),active_popup=repr(app.activePopupWidget())))
        window.grab().save(str(out/'popup-diagnostic.png'));raise
def adopt(graph):
    p.history.mark_saved();p.accept_molecule(copy.deepcopy(graph));p.history.reset();s.select_atom_ids([]);pump(.1)
def open_catalog():
    s.tabs.setCurrentIndex(0);pump(.1);tool=next(t for t in s.tabs.findChildren(QToolBar) if t.widgetForAction(s.fragment_library_action))
    button=tool.widgetForAction(s.fragment_library_action)
    if not button.isVisible():raise AssertionError('Personal library action is inaccessible on the actual model toolbar')
    click(button);wait(lambda:s.fragment_library_dialog is not None);dialog=s.fragment_library_dialog;wait(lambda:dialog.loaded and settled(dialog));return dialog
def message_answer(standard):
    def answer():
        dialog=app.activeModalWidget()
        if isinstance(dialog,QMessageBox):click(dialog.button(standard))
        else:QTimer.singleShot(30,answer)
    QTimer.singleShot(30,answer)
def close_catalog(dialog):
    if dialog.dirty:message_answer(QMessageBox.Discard)
    click(dialog.close_button);wait(lambda:s.fragment_library_dialog is None)
def capture(dialog,name,category):
    click(dialog.capture_button);wait(lambda:settled(dialog) and dialog.draft is not None)
    text(dialog.name,name);text(dialog.category.lineEdit(),category)
def save_new(dialog):
    click(dialog.save_button);wait(lambda:settled(dialog) and not dialog.dirty)
def select_entry(dialog,identity):
    item=next(dialog.list.item(i) for i in range(dialog.list.count()) if dialog.list.item(i).data(Qt.UserRole)==identity)
    dialog.list.scrollToItem(item);QTest.mouseClick(dialog.list.viewport(),Qt.LeftButton,Qt.NoModifier,dialog.list.visualItemRect(item).center());wait(lambda:settled(dialog) and dialog.origin_id==identity)
def conflict_choice(action,new_name=None):
    def answer():
        dialog=app.activeModalWidget()
        if not isinstance(dialog,FragmentConflictDialog):QTimer.singleShot(30,answer);return
        if action=='cancel':click(next(b for b in dialog.findChildren(QPushButton) if b.text() in {'取消','Cancel'}));return
        choice=dialog.rows[0][2];choose(choice,action)
        if new_name:text(dialog.rows[0][3],new_name)
        button=next(b for b in dialog.findChildren(QPushButton) if b.text() in {'应用选择','Apply choices'});click(button)
    QTimer.singleShot(30,answer)
try:
    wait(lambda:len(wb.settings.results)==9 and idle())
    source=core.chemical_request('from_smiles',smiles='[2H][13CH2][C@H](F)Cl')
    source['frozen_atom_ids']=source['atom_ids'][:1];source['atoms'][2]['qm']=True
    for i,a in enumerate(source['atoms']):a.update(name='source-'+str(i),serial=51+i,chain='B',residue='LIG',resid='8A')
    source['internal_constraints']=[dict(kind='B',atom_ids=source['atom_ids'][1:3],target=math.dist([source['atoms'][1][k] for k in ('x','y','z')],[source['atoms'][2][k] for k in ('x','y','z')]))]
    adopt(source);original=p.history.capture();dialog=open_catalog()
    core.atomic_json(out/'source-initial.json',original)
    check('actual toolbar and existing command catalog expose an empty validated library in custom preferences',dialog.store.path.parent==out and not dialog.store.path.exists() and not dialog.snapshot['library']['fragments'] and 'molecular_library' in wb.desktop.commands)
    s.select_atom_ids(source['atom_ids'][2:5]);pump(.1)
    check('the native capture label follows the actual molecular selection',dialog.capture_button.text()=='读取当前选区')
    count=len(notices);click(dialog.capture_button);wait(lambda:settled(dialog))
    check('native selection capture refuses implicit loss of a real crossing constraint without changing source or library',len(notices)>count and '跨边界约束' in notices[-1] and dialog.draft is None and not dialog.store.path.exists() and p.history.capture()==original)
    QTest.mouseClick(dialog.discard,Qt.LeftButton,Qt.NoModifier,QPoint(8,dialog.discard.height()//2));pump(.1)
    check('boundary omission is explicitly selected through the actual checkbox indicator',dialog.discard.isChecked())
    click(dialog.capture_button);wait(lambda:settled(dialog) and dialog.draft is not None)
    check('explicit native boundary omission retains only selected real nuclei and leaves original constraint exact',len(dialog.draft['source']['internal_constraints'])==0 and dialog.discard.isChecked() and len(dialog.draft['ports'])==1 and p.history.capture()==original and not dialog.store.path.exists())
    close_catalog(dialog);s.select_atom_ids([]);dialog=open_catalog()
    capture(dialog,'Chiral isotope','Nuclides');choose(dialog.active_atom,'a2')
    check('real current-molecule capture retains selected nuclei and keeps document/history exact',dialog.draft['schema_version']==2 and p.history.capture()==original and dialog.dirty and dialog.save_button.isEnabled())
    save_new(dialog);library_path=dialog.store.path;first_bytes=library_path.read_bytes();first=copy.deepcopy(dialog.snapshot['library']['fragments'][0]);first_id=first['id']
    (out/'saved-library-initial.json').write_bytes(first_bytes)
    check('native save stores actual activity, nuclei, labels and internal constraint without changing the molecule',first['active_atom_id']=='a2' and first['packet']['source']['atoms'][0]['properties']['isotope']==2 and first['packet']['source']['atoms'][1]['properties']['isotope']==13 and first['packet']['source']['atoms'][2]['labels']['name']=='source-2' and len(first['packet']['source']['internal_constraints'])==1 and p.history.capture()==original)
    text(dialog.name,'Unsaved label');click(dialog.reload_button);wait(lambda:settled(dialog))
    check('reloading the library preserves the unsaved draft and the saved original bytes',dialog.name.text()=='Unsaved label' and dialog.dirty and library_path.read_bytes()==first_bytes)
    message_answer(QMessageBox.Cancel);click(dialog.close_button)
    check('cancelling draft discard keeps the actual catalog and edit intact',dialog.isVisible() and dialog.name.text()=='Unsaved label' and library_path.read_bytes()==first_bytes)
    message_answer(QMessageBox.Cancel);w.close();pump(.1)
    check('the existing main window cannot discard an unsaved catalog draft without the user choice',w.isVisible() and dialog.isVisible() and dialog.dirty and p.history.capture()==original)
    click(dialog.use_button);wait(lambda:s.fragment_dialog is not None and idle());transfer=s.fragment_dialog
    for field,value in zip(transfer.translation,[6.,0.,0.]):field.setValue(value)
    transfer.angle.setValue(90.)
    check('independent placement uses the actual saved active nucleus as its explicit rotation origin',transfer.options()['transform']['origin']==first['packet']['source']['atoms'][2]['coordinates'])
    w.presentation.set_language('en',persist=False);pump(.15)
    check('native library transfer and catalog activity controls translate without changing their choices',transfer.apply_button.text()=='Paste into current molecule' and dialog.windowTitle()=='Personal fragments' and transfer.activity['atom_id']=='a2')
    transfer.grab().save(str(out/'active-placement-english.png'));w.presentation.set_language('zh_CN',persist=False)
    history=p.history.position;click(transfer.apply_button);wait(lambda:idle() and s.fragment_dialog is None);wait(lambda:dialog.isVisible())
    graph=p.chemical_graph;active=graph['fragment_transfer']['id_map']['a2'];index=graph['atom_ids'].index(active);expected=[v+d for v,d in zip(first['packet']['source']['atoms'][2]['coordinates'],[6.,0.,0.])]
    check('one native insertion rotates about and selects the same active nucleus while preserving both real constraints',p.history.position==history+1 and s.selected_ids()==[active] and max(abs(graph['atoms'][index][k]-v) for k,v in zip(('x','y','z'),expected))<1e-9 and graph['isotope_numbers'].count(2)==2 and graph['isotope_numbers'].count(13)==2 and len(graph['internal_constraints'])==2)
    core.atomic_json(out/'adopted-independent-chiral.json',graph)
    p.history.move(-1);pump(.1)
    check('one insertion undo restores the full original document while unsaved catalog edits remain separate',p.history.capture()==original and dialog.name.text()=='Unsaved label' and library_path.read_bytes()==first_bytes)
    close_catalog(dialog);dialog=open_catalog()
    check('reopened catalog restores saved names and active atom without saving an abandoned draft',dialog.origin_id==first_id and dialog.name.text()=='Chiral isotope' and dialog.active_atom.currentData()=='a2' and library_path.read_bytes()==first_bytes)
    molecule=core.chemical_request('from_smiles',smiles='[2H][13CH2]O');molecule['frozen_atom_ids']=molecule['atom_ids'][:1];molecule['atoms'][1]['qm']=True;adopt(molecule);unchanged=p.history.capture()
    capture(dialog,'Hydroxyl port','Ports');original_packet=copy.deepcopy(dialog.draft)
    check('native source-H choices exclude isotope and protected atoms',all(dialog.hydrogens.item(i).data(Qt.UserRole)!='a0' for i in range(dialog.hydrogens.count())))
    leaving=next(h['atom_id'] for h in dialog.inspection['source_hydrogens'] if h['host_id']=='a2')
    item=next(dialog.hydrogens.item(i) for i in range(dialog.hydrogens.count()) if dialog.hydrogens.item(i).data(Qt.UserRole)==leaving);rect=dialog.hydrogens.visualItemRect(item)
    QTest.mouseClick(dialog.hydrogens.viewport(),Qt.LeftButton,Qt.NoModifier,QPoint(rect.left()+10,rect.center().y()));pump(.1)
    check('pending H port choices block save/use until explicitly resolved',not dialog.save_button.isEnabled() and not dialog.use_button.isEnabled() and dialog.ports_button.isEnabled())
    click(dialog.ports_button);wait(lambda:settled(dialog));choose(dialog.active_port,'p0')
    check('native port creation updates only the reusable fragment and binds the actual host activity',len(dialog.draft['ports'])==1 and len(dialog.draft['source']['atoms'])==len(original_packet['source']['atoms'])-1 and dialog.active_atom.currentData()==dialog.draft['ports'][0]['inside_id'] and p.history.capture()==unchanged)
    save_new(dialog);port_id=dialog.origin_id;port_entry=copy.deepcopy(next(e for e in dialog.snapshot['library']['fragments'] if e['id']==port_id));saved_two=library_path.read_bytes()
    check('saved category is bound to its editable combo selection rather than its previous index',port_entry['category']=='Ports' and dialog.category.currentText()=='Ports')
    target=core.chemical_request('from_smiles',smiles='C');adopt(target);before=p.history.capture();chosen=hydrogen(target)
    click(dialog.use_button);wait(lambda:s.fragment_dialog is not None and idle());transfer=s.fragment_dialog;choose(transfer.mode,'graft');choose(transfer.policies[0],'connect');choose(transfer.target_fields[0],dict(kind='hydrogen',atom_id=chosen));transfer.lengths[0].setValue(1.43)
    check('loaded library activity reaches real target-port controls and the existing typed graft request',transfer.options()['active_port_id']=='p0' and transfer.report['cut_bonds'][0]['port']==0 and transfer.apply_button.isEnabled())
    click(transfer.apply_button);wait(lambda:s.fragment_dialog is None and idle());graph=p.chemical_graph;read=independent_ring_readback(graph,'CO[13CH2][2H]')
    mapped=graph['coordinate_provenance']['original_id_map'][port_entry['active_atom_id']]
    check('actual saved/reopened port creates isotope ether with active oxygen selected and independent chemical readback',read['actual']==read['reference'] and s.selected_ids()==[mapped] and graph['atoms'][graph['atom_ids'].index(mapped)]['element']=='O' and graph['isotope_numbers'].count(2)==1 and graph['isotope_numbers'].count(13)==1)
    core.atomic_json(out/'adopted-library-ether.json',graph)
    joined=p.history.capture();p.history.move(-1);pump(.1);undo=p.history.capture();p.history.move(1);pump(.1)
    check('library graft undo/redo retains the exact source/target graph and library bytes',undo==before and p.history.capture()==joined and library_path.read_bytes()==saved_two)
    s.method.setCurrentText('MMFF94');s.max_steps.setValue(1000);s.start_model_job('model_optimize');count=len(notices);dialog.save_new()
    check('native controls and their guarded save entrypoint respect the real scientific resource owner',len(notices)>count and not dialog.save_button.isEnabled() and not dialog.list.isEnabled() and library_path.read_bytes()==saved_two)
    wait(idle,120)
    check('the actual library-derived isotope ether completes native MMFF94 with preserved nuclei and marks',s.last_result['optimization']['converged'] and p.chemical_graph['isotope_numbers'].count(2)==1 and p.chemical_graph['isotope_numbers'].count(13)==1 and p.model.atoms[graph['atom_ids'].index(mapped)].element=='O')
    result['actual_mmff94']=copy.deepcopy(s.last_result['optimization']);model_after=p.history.capture()
    exported=out/'selected.molcpmpass-fragments.json'
    with patch.object(QFileDialog,'getSaveFileName',return_value=(str(exported),'')):click(dialog.export_button);wait(lambda:settled(dialog))
    exported_bytes=exported.read_bytes();data=json.loads(exported_bytes)
    check('native selected export contains only the selected reusable packet and leaves the live library/document exact',len(data['fragments'])==1 and data['fragments'][0]['id']==port_id and library_path.read_bytes()==saved_two and p.history.capture()==model_after)
    exported_all=out/'all.molcpmpass-fragments.json'
    with patch.object(QFileDialog,'getSaveFileName',return_value=(str(exported_all),'')):click(dialog.export_all_button);wait(lambda:settled(dialog))
    check('native whole-library export preserves all named entries and categories without changing the source file',json.loads(exported_all.read_text())==dialog.snapshot['library'] and library_path.read_bytes()==saved_two)
    conflict_choice('cancel')
    with patch.object(QFileDialog,'getOpenFileName',return_value=(str(exported),'')):click(dialog.import_button);wait(lambda:settled(dialog))
    check('cancelling collective import conflicts leaves all library bytes and document state exact',library_path.read_bytes()==saved_two and p.history.capture()==model_after)
    conflict_choice('clone','Port clone')
    with patch.object(QFileDialog,'getOpenFileName',return_value=(str(exported),'')):click(dialog.import_button);wait(lambda:settled(dialog) and len(dialog.snapshot['library']['fragments'])==3)
    entries=dialog.snapshot['library']['fragments'];clone=next(e for e in entries if e['name']=='Port clone')
    check('native collective conflict choice creates a new identity while preserving the original entry and import file',clone['id']!=port_id and clone['packet']==port_entry['packet'] and any(e['id']==port_id and e['name']=='Hydroxyl port' for e in entries) and exported.read_bytes()==exported_bytes and p.history.capture()==model_after)
    replacement=copy.deepcopy(data);replacement['fragments'][0]['name']='Imported port';incoming=out/'replacement.molcpmpass-fragments.json';core.atomic_json(incoming,replacement);prior=library_path.read_bytes();conflict_choice('replace')
    with patch.object(QFileDialog,'getOpenFileName',return_value=(str(incoming),'')):click(dialog.import_button);wait(lambda:settled(dialog) and any(e['name']=='Imported port' for e in dialog.snapshot['library']['fragments']))
    check('explicit native replacement retains the intended UUID and unrelated entries plus the prior full revision',len(dialog.snapshot['library']['fragments'])==3 and next(e for e in dialog.snapshot['library']['fragments'] if e['id']==port_id)['name']=='Imported port' and any(f.read_bytes()==prior for f in (out/'.molcpmpass_revisions').glob('*/personal-fragments.json')))
    select_entry(dialog,port_id);text(dialog.name,'Local pending label')
    code="import sys;from czy_workbench.molecular_fragment_library import LibraryStore,put_entry;s=LibraryStore(sys.argv[1]);v=s.load();e=dict(v['library']['fragments'][0],name='External chiral');s.commit(put_entry(v['library'],e,replace_id=e['id']),v['version'])"
    import subprocess
    external=subprocess.run([sys.executable,'-B','-c',code,str(library_path)],capture_output=True,text=True,timeout=30,start_new_session=True);assert external.returncode==0,external.stderr
    external_bytes=library_path.read_bytes();(out/'library-before-stale-save.json').write_bytes(external_bytes)
    message_answer(QMessageBox.Yes);click(dialog.update_button);wait(lambda:settled(dialog));(out/'library-after-stale-save.json').write_bytes(library_path.read_bytes())
    check('native stale-window save refuses without losing its draft or another process update',dialog.name.text()=='Local pending label' and dialog.dirty and library_path.read_bytes()==external_bytes and any('另一窗口修改' in n for n in notices))
    click(dialog.reload_button);wait(lambda:settled(dialog));check('reload after a version conflict retains complete category/activity draft and verified external update',dialog.name.text()=='Local pending label' and dialog.category.currentText()=='Ports' and dialog.active_atom.currentData()==port_entry['active_atom_id'] and dialog.active_port.currentData()=='p0' and dialog.draft==port_entry['packet'] and any(e['name']=='External chiral' for e in dialog.snapshot['library']['fragments']))
    message_answer(QMessageBox.Yes);click(dialog.update_button);wait(lambda:settled(dialog) and not dialog.dirty)
    updated=next(e for e in dialog.snapshot['library']['fragments'] if e['id']==port_id)
    check('explicit retry after reload preserves category/activity and both independent edits with complete molecule',any(e['name']=='External chiral' for e in dialog.snapshot['library']['fragments']) and updated['name']=='Local pending label' and updated['category']=='Ports' and updated['active_port_id']=='p0' and p.history.capture()==model_after)
    draft=copy.deepcopy(dialog.draft);saved=library_path.read_bytes();click(dialog.capture_button);p.model.atoms[0].name='changed-during-catalog-capture';p.model.geometryChanged.emit();changed=p.history.capture();wait(lambda:settled(dialog))
    check('a source changed during actual capture cannot replace the catalog draft or stored bytes',dialog.draft==draft and library_path.read_bytes()==saved and p.history.capture()==changed and any('读取期间分子已变化' in n for n in notices))
    click(dialog.capture_button);click(dialog.close_button);wait(idle)
    check('closing a read-only capture drops its late draft without reopening or changing the library',s.fragment_library_dialog is None and library_path.read_bytes()==saved and p.history.capture()==changed)
    dialog=open_catalog();dialog.grab().save(str(out/'catalog-chinese.png'));w.presentation.set_language('en',persist=False);pump(.15);dialog.grab().save(str(out/'catalog-english.png'))
    check('the reopened native catalog translates while preserving all saved identities',dialog.windowTitle()=='Personal fragments' and len(dialog.snapshot['library']['fragments'])==3)
    w.presentation.set_language('zh_CN',persist=False)
    source,target,packet,actions=aromatic_pair();adopt(source);s.select_atom_ids([source['atom_ids'][i] for i in (0,1,4,5)])
    capture(dialog,'Aromatic bridge','Aromatic');choose(dialog.active_port,'p1');save_new(dialog)
    aromatic=copy.deepcopy(next(e for e in dialog.snapshot['library']['fragments'] if e['id']==dialog.origin_id));saved_aromatic=library_path.read_bytes();adopt(target);before=p.history.capture()
    click(dialog.use_button);wait(lambda:s.fragment_dialog is not None and idle());transfer=s.fragment_dialog;choose(transfer.mode,'graft')
    check('a native saved aromatic fragment prioritizes the selected second real port',transfer.activity['port_id']=='p1' and transfer.report['cut_bonds'][0]['port']==1)
    leaving=transfer.original_inspection['source_hydrogens'][0]['atom_id'];item=next(transfer.source_hydrogens.item(i) for i in range(transfer.source_hydrogens.count()) if transfer.source_hydrogens.item(i).data(Qt.UserRole)==leaving)
    rect=transfer.source_hydrogens.visualItemRect(item);QTest.mouseClick(transfer.source_hydrogens.viewport(),Qt.LeftButton,Qt.NoModifier,QPoint(rect.left()+10,rect.center().y()));wait(lambda:transfer.inspection_ready and idle())
    check('real source-H derivation retains saved second-port priority and full source library bytes',transfer.report['cut_bonds'][0]['port']==1 and len(transfer.report['cut_bonds'])==3 and library_path.read_bytes()==saved_aromatic)
    for action in actions:
        row=next(i for i,c in enumerate(transfer.report['cut_bonds']) if c['port']==action['port']);choose(transfer.policies[row],'connect');choose(transfer.target_fields[row],action['target']);transfer.lengths[row].setValue(action['length_angstrom'])
    row=next(i for i,c in enumerate(transfer.report['cut_bonds']) if c['port']==2);choose(transfer.policies[row],'cap_hydrogen');transfer.lengths[row].setValue(1.09)
    click(transfer.apply_button);wait(lambda:s.fragment_dialog is None and idle());graph=p.chemical_graph;read=independent_ring_readback(graph,'[13cH]1ccc2ccccc2c1')
    active=graph['coordinate_provenance']['original_id_map'][aromatic['active_atom_id']]
    check('actual catalog multiport union forms the full isotope aromatic cycle and selects its real priority nucleus',read['actual']==read['reference'] and read['cycles']==2 and graph['fragment_transfer']['connections'][0]['cut']['port']==1 and s.selected_ids()==[active] and library_path.read_bytes()==saved_aromatic)
    core.atomic_json(out/'adopted-aromatic-union.json',graph)
    ring=p.history.capture();p.history.move(-1);pump(.1);undo=p.history.capture();p.history.move(1);pump(.1)
    check('native catalog aromatic undo/redo keeps exact typed graph, source and activity provenance',undo==before and p.history.capture()==ring)
    graph=core.chemical_request('edit_graph',atoms=[dict(element=e,charge=0,x=x,y=0.,z=0.,properties=dict(isotope=13 if e=='C' else 0)) for e,x in [('H',0.),('C',1.09),('O',2.52)]],bonds=[dict(a=1,b=2,kind='covalent',order='1'),dict(a=2,b=3,kind='covalent',order='1')],add_hydrogens=True)
    for i,a in enumerate(graph['atoms']):a['name']='leading-'+str(i)
    adopt(graph);capture(dialog,'Leading H','Identity');choose(dialog.active_atom,'a1');save_new(dialog);saved_leading=library_path.read_bytes();target=core.chemical_request('from_smiles',smiles='C');adopt(target)
    click(dialog.use_button);wait(lambda:s.fragment_dialog is not None and idle());transfer=s.fragment_dialog;choose(transfer.mode,'graft')
    item=next(transfer.source_hydrogens.item(i) for i in range(transfer.source_hydrogens.count()) if transfer.source_hydrogens.item(i).data(Qt.UserRole)=='a0');rect=transfer.source_hydrogens.visualItemRect(item)
    QTest.mouseClick(transfer.source_hydrogens.viewport(),Qt.LeftButton,Qt.NoModifier,QPoint(rect.left()+10,rect.center().y()));wait(lambda:transfer.inspection_ready and idle())
    choose(transfer.policies[0],'connect');choose(transfer.target_fields[0],dict(kind='hydrogen',atom_id=hydrogen(target)));transfer.lengths[0].setValue(1.54);click(transfer.apply_button);wait(lambda:s.fragment_dialog is None and idle())
    graph=p.chemical_graph;active=graph['coordinate_provenance']['original_id_map']['a1'];index=graph['atom_ids'].index(active);read=independent_ring_readback(graph,'C[13CH2]O')
    check('native leading-H removal keeps activity on the original 13C nucleus rather than the renumbered oxygen',s.selected_ids()==[active] and graph['atoms'][index]['name']=='leading-1' and graph['isotope_numbers'][index]==13 and read['actual']==read['reference'] and library_path.read_bytes()==saved_leading)
    check('settled catalog work never leaves a false reading or saving status',not dialog.busy and dialog.status.text() not in {'正在读取片段…','正在读取片段库…','正在保存片段库…','Reading fragment…','Reading fragment library…','Saving fragment library…'})
    core.atomic_json(out/'adopted-leading-H-union.json',graph)
    for element,geometry,roles,occupied,length,reference in [
            ('C','tetrahedral',['1']*4,[1,2,3],1.54,'[13CH3]C'),
            ('O','single',['2'],[],1.22,'C=O'),
            ('C','linear',['3','1'],[1],1.20,'C#[13CH]')]:
        label=element+roles[0]
        close_catalog(dialog)
        source=create(element,geometry,roles)
        for site in occupied:source=attach(source,site,dict(type='atom',element='H',charge=0),1.09)
        if element=='C':source=site_request(source,operation='model_edit',action='isotope',selected_ids=source['atom_ids'][:1],isotope=13)
        source['atoms'][0].update(name='named-'+label,chain='B',residue='LIG',resid='12')
        source['frozen_atom_ids']=source['atom_ids'][:1];source['atoms'][0]['qm']=True
        if occupied:source['internal_constraints']=[dict(kind='B',atom_ids=source['atom_ids'][:2],target=1.09)]
        adopt(source);source_snapshot=p.history.capture();dialog=open_catalog();capture(dialog,'Named '+label,'Construction')
        check('actual '+element+' capture exposes the vacant named site and its unchanged source state',dialog.sites.rowCount()==1 and not dialog.draft['ports'] and p.history.capture()==source_snapshot and dialog.sites.cellWidget(0,1).value()==int(roles[0]))
        item=dialog.sites.item(0,0);rect=dialog.sites.visualItemRect(item)
        QTest.mouseClick(dialog.sites.viewport(),Qt.LeftButton,Qt.NoModifier,QPoint(rect.left()+10,rect.center().y()));pump(.05)
        field=dialog.sites.cellWidget(0,1);text(field.lineEdit(),'0');QTest.keyClick(field,Qt.Key_Tab);pump(.05)
        check('explicit '+element+' site/state choices block use and save until captured',bool(dialog.selected_site_rows()) and field.value()==0 and not dialog.use_button.isEnabled() and not dialog.save_button.isEnabled() and dialog.ports_button.isEnabled())
        if label=='C1':
            dialog.grab().save(str(out/'catalog-named-sites-chinese.png'));w.presentation.set_language('en',persist=False);pump(.1)
            check('native source-state controls and current feedback translate while retaining explicit choices',dialog.sites.horizontalHeaderItem(1).text()=='Final unpaired electrons' and dialog.sites.cellWidget(0,2).currentData() is False and dialog.sites.cellWidget(0,2).currentText()=='Non-aromatic' and dialog.info.text().startswith('Current fragment') and dialog.status.text().startswith('Fragment captured;') and field.value()==0 and bool(dialog.selected_site_rows()))
            dialog.grab().save(str(out/'catalog-named-sites-english.png'));w.presentation.set_language('zh_CN',persist=False)
        click(dialog.ports_button);wait(lambda:settled(dialog));choose(dialog.active_port,'p0')
        check('named '+element+' port creation preserves actual source nuclei/constraints and records only the explicit final state',p.history.capture()==source_snapshot and dialog.draft['ports'][0]['construction_site'] and dialog.draft['ports'][0]['source_slot']==0 and dialog.draft['source']['construction_states']==[dict(atom_id='a0',radical_electrons=0,aromatic=False)] and dialog.draft['source']['atoms'][0]['properties']['radical_electrons']==int(roles[0]))
        save_new(dialog);identity=dialog.origin_id;entry=copy.deepcopy(next(e for e in dialog.snapshot['library']['fragments'] if e['id']==identity));saved=library_path.read_bytes()
        close_catalog(dialog);dialog=open_catalog();select_entry(dialog,identity)
        check('reopening actual '+element+' named entry preserves state, category and active identity',dialog.draft==entry['packet'] and dialog.active_atom.currentData()=='a0' and dialog.active_port.currentData()=='p0' and dialog.category.currentText()=='Construction' and library_path.read_bytes()==saved)
        if roles[0]=='1':target=core.chemical_request('from_smiles',smiles='C');target_choice=dict(kind='hydrogen',atom_id=hydrogen(target))
        else:
            target=create('C','trigonal_planar' if roles[0]=='2' else 'linear',[roles[0]]+['1']*(2 if roles[0]=='2' else 1));target=site_request(target,action='fill_hydrogens',center_id=target['atom_ids'][0]);target_choice=dict(kind='site',center_id=target['atom_ids'][0],site=0,complete_valence=True)
        adopt(target);before=p.history.capture();history=p.history.position
        click(dialog.use_button);wait(lambda:s.fragment_dialog is not None and idle());transfer=s.fragment_dialog;choose(transfer.mode,'graft')
        choose(transfer.policies[0],'connect');choose(transfer.target_fields[0],target_choice);transfer.lengths[0].setValue(length)
        click(transfer.apply_button);wait(lambda:s.fragment_dialog is None and idle());graph=p.chemical_graph;read=independent_ring_readback(graph,reference)
        active=graph['coordinate_provenance']['original_id_map']['a0'];index=graph['atom_ids'].index(active)
        check('saved named '+label+' site reaches a real final union with declared state and scientific marks',read['actual']==read['reference'] and graph['atom_properties'][index]['radical_electrons']==0 and graph['atoms'][index]['name']=='named-'+label and graph['atoms'][index]['qm'] and active in graph['frozen_atom_ids'] and s.selected_ids()==[active] and len(graph['internal_constraints'])==len(source.get('internal_constraints',[])) and p.history.position==history+1 and library_path.read_bytes()==saved)
        core.atomic_json(out/('adopted-named-'+label+'.json'),graph);joined=p.history.capture();p.history.move(-1);pump(.1);undo=p.history.capture();p.history.move(1);pump(.1)
        check('named '+element+' union is one exact undo/redo step without rewriting its library',undo==before and p.history.capture()==joined and library_path.read_bytes()==saved)
    for incoming in (True,False):
        close_catalog(dialog);metal=create('Pt','square_planar',['in']*4,charge=2)
        donor=create('N','tetrahedral',['out','1','1','1'],position=[8.,2.,-1.]);donor=site_request(donor,action='fill_hydrogens',center_id=donor['atom_ids'][0])
        source,target=(metal,donor) if incoming else (donor,metal);label='acceptor' if incoming else 'donor'
        adopt(source);original=p.history.capture();dialog=open_catalog();capture(dialog,'Named '+label,'Coordination')
        row=next(i for i in range(dialog.sites.rowCount()) if dialog.sites.item(i,0).data(Qt.UserRole)['site']==0)
        rect=dialog.sites.visualItemRect(dialog.sites.item(row,0));QTest.mouseClick(dialog.sites.viewport(),Qt.LeftButton,Qt.NoModifier,QPoint(rect.left()+10,rect.center().y()));pump(.05)
        click(dialog.ports_button);wait(lambda:settled(dialog));choose(dialog.active_port,'p0');save_new(dialog);identity=dialog.origin_id;entry=copy.deepcopy(next(e for e in dialog.snapshot['library']['fragments'] if e['id']==identity));saved=library_path.read_bytes()
        check('native '+label+' named site preserves source charge and actual directed role',p.history.capture()==original and entry['packet']['ports'][0]['begin_inside']==(not incoming) and entry['packet']['ports'][0]['connection']['kind']=='dative' and entry['packet']['source']['atoms'][0]['formal_charge']==(2 if incoming else 0))
        close_catalog(dialog);dialog=open_catalog();select_entry(dialog,identity);adopt(target);before=p.history.capture()
        click(dialog.use_button);wait(lambda:s.fragment_dialog is not None and idle());transfer=s.fragment_dialog;choose(transfer.mode,'graft');choose(transfer.policies[0],'connect');choose(transfer.target_fields[0],dict(kind='site',center_id=target['atom_ids'][0],site=0));transfer.lengths[0].setValue(2.05)
        click(transfer.apply_button);wait(lambda:s.fragment_dialog is None and idle());graph=p.chemical_graph
        edge=next(e for e in graph['bonds'] if e['kind']=='dative');active=graph['coordinate_provenance']['original_id_map']['a0']
        check('saved/reopened '+label+' port forms actual N to Pt connection without an energy claim',tuple(graph['atoms'][edge[k]-1]['element'] for k in ('a','b'))==('N','Pt') and edge['direction']=='donor_to_acceptor' and sum(graph['formal_charges'])==2 and s.selected_ids()==[active] and library_path.read_bytes()==saved)
        core.atomic_json(out/('adopted-named-'+label+'.json'),graph);p.history.move(-1);pump(.1)
        check('native '+label+' insertion has one exact undo and leaves remaining geometry slots explicit',p.history.capture()==before and library_path.read_bytes()==saved and sum(slot['occupant_id'] is None for c in graph['geometry_centers'] for slot in c['slots'])==3)
    _,target,raw,actions=named_aromatic_pair(existing_ports=1)
    entry=make_entry(raw,'Named aromatic vacancy','Aromatic',active_atom_id=raw['ports'][0]['inside_id'],active_port_id='p0')
    fixture=out/'named-aromatic-import.json';core.atomic_json(fixture,put_entry(empty_library(),entry));fixture_bytes=fixture.read_bytes()
    with patch.object(QFileDialog,'getOpenFileName',return_value=(str(fixture),'')):click(dialog.import_button);wait(lambda:settled(dialog))
    select_entry(dialog,entry['id']);before=p.history.capture()
    check('native valid pending aromatic import exposes only the vacancy not already represented by its cut port',len(dialog.draft['ports'])==1 and dialog.sites.rowCount()==1 and dialog.sites.cellWidget(0,2).currentData() is True)
    rect=dialog.sites.visualItemRect(dialog.sites.item(0,0));QTest.mouseClick(dialog.sites.viewport(),Qt.LeftButton,Qt.NoModifier,QPoint(rect.left()+10,rect.center().y()));pump(.05)
    click(dialog.ports_button);wait(lambda:settled(dialog));choose(dialog.active_port,'p1');message_answer(QMessageBox.Yes);click(dialog.update_button);wait(lambda:settled(dialog) and not dialog.dirty);saved=library_path.read_bytes()
    check('native aromatic source vacancy becomes a distinct saved p1 without changing source nuclei or import bytes',p.history.capture()==before and len(dialog.draft['ports'])==2 and dialog.draft['ports'][1]['construction_site'] and fixture.read_bytes()==fixture_bytes)
    close_catalog(dialog);dialog=open_catalog();select_entry(dialog,entry['id']);adopt(target);before=p.history.capture()
    click(dialog.use_button);wait(lambda:s.fragment_dialog is not None and idle());transfer=s.fragment_dialog;choose(transfer.mode,'graft')
    for row,cut in enumerate(transfer.report['cut_bonds']):
        action=next(a for a in actions if a['port']==cut['port']);choose(transfer.policies[row],'connect');choose(transfer.target_fields[row],action['target']);transfer.lengths[row].setValue(action['length_angstrom'])
    click(transfer.apply_button);wait(lambda:s.fragment_dialog is None and idle());graph=p.chemical_graph;read=independent_ring_readback(graph,'[13cH]1ccc2ccccc2c1')
    check('reopened named aromatic p1 forms the actual isotope fused cycle through both rigid ports',read['actual']==read['reference'] and read['cycles']==2 and sum(e['kind']=='aromatic' for e in graph['bonds'])==11 and graph['fragment_transfer']['connections'][0]['cut']['port']==1 and graph['fragment_transfer']['connections'][0]['cut']['construction_site'] and library_path.read_bytes()==saved)
    core.atomic_json(out/'adopted-named-aromatic.json',graph);p.history.move(-1);pump(.1)
    check('named aromatic closure is one exact undo with the saved pending template intact',p.history.capture()==before and library_path.read_bytes()==saved and fixture.read_bytes()==fixture_bytes)
    dialog.grab().save(str(out/'catalog-final.png'))
    core.atomic_json(out/'final-library.json',dialog.snapshot['library']);core.atomic_json(out/'final-molecule.json',p.chemical_graph)
except Exception:result['errors'].append(traceback.format_exc())
finally:
    core.chemical_request=original_chemical_request
    result['notices']=notices;result['recorded_native_requests']=request_count;result['request_recorder']='Forwards unchanged real worker calls and records exact payloads and replies; generated fixture parents are audit evidence, never library exports.';core.atomic_json(out/'result.json',result)
    try:
        if s.fragment_dialog:s.fragment_dialog.reject()
        if s.fragment_library_dialog:s.fragment_library_dialog.dirty=False;s.fragment_library_dialog.reject()
        p.history.mark_saved();w.close();pump(.1)
    except Exception:pass
raise SystemExit(1 if result['errors'] else 0)
