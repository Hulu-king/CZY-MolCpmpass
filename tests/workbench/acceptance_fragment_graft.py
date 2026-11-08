"""Real port dialogs/workers/owner/science; fixture packets bypass clipboard IO.

The earlier native clipboard suite remains separate evidence. This suite never
reads or writes the current user's clipboard.
"""
import argparse,copy,json,math,os,sys,time,traceback
from dataclasses import asdict
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True)
parser.add_argument('--template-packets',action='store_true',help='Capture selected-only v2 fixtures through the real worker before native insertion.')
args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import Qt,QEventLoop,QTimer,QPoint
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QPushButton,QFileDialog
from czy_workbench import core
from czy_workbench.standalone import create_window
from tests.workbench.test_fragment_transfer import copied
from tests.workbench.test_fragment_graft import hydrogen,aromatic_pair,chelate_pair
from tests.workbench.test_manual_builder import independent_ring_readback
from tests.workbench.test_geometry_sites import create,request as site_request
core.SETTINGS=out/'settings.json';app=QApplication([]);project=out/'project';project.mkdir()
w,_=create_window(app,str(project),native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();w.raise_();w.activateWindow()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];wb.notice=notices.append
result=dict(checks=[],errors=[],clipboard_modified=False,clipboard_io_exercised=False,
    fixture_packet_injected_after_existing_clipboard_reader=True,
    qt_platform=app.platformName(),display=os.environ.get('DISPLAY'),
    packet_format='selected_only_template_v2' if args.template_packets else 'canonical_parent_clipboard_v1')
inputs=out/'native-inputs';inputs.mkdir();packet_count=0;proposal_count=0;current_packet=None
captures=out/'template-captures';capture_count=0
def fixture_packet(packet):
    global capture_count
    if not args.template_packets:return packet
    captures.mkdir(exist_ok=True);capture_count+=1
    request=dict(action='capture',packet=packet)
    core.atomic_json(captures/('%02d-request.json'%capture_count),request)
    result=core.chemical_request('model_fragment',**request)
    core.atomic_json(captures/('%02d-result.json'%capture_count),result)
    return result['packet']
def pump(t=.04):
    loop=QEventLoop();QTimer.singleShot(max(1,int(t*1000)),loop.quit);loop.exec()
def wait(predicate,seconds=60):
    until=time.monotonic()+seconds
    while time.monotonic()<until:
        pump()
        if predicate():return
    raise TimeoutError(str(notices[-4:]))
def idle():return not wb.pending and not wb.controller.busy() and s.job is None
def check(name,value):
    if not value:raise AssertionError(name)
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def rows():return [asdict(a) for a in p.model.atoms]
def adopt(graph):
    p.history.mark_saved();p.accept_molecule(copy.deepcopy(graph));p.history.reset();pump(.1)
def open_packet(packet):
    global packet_count,current_packet
    packet_count+=1;current_packet=copy.deepcopy(packet)
    stamp=s.stamp();request=s.fragment_inspection_request(packet,[])
    core.atomic_json(inputs/('%02d-inspection-request.json'%packet_count),dict(operation='model_fragment',**request))
    wb.async_call(lambda:core.chemical_request('model_fragment',**request),
        lambda inspection:s.show_fragment_transfer(packet,inspection,'paste',stamp))
    wait(lambda:s.fragment_dialog is not None and s.fragment_dialog.isVisible());wait(idle)
    return s.fragment_dialog
def choose(combo,value):
    index=next(i for i in range(combo.count()) if combo.itemData(i)==value)
    popup=app.activePopupWidget()
    if popup is not None:
        QTest.keyClick(popup,Qt.Key_Escape);wait(lambda:app.activePopupWidget() is None,5)
    QTest.mouseClick(combo,Qt.LeftButton,Qt.NoModifier,QPoint(combo.width()//2,combo.height()//2))
    try:
        wait(lambda:combo.view().isVisible(),5)
        QTest.keyClick(combo.view(),Qt.Key_Home)
        for _ in range(index):QTest.keyClick(combo.view(),Qt.Key_Down)
        QTest.keyClick(combo.view(),Qt.Key_Return)
        wait(lambda:not combo.view().isVisible() and app.activePopupWidget() is None and combo.currentData()==value,5)
    except Exception:
        core.atomic_json(out/'popup-diagnostic.json',dict(requested=value,actual=combo.currentData(),
            popup_visible=combo.view().isVisible(),active_popup=repr(app.activePopupWidget()),
            focus=repr(app.focusWidget()),dialog_visible=combo.window().isVisible()))
        combo.window().grab().save(str(out/'popup-diagnostic.png'));raise
    pump(.1)
def leave_hydrogen(dialog,identity):
    index=next(i for i in range(dialog.source_hydrogens.count()) if dialog.source_hydrogens.item(i).data(Qt.UserRole)==identity)
    item=dialog.source_hydrogens.item(index);dialog.source_hydrogens.scrollToItem(item);rect=dialog.source_hydrogens.visualItemRect(item)
    QTest.mouseClick(dialog.source_hydrogens.viewport(),Qt.LeftButton,Qt.NoModifier,QPoint(rect.left()+10,rect.center().y()))
    wait(lambda:dialog.inspection_ready and not wb.pending)
def map_ports(dialog,actions):
    for action in actions:
        row=next(i for i,c in enumerate(dialog.report['cut_bonds']) if c['port']==action['port'])
        choose(dialog.policies[row],'connect');choose(dialog.target_fields[row],action['target'])
        dialog.lengths[row].setValue(action['length_angstrom'])
    pump(.05)
def record_proposal(dialog):
    global proposal_count
    proposal_count+=1;request=s.current_request('model_fragment')
    request.update(action=dialog.transfer_action(),packet=current_packet,**dialog.options())
    core.atomic_json(inputs/('%02d-%s-request.json'%(proposal_count,dialog.transfer_action())),request)
def apply(dialog):
    record_proposal(dialog)
    before=p.history.position;QTest.mouseClick(dialog.apply_button,Qt.LeftButton)
    wait(lambda:p.history.position>before);wait(idle)
try:
    wait(lambda:len(wb.settings.results)==9 and idle())
    source=core.chemical_request('from_smiles',smiles='O')
    for i,a in enumerate(source['atoms']):a.update(name='source-'+str(i),chain='S',residue='WAT',resid='9A',serial=201+i)
    source['frozen_atom_ids']=source['atom_ids'][:1];source['atoms'][0]['qm']=True
    leaving=hydrogen(source);retained=next(i for i,a in zip(source['atom_ids'],source['atoms']) if a['element']=='H' and i!=leaving)
    xyz=lambda i:[source['atoms'][source['atom_ids'].index(i)][k] for k in ('x','y','z')]
    source['internal_constraints']=[dict(kind='B',atom_ids=[source['atom_ids'][0],retained],target=math.dist(xyz(source['atom_ids'][0]),xyz(retained)))]
    packet=copied(source)['packet']
    if args.template_packets:leaving='a'+str(packet['selected_ids'].index(leaving))
    packet=fixture_packet(packet);core.atomic_json(out/'source-packet.json',packet);packet_before=copy.deepcopy(packet)
    target=core.chemical_request('from_smiles',smiles='[13CH4]');target['frozen_atom_ids']=target['atom_ids'][:1]
    target['atoms'][0].update(name='target-carbon',chain='T',residue='MET',resid='1',serial=201,qm=True)
    chosen=hydrogen(target);adopt(target);s.total_charge.setText('0');s.multiplicity.setText('1')
    original=p.history.capture();position=p.history.position;dialog=open_packet(packet)
    check('the existing paste dialog still defaults to independent placement without a target mutation',
          dialog.mode.currentData()=='append' and dialog.apply_button.isEnabled() and p.history.capture()==original)
    choose(dialog.mode,'graft');leave_hydrogen(dialog,leaving)
    check('physical source-H selection creates one true cut through the real worker and leaves the parent intact',
          len(dialog.report['cut_bonds'])==1 and dialog.source_ids()==[leaving] and p.history.capture()==original and packet==packet_before)
    check('graft adoption remains disabled until a target and explicit bond length are supplied',not dialog.apply_button.isEnabled())
    QTest.mouseClick(dialog.cancel_button,Qt.LeftButton);pump(.1)
    check('cancelling the derived source-port dialog leaves source, target and history exact',p.history.capture()==original and p.history.position==position)
    dialog=open_packet(packet);choose(dialog.mode,'graft');leave_hydrogen(dialog,leaving)
    actions=[dict(port=0,target=dict(kind='hydrogen',atom_id=chosen),length_angstrom=1.43)]
    map_ports(dialog,actions);dialog.twist.setValue(30.)
    w.presentation.set_language('en',persist=False);pump(.1)
    check('real graft controls translate and preserve the explicit connection choices',
          dialog.mode.currentText()=='Connect ports' and dialog.apply_button.text()=='Graft into current molecule'
          and dialog.cancel_button.text()=='Cancel' and dialog.options()['boundary_actions'][0]['target']==actions[0]['target'])
    dialog.grab().save(str(out/'single-graft-english.png'));w.presentation.set_language('zh_CN',persist=False)
    check('the complete single-port native choice enables exactly one adoption',dialog.apply_button.isEnabled())
    apply(dialog);joined=p.history.capture();joined_rows=rows();mapping=p.chemical_graph['fragment_transfer']['id_map']
    check('one actual native graft creates methanol with fresh source identities and both frozen/QM marks',
          p.chemical_graph['properties']['formula']=='CH4O' and chosen not in p.chemical_graph['atom_ids']
          and len(p.chemical_graph['frozen_atom_ids'])==2 and sum(a.qm for a in p.model.atoms)==2
          and not set(mapping.values())&set(source['atom_ids']+target['atom_ids']) and 13 in p.chemical_graph['isotope_numbers'])
    check('all surviving target coordinates and custom labels stay exact and incoming serial collisions are resolved',
          all({k:v for k,v in old.items() if k!='index'}=={k:v for k,v in rows()[p.chemical_graph['atom_ids'].index(identity)].items() if k!='index'}
              for old,identity in zip(target['atoms'],target['atom_ids']) if identity!=chosen)
          and len({a.serial for a in p.model.atoms})==len(p.model.atoms) and p.model.atoms[0].name=='target-carbon')
    check('retained source constraints and blank electronic settings survive actual owner adoption',
          len(p.chemical_graph['internal_constraints'])==1 and not s.total_charge.text() and not s.multiplicity.text())
    p.history.move(-1);check('one graft undo restores the complete original target',p.history.capture()==original)
    p.history.move(1);check('redo restores the exact labeled graft and its port provenance',p.history.capture()==joined)
    archive=s.save_document(out/'grafted-methanol.molcpmpass.json');archive_hash=core.sha256(archive)
    s.method.setCurrentText('MMFF94');s.max_steps.setValue(1000);s.start_model_job('model_optimize');wait(idle,120)
    check('the grafted isotope molecule completes actual native constrained MMFF94 with preserved nuclei and labels',
          s.last_result['optimization']['converged'] and p.model.atoms[0].name=='target-carbon'
          and p.chemical_graph['atom_ids']==joined['chemical_graph']['atom_ids'] and p.model.atoms[0].qm)
    result['actual_mmff94']=copy.deepcopy(s.last_result['optimization'])
    check('optimization retains the complete port record and declares its construction source separately',
          p.chemical_graph['fragment_transfer']==joined['chemical_graph']['fragment_transfer']
          and p.chemical_graph['coordinate_provenance']['kind']=='forcefield_optimization'
          and p.chemical_graph['coordinate_provenance']['geometry_source']==joined['chemical_graph']['coordinate_provenance'])
    optimized=rows();s.total_charge.setText('0');s.multiplicity.setText('1');s.engine.setCurrentIndex(s.engine.findData('pyscf'))
    s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));s.threads.setValue(2)
    count=len(notices);s.start_quantum();wait(idle)
    check('the original SP entry refuses retained geometry constraints explicitly',len(notices)==count+1 and '内坐标约束' in notices[-1] and rows()==optimized)
    s.show_geometry_tools();geometry=s.geometry_dialog;geometry.table.selectRow(0)
    remove=next(b for b in geometry.findChildren(QPushButton) if b.text()=='删除选中约束')
    QTest.mouseClick(remove,Qt.LeftButton);geometry.hide();pump(.1);s.start_quantum();wait(idle,180)
    check('the actual grafted isotope molecule completes native two-thread HF with unchanged editor coordinates',
          s.external_result['scf_converged'] and s.external_result['atom_ids']==p.chemical_graph['atom_ids'] and rows()==optimized)
    result['actual_hf']=dict(energy_hartree=s.external_result['energy_hartree'],source=s.external_result['source'])
    current=p.history.capture();headline=s.result_status.text();original_result=copy.deepcopy(s.external_result)
    warning='当前分子已修改；这里保留的是原计算结果。'
    check('the current quantum headline identifies the actual HF energy before any structure change',
          'PySCF' in headline and ('%.12f'%s.external_result['energy_hartree']) in headline and warning not in headline)
    moved=next(i for i,a in enumerate(p.model.atoms) if a.element=='H' and p.chemical_graph['atom_ids'][i] not in p.chemical_graph['frozen_atom_ids'])
    p.model.setData(p.model.index(moved,7),p.model.atoms[moved].x+.01);s.apply_coordinate_edits();wait(lambda:idle() and s.coordinate_draft is None)
    check('a real coordinate-model edit marks both the result headline and summary historical without changing recorded science',
          s.result_status.text()==warning and s.quantum_summary.toPlainText().splitlines()[0]==warning
          and s.external_result==original_result and p.history.capture()!=current)
    p.history.move(-1);pump(.1)
    core.atomic_json(out/'headline-undo-currency.json',dict(expected_document=current,restored_document=p.history.capture(),
        result_display_stamp=s.quantum_display_stamp,restored_display_stamp=s.display_stamp(),
        headline=s.result_status.text(),recorded_science_unchanged=s.external_result==original_result))
    check('undo restores the exact calculated state but retains the original document-epoch guard and historical labels',
          p.history.capture()==current and s.external_result==original_result and s.result_status.text()==warning
          and s.display_stamp()[1]==s.quantum_display_stamp[1] and s.display_stamp()[0]!=s.quantum_display_stamp[0]
          and s.quantum_summary.toPlainText().splitlines()[0]==warning)
    p.history.move(1);pump(.1);stale_again=s.result_status.text()==warning;p.history.move(-1);pump(.1)
    check('redo and a second exact undo retain source science without silently rebinding an old calculation',
          stale_again and p.history.capture()==current and s.result_status.text()==warning and s.external_result==original_result)
    p.history.mark_saved();s.open_document(archive);wait(idle)
    check('portable graft archive reopens exact labels, full graph/ports and constraints without overwriting its bytes',
          rows()==joined_rows and p.chemical_graph==joined['chemical_graph'] and core.sha256(archive)==archive_hash)
    source,target,packet,actions=aromatic_pair();packet=fixture_packet(packet);adopt(target);original=p.history.capture();dialog=open_packet(packet)
    choose(dialog.mode,'graft');map_ports(dialog,actions)
    check('two aromatic cut ports require distinct explicit targets and disable single-port twisting',
          dialog.apply_button.isEnabled() and not dialog.twist.isEnabled() and dialog.twist.value()==0.)
    first=dialog.target_fields[0].currentData();choose(dialog.target_fields[1],first)
    check('the native duplicate-target mapping is visibly blocked',not dialog.apply_button.isEnabled())
    choose(dialog.target_fields[1],actions[1]['target']);dialog.lengths[1].setValue(1.6)
    record_proposal(dialog);QTest.mouseClick(dialog.apply_button,Qt.LeftButton);wait(idle)
    check('incompatible native rigid closure keeps all choices available for correction without changing the document',
          s.fragment_dialog is dialog and dialog.isVisible() and not dialog.submitting
          and dialog.lengths[1].value()==1.6 and p.history.capture()==original and any('位置残差' in n for n in notices))
    dialog.lengths[1].setValue(1.4);apply(dialog)
    ring=p.history.capture();readback=independent_ring_readback(p.chemical_graph,'[13cH]1ccc2ccccc2c1')
    check('changing the molecular graph places the existing historical-result warning before any old quantum energy',
          s.quantum_summary.toPlainText().splitlines()[0]==warning and s.result_status.text()==warning)
    check('native aromatic double-port graft forms actual isotope naphthalene with independent canonical readback',
          p.chemical_graph['properties']['formula']=='C10H8' and readback['actual']==readback['reference'] and readback['cycles']==2
          and sum(b['kind']=='aromatic' for b in p.chemical_graph['bonds'])==11)
    p.history.move(-1);check('one native aromatic closure undo restores the exact unfused target',p.history.capture()==original)
    p.history.move(1);check('native aromatic redo restores all typed edges and copied identities',p.history.capture()==ring)
    ring_archive=s.save_document(out/'grafted-naphthalene.molcpmpass.json');s.view_tabs.setCurrentIndex(0);pump(.4);w.grab().save(str(out/'grafted-naphthalene.png'))
    for smiles,geometry,bonds,length,formula in [('C=O','trigonal_planar',['2','1','1'],1.22,'CH2O'),
            ('C#C','linear',['3','1'],1.20,'C2H2')]:
        source=core.chemical_request('from_smiles',smiles=smiles);target=create('C',geometry,bonds)
        target=site_request(target,action='fill_hydrogens',center_id=target['atom_ids'][0]);adopt(target);original=p.history.capture()
        packet=fixture_packet(copied(source,[source['atom_ids'][1]])['packet']);dialog=open_packet(packet);choose(dialog.mode,'graft')
        actions=[dict(port=0,target=dict(kind='site',center_id=target['atom_ids'][0],site=0,complete_valence=True),length_angstrom=length)]
        map_ports(dialog,actions)
        check('the native '+bonds[0]+'-bond vacancy explicitly labels and records construction-valence completion',
              '补全构建价态' in dialog.target_fields[0].currentText()
              and dialog.options()['boundary_actions'][0]['target']['complete_valence'] is True)
        apply(dialog);completed=p.history.capture();readback=independent_ring_readback(p.chemical_graph,smiles)
        check('the actual native '+bonds[0]+'-bond graft completes the declared valence without inferring charge or spin',
              p.chemical_graph['properties']['formula']==formula and p.chemical_graph['atom_properties'][0]['radical_electrons']==0
              and readback['actual']==readback['reference'] and not s.total_charge.text() and not s.multiplicity.text())
        p.history.move(-1);undo=p.history.capture();p.history.move(1)
        check('native '+bonds[0]+'-bond undo/redo preserves both the original vacant-site state and the completed molecule',
              undo==original and p.history.capture()==completed)
    source,target,packet,actions=chelate_pair();packet=fixture_packet(packet);adopt(target);original=p.history.capture();dialog=open_packet(packet)
    choose(dialog.mode,'graft');map_ports(dialog,actions);apply(dialog)
    chelate=p.history.capture();readback=independent_ring_readback(p.chemical_graph)
    check('native connected two-donor ligand graft forms a real directed chelate cycle and assigns both named sites',
          readback['cycles']==1 and sum(b['kind']=='dative' for b in p.chemical_graph['bonds'])==2
          and sum(slot['occupant_id'] is not None for slot in p.chemical_graph['geometry_centers'][0]['slots'])==2)
    p.history.move(-1);check('one chelate undo restores the original vacant-site center',p.history.capture()==original)
    p.history.move(1);check('chelate redo restores its actual directed graph and slot ownership',p.history.capture()==chelate)
    chelate_archive=s.save_document(out/'grafted-chelate.molcpmpass.json')
    check('all source snapshots and prior archives remain intact after subsequent native constructions',
          json.loads((out/'source-packet.json').read_text())==packet_before and core.sha256(archive)==archive_hash
          and ring_archive.is_file() and chelate_archive.is_file())
    target=core.chemical_request('from_smiles',smiles='[He]');adopt(target);original=p.history.capture()
    dialog=open_packet(packet_before);choose(dialog.mode,'graft');leave_hydrogen(dialog,leaving);choose(dialog.mode,'append')
    check('switching back to independent paste restores the complete source body and drops graft-only options',
          dialog.report['atom_count']==3 and 'source_hydrogen_ids' not in dialog.options() and dialog.apply_button.isEnabled())
    apply(dialog);appended=p.history.capture();ids=p.chemical_graph['atom_ids'][1:]
    check('original independent paste still adopts the full labeled frozen/QM body in one transaction',
          len(p.model.atoms)==4 and p.chemical_graph['properties']['formula']=='H2HeO'
          and len(p.chemical_graph['frozen_atom_ids'])==1 and len(p.chemical_graph['internal_constraints'])==1)
    p.history.move(-1);check('original independent-paste undo remains exact after graft-mode inspection',p.history.capture()==original)
    p.history.move(1);s.select_atom_ids(ids);before=p.history.capture();extracted=out/'independent-water-extracted.molcpmpass.json'
    with patch.object(QFileDialog,'getSaveFileName',return_value=(str(extracted),'')):
        s.extract_selection();wait(lambda:extracted.exists());wait(idle)
    data=json.loads(extracted.read_text())
    check('original non-destructive complete extraction preserves its portable transfer record and current document',
          p.history.capture()==before and len(data['molecule']['atom_ids'])==3 and bool(data['molecule']['fragment_transfer']['id_map']))
    target=core.chemical_request('from_smiles',smiles='C');adopt(target);original=p.history.capture()
    dialog=open_packet(packet_before);choose(dialog.mode,'graft');leave_hydrogen(dialog,leaving)
    map_ports(dialog,[dict(port=0,target=dict(kind='hydrogen',atom_id=hydrogen(target)),length_angstrom=1.43)])
    record_proposal(dialog);QTest.mouseClick(dialog.apply_button,Qt.LeftButton)
    check('native graft submission owns a real asynchronous worker while cancellation remains available',bool(wb.pending) and dialog.cancel_button.isEnabled())
    QTest.mouseClick(dialog.cancel_button,Qt.LeftButton);wait(idle)
    check('cancelling a running native graft prevents its late result from entering the document',p.history.capture()==original and s.fragment_dialog is None)
    target=core.chemical_request('from_smiles',smiles='C');adopt(target);packet=packet_before;dialog=open_packet(packet);choose(dialog.mode,'graft')
    item=dialog.source_hydrogens.item(0);rect=dialog.source_hydrogens.visualItemRect(item)
    QTest.mouseClick(dialog.source_hydrogens.viewport(),Qt.LeftButton,Qt.NoModifier,QPoint(rect.left()+10,rect.center().y()))
    p.model.atoms[0].name='edited-during-port-inspection';p.model.geometryChanged.emit();changed=p.history.capture()
    wait(idle);pump(.1)
    check('a target changed during real port inspection rejects the late dialog result and retains the live edit',
          s.fragment_dialog is None and p.history.capture()==changed and any('目标已变化' in n for n in notices))
except Exception:
    result['errors'].append(traceback.format_exc())
finally:
    result['notices']=notices;core.atomic_json(out/'result.json',result)
    try:
        if s.fragment_dialog:s.fragment_dialog.reject()
        p.history.mark_saved();w.close();pump(.1)
    except Exception:pass
raise SystemExit(1 if result['errors'] else 0)
