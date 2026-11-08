"""Actual scoped force-field/geometry workers, document ownership and archives."""
import argparse
import copy
import json
import os
from pathlib import Path
import shutil
import sys
import threading
import time
import traceback

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True)
parser.add_argument('--large-source',help='Existing diagnostic archive for capacity/reopen checks only')
parser.add_argument('--generation-capacity',help='Run only the two declared500-atom generation/archive controls from this source archive')
parser.add_argument('--generation-fragments',help='Retained source archive manifest for the two disconnected-component native workflows')
args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='2'
from PySide6.QtCore import QEventLoop,QTimer,Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QToolBar,QScrollArea,QMessageBox
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.molecular_geometry import validate_optimization_scope_result,coordinate_value
from czy_workbench.molecular_backend import GENERATION_POLICY_JOINT,GEOMETRY_REFERENCE_DECLARED_INTERNAL

core.SETTINGS=out/'settings.json'
app=QApplication([]);project=out/'project';project.mkdir()
w,_=create_window(app,str(project),native_only=True,preferences=out/'preferences.json')
w.resize(1440,960);w.show()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace
native_notice=wb.notice
notices=[];wb.notice=notices.append
report=dict(schema_version=2,checks=[],errors=[],jobs=[],physical_CP2K_executed=False)


def pump(seconds=.04):
    loop=QEventLoop();QTimer.singleShot(max(1,int(seconds*1000)),loop.quit);loop.exec()


def wait(predicate,seconds=90):
    deadline=time.monotonic()+seconds
    while time.monotonic()<deadline:
        pump()
        if predicate():return
    raise TimeoutError(str(notices))


def check(name,value):
    if not value:raise AssertionError(name)
    report['checks'].append(name);core.atomic_json(out/'progress.json',report)


def coordinates():return [[a.x,a.y,a.z] for a in p.model.atoms]


def build(smiles):
    p.history.mark_saved();p.smiles.setText(smiles);p.build_molecule()
    wait(lambda:not wb.pending)


def click(action):
    toolbar=next(bar for bar in w.findChildren(QToolBar) if action in bar.actions())
    button=toolbar.widgetForAction(action)
    parent=button.parentWidget()
    while parent is not None:
        if isinstance(parent,QScrollArea):parent.ensureWidgetVisible(button)
        parent=parent.parentWidget()
    pump()
    check('the action is a visible usable native button: '+action.text(),button.isVisible() and button.isEnabled())
    QTest.mouseClick(button,Qt.LeftButton)


def finish_job(job,seconds=90):
    wait(lambda:not wb.controller.busy() and not s.job and not wb.pending,seconds)
    record=next(r for r in wb.controller.records if r['id']==job['id'])
    path=Path(record['directory'])/'molecule_result.json'
    raw=json.loads(path.read_text()) if path.exists() and record['status']=='process_succeeded' else None
    report['jobs'].append(dict(id=record['id'],directory=record['directory'],status=record['status'],
        request_path=str(Path(record['directory'])/'molecule_request.json'),
        result_path=str(Path(record['directory'])/'molecule_result.json'),
        pinned_outputs=record.get('output_artifacts',[]),molecular_adoption=record.get('molecular_adoption')))
    return record,raw


def pin_modified_output(record,path):
    """Forge consistent test pins so the semantic reader is actually reached."""
    digest=core.sha256(path);size=path.stat().st_size
    groups=[record.get('output_artifacts',[])]+[
        step.get('output_validation',{}).get('artifacts',[]) for step in record.get('completed_steps',[])]
    for artifacts in groups:
        for artifact in artifacts:
            if artifact.get('path')==path.name:artifact.update(sha256=digest,size=size)


def cleanup(action=None):
    """Use the real native popup, rather than invoking its handler directly."""
    button=s.geometry_cleanup_button;menu=button.menu()
    parent=button.parentWidget()
    while parent is not None:
        if isinstance(parent,QScrollArea):parent.ensureWidgetVisible(button)
        parent=parent.parentWidget()
    pump()
    action=action or s.cleanup_all_action
    guard=QTimer();guard.setSingleShot(True);guard.timeout.connect(menu.close);guard.start(2000)
    QTimer.singleShot(40,lambda:QTest.mouseClick(menu,Qt.LeftButton,pos=menu.actionGeometry(action).center()))
    QTest.mouseClick(button,Qt.LeftButton)
    guard.stop()
    check('geometry cleanup is reachable through its native popup: '+action.text(),s.job is not None)
    return copy.deepcopy(s.job)


def set_points(points):
    for row,point in enumerate(points):
        for column,value in enumerate(point,7):p.model.setData(p.model.index(row,column),value)
    s.apply_coordinate_edits();wait(lambda:not wb.pending and (s.coordinate_draft is None or s.coordinate_error))
    if s.coordinate_draft is not None:raise ValueError(s.coordinate_error)


def declared_archive(name,rows):
    baseline=s.save_document(out/(name+'-source.molcpmpass.json'))
    payload=json.loads(baseline.read_text());payload['molecule']['internal_constraints']=rows
    fixture=out/(name+'-declared.molcpmpass.json');core.atomic_json(fixture,payload)
    check('declared constraints load through the actual archive owner: '+name,wb.desktop.open_paths([fixture]))
    wait(lambda:not wb.pending)


def run_declared_angle_workflow():
    """Manual geometry -> native target control -> actual calculation/archive."""
    w.resize(1440,960);build('O');s.seed.setValue(42);ids=list(p.chemical_graph['atom_ids'])
    before=copy.deepcopy(p.history.capture());history=p.history.position
    p.pick(2);p.pick(1,True);p.pick(3,True)
    s.show_geometry_tools();dialog=s.geometry_dialog;pump()
    ordered=[ids[1],ids[0],ids[2]]
    check('the native geometry dialog reads the actual ordered H-O-H selection',
          dialog.selection_definition()[:2]==('A',ordered) and dialog.apply_button.isVisible())
    dialog.side.setCurrentIndex(dialog.side.findData('last'))
    dialog.side_modes['last'].setCurrentIndex(dialog.side_modes['last'].findData('branch'))
    dialog.target.setValue(90.);QTest.mouseClick(dialog.apply_button,Qt.LeftButton)
    wait(lambda:not wb.pending)
    check('the actual manual angle button constructs90degrees without changing atom state',
          abs(coordinate_value(coordinates(),'A',[1,0,2])-90.)<=1e-3 and p.history.position==history+1
          and p.chemical_graph['atom_properties']==before['chemical_graph']['atom_properties'])
    after=copy.deepcopy(p.history.capture());p.history.move(-1)
    check('one manual angle undo restores the full source',p.history.capture()==before)
    p.history.move(1)
    check('one manual angle redo restores its exact construction record',p.history.capture()==after)
    p.pick(2);p.pick(1,True);p.pick(3,True);dialog.refresh()
    dialog.target.setValue(89.);dialog.target.setValue(90.)
    QTest.mouseClick(dialog.add_button,Qt.LeftButton);pump()
    rows=p.chemical_graph['internal_constraints']
    check('the actual add-constraint button stores the user angle definition',
          rows==[dict(kind='A',atom_ids=ordered,target=90.)])
    dialog.hide();s.tabs.setCurrentIndex(1);history=p.history.position
    job=cleanup();record,raw=finish_job(job)
    check('the manually built angle is checked by the same geometry worker and reader',
          raw['geometry_cleanup']['complete'] and raw['geometry_cleanup']['constraints_satisfied']
          and raw['geometry_cleanup']['default_reference_observations']['after']['violated_pair_count']==1
          and p.history.position==history+int(raw['geometry_cleanup']['coordinates_changed'])
          and '默认构建参考'in s.optimization_status.text())
    before=copy.deepcopy(p.history.capture());history=p.history.position;s.tabs.setCurrentIndex(0)
    click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    check('real3D regeneration adopts the same90degree target while retaining default-prior diagnostics',
          raw['geometry_generation']['complete'] and raw['geometry_cleanup']['complete']
          and abs(coordinate_value(coordinates(),'A',[1,0,2])-90.)<=1e-3
          and p.history.position==history+1 and record['molecular_adoption']['status']=='adopted'
          and raw['geometry_generation']['refinement_review']['default_reference_observations']['violated_pair_count']==1
          and '默认构建参考'in s.model_note.text())
    after=copy.deepcopy(p.history.capture());p.history.move(-1)
    check('angle-constrained regeneration undo restores the complete manual source',p.history.capture()==before)
    p.history.move(1)
    check('angle-constrained regeneration redo restores all source and model records',p.history.capture()==after)
    portable=s.save_document(out/'manual-angle90.molcpmpass.json');digest=core.sha256(portable)
    expected=coordinates();provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance'])
    build('CC');p.history.mark_saved();wb.desktop.open_paths([portable]);wait(lambda:not wb.pending)
    check('the actual archive restores the manual angle, both references and its visible scope',
          coordinates()==expected and p.chemical_graph['coordinate_provenance']==provenance
          and p.chemical_graph['internal_constraints']==rows and core.sha256(portable)==digest
          and '默认构建参考'in s.model_note.text())
    s.tabs.setCurrentIndex(0);s.tabs.widget(0).ensureWidgetVisible(s.model_note);w.resize(1024,768);pump(.1)
    w.grab().save(str(out/'manual-angle90-scope-zh.png'))
    w.presentation.set_language('en',persist=False);pump(.1)
    check('the restored default-reference distinction translates together with the mode hint',
          'atom-pair distance differs from the default construction reference'in s.model_note.text())
    w.grab().save(str(out/'manual-angle90-scope-en.png'));w.presentation.set_language('zh_CN',persist=False)
    report['declared_angle']=dict(archive=str(portable),source_record=str(Path(record['directory'])/'run.json'),
        source_state_preserved=True,default_reference_deviation_pairs=1,physical_optimization=False)


def run_generation_fragments(manifest):
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    cases=json.loads(Path(manifest).read_text())['cases']
    check('the declared fragment workflow contains exactly its two fixed controls',len(cases)==2)
    for case in cases:
        source=Path(case['archive']);digest=core.sha256(source)
        p.history.mark_saved()
        check('a retained fragment source opens through the native file owner: '+case['name'],wb.desktop.open_paths([source]))
        wait(lambda:not wb.pending)
        before=copy.deepcopy(p.history.capture());history=p.history.position
        source_ids=list(p.chemical_graph['atom_ids']);source_points=coordinates()
        qm_ids=[identity for identity,atom in zip(source_ids,p.model.atoms) if atom.qm]
        count=len(wb.controller.records);s.seed.setValue(42);s.max_steps.setValue(500)
        s.tabs.setCurrentIndex(0);click(s.generate_action);job=copy.deepcopy(s.job)
        record,raw=finish_job(job)
        proof=raw['geometry_generation'];provenance=raw['coordinate_provenance']
        check('one actual joint native worker is adopted: '+case['name'],
              len(wb.controller.records)==count+1 and record['status']=='process_succeeded'
              and record['molecular_adoption']['status']=='adopted' and proof['complete']
              and job['request']['generation_policy']==GENERATION_POLICY_JOINT
              and job['request']['geometry_reference_policy']==GEOMETRY_REFERENCE_DECLARED_INTERNAL
              and provenance['source_molecule']['no_implicit_hydrogens']==job['request']['no_implicit_hydrogens']
              and provenance['schema_version']==3 and provenance['embedding_invocations']==1
              and provenance['embedding_parameters']['embedFragmentsSeparately'] is False)
        check('the original disconnected graph, source and constraints survive: '+case['name'],
              p.history.position==history+1 and raw['properties']['fragments']==2
              and raw['atom_ids'][:len(source_ids)]==source_ids
              and provenance['source_molecule']['coordinates']==source_points
              and proof['minimum_pair_distance_angstrom']>=.15 and proof['constraints_satisfied']
              and p.chemical_graph['internal_constraints']==job['request']['internal_constraints']
              and len(proof['added_hydrogen_atom_ids'])==case['added_hydrogens'])
        expected_qm=set(qm_ids)|set(proof['added_qm_hydrogen_atom_ids'])
        check('new fragment hydrogens retain their parent QM region: '+case['name'],
              {identity for identity,atom in zip(raw['atom_ids'],p.model.atoms) if atom.qm}==expected_qm)
        if case['name']=='water_dimer_cross_B':
            check('a cross-fragment target keeps truthful partial-prior diagnostics',
                  abs(proof['constraint_observations'][0]['value']-3.)<=1e-5
                  and raw['geometry_cleanup']['complete']
                  and proof['refinement_review']['default_reference_observations']['violated_pair_count']==1
                  and raw['geometry_cleanup']['construction_separation']['satisfied'])
        after=copy.deepcopy(p.history.capture());p.history.move(-1)
        check('one undo restores the complete original fragment document: '+case['name'],p.history.capture()==before)
        p.history.move(1)
        check('one redo restores all fragment coordinates, QM and provenance: '+case['name'],p.history.capture()==after)
        check('the fragment placement status states its scientific scope: '+case['name'],
              '片段间位置仅用于构建' in s.model_note.text())
        w.presentation.set_language('en',persist=False);pump(.1)
        check('the fragment placement status also translates to English: '+case['name'],
              'Interfragment positions' in s.model_note.text())
        w.presentation.set_language('zh_CN',persist=False);pump(.1)
        actual=coordinates();ids=list(p.chemical_graph['atom_ids'])
        saved_provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance'])
        portable=s.save_document(out/(case['name']+'.molcpmpass.json'));portable_digest=core.sha256(portable)
        s.new_molecule();check('the actual fragment archive uses the common reopen route: '+case['name'],wb.desktop.open_paths([portable]))
        wait(lambda:not wb.pending)
        check('the fragment archive reopens with exact molecular data and both originals intact: '+case['name'],
              coordinates()==actual and p.chemical_graph['atom_ids']==ids
              and p.chemical_graph['coordinate_provenance']==saved_provenance
              and p.chemical_graph['atom_properties']==raw['atom_properties']
              and {identity for identity,atom in zip(ids,p.model.atoms) if atom.qm}==expected_qm
              and core.sha256(source)==digest and core.sha256(portable)==portable_digest)
        check('the scientific scope also remains visible after archive reopening: '+case['name'],
              '片段间位置仅用于构建' in s.model_note.text())
        w.resize(1024,768);pump(.3);w.grab().save(str(out/(case['name']+'-compact.png')))


def run_generation_capacity(source):
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    memory=int(next(line.split()[1] for line in Path('/proc/meminfo').read_text().splitlines()
                    if line.startswith('MemAvailable:')))*1024
    report['resource_before']=dict(memory_available_bytes=memory,disk_available_bytes=shutil.disk_usage(out).free)
    check('the native capacity controls retain8GiB RAM and10GiB disk reserves',
          memory>=8*1024**3 and shutil.disk_usage(out).free>=10*1024**3)
    p.history.mark_saved();check('the constructed capacity input opens through the existing archive owner',
                              wb.desktop.open_paths([Path(source).resolve()]))
    wait(lambda:not wb.pending)
    check('the input has166 real carbon atoms with explicitly declared source constraints',
          len(p.model.atoms)==166 and len(p.chemical_graph['internal_constraints'])==1)
    report['capacity_runs']=[]
    for seed in [42,43]:
        if seed==43:
            original_ids=list(p.chemical_graph['atom_ids']);before=coordinates()
            transform=s.current_request('model_geometry')
            transform['rigid_transform']=dict(selected_ids=original_ids,translation=[.1,.2,.3])
            s.quick_request(transform);wait(lambda:not wb.pending)
            check('the actual rigid-edit owner retains the previous full generation reference',
                  coordinates()!=before and p.chemical_graph['atom_ids']==original_ids
                  and p.chemical_graph['coordinate_provenance']['kind']=='rigid_transform'
                  and p.chemical_graph['coordinate_provenance']['geometry_source']['kind']=='3d_generation')
        source_points=coordinates();source_ids=list(p.chemical_graph['atom_ids']);history=p.history.position
        s.seed.setValue(seed);s.max_steps.setValue(500);click(s.generate_action);job=copy.deepcopy(s.job)
        record,raw=finish_job(job,seconds=450)
        check('the unchanged native500-atom generation and strict reader pass: seed'+str(seed),
              record['status']=='process_succeeded' and raw is not None
              and raw['geometry_generation']['complete'] and len(raw['atoms'])==500
              and p.history.position==history+1 and record['molecular_adoption']['status']=='adopted')
        proof=raw['coordinate_provenance'];reference=proof['refinement_provenance']['geometry_targets']
        from czy_workbench.molecular_geometry import DistanceIntervalObjective
        model=DistanceIntervalObjective.from_payload(reference)
        check('all124750 pairs and native refinement counts survive the actual raw result: seed'+str(seed),
              len(model.pairs)==124750 and proof['refinement_metadata']==raw['geometry_cleanup']
              and reference['reference']['geometry_reference_policy']==GEOMETRY_REFERENCE_DECLARED_INTERNAL
              and reference['reference']['no_implicit_hydrogens']==[row['no_implicit']for row in raw['atom_properties']]
              and proof['source_molecule']['no_implicit_hydrogens']==job['request']['no_implicit_hydrogens']
              and proof['source_molecule']['coordinates']==source_points
              and proof['source_molecule']['atom_ids']==source_ids
              and len(raw['geometry_generation']['added_hydrogen_atom_ids'])==(334 if seed==42 else 0))
        actual=coordinates();provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance'])
        archive=s.save_document(out/('generation500-seed'+str(seed)+'.molcpmpass.json'))
        check('the actual portable generation archive fits the original16MiB ceiling: seed'+str(seed),
              archive is not None and archive.stat().st_size<=16*1024*1024)
        digest=core.sha256(archive);build('O');p.history.mark_saved();wb.desktop.open_paths([archive]);wait(lambda:not wb.pending)
        check('the actual500-atom archive reopens with all source/model/native phases intact: seed'+str(seed),
              coordinates()==actual and p.chemical_graph['coordinate_provenance']==provenance
              and p.chemical_graph['atom_properties']==raw['atom_properties']
              and p.chemical_graph['atom_ids']==raw['atom_ids'] and core.sha256(archive)==digest)
        report['capacity_runs'].append(dict(seed=seed,job_id=record['id'],directory=record['directory'],
            raw_bytes=(Path(record['directory'])/'molecule_result.json').stat().st_size,
            archive_path=str(archive),archive_bytes=archive.stat().st_size,archive_sha256=digest,
            actual_native_iterations=raw['geometry_cleanup']['native_result']['iterations'],
            scientific_acceptance=False))
    w.resize(1024,768);s.tabs.setCurrentIndex(1);s.tabs.widget(1).ensureWidgetVisible(s.optimization_status);pump(.1)
    w.grab().save(str(out/'generation500-compact.png'))


def run_standard_workflow():
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    build('CCO');ids=list(p.chemical_graph['atom_ids']);selected=ids[-1]
    s.select_atom_ids([ids[0]]);s.freeze(True)
    p.model.setData(p.model.index(len(ids)-1,7),p.model.atoms[-1].x+.2)
    s.apply_coordinate_edits();wait(lambda:not wb.pending and s.coordinate_draft is None)
    s.select_atom_ids([selected]);s.tabs.setCurrentIndex(1);s.max_steps.setValue(1000)
    before=coordinates();history=p.history.position;original=copy.deepcopy(p.chemical_graph)
    click(s.optimize_selection_action)
    check('the actual job snapshots only the selected movable ID and original permanent freeze',
          s.job is not None and s.job['request']['movable_atom_ids']==[selected]
          and s.job['request']['frozen_ids']==[ids[0]])
    job=copy.deepcopy(s.job);record,raw=finish_job(job)
    validate_optimization_scope_result(raw,job['request'])
    after=coordinates()
    check('a real successful selected worker is adopted as exactly one history step',
          record['status']=='process_succeeded' and raw['optimization']['converged'] and p.history.position==history+1)
    check('all nonselected coordinates remain byte-exact while the selected atom moves',
          before[:-1]==after[:-1] and before[-1]!=after[-1])
    check('the document adopts the actual worker coordinates',
          after==[[a[k] for k in ('x','y','z')] for a in raw['atoms']])
    check('temporary outside-scope immobility does not change permanent freezes',
          p.chemical_graph['frozen_atom_ids']==[ids[0]]
          and raw['optimization']['optimization_scope']['temporarily_fixed_atom_ids']==ids[1:-1])
    provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance'])
    check('actual source coordinates, scope, energies and result identity remain in provenance',
          provenance['optimization_scope']==raw['optimization']['optimization_scope']
          and provenance['source_coordinates_angstrom']==before
          and provenance['energy_after']==raw['optimization']['energy_after']
          and provenance['result_sha256']==core.sha256(Path(record['directory'])/'molecule_result.json'))
    p.history.move(-1)
    check('one undo restores original coordinates and permanent freezes',
          coordinates()==before and p.chemical_graph['frozen_atom_ids']==original['frozen_atom_ids'])
    p.history.move(1)
    check('redo restores the same adopted result and scoped provenance',coordinates()==after
          and p.chemical_graph['coordinate_provenance']==provenance)
    document=s.save_document(out/'selected-ethanol.molcpmpass.json');digest=core.sha256(document)
    build('O');p.history.mark_saved()
    check('portable archive reopens through the original file owner',wb.desktop.open_paths([document]))
    wait(lambda:not wb.pending)
    check('reopen preserves exact coordinates, atom IDs, permanent freezes and scoped provenance',
          coordinates()==after and p.chemical_graph['atom_ids']==ids
          and p.chemical_graph['frozen_atom_ids']==[ids[0]]
          and p.chemical_graph['coordinate_provenance']==provenance and core.sha256(document)==digest)
    s.select_atom_ids([selected]);s.tabs.setCurrentIndex(1)
    before=coordinates();history=p.history.position
    click(s.optimize_outside_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    check('complementary selection dispatches the original atom IDs outside selection',
          job['request']['movable_atom_ids']==ids[:-1])
    check('complementary optimization preserves selected and permanently frozen coordinates',
          record['status']=='process_succeeded' and raw['optimization']['converged']
          and coordinates()[0]==before[0] and coordinates()[-1]==before[-1]
          and p.chemical_graph['frozen_atom_ids']==[ids[0]])
    count=len(wb.controller.records);s.select_atom_ids([]);s.optimize_selected()
    s.select_atom_ids([ids[0]]);s.optimize_selected()
    s.select_atom_ids(ids);s.optimize_selected(invert=True)
    check('empty, frozen-only and empty-complement selections never submit a worker',
          len(wb.controller.records)==count and s.job is None)
    s.select_atom_ids([selected]);before=coordinates();history=p.history.position
    s.optimize_selected();job=copy.deepcopy(s.job)
    p.model.setData(p.model.index(1,7),p.model.atoms[1].x+.01)
    check('an unapplied edit invalidates the already running source stamp',s.coordinate_draft is not None
          and job['stamp']!=s.stamp())
    record,raw=finish_job(job)
    check('a real late successful worker cannot adopt over an unapplied edit',
          record['status']=='process_succeeded' and coordinates()==before and p.history.position==history
          and any('当前分子已修改' in n for n in notices))
    s.cancel_coordinate_edits();wait(lambda:s.coordinate_draft is None)
    before=coordinates();history=p.history.position;s.select_atom_ids([selected])
    s.optimize_selected();cancelled=copy.deepcopy(s.job);count=len(wb.controller.records)
    s.optimize_selected()
    check('rapid duplicate selection requests cannot replace the active scientific job',
          s.job['id']==cancelled['id'] and len(wb.controller.records)==count)
    QTimer.singleShot(30,s.stop_job)
    wait(lambda:not wb.controller.busy() and not s.job)
    record=next(r for r in wb.controller.records if r['id']==cancelled['id'])
    check('cancelling the actual selected worker preserves the document and records cancellation',
          record['status']=='cancelled' and coordinates()==before and p.history.position==history)
    s.optimize_selected();retried=copy.deepcopy(s.job);record,raw=finish_job(retried)
    check('a fresh selected retry succeeds through the same owner after cancellation',
          record['status']=='process_succeeded' and raw['optimization']['converged']
          and retried['id']!=cancelled['id'] and retried['request']['coordinates']==before)
    w.resize(1024,768);s.tabs.setCurrentIndex(1);pump(.15)
    w.grab().save(str(out/'selected-optimization-compact-zh.png'))
    w.presentation.set_language('en',persist=False);pump(.15)
    check('both scoped actions and their explanations translate to English',
          s.optimize_selection_action.text()=='Optimize selection'
          and s.optimize_outside_action.text()=='Optimize outside selection'
          and 'whole-molecule' in s.optimize_selection_action.toolTip())
    w.grab().save(str(out/'selected-optimization-compact-en.png'))
    w.presentation.set_language('zh_CN',persist=False)

    # Geometry cleanup has its own dimensionless model and uses the same owner.
    build('O');s.tabs.setCurrentIndex(1);s.max_steps.setValue(500)
    ids=list(p.chemical_graph['atom_ids']);s.select_atom_ids([ids[0]]);s.freeze(True)
    points=coordinates();points[2][0]+=.3;points[2][1]+=.1;set_points(points)
    before=coordinates();history=p.history.position
    job=cleanup();record,raw=finish_job(job)
    check('all-scope geometry uses the same actual worker without force-field or conformer parameters',
          record['kind']=='molecular_geometry_clean' and record['status']=='process_succeeded'
          and job['request']['geometry_reference_policy']==GEOMETRY_REFERENCE_DECLARED_INTERNAL
          and job['request']['no_implicit_hydrogens']==[row['no_implicit']for row in job['source_graph']['atom_properties']]
          and not {'method','count','seed'} & set(job['request'])
          and 'coordinate_provenance' not in job['source_graph'])
    check('independently validated geometry adopts once and keeps physical optimization false',
          raw['geometry_cleanup']['complete'] and raw['geometry_cleanup']['coordinates_changed']
          and p.history.position==history+1 and coordinates()!=before
          and coordinates()[0]==before[0] and not p.chemical_graph['coordinate_provenance']['optimized']
          and not p.chemical_graph['coordinate_provenance']['physical_potential'])
    after=coordinates();provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance'])
    check('geometry provenance pins the actual completed record bytes and portable target reference',
          provenance['result_sha256']==core.sha256(Path(record['directory'])/'molecule_result.json')
          and provenance['source_coordinates_angstrom']==before and provenance['geometry_targets']['pairs_json'])
    p.history.move(-1)
    check('geometry cleanup is one undo step',coordinates()==before)
    p.history.move(1)
    check('geometry redo restores coordinates and their exact model provenance',coordinates()==after
          and p.chemical_graph['coordinate_provenance']==provenance)
    document=s.save_document(out/'geometry-water.molcpmpass.json');digest=core.sha256(document)
    build('CC');p.history.mark_saved();wb.desktop.open_paths([document]);wait(lambda:not wb.pending)
    check('the original archive owner restores geometry targets, source coordinates, scope and identity',
          coordinates()==after and p.chemical_graph['coordinate_provenance']==provenance
          and p.chemical_graph['frozen_atom_ids']==ids[:1] and core.sha256(document)==digest)
    s.tabs.setCurrentIndex(1);history=p.history.position;job=cleanup();record,raw=finish_job(job)
    check('a real no-op keeps exact history, coordinates and original provenance',
          raw['geometry_cleanup']['complete'] and not raw['geometry_cleanup']['coordinates_changed']
          and raw['geometry_cleanup']['native_result'] is None and p.history.position==history
          and coordinates()==after and p.chemical_graph['coordinate_provenance']==provenance)
    points=coordinates();points[2][0]+=.3;points[2][1]+=.1;set_points(points)
    s.select_atom_ids(ids[2:]);before=coordinates();history=p.history.position
    job=cleanup(s.cleanup_selection_action);record,raw=finish_job(job)
    check('selected geometry changes only the selected atom and keeps permanent freezes separate',
          raw['geometry_cleanup']['complete'] and job['request']['movable_atom_ids']==ids[2:]
          and coordinates()[:2]==before[:2] and coordinates()[2]!=before[2]
          and p.chemical_graph['frozen_atom_ids']==ids[:1] and p.history.position==history+1)
    points=coordinates();points[1][0]+=.3;points[1][1]+=.1;set_points(points)
    before=coordinates();s.select_atom_ids(ids[2:]);history=p.history.position
    job=cleanup(s.cleanup_outside_action);record,raw=finish_job(job)
    check('complementary geometry moves the outside atom using the original stable-ID scope',
          raw['geometry_cleanup']['complete'] and job['request']['movable_atom_ids']==ids[:2]
          and coordinates()[0]==before[0] and coordinates()[2]==before[2]
          and coordinates()[1]!=before[1] and p.history.position==history+1)
    anchor=coordinates()[0]
    points=[anchor,[anchor[0]+2.,anchor[1],anchor[2]],[anchor[0],anchor[1]+.5,anchor[2]]];set_points(points)
    before=coordinates();history=p.history.position;s.select_atom_ids(ids[2:])
    job=cleanup(s.cleanup_selection_action);record,raw=finish_job(job)
    check('native success cannot adopt an unsatisfied immutable geometry interval',
          raw['geometry_cleanup']['status']=='partial_targets' and not raw['geometry_cleanup']['complete']
          and coordinates()==before and p.history.position==history)
    build('O');points=[[v*1.5 for v in point] for point in coordinates()];set_points(points)
    before=coordinates();history=p.history.position;s.max_steps.setValue(1)
    job=cleanup();record,raw=finish_job(job)
    check('a genuine native one-step failure retains its result without document adoption',
          raw['geometry_cleanup']['native_result']['iterations']==1 and not raw['geometry_cleanup']['complete']
          and coordinates()==before and p.history.position==history)
    s.max_steps.setValue(500)
    # Hold only the read phase while a real unapplied source edit arrives.
    entered=threading.Event();release=threading.Event();original_request=core.chemical_request
    def delayed_reader(operation,**kwargs):
        if operation=='model_geometry_validate':
            entered.set()
            if not release.wait(15):raise TimeoutError('test reader was not released')
        return original_request(operation,**kwargs)
    core.chemical_request=delayed_reader
    try:
        job=cleanup();wait(entered.is_set)
        p.model.setData(p.model.index(1,7),p.model.atoms[1].x+.01)
        release.set();record,raw=finish_job(job)
    finally:release.set();core.chemical_request=original_request
    check('an edit during the actual asynchronous reader prevents stale geometry adoption',
          raw['geometry_cleanup']['complete'] and s.coordinate_draft is not None
          and coordinates()==before and p.history.position==history)
    s.cancel_coordinate_edits();wait(lambda:s.coordinate_draft is None)
    job=cleanup();count=len(wb.controller.records);s.clean_geometry()
    check('duplicate geometry requests retain the single existing owner and job',
          len(wb.controller.records)==count and s.job['id']==job['id'])
    s.stop_job();wait(lambda:not wb.controller.busy() and not s.job)
    record=next(r for r in wb.controller.records if r['id']==job['id'])
    check('cancelling geometry preserves the document and an actual cancellation record',
          record['status']=='cancelled' and coordinates()==before and p.history.position==history)
    original_start=wb.controller.start
    def short_deadline(record):record['timeout_seconds']=.001;return original_start(record)
    wb.controller.start=short_deadline
    try:
        job=cleanup();wait(lambda:not wb.controller.busy() and not s.job)
    finally:wb.controller.start=original_start
    record=next(r for r in wb.controller.records if r['id']==job['id'])
    check('an actual geometry process deadline is retained without adoption',
          record.get('timeout') and record['status']=='timed_out' and coordinates()==before
          and p.history.position==history)
    job=cleanup();record,raw=finish_job(job)
    check('a fresh geometry retry succeeds through the same owner after cancellation and deadline',
          raw['geometry_cleanup']['complete'] and p.history.position==history+1)
    # Both a changed byte stream and a digest-pinned semantically false result
    # must fail inside the actual production read phase.
    for mode in ['changed_bytes','pinned_false_cost']:
        build('O');set_points([[v*1.5 for v in point] for point in coordinates()])
        before=coordinates();history=p.history.position;original_finish=core.finish_record
        def tampered_finish(record,*args):
            path=Path(record['directory'])/'molecule_result.json'
            path.with_name('molecule_result.before-test-tamper.json').write_bytes(path.read_bytes())
            if mode=='pinned_false_cost':
                data=json.loads(path.read_text());data['geometry_cleanup']['cost_after']+=1.
                path.write_text(json.dumps(data))
                pin_modified_output(record,path)
            final=original_finish(record,*args)
            if mode=='changed_bytes':path.write_bytes(path.read_bytes()+b' ')
            return final
        core.finish_record=tampered_finish
        try:job=cleanup();record,raw=finish_job(job)
        finally:core.finish_record=original_finish
        check('the actual reader rejects '+mode+' without history or coordinate changes',
              coordinates()==before and p.history.position==history
              and s.optimization_status.text()=='几何整理结果核对失败，未采用。'
              and (mode!='pinned_false_cost' or '无法由保存的参考复算' in notices[-1]))
    from tests.workbench.test_geometry_sites import DistanceIntervals
    wb.async_call(DistanceIntervals().declared_cisplatin,lambda result:s.commit(result));wait(lambda:not wb.pending)
    points=coordinates();points[1]=[v+d for v,d in zip(points[1],[.15,.10,.07])];set_points(points)
    history=p.history.position;job=cleanup();record,raw=finish_job(job)
    check('declared cisplatin uses the actual same owner, proper shape reference and original angle gate',
          raw['geometry_cleanup']['complete'] and p.history.position==history+1
          and raw['coordinate_provenance']['geometry_targets']['shape_terms']
          and max(c['max_angle_error_degree'] for c in raw['geometry_cleanup']['center_observations'])<=1e-3)
    w.resize(1024,768);s.tabs.setCurrentIndex(1);pump(.15)
    w.grab().save(str(out/'geometry-cleanup-compact-zh.png'))
    w.presentation.set_language('en',persist=False);pump(.15)
    check('all geometry scopes, meaning and actual dynamic result status translate',
          s.geometry_cleanup_button.text()=='Geometry cleanup'
          and s.cleanup_selection_action.text()=='Current selection'
          and s.cleanup_outside_action.text()=='Outside selection'
          and 'physical energy' in s.geometry_cleanup_button.toolTip()
          and s.optimization_status.text().startswith('Geometry cleanup · dimensionless deviation ')
          and 'energy optimization has not been performed' in s.optimization_status.text())
    w.grab().save(str(out/'geometry-cleanup-compact-en.png'))
    scroll=s.tabs.widget(1);scroll.ensureWidgetVisible(s.optimization_status);pump(.1)
    w.grab().save(str(out/'geometry-cleanup-status-en.png'))
    w.presentation.set_language('zh_CN',persist=False)
    pump(.1);scroll.ensureWidgetVisible(s.optimization_status);pump(.1)
    w.grab().save(str(out/'geometry-cleanup-status-zh.png'))

    # MOL cannot preserve every native NoImplicit flag. Exercise the real
    # declared-centre source which exposed that loss, through the same owner.
    def declared_fluoride():
        result=core.chemical_request('model_coordination',action='create',element='La',charge=3,
            geometry='octahedral',slots=[dict(bond='in',length=2.3+.03*i,occupant_id=None)for i in range(6)])
        for i in range(6):
            result=core.chemical_request('model_coordination',action='attach',molblock=result['molblock'],
                atom_ids=result['atom_ids'],coordinates=[[a[k]for k in ('x','y','z')]for a in result['atoms']],
                no_implicit_hydrogens=[row['no_implicit']for row in result['atom_properties']],
                geometry_centers=result['geometry_centers'],center_id=result['atom_ids'][0],site=i,
                length=2.3+.03*i,attachment=dict(type='atom',element='F',charge=-1))
        return result
    wb.async_call(declared_fluoride,lambda result:s.commit(result));wait(lambda:not wb.pending)
    original=copy.deepcopy(p.chemical_graph)
    check('all six native fluoride atoms retain their explicit hydrogen-inference state',
          all(row['no_implicit'] is True for row in original['atom_properties'][1:]))
    points=coordinates();points[-1]=[v+d for v,d in zip(points[-1],[.1,.04,.02])];set_points(points)
    before=copy.deepcopy(p.history.capture());history=p.history.position
    job=cleanup();record,raw=finish_job(job)
    check('declared fluoride cleanup preserves its actual source state through worker and strict reader',
          raw['geometry_cleanup']['complete'] and record['molecular_adoption']['status']=='adopted'
          and p.history.position==history+1 and raw['atom_properties']==original['atom_properties']
          and all(raw[key]==original[key]for key in ('atom_ids','bonds','formal_charges','isotope_numbers'))
          and max(c['max_angle_error_degree']for c in raw['geometry_cleanup']['center_observations'])<=1e-3)
    after=copy.deepcopy(p.history.capture());p.history.move(-1)
    check('fluoride cleanup undo restores exact coordinates and atomic state',p.history.capture()==before)
    p.history.move(1)
    check('fluoride cleanup redo restores exact coordinates, atomic state and provenance',p.history.capture()==after)
    portable=s.save_document(out/'declared-fluoride.molcpmpass.json');saved=json.loads(portable.read_text())
    check('the portable source explicitly records the fluoride hydrogen-inference flags',
          saved['molecule']['no_implicit_hydrogens']==[row['no_implicit']for row in raw['atom_properties']])
    build('O');p.history.mark_saved();wb.desktop.open_paths([portable]);wait(lambda:not wb.pending)
    check('fluoride archive reopening restores all atom flags and its full scientific record',
          coordinates()==[[atom[key]for key in ('x','y','z')]for atom in after['atoms']]
          and all(p.chemical_graph[key]==after['chemical_graph'][key]for key in
              ('atom_ids','atom_properties','formal_charges','isotope_numbers','bonds','geometry_centers',
               'coordinate_provenance','internal_constraints')))

    # Explicit regeneration keeps the original source, its actual conformer
    # reference and the unchanged constraint-refinement stage in one owner.
    build('O');ids=p.chemical_graph['atom_ids'];before=coordinates()
    rows=[dict(kind='B',atom_ids=ids[:2],target=coordinate_value(before,'B',[0,1])),
          dict(kind='A',atom_ids=[ids[1],ids[0],ids[2]],target=coordinate_value(before,'A',[1,0,2]))]
    declared_archive('generation-water',rows);s.seed.setValue(42);s.max_steps.setValue(500)
    s.tabs.setCurrentIndex(0);before=coordinates();history=p.history.position
    click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    check('explicit3D uses the actual existing file worker with source and only its declared parameters',
          record['kind']=='molecular_embed' and job['operation']=='model_embed'
          and not {'method','count'} & set(job['request']) and job['request']['seed']==42
          and job['request']['generation_policy']==GENERATION_POLICY_JOINT
          and job['request']['geometry_reference_policy']==GEOMETRY_REFERENCE_DECLARED_INTERNAL
          and record['expected_outputs']==[dict(path='molecule_result.json',format='file')]
          and raw['coordinate_provenance']['schema_version']==3
          and raw['coordinate_provenance']['generation_policy']==GENERATION_POLICY_JOINT
          and raw['geometry_generation']['complete'])
    after=coordinates();provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance'])
    check('actual3D generation honors original B/A constraints and adopts as one history step',
          p.history.position==history+1 and before!=after and p.chemical_graph['internal_constraints']==rows
          and all(r['satisfied'] for r in raw['geometry_generation']['constraint_observations'])
          and record['molecular_adoption']['status']=='adopted')
    check('generation provenance retains original source, actual reference, native refinement and pinned bytes',
          provenance['source_molecule']['coordinates']==before and provenance['embedding_invocations']==1
          and provenance['source_molecule']['no_implicit_hydrogens']==job['request']['no_implicit_hydrogens']
          and provenance['refinement_metadata']==raw['geometry_cleanup']
          and provenance['generation_summary']==raw['geometry_generation']
          and provenance['result_sha256']==core.sha256(Path(record['directory'])/'molecule_result.json')
          and not provenance['optimized'] and not provenance['physical_potential'])
    p.history.move(-1)
    check('one generation undo restores the exact source and constraints',coordinates()==before
          and p.chemical_graph['internal_constraints']==rows)
    p.history.move(1)
    check('generation redo restores the same reference and native phase record',coordinates()==after
          and p.chemical_graph['coordinate_provenance']==provenance)
    document=s.save_document(out/'generated-water.molcpmpass.json');digest=core.sha256(document)
    build('CC');p.history.mark_saved();wb.desktop.open_paths([document]);wait(lambda:not wb.pending)
    check('the original archive reopens all generation phases and exact adopted coordinates',
          coordinates()==after and p.chemical_graph['coordinate_provenance']==provenance
          and p.chemical_graph['internal_constraints']==rows and core.sha256(document)==digest)
    history=p.history.position;click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    check('identical native regeneration keeps history and the existing document provenance unchanged',
          raw['geometry_generation']['complete'] and not raw['geometry_generation']['coordinates_changed']
          and coordinates()==after and p.history.position==history
          and p.chemical_graph['coordinate_provenance']==provenance
          and record['molecular_adoption']['status']=='unchanged')
    build('[13CH3][C@H](O)C(=O)O');ids=p.chemical_graph['atom_ids'];before=coordinates()
    declared_archive('generation-prior-conflict',[dict(kind='B',atom_ids=ids[:2],target=coordinate_value(before,'B',[0,1]))])
    history=p.history.position;click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    check('a specified distance remains distinct from a geometric prior through actual adoption',
          raw['geometry_generation']['complete'] and p.history.position==history+1
          and raw['geometry_cleanup']['complete']
          and raw['geometry_generation']['refinement_review']['default_reference_observations']['violated_pair_count']==1
          and raw['geometry_generation']['source_stereochemistry_preserved']
          and '对原子距离偏离默认构建参考' in s.model_note.text())
    w.resize(1024,768);s.tabs.setCurrentIndex(1);s.tabs.widget(1).ensureWidgetVisible(s.optimization_status);pump(.1)
    w.grab().save(str(out/'generation-prior-compact-zh.png'))
    w.presentation.set_language('en',persist=False);pump(.1);s.tabs.widget(1).ensureWidgetVisible(s.optimization_status);pump(.1)
    check('generation counts and the actual prior-conflict explanation translate together',
          s.optimization_status.text().startswith('3D generation · ')
          and 'atom-pair distance differs from the default construction reference' in s.optimization_status.text()
          and 'energy optimization has not been performed' in s.optimization_status.text())
    w.grab().save(str(out/'generation-prior-compact-en.png'));w.presentation.set_language('zh_CN',persist=False)
    run_declared_angle_workflow()
    p.history.mark_saved();s.new_molecule()
    wb.async_call(lambda:core.chemical_request('edit_graph',atoms=[dict(element='C',charge=0,x=0.,y=0.,z=0.),
        dict(element='C',charge=0,x=1.5,y=0.,z=0.),dict(element='O',charge=0,x=2.5,y=1.,z=0.)],
        bonds=[dict(a=1,b=2,order='1'),dict(a=2,b=3,order='1')],add_hydrogens=False),
        lambda result:p.accept_molecule(result,None,reset_history=True))
    wait(lambda:not wb.pending);ids=list(p.chemical_graph['atom_ids']);p.pick(1);p.mark(True)
    history=p.history.position;click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    proof=raw['geometry_generation'];marks={i:a.qm for i,a in zip(p.chemical_graph['atom_ids'],p.model.atoms)}
    check('actual implicit-H regeneration preserves existing atoms and inherits their QM/MM region',
          proof['complete'] and len(ids)==3 and len(proof['added_hydrogen_atom_ids'])==6
          and p.history.position==history+1 and sum(marks.values())==4
          and all(marks[h]==marks[parent] for h,parent in proof['added_hydrogen_parent_ids'].items())
          and len(proof['added_qm_hydrogen_atom_ids'])==3)
    archive=s.save_document(out/'generated-ethanol-regions.molcpmpass.json');provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance'])
    after=coordinates();build('O');p.history.mark_saved();wb.desktop.open_paths([archive]);wait(lambda:not wb.pending)
    check('portable generation preserves added-H parent identities, source regions and current region marks',
          coordinates()==after and p.chemical_graph['coordinate_provenance']==provenance
          and {i:a.qm for i,a in zip(p.chemical_graph['atom_ids'],p.model.atoms)}==marks)
    build('O');ids=p.chemical_graph['atom_ids']
    declared_archive('generation-unrelated-prior',[dict(kind='A',atom_ids=[ids[1],ids[0],ids[2]],target=90.)])
    before=coordinates();history=p.history.position;click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    check('the original90degree case now adopts its declared model and retains the default mismatch',
          record['status']=='process_succeeded' and raw['geometry_generation']['complete']
          and p.history.position==history+1 and record['molecular_adoption']['status']=='adopted'
          and raw['geometry_generation']['refinement_review']['default_reference_observations']['violated_pair_count']==1
          and '默认构建参考'in s.model_note.text())
    build('C');ids=p.chemical_graph['atom_ids']
    declared_archive('generation-retained-prior-conflict',[
        dict(kind='A',atom_ids=[ids[1],ids[0],ids[2]],target=170.)])
    before=coordinates();history=p.history.position;click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    remaining=raw['geometry_generation'].get('refinement_review')
    check('proven incompatible unmodified reference pairs remain diagnostic without adoption',
          record['status']=='process_succeeded' and not raw['geometry_generation']['complete']
          and coordinates()==before and p.history.position==history
          and record['molecular_adoption']['status']=='incomplete'
          and (remaining is not None and remaining['unresolved_pair_violation_count']>0
               or bool(raw['geometry_generation']['refinement_error'])))
    build('CCCC');ids=p.chemical_graph['atom_ids']
    declared_archive('generation-native1',[dict(kind='D',atom_ids=ids[:4],target=179.)]);s.max_steps.setValue(1)
    before=coordinates();history=p.history.position;click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    check('a genuine native1 generation failure retains its actual step count without adoption',
          raw['geometry_cleanup']['native_result']['iterations']==1 and not raw['geometry_generation']['complete']
          and coordinates()==before and p.history.position==history and record['molecular_adoption']['status']=='incomplete')
    s.max_steps.setValue(500);build('O');before=coordinates();history=p.history.position
    original_request=core.chemical_request
    for mode in ['late_draft','cancel_validation']:
        entered=threading.Event();release=threading.Event()
        def delayed_generation_reader(operation,**kwargs):
            if operation=='model_generation_validate':
                entered.set()
                if not release.wait(15):raise TimeoutError('test reader was not released')
            return original_request(operation,**kwargs)
        core.chemical_request=delayed_generation_reader
        try:
            click(s.generate_action);job=copy.deepcopy(s.job);wait(entered.is_set)
            check('the existing owner retains the actual read phase: '+mode,
                  s.job.get('reading') and not wb.controller.busy())
            if mode=='late_draft':p.model.setData(p.model.index(1,7),p.model.atoms[1].x+.01)
            else:s.stop_job()
            release.set();record,raw=finish_job(job)
        finally:release.set();core.chemical_request=original_request
        check('actual source editing or validation cancellation preserves the document: '+mode,
              raw['geometry_generation']['complete'] and record['status']=='process_succeeded'
              and coordinates()==before and p.history.position==history
              and record['molecular_adoption']['status']==('source_changed' if mode=='late_draft' else 'cancelled_during_validation'))
        if s.coordinate_draft is not None:s.cancel_coordinate_edits()
    # A failed worker must be visible even when both result labels are below
    # the scroll viewport. Exercise the real warning and dismiss its OK button.
    before=coordinates();history=p.history.position;warnings=[]
    def dismiss_generation_warning():
        dialog=app.activeModalWidget()
        if isinstance(dialog,QMessageBox):
            warnings.append(dict(text=dialog.text(),visible=dialog.isVisible()))
            dialog.grab().save(str(out/'generation-worker-error-warning.png'))
            QTest.mouseClick(dialog.button(QMessageBox.Ok),Qt.LeftButton)
    timer=QTimer();timer.timeout.connect(dismiss_generation_warning);timer.start(30)
    wb.notice=native_notice
    try:
        # This existing API admission guard makes a real worker fail before any
        # embedding. It does not rerun or alter the failed500-atom calculation.
        s.start_model_job('model_embed',dict(seed=True));job=copy.deepcopy(s.job)
        record,raw=finish_job(job)
    finally:timer.stop();wb.notice=notices.append
    check('an actual failed generation worker shows a visible warning and preserves the source',
          record['status']=='process_failed' and raw is None and coordinates()==before
          and p.history.position==history and len(warnings)==1 and warnings[0]['visible']
          and warnings[0]['text']=='三维生成未完成，未采用结果。')
    click(s.generate_action);job=copy.deepcopy(s.job);count=len(wb.controller.records);s.generate_3d()
    check('duplicate3D requests cannot replace the actual current owner',s.job['id']==job['id'] and len(wb.controller.records)==count)
    QTimer.singleShot(30,s.stop_job);wait(lambda:not wb.controller.busy() and not s.job)
    record=next(r for r in wb.controller.records if r['id']==job['id'])
    check('native generation cancellation preserves source coordinates and history',
          record['status']=='cancelled' and coordinates()==before and p.history.position==history)
    original_start=wb.controller.start
    def generation_deadline(record):record['timeout_seconds']=.001;return original_start(record)
    wb.controller.start=generation_deadline
    try:click(s.generate_action);job=copy.deepcopy(s.job);wait(lambda:not wb.controller.busy() and not s.job)
    finally:wb.controller.start=original_start
    record=next(r for r in wb.controller.records if r['id']==job['id'])
    check('native generation deadline preserves the real timeout and original document',
          record['status']=='timed_out' and record.get('timeout') and coordinates()==before and p.history.position==history)
    click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
    check('generation retries through the same owner after native cancellation and deadline',
          raw['geometry_generation']['complete'] and p.history.position==history+1)
    for mode in ['changed_bytes','pinned_false_completion','pinned_overflow']:
        build('C'if mode=='pinned_false_completion'else'O');ids=p.chemical_graph['atom_ids']
        if mode=='pinned_false_completion':declared_archive('generation-false-completion',[
            dict(kind='A',atom_ids=[ids[1],ids[0],ids[2]],target=170.)])
        before=coordinates();history=p.history.position;original_finish=core.finish_record
        def changed_generation_finish(record,*args):
            path=Path(record['directory'])/'molecule_result.json'
            path.with_name('molecule_result.before-test-tamper.json').write_bytes(path.read_bytes())
            if mode=='pinned_false_completion':
                data=json.loads(path.read_text())
                assert not data['geometry_generation']['complete'] and data['geometry_generation']['incomplete_reasons']
                for summary in [data['geometry_generation'],data['coordinate_provenance']['generation_summary']]:
                    summary['complete']=True;summary['incomplete_reasons']=[]
                path.write_text(json.dumps(data))
            if mode=='pinned_overflow':
                text=path.read_text().rstrip();assert text.endswith('}')
                path.write_text(text[:-1]+',"unused_numeric_field":1e999}')
            if mode.startswith('pinned_'):pin_modified_output(record,path)
            final=original_finish(record,*args)
            if mode=='changed_bytes':path.write_bytes(path.read_bytes()+b' ')
            return final
        core.finish_record=changed_generation_finish
        try:click(s.generate_action);job=copy.deepcopy(s.job);record,raw=finish_job(job)
        finally:core.finish_record=original_finish
        check('the actual generation reader rejects '+mode+' before adoption',
              coordinates()==before and p.history.position==history and record['molecular_adoption']['status']=='validation_failed'
              and (mode!='pinned_false_completion' or '复算不一致' in notices[-1])
              and (mode!='pinned_overflow' or '非有限 JSON 数值' in notices[-1]))
    count=len(wb.controller.records);p.chemical_graph['cell_angstrom']=[[10.,0.,0.],[0.,10.,0.],[0.,0.,10.]]
    try:
        s.generate_3d();blocked=s.save_document(out/'unsupported-periodic.molcpmpass.json')
        check('known periodic data cannot silently become an isolated generation or archive',
              s.job is None and len(wb.controller.records)==count and blocked is None
              and not (out/'unsupported-periodic.molcpmpass.json').exists() and 'cell_angstrom' in p.chemical_graph)
    finally:p.chemical_graph.pop('cell_angstrom')
    if args.large_source:
        # Explicitly load a retained diagnostic fixture; this is a storage gate,
        # not automatic adoption or a claim that its failed solver converged.
        from czy_workbench.molecular_geometry import DistanceIntervalObjective
        source=Path(args.large_source).resolve();digest=core.sha256(source)
        p.history.mark_saved();check('large diagnostic fixture opens through the existing owner',
                                    wb.desktop.open_paths([source]))
        wait(lambda:not wb.pending)
        before=coordinates();ids=list(p.chemical_graph['atom_ids'])
        provenance=copy.deepcopy(p.chemical_graph['coordinate_provenance'])
        targets=DistanceIntervalObjective.from_payload(provenance['geometry_targets'])
        check('the retained500-atom diagnostic reference has all124750 unique pairs',
              len(ids)==500 and len(targets.pairs)==124750 and not provenance['optimized'])
        portable=s.save_document(out/'geometry-capacity500.molcpmpass.json')
        check('the actual Qt save path fits the existing16MiB archive ceiling',
              portable is not None and 4*1024*1024<portable.stat().st_size<=16*1024*1024)
        portable_digest=core.sha256(portable)
        build('O');p.history.mark_saved();wb.desktop.open_paths([portable]);wait(lambda:not wb.pending)
        check('the actual500-atom archive reopens with byte-exact identities, coordinates and model provenance',
              p.chemical_graph['atom_ids']==ids and coordinates()==before
              and p.chemical_graph['coordinate_provenance']==provenance
              and core.sha256(portable)==portable_digest and core.sha256(source)==digest)
        report['large_archive']=dict(source=str(source),source_sha256=digest,path=str(portable),
            sha256=portable_digest,size=portable.stat().st_size,atoms=500,pairs=124750,
            scope='Diagnostic archive capacity/reopen only; native failure remains a failure and physical optimization remains false.')
try:
    if args.generation_fragments:run_generation_fragments(args.generation_fragments)
    elif args.generation_capacity:run_generation_capacity(args.generation_capacity)
    else:run_standard_workflow()
except BaseException:
    report['errors'].append(traceback.format_exc())
    w.grab().save(str(out/'failure.png'))
finally:
    report['notices']=notices
    report['passed']=not report['errors']
    core.atomic_json(out/'result.json',report)
    if s.coordinate_draft is not None:s.cancel_coordinate_edits()
    if wb.controller.busy():s.stop_job();wait(lambda:not wb.controller.busy() and not s.job)
    wait(lambda:not wb.pending)
    p.history.mark_saved();w.close();pump(.1)
print(json.dumps(dict(passed=report['passed'],checks=len(report['checks']),errors=report['errors'])),flush=True)
raise SystemExit(not report['passed'])
