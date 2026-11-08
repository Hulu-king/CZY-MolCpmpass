"""Real desktop, RDKit and CP2K molecular workflow in an isolated project."""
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
args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import QEventLoop,QTimer,Qt,QPoint,QPointF,QMimeData,QUrl
from PySide6.QtGui import QDragEnterEvent,QDropEvent,QKeySequence
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QFileDialog,QMessageBox
from czy_workbench import core
from czy_workbench.molecular_quantum import build_input,read_quantum_output
from czy_workbench.standalone import create_window

core.SETTINGS=out/'tools.json'
app=QApplication([]);project=out/'teaching project';project.mkdir()
w,module=create_window(app,str(project),native_only=True,preferences=out/'preferences.json')
w.resize(1440,1000);w.show()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace
results={'checks':[],'errors':[],'runs':[],'scope':'teaching molecules; software and numerical checks, not research method validation'}
notices=[];plots=[];wb.notice=notices.append
wb.plot=lambda *a,**k:plots.append(a)

def pump(seconds=.05):
    loop=QEventLoop();QTimer.singleShot(max(1,int(seconds*1000)),loop.quit);loop.exec()

def wait(predicate,seconds=60):
    until=time.monotonic()+seconds
    while time.monotonic()<until:
        pump()
        if predicate():return
    raise TimeoutError('molecular workflow timed out: '+repr(notices[-5:]))

def check(name,condition):
    if not condition:raise AssertionError(name)
    results['checks'].append(name);core.atomic_json(out/'progress.json',results)

def js(expression):
    response=[];p.web.page().runJavaScript(expression,response.append)
    wait(lambda:bool(response),20);return response[0]

def idle():return not wb.pending and not wb.controller.busy() and s.job is None

def molecule(smiles):
    p.history.mark_saved();p.smiles.setText(smiles);p.build_molecule()
    wait(lambda:not wb.pending)
    wait(lambda:js('window.loaded===true') is True)

def finish_job(seconds=120):
    wait(idle,seconds)
    record=wb.controller.records[-1];results['runs'].append({'id':record['id'],'kind':record['kind'],'status':record['status'],'directory':record['directory']})
    return record

try:
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    check('canvas workspace is the default and all four stages share the structure owner',wb.stack.currentIndex()==wb.pages['structure'] and s.tabs.count()==4 and s.page is p)
    molecule('[2H]C');ids=p.chemical_graph['atom_ids']
    nuclide=next(i for i,n in enumerate(p.chemical_graph['isotope_numbers']) if n==2)
    ordinary=next(i for i,a in enumerate(p.model.atoms) if a.element=='H' and not p.chemical_graph['isotope_numbers'][i])
    for flag,index in [('nuclide',nuclide),('frozen',ordinary),('qm',ordinary),('constraint',ordinary)]:
        identity=ids[index]
        p.chemical_graph['frozen_atom_ids']=[identity] if flag=='frozen' else []
        p.model.atoms[index].qm=flag=='qm'
        c=next(i for i,a in enumerate(p.model.atoms) if a.element=='C')
        p.chemical_graph['internal_constraints']=([dict(kind='B',atom_ids=[ids[c],identity],
            target=math.dist([getattr(p.model.atoms[c],k) for k in ('x','y','z')],
                [getattr(p.model.atoms[index],k) for k in ('x','y','z')]))] if flag=='constraint' else [])
        p.model.geometryChanged.emit();s.select_atom_ids([identity]);pump(.1)
        before=p.history.capture();position=p.history.position;count=len(notices)
        s.edit('attach_fragment',fragment='fluoro');wait(lambda:not wb.pending)
        check('the native builtin graft preserves the complete '+flag+' hydrogen document on refusal',
            p.history.capture()==before and p.history.position==position
            and len(notices)>count and '普通中性末端氢' in notices[-1])
        p.model.atoms[index].qm=False
    p.chemical_graph['internal_constraints']=[];p.chemical_graph['frozen_atom_ids']=[]
    molecule('CCO')
    ethanol=copy.deepcopy(p.chemical_graph);ethanol_ids=list(ethanol['atom_ids'])
    check('real ethanol embedding includes explicit H, graph, stable atom identities and independent 2D coordinates',len(p.model.atoms)==9 and len(ethanol_ids)==9 and len(set(ethanol_ids))==9 and len(s.canvas.positions)==9 and ethanol['properties']['implicit_hydrogens']==0)
    s.view_tabs.setCurrentIndex(1);pump(.2)
    point=s.canvas.mapFromScene(QPointF(s.canvas.positions[0][0]*65,-s.canvas.positions[0][1]*65))
    QTest.mouseClick(s.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point)
    check('actual 2D canvas click selects the same atom in the shared table',p.selected_rows()==[0] and s.selected_ids()==[ethanol_ids[0]])
    p.mark(True);s.freeze(True);pump(.2)
    check('QM tags and frozen atom identities coexist',p.model.atoms[0].qm and p.chemical_graph['frozen_atom_ids']==[ethanol_ids[0]])
    position=p.history.position
    hydrogen=next(i for i,a in enumerate(p.model.atoms) if a.element=='H')
    p.pick(hydrogen+1);before={identity:[a.x,a.y,a.z] for identity,a in zip(ethanol_ids,p.model.atoms)}
    s.edit('attach_fragment',fragment='methyl');wait(lambda:not wb.pending)
    graph=p.chemical_graph
    check('fragment substitution keeps surviving source atoms, positions, QM and frozen identities',graph['properties']['formula']=='C3H8O' and p.model.atoms[0].qm and graph['frozen_atom_ids']==[ethanol_ids[0]] and all([a.x,a.y,a.z]==before[identity] for a,identity in zip(p.model.atoms,graph['atom_ids']) if identity in before))
    p.history.move(-1)
    check('one undo restores the entire pre-graft graph and identities',p.chemical_graph['atom_ids']==ethanol_ids and len(p.model.atoms)==9 and p.history.position==position)
    p.history.move(1);s.view_tabs.setCurrentIndex(0);s.drag_mode.setCurrentIndex(1)
    wait(lambda:js('window.loaded===true && window.atomIds.length===12') is True)
    check('real NGL has drag controls and a frozen atom representation',js('typeof NGL.MouseActions.rotateDrag==="function" && typeof stage.trackballControls.panAtom==="function" && window.modelComponent.reprList.some(r=>r.name==="frozen")') is True)
    # Use the actual NGL drag callback and WebChannel drop signal. The preview
    # mutates the viewer only; the document changes once when it is dropped.
    drag_index=2
    start=[p.model.atoms[drag_index-1].x,p.model.atoms[drag_index-1].y,p.model.atoms[drag_index-1].z]
    history=p.history.position
    js('(()=>{stage.transformAtom=window.modelComponent.structure.getAtomProxy(1);stage.transformComponent=window.modelComponent;stage.mouseObserver.buttons=1;stage.mouseObserver.key=0;stage.mouseObserver.signals.dragged.dispatch(12,6);return window.dragEdit!==null;})()')
    check('NGL drag preview leaves authoritative coordinates unchanged',start==[p.model.atoms[1].x,p.model.atoms[1].y,p.model.atoms[1].z] and p.history.position==history and js('window.dragEdit!==null') is True)
    js('window.dispatchEvent(new MouseEvent("mouseup"));true')
    wait(lambda:p.history.position>history)
    check('dropping a 3D atom commits one undoable edit with the same atom identity',p.history.position==history+1 and p.chemical_graph['atom_ids'][1]==graph['atom_ids'][1] and start!=[p.model.atoms[1].x,p.model.atoms[1].y,p.model.atoms[1].z])
    p.history.move(-1);wait(lambda:js('window.loaded===true') is True)
    history=p.history.position
    js('(()=>{stage.transformAtom=window.modelComponent.structure.getAtomProxy(1);stage.transformComponent=window.modelComponent;stage.mouseObserver.buttons=1;stage.mouseObserver.key=0;stage.mouseObserver.signals.dragged.dispatch(10,5);document.dispatchEvent(new KeyboardEvent("keydown",{key:"Escape"}));window.dispatchEvent(new MouseEvent("mouseup"));return window.dragEdit===null;})()')
    pump(.2)
    check('Esc cancels a 3D preview without changing the document or history',p.history.position==history and start==[p.model.atoms[1].x,p.model.atoms[1].y,p.model.atoms[1].z])
    check('frozen atoms cannot begin a 3D drag',js('(()=>{stage.transformAtom=window.modelComponent.structure.getAtomProxy(0);stage.transformComponent=window.modelComponent;stage.mouseObserver.buttons=1;stage.mouseObserver.key=0;stage.mouseObserver.signals.dragged.dispatch(10,5);return window.dragEdit===null;})()') is True)
    frozen=list((p.model.atoms[0].x,p.model.atoms[0].y,p.model.atoms[0].z));s.max_steps.setValue(1000)
    s.start_model_job('model_optimize');record=finish_job()
    opt=s.last_result['optimization']
    check('actual constrained force field calculation converges, decreases energy and preserves frozen coordinates',record['status']=='process_succeeded' and opt['converged'] and opt['energy_after']<opt['energy_before'] and frozen==[p.model.atoms[0].x,p.model.atoms[0].y,p.model.atoms[0].z] and opt['energy_unit']=='kcal/mol')
    check('optimization has durable input, result, executable hash and captured logs',all((Path(record['directory'])/name).is_file() for name in ['molecule_request.json','molecule_result.json','run.json','execution.log']) and record.get('program_sha256')==core.sha256(record['program']))
    p.model.setData(p.model.index(1,7),p.model.atoms[1].x+.1)
    s.apply_coordinate_edits();wait(lambda:not wb.pending and s.coordinate_draft is None)
    check('a coordinate edit invalidates the displayed prior energy',s.computed_signature!=p.history.geometry_signature() and '旧分子状态' in s.optimization_status.text())
    # Source stamp check exercises the completed worker path with a live edit.
    s.start_model_job('model_optimize');target=p.model.atoms[1].x+.05;p.model.setData(p.model.index(1,7),target);s.apply_coordinate_edits()
    finish_job();wait(lambda:not wb.pending and s.coordinate_draft is None);edited=p.history.geometry_signature()
    check('a completed calculation cannot overwrite a newer live edit',p.model.atoms[1].x==target and any('未覆盖编辑' in n for n in notices))
    # Frozen constraints must not be silently discarded by conformer search.
    s.start_model_job('model_conformers');record=finish_job()
    check('unsupported frozen conformer search fails explicitly and leaves the document intact',record['status']!='process_succeeded' and p.history.geometry_signature()==edited)
    s.freeze(False);s.conformer_count.setValue(12);s.start_model_job('model_conformers');record=finish_job()
    check('real ETKDG conformers are minimized, clustered and sorted with declared energy units',record['status']=='process_succeeded' and bool(s.frames) and all(a['energy']<=b['energy'] for a,b in zip(s.frames,s.frames[1:])) and s.last_result['post_optimization_heavy_atom_rms_threshold_angstrom']==.35)
    s.result_table.selectRow(0);s.adopt_conformer()
    check('adopting a conformer preserves the graph identity and records one current result',p.chemical_graph['atom_ids']==s.frames[0]['result']['atom_ids'] and s.computed_signature==p.history.geometry_signature())
    s.total_charge.setText('0');s.multiplicity.setText('1');s.engine.setCurrentIndex(1)
    s.preview_quantum();gaussian=s.quantum_bundle
    s.engine.setCurrentIndex(2);s.preview_quantum();orca=s.quantum_bundle
    check('Gaussian and ORCA writers use the actual current coordinates and explicit electronic state','0 1' in gaussian['text'] and '* xyz 0 1' in orca['text'] and gaussian['source_atoms'][0]['x']==p.model.atoms[0].x)
    s.multiplicity.setText('2');previous=len(notices);s.preview_quantum()
    check('invalid electron count and multiplicity are rejected',len(notices)==previous+1)
    s.multiplicity.setText('1')
    s.send_to_md()
    snapshot=Path(w.docking_aux_input.text());source_hash=core.sha256(snapshot)
    check('current graph and coordinates hand off to the existing MD ligand input without launching MD',snapshot.is_file() and snapshot.suffix=='.sdf' and not wb.controller.busy() and not w.runner.is_running())
    # Run an independent real QM geometry calculation on a tiny teaching water.
    wb.navigate('structure');molecule('O');p.pick(1);s.freeze(True)
    s.total_charge.setText('0');s.multiplicity.setText('1')
    source_ids=list(p.chemical_graph['atom_ids']);water_before=[[a.x,a.y,a.z] for a in p.model.atoms]
    s.engine.setCurrentIndex(0);s.quantum_task.setCurrentIndex(0);s.max_steps.setValue(80)
    s.start_quantum();record=finish_job(240)
    check('actual CP2K molecular geometry optimization finishes successfully',record['kind']=='cp2k_molecular' and record['status']=='process_succeeded' and s.external_result['normal'] and s.external_result['optimized'])
    check('CP2K result returns to the same molecule with inverse cell translation and frozen O',p.chemical_graph['atom_ids']==source_ids and max(abs(a-b) for a,b in zip(water_before[0],[p.model.atoms[0].x,p.model.atoms[0].y,p.model.atoms[0].z]))<2e-5 and 'quantum_result' in p.chemical_graph)
    check('the real CP2K evidence includes a finite energy and archived source/projection/trajectory',all(math.isfinite(v) for v in s.external_result['energies']) and all((Path(record['directory'])/name).is_file() for name in ['source_molecule.json','molecular_projection.json','molecule-pos-1.xyz']))
    # Drag the actual completed output over the canvas, without replacing it.
    p.history.mark_saved();signature=p.history.geometry_signature()
    mime=QMimeData();mime.setUrls([QUrl.fromLocalFile(str(Path(record['directory'])/'cp2k.out'))])
    enter=QDragEnterEvent(QPoint(10,10),Qt.CopyAction,mime,Qt.LeftButton,Qt.NoModifier)
    QApplication.sendEvent(p.web,enter)
    drop=QDropEvent(QPointF(10,10),Qt.CopyAction,mime,Qt.LeftButton,Qt.NoModifier);QApplication.sendEvent(p.web,drop)
    check('dropping a real quantum output plots energies and preserves the current molecule',enter.isAccepted() and drop.isAccepted() and plots and signature==p.history.geometry_signature())
    # Minimal text fixtures verify parsing scope, including an imaginary mode.
    fixture=project/'gaussian-format-fixture.log'
    fixture.write_text('Entering Gaussian System\n SCF Done: E(RHF) = -75.123456 A.U.\n Optimization completed.\n Standard orientation:\n ---------------------------------------------------------------------\n Center Atomic Atomic Coordinates (Angstroms)\n Number Number Type X Y Z\n ---------------------------------------------------------------------\n 1 8 0 0.000000 0.000000 0.000000\n 2 1 0 0.000000 0.000000 0.960000\n 3 1 0 0.930000 0.000000 -0.240000\n ---------------------------------------------------------------------\n Frequencies -- -123.45 1595.2 3657.1\n Normal termination of Gaussian 16\n')
    parsed=read_quantum_output(fixture)
    check('Gaussian text fixture retains signed imaginary frequency, angstrom geometry and Hartree units',parsed['normal'] and parsed['optimized'] and len(parsed['atoms'])==3 and parsed['frequencies'][0]==-123.45 and parsed['energy_unit']=='hartree')
    check('MD handoff source is unchanged after subsequent molecular calculations',core.sha256(snapshot)==source_hash)
    wb.navigate('structure');s.tabs.setCurrentIndex(0);s.view_tabs.setCurrentIndex(0);s.drag_mode.setCurrentIndex(0)
    w.resize(1440,1000);pump(.3);w.grab().save(str(out/'molecule-desktop.png'))
    w.resize(1024,768);pump(.3)
    check('compact screen retains a usable canvas and all workflow tabs',w.width()==1024 and p.web.width()>250 and p.web.height()>=220 and s.tabs.width()<=p.width() and s.canvas.minimumWidth()<p.width())
    w.grab().save(str(out/'molecule-compact.png'))
    s.view_tabs.setCurrentIndex(1);pump(.2);w.grab().save(str(out/'molecule-2d.png'))
    results['notices']=notices
except BaseException:
    results['errors'].append(traceback.format_exc())
finally:
    if wb.controller.busy():wb.controller.stop();wait(lambda:not wb.controller.busy())
    wait(lambda:not wb.pending)
    p.history.mark_saved();core.atomic_json(out/'result.json',results)
    print(json.dumps(results,ensure_ascii=False));w.close();app.processEvents()
raise SystemExit(bool(results['errors']))
