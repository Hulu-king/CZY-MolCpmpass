"""Periodic document/native editing, import/export, real EMT/PBC jobs and stale-source checks."""
import argparse,copy,json,math,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import Qt,QTimer,QEventLoop,QCoreApplication,QEvent,QPoint
from PySide6.QtGui import QKeySequence
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.desktop import file_kind
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();wb=w.workbench;m=wb.materials;notices=[];wb.notice=notices.append
result=dict(checks=[],errors=[],gaussian_invoked=False);key_events=[];undo_triggers=[]
from PySide6.QtCore import QObject
class KeyProbe(QObject):
 def eventFilter(self,obj,event):
  if event.type() in {QEvent.KeyPress,QEvent.KeyRelease,QEvent.ShortcutOverride}:
   key_events.append(dict(type=int(event.type()),key=event.key(),modifiers=event.modifiers().value,focus=repr(app.focusWidget()),active=w.isActiveWindow(),position=m.position,processing=m.processing,pending=bool(wb.pending)))
   core.atomic_json(out/'key-events.json',key_events)
  return False
probe=KeyProbe(m.table);m.table.installEventFilter(probe);m.table.viewport().installEventFilter(probe)
for action in m.table.actions():
 if action.shortcut().toString()=='Ctrl+Z':action.triggered.connect(lambda *_:undo_triggers.append(m.position))
def pump(ms=30):
 loop=QEventLoop();QTimer.singleShot(ms,loop.quit);loop.exec()
def wait(predicate,seconds=120):
 end=time.monotonic()+seconds
 while time.monotonic()<end:
  pump()
  if predicate():return
 raise TimeoutError(repr(notices))
def idle():return not wb.pending and not wb.controller.busy() and not m.processing and not m.job
def check(name,value):
 if not value:
  core.atomic_json(out/'failed-diagnostic.json',dict(name=name,focus=repr(app.focusWidget()),active=w.isActiveWindow(),position=m.position,triggers=undo_triggers,fractional=m.document['fractional_coordinates'],history=[d['fractional_coordinates'] for d in m.history]));raise AssertionError(name+': '+repr(notices))
 result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def js(code):
 values=[];m.web.page().runJavaScript(code,values.append);wait(lambda:bool(values),20);return values[0]
def example(name):
 m.mark_saved();m.example.setCurrentIndex(m.example.findData(name));m.load_example();wait(idle)
try:
 wait(lambda:len(wb.settings.results)==9 and idle());project=out/'teaching_project';project.mkdir();w.project_path_input.setText(str(project));wb.navigate('materials');example('silicon')
 check('native periodic owner retains lattice, all site identities and diamond symmetry',len(m.document['symbols'])==2 and m.description['symmetry']['number']==227 and len(set(m.document['atom_ids']))==2)
 wait(lambda:js('window.crystalLoaded===true'));check('three-dimensional crystal view loads actual cell atoms',js('window.crystalAtoms')==2)
 w.raise_();w.activateWindow();target=m.web.focusProxy() or m.web;target.setFocus();pump(200)
 xy=json.loads(js('(()=>{const c=stage.compList.find(c=>c.structure);const a=c.structure.getAtomProxy(1);const v=stage.viewerControls.getPositionOnCanvas(a.positionToVector3().applyMatrix4(c.matrix));const r=stage.viewer.renderer.domElement.getBoundingClientRect();return JSON.stringify([r.left+v.x,r.top+r.height-v.y]);})()'));point=QPoint(round(xy[0]),round(xy[1]));QTest.mouseMove(target,point);QTest.mouseClick(target,Qt.LeftButton,Qt.NoModifier,point);pump(200)
 core.atomic_json(out/'pick-diagnostic.json',dict(xy=xy,selected=m.selected_ids(),selected_indexes=[(v.row(),v.column()) for v in m.table.selectionModel().selectedIndexes()],hit=js('(()=>{const p=stage.pickingControls.pick('+str(xy[0])+',stage.viewer.height-'+str(xy[1])+');return p&&p.atom?p.atom.index:null})()')))
 check('physical crystal atom click selects the matching stable table site',m.selected_ids()==[m.document['atom_ids'][1]])
 check('crystal table selection creates one source-bound highlight',js("stage.compList.find(c=>c.structure).reprList.filter(r=>r.name==='selection').length") == 1)
 m.pick_site(0);pump(80);check('changing a crystal selection replaces the old highlight',js("stage.compList.find(c=>c.structure).reprList.filter(r=>r.name==='selection').length")==1)
 original=copy.deepcopy(m.document);m.model.setData(m.model.index(0,2),.01);m.model.setData(m.model.index(0,3),.02);wait(idle)
 check('rapid queued coordinate edits preserve both components and source identity',m.document['fractional_coordinates'][0][:2]==[.01,.02] and m.document['atom_ids']==original['atom_ids'])
 m.table.setFocus();core.atomic_json(out/'before-undo.json',dict(focus=repr(app.focusWidget()),table_focus=m.table.hasFocus(),active=w.isActiveWindow(),position=m.position,history_length=len(m.history),processing=m.processing,queue=len(m.queue),pending=bool(wb.pending),actions=[dict(text=a.text(),shortcut=a.shortcut().toString(),enabled=a.isEnabled(),visible=a.isVisible()) for a in m.table.actions()]));QTest.keySequence(m.table,QKeySequence('Ctrl+Z'));wait(idle);check('scoped crystal undo restores the last edit only',m.document['fractional_coordinates'][0][:2]==[.01,0.])
 QTest.keySequence(m.table,QKeySequence('Ctrl+Z'));wait(idle);check('second undo restores exact original fractional geometry',m.document['fractional_coordinates']==original['fractional_coordinates'])
 m.repeats[0].setValue(2);m.supercell();wait(idle);check('native supercell doubles volume and maps every periodic site',len(m.document['symbols'])==4 and abs(m.description['volume_angstrom3']-2*40.02575175)<1e-6 and len(set(m.document['atom_ids']))==4)
 m.table.selectRow(0);m.operate('freeze',dict(atom_ids=m.selected_ids()));wait(idle);ids=list(m.document['atom_ids']);constraints=copy.deepcopy(m.document['site_constraints'])
 saved=m.save(out/'supercell.molcpmpass-crystal.json');check('native crystal archive keeps explicit optimizer constraints and calculation draft',saved and not m.dirty and json.loads(saved.read_text())['site_constraints']==constraints)
 m.query(dict(action='export',document=m.document,path=str(out/'supercell.cif')),lambda value:None);wait(idle);digest=core.sha256(out/'supercell.cif')
 check('CIF follows common file-drop routing without losing the periodic owner',file_kind(out/'supercell.cif')=='crystal' and wb.desktop.open_paths([str(out/'supercell.cif')]))
 wait(idle);check('CIF plus checked source receipt restores stable identities and constraints',m.document['atom_ids']==ids and m.document['site_constraints']==constraints and core.sha256(out/'supercell.cif')==digest)
 m.operate('clear_constraints',{});wait(idle);m.layers.setValue(3);m.slab();wait(idle)
 check('surface construction records a real nonperiodic vacuum direction',m.document['pbc']==[True,True,False] and len(m.document['symbols'])==12)
 signature=m.stamp();m.calculate();wait(idle);check('unsupported low-dimensional calculation fails explicitly without changing the structure',wb.controller.records[-1]['status']!='process_succeeded' and m.stamp()==signature and m.result is None)
 example('copper');m.engine.setCurrentIndex(m.engine.findData('emt'));m.task.setCurrentIndex(m.task.findData('opt-cell'));m.force.setValue(.0001);m.calculate();m.force.setValue(.0002);wait(idle)
 check('real metal cell optimization retains named potential, stress and convergence',wb.controller.records[-1]['status']=='process_succeeded' and m.result['optimized'] and len(m.result['stress_gpa'])==6)
 signature=m.stamp();count=len(notices);m.adopt_result();check('changed model settings prevent adoption of an older optimization',len(notices)==count+1 and m.stamp()==signature)
 m.force.setValue(.0001);source_cell=copy.deepcopy(m.document['lattice_angstrom']);m.adopt_result();wait(idle);check('explicit cell adoption keeps identities and full result provenance',m.document['lattice_angstrom']!=source_cell and m.document['provenance']['result_sha256']==m.result['source_sha256'])
 m.undo(-1);wait(idle);check('periodic cell adoption is a reversible source edit',m.document['lattice_angstrom']==source_cell)
 example('silicon');m.engine.setCurrentIndex(m.engine.findData('pyscf-pbc'));m.task.setCurrentIndex(m.task.findData('bands'));m.fft.setText('15,15,15');m.calculate();wait(idle,300)
 check('native band workflow executes real periodic PBE and retained reciprocal path',wb.controller.records[-1]['status']=='process_succeeded' and m.result['scf_converged'] and len(m.result['bands']['energies_ev'])>=50 and m.result['settings']['method']=='PBE')
 m.plot_bands();pump(150);m.band_dialog.grab().save(str(out/'bands.png'))
 check('band plot renders separate lines for disconnected reciprocal branches',len(m.band_dialog.axes.lines)>len(m.result['bands']['energies_ev'][0])+4);m.band_dialog.close();w.grab().save(str(out/'materials-main.png'))
 source=m.result['source'];m.result=None;m.import_result(source);wait(idle);check('native periodic result reimport preserves active source document and energy',m.result['source']==source and m.result['energy_ev']<0 and m.document['symbols']==['Si','Si'])
 example('helium');m.engine.setCurrentIndex(m.engine.findData('pyscf-pbc'));m.method.setCurrentText('LDA');m.task.setCurrentIndex(m.task.findData('convergence'));m.convergence_levels.setText('41,41,41;51,51,51;61,61,61');m.convergence_tolerance.setValue(1.);signature=m.stamp();m.calculate();wait(idle,300)
 check('native numerical study executes all requested grids and distinguishes SCF from mesh convergence',wb.controller.records[-1]['status']=='process_succeeded' and m.result['scf_converged'] and m.result['numerical_convergence']['passed'] is False and len(m.result['numerical_convergence']['rows'])==3 and m.stamp()==signature)
 check('nonpassing mesh study remains visible with per-point immutable artifacts', '未达阈值' in m.summary.toPlainText() and (Path(m.result['source']).parent/'level-03/result.json').is_file())
 m.save(out/'convergence-draft.molcpmpass-crystal.json');check('numerical study draft survives native save',json.loads((out/'convergence-draft.molcpmpass-crystal.json').read_text())['calculation_draft']['convergence_levels']=='41,41,41;51,51,51;61,61,61')
 result['passed']=True;result['last_record']=wb.controller.records[-1]['directory'];result['notices']=notices
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
 if wb.controller.busy():wb.controller.stop();wait(idle)
 wait(lambda:not wb.pending);core.atomic_json(out/'result.json',result);m.mark_saved();wb.structure.history.mark_saved();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete);w.close();app.processEvents()
print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors']),ensure_ascii=False));raise SystemExit(not result['passed'])
