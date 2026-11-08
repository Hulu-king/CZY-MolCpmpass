"""Actual desktop options -> quantum run -> volume/spectrum/scan -> saved source state."""
import argparse,copy,json,math,os,sys,time,traceback
from unittest.mock import patch
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);parser.add_argument('--cp2k',action='store_true');args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import QTimer,QEventLoop,Qt,QPoint,QCoreApplication,QEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QDialogButtonBox,QTabWidget,QPushButton,QFileDialog
from czy_workbench import core
from czy_workbench.standalone import create_window
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];wb.notice=notices.append;wb.plot=lambda *a,**k:None
result=dict(checks=[],errors=[],gaussian_invoked=False)
if args.cp2k:
 import threading
 original_chemical_request=core.chemical_request;receipt_lock=threading.Lock();receipt_count=0
 receipt_root=out/'chemical-custody';receipt_root.mkdir()
 def observed_chemical_request(operation,**kwargs):
  global receipt_count
  with receipt_lock:receipt_count+=1;index=receipt_count
  record=dict(index=index,request=dict(operation=operation,**copy.deepcopy(kwargs)))
  try:
   response=original_chemical_request(operation,**kwargs);record['response']=copy.deepcopy(response);return response
  except BaseException as error:record['error']=repr(error);raise
  finally:core.atomic_json(receipt_root/(str(index).zfill(4)+'.json'),record)
 core.chemical_request=observed_chemical_request
 result['scope']='Actual CP2K constrained optimization and shared scan/source/history/cancel chain; no excitation, solvent or full-domain certification.'
def pump(ms=30):
 loop=QEventLoop();QTimer.singleShot(ms,loop.quit);loop.exec()
def wait(predicate,seconds=120):
 end=time.monotonic()+seconds
 while time.monotonic()<end:
  pump()
  if predicate():return
 raise TimeoutError(repr(notices))
def idle():return not wb.pending and not wb.controller.busy() and not s.job
def check(name,value):
 if not value:raise AssertionError(name+': '+repr(notices))
 result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def js(web,code):
 values=[];web.page().runJavaScript(code,values.append);wait(lambda:bool(values),20);return values[0]
def save_dialog(d):QTest.mouseClick(d.findChild(QDialogButtonBox).button(QDialogButtonBox.Save),Qt.LeftButton);pump()
def xyz():return [[a.x,a.y,a.z] for a in p.model.atoms]
try:
 wait(lambda:len(wb.settings.results)==9 and idle());project=out/'teaching_project';project.mkdir();w.project_path_input.setText(str(project));wb.navigate('structure')
 p.accept_molecule(core.chemical_request('from_smiles',smiles='[H][H]'),reset_history=True);wait(idle);source=xyz();ids=list(p.chemical_graph['atom_ids'])
 s.engine.setCurrentIndex(s.engine.findData('cp2k' if args.cp2k else 'pyscf'));s.quantum_method.setText('PBE' if args.cp2k else 'HF');s.basis.setText('DZVP-MOLOPT-SR-GTH' if args.cp2k else 'sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1');s.threads.setValue(2);p.history.mark_saved()
 bundle=s.make_quantum();steps=s.quantum_max_steps.value();s.quantum_max_steps.setValue(17 if steps!=17 else 18);count=len(notices);runs=len(wb.controller.records);before=p.history.capture();s.start_quantum(bundle)
 check('cached quantum input cannot ignore an edited optimization-step budget',len(notices)==count+1 and '先前的计算设置' in notices[-1] and len(wb.controller.records)==runs and not wb.controller.busy() and p.history.capture()==before);s.quantum_max_steps.setValue(steps)
 s.show_quantum_options();resource=s.options_dialog;resource.tabs.setCurrentIndex(resource.tabs.count()-1);resource.time_limit.setValue(90);save_dialog(resource)
 check('quantum run-time budget is an explicit document setting separate from scientific input',s.quantum_options['run_time_limit_minutes']==90 and 'run_time_limit_minutes' not in s.quantum_settings() and s.quantum_runtime_seconds()==5400)
 s.show_quantum_options();old_options=s.options_dialog;options_before=copy.deepcopy(s.quantum_options);p.pick(1);p.pick(2,additive=True);s.show_geometry_tools();geometry=s.geometry_dialog;geometry.target.setValue(math.dist(*xyz())+.01);QTest.mouseClick(geometry.apply_button,Qt.LeftButton);wait(idle);edited=p.history.capture();count=len(notices);save_dialog(old_options)
 check('old electronic options cannot overwrite a changed molecular document',len(notices)==count+1 and '配置电子结构选项期间' in notices[-1] and s.quantum_options==options_before and p.history.capture()==edited)
 old_options.reject();p.history.move(-1);wait(idle);geometry.hide()
 if not args.cp2k:
  s.show_quantum_options();d=s.options_dialog;d.states.setValue(1);d.grid.setValue(32);d.findChild(QTabWidget).setCurrentIndex(2);pump(100)
  for key in ['density','homo','lumo','esp']:QTest.mouseClick(d.fields[key],Qt.LeftButton,Qt.NoModifier,QPoint(8,d.fields[key].height()//2))
  save_dialog(d);check('editable options belong to unsaved molecular document state',not d.isVisible() and p.history.dirty and len(s.quantum_options['fields']['kinds'])==4)
  s.quantum_task.setCurrentIndex(s.quantum_task.findData('excited'));s.start_quantum();wait(idle,s.quantum_runtime_seconds()+30 if args.cp2k else 120)
  data=s.external_result;run=wb.controller.records[-1]
  check('native workflow executes real excitation and four CUBE outputs',run['status']=='process_succeeded' and len(data['fields'])==4 and len(data['excited_states']['states'])==1)
  check('vertical excitation never overwrites the molecular geometry',xyz()==source and p.chemical_graph['atom_ids']==ids)
  signature=p.history.signature(p.history.capture());position=p.history.position;s.show_fields();f=s.field_dialog
  wait(lambda:js(f.web,'window.fieldLoaded===true||!!window.fieldError'));check('volume view reports no loader failure',not js(f.web,'window.fieldError||null'))
  check('density surface loads real CUBE in a separate three-dimensional view',js(f.web,'window.fieldComponent.volume.data.length')==32**3 and js(f.web,'window.fieldComponent.reprList.length')==1)
  f.field.setCurrentIndex(next(i for i,r in enumerate(data['fields']) if r['label'].startswith('LUMO')));wait(lambda:js(f.web,'window.fieldLoaded===true') and js(f.web,'window.fieldComponent.reprList.length')==2)
  result['surface_observation']=js(f.web,'JSON.stringify({reprKeys:Object.keys(window.fieldComponent.reprList[0].repr),range:[window.fieldComponent.volume.min,window.fieldComponent.volume.max]})')
  wait(lambda:js(f.web,'window.fieldComponent.reprList.every(r=>r.repr.surface&&r.repr.surface.position.length>0)'))
  check('orbital view displays nonempty positive and negative surfaces',js(f.web,'window.fieldComponent.volume.min<0&&window.fieldComponent.volume.max>0&&window.fieldComponent.reprList.length===2'))
  f.level.setValue(.03);f.opacity.setValue(.5);pump(120);f.grab().save(str(out/'orbital-view.png'))
  check('field controls leave scientific coordinates, document signature and history unchanged',xyz()==source and p.history.signature(p.history.capture())==signature and p.history.position==position)
  f.close();s.show_spectrum();spectrum=s.spectrum_dialog;pump(150);spectrum.grab().save(str(out/'spectrum-view.png'))
  check('spectrum displays computed transition rows and editable broadening',spectrum.table.rowCount()==1 and len(spectrum.x)>1000 and float(max(spectrum.y))>0)
  spectrum.axis.setCurrentText('nm');pump(100);check('wavelength plotting retains a finite positive spectrum',float(min(spectrum.x))>0 and all(math.isfinite(float(v)) for v in spectrum.y))
  spectrum.close()
  path=Path(run['directory'])/'electronic_result.json';digest=core.sha256(path);check('result import snapshots every associated CUBE',wb.desktop.open_paths([str(path)]) and len(s.external_result['source_proof']['field_artifacts'])==4 and core.sha256(path)==digest)
 else:
  p.pick(1);s.freeze(True);p.pick(1);p.pick(2,additive=True);s.show_geometry_tools();g=s.geometry_dialog;g.target.setValue(.85);QTest.mouseClick(g.add_button,Qt.LeftButton);wait(idle);g.hide()
  s.quantum_task.setCurrentIndex(s.quantum_task.findData('opt'));original=p.history.capture();position=p.history.position;original_xyz=xyz();bundle=s.make_quantum()
  check('CP2K constrained input uses a real executable molecular request',bundle['filename']=='cp2k_request.json' and bundle['metadata']['driver']=='energy_force_equalities' and 'RUN_TYPE ENERGY_FORCE' in bundle['force_input'])
  s.start_quantum();wait(idle,s.quantum_runtime_seconds()+30);data=s.external_result;record=copy.deepcopy(wb.controller.records[-1]);core.atomic_json(out/'constrained-cp2k-run.json',record)
  check('native CP2K equality optimization runs and adopts through the current document owner',record['status']=='process_succeeded' and data['engine']=='CP2K' and data['optimized'] and xyz()[0]==original_xyz[0] and abs(math.dist(*xyz())-.85)<1e-5 and p.chemical_graph['coordinate_provenance']['engine']=='CP2K' and p.history.position==position+1)
  core.atomic_json(out/'constrained-cp2k-adopted-body.json',p.history.capture());p.history.move(-1)
  check('native CP2K constrained optimization is one reversible edit',p.history.capture()==original)
  s.show_geometry_tools();g=s.geometry_dialog;g.table.selectRow(0);QTest.mouseClick(next(b for b in g.findChildren(QPushButton) if b.text()=='删除选中约束'),Qt.LeftButton);wait(idle);g.hide()
  check('the fixed coordinate is explicitly removed before scanning it',not p.chemical_graph['internal_constraints'])
 s.quantum_options.setdefault('fields',{})['kinds']=[]
 p.pick(1);p.pick(2,additive=True);s.show_scan_options();scan=s.scan_options_dialog;scan.start.setValue(.65);scan.stop.setValue(.85);scan.points.setValue(3);save_dialog(scan)
 check('scan dialog keeps stable selected identities and explicit endpoints',s.quantum_options['scan_atom_ids']==ids and s.quantum_task.currentData()=='scan')
 saved_steps=s.quantum_max_steps.value();saved=s.save_document(out/'scan-source.molcpmpass.json');s.quantum_options={};s.quantum_max_steps.setValue(17 if saved_steps!=17 else 18);force_field_steps=s.max_steps.value();p.history.mark_saved();check('molecule reopens with solvent/fields/scan options intact',s.open_document(saved));wait(idle)
 check('saved scan identities and execution budgets restore against the original molecular graph',s.quantum_options['scan_atom_ids']==ids and s.quantum_options['scan']['points']==3 and s.quantum_options['run_time_limit_minutes']==90 and s.quantum_max_steps.value()==saved_steps and s.max_steps.value()==force_field_steps)
 source=xyz();s.start_quantum();wait(idle,s.quantum_runtime_seconds()+30 if args.cp2k else 120);data=s.external_result
 check('native relaxed scan retains three converged points without automatic adoption',wb.controller.records[-1]['status']=='process_succeeded' and len(data['scan']['points'])==3 and xyz()==source)
 bad=copy.deepcopy(data);bad['scan']['points'][0]['atoms'][1]['x']+=.05;count=len(notices);before=p.history.capture();s.adopt_scan_point(bad,0);wait(idle)
 check('scan point adoption rechecks actual coordinates instead of trusting a convergence flag',len(notices)==count+1 and '实际坐标' in notices[-1] and p.history.capture()==before)
 s.show_scan_results();sd=s.scan_results_dialog;pump(100);sd.grab().save(str(out/'scan-view.png'));sd.table.selectRow(2);s.adopt_scan_point(data,2);wait(idle)
 check('explicit scan selection adopts its source-bound constrained geometry',abs(math.dist(xyz()[0],xyz()[1])-.85)<1e-5 and p.chemical_graph['coordinate_provenance']['scan_point']==3 and p.chemical_graph['atom_ids']==ids)
 p.history.move(-1);check('scan structure adoption is one reversible molecular edit',xyz()==source)
 scan_path=Path(wb.controller.records[-1]['directory'])/'electronic_result.json';digest=core.sha256(scan_path)
 check('explicit result reimport binds the actual immutable scan to the current document epoch',s.import_quantum_output(str(scan_path)) is not None and core.sha256(scan_path)==digest)
 rebound=s.external_result;s.adopt_scan_point(rebound,0);wait(idle);first=xyz();s.adopt_scan_point(rebound,1);wait(idle)
 check('successive point adoption follows only the accepted result lineage',abs(math.dist(*first)-.65)<1e-5 and abs(math.dist(*xyz())-.75)<1e-5)
 p.pick(1);p.pick(2,additive=True);s.show_geometry_tools();g=s.geometry_dialog;g.target.setValue(.78);QTest.mouseClick(g.apply_button,Qt.LeftButton);wait(idle)
 edited=p.history.capture();stamp=s.stamp();count=len(notices);s.adopt_scan_point(rebound,2);wait(idle)
 check('old scan point cannot overwrite a real edit with the same document token',rebound['_stamp'][0]==stamp[0] and len(notices)==count+1 and '扫描来源文档' in notices[-1] and p.history.capture()==edited and abs(math.dist(*xyz())-.78)<1e-8)
 core.atomic_json(out/'old-point-refused-after-edit.json',dict(result_stamp=rebound['_stamp'],edited_stamp=stamp,before=edited,after=p.history.capture(),notice=notices[-1]))
 g.hide()
 sd.close()
 if not args.cp2k:
  s.show_quantum_options();d=s.options_dialog;d.solvent.setCurrentIndex(d.solvent.findData('IEF-PCM'));d.epsilon.setValue(20.);save_dialog(d)
  s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));s.start_quantum();wait(idle,s.quantum_runtime_seconds()+30 if args.cp2k else 120)
  check('native PCM run retains explicit model and dielectric in source metadata',wb.controller.records[-1]['status']=='process_succeeded' and s.external_result['solvent']['epsilon']==20. and s.external_result['solvent']['model']=='IEF-PCM')
 # The same document owner carries frozen atoms and shared constraints into a real grid.
 p.history.mark_saved();water=core.chemical_request('from_smiles',smiles='O');p.accept_molecule(water,reset_history=True);pump();water_ids=list(p.chemical_graph['atom_ids']);water_xyz=xyz()
 s.engine.setCurrentIndex(s.engine.findData('cp2k' if args.cp2k else 'pyscf'));s.total_charge.setText('0');s.multiplicity.setText('1');s.quantum_method.setText('PBE' if args.cp2k else 'HF');s.basis.setText('DZVP-MOLOPT-SR-GTH' if args.cp2k else 'sto-3g');s.threads.setValue(2)
 s.show_quantum_options();options=s.options_dialog;options.solvent.setCurrentIndex(options.solvent.findData('none'));save_dialog(options)
 def pick(indices):
  for j,i in enumerate(indices):p.pick(i+1,additive=j>0)
  pump()
 def click(button):QTest.mouseClick(button,Qt.LeftButton);pump()
 pick([0]);s.freeze(True);pick([0,2]);s.show_geometry_tools();g=s.geometry_dialog;click(g.add_button)
 pick([0,1]);QTest.mouseClick(g.lock_definition,Qt.LeftButton,pos=QPoint(8,g.lock_definition.height()//2));pump();pick([0]);click(g.scan_button);d=s.scan_options_dialog
 check('locked geometry definition transfers its exact start and identities despite a different current selection',d.axes[0]['atom_ids']==water_ids[:2] and d.axes[0]['start']==math.dist(*water_xyz[:2]) and s.selected_ids()==water_ids[:1])
 check('scan settings name the actual supported execution engine',d.windowTitle().startswith(('CP2K' if args.cp2k else 'PySCF')+' · '))
 core.atomic_json(out/'locked-scan-definition.json',dict(axes=d.axes,source_coordinates=xyz(),selected_ids=s.selected_ids(),source_atom_ids=water_ids))
 before_options=copy.deepcopy(s.quantum_options);before_body=p.history.capture();d.start.setValue(.94);d.stop.setValue(1.);d.points.setValue(2);pick([1,0,2]);click(d.add_axis_button);d.start.setValue(100.);d.stop.setValue(110.);d.points.setValue(2)
 click(d.buttons.button(QDialogButtonBox.Cancel));check('cancelling multiple-axis drafts leaves both molecular body and options unchanged',p.history.capture()==before_body and s.quantum_options==before_options)
 click(g.scan_button);d=s.scan_options_dialog;original_engine=s.engine.currentData();original_method=s.quantum_method.text();original_basis=s.basis.text();count=len(notices)
 s.engine.setCurrentIndex(s.engine.findData('pyscf' if original_engine=='cp2k' else 'cp2k'));save_dialog(d)
 check('changing engines refuses an old scan draft without altering its coordinate definitions',len(notices)==count+1 and '配置扫描期间' in notices[-1] and s.quantum_options==before_options)
 d.reject();s.engine.setCurrentIndex(s.engine.findData(original_engine));s.quantum_method.setText(original_method);s.basis.setText(original_basis)
 def configure_two():
  click(g.scan_button);dialog=s.scan_options_dialog;dialog.start.setValue(.94);dialog.stop.setValue(1.);dialog.points.setValue(2)
  pick([1,0,2]);click(dialog.add_axis_button);dialog.start.setValue(100.);dialog.stop.setValue(110.);dialog.points.setValue(2);return dialog
 d=configure_two();g.target.setValue(math.dist(*xyz()[:2])+.02);click(g.apply_button);wait(idle);changed=p.history.capture();count=len(notices);save_dialog(d)
 check('actual molecular edit refuses an old multi-axis settings draft atomically',len(notices)==count+1 and '配置扫描期间分子已变化' in notices[-1] and s.quantum_options==before_options and p.history.capture()==changed)
 d.reject();p.history.move(-1);d=configure_two();w.presentation.set_language('en',persist=False);pump(120);d.grab().save(str(out/'multiaxis-settings-en.png'));w.presentation.set_language('zh_CN',persist=False);save_dialog(d)
 check('two-axis settings preserve separate stable identity groups and shared frozen constraints',len(s.quantum_options['scan']['axes'])==2 and s.quantum_options['scan_atom_ids']==[water_ids[:2],[water_ids[1],water_ids[0],water_ids[2]]] and len(p.chemical_graph['internal_constraints'])==1)
 g.hide();saved=s.save_document(out/'two-axis-source.molcpmpass.json');source_hash=core.sha256(saved);p.history.mark_saved();s.new_molecule();check('multi-axis source archive can be reopened',s.open_document(saved));wait(idle)
 check('source archive restores scan axes frozen identities and shared constraints',s.quantum_options['scan_atom_ids']==[water_ids[:2],[water_ids[1],water_ids[0],water_ids[2]]] and p.chemical_graph['frozen_atom_ids']==water_ids[:1] and len(p.chemical_graph['internal_constraints'])==1)
 source=xyz();core.atomic_json(out/'two-axis-source-before-run.json',dict(body=p.history.capture(),quantum=s.quantum_draft()));s.start_quantum();wait(idle,s.quantum_runtime_seconds()+30 if args.cp2k else 120);grid=s.external_result;record=copy.deepcopy(wb.controller.records[-1]);core.atomic_json(out/'two-axis-run.json',record)
 check('actual native two-axis run computes every point with exact frozen source and no automatic adoption',record['status']=='process_succeeded' and len(grid['scan']['points'])==4 and grid['scan']['complete'] and xyz()==source and all([point['atoms'][0][k] for k in ('x','y','z')]==source[0] for point in grid['scan']['points']))
 check('scan energy and wavefunction headline identifies the actual final grid point','扫描末点能量' in s.result_status.text() and ('能量与梯度来自扫描末点' if args.cp2k else '轨道与偶极矩均来自扫描末点') in s.quantum_summary.toPlainText())
 s.show_scan_results();view=s.scan_results_dialog;pump(120);body=p.history.capture();view.axis_x.setCurrentIndex(1);pump(60);view.grab().save(str(out/'two-axis-grid.png'))
 check('grid axes change the actual four-cell plot without changing molecular state',view.mesh is not None and view.mesh.get_array().size==4 and p.history.capture()==body)
 csv_path=out/'two-axis-scan.csv'
 with patch.object(QFileDialog,'getSaveFileName',return_value=(str(csv_path),'CSV')):click(view.export_button)
 receipt=json.loads(Path(str(csv_path)+'.source.json').read_text())
 check('CSV export retains axis units real energies and immutable source checksum',csv_path.is_file() and 'axis_1_angstrom,axis_2_degree' in csv_path.read_text() and receipt['source_sha256']==grid['source_sha256'] and receipt['csv_sha256']==core.sha256(csv_path) and receipt['atom_ids']==water_ids)
 view.table.selectRow(2);click(view.adopt_button);wait(idle);target=grid['scan']['points'][2]
 check('selected grid structure adopts exact worker coordinates and original identities',xyz()==[[a[k] for k in ('x','y','z')] for a in target['atoms']] and p.chemical_graph['atom_ids']==water_ids and p.chemical_graph['coordinate_provenance']['target']==target['target'] and core.sha256(saved)==source_hash)
 core.atomic_json(out/'two-axis-adopted-body.json',p.history.capture())
 p.history.move(-1);check('grid adoption remains one reversible edit with shared constraints intact',xyz()==source and len(p.chemical_graph['internal_constraints'])==1);view.close()
 s.show_geometry_tools();g=s.geometry_dialog;g.table.selectRow(0);click(next(b for b in g.findChildren(QPushButton) if b.text()=='删除选中约束'))
 pick([0,2]);click(g.scan_button);d=s.scan_options_dialog;d.start.setValue(.94);d.stop.setValue(1.);d.points.setValue(2);save_dialog(d);g.hide()
 check('explicitly removing the fixed coordinate allows it as the third independent scan axis',len(s.quantum_options['scan']['axes'])==3 and not p.chemical_graph['internal_constraints'])
 source=xyz();core.atomic_json(out/'three-axis-source-before-run.json',dict(body=p.history.capture(),quantum=s.quantum_draft()));s.start_quantum();wait(idle,s.quantum_runtime_seconds()+30 if args.cp2k else 120);cube=s.external_result;record=copy.deepcopy(wb.controller.records[-1]);core.atomic_json(out/'three-axis-run.json',record)
 check('actual native three-axis run converges all eight points under original frozen and equality gates',record['status']=='process_succeeded' and len(cube['scan']['points'])==8 and cube['scan']['complete'] and xyz()==source and all(all(row['satisfied'] for row in point['constraint_observations']) for point in cube['scan']['points']))
 s.show_scan_results();view=s.scan_results_dialog;body=p.history.capture();view.slice_index.setValue(2);pump(120);view.grab().save(str(out/'three-axis-slice.png'))
 expected=[point['relative_energy_kj_mol'] for point in cube['scan']['points'] if point['grid_indices'][view.remaining_axis]==1]
 check('three-dimensional slice shows exactly its computed four energies without changing the body',view.mesh.get_array().size==4 and sorted(float(value) for value in view.mesh.get_array().compressed())==sorted(expected) and p.history.capture()==body)
 check('grid plot limits stay within the actual scanned coordinate range',view.axes.get_xlim()==(.94,1.) and view.axes.get_ylim()==(100.,110.))
 maximum=max(point['relative_energy_kj_mol'] for point in cube['scan']['points']);view.slice_index.setValue(1);pump(80)
 check('all slices use the same physical energy colour scale and one colourbar',view.mesh.get_clim()==(0.,maximum) and len(view.figure.axes)==2 and p.history.capture()==body)
 view.close()
 if args.cp2k:
  source_body=p.history.capture();previous_result=s.external_result;previous_source=Path(previous_result['source']);previous_sha=core.sha256(previous_source)
  s.start_quantum();wait(lambda:wb.controller.busy() and bool(wb.controller.record),30);cancelled=Path(wb.controller.record['directory'])
  wait(lambda:(cancelled/'point_001/input.inp').exists() and (cancelled/'point_001/cp2k.out').exists(),60)
  child_pid=int(wb.controller.process.processId());s.stop_job();wait(idle,30)
  check('actual CP2K scan cancellation preserves the attempted point and previous document/result',wb.controller.records[-1]['status']=='cancelled' and (cancelled/'scan.json').exists() and (cancelled/'point_001/request.json').exists() and not (cancelled/'electronic_result.json').exists() and p.history.capture()==source_body and s.external_result is previous_result and core.sha256(previous_source)==previous_sha)
  check('the cancelled embedded CP2K worker process has terminated',not Path('/proc',str(child_pid)).exists())
  core.atomic_json(out/'cancelled-cp2k-run.json',dict(record=wb.controller.records[-1],pid=child_pid,source_before=source_body,source_after=p.history.capture(),prior_result_sha256=previous_sha))
  s.show_quantum_options();resource=s.options_dialog;resource.tabs.setCurrentIndex(resource.tabs.count()-1);resource.time_limit.setValue(1);save_dialog(resource)
  s.show_scan_options();draft=s.scan_options_dialog
  for axis in range(3):draft.table.selectRow(axis);pump();draft.points.setValue(3)
  save_dialog(draft);source_body=p.history.capture();s.start_quantum();wait(lambda:wb.controller.busy() and bool(wb.controller.record),30);limited=Path(wb.controller.record['directory']);wait(idle,100)
  limited_record=wb.controller.records[-1]
  check('explicit CP2K time limit stops the real job and retains partial input without adopting it',limited_record['status']=='timed_out' and limited_record['timeout_seconds']==60 and limited_record.get('timeout') and (limited/'scan.json').exists() and (limited/'point_001/request.json').exists() and not (limited/'electronic_result.json').exists() and p.history.capture()==source_body and s.external_result is previous_result and core.sha256(previous_source)==previous_sha)
  core.atomic_json(out/'timed-out-cp2k-run.json',dict(record=limited_record,source_before=source_body,source_after=p.history.capture(),prior_result_sha256=previous_sha))
  s.show_quantum_options();resource=s.options_dialog;resource.time_limit.setValue(90);save_dialog(resource)
  p.history.mark_saved();p.accept_molecule(core.chemical_request('from_smiles',smiles='[H][H]'),reset_history=True);wait(idle)
  s.engine.setCurrentIndex(s.engine.findData('cp2k'));s.total_charge.setText('0');s.multiplicity.setText('1');s.quantum_task.setCurrentIndex(s.quantum_task.findData('opt'))
  p.pick(1);s.freeze(True);p.pick(1);p.pick(2,additive=True);s.show_geometry_tools();g=s.geometry_dialog
  if g.lock_definition.isChecked():QTest.mouseClick(g.lock_definition,Qt.LeftButton,pos=QPoint(8,g.lock_definition.height()//2));pump()
  g.target.setValue(.85);QTest.mouseClick(g.add_button,Qt.LeftButton);wait(idle);g.hide();s.start_quantum();wait(idle,s.quantum_runtime_seconds()+30)
  retry=s.external_result;record=wb.controller.records[-1];identity=retry['engine_identity'];contract=record['engine_contract']
  check('a fresh CP2K equality job reclaims resources after cancellation and preserves the prior result file',record['status']=='process_succeeded' and retry['optimized'] and abs(math.dist(*xyz())-.85)<1e-5 and core.sha256(previous_source)==previous_sha)
  check('native CP2K results match the submitted binary library and basis/potential fingerprints',all(identity[key]==contract[key] for key in ('program_path','program_sha256','library_path','library_sha256')) and retry['validated_references']==contract['validated_references'])
  core.atomic_json(out/'retry-after-cancel-cp2k-run.json',dict(record=record,adopted_body=p.history.capture(),prior_result_sha256=previous_sha))
 result['passed']=True
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
 for name in ['field_dialog','spectrum_dialog','scan_results_dialog','options_dialog','scan_options_dialog']:
  d=getattr(s,name,None)
  if d:d.close()
 if wb.controller.busy():s.stop_job();wait(idle)
 core.atomic_json(out/'result.json',result);p.history.mark_saved();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete);w.close();app.processEvents()
print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors']),ensure_ascii=False));raise SystemExit(not result['passed'])
