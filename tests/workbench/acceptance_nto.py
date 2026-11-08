"""Native TDA/NTO options, real paired surfaces, unchanged source molecule and portable readback."""
import argparse,copy,json,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QEventLoop,QTimer,QPoint,QPointF,QMimeData,QUrl,Qt
from PySide6.QtGui import QDragEnterEvent,QDropEvent
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.molecular_quantum_options import QuantumOptionsDialog
from czy_workbench.molecular_spectra import SpectrumDialog
from czy_workbench.molecular_quantum import read_quantum_output
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();wb=w.workbench;s=wb.molecular_workspace;page=wb.structure;notices=[];wb.notice=notices.append;wb.plot=lambda *args,**kwargs:None;result=dict(checks=[],errors=[])
def pump():loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
def wait(test,seconds=180):
 end=time.monotonic()+seconds
 while time.monotonic()<end:
  pump()
  if test():return
 raise TimeoutError(str(notices))
def idle():return not wb.pending and not wb.controller.busy() and not s.job
def check(name,value):
 if not value:raise AssertionError(name+': '+str(notices))
 result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def js(view,code):
 values=[];view.web.page().runJavaScript(code,values.append);wait(lambda:bool(values),30);return values[0]
try:
 wait(lambda:len(wb.settings.results)==9 and idle());project=out/'project';project.mkdir();w.project_path_input.setText(str(project));page.smiles.setText('O');page.build_molecule();wait(idle);s.total_charge.setText('0');s.multiplicity.setText('1');s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('HF');s.basis.setText('6-31g');s.quantum_task.setCurrentIndex(s.quantum_task.findData('excited'));d=QuantumOptionsDialog(s);d.tabs.setCurrentIndex(1);d.show();d.nto.setChecked(True);d.nto_state.setValue(3);d.nto_pairs.setValue(2);d.states.setValue(3);d.method.setCurrentText('TD');before=copy.deepcopy(s.quantum_options);d.save();check('NTO cannot silently discard the full TD de-excitation amplitudes',s.quantum_options==before and bool(notices));d.method.setCurrentText('TDA');d.stability.setCurrentIndex(d.stability.findData('internal_external'));d.margin.setValue(8.);d.resize(760,650);d.grab().save(str(out/'options.png'));check('expanded scientific settings are scrollable on the native options page',d.tabs.widget(1).widgetResizable());d.save();check('NTO state, pair count and response solver are explicit document-owned settings',s.quantum_options['excited']['nto_state']==3 and s.quantum_options['excited']['nto_pairs']==2 and s.quantum_options['excited']['solver']=='auto')
 bundle=s.make_quantum();s.start_quantum(bundle);edited_x=page.model.atoms[1].x+.02;page.model.setData(page.model.index(1,7),edited_x);s.apply_coordinate_edits();wait(lambda:idle() and s.coordinate_draft is None);changed=s.stamp();r=s.external_result;source=Path(r['source']);original=core.sha256(source);check('native TDA generates the selected state with direct residuals and two actual NTO pairs',r['excited_states']['nto']['state']==3 and r['excited_states']['solver']['iterative']is False and len([f for f in r['fields'] if f['kind']=='nto'])==4);check('late NTO results do not overwrite an edited molecule',s.stamp()==changed and page.model.atoms[1].x==edited_x)
 spectrum=SpectrumDialog(s,r);spectrum.show();check('a source-bound vertical spectrum exposes the actual NTO result',spectrum.nto_button.isEnabled());spectrum.nto_button.click();n=spectrum.nto_dialog;n.table.selectRow(0);n.show_pair();view=n.field_view;wait(lambda:js(view,'window.fieldLoaded')is True);check('native three-dimensional NTO hole shows both signed surfaces from the actual cube',js(view,'window.fieldComponent.reprList.length')==2 and view.field.currentData()['nto_role']=='hole');generation=js(view,'window.fieldGeneration');index=next(i for i in range(view.field.count()) if view.field.itemData(i).get('nto_pair')==1 and view.field.itemData(i).get('nto_role')=='particle');view.field.setCurrentIndex(index);wait(lambda:js(view,'window.fieldGeneration')>generation and js(view,'window.fieldLoaded')is True);check('particle display switches to the paired orbital at the same state and weight',view.field.currentData()['nto_state']==3 and view.field.currentData()['nto_weight']==r['excited_states']['nto']['weights'][0] and s.stamp()==changed);view.grab().save(str(out/'particle.png'));n.grab().save(str(out/'nto.png'))
 s.external_result=None;check('an older NTO dialog retains its own immutable state after the current result changes',n.result is r and n.nto['state']==3);n.export(out/'portable');n.close();check('a pending source export cannot be closed midway',n.exporting and n.isVisible());wait(lambda:not wb.pending and not n.exporting);target=n.exported;check('native NTO export keeps exact electronic bytes, all cubes and numeric weights',target and core.sha256(target/'electronic-source.json')==original and len(list(target.glob('*.cube')))==4 and (target/'nto-weights.csv').is_file());reopened=read_quantum_output(target/'electronic-source.json');check('exported NTO result revalidates at the native electronic ingestion boundary',reopened['excited_states']['nto']['state']==3 and reopened['fields']==r['fields']);view.close();n.close();spectrum.close()
 mime=QMimeData();mime.setUrls([QUrl.fromLocalFile(str(target/'electronic-source.json'))]);enter=QDragEnterEvent(QPoint(10,10),Qt.CopyAction,mime,Qt.LeftButton,Qt.NoModifier);QApplication.sendEvent(w,enter);drop=QDropEvent(QPointF(10,10),Qt.CopyAction,mime,Qt.LeftButton,Qt.NoModifier);QApplication.sendEvent(w,drop);wait(idle);check('actual file drag reopens the portable NTO result without adopting geometry',enter.isAccepted() and drop.isAccepted() and s.external_result['excited_states']['nto']['state']==3 and s.stamp()==changed)
 from czy_workbench.molecular_nto import NTODialog
 n=NTODialog(s,s.external_result);n.show();snapshot=Path(n.result['source_proof']['snapshot_path']);snapshot.write_bytes(snapshot.read_bytes()+b'\n');n.export(out/'refused');wait(lambda:not wb.pending and not n.exporting);check('changed sealed electronic source refuses export before target creation and permits retry',n.exported is None and not (out/'refused').exists() and n.export_button.isEnabled());n.close();check('all original native scientific results remain byte-identical',core.sha256(source)==original)
 # Cancel during the actual large response construction, then run another job
 # through the same controller to verify both result and resource ownership.
 page.history.mark_saved()
 page.accept_molecule(core.chemical_request('from_smiles', smiles='C=O'), reset_history=True)
 s.total_charge.setText('0')
 s.multiplicity.setText('1')
 s.quantum_method.setText('PBE0')
 s.basis.setText('aug-cc-pVTZ')
 s.quantum_options['excited'] = dict(method='TD', spin='singlet', states=3,
                                    solver='dense', nto=False)
 s.quantum_options['dft_grid_level'] = 5
 previous_result = s.external_result
 previous_stamp = s.stamp()
 s.start_quantum()
 if not s.job:
  raise AssertionError('Response cancellation job was not admitted: ' + str(notices))
 wait(lambda: wb.controller.busy() and wb.controller.process.processId() > 0)
 cancelled_directory = Path(wb.controller.record['directory'])
 def constructing_response():
  log = cancelled_directory / 'execution.log'
  return (wb.controller.busy() and log.is_file()
          and '"progress": "response_matrix"' in log.read_text())
 wait(constructing_response)
 s.stop_job()
 wait(idle)
 check('actual response-matrix construction can be cancelled without a partial scientific result',
       wb.controller.records[-1]['status'] == 'cancelled'
       and not (cancelled_directory / 'electronic_result.json').exists()
       and (cancelled_directory / 'wavefunction.chk').is_file())
 check('response cancellation preserves the molecule and previous result',
       s.stamp() == previous_stamp and s.external_result is previous_result)
 page.history.mark_saved()
 page.accept_molecule(core.chemical_request('from_smiles', smiles='O'), reset_history=True)
 s.total_charge.setText('0')
 s.multiplicity.setText('1')
 s.basis.setText('6-31g')
 s.quantum_options['excited']['method'] = 'TDA'
 s.start_quantum()
 wait(idle)
 resumed = s.external_result
 check('after response cancellation a new native DFT job acquires the resource and uses bounded batches',
       wb.controller.records[-1]['status'] == 'process_succeeded'
       and resumed['excited_states']['solver']['matrix_construction']['grid_batches'] > 0
       and resumed['excited_states']['solver']['matrix_construction']['working_array_target_mb'] == 128)
 check('the earlier native result remains unchanged after cancel and retry', core.sha256(source) == original)
except BaseException:result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
 if wb.controller.busy():wb.controller.stop();wait(idle)
 wait(lambda:not wb.pending);result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);page.history.mark_saved();w.close();app.processEvents()
print(json.dumps(result));raise SystemExit(not result['passed'])
