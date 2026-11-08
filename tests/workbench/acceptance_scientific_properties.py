"""Real native RRHO/CP controls, jobs, source exports, file drop and stale-data checks."""
import argparse,copy,json,math,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);a=parser.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import QEventLoop,QTimer,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QTableWidgetItem
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.desktop import file_kind
from czy_workbench.molecular_interactions import read_result
from czy_workbench.thermochemistry import R
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();wb=w.workbench;s=wb.molecular_workspace;p=wb.structure;notices=[];wb.notice=notices.append;wb.plot=lambda *args,**kwargs:None;result=dict(checks=[],errors=[])
def pump(ms=40):loop=QEventLoop();QTimer.singleShot(ms,loop.quit);loop.exec()
def wait(predicate,seconds=180):
    end=time.monotonic()+seconds
    while time.monotonic()<end:
        pump()
        if predicate():return
    raise TimeoutError(str(notices))
def idle():return not wb.pending and not wb.controller.busy() and not s.job
def check(name,value):
    if not value:raise AssertionError(name+': '+repr(notices))
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
try:
    wait(lambda:len(wb.settings.results)==9 and idle());project=out/'project';project.mkdir();w.project_path_input.setText(str(project));wb.navigate('structure')
    reference=ROOT/'exports/research_extensions_20261104/public-references-second/s22-Water_dimer.sdf';p.load(str(reference));wait(idle);s.total_charge.setText('0');s.multiplicity.setText('1');stamp=s.stamp();signature=p.history.signature(p.history.capture());position=p.history.position
    d=s.show_interactions();check('native fragment dialog derives two connected fragments but leaves their electronic states explicit',d.table.rowCount()==2 and d.table.item(0,2) is None and d.table.item(1,3) is None)
    d.start();check('fragment jobs cannot start with unconfirmed/unspecified electronic states',d.job is None and not wb.controller.busy() and bool(notices))
    for row in range(2):d.table.setItem(row,2,QTableWidgetItem('0'));d.table.setItem(row,3,QTableWidgetItem('1'))
    d.method.setCurrentText('HF');d.basis.setText('sto-3g');d.confirmed.setChecked(True);request=d.request();check('native fragment request retains all source IDs, isotope labels and explicit parent state',len(request['atoms'])==6 and sum(len(f['atom_ids']) for f in request['fragments'])==6 and request['source_molecule']['molblock']==p.molblock)
    d.start();job=copy.deepcopy(d.job);d.start();check('repeated run while busy retains the active job owner',d.job==job and wb.controller.busy());wait(lambda:idle() and d.job is None)
    check('real controller executes full and both own/ghost fragment energies',d.result is not None and len(d.result['points'])==5 and wb.controller.records[-1]['status']=='process_succeeded')
    check('counterpoise computation does not change coordinates, state or undo history',s.stamp()==stamp and p.history.signature(p.history.capture())==signature and p.history.position==position)
    exported=d.export(out/'interaction-export');check('portable CP export retains every original point, log and SCF reference checkpoint',exported and len(list(exported.glob('*/point.json')))==5 and len(list(exported.glob('*/wavefunction.chk')))==5 and read_result(exported/'interaction_result.json')['missing_point_files']==[])
    d.close();check('file-drop routing recognizes source-bound interaction results',file_kind(exported/'interaction_result.json')=='interaction_result' and wb.desktop.open_paths([str(exported/'interaction_result.json')]))
    d=s.interaction_dialog;check('CP readback preserves source document identity',s.stamp()==stamp and abs(d.result['counterpoise_interaction_kj_per_mol']-read_result(exported/'interaction_result.json')['counterpoise_interaction_kj_per_mol'])<1e-9)
    check('reopened result shows immutable source method and states without unrelated editable defaults',d.input_panel.isHidden() and not d.run_button.isEnabled() and 'HF / sto-3g' in d.summary.toPlainText() and 'q=0 · M=1' in d.summary.toPlainText())
    d.grab().save(str(out/'interaction.png'));d.show_settings();check('returning to current molecule settings retains the source result and current document',not d.input_panel.isHidden() and d.run_button.isEnabled() and s.stamp()==stamp and d.result['request']['settings']['method']=='HF');d.close()
    point=exported/'fragment-01-ghost/point.json';original=point.read_bytes();point.write_bytes(original+b'\n');count=len(notices);s.show_interactions().open_result(exported/'interaction_result.json');check('changed associated scientific point is rejected on reimport',len(notices)==count+1 and '来源' in notices[-1]);point.write_bytes(original);s.interaction_dialog.close()
    source=ROOT/'exports/research_acceptance_20261104/thermo-numerical-reviewed/water/result.json';s.import_quantum_output(source);wait(idle);s.show_thermochemistry();t=s.thermo_dialog;t.symmetry.setValue(2);t.compute();check('RRHO does not silently accept an unreviewed symmetry number',t.result is None)
    t.confirmed.setChecked(True);t.compute();check('native RRHO computes source-water entropy in SI units',t.result is not None and abs(t.result['entropy_j_per_mol_kelvin']-188.84)<2 and t.result['pressure_pascal']==100000)
    before=t.result['gibbs_correction_kj_per_mol'];t.pressure.setValue(10);check('editing thermodynamic conditions invalidates the previous calculation',t.result is None);t.compute();check('native pressure changes the actual Gibbs correction by RT ln 10',t.result is not None and abs((t.result['gibbs_correction_kj_per_mol']-before)*1000-R*298.15*math.log(10))<1e-7)
    target=t.export(out/'thermo-export');check('RRHO export retains exact electronic source and explicit T/p/symmetry',target and core.sha256(target/'electronic-source.json')==t.source['source_proof']['sha256'] and json.loads((target/'thermochemistry.json').read_text())['pressure_pascal']==1000000 and (target/'quantities.csv').is_file())
    check('RRHO and foreign source preview preserve the current molecule and undo owner',s.stamp()==stamp and p.history.signature(p.history.capture())==signature and p.history.position==position);t.grab().save(str(out/'thermochemistry.png'))
    snapshot=Path(t.source['source_proof']['snapshot_path']);raw=snapshot.read_bytes();snapshot.write_bytes(raw+b'\n');count=len(notices);t.compute();check('changed immutable frequency source cannot produce or export new thermal results',t.result is None and len(notices)==count+1);snapshot.write_bytes(raw);t.close();result['passed']=True;result['notices']=notices
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
    if wb.controller.busy():wb.controller.stop();wait(idle)
    wait(lambda:not wb.pending);core.atomic_json(out/'result.json',result);p.history.mark_saved();wb.materials.mark_saved();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete);w.close();app.processEvents()
print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors'])));raise SystemExit(not result['passed'])
