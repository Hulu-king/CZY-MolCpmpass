"""Native TS job, saved numerical settings, read-only iteration view and deliberate adoption."""
import argparse,copy,json,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication,QTableWidget,QTableWidgetItem
from PySide6.QtCore import QEventLoop,QTimer
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.molecular_quantum_options import QuantumOptionsDialog
from czy_workbench.molecular_quantum import read_quantum_output
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();wb=w.workbench;s=wb.molecular_workspace;page=wb.structure;notices=[];wb.notice=notices.append;result=dict(checks=[],errors=[])
def pump():loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
def wait(test,seconds=400):
    end=time.monotonic()+seconds
    while time.monotonic()<end:
        pump()
        if test():return
    raise TimeoutError(str(notices))
def idle():return not wb.pending and not wb.controller.busy() and not s.job
def check(name,value):
    if not value:raise AssertionError(name+': '+str(notices))
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def js(web,code):values=[];web.page().runJavaScript(code,values.append);wait(lambda:bool(values),20);return values[0]
try:
    wait(lambda:len(wb.settings.results)==9 and idle());project=out/'project';project.mkdir();w.project_path_input.setText(str(project));reference=ROOT/'exports/research_continuation_20261104/saddle-numerical-reviewed/asymmetric-1/request.json';digest=core.sha256(reference);atoms=json.loads(reference.read_text())['atoms'];source=out/'near-saddle.xyz';source.write_text(str(len(atoms))+'\nOriginal independent asymmetric NH3 guess; source request SHA256 '+digest+'\n'+'\n'.join(atom['element']+' '+' '.join(str(atom[k]) for k in ['x','y','z']) for atom in atoms)+'\n');original=core.sha256(source);page.load(str(source));wait(idle)
    def explicit_bonds():
        editor=app.activeModalWidget();table=next(table for table in editor.findChildren(QTableWidget) if table.columnCount()==3);check('coordinate-only import opens an empty connection table without inferred bond orders',table.rowCount()==0);table.setRowCount(3)
        for i in range(3):
            for j,value in enumerate([1,i+2,1]):table.setItem(i,j,QTableWidgetItem(str(value)))
        editor.accept()
    QTimer.singleShot(100,explicit_bonds);page.edit_graph();wait(idle);check('manual connection editing converts XYZ coordinates into a scientific molecular document',page.molblock is not None and len(page.chemical_graph['bonds'])==3 and max(abs(getattr(atom,key)-old[key]) for atom,old in zip(page.model.atoms,atoms) for key in ['x','y','z'])<1e-10)
    s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_method.setText('B3LYP');s.basis.setText('aug-cc-pvdz');s.total_charge.setText('0');s.multiplicity.setText('1');s.quantum_task.setCurrentIndex(s.quantum_task.findData('ts'));dialog=QuantumOptionsDialog(s);dialog.show();dialog.stability.setCurrentIndex(dialog.stability.findData('internal_external'));dialog.dft_grid.setCurrentIndex(dialog.dft_grid.findData(5));dialog.ts_steps.setValue(40);dialog.ts_trust.setValue(.08);dialog.ts_max_trust.setValue(.2);dialog.save();document=s.save_document(out/'guess.molcpmpass.json');check('native document can be saved after explicit coordinate-file connection review',document is not None);saved=json.loads(Path(document).read_text());check('native document persists explicit TS controls, stability spaces and DFT grid',saved['quantum']['options']['ts']['trust_bohr']==.08 and saved['quantum']['options']['dft_grid_level']==5 and saved['quantum']['options']['stability']['mode']=='internal_external')
    draft=s.quantum_draft();check('saved TS document reopens through common file routing',wb.desktop.open_paths([str(document)]));wait(idle);check('reopening restores all explicit TS and grid settings',s.quantum_draft()==draft)
    stamp=s.stamp();position=page.history.position;bundle=s.make_quantum();s.start_quantum(bundle);wait(idle);r=s.external_result;directory=Path(wb.controller.records[-1]['directory']);check('native task controller completes real TS refinement and final analytic Hessian',r is not None and wb.controller.records[-1]['status']=='process_succeeded' and r['saddle_optimization']['final_hessian_first_order_verified'] and r['engine_identity']['dft_grid_level']==5 and all((directory/name).is_file() for name in ['hessian.npy','stability.json','saddle_optimization.json']))
    check('TS result leaves the editable molecule and undo unchanged until deliberate adoption',s.stamp()==stamp and page.history.position==position and '一阶鞍点' in s.quantum_summary.toPlainText());parsed=read_quantum_output(directory/'electronic_result.json');check('validated TS source can be reopened as an explicitly adoptable saddle rather than a minimum',parsed['adoption_eligible'] and not parsed['optimized'])
    s.show_path_view();viewer=s.path_view_dialog;wait(lambda:js(viewer.web,'window.pathLoaded===true||!!window.pathError'));check('native read-only viewer displays exact saddle iterations',not js(viewer.web,'window.pathError||null') and len(viewer.groups[0][1])==len(r['saddle_optimization']['trajectory']));viewer.slider.setValue(viewer.slider.maximum());pump();actual=json.loads(js(viewer.web,'JSON.stringify([window.pathComponent.structure.atomStore.x[0],window.pathComponent.structure.atomStore.y[0],window.pathComponent.structure.atomStore.z[0]])'));check('iteration playback converts bohr to angstrom without changing current scientific document',max(abs(a-r['atoms'][0][k]) for a,k in zip(actual,['x','y','z']))<2e-5 and s.stamp()==stamp and page.history.position==position);viewer.grab().save(str(out/'saddle-playback.png'));viewer.close()
    raw=(directory/'electronic_result.json').read_bytes();(directory/'electronic_result.json').write_bytes(raw+b'\n');s.adopt_external();wait(idle);check('a changed TS source is refused before coordinate adoption',s.stamp()==stamp and any('变化' in str(n) for n in notices));(directory/'electronic_result.json').write_bytes(raw);s.adopt_external();wait(idle);check('deliberate saddle adoption preserves atom identities and changes one undo step',s.stamp()!=stamp and page.history.position==position+1 and page.chemical_graph['atom_ids']==r['atom_ids']);page.history.move(-1);wait(idle);check('adopted saddle coordinates are undoable to the exact source molecule',s.stamp()[1]==stamp[1] and page.history.position==position);check('original public reference request and original local input are byte-identical',core.sha256(reference)==digest and core.sha256(source)==original)
except BaseException:result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
    if wb.controller.busy():wb.controller.stop();wait(idle)
    wait(lambda:not wb.pending);result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);page.history.mark_saved();w.close();app.processEvents()
print(json.dumps(result,ensure_ascii=False));raise SystemExit(not result['passed'])
