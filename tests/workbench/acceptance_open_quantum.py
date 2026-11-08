"""Actual native UI -> open quantum job -> source-bound results and view-only modes."""
import argparse,json,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtCore import QEventLoop,QTimer,Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.molecular_quantum import read_quantum_output
from czy_workbench.desktop import file_kind
core.SETTINGS=out/'settings.json'
app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();w.activateWindow()
wb=w.workbench;p=wb.structure;s=wb.molecular_workspace;notices=[];details=[];wb.notice=notices.append;wb.show_text=lambda title,text:details.append((title,text));wb.plot=lambda *a,**k:None
result={'checks':[],'errors':[],'gaussian_invoked':False,'research_originals_modified':False}
def pump(ms=30):
    loop=QEventLoop();QTimer.singleShot(ms,loop.quit);loop.exec()
def wait(predicate,seconds=90):
    deadline=time.monotonic()+seconds
    while time.monotonic()<deadline:
        pump()
        if predicate():return
    raise TimeoutError(repr(notices))
def idle():return not wb.pending and not wb.controller.busy() and s.job is None
def js(code):
    values=[];p.web.page().runJavaScript(code,values.append);wait(lambda:bool(values),20);return values[0]
def check(name,value):
    if not value:raise AssertionError(name+': '+repr(notices))
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
def xyz():return [[a.x,a.y,a.z] for a in p.model.atoms]
try:
    wait(lambda:len(wb.settings.results)==9 and not wb.pending)
    check('default molecular engine is open PySCF',s.engine.currentData()=='pyscf')
    check('environment probe reports actual PySCF and SciPy versions',any(r['key']=='chemical_python' and r['capabilities'].get('pyscf')=='2.14.0' and r['capabilities'].get('scipy')=='1.16.3' for r in wb.settings.results))
    project=out/'teaching_project';project.mkdir();w.project_path_input.setText(str(project));wb.navigate('structure')
    molecule=core.chemical_request('from_smiles',smiles='[H][H]');p.accept_molecule(molecule,reset_history=True)
    s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1');s.quantum_task.setCurrentIndex(s.quantum_task.findData('optfreq'));s.max_steps.setValue(100)
    original_ids=list(p.chemical_graph['atom_ids']);s.start_quantum();wait(idle)
    data=s.external_result;record=wb.controller.records[-1];directory=Path(record['directory'])
    check('native button executes real open HF optimization and analytic frequencies',record['status']=='process_succeeded' and data['scf_converged'] and data['optimized'] and len(data['normal_modes'])==1)
    check('optimized source-order coordinates return to the same document identities',p.chemical_graph['atom_ids']==original_ids and data['atom_ids']==original_ids and p.chemical_graph.get('coordinate_provenance',{}).get('engine')=='PySCF')
    check('real checkpoint, Molden, raw log and Hessian are retained',all((directory/f).stat().st_size>0 for f in ['wavefunction.chk','wavefunction.molden','pyscf.log','hessian.npy','electronic_result.json','methods.json']))
    s.show_quantum_details();check('scientific result detail shows actual charges, orbitals and signed frequency units',details and 'Mulliken' in details[-1][1] and 'hartree' in details[-1][1] and 'cm⁻¹' in details[-1][1])
    wait(lambda:js('window.loaded===true') and js('window.renderedAtoms')==2)
    before=xyz();signature=p.history.signature(p.history.capture());position=p.history.position
    s.show_vibrations();v=s.vibration_dialog;QTest.mouseClick(v.play,Qt.LeftButton);pump(180)
    displacement='(()=>{const a=window.modelComponent.structure.atomStore,b='+json.dumps(before[1])+';return Math.hypot(a.x[1]-b[0],a.y[1]-b[1],a.z[1]-b[2]);})()'
    check('normal mode visibly changes only the rendered atomic positions',js('Boolean(window.normalModePreview)') and js(displacement)>1e-4)
    check('animation never alters scientific coordinates, document signature or undo history',xyz()==before and p.history.signature(p.history.capture())==signature and p.history.position==position and not s.drag_mode.isEnabled())
    w.grab().save(str(out/'open-quantum-main.png'));v.grab().save(str(out/'vibration-preview.png'))
    QTest.mouseClick(v.pause,Qt.LeftButton);pump(120)
    check('stopping preview restores the source geometry and edit controls',not js('Boolean(window.normalModePreview)') and s.drag_mode.isEnabled() and js(displacement)<1e-5)
    v.close()
    output=directory/'electronic_result.json';digest=core.sha256(output)
    check('generated quantum JSON is a recognized drag-and-drop result',file_kind(output)=='quantum_output' and wb.desktop.open_paths([str(output)]))
    check('result import creates a checked source copy without changing the original',core.sha256(output)==digest and s.external_result['source_proof']['sha256']==digest)
    p.history.mark_saved();molecule=core.chemical_request('from_smiles',smiles='O');p.accept_molecule(molecule,reset_history=True)
    s.quantum_method.setText('PBE');s.basis.setText('def2-tzvp');s.total_charge.setText('0');s.multiplicity.setText('1');s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'))
    s.start_quantum();wait(lambda:wb.controller.busy() and wb.controller.process.processId()>0);s.stop_job();wait(idle)
    check('open quantum cancellation is recorded without applying a partial result','cancel' in wb.controller.records[-1]['status'].lower() and len(p.model.atoms)==3)
    result['passed']=True;result['notices']=notices;result['quantum_record']=str(directory/'run.json')
except Exception:
    result['passed']=False;result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
    core.atomic_json(out/'result.json',result)
    if s.vibration_dialog:s.vibration_dialog.close()
    if not wb.controller.busy():p.history.mark_saved();w.close();app.processEvents()
if not result.get('passed'):raise SystemExit(1)
