"""Real native SCF stability jobs and source-preserving FES drag/drop, settings and exports."""
import json,argparse,os,shutil,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QEventLoop,QTimer,QMimeData,QUrl,QPoint,QPointF,Qt
from PySide6.QtGui import QDragEnterEvent,QDropEvent
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.weighted_fes_ui import WeightedFESDialog
from czy_workbench.molecular_quantum_options import QuantumOptionsDialog
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1440,960);w.show();wb=w.workbench;s=wb.molecular_workspace;page=wb.structure;notices=[];wb.notice=notices.append;result=dict(checks=[],errors=[])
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
try:
    wait(lambda:len(wb.settings.results)==9 and idle());project=out/'project';project.mkdir();w.project_path_input.setText(str(project));source=ROOT/'exports/research_extensions_20261104/public-references-second/s22-Methane_dimer.sdf';original=core.sha256(source);page.load(str(source));wait(idle);s.engine.setCurrentIndex(s.engine.findData('pyscf'));s.quantum_task.setCurrentIndex(s.quantum_task.findData('sp'));s.quantum_method.setText('HF');s.basis.setText('sto-3g');s.total_charge.setText('0');s.multiplicity.setText('1');stamp=s.stamp()
    dialog=QuantumOptionsDialog(s);dialog.show();dialog.stability.setCurrentIndex(dialog.stability.findData('internal_external'));dialog.save();check('native settings preserve the explicit SCF stability choice in the document draft',s.quantum_settings()['stability']['mode']=='internal_external' and s.quantum_draft()['options']['stability']['mode']=='internal_external')
    bundle=s.make_quantum();s.start_quantum(bundle);wait(idle);check('actual native controller produces a stable unchanged RHF reference and stability artifact',s.external_result is not None and s.external_result['scf_stability']['requested_checks_passed'] and s.external_result['scf_stability']['reference_unchanged'] and (Path(wb.controller.records[-1]['directory'])/'stability.json').is_file())
    check('native result summary distinguishes SCF convergence from orbital stability','内部稳定性' in s.quantum_summary.toPlainText() and '外部稳定性' in s.quantum_summary.toPlainText());check('SCF diagnostics preserve the current molecule and original public SDF',s.stamp()==stamp and core.sha256(source)==original)
    s.quantum_summary.grab().save(str(out/'scf-summary.png'))
    original_colvar=ROOT/'exports/research_continuation_20261104/plumed-landscape-grid/17389/COLVAR';original_hash=core.sha256(original_colvar);copy=out/'COLVAR';shutil.copy2(original_colvar,copy);d=WeightedFESDialog(wb);d.show();mime=QMimeData();mime.setUrls([QUrl.fromLocalFile(str(copy))]);enter=QDragEnterEvent(QPoint(10,10),Qt.CopyAction,mime,Qt.LeftButton,Qt.NoModifier);QApplication.sendEvent(d,enter);drop=QDropEvent(QPointF(10,10),Qt.CopyAction,mime,Qt.LeftButton,Qt.NoModifier);QApplication.sendEvent(d,drop)
    check('real native COLVAR drop loads named fields without guessing the CV or weights',enter.isAccepted() and drop.isAccepted() and d.cv.currentIndex()<0 and d.weight.currentIndex()<0)
    d.calculate();check('unconfirmed reweighting cannot start a scientific estimate',d.result is None and d.run.isEnabled())
    for key,value in dict(cv_unit='reduced length',time_unit='reduced time',lower='-2',upper='2',bandwidth='.06',start='200').items():d.fields[key].setText(value)
    d.cv.setCurrentText('d.x');d.weight.setCurrentIndex(d.weight.findData('rw'));d.units.setCurrentText('kBT');d.confirmed.setChecked(True);original_async=wb.async_call;wb.async_call=lambda *args,**kwargs:None
    try:d.calculate()
    finally:wb.async_call=original_async
    check('a busy local-resource refusal leaves FES analysis available for retry',d.result is None and d.run.isEnabled());d.calculate();d.calculate();check('repeated run cannot start a second active FES analysis',not d.run.isEnabled());wait(lambda:not wb.pending and d.run.isEnabled());reference=json.loads((ROOT/'exports/research_continuation_20261104/weighted-fes/17389.json').read_text());check('native estimator agrees with the independently benchmarked result',d.result is not None and max(abs(a-b) for a,b in zip(d.result['free_energy'],reference['free_energy']))<1e-10 and d.result['scientifically_validated'] is False)
    check('interactive graph uses the exact current grid, energy units and block uncertainty',list(d.axes.lines[0].get_xdata())==d.result['grid'] and list(d.axes.lines[0].get_ydata())==d.result['free_energy'] and len(d.axes.collections)==1 and 'kBT' in d.axes.get_ylabel())
    exported=d.export(out/'fes-export');check('portable FES export includes exact COLVAR, numerical curve, conditions, uncertainty and editable figure',exported is not None and core.sha256(exported/'source.COLVAR')==original_hash and all((exported/n).is_file() for n in ['fes.csv','fes.png','fes.svg']) and json.loads((exported/'fes.json').read_text())['settings']['bandwidth']==.06)
    pump();d.grab().save(str(out/'weighted-fes.png'));d.fields['bandwidth'].setText('.08');check('changing scientific conditions invalidates the result and requires review',d.result is None and not d.confirmed.isChecked() and not d.axes.lines);d.fields['bandwidth'].setText('.06');d.confirmed.setChecked(True);d.calculate();d.fields['upper'].setText('2.1');wait(lambda:not wb.pending and d.run.isEnabled());check('a late analysis cannot replace changed scientific conditions',d.result is None)
    d.fields['upper'].setText('2');d.confirmed.setChecked(True);d.calculate();wait(lambda:not wb.pending and d.run.isEnabled());raw=copy.read_bytes();copy.write_bytes(raw+b'\n');check('changed COLVAR is refused before exporting an old-source report',d.export(out/'must-not-exist') is None and not (out/'must-not-exist').exists());check('all original public/reference sources remain unchanged',core.sha256(original_colvar)==original_hash and core.sha256(source)==original);d.close()
except BaseException:result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
    if wb.controller.busy():wb.controller.stop();wait(idle)
    wait(lambda:not wb.pending);result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);page.history.mark_saved();w.close();app.processEvents()
print(json.dumps(result,ensure_ascii=False));raise SystemExit(not result['passed'])
