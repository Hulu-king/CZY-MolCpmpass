"""Actual native diagnostics against the three completed water trajectories."""
import argparse,json,os,shutil,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication,QFileDialog
from PySide6.QtCore import QEventLoop,QTimer
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.md_diagnostics_ui import MDDiagnosticsDialog
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');w.show();wb=w.workbench;notices=[];wb.notice=notices.append;result=dict(checks=[],errors=[],reports=[])
def pump():loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
def check(name,value):
    if not value:raise AssertionError(name+str(notices))
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
try:
    end=time.monotonic()+60
    while wb.pending or len(wb.settings.results)!=9:
        pump()
        if time.monotonic()>end:raise TimeoutError('Probes')
    source=ROOT/'exports/research_acceptance_20261104/md-ensembles';reference=json.loads((source/'result.json').read_text());originals={}
    d=MDDiagnosticsDialog(wb);d.show()
    for number,row in enumerate(reference['replicas'],1):
        original=source/'water'/('r'+str(number)+'-production-energy.xvg');originals[str(original)]=core.sha256(original);target=out/('r'+str(number)+'.xvg');shutil.copy2(original,target);d.path.setText(str(target));d.ensemble.setCurrentText('NPT')
        for key,value in [('degrees_of_freedom',row['degrees_of_freedom']),('target_temperature_K',300),('start_ps',.1),('atom_count',reference['atom_count'])]:d.fields[key].setText(str(value))
        d.analyze();r=d.result;check('replica '+str(number)+' native diagnostics reads real completed trajectory and explicit conditions',r is not None and r['ensemble']=='NPT' and r['samples']==5000 and r['source_sha256']==core.sha256(original))
        k=r['canonical_kinetic_diagnostics'];check('replica '+str(number)+' canonical variance agrees with independent benchmark without automatic scientific acceptance',abs(k['kinetic_variance_ratio']-row['kinetic_variance_ratio'])<1e-12 and abs(k['effective_temperature_from_mean_K']-row['temperature_K'])<1e-4 and k['automatic_acceptance'] is None and not r['scientifically_validated'] and '动能方差' in d.output.toPlainText());result['reports'].append(r)
    d.grab().save(str(out/'md-kinetics.png'));d.fields['target_temperature_K'].setText('310');check('edited statistical conditions invalidate old results before saving',d.result is None and d.data is None);d.fields['target_temperature_K'].setText('300');d.analyze();target.write_bytes(target.read_bytes()+b'\n');old=QFileDialog.getSaveFileName;QFileDialog.getSaveFileName=lambda *a,**k:(str(out/'should-not-exist.json'),'JSON')
    try:d.save()
    finally:QFileDialog.getSaveFileName=old
    check('changed energy source is rejected before exporting a scientific report',not (out/'should-not-exist.json').exists() and notices and '变化' in notices[-1]);check('all original scientific trajectory-energy files remain byte-identical',all(core.sha256(Path(path))==digest for path,digest in originals.items()));d.close()
except BaseException:result['errors'].append(traceback.format_exc())
finally:
    result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);wb.structure.history.mark_saved();w.close();app.processEvents()
print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors'])));raise SystemExit(not result['passed'])
