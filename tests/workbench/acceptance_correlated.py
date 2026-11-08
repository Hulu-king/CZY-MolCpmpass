"""Native correlation jobs, changed source, portable drag/readback and electronic-energy differences."""
import argparse,json,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QEventLoop,QTimer,QMimeData,QUrl,QPoint,QPointF,Qt
from PySide6.QtGui import QDragEnterEvent,QDropEvent
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.correlated import read_result,HARTREE_KJMOL
from czy_workbench.desktop import file_kind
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
    wait(lambda:len(wb.settings.results)==9 and idle());project=out/'project';project.mkdir();w.project_path_input.setText(str(project));page.smiles.setText('[H][H]');page.build_molecule();wait(idle);s.total_charge.setText('0');s.multiplicity.setText('1');d=s.show_correlated();d.method.setCurrentText('CCSD(T)');d.basis.setText('cc-pvdz');d.start();check('unreviewed correlated settings cannot start a local job',d.job is None)
    before=wb.controller.records[:];d.confirmed.setChecked(True);d.start();job=d.job['id'];d.start();check('double submission cannot replace the active correlated job',d.job['id']==job and len(wb.controller.records)==len(before)+1);edited_x=page.model.atoms[1].x+.03;page.model.setData(page.model.index(1,7),edited_x);s.apply_coordinate_edits();wait(lambda:idle() and d.job is None and s.coordinate_draft is None);changed=s.stamp()
    first=d.result;first_path=Path(first['source']);first_hash=core.sha256(first_path);check('native CCSD(T) job retains reference, correlation, triples and exact artifacts',first['normal'] and first['method']=='CCSD(T)' and first['convergence']['converged'] and not first['missing_artifacts'] and first['perturbative_triples_hartree']<1e-15)
    check('a late single-point result is source-labelled and never replaces edited coordinates',s.stamp()==changed and page.model.atoms[1].x==edited_x and '当前分子已变化' in d.summary.toPlainText() and first['derivatives_computed']is False and first['properties_computed']is False)
    d.resize(1000,650);pump();d.grab().save(str(out/'correlated-settings-and-result.png'));check('compact correlated layout retains a scrollable settings panel and visible source result',d.input_scroll.isVisible() and d.summary.isVisible() and d.run.isVisible())
    d.method.setCurrentText('MP2');check('editable new-job controls cannot relabel a completed correlated result','CCSD(T)' in d.summary.toPlainText());copy=d.export(out/'first-portable');check('portable correlated export contains byte-identical result and every original artifact',copy is not None and core.sha256(copy/'correlated_result.json')==first_hash and not read_result(copy/'correlated_result.json')['missing_artifacts']);d.method.setCurrentText('CCSD(T)');d.confirmed.setChecked(True);d.start();wait(lambda:idle() and d.job is None);second=d.result;second_path=Path(second['source']);second_hash=core.sha256(second_path)
    check('second native job uses the edited geometry and explicit frozen-core settings',second['method']=='CCSD(T)' and second['request']['atoms'][1]['x']!=first['request']['atoms'][1]['x'] and second['frozen_core_orbitals']==0)
    d.close();mime=QMimeData();mime.setUrls([QUrl.fromLocalFile(str(copy/'correlated_result.json'))]);enter=QDragEnterEvent(QPoint(10,10),Qt.CopyAction,mime,Qt.LeftButton,Qt.NoModifier);QApplication.sendEvent(w,enter);drop=QDropEvent(QPointF(10,10),Qt.CopyAction,mime,Qt.LeftButton,Qt.NoModifier);QApplication.sendEvent(w,drop);d=s.correlated_dialog
    check('actual native drop reopens the sealed correlated result without changing the molecule',file_kind(copy/'correlated_result.json')=='correlated_result' and enter.isAccepted() and drop.isAccepted() and d.result['source_sha256']==first_hash and d.input_panel.isHidden() and s.stamp()==changed)
    d.tabs.setCurrentIndex(1);d.paths[0].setText(str(copy/'correlated_result.json'));d.paths[1].setText(str(second_path));d.calculate_comparison();wait(lambda:not wb.pending and d.compare_button.isEnabled());diff=d.comparison['comparison'];check('native comparison uses second-minus-first energies and physical conversion',abs(diff['difference_hartree']-(second['energy_hartree']-first['energy_hartree']))<1e-12 and abs(diff['difference_kj_mol']-diff['difference_hartree']*HARTREE_KJMOL)<1e-10)
    target=d.export_comparison(out/'difference-export');check('comparison export is portable with both complete scientific sources',target is not None and (target/'energy-difference.csv').is_file() and all(not read_result(target/name/'correlated_result.json')['missing_artifacts'] for name in ['first','second']));d.grab().save(str(out/'energy-comparison.png'));d.close();check('portable energy comparison reopens through common file routing',wb.desktop.open_paths([str(target/'energy-difference.json')]));d=s.correlated_dialog;check('reopened comparison resolves both portable sources and preserves its energy difference',d.comparison and abs(d.comparison['comparison']['difference_hartree']-diff['difference_hartree'])<1e-12 and s.stamp()==changed)
    d.paths[0].setText(str(first_path));check('editing a selected source invalidates the old energy comparison',d.comparison is None);held=[];original=wb.async_call;wb.async_call=lambda work,ready:held.append((work,ready)) or object()
    try:d.calculate_comparison()
    finally:wb.async_call=original
    d.paths[0].setText(str(copy/'correlated_result.json'));held[0][1](held[0][0]());check('late comparison cannot attach to changed source selection',d.comparison is None and d.compare_button.isEnabled());d.calculate_comparison();wait(lambda:not wb.pending and d.compare_button.isEnabled());artifact=copy/'reference.chk';artifact.write_bytes(artifact.read_bytes()+b'\nintentional isolated export-fixture tamper\n');check('changed scientific artifact refuses comparison export before target creation',d.export_comparison(out/'must-not-exist') is None and not (out/'must-not-exist').exists())
    d.tabs.setCurrentIndex(0);d.show_settings();d.confirmed.setChecked(True);stamp=s.stamp();d.start();d.stop();wait(lambda:idle() and d.job is None);check('native stop leaves no adopted energy or molecular edit',d.result is None and s.stamp()==stamp and wb.controller.records[-1]['status']!='process_succeeded');check('all original native scientific results remain byte-identical',core.sha256(first_path)==first_hash and core.sha256(second_path)==second_hash);d.close()
except BaseException:result['errors'].append(traceback.format_exc());w.grab().save(str(out/'failure.png'))
finally:
    if wb.controller.busy():wb.controller.stop();wait(idle)
    wait(lambda:not wb.pending);result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);page.history.mark_saved();w.close();app.processEvents()
print(json.dumps(result,ensure_ascii=False));raise SystemExit(not result['passed'])
