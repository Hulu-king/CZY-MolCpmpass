"""Real native MDP wizard retains imported advanced method settings."""
import argparse,json,os,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication,QDialog,QFormLayout,QLineEdit,QMessageBox,QScrollArea,QPushButton
from PySide6.QtCore import QEventLoop,QTimer
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.mdp_parameters import parse,fingerprint
core.SETTINGS=out/'settings.json';app=QApplication([]);w,module=create_window(app,native_only=True,preferences=out/'preferences.json');w.resize(1280,900);w.show();wb=w.workbench;wb.notice=lambda text:None;result=dict(checks=[],errors=[])
def pump():
    loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
def check(name,value):
    if not value:raise AssertionError(name)
    result['checks'].append(name);core.atomic_json(out/'progress.json',result)
try:
    deadline=time.monotonic()+60
    while wb.pending or len(wb.settings.results)!=9:
        pump()
        if time.monotonic()>deadline:raise TimeoutError('Probes')
    work=out/'project';work.mkdir();w.project_path_input.setText(str(work));source=work/w.command_builder.stage_mdp_name('md')
    source.write_text('integrator = md\ndt = 0.001\nnsteps = 12345\nref-t = 310\nDispCorr = EnerPres\nld-seed = 17389\npull-coord1-k = 500\nrefcoord-scaling = all\n')
    expected=parse(source.read_text());captured={}
    def edit_dialog():
        dialog=app.activeModalWidget()
        if not isinstance(dialog,QDialog):raise AssertionError('No wizard')
        for form in dialog.findChildren(QFormLayout):
            for row in range(form.rowCount()):
                label=form.itemAt(row,QFormLayout.LabelRole);field=form.itemAt(row,QFormLayout.FieldRole)
                if label and field and label.widget().text()=='ld-seed':field.widget().setText('28183');captured['seed_edit']=True
        captured['scroll']=bool(dialog.findChildren(QScrollArea));dialog.grab().save(str(out/'mdp-wizard.png'));dialog.accept()
    old_info=QMessageBox.information;old_warning=QMessageBox.warning;warnings=[];QMessageBox.information=lambda *a,**k:QMessageBox.Ok;QMessageBox.warning=lambda *a,**k:warnings.append(a[-1])
    try:
        QTimer.singleShot(200,edit_dialog);ok=w.open_mdp_generation_dialog(['md'])
        check('native wizard exposes imported advanced parameters in a scrollable form',ok and captured.get('seed_edit') and captured.get('scroll'))
        readback=parse(source.read_text());check('saved wizard retains tail correction, pull restraint and edited stochastic seed',readback['DispCorr']=='EnerPres' and readback['pull-coord1-k']=='500' and readback['ld-seed']=='28183')
        check('opening an existing input preserves its reviewed time step, length and temperature',readback['dt']=='0.001' and readback['nsteps']=='12345' and readback['ref-t']=='310')
        aliases=[key for key in readback if key.lower().replace('_','-')=='refcoord-scaling'];check('imported parameter aliases produce one reviewed setting',len(aliases)==1 and readback[aliases[0]]=='all')
        source.write_text('dt=.001\nDT=.002\n');stamp=core.sha256(source);check('duplicate imported settings are rejected with a visible explanation',w.open_mdp_generation_dialog(['md']) is False and warnings and core.sha256(source)==stamp)
        sources={}
        for stage in module.MDP_STAGE_KEYS:
            path=work/w.command_builder.stage_mdp_name(stage)
            if stage!='md':path.write_text('integrator=steep\n')
            sources[str(path)]=core.sha256(path)
        w.apply_workflow_parameter_panel(regenerate_mdps=True,silent=True)
        check('multi-stage regeneration validates every stage before writing any input',all(core.sha256(Path(path))==value for path,value in sources.items()))
        check('malformed source remains available for correction',source.read_text()=='dt=.001\nDT=.002\n')
        source.write_text('integrator=md\ndt=.001\nnsteps=12345\nref-t=310\nDispCorr=EnerPres\n')
        w.apply_workflow_parameter_panel(regenerate_mdps=True,silent=True);readback=parse(source.read_text())
        check('explicit workflow apply updates only reviewed workflow fields and retains additional parameters',readback['dt']==w.workflow_dt_input.text().strip() and readback['nsteps']==w.workflow_md_steps_input.text().strip() and readback['DispCorr']=='EnerPres')
        guides=[];wb.show_text=lambda title,text:guides.append((title,text));wb.show_guide()
        check('native help opens the current Chinese scientific workflow guide','0.12.0.dev5' in guides[-1][0] and '气相热化学' in guides[-1][1] and '分片相互作用' in guides[-1][1])
        w.presentation.set_language('en');wb.show_guide()
        check('native language switch opens the current English scientific workflow guide','0.12.0.dev5' in guides[-1][0] and 'Gas-phase thermochemistry' in guides[-1][1] and 'Fragment interactions and BSSE' in guides[-1][1])
        d=wb.molecular_workspace.show_interactions();w.presentation.apply()
        from czy_workbench.molecular_thermo import ThermochemistryDialog
        t=ThermochemistryDialog(wb.molecular_workspace,{});t.show();w.presentation.apply()
        check('new native calculation buttons participate in English presentation',d.run_button.text()=='Run fragment calculations' and any(button.text()=='Calculate thermochemistry' for button in t.findChildren(QPushButton)))
        d.close();t.close()
    finally:QMessageBox.information=old_info;QMessageBox.warning=old_warning
except BaseException:result['errors'].append(traceback.format_exc())
finally:
    result['passed']=not result['errors'];core.atomic_json(out/'result.json',result);wb.structure.history.mark_saved();w.close();app.processEvents()
print(json.dumps(result,ensure_ascii=False));raise SystemExit(not result['passed'])
