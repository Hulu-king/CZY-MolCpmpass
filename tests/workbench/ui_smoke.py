"""Exercise the actual standalone bridge with temporary inputs/preferences."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import traceback

ROOT = Path('/opt/czy-gromacs-view')
sys.path.insert(0, str(ROOT))
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication

out = ROOT/'exports/workbench_validation/ui'
out.mkdir(parents=True, exist_ok=True)
spec = importlib.util.spec_from_file_location('bridge_test', '/home/rog/.local/opt/czy-aidd-internal-0.33-dev11/app/czy_aidd/services/gromacs_view_bridge.py')
bridge = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bridge)
entry = ROOT/'CZY_Gromacs_View_Main_v6_17_i18n_patch10.py'
context = dict(entry=str(entry), entry_sha256=hashlib.sha256(entry.read_bytes()).hexdigest(),
    session_directory=str(out), work_directory='', preferences_path=str(out/'preferences.json'),
    language='zh_CN', source_project='', gromacs=str(ROOT/'runtime/gromacs/bin/gmx'))
app = QApplication(['workbench-validation'])
window, module = bridge.create_window(context, app)
window.resize(1500, 1050)
window.show()
workbench = window.workbench
errors = []
events = []
workbench.notice = lambda text: errors.append(text)


def check():
    try:
        assert window.tabs.count() == 6
        assert window.tabs.tabBar().isHidden()
        for index in range(6):
            workbench.navigate('legacy:'+str(index))
            assert window.tabs.currentIndex() == index
        for key in ['overview','structure','qmmm','plumed','tasks','settings']:
            workbench.navigate(key)
            assert workbench.stack.currentIndex() == workbench.pages[key]
            window.grab().save(str(out/(key+'.png')))
        from czy_workbench import core
        result = core.chemical_request('from_smiles', smiles='CCO')
        workbench.structure.accept_molecule(result)
        workbench.structure.model.atoms[0].qm = True
        workbench.structure.render()
        workbench.navigate('structure')
        events.append('bridge and all navigation routes passed')
        QTimer.singleShot(6000, rendered)
    except Exception:
        errors.append(traceback.format_exc())
        finish()


def rendered():
    window.grab().save(str(out/'structure_loaded.png'))
    workbench.structure.web.page().runJavaScript('JSON.stringify({loaded:window.loaded,atoms:typeof stage!=="undefined"&&stage.compList.length?stage.compList[0].structure.atomCount:0})', javascript)


def javascript(value):
    events.append({'ngl':value})
    window.project_path_input.setText(str(out/'test project'))
    page = workbench.plumed
    trajectory = out/'distance.xyz'
    trajectory.write_text('2\n10 10 10\nH 0 0 0\nH 1 0 0\n2\n10 10 10\nH 0 0 0\nH 2 0 0\n')
    page.coordinate.setText(str(trajectory))
    page.editor.setPlainText('UNITS LENGTH=A\nd: DISTANCE ATOMS=1,2 NOPBC\nPRINT ARG=d FILE=COLVAR STRIDE=1\n')
    page.prepare(True)
    QTimer.singleShot(4000, completed)


def completed():
    try:
        if workbench.controller.busy():
            QTimer.singleShot(1000, completed)
            return
        record = workbench.controller.records[-1]
        from czy_workbench import core
        fields, rows = core.parse_colvar(Path(record['directory'])/'COLVAR')
        assert abs(rows[0][1]-1)<1e-5 and abs(rows[1][1]-2)<1e-5, rows
        events.append({'plumed_gui':record['status'], 'fields':fields, 'rows':rows})
        window.grab().save(str(out/'tasks_completed.png'))
        workbench.qmmm.qmmm_example()
        plumed=out/'qmmm_plumed.dat'
        plumed.write_text('d: DISTANCE ATOMS=1,4 NOPBC\nPRINT ARG=d FILE=COLVAR STRIDE=1\n')
        workbench.qmmm.qm_plumed.setText(str(plumed))
        workbench.navigate('qmmm')
        window.grab().save(str(out/'qmmm_configured.png'))
        workbench.qmmm.prepare(True)
        QTimer.singleShot(1000, joint_completed)
        return
    except Exception:
        errors.append(traceback.format_exc())
    finish()


def joint_completed():
    if workbench.controller.busy():
        QTimer.singleShot(1000,joint_completed);return
    try:
        record=workbench.controller.records[-1]
        assert record['status']=='process_succeeded',record
        assert record['source_inputs_unchanged']
        assert record['observations'] and not record['observations'][0]['scf_failure'],record
        from czy_workbench import core
        fields,rows=core.parse_colvar(Path(record['directory'])/'COLVAR')
        # Initial SETTLE corrects the rounded MM-water geometry slightly.
        assert abs(rows[0][1]-.3)<1e-4,rows
        assert 'Quantum En.' in (Path(record['directory'])/'qmmm.log').read_text()
        events.append({'qmmm_plumed_gui':record['status'],'qm_energy_hartree':record['observations'][0]['energies_hartree'],'cv_nm':rows[0][1],'source_inputs_unchanged':record['source_inputs_unchanged']})
        window.grab().save(str(out/'qmmm_completed.png'))
        workbench.qmmm.water_example()
        workbench.qmmm.coordinate.clear()
        workbench.qmmm.prepare(True)
        QTimer.singleShot(1000,standalone_completed)
    except Exception:errors.append(traceback.format_exc());finish()


def standalone_completed():
    if workbench.controller.busy():QTimer.singleShot(1000,standalone_completed);return
    try:
        record=workbench.controller.records[-1]
        assert record['status']=='process_succeeded',record
        assert record['observations'][0]['program_ended']
        events.append({'cp2k_gui':record['status'],'energy_hartree':record['observations'][0]['energies_hartree']})
        hills=out/'HILLS'
        hills.write_text('#! FIELDS time d sigma_d height biasf\n#! SET multivariate false\n#! SET kerneltype gaussian\n0.0 0.1 0.05 1.0 10\n1.0 0.2 0.05 1.0 10\n')
        workbench.plumed.mode.setCurrentIndex(2)
        workbench.plumed.mdp.setText(str(hills))
        workbench.plumed.prepare(True)
        QTimer.singleShot(1000,hills_completed)
    except Exception:errors.append(traceback.format_exc());finish()


def hills_completed():
    if workbench.controller.busy():QTimer.singleShot(1000,hills_completed);return
    try:
        from czy_workbench import core
        record=workbench.controller.records[-1]
        assert record['status']=='process_succeeded'
        fields,rows=core.parse_colvar(Path(record['directory'])/'fes.dat')
        assert len(rows)>10
        events.append({'sum_hills_gui':record['status'],'rows':len(rows),'fields':fields})
        record=core.new_run(out/'stop_test','stop_test',sys.executable,['-c','import time;print("ready",flush=True);time.sleep(30)'])
        workbench.start(record)
        count=len(errors)
        window.runner.run_many(['should not run'],str(out))
        assert len(errors)==count+1
        errors.pop();events.append('legacy/workbench concurrency guard passed')
        assert not window.close()
        errors.pop();events.append('running-job close guard passed')
        QTimer.singleShot(1000,workbench.controller.stop)
        QTimer.singleShot(1500,stopped)
    except Exception:errors.append(traceback.format_exc());finish()


def stopped():
    if workbench.controller.busy():QTimer.singleShot(500,stopped);return
    try:
        assert workbench.controller.records[-1]['status']=='cancelled'
        events.append('QProcess cancellation passed')
    except Exception:errors.append(traceback.format_exc())
    finish()


def finish():
    (out/'result.json').write_text(json.dumps({'events':events,'errors':errors},ensure_ascii=False,indent=2))
    print(json.dumps({'events':events,'errors':errors},ensure_ascii=False),flush=True)
    window.close()
    app.quit()


QTimer.singleShot(5000, check)
QTimer.singleShot(150000, finish)
sys.exit(app.exec())
