"""Exercise CPU/GPU selection through the real UI with teaching water only."""
import hashlib
import importlib.util
import json
import sys
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from czy_workbench import core

OUT = ROOT/'exports/qmmm_gpu_validation_20261029/ui'
OUT.mkdir(parents=True, exist_ok=True)
bridge_path = Path('/home/rog/.local/opt/czy-aidd-internal-0.33-dev11/app/czy_aidd/services/gromacs_view_bridge.py')
spec = importlib.util.spec_from_file_location('gpu_acceptance_bridge', bridge_path)
bridge = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bridge)
entry = ROOT/'CZY_MolCpmpass.py'
context = dict(entry=str(entry), entry_sha256=hashlib.sha256(entry.read_bytes()).hexdigest(),
    session_directory=str(OUT), work_directory='', preferences_path=str(OUT/'preferences.json'),
    language='zh_CN', source_project='', gromacs=str(ROOT/'runtime/gromacs/bin/gmx'))
app = QApplication([])
window, module = bridge.create_window(context, app)
window.resize(1750,1100)
window.show()
wb = window.workbench
errors = []
events = []
wb.notice = lambda text: errors.append(text)
attempts = 0


def finish():
    core.atomic_json(OUT/'result.json', {'passed':not errors,'errors':errors,'events':events})
    print(json.dumps({'passed':not errors,'errors':errors,'events':events},ensure_ascii=False),flush=True)
    window.close()
    app.exit(1 if errors else 0)


def start():
    global attempts
    if wb.pending and attempts<120:
        attempts+=1
        QTimer.singleShot(500,start)
        return
    try:
        assert {r['key'] for r in wb.settings.results}==set(core.TOOLS)
        assert all(r['ready'] for r in wb.settings.results),wb.settings.results
        window.project_path_input.setText(str(OUT/'teaching-project'))
        page=wb.qmmm
        assert page.backend.itemData(0)=='cpu' and page.backend.itemData(1)=='gpu'
        page.qmmm_example()
        page.backend.setCurrentIndex(1)
        page.threads.setValue(4)
        plumed=OUT/'plumed.dat'
        plumed.write_text('d: DISTANCE ATOMS=1,4 NOPBC\nPRINT ARG=d FILE=COLVAR STRIDE=1\n')
        page.qm_plumed.setText(str(plumed))
        wb.navigate('qmmm')
        window.grab().save(str(OUT/'qmmm_zh.png'))
        page.prepare(True)
        QTimer.singleShot(500,joint_done)
    except Exception:
        errors.append(traceback.format_exc());finish()


def joint_done():
    if wb.controller.busy():
        QTimer.singleShot(500,joint_done);return
    try:
        record=wb.controller.records[-1]
        assert record['status']=='process_succeeded',record
        assert record['compute_backend']=='gpu'
        assert '/gromacs-qmmm-gpu/' in record['program']
        assert record['source_inputs_unchanged']
        assert record['observations'] and not record['observations'][0]['scf_failure']
        _,cv=core.parse_colvar(Path(record['directory'])/'COLVAR')
        assert abs(cv[0][1]-.3)<1e-4
        events.append({'gpu_joint_gui':record['status'],'directory':record['directory']})
        page=wb.qmmm
        page.water_example();page.coordinate.clear()
        page.prepare(True)
        QTimer.singleShot(500,standalone_done)
    except Exception:
        errors.append(traceback.format_exc());finish()


def standalone_done():
    if wb.controller.busy():
        QTimer.singleShot(500,standalone_done);return
    try:
        record=wb.controller.records[-1]
        assert record['status']=='process_succeeded',record
        assert '/cp2k-gpu/' in record['program']
        events.append({'gpu_cp2k_gui':record['status'],'directory':record['directory']})
        window.presentation.set_language('en',persist=True);QTest.qWait(250)
        page=wb.qmmm
        assert page.backend.currentData()=='gpu'
        assert page.backend.currentText()=='GPU (CP2K CUDA; GROMACS CPU)'
        assert page.form.labelForField(page.backend).text()=='Compute backend'
        wb.navigate('qmmm');window.grab().save(str(OUT/'qmmm_en.png'))
        wb.navigate('settings');window.grab().save(str(OUT/'settings_en.png'))
        window.presentation.set_language('zh_CN',persist=True);QTest.qWait(100)
        assert page.backend.currentData()=='gpu'
        wb.navigate('settings');window.grab().save(str(OUT/'settings_zh.png'))
        events.append('CPU/GPU selection preserved through Chinese/English round trip')
        page.backend.setCurrentIndex(0)
        page.prepare(True)
        QTimer.singleShot(500,cpu_done)
    except Exception:
        errors.append(traceback.format_exc());finish()


def cpu_done():
    if wb.controller.busy():
        QTimer.singleShot(500,cpu_done);return
    try:
        record=wb.controller.records[-1]
        assert record['status']=='process_succeeded',record
        assert record['compute_backend']=='cpu'
        assert '/workbench-env/' in record['program']
        events.append({'cpu_fallback_gui':record['status'],'directory':record['directory']})
    except Exception:
        errors.append(traceback.format_exc())
    finish()


QTimer.singleShot(2500,start)
sys.exit(app.exec())
