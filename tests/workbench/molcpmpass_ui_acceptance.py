"""Language switching and model-selection acceptance, with no research runs."""
import hashlib,importlib.util,json,re,sys,traceback
from pathlib import Path
ROOT=Path('/opt/czy-gromacs-view');sys.path.insert(0,str(ROOT))
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication,QWidget,QLabel,QAbstractButton,QGroupBox,QTreeWidget,QTreeWidgetItemIterator,QComboBox
from PySide6.QtTest import QTest
from czy_workbench import core
out=ROOT/'exports/molcpmpass_migration/ui';out.mkdir(parents=True,exist_ok=True)
spec=importlib.util.spec_from_file_location('acceptance_bridge','/home/rog/.local/opt/czy-aidd-internal-0.33-dev11/app/czy_aidd/services/gromacs_view_bridge.py')
b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
entry=ROOT/'CZY_Gromacs_View_Main_v6_17_i18n_patch10.py'
context=dict(entry=str(entry),entry_sha256=hashlib.sha256(entry.read_bytes()).hexdigest(),session_directory=str(out),work_directory='',preferences_path=str(out/'preferences.json'),language='zh_CN',source_project='',gromacs=str(ROOT/'runtime/gromacs/bin/gmx'))
app=QApplication([]);w,m=b.create_window(context,app);w.resize(1750,1100);w.show()
result={'errors':[],'chinese_remaining':{},'events':[]}
attempts=0
def run():
 global attempts
 if w.workbench.pending and attempts<120:
  attempts+=1;QTimer.singleShot(500,run);return
 try:
  wb=w.workbench
  assert not wb.pending,'Environment probing timed out'
  assert {r['key'] for r in wb.settings.results}==set(core.TOOLS) and all(r['ready'] for r in wb.settings.results)
  w.forcefield_combo.setCurrentText('amber14sb');w.workflow_forcefield_combo.setCurrentText('amber14sb')
  assert w.water_combo.findText('opc')>=0 and w.workflow_water_combo.findText('opc')>=0
  w.water_combo.setCurrentText('opc');w.workflow_water_combo.setCurrentText('opc')
  before=w.collect_config()
  w.presentation.set_language('en',persist=True);QTest.qWait(300)
  assert w.water_combo.currentText()=='opc'
  assert w.collect_config().water_model=='opc'
  assert w.forcefield_combo.currentText()=='amber14sb'
  result['events'].append('OPC selection and technical values preserved in English')
  for target in ['overview','legacy:0','legacy:1','legacy:2','legacy:3','legacy:4','legacy:5','structure','qmmm','plumed','tasks','settings']:
   wb.navigate(target);QTest.qWait(100);w.presentation.apply()
   remaining=[]
   for obj in w.findChildren(QWidget):
    if not obj.isVisible() or obj.visibleRegion().isEmpty():continue
    text=obj.title() if isinstance(obj,QGroupBox) else obj.text() if isinstance(obj,(QLabel,QAbstractButton)) else ''
    if re.search('[\u4e00-\u9fff]',text):remaining.append(text)
   result['chinese_remaining'][target]=list(dict.fromkeys(remaining))
   w.grab().save(str(out/(target.replace(':','_')+'_en.png')))
  assert not any(result['chinese_remaining'].values()),result['chinese_remaining']
  it=QTreeWidgetItemIterator(wb.navigation);nav=[]
  while it.value():nav.append(it.value().text(0));it+=1
  assert not any(re.search('[\u4e00-\u9fff]',s) for s in nav),nav
  result['events'].append('Sidebar labels translated')
  guide=[];original_show=wb.show_text;wb.show_text=lambda title,text:guide.append((title,text))
  wb.show_guide();wb.show_text=original_show
  assert 'CZY MolCpmpass' in guide[0][0] and not re.search('[\u4e00-\u9fff]',guide[0][1])
  result['events'].append('English guide and populated environment table verified')
  w.presentation.set_language('zh_CN',persist=True);QTest.qWait(100)
  assert wb.nav_items['overview'].text(0)=='项目总览'
  assert w.water_combo.currentText()=='opc'
  result['events'].append('Chinese round trip restored captions without changing OPC')
  w.forcefield_combo.setCurrentText('charmm27');assert w.water_combo.findText('opc')<0
  result['events'].append('Unsupported OPC/force-field pair is not offered')
 except Exception:result['errors'].append(traceback.format_exc())
 (out/'result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));print(json.dumps(result,ensure_ascii=False),flush=True)
 w.close();app.quit()
QTimer.singleShot(4000,run);sys.exit(app.exec())
