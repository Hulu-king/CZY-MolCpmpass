"""Real-dialog acceptance for the six-layer inventory and editable CSV export."""
from pathlib import Path
import sys,os,time,json,csv,traceback
R=Path(__file__).resolve().parents[2];sys.path.insert(0,str(R))
from czy_workbench import core
from czy_workbench.capabilities import load_matrix,show_matrix
from czy_workbench.standalone import create_window
from PySide6.QtWidgets import QApplication,QDialog,QPushButton,QFileDialog
from PySide6.QtCore import QEventLoop,QTimer
from unittest.mock import patch
out=R/'exports/closure_011/matrix_final';out.mkdir(exist_ok=False);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
app=QApplication([]);w,m=create_window(app,str(out/'project'),native_only=True,preferences=out/'preferences.json');w.show();wb=w.workbench;results={'checks':[],'errors':[]};notices=[];wb.notice=notices.append
try:
 end=time.monotonic()+60
 while wb.pending and time.monotonic()<end:
  loop=QEventLoop();QTimer.singleShot(20,loop.quit);loop.exec()
 value=load_matrix();assert len(value['features'])==30;assert all(len(v['validation'])==6 for v in value['features']);results['checks'].append('30 features expose all six independently recorded validation levels')
 errors=[]
 def inspect():
  try:
   dialog=next(d for d in app.topLevelWidgets() if isinstance(d,QDialog) and d.windowTitle()=='逐功能六层验证矩阵')
   dialog.grab().save(str(out/'matrix_dialog.png'))
   with patch.object(QFileDialog,'getSaveFileName',return_value=(str(out/'matrix_export.csv'),'CSV')):
    button=next(b for b in dialog.findChildren(QPushButton) if b.text()=='导出可编辑 CSV');button.click()
   dialog.accept()
  except BaseException:errors.append(traceback.format_exc());app.activeModalWidget().reject()
 QTimer.singleShot(200,inspect);show_matrix(wb);assert not errors and not notices,(errors,notices)
 with (out/'matrix_export.csv').open(encoding='utf-8-sig') as stream:reader=csv.DictReader(stream);rows=list(reader);headers=reader.fieldnames
 assert len(rows)==30 and len(headers)==len(set(headers)) and all(len(json.loads(row['declared_dependencies']))>0 for row in rows)
 results['checks'].append('actual inventory dialog opens and exports all 30 editable rows without overlapping dependency columns')
 assert all(json.loads(row['scientific_applicability_validation'])['status']=='requires_project_specific_review' for row in rows)
 results['checks'].append('CSV preserves unverified scientific applicability instead of blanket completion flags')
except BaseException:results['errors'].append(traceback.format_exc())
finally:core.atomic_json(out/'result.json',results);print(json.dumps(results,ensure_ascii=False));w.close();app.processEvents()
raise SystemExit(bool(results['errors']))
