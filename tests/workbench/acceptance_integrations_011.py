"""Read-only compatibility checks with isolated sessions and UI fixtures."""
from pathlib import Path
import os,sys,json,time,tempfile,subprocess,traceback
R=Path(__file__).resolve().parents[2];sys.path.insert(0,str(R))
from czy_workbench import core
from czy_workbench.standalone import create_window
from PySide6.QtWidgets import QApplication,QLabel
from PySide6.QtCore import QEventLoop,QTimer
out=R/'exports/closure_011/integrations_final';out.mkdir(exist_ok=False);results={'checks':[],'errors':[]}
def check(name,value):
 assert value,name;results['checks'].append(name)
try:
 # Fresh process starts outside MolCpmpass with no PYTHONPATH, as an old AIDD
 # entry loading the single authoritative shared file by path would do.
 provider=Path.home()/'.local/opt/czy-aidd-internal-0.33-dev11/app/czy_aidd'
 code="""from pathlib import Path
import importlib.util,tempfile,sys
from PySide6.QtWidgets import QApplication
app=QApplication([])
with tempfile.TemporaryDirectory() as d:
 for label,name,klass in [('prep','molecular_workbench.py','MolecularWorkbench'),('report','result_report.py','ResultReportDialog')]:
  spec=importlib.util.spec_from_file_location('legacy_'+label,Path(sys.argv[1])/'ui'/name);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);dialog=getattr(module,klass)(d);assert dialog.windowTitle();dialog.close()
print('direct legacy shared entries accepted')
"""
 env=dict(os.environ,QT_QPA_PLATFORM='offscreen');env.pop('PYTHONPATH',None)
 p=subprocess.run([sys.executable,'-I','-c',code,str(provider)],cwd=out,env=env,capture_output=True,text=True,timeout=30);(out/'direct_entries.log').write_text(p.stdout+p.stderr)
 check('fresh legacy AIDD imports preparation and report without a preset MolCpmpass Python path',p.returncode==0)
 app=QApplication([]);os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
 dummy=out/'incompatible_provider/services';dummy.mkdir(parents=True);bridge=dummy/'gromacs_view_bridge.py';bridge.write_text("raise RuntimeError('incompatible provider must not execute')\n")
 core.atomic_json(dummy/'gromacs_view_interface.json',{'schema_version':1,'interface_id':'czy.native.bridge','major':99,'minor':0,'bridge_sha256':core.sha256(bridge)})
 os.environ['CZY_MOLCPMPASS_PROVIDER']=str(dummy.parent)
 w,m=create_window(app,str(out/'project'),preferences=out/'preferences.json');w.show()
 end=time.monotonic()+60
 while w.workbench.pending and time.monotonic()<end:
  loop=QEventLoop();QTimer.singleShot(20,loop.quit);loop.exec()
 check('incompatible optional interface falls back before executing provider code',w.molcpmpass_integration['mode']=='native' and 'provider_warning' in w.molcpmpass_integration)
 check('optional component failure has persistent visible notice',bool(w.findChild(QLabel,'integration_warning')))
 w.grab().save(str(out/'incompatible_component_notice.png'));w.close();app.processEvents()
 # Old extension keys are migrated by the native path while the frozen
 # bridge's fixed constructor remains unchanged.
 project=out/'legacy_project';project.mkdir();config=project/'project_config.json';config.write_text(json.dumps({'project_path':str(project),'workflow_dt_ps':'0.001','plugin_extension':{'k':2}}));before=core.sha256(config)
 os.environ.pop('CZY_MOLCPMPASS_NATIVE_ONLY',None);os.environ['CZY_MOLCPMPASS_PROVIDER']=str(provider)
 w,m=create_window(app,str(project),preferences=out/'preferences2.json');w.show()
 end=time.monotonic()+60
 while w.workbench.pending and time.monotonic()<end:
  loop=QEventLoop();QTimer.singleShot(20,loop.quit);loop.exec()
 check('legacy extension configuration uses lossless native migration with explicit notice',w.molcpmpass_integration['mode']=='native' and w.project_config_extensions['plugin_extension']=={'k':2} and w.collect_config().workflow_dt_ps=='0.001')
 check('legacy source configuration remains unchanged during optional-provider fallback',core.sha256(config)==before)
 w.close();app.processEvents()
except BaseException:results['errors'].append(traceback.format_exc())
finally:core.atomic_json(out/'result.json',results);print(json.dumps(results,ensure_ascii=False))
raise SystemExit(bool(results['errors']))
