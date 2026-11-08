"""Isolated v0.9.0 UI/real-backend acceptance. Never imports production projects."""
import argparse,json,os,sys,tempfile,time,traceback,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from czy_workbench import core
parser=argparse.ArgumentParser();parser.add_argument('--native',action='store_true');parser.add_argument('--output',required=True);parser.add_argument('--backend',action='store_true');args=parser.parse_args()
out=Path(args.output);out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from PySide6.QtCore import QTimer, QProcess
from czy_workbench.standalone import create_window
from czy_workbench import records
from czy_workbench.research_ui import export_report
app=QApplication([]);print('constructing',flush=True);window,module=create_window(app,str(out/'project'),args.native,str(out/'preferences.json'));window.resize(1360,900);window.show()
print('window constructed',flush=True)
result={'mode':window.molcpmpass_integration,'checks':[],'errors':[]};wb=window.workbench

def wait_until(test,timeout=60):
    deadline=time.monotonic()+timeout
    while time.monotonic()<deadline:
        from PySide6.QtCore import QEventLoop
        loop=QEventLoop();QTimer.singleShot(40,loop.quit);loop.exec()
        (out/'progress.json').write_text(json.dumps({'pending':len(wb.pending),'probes':len(wb.settings.results),'status':wb.status.text(),'checks':result['checks']}))
        if test():return
    raise TimeoutError('Acceptance timed out')

def check(name,condition):
    assert condition,name;result['checks'].append(name)

try:
    wb.settings.refresh()
    wait_until(lambda:bool(wb.settings.results) and not wb.pending)
    check('all backend probes ready',all(r['ready'] for r in wb.settings.results))
    for key in ['overview','legacy:0','legacy:1','legacy:2','legacy:3','legacy:4','legacy:5','structure','qmmm','plumed','tasks','settings','chemistry','statistics']:
        wb.navigate(key);QTest.qWait(100);window.grab().save(str(out/(key.replace(':','_')+'.png')))
    check('old and new pages accessible',True)
    wb.chemistry.calculate();check('chemistry UI result',wb.chemistry.result['coefficients']==[1,2,1,2])
    window.presentation.set_language('en',persist=True);QTest.qWait(300);window.presentation.set_language('zh_CN',persist=True)
    check('language switching retains data',wb.chemistry.equation.text()=='Ca(OH)2 + HCl -> CaCl2 + H2O')
    from czy_workbench.core import new_run
    example=new_run(out/'project/workbench_runs','fixture',sys.executable,[],generated={'note.txt':'Synthetic engineering fixture, no scientific calculation'})
    final=core.finish_record(example,0);wb.controller.records=[final];wb.refresh_tasks();wb.history_filter.setText('nothing');check('history filtering',wb.task_table.rowCount()==0)
    wb.history_filter.clear();check('history filtering restored',wb.task_table.rowCount()==1)
    from czy_workbench.research_ui import reload_history
    reload_history(wb);check('history reloaded from disk',len(wb.controller.records)==1)
    export_report([final],out/'report.odt');check('editable ODT exported',zipfile.is_zipfile(out/'report.odt'))
    export_report([final],out/'report.html');check('HTML report exported',(out/'report.html').is_file())
    records.portable_package(final,out/'package.zip');check('portable result package exported',zipfile.is_zipfile(out/'package.zip'))
    # The native process controller is also exercised with paths containing spaces.
    job=new_run(out/'project/workbench_runs','process_test',sys.executable,['-B','-c','print("process marker")'])
    wb.controller.start(job);wait_until(lambda:not wb.controller.busy());check('argument-vector execution',wb.controller.records[-1]['status']=='process_succeeded')
    child=new_run(out/'project/workbench_runs','cancel_test',sys.executable,['-B','-c','import time;time.sleep(60)'])
    wb.controller.start(child);wait_until(lambda:wb.controller.process.state()==QProcess.Running);wb.controller.stop();wait_until(lambda:not wb.controller.busy())
    check('cancellation recorded',wb.controller.records[-1]['status']=='cancelled')
    if args.backend:
        wb.qmmm.water_example();wb.qmmm.threads.setValue(2);wb.qmmm.prepare(True)
        wait_until(lambda:not wb.controller.busy(),120)
        actual=wb.controller.records[-1]
        check('real CP2K water task succeeded',actual['kind']=='cp2k' and actual['status']=='process_succeeded' and actual['output_validation']['status']=='passed')
        check('real CP2K original inputs unchanged',actual['source_inputs_unchanged'])
        # Validate actual GROMACS/CP2K interface without creating a production trajectory.
        wb.qmmm.qmmm_example();wb.qmmm.prepare(True);wait_until(lambda:not wb.controller.busy(),120)
        actual=wb.controller.records[-1];check('real QM/MM teaching task succeeded',actual['kind']=='cp2k_qmmm' and actual['status']=='process_succeeded')
        check('QM/MM original inputs unchanged',actual['source_inputs_unchanged'])
    import shlex
    from czy_workbench.execution import ProjectLock
    local_runner=module.SequentialCommandRunner();codes=[];failures=[]
    local_runner.finished.connect(codes.append);local_runner.failed.connect(failures.append)
    local_runner.run_one(shlex.quote(sys.executable)+" -B -c "+shlex.quote("print('legacy argv check')"),str(out/'legacy project with spaces'))
    wait_until(lambda:bool(codes) or bool(failures))
    check('legacy argv execution and lock release',codes==[0] and not local_runner.current_execution_spec['legacy_shell'] and local_runner.project_lock.stream is None)
    other=ProjectLock();check('released project can be reserved',other.acquire(out/'legacy project with spaces'));other.release()
    local_runner.run_one("'broken",str(out/'legacy project with spaces'))
    check('invalid command releases lock',bool(failures) and local_runner.project_lock.stream is None)
    # Cancellation of a cooperative child that exits zero must not become success.
    codes.clear();failures.clear()
    command=shlex.quote(sys.executable)+' -B -c '+shlex.quote('import signal,time,sys;signal.signal(signal.SIGTERM,lambda a,b:sys.exit(0));print("ready",flush=True);time.sleep(60)')
    local_runner.run_one(command,str(out/'legacy project with spaces'))
    wait_until(lambda:local_runner.is_running());QTest.qWait(300);local_runner.terminate()
    wait_until(lambda:bool(codes))
    check('cancelled legacy process is not success',codes[0]!=0 and local_runner.cancelled and local_runner.project_lock.stream is None)
    check('no active process at end',not wb.controller.busy())
except Exception:
    result['debug']={'pending':len(wb.pending),'probe_count':len(wb.settings.results),'status':wb.status.text()}
    result['errors'].append(traceback.format_exc())
finally:
    if wb.controller.busy():wb.controller.stop();wait_until(lambda:not wb.controller.busy())
    wait_until(lambda:not wb.pending)
    core.atomic_json(out/'result.json',result)
    print(json.dumps(result,ensure_ascii=False),flush=True)
    window.close();app.processEvents()
raise SystemExit(bool(result['errors']))
