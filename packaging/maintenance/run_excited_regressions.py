"""Run current post-HF and original workflow regressions sequentially with isolated outputs."""
import json,os,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_excited_20261105/regressions';OUT.mkdir(exist_ok=False)
environment=dict(os.environ,QTWEBENGINE_CHROMIUM_FLAGS='--no-sandbox --use-gl=angle --use-angle=swiftshader --enable-unsafe-swiftshader',QT_OPENGL='software');rows=[]
suites=[('unit','venv/bin/python',['-B','-m','unittest','discover','-s','tests/workbench','-p','test_*.py']),('shared','runtime/preparation-env/bin/python',['-B','-m','unittest','discover','-s','tests/shared','-p','test_*.py'])]
for name,file in [('manual','acceptance_manual_builder.py'),('desktop','acceptance_desktop_0111.py'),('canvas','acceptance_molecular_canvas.py'),('open-quantum','acceptance_open_quantum.py'),('extended-quantum','acceptance_research_extensions.py'),('validation-dialogs','acceptance_research_validation.py'),('materials','acceptance_materials.py'),('stability-fes','acceptance_stability_and_fes.py'),('scientific-properties','acceptance_scientific_properties.py'),('correlated','acceptance_correlated.py'),('saddle','acceptance_saddle.py'),('nto','acceptance_nto.py')]:suites.append((name,'venv/bin/python',['-B','tests/workbench/'+file,'--output',str(OUT/name)]))
for name,python,args in suites:
    started=time.monotonic()
    try:
        with (OUT/(name+'.log')).open('x') as stream:p=subprocess.run([str(ROOT/python),*args],cwd=ROOT,env=environment,stdout=stream,stderr=subprocess.STDOUT,timeout=900)
        row=dict(suite=name,returncode=p.returncode,seconds=time.monotonic()-started,log=str((OUT/(name+'.log')).relative_to(ROOT)))
    except subprocess.TimeoutExpired:row=dict(suite=name,returncode=None,error='Timeout; preserve outputs',seconds=time.monotonic()-started)
    if (OUT/name/'result.json').is_file():
        result=json.loads((OUT/name/'result.json').read_text());row.update(passed=result.get('passed',p.returncode==0 and not result.get('errors')),checks=len(result.get('checks',[])),errors=result.get('errors',[]))
    else:row['passed']=row['returncode']==0
    rows.append(row);(OUT/'progress.json').write_text(json.dumps(rows,indent=2));print(json.dumps(row),flush=True)
(OUT/'result.json').write_text(json.dumps(dict(passed=all(r['passed'] and r['returncode']==0 for r in rows),suites=rows),indent=2)+'\n')
raise SystemExit(not all(r['passed'] and r['returncode']==0 for r in rows))
