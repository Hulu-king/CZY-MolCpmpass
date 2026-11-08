"""Run GUI follow-ups sequentially; local resource ownership and active windows are exclusive."""
import json,os,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_continuation_20261104/regression-followup';OUT.mkdir(exist_ok=False);env=dict(os.environ,QTWEBENGINE_CHROMIUM_FLAGS='--no-sandbox --use-gl=angle --use-angle=swiftshader --enable-unsafe-swiftshader',QT_OPENGL='software');rows=[]
for name,file in [('saddle','acceptance_saddle.py'),('canvas','acceptance_molecular_canvas.py'),('materials','acceptance_materials.py'),('stability-fes','acceptance_stability_and_fes.py')]:
    started=time.monotonic()
    with (OUT/(name+'.log')).open('x') as stream:p=subprocess.run([str(ROOT/'venv/bin/python'),'-B',str(ROOT/'tests/workbench'/file),'--output',str(OUT/name)],cwd=ROOT,env=env,stdout=stream,stderr=subprocess.STDOUT,timeout=900)
    r=json.loads((OUT/name/'result.json').read_text());row=dict(suite=name,returncode=p.returncode,passed=p.returncode==0 and not r.get('errors') and r.get('passed',True),checks=len(r['checks']),errors=r.get('errors',[]),seconds=time.monotonic()-started);rows.append(row);(OUT/'progress.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(row),flush=True)
(OUT/'result.json').write_text(json.dumps(dict(passed=all(row['passed'] for row in rows),suites=rows),indent=2)+'\n');raise SystemExit(not all(row['passed'] for row in rows))
