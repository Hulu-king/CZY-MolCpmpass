"""Actual isolated water GEO_OPT/MD and scientific numerical references."""
from pathlib import Path
import sys,json,traceback,subprocess,math
r=Path(__file__).resolve().parents[2];sys.path.insert(0,str(r))
from czy_workbench import core,quality,research
out=r/'exports/completion_010/methods_actual';out.mkdir(exist_ok=False)
results={'checks':[],'errors':[],'scientific_scope':'Teaching backend and numerical checks; no production convergence certification'}
def check(name,value):
    assert value,name;results['checks'].append(name)
try:
    source=(r/'packaging/workbench/examples/water_energy.inp').read_text();config=core.configuration()
    for kind,motion in [('GEO_OPT','&MOTION\n&GEO_OPT\nOPTIMIZER BFGS\nMAX_ITER 50\n&END GEO_OPT\n&END MOTION\n'),('MD','&MOTION\n&MD\nENSEMBLE NVE\nSTEPS 2\nTIMESTEP 0.25\nTEMPERATURE 100\n&END MD\n&END MOTION\n')]:
        text=source.replace('RUN_TYPE ENERGY_FORCE','RUN_TYPE '+kind)+motion
        rec=core.new_run(out, 'cp2k_'+kind.lower(),config['cp2k'],['-i','input.inp','-o','cp2k.out'],generated={'input.inp':text},threads=2)
        rec['method_request']=quality.cp2k_request(text);rec['expected_outputs']=[{'path':'cp2k.out'}]
        p=subprocess.run([rec['program'],*rec['arguments']],cwd=rec['directory'],env=core.environment(rec['program'],2),capture_output=True,text=True,timeout=180)
        (Path(rec['directory'])/'execution.log').write_text(p.stdout+p.stderr)
        final=core.finish_record(rec,p.returncode);core.atomic_json(out/(kind+'_result.json'),final)
        check('actual CP2K '+kind+' numerical completion',final['status']=='process_succeeded' and final['method_validation']['status']=='passed')
    # Independent SciPy comparison is validation of the numerical formula, not
    # confirmation that experimental/trajectory replicates satisfy assumptions.
    python=r/'runtime/preparation-env/bin/python'
    code='import scipy.stats,json;print(json.dumps([float(scipy.stats.t.ppf(.975,n)) for n in [1,2,5,30,100,1000]]))'
    ref=json.loads(subprocess.run([str(python),'-I','-c',code],capture_output=True,text=True,check=True).stdout)
    actual=[research.t_critical_95(n) for n in [1,2,5,30,100,1000]]
    core.atomic_json(out/'t_quantiles.json',{'df':[1,2,5,30,100,1000],'independent_scipy_reference':ref,'actual':actual})
    check('Student t intervals match independent SciPy references',all(math.isclose(a,b,rel_tol=1e-7) for a,b in zip(ref,actual)))
    import random
    rng=random.Random(10);x=0;rows=[]
    for i in range(20000):x=.8*x+rng.gauss(0,1);rows.append([i,x])
    diagnostics=research.correlation_diagnostics(rows,0,1);core.atomic_json(out/'correlated_series_diagnostic.json',diagnostics)
    check('serial correlation recognized on stated AR1 fixture',.7<diagnostics['lag1_autocorrelation']<.9 and diagnostics['effective_sample_count_estimate']<5000)
except BaseException:results['errors'].append(traceback.format_exc())
finally:core.atomic_json(out/'result.json',results);print(json.dumps(results,ensure_ascii=False))
raise SystemExit(bool(results['errors']))
