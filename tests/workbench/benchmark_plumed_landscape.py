"""Actual seeded WT-METAD and reweighted FES versus a declared exact marginal."""
import argparse,json,os,subprocess,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--steps',type=int,default=1000000);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
import numpy as np
from czy_workbench import core
program=core.configuration()['plumed'];env=core.environment(program,1);result=dict(checks=[],commands=[],replicas=[],errors=[],scientifically_validated=False,protocol=dict(seeds=[17389,28183,40751],nsteps=a.steps,time_step=.002,dimension=2,kbt=1,natural_units=True,potential='4*(x*x-1)^2+0.5*x+0.5*y*y',exact_marginal_fes='4*(x*x-1)^2+0.5*x + arbitrary constant',discard_time=200,metad=dict(sigma=.12,height=.15,pace=100,biasfactor=10),histogram_bandwidth=.06,evaluation_max_exact_fes=5,reweighted_rms_limit_kbt=.5,reweighted_max_limit_kbt=1.,sum_hills_rms_limit_kbt=.8,reference_scope='Analytically specified model; independent exact mathematical benchmark, not a biological free energy or experimental chemistry model.'),references=['https://www.plumed.org/doc-v2.10/user-doc/html/pesmd.html','https://www.plumed.org/doc-v2.10/user-doc/html/_m_e_t_a_d.html','https://www.plumed.org/doc-v2.10/user-doc/html/_r_e_w_e_i_g_h_t__m_e_t_a_d.html'])
core.atomic_json(out/'protocol.json',result)
def command(directory,label,args,stdin=''):
    start=time.monotonic()
    with (directory/(label+'.log')).open('x') as log:r=subprocess.run([program,*args],cwd=directory,env=env,input=stdin,text=True,stdout=log,stderr=subprocess.STDOUT,timeout=900)
    result['commands'].append(dict(label=directory.name+'/'+label,arguments=args,returncode=r.returncode,seconds=time.monotonic()-start));core.atomic_json(out/'progress.json',result)
    if r.returncode:raise RuntimeError(label+' failed; original log retained')
def compare(path):
    rows=[]
    for line in path.read_text().splitlines():
        if line.strip() and not line.startswith(('#','@')):rows.append([float(v) for v in line.split()])
    data=np.array(rows);x=data[:,0];observed=data[:,1];exact=4*(x*x-1)**2+.5*x;exact-=exact.min();region=exact<=5;finite=region&np.isfinite(observed)
    if len(x)!=len(set(x)):raise ValueError('Repeated grid blocks are not a single final FES')
    if not finite.any():raise ValueError('No finite FES points in the declared region')
    offset=float(np.mean(observed[finite]-exact[finite]));error=observed-exact-offset
    return dict(points=int(region.sum()),finite_points=int(finite.sum()),coverage=float(finite.sum()/region.sum()),rms_kbt=float(np.sqrt(np.mean(error[finite]**2))),maximum_absolute_error_kbt=float(np.max(abs(error[finite]))),offset_removed=offset,x=x[finite].tolist(),error_kbt=error[finite].tolist(),source_sha256=core.sha256(path))
try:
    for seed in result['protocol']['seeds']:
        directory=out/str(seed);directory.mkdir();driver=f'temperature 1\ntstep 0.002\nfriction 1\ndimension 2\nnstep {a.steps}\nipos -1 0\nidum {seed}\nperiodic true\nmin -100 -100\nmax 100 100\n';(directory/'input').write_text(driver)
        (directory/'plumed.dat').write_text('''UNITS NATURAL
d: DISTANCE ATOMS=1,2 COMPONENTS NOPBC
u: CUSTOM ARG=d.x,d.y FUNC=4*(x*x-1)^2+0.5*x+0.5*y*y PERIODIC=NO
physical: BIASVALUE ARG=u
m: METAD ARG=d.x SIGMA=0.12 HEIGHT=0.15 PACE=100 BIASFACTOR=10 TEMP=1 GRID_MIN=-2 GRID_MAX=2 GRID_BIN=200 CALC_RCT
rw: REWEIGHT_METAD TEMP=1
PRINT ARG=d.x,d.y,u,m.bias,m.rbias,rw STRIDE=10 FILE=COLVAR FMT=%20.12f
h: HISTOGRAM ARG=d.x GRID_MIN=-2 GRID_MAX=2 GRID_BIN=200 BANDWIDTH=0.06 LOGWEIGHTS=rw NORMALIZATION=true STRIDE=10 UPDATE_FROM=200
f: CONVERT_TO_FES ARG=h TEMP=1
DUMPGRID GRID=f FILE=reweighted.dat STRIDE=FINAL_STRIDE
'''.replace('FINAL_STRIDE',str(a.steps)));command(directory,'pesmd',['pesmd'],driver);command(directory,'sum-hills',['sum_hills','--hills','HILLS','--outfile','hills-fes.dat','--min','-2','--max','2','--bin','200','--mintozero'])
        reweighted=compare(directory/'reweighted.dat');hills=compare(directory/'hills-fes.dat');row=dict(seed=seed,reweighted=reweighted,sum_hills=hills);result['replicas'].append(row)
        for name,passed in [('reweighted exact marginal coverage and declared errors',reweighted['coverage']==1 and reweighted['rms_kbt']<=.5 and reweighted['maximum_absolute_error_kbt']<=1.),('sum_hills exact marginal declared RMS',hills['coverage']==1 and hills['rms_kbt']<=.8)]:result['checks'].append(dict(name=str(seed)+' '+name,passed=bool(passed)))
        core.atomic_json(out/'progress.json',result)
    result['program_sha256']=core.sha256(program)
except BaseException:result['errors'].append(traceback.format_exc())
result['passed']=not result['errors'] and bool(result['checks']) and all(row['passed'] for row in result['checks']);core.atomic_json(out/'result.json',result);print(json.dumps(dict(passed=result['passed'],checks=result['checks'],errors=result['errors'])));raise SystemExit(not result['passed'])
