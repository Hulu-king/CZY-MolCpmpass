"""Explicit stricter NVE controls; preserve a failed quadratic scaling test."""
import argparse,json,os,shutil,subprocess,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--gromacs',default=str(ROOT/'runtime/gromacs/bin/gmx'));a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
import numpy as np
from czy_workbench import core
from czy_workbench.md_diagnostics import load_energy_xvg
from czy_workbench.mdp_parameters import parse,merge,render
source=ROOT/'exports/research_acceptance_20261104/md-ensembles/water';gmx=Path(a.gromacs).resolve();rows=[]
result=dict(checks=[],commands=[],errors=[],rows=rows,scientifically_validated=False,protocol=dict(duration_ps=100,time_steps_ps=[.002,.001,.0005],same_initial_positions_velocities_box=True,manual_neighbor_radius_nm=1.2,nstlist=10,ewald_rtol=1e-8,fourierspacing_nm=.08,pme_order=6,quadratic_sd_ratio_bounds=[2.8,5.2],finest_drift_limit_kj_mol_atom_ns=.02,scope='Numerical TIP3P NVE sensitivity, fixed manual neighbor radius and tighter PME in the installed engine precision. No thermostat, force-field refit or experimental validation.'),reference='https://manual.gromacs.org/2024.4/dev-manual/physical_validation.html')
core.atomic_json(out/'protocol.json',result)
for name in ['topol.top','r1-production.gro','r1-production.cpt']:shutil.copy2(source/name,out/name)
result['source_files']=[dict(path=str(source/name),sha256=core.sha256(source/name)) for name in ['topol.top','r1-production.gro','r1-production.cpt','nve.mdp']]
base=parse((source/'nve.mdp').read_text());env=core.environment(str(gmx),2);env['GMXLIB']=str(ROOT/'runtime/gromacs/share/gromacs/top');atoms=int((source/'r1-production.gro').read_text().splitlines()[1])
result['engine']=dict(path=str(gmx),sha256=core.sha256(gmx),topology_library=env['GMXLIB'])
def command(label,args,stdin=''):
    started=time.monotonic()
    with (out/(label+'.log')).open('x') as log:r=subprocess.run([str(gmx),*args],cwd=out,env=env,input=stdin,text=True,stdout=log,stderr=subprocess.STDOUT,timeout=900)
    result['commands'].append(dict(label=label,arguments=args,stdin=stdin,returncode=r.returncode,seconds=time.monotonic()-started));core.atomic_json(out/'progress.json',result)
    if r.returncode:raise RuntimeError(label+' failed; exact logs preserved')
try:
    command('version',['--version'])
    external_mpi='MPI library:         thread_mpi' not in (out/'version.log').read_text()
    for dt in result['protocol']['time_steps_ps']:
        name='step-'+str(dt);values=merge(base,{'dt':str(dt),'nsteps':str(round(100/dt)),'nstenergy':str(round(.05/dt)),'nstcalcenergy':'1','nstxout-compressed':'0','nstlog':'50000','verlet-buffer-tolerance':'-1','rlist':'1.2','nstlist':'10','ewald-rtol':'1e-8','fourierspacing':'.08','pme-order':'6'})
        (out/(name+'.mdp')).write_text(render('md',values,{'md':[]}));command(name+'-grompp',['grompp','-f',name+'.mdp','-c','r1-production.gro','-t','r1-production.cpt','-p','topol.top','-o',name+'.tpr','-po',name+'-processed.mdp']);command(name+'-mdrun',['mdrun','-deffnm',name]+([] if external_mpi else ['-ntmpi','1'])+['-ntomp','2','-nb','cpu','-pme','cpu','-bonded','cpu','-update','cpu','-pin','off']);command(name+'-energy',['energy','-f',name+'.edr','-o',name+'-energy.xvg','-dp'],'Total-Energy\nTemperature\n0\n')
        data=load_energy_xvg(out/(name+'-energy.xvg'));x=np.asarray(data['time_ps']);y=np.asarray(data['fields']['total']);slope=float(np.dot(x-x.mean(),y-y.mean())/np.dot(x-x.mean(),x-x.mean()));residual=y-y.mean()-slope*(x-x.mean());rows.append(dict(dt_ps=dt,total_energy_sd_kj_mol=float(y.std(ddof=1)),ols_detrended_sd_kj_mol=float(residual.std(ddof=1)),slope_kj_mol_atom_ns=slope*1000/atoms,samples=len(x),duration_ps=float(x[-1]-x[0]),source_xvg_sha256=data['sha256']));core.atomic_json(out/'progress.json',result)
    ratios=[first['total_energy_sd_kj_mol']/second['total_energy_sd_kj_mol'] for first,second in zip(rows,rows[1:])];result['successive_sd_ratios']=ratios
    result['checks']=[dict(name='all three matched physical durations complete',passed=all(abs(row['duration_ps']-100)<1e-8 for row in rows)),dict(name='both raw energy SD ratios agree with dt squared within declared range',passed=all(2.8<=ratio<=5.2 for ratio in ratios),observed=ratios),dict(name='finest strict-run energy drift below declared bound',passed=abs(rows[-1]['slope_kj_mol_atom_ns'])<=.02,observed=rows[-1]['slope_kj_mol_atom_ns'])]
except BaseException:result['errors'].append(traceback.format_exc())
result['passed']=not result['errors'] and bool(result['checks']) and all(check['passed'] for check in result['checks']);core.atomic_json(out/'result.json',result);print(json.dumps(dict(passed=result['passed'],checks=result['checks'],errors=result['errors'])));raise SystemExit(not result['passed'])
