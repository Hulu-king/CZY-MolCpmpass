"""Three seeded TIP3P repetitions and paired NVE time steps, CPU only."""
import argparse,json,os,re,subprocess,sys,time,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
os.environ['CZY_MOLCPMPASS_SESSION_ROOT']=str(out/'sessions')
import numpy as np
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QEventLoop,QTimer
from czy_workbench import core
from czy_workbench.standalone import create_window
from czy_workbench.quality import gromacs_method
from czy_workbench.md_diagnostics import load_energy_xvg,analyze_energy
from czy_workbench.mdp_parameters import parse
core.SETTINGS=out/'settings.json';app=QApplication([]);w,_=create_window(app,native_only=True,preferences=out/'preferences.json');wb=w.workbench;wb.notice=lambda text:None
result=dict(checks=[],commands=[],replicas=[],errors=[],scientifically_validated=False,
    scope='649 rigid TIP3P molecules; CPU PME, .9 nm real-space cutoffs with analytic LJ energy/pressure tail; 50 ps NVT + 100 ps NPT equilibration + 500 ps production per independent velocity/thermostat seed. Not protein/membrane/ligand convergence or general force-field accuracy.',
    declared_criteria=dict(temperature_mean_absolute_error_K=2,kinetic_variance_ratio_interval=[.8,1.2],density_sanity_interval_kg_m3=[950,1020],maximum_density_replicate_range_kg_m3=5,maximum_density_half_mean_difference_kg_m3=5,nve_maximum_drift_kj_mol_atom_ns=.5,nve_half_step_lower_energy_sd=True),
    references=[dict(url='https://manual.gromacs.org/2024.4/dev-manual/physical_validation.html',use='Integrator and kinetic ensemble test rationale; this runner does not implement the complete official statistical validation suite.'),dict(url='https://www.nist.gov/mml/csd/chemical-informatics-group/benchmark-results-tip3p-water',use='TIP3P model identity only. No numerical comparison to differently truncated Monte Carlo data.')])
core.atomic_json(out/'protocol.json',result)
def pump():
    loop=QEventLoop();QTimer.singleShot(30,loop.quit);loop.exec()
deadline=time.monotonic()+60
while wb.pending or len(wb.settings.results)!=9:
    pump()
    if time.monotonic()>deadline:raise TimeoutError('Environment probes')
work=out/'water';work.mkdir();w.project_path_input.setText(str(work));gmx=core.configuration()['gromacs'];environment=dict(os.environ,OMP_NUM_THREADS='2')
def check(name,value,**evidence):
    result['checks'].append(dict(name=name,passed=bool(value),**evidence));core.atomic_json(out/'progress.json',result)
def command(label,args,stdin=''):
    start=time.monotonic()
    with (out/(label+'.log')).open('x') as stream:
        run=subprocess.run([gmx,*args],cwd=work,env=environment,input=stdin,text=True,stdout=stream,stderr=subprocess.STDOUT,timeout=900)
    result['commands'].append(dict(label=label,arguments=args,stdin=stdin,returncode=run.returncode,seconds=time.monotonic()-start));core.atomic_json(out/'progress.json',result)
    if run.returncode:raise RuntimeError(label+' failed; output preserved')
def mdp(name,stage,overrides):
    values=w.default_mdp_values(stage);values.update(dict(define='',rcoulomb='.9',rvdw='.9',nstenergy='100',nstlog='10000',**overrides));values.update({'DispCorr':'EnerPres','ld-seed':str(seed),'nstcalcenergy':'10'})
    text=w.generate_mdp_text_from_values(stage,values);(work/(name+'.mdp')).write_text(text)
    if stage!='em':
        readback=parse(text);check(name+' retains explicit tail correction and random seed',readback.get('DispCorr')=='EnerPres' and readback.get('ld-seed')==str(seed))
def stage(name,source,checkpoint=None):
    arguments=['grompp','-f',name+'.mdp','-c',source,'-p','topol.top','-o',name+'.tpr','-po',name+'-processed.mdp']
    if checkpoint:arguments+=['-t',checkpoint]
    command(name+'-grompp',arguments);command(name+'-mdrun',['mdrun','-deffnm',name,'-ntmpi','1','-ntomp','2','-nb','cpu','-pme','cpu','-bonded','cpu','-update','cpu','-pin','off'])
    report=gromacs_method((work/(name+'.log')).read_text());check(name+' ends normally without explicit numerical failures',report['status']=='passed',observations=report)
def energies(name,ensemble,duration):
    command(name+'-energy',['energy','-f',name+'.edr','-o',name+'-energy.xvg'],'Potential\nKinetic-En.\nTotal-Energy\nTemperature\nPressure\nVolume\nDensity\n0\n')
    data=load_energy_xvg(work/(name+'-energy.xvg'));log=(out/(name+'-grompp.log')).read_text();match=re.search(r'Number of degrees of freedom.*?is\s+([0-9.]+)',log);dof=float(match[1]) if match else None
    if not dof:raise ValueError('GROMACS did not provide temperature degrees of freedom')
    report=analyze_energy(data,ensemble=ensemble,atom_count=atoms,degrees_of_freedom=dof,expected_duration_ps=duration,drift_limit_kj_mol_atom_ns=.5 if ensemble=='NVE' else None,target_temperature_K=300.)
    core.atomic_json(out/(name+'-diagnostics.json'),report);check(name+' duration, DOF and configured conservation criteria',report['configured_checks_passed'],drift=report['drift'])
    return data,report,dof
try:
    command('version',['--version']);(work/'topol.top').write_text('#include "amber99sb-ildn.ff/forcefield.itp"\n#include "amber99sb-ildn.ff/tip3p.itp"\n\n[ system ]\nTIP3P ensemble verification\n\n[ molecules ]\n')
    command('solvate',['solvate','-cs','spc216.gro','-box','2.7','2.7','2.7','-o','solv.gro','-p','topol.top']);atoms=int((work/'solv.gro').read_text().splitlines()[1]);seed=17389
    mdp('em','em',{'nsteps':'2000','emtol':'1000'});stage('em','solv.gro')
    base={'tc-grps':'System','tau-t':'.1','ref-t':'300','dt':'.001','nstxout-compressed':'5000'}
    for replica,seed in enumerate((17389,28183,40751),1):
        prefix='r'+str(replica);mdp(prefix+'-nvt','nvt',dict(base,**{'nsteps':'50000','gen-seed':str(seed)}));stage(prefix+'-nvt','em.gro')
        mdp(prefix+'-npt','npt',dict(base,**{'nsteps':'100000'}));stage(prefix+'-npt',prefix+'-nvt.gro',prefix+'-nvt.cpt')
        name=prefix+'-production';mdp(name,'md',dict(base,**{'nsteps':'500000'}));stage(name,prefix+'-npt.gro',prefix+'-npt.cpt');data,report,dof=energies(name,'NPT',500.)
        fields={key:np.asarray(value)[1:] for key,value in data['fields'].items()};density=fields['density'];temperature=fields['temperature'];kinetic=fields['kinetic'];expected_variance=.5*dof*(.00831446261815324*300.)**2
        variance_ratio=float(kinetic.var(ddof=1)/expected_variance);blocks={key:np.asarray([block.mean() for block in np.array_split(fields[key],10)]) for key in ('density','temperature','pressure')}
        row=dict(seed=seed,degrees_of_freedom=dof,temperature_K=float(temperature.mean()),kinetic_variance_ratio=variance_ratio,density_kg_m3=float(density.mean()),density_half_difference_kg_m3=float(abs(density[:len(density)//2].mean()-density[len(density)//2:].mean())),block_means_50ps={key:values.tolist() for key,values in blocks.items()},block_sem={key:float(values.std(ddof=1)/np.sqrt(len(values))) for key,values in blocks.items()},block_independence_assumed_not_proven=True)
        result['replicas'].append(row)
        check(name+' canonical kinetic mean/variance within declared finite-sample bounds',abs(row['temperature_K']-300.)<=2 and .8<=variance_ratio<=1.2,observed=row)
        check(name+' density sanity and time-split agreement',950<=row['density_kg_m3']<=1020 and row['density_half_difference_kg_m3']<=5)
    densities=[r['density_kg_m3'] for r in result['replicas']];check('independent seeds agree on density to declared 5 kg/m3 bound',max(densities)-min(densities)<=5,range_kg_m3=max(densities)-min(densities))
    paired=[]
    for name,dt,steps in [('nve','.001','100000'),('nve-half','.0005','200000')]:
        mdp(name,'md',dict(base,**{'dt':dt,'nsteps':steps,'tcoupl':'no','pcoupl':'no','tau-t':'','tc-grps':'','ref-t':'','tau-p':'','ref-p':'','pcoupltype':'','compressibility':''}));stage(name,'r1-production.gro','r1-production.cpt');data,report,dof=energies(name,'NVE',100.);paired.append(dict(dt_ps=float(dt),energy_sd_kj_mol=float(np.std(data['fields']['total'],ddof=1)),drift=report['drift']))
    result['nve_pair']=paired;check('halved time step reduces energy fluctuations in paired 100 ps NVE',paired[1]['energy_sd_kj_mol']<paired[0]['energy_sd_kj_mol'])
    command('trajectory-check',['check','-f','r1-production.xtc']);result['atom_count']=atoms;result['gromacs_program_sha256']=core.sha256(gmx);result['mdp_generator_sha256']=core.sha256(ROOT/'CZY_MolCpmpass.py')
except BaseException:result['errors'].append(traceback.format_exc())
finally:
    result['passed']=not result['errors'] and bool(result['checks']) and all(c['passed'] for c in result['checks']);core.atomic_json(out/'result.json',result);wb.structure.history.mark_saved();w.close();app.processEvents()
print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors'])));raise SystemExit(not result['passed'])
