"""Read both existing EDR sets using one double-precision exporter; no dynamics rerun."""
import json,subprocess,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from czy_workbench import core
from czy_workbench.md_diagnostics import load_energy_xvg
from czy_workbench.mdp_parameters import parse
OUT=ROOT/'exports/research_acceptance_20261104/md-precision-comparison'
def main():
    OUT.mkdir(exist_ok=False);program=ROOT/'runtime/gromacs-qmmm/bin/gmx_mpi_d';environment=core.environment(str(program),2);rows=[];sources=[];conditions=[]
    for label in ['md-time-step-strict','md-time-step-double']:
        source=OUT.parent/label;record=json.loads((source/'result.json').read_text());assert not record['errors'];candidate=[]
        for row in record['rows']:
            dt=row['dt_ps'];name='step-'+str(dt);target=OUT/(label+'-'+name+'.xvg');edr=source/(name+'.edr');argv=[str(program),'energy','-f',str(edr),'-o',str(target),'-dp']
            with (OUT/(label+'-'+name+'.log')).open('x') as log:p=subprocess.run(argv,cwd=OUT,env=environment,input='Total-Energy\nTemperature\n0\n',text=True,stdout=log,stderr=subprocess.STDOUT,timeout=30)
            assert p.returncode==0;data=load_energy_xvg(target);x=np.asarray(data['time_ps']);y=np.asarray(data['fields']['total']);slope=float(np.dot(x-x.mean(),y-y.mean())/np.dot(x-x.mean(),x-x.mean()));atoms=int((source/'r1-production.gro').read_text().splitlines()[1]);candidate.append(dict(dt_ps=dt,energy_sd_kj_mol=float(y.std(ddof=1)),drift_kj_mol_atom_ns=slope*1000/atoms,edr_sha256=core.sha256(edr),extracted_xvg_sha256=data['sha256']))
        ratios=[a['energy_sd_kj_mol']/b['energy_sd_kj_mol'] for a,b in zip(candidate,candidate[1:])];rows.append(dict(label=label,points=candidate,raw_sd_ratios=ratios,declared_quadratic_bounds=[2.8,5.2],quadratic_gate_passed=all(2.8<=ratio<=5.2 for ratio in ratios),finest_drift_gate_passed=abs(candidate[-1]['drift_kj_mol_atom_ns'])<=.02));sources.append(dict(path=str((source/'result.json').relative_to(ROOT)),sha256=core.sha256(source/'result.json')))
    for dt in [.002,.001,.0005]:
        first=OUT.parent/'md-time-step-strict'/('step-'+str(dt)+'.mdp');second=OUT.parent/'md-time-step-double'/('step-'+str(dt)+'.mdp');conditions.append(dict(dt_ps=dt,generated_mdp_parameters_identical=parse(first.read_text())==parse(second.read_text())))
    same_initial=all(core.sha256(OUT.parent/'md-time-step-strict'/name)==core.sha256(OUT.parent/'md-time-step-double'/name) for name in ['topol.top','r1-production.gro','r1-production.cpt']);assert same_initial and all(row['generated_mdp_parameters_identical'] for row in conditions)
    result=dict(comparison_completed=True,rows=rows,conditions=conditions,same_initial_topology_coordinates_velocities_box=same_initial,exporter=dict(path=str(program),sha256=core.sha256(program),double_precision_output=True),sources=sources,all_md_scientifically_accepted=False,scope='Same generated physical inputs and initial state; both EDR sets extracted with the same existing double binary and -dp. Installed builds also differ in compiler, FFT library and MPI implementation; this is a build/precision comparison, not a proof of precision as the sole cause. No MD rerun, no CP2K quantum invocation and no source EDR altered.')
    (OUT/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
