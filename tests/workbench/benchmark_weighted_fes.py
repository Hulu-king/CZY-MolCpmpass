"""Current native estimator vs PLUMED and the exact declared model at three seeds."""
import argparse,json,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
import numpy as np
from czy_workbench.weighted_fes import from_colvar
result=dict(checks=[],replicas=[],errors=[],protocol=dict(plumed_agreement_rms_kbt=.03,exact_model_rms_kbt=.5,exact_model_max_error_kbt=1.,comparison_region_exact_free_energy_kbt=5,grid=[-2,2,201],bandwidth=.06,discard_time=200,scope='Same scalar CV, explicit dimensionless REWEIGHT_METAD log weights, known two-dimensional mathematical model. No biological free-energy acceptance inferred.'))
(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n')
try:
    for seed in [17389,28183,40751]:
        source=ROOT/'exports/research_continuation_20261104/plumed-landscape-grid'/str(seed);r=from_colvar(source/'COLVAR',cv_field='d.x',weight_field='rw',start=200,lower=-2,upper=2,points=201,bandwidth=.06,kbt=1.,periodic=False,blocks=5,cv_unit='reduced length',energy_unit='kBT',time_unit='reduced time');(out/(str(seed)+'.json')).write_text(json.dumps(r,indent=2)+'\n');x=np.array(r['grid']);f=np.array(r['free_energy']);exact=4*(x*x-1)**2+.5*x;exact-=exact.min();mask=exact<=5;error=f-exact;error-=error[mask].mean();data=np.loadtxt(source/'reweighted.dat',comments='#');other=np.interp(x,data[:,0],data[:,1]);delta=f-other;delta-=delta[mask].mean();row=dict(seed=seed,native_vs_plumed_rms=float(np.sqrt(np.mean(delta[mask]**2))),exact_model_rms=float(np.sqrt(np.mean(error[mask]**2))),exact_model_max=float(np.max(abs(error[mask]))),weight_ess=r['weight_effective_samples'],mass=r['grid_probability_mass']);result['replicas'].append(row);result['checks'] += [dict(name=str(seed)+' native KDE agrees with independent PLUMED histogram',passed=row['native_vs_plumed_rms']<=.03),dict(name=str(seed)+' native reweighting recovers exact marginal within declared bounds',passed=row['exact_model_rms']<=.5 and row['exact_model_max']<=1.)]
except BaseException:result['errors'].append(traceback.format_exc())
result['passed']=not result['errors'] and bool(result['checks']) and all(row['passed'] for row in result['checks']);(out/'result.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result));raise SystemExit(not result['passed'])
