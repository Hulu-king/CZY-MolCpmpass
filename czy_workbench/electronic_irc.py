"""Analytic saddle Hessian gate followed by two explicit mass-weighted IRC branches."""
import copy,json,os,shutil
from pathlib import Path

def execute_irc(request):
    import numpy as np
    from pyscf.data import nist
    try:
        from .electronic_backend import execute
        from .electronic_options import normalize_options
        from .irc import trace_downhill
    except ImportError:
        from electronic_backend import execute
        from electronic_options import normalize_options
        from irc import trace_downhill
    options=normalize_options(request['settings'],len(request['atoms']))['irc'];root=Path.cwd()
    if request.get('frozen_indices') or request['settings'].get('internal_constraints'):raise ValueError('当前完整质量加权 IRC 路线不混用冻结或内坐标约束')
    payload=copy.deepcopy(request);payload['settings']['task']='freq';payload['settings'].pop('neb',None);payload['settings'].pop('scan',None);payload['settings'].pop('irc',None)
    directory=root/'saddle_check';directory.mkdir(exist_ok=False)
    try:
        os.chdir(directory);saddle=execute(payload);(directory/'electronic_result.json').write_text(json.dumps(saddle,ensure_ascii=False,indent=2))
    finally:os.chdir(root)
    negatives=[m for m in saddle['normal_modes'] if m['frequency_cm1']<0]
    if saddle.get('scf_stability') is not None and not saddle['scf_stability']['requested_checks_passed']:raise ValueError('鞍点电子参考态的稳定性检查未通过，未沿该参考态跟踪 IRC')
    if not saddle['stationary_geometry'] or len(negatives)!=1 or negatives[0]['frequency_cm1']>=-20.:
        raise ValueError('IRC 起点需要完整梯度收敛且恰好一个明确虚频（< -20 cm⁻¹）；Hessian 结果保留在 saddle_check')
    coords=np.asarray([[a[k] for k in ('x','y','z')] for a in saddle['atoms']]);mode=np.asarray(negatives[0]['displacements']);branches=[]
    def save():
        report=dict(method='Mass-weighted Cartesian steepest descent; normalized-gradient midpoint with monotonic backtracking',
            saddle_frequency_cm1=negatives[0]['frequency_cm1'],saddle_stationary=True,settings=options,branches=branches,
            complete=len(branches)==2 and all(b.get('converged') for b in branches),
            scope='Finite-step IRC approximation on the declared electronic surface; step refinement and independent endpoint/chemical-identity review remain required. Not reaction dynamics or activation free energy.')
        (root/'irc.json').write_text(json.dumps(report,ensure_ascii=False,indent=2));return report
    for sign,label in [(1,'forward'),(-1,'backward')]:
        directory=root/('irc_'+label);directory.mkdir(exist_ok=False);single=copy.deepcopy(payload);single['settings']['task']='sp'
        try:os.chdir(directory);context=execute(single,evaluator_only=True)
        finally:os.chdir(root)
        masses=context['masses_amu'];potential=context['potential']
        def evaluate(positions):
            key=tuple(np.asarray(positions).ravel());return potential.CalcEnergy(key),np.asarray(potential.CalcGrad(key)).reshape((-1,3))
        branch=dict(direction=label,sign=sign,converged=False,points=[]);branches.append(branch)
        def progress(row):
            branch['points'].append(row);save();print(json.dumps(dict(progress='irc',direction=label,step=row['step'],energy_hartree=row['energy_hartree'])),flush=True)
        traced=trace_downhill(coords,mode,masses,evaluate,sign=sign,step=options['step_sqrt_amu_angstrom'],initial_displacement=options['initial_displacement_sqrt_amu_angstrom'],max_steps=options['steps'],
            gradient_tolerance=options['gradient_tolerance_hartree_per_bohr']/nist.BOHR,callback=progress)
        branch.update(traced,masses_amu=list(map(float,masses)));save()
        with (directory/'trajectory.xyz').open('x') as stream:
            for point in branch['points']:
                stream.write(str(len(coords))+'\nIRC '+label+f" step {point['step']}; energy {point['energy_hartree']} hartree; angstrom\n"+'\n'.join(a['element']+' '+' '.join(f'{v:.12f}' for v in p) for a,p in zip(saddle['atoms'],point['coordinates_angstrom']))+'\n')
    report=save()
    for name in ['pyscf.log','wavefunction.chk','wavefunction.molden','hessian.npy','optimized.xyz','methods.json']:shutil.copy2(root/'saddle_check'/name,root/name)
    result=copy.deepcopy(saddle);result.update(calculation=request['settings'],optimized=False,irc=report,scientific_scope=report['scope'])
    methods=json.loads((root/'methods.json').read_text());methods.update(task='irc',irc=options,saddle_frequency_cm1=report['saddle_frequency_cm1'],branches_complete=report['complete']);(root/'methods.json').write_text(json.dumps(methods,ensure_ascii=False,indent=2))
    return result
