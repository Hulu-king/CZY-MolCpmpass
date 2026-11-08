"""Exact analytic PySCF Hessians for native local saddle refinement and final classification."""
import copy,json,os
from pathlib import Path

def execute_ts(request):
    import numpy as np
    from pyscf.data import nist
    try:
        from .electronic_backend import execute
        from .electronic_options import normalize_options
        from .saddle_optimizer import refine
    except ImportError:
        from electronic_backend import execute
        from electronic_options import normalize_options
        from saddle_optimizer import refine
    atoms=request['atoms'];settings=request['settings'];options=normalize_options(settings,len(atoms))['ts'];root=Path.cwd()
    if request.get('frozen_indices'):raise ValueError('当前完整鞍点路线不混用冻结自由度')
    payload=copy.deepcopy(request);payload['settings']['task']='sp';directory=root/'saddle_iterations';directory.mkdir(exist_ok=False)
    try:os.chdir(directory);context=execute(payload,evaluator_only=True)
    finally:os.chdir(root)
    scanner=context['scanner'];potential=context['potential']
    if scanner.mol.nao_nr()>150:raise ValueError('当前逐步解析 Hessian 鞍点路线限 150 基函数')
    def evaluate(coordinates):
        xyz=np.asarray(coordinates)*nist.BOHR;key=tuple(xyz.ravel());energy=potential.CalcEnergy(key);gradient=np.asarray(potential.CalcGrad(key))*nist.BOHR;mf=scanner.base
        try:from .electronic_stability import analyze
        except ImportError:from electronic_stability import analyze
        stability=analyze(mf,context['options']['stability'])
        with (directory/'stability-checks.jsonl').open('a') as stream:stream.write(json.dumps(stability,ensure_ascii=False,allow_nan=False)+'\n')
        if not stability['requested_checks_passed']:raise ValueError('鞍点迭代的电子参考态稳定性检查未通过；已停止几何步进并保留日志')
        h=mf.Hessian().kernel();h=np.asarray(h).transpose(0,2,1,3).reshape((len(atoms)*3,len(atoms)*3));asymmetry=float(np.max(abs(h-h.T)))
        with (directory/'hessian-quality.jsonl').open('a') as stream:stream.write(json.dumps(dict(energy_hartree=energy,maximum_raw_antisymmetry_hartree_bohr2=asymmetry,maximum_allowed=1e-4,step_matrix='Arithmetic symmetric part of the finite-grid analytic Hessian'),allow_nan=False)+'\n')
        if not np.isfinite(h).all() or asymmetry>1e-4:raise ValueError('解析 Hessian 非有限或反对称残差超过 1e-4 Eh/Bohr²；未继续步进')
        return energy,gradient,(h+h.T)/2
    def progress(report):
        (root/'saddle_optimization.json').write_text(json.dumps(report,ensure_ascii=False,allow_nan=False,indent=2)+'\n');print(json.dumps(dict(progress='saddle',iteration=report['trajectory'][-1]['iteration'],max_gradient_hartree_bohr=report['max_gradient_hartree_bohr'])),flush=True)
    initial=np.array([[atom[k] for k in ['x','y','z']] for atom in atoms])/nist.BOHR;report=refine(initial,evaluate,callback=progress,**options);(root/'saddle_optimization.json').write_text(json.dumps(report,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
    if not report['converged']:raise ValueError('局部鞍点优化未通过收敛条件：'+report['termination']+'；未认定为过渡态')
    final=copy.deepcopy(request);final['settings']['task']='freq';final['atoms']=[dict(atom,**{key:float(point[j]*nist.BOHR) for j,key in enumerate(['x','y','z'])}) for atom,point in zip(atoms,report['coordinates_bohr'])];result=execute(final);negatives=[frequency for frequency in result['frequencies'] if frequency<0]
    verified=result['stationary_geometry'] and result['scf_stability']['requested_checks_passed'] and len(negatives)==1 and negatives[0]<-20 and all(frequency>20 for frequency in result['frequencies'] if frequency>=0);report.update(final_hessian_first_order_verified=bool(verified),final_frequencies_cm1=result['frequencies']);(root/'saddle_optimization.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    if not verified:raise ValueError('末态未通过恰好一个明确虚频及其余正频率检查；不认定为一阶鞍点')
    result.update(calculation=settings,optimized=False,saddle_optimization=report,scientific_scope=report['scope']);methods=json.loads((root/'methods.json').read_text());methods.update(task='ts',saddle_optimization=report,original_coordinates_angstrom=[[atom[k] for k in ['x','y','z']] for atom in atoms]);(root/'methods.json').write_text(json.dumps(methods,ensure_ascii=False,indent=2)+'\n');return result
