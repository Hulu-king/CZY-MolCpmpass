"""Finite molecular NEB over explicit endpoint identities and real PySCF gradients."""
import copy,hashlib,json,os
from pathlib import Path

def execute_neb(request):
    import numpy as np
    from pyscf.data import nist
    try:
        from .electronic_backend import execute
        from .electronic_options import normalize_options
        from .neb import optimize_band
    except ImportError:
        from electronic_backend import execute
        from electronic_options import normalize_options
        from neb import optimize_band
    atoms=request['atoms'];end=request.get('end_atoms');settings=request['settings'];opts=normalize_options(settings,len(atoms))['neb']
    if request.get('frozen_indices'):raise ValueError('当前分子 NEB 路线尚未核验冻结自由度，请先明确解除冻结')
    if not isinstance(end,list) or len(end)!=len(atoms) or [a['element'] for a in end]!=[a['element'] for a in atoms]:raise ValueError('NEB 端点必须具有相同原子数、元素和明确顺序')
    if [a.get('isotope',0) for a in end]!=[a.get('isotope',0) for a in atoms]:raise ValueError('NEB 两端的核素身份不一致')
    ids=[a.get('atom_id') for a in atoms]
    if any(ids) and (not all(ids) or ids!=[a.get('atom_id') for a in end]):raise ValueError('NEB 两端稳定原子身份不同，未猜测映射')
    start=np.asarray([[a[k] for k in ('x','y','z')] for a in atoms],dtype=float);finish=np.asarray([[a[k] for k in ('x','y','z')] for a in end],dtype=float)
    if not np.isfinite(finish).all() or np.max(np.abs(finish))>10000 or float(np.linalg.norm(finish-start))<1e-6:raise ValueError('NEB 终点坐标无效或与起点相同')
    positions=np.asarray([start+(finish-start)*fraction for fraction in np.linspace(0.,1.,opts['images'])])
    for image in positions:
        distances=np.linalg.norm(image[:,None]-image[None,:],axis=-1)+np.eye(len(atoms))*1e10
        if float(distances.min())<.25:raise ValueError('线性插值产生重叠原子；请调整端点或选择更合适的原子映射/初始路径')
    root=Path.cwd();evaluators=[];single=copy.deepcopy(settings);single['task']='sp';single.pop('neb',None);single.pop('scan',None)
    try:
        for i,image in enumerate(positions):
            directory=root/f'image_{i:03d}';directory.mkdir(exist_ok=False);os.chdir(directory)
            payload=dict(atoms=[dict(a,x=float(p[0]),y=float(p[1]),z=float(p[2])) for a,p in zip(atoms,image)],settings=single,frozen_indices=[])
            (directory/'request.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2));evaluators.append(execute(payload,evaluator_only=True))
    finally:os.chdir(root)
    def evaluate(index,xyz):
        potential=evaluators[index]['potential'];flat=tuple(xyz.ravel())
        return potential.CalcEnergy(flat)*nist.HARTREE2EV,np.asarray(potential.CalcGrad(flat)).reshape((-1,3))*nist.HARTREE2EV
    def progress(images,row):
        payload=dict(status='running',iteration=row,positions_angstrom=images.tolist(),settings=opts)
        temporary=root/'neb-progress.writing';temporary.write_text(json.dumps(payload,ensure_ascii=False));temporary.replace(root/'neb-progress.json')
        print(json.dumps(dict(progress='neb',iteration=row['iteration'],max_force_ev_per_angstrom=row['max_neb_force_ev_per_angstrom'],climbing=row['climbing'])),flush=True)
    band=optimize_band(positions,evaluate,spring=opts['spring_ev_per_angstrom2'],force_tolerance=opts['force_tolerance_ev_per_angstrom'],max_steps=opts['steps'],climb=opts['climb'],callback=progress)
    frames=[]
    for i,(image,energy,gradient) in enumerate(zip(band['positions'],band['energies_ev'],band['gradients_ev_per_angstrom'])):
        mf=evaluators[i]['scanner'].base;s2,effective=mf.spin_square()
        frames.append(dict(image=i,atoms=[dict(element=a['element'],isotope=a.get('isotope',0),x=p[0],y=p[1],z=p[2]) for a,p in zip(atoms,image)],
            atom_ids=evaluators[i]['ids'],energy_hartree=energy/nist.HARTREE2EV,relative_energy_kj_mol=(energy-band['energies_ev'][0])*96.48533212331,
            physical_max_force_ev_per_angstrom=float(np.linalg.norm(gradient,axis=-1).max()),spin_square=float(s2),effective_multiplicity=float(effective),scf_converged=bool(mf.converged)))
    report=dict(band,frames=frames,settings=opts,coordinate_unit='angstrom',energy_unit='eV',gradient_unit='eV/angstrom',
        atom_mapping='Explicit stable identities' if all(ids) else 'Explicit source-order endpoints supplied by caller',
        endpoint_minima_verified=all(v<=opts['force_tolerance_ev_per_angstrom'] for v in band['endpoint_max_physical_force_ev_per_angstrom']),
        saddle_hessian_verified=False,irc_connectivity_verified=False,
        potential_barrier_from_supplied_start_kj_mol=(max(band['energies_ev'])-band['energies_ev'][0])*96.48533212331)
    (root/'neb.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
    highest=frames[band['highest_image']];payload=dict(atoms=[dict(a,atom_id=identity) for a,identity in zip(highest['atoms'],highest['atom_ids'])],settings=single,frozen_indices=[])
    result=execute(payload)
    result.update(calculation=settings,optimized=False,path=report,
        scientific_scope='Finite molecular (CI-)NEB at explicit fixed endpoints. Projected-force convergence is separate from endpoint minima, Hessian saddle order, IRC connectivity and activation free energy.')
    methods=json.loads((root/'methods.json').read_text());methods.update(task='neb',neb=opts,start_atoms=atoms,end_atoms=end,source_identity=ids,neb_converged=band['converged']);(root/'methods.json').write_text(json.dumps(methods,ensure_ascii=False,indent=2))
    return result
