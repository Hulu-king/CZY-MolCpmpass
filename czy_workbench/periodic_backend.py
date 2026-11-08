"""Explicit periodic PySCF energies/bands and ASE EMT metal optimization."""
from pathlib import Path
import hashlib,json,math

def execute(request):
    import numpy as np,ase
    try:from .materials import to_atoms,from_atoms,describe
    except ImportError:from materials import to_atoms,from_atoms,describe
    document=request['document'];atoms=to_atoms(document);settings=request['settings'];engine=settings['engine'];task=settings.get('task','sp')
    if task=='convergence':
        try:from .periodic_convergence import execute as study
        except ImportError:from periodic_convergence import execute as study
        return study(request)
    if not all(atoms.pbc):raise ValueError('当前计算路线核验三维周期体相；表面/低维结构请使用已核验的低维方法，不能静默补成三维周期')
    if len(atoms)>100:raise ValueError('当前桌面周期计算上限为 100 个显式原子')
    if np.max(np.abs(atoms.get_initial_magnetic_moments()))>1e-8 or np.max(np.abs(atoms.get_initial_charges()))>1e-8:raise ValueError('结构保留了非零初始磁矩或位点电荷；当前闭壳层/EMT 路线尚不应用这些约束，不能静默忽略')
    if min(atoms.cell.minkowski_reduce()[0].lengths())<.5:raise ValueError('最短周期平移小于 0.5 Å，当前结构存在周期自重叠')
    distances=atoms.get_all_distances(mic=True)+np.eye(len(atoms))*1e10
    if float(distances.min())<.3:raise ValueError('周期结构存在距离小于 0.3 Å 的重叠原子')
    if engine=='emt':return emt(request,atoms)
    if engine!='pyscf-pbc':raise ValueError('周期计算引擎未支持')
    if task not in {'sp','bands'}:raise ValueError('PySCF 周期路线当前执行单点和能带；不把分子梯度当成周期晶胞梯度')
    if any(s not in {'He','C','Si'} for s in document['symbols']):raise ValueError('当前周期 GTH 路线先核验 He、C、Si；其他元素与赝势需逐项核验')
    if len(atoms)>40:raise ValueError('当前桌面 PySCF 周期路线限 40 原子')
    from pyscf.pbc import gto,dft
    from pyscf import lib
    from pyscf.data import nist
    import pyscf
    threads=settings.get('threads',2)
    if type(threads)is not int or not 1<=threads<=64:raise ValueError('线程数无效')
    lib.num_threads(threads);method=settings.get('method','PBE');basis=settings.get('basis','gth-szv');mesh=settings.get('fft_mesh',[21,21,21]);kmesh=settings.get('k_mesh',[1,1,1])
    if method not in {'LDA','PBE'} or basis not in {'gth-szv','gth-dzvp'}:raise ValueError('当前周期路线支持 LDA/PBE 与 GTH-SZV/GTH-DZVP')
    if not isinstance(mesh,list) or len(mesh)!=3 or any(type(n)is not int or not 9<=n<=81 for n in mesh):raise ValueError('FFT 网格每轴须为 9–81')
    if not isinstance(kmesh,list) or len(kmesh)!=3 or any(type(n)is not int or not 1<=n<=4 for n in kmesh) or math.prod(kmesh)>27:raise ValueError('k 网格每轴 1–4，总 k 点不超过 27')
    if type(settings.get('charge',0))is not int or type(settings.get('spin',0))is not int or settings.get('charge',0)!=0 or settings.get('spin',0)!=0:raise ValueError('当前周期路线核验中性闭壳层；带电背景、自旋和金属占据需单独处理')
    pseudo='gth-pade' if method=='LDA' else 'gth-pbe'
    engine_positions=atoms.get_positions(wrap=True)
    cell=gto.Cell();cell.atom=list(zip(document['symbols'],engine_positions));cell.a=atoms.cell.array;cell.unit='Angstrom';cell.basis=basis;cell.pseudo=pseudo;cell.mesh=mesh;cell.precision=1e-7;cell.spin=0;cell.charge=0;cell.verbose=4;cell.output='periodic.log';cell.max_memory=1500;cell.build()
    if cell.nao_nr()>150:raise ValueError('当前周期路线基函数上限为 150')
    kpts=cell.make_kpts(kmesh)
    mf=dft.KRKS(cell,kpts=kpts);mf.xc='lda,vwn' if method=='LDA' else 'pbe';mf.conv_tol=1e-8;mf.max_cycle=100;mf.chkfile=str(Path('periodic.chk').resolve());cycles=[]
    def progress(env):
        if 'e_tot' in env:
            row=dict(cycle=int(env.get('cycle',0))+1,energy_hartree=float(env['e_tot']));cycles.append(row);print(json.dumps(row),flush=True)
    mf.callback=progress;energy=float(mf.kernel())
    if not mf.converged or not math.isfinite(energy):raise ValueError('周期 SCF 未收敛；保留日志与检查点')
    occ=np.asarray(mf.mo_occ);mo=np.asarray(mf.mo_energy)
    if not np.isfinite(occ).all() or not np.isfinite(mo).all() or abs(float(occ.sum(axis=1).mean())-cell.nelectron)>1e-5:raise ValueError('周期占据/电子数不一致')
    occupied=mo[occ>1e-8];empty=mo[occ<1e-8];vbm=float(occupied.max()) if len(occupied) else None;gap=(float(empty.min())-vbm)*nist.HARTREE2EV if len(empty) and vbm is not None else None
    bands=None
    if task=='bands':
        path=request.get('bandpath')
        if not isinstance(path,dict) or not path.get('scaled_kpoints'):raise ValueError('能带计算需要明确的倒空间路径；请先按当前晶胞生成路径')
        points=np.asarray(path['scaled_kpoints'],dtype=float)
        if points.ndim!=2 or points.shape[1]!=3 or not 2<=len(points)<=160 or not np.isfinite(points).all():raise ValueError('能带路径无效或超过 160 点')
        if not np.allclose(path['cell_angstrom'],atoms.cell.array,atol=1e-8):raise ValueError('能带路径与当前晶胞不同；请重新生成路径')
        band_energy,_=mf.get_bands(cell.get_abs_kpts(points));band_energy=np.asarray(band_energy)
        if not np.isfinite(band_energy).all():raise ValueError('能带本征值非有限')
        nocc=cell.nelectron//2;path_vbm=float(band_energy[:,:nocc].max()) if nocc else None
        path_gap=float(band_energy[:,nocc:].min()-path_vbm)*nist.HARTREE2EV if nocc<band_energy.shape[1] else None
        bands=dict(path=path,energies_hartree=band_energy.tolist(),energies_ev=(band_energy*nist.HARTREE2EV).tolist(),reference_vbm_ev=path_vbm*nist.HARTREE2EV if path_vbm is not None else None,sampled_path_gap_ev=path_gap,
            scope='Frozen converged density along the explicit reciprocal path. Sampled Kohn-Sham gaps are not experimental optical/quasiparticle gaps.')
        import csv
        with Path('bands.csv').open('x',newline='') as stream:
            writer=csv.writer(stream);writer.writerow(['k_index','distance_inverse_angstrom']+['band_'+str(i+1)+'_eV' for i in range(band_energy.shape[1])]);writer.writerows([i,path['axis_inverse_angstrom'][i],*(row*nist.HARTREE2EV)] for i,row in enumerate(band_energy))
    result=dict(kind='molcpmpass_periodic_result',schema_version=1,engine='PySCF-PBC',normal=True,scf_converged=True,optimized=False,
        document=document,source_document=document,settings=settings,method=method,basis=basis,pseudopotential=pseudo,energy_hartree=energy,energy_ev=energy*nist.HARTREE2EV,energy_scope='Per supplied simulation cell',
        electrons=int(cell.nelectron),basis_functions=int(cell.nao_nr()),fft_mesh=mesh,k_mesh=kmesh,scaled_kpoints=cell.get_scaled_kpts(kpts).tolist(),
        engine_coordinates_angstrom=engine_positions.tolist(),coordinate_representation='Wrapped equivalent periodic sites for electronic integrals; source fractional coordinates retained unchanged',kpoint_unit='Fractional reciprocal coordinates; PySCF evaluation converted to inverse bohr',orbital_energies_hartree=mo.tolist(),occupations=occ.tolist(),
        sampled_scf_gap_ev=gap,bands=bands,scf_cycles=cycles,engine_identity=dict(pyscf=pyscf.__version__,ase=ase.__version__,numpy=np.__version__,threads=threads,precision=cell.precision,conv_tol=mf.conv_tol,integral_scheme=type(mf.with_df).__name__,pseudo_data_sha256=hashlib.sha256(json.dumps(cell._pseudo,sort_keys=True).encode()).hexdigest(),basis_data_sha256=hashlib.sha256(json.dumps(cell._basis,sort_keys=True).encode()).hexdigest()),
        limitations=['FFT grid, k sampling, cell size, basis and pseudopotential convergence remain independent requirements.','Only neutral closed-shell 3D He/C/Si checked; no magnetic, charged-background, low-dimensional, phonon or variable-cell DFT claim.','Ground-state approximate DFT energy and band data do not establish phase stability or an experimental band gap.'])
    with Path('methods.json').open('x') as stream:json.dump(dict(settings=settings,engine_identity=result['engine_identity'],pseudopotential=pseudo,document=document,limitations=result['limitations']),stream,ensure_ascii=False,indent=2)
    return result

def emt(request,atoms):
    import numpy as np,ase,inspect
    from ase.calculators.emt import EMT
    from ase.optimize import FIRE
    from ase.filters import FrechetCellFilter
    try:from .materials import from_atoms
    except ImportError:from materials import from_atoms
    settings=request['settings'];task=settings.get('task','sp');supported={'Al','Cu','Ag','Au','Ni','Pd','Pt'}
    if any(s not in supported for s in atoms.get_chemical_symbols()):raise ValueError('当前 EMT 路线核验 Al/Cu/Ag/Au/Ni/Pd/Pt；不能自动给其他元素套用金属势')
    if task not in {'sp','opt','opt-cell'}:raise ValueError('EMT 支持单点、固定晶胞原子优化和等比例体积优化')
    if task=='opt-cell' and atoms.constraints:raise ValueError('当前等比例体积优化尚未核验位点约束与晶胞变换联用；请先明确解除约束')
    if task=='opt' and atoms.get_number_of_degrees_of_freedom()<=0:raise ValueError('全部位点已冻结，没有可优化的原子自由度')
    force=float(settings.get('force_tolerance_ev_per_angstrom',.005));steps=settings.get('steps',500)
    if not math.isfinite(force) or not .00001<=force<=.5 or type(steps)is not int or not 1<=steps<=5000:raise ValueError('EMT 优化参数无效')
    atoms.calc=EMT();optimizer=None
    if task!='sp':
        target=FrechetCellFilter(atoms,hydrostatic_strain=True) if task=='opt-cell' else atoms
        optimizer=FIRE(target,logfile='optimizer.log',trajectory='optimization.traj');optimizer.run(fmax=force,steps=steps)
    energy=float(atoms.get_potential_energy());forces=np.asarray(atoms.get_forces());raw_forces=np.asarray(atoms.get_forces(apply_constraint=False));stress=np.asarray(atoms.get_stress())
    if not math.isfinite(energy) or not np.isfinite(forces).all() or not np.isfinite(stress).all():raise ValueError('EMT 能量、力或应力非有限')
    converged=bool(optimizer.converged()) if optimizer else False
    document=from_atoms(atoms,ids=request['document']['atom_ids'],provenance=dict(engine='ASE-EMT',task=task,source_document_sha256=hashlib.sha256(json.dumps(request['document'],sort_keys=True).encode()).hexdigest()))
    identity=dict(ase=ase.__version__,numpy=np.__version__,potential_source_sha256=hashlib.sha256(Path(inspect.getfile(EMT)).read_bytes()).hexdigest(),potential='ASE EMT default parameters; no explicit spin degrees of freedom')
    result=dict(kind='molcpmpass_periodic_result',schema_version=1,engine='ASE-EMT',normal=True,optimized=converged,document=document,settings=settings,
        source_document=request['document'],energy_ev=energy,energy_scope='Per supplied simulation cell; EMT reference convention',forces_ev_per_angstrom=forces.tolist(),stress_ev_per_angstrom3=stress.tolist(),stress_gpa=(stress*160.21766208).tolist(),
        stress_voigt_order=['xx','yy','zz','yz','xz','xy'],stress_sign='Positive tensile (ASE convention)',max_force_ev_per_angstrom=float(np.linalg.norm(forces,axis=1).max()),
        force_scope='Free/projected optimization forces under explicit ASE site constraints',unconstrained_forces_ev_per_angstrom=raw_forces.tolist(),max_unconstrained_force_ev_per_angstrom=float(np.linalg.norm(raw_forces,axis=1).max()),optimizer_converged=converged,iterations=int(optimizer.nsteps) if optimizer else 0,engine_identity=identity,
        limitations=['EMT is a named approximate metal potential, not DFT or general chemical reactivity.','No explicit magnetic degrees of freedom; supported elements are not automatically accepted research models.','Cell optimization is hydrostatic scaling; shear/phase transformations, thermal expansion and finite-temperature stability require separate work.'])
    with Path('methods.json').open('x') as stream:json.dump(dict(settings=settings,engine_identity=identity,source_document=request['document'],limitations=result['limitations']),stream,ensure_ascii=False,indent=2)
    return result
