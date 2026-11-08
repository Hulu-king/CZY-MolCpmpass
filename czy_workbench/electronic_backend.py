"""Open molecular electronic-structure calculations through PySCF.

The document, constraints, numerical acceptance and artifacts are owned here.
Integral/SCF/analytic derivative algorithms are the named PySCF methods, not a
claim to reimplement or reproduce every Gaussian algorithm.
"""
from pathlib import Path
import hashlib,json,math

METHODS={'HF':None,'PBE':'pbe','B3LYP':'b3lyp','PBE0':'pbe0','CAM-B3LYP':'cam-b3lyp','WB97X':'wb97x'}
LOADED_SHA256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

def execute(request,*,evaluator_only=False):
    import numpy as np
    import pyscf
    import scipy,h5py
    from pyscf import gto,scf,dft,lib
    from pyscf.data import nist,elements
    from pyscf.tools import molden
    try:
        from .molecular_geometry import normalize_constraints
        from .molecular_constraints import minimize_equalities
        from .electronic_options import normalize_options
        from .electronic_analysis import excitations,fields
        from .electronic_masses import atomic_masses
    except ImportError:
        from molecular_geometry import normalize_constraints
        from molecular_constraints import minimize_equalities
        from electronic_options import normalize_options
        from electronic_analysis import excitations,fields
        from electronic_masses import atomic_masses
    atoms=request['atoms'];settings=request['settings'];task=settings['task']
    if task not in {'sp','opt','freq','optfreq','excited'}:raise ValueError('PySCF 任务类型未支持')
    if not isinstance(atoms,list) or not 1<=len(atoms)<=100:raise ValueError('此 PySCF 分子路线接受 1–100 个显式原子')
    options=normalize_options(settings,len(atoms))
    method=settings['method'].upper();basis=settings['basis']
    if method not in METHODS:raise ValueError('此 PySCF 路线已接入 HF、PBE、B3LYP、PBE0、CAM-B3LYP 和 WB97X')
    if method in {'CAM-B3LYP','WB97X'} and (evaluator_only or task not in {'sp','excited'} or settings.get('multiplicity')!=1 or options['solvent']['model']!='none'):raise ValueError('CAM-B3LYP/WB97X 当前只核验气相闭壳层单点和垂直响应；不开放优化、Hessian或衍生路径')
    if not isinstance(basis,str) or not 1<=len(basis)<=64 or any(c not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-+_*(),.' for c in basis):raise ValueError('基组名称无效')
    xyz=[[float(a[k]) for k in ('x','y','z')] for a in atoms]
    if any(not math.isfinite(v) or abs(v)>10000 for p in xyz for v in p):raise ValueError('量化坐标包含无效数值')
    if any(a['element'] not in {'H','He','Li','Be','B','C','N','O','F','Ne','Na','Mg','Al','Si','P','S','Cl','Ar'} for a in atoms):
        raise ValueError('此 PySCF 全电子路线目前覆盖 H–Ar；重元素/ECP 需独立核验')
    charge=settings['charge'];multiplicity=settings['multiplicity'];threads=settings.get('threads',2)
    if type(charge)is not int or type(multiplicity)is not int or multiplicity<1 or type(threads)is not int or not 1<=threads<=64:raise ValueError('电子态或线程数无效')
    lib.num_threads(threads)
    supplied_ids=[a.get('atom_id') for a in atoms]
    if any(v is not None for v in supplied_ids) and not all(isinstance(v,str) and v for v in supplied_ids):raise ValueError('原子身份不完整')
    ids=supplied_ids if all(supplied_ids) else [str(i) for i in range(len(atoms))]
    if len(set(ids))!=len(ids):raise ValueError('原子身份重复')
    frozen=request.get('frozen_indices',[])
    if not isinstance(frozen,list) or any(type(i)is not int or not 0<=i<len(ids) for i in frozen) or len(set(frozen))!=len(frozen):raise ValueError('冻结索引无效')
    rows=[]
    for row in settings.get('internal_constraints',[]):
        indices=row.get('atom_indices',[])
        if any(type(i)is not int or not 0<=i<len(ids) for i in indices):raise ValueError('内坐标索引无效')
        rows.append(dict(kind=row['kind'],atom_ids=[ids[i] for i in indices],target=row['target']))
    rows=normalize_constraints(rows,ids)
    if (frozen or rows) and task in {'freq','optfreq'}:raise ValueError('此路线尚未实现约束正常模式投影；请明确解除约束后计算完整正常模式')
    if rows and task in {'sp','excited'}:raise ValueError('单点或垂直激发不执行内坐标约束，请先明确解除约束或选择结构优化')
    mol=gto.M(atom=[(a['element'],p) for a,p in zip(atoms,xyz)],unit='Angstrom',basis=basis,
        charge=charge,spin=multiplicity-1,verbose=4,max_memory=1500,output='pyscf.log')
    masses=atomic_masses(atoms,mol)
    if mol.nao_nr()>300:raise ValueError('此桌面 PySCF 路线的基函数上限为 300，请缩小模型或选择专门的大体系计算路线')
    if task in {'freq','optfreq'} and (len(atoms)>50 or mol.nao_nr()>150):raise ValueError('此桌面解析 Hessian 路线限 50 原子和 150 基函数')
    if mol.nelectron<1 or mol.nelectron<mol.spin or (mol.nelectron-mol.spin)%2:raise ValueError('电子数与自旋不匹配')
    if method=='HF':mf=scf.RHF(mol) if mol.spin==0 else scf.UHF(mol)
    else:
        mf=dft.RKS(mol) if mol.spin==0 else dft.UKS(mol);mf.xc=METHODS[method];mf.grids.level=options['dft_grid_level'] or 3
    if options['solvent']['model']!='none':
        from pyscf import solvent
        mf=solvent.PCM(mf)
        mf.with_solvent.method=options['solvent']['model'];mf.with_solvent.eps=options['solvent']['epsilon']
        mf.with_solvent.lebedev_order=options['solvent']['surface_order']
    mf.conv_tol=1e-9;mf.conv_tol_grad=1e-6;mf.max_cycle=100;mf.chkfile=str(Path('wavefunction.chk').resolve())
    evaluations=[];scf_cycles=[]
    def scf_callback(env):
        if 'e_tot' in env and math.isfinite(float(env['e_tot'])):scf_cycles.append(dict(evaluation=len(evaluations),cycle=int(env.get('cycle',0))+1,energy_hartree=float(env['e_tot'])))
    mf.callback=scf_callback
    scanner=mf.nuc_grad_method().as_scanner()
    class Potential:
        last=None;energy=None;gradient=None
        def evaluate(self,positions):
            key=tuple(float(v) for v in positions)
            if self.last!=key:
                coords=np.asarray(key).reshape((-1,3))
                energy,gradient=scanner(mol.set_geom_(coords,unit='Angstrom',inplace=False))
                if not scanner.base.converged:raise ValueError('PySCF SCF 未收敛；保留日志，不采用此能量/几何')
                gradient=np.asarray(gradient)/nist.BOHR
                if not math.isfinite(float(energy)) or not np.isfinite(gradient).all():raise ValueError('PySCF 能量或梯度非有限')
                self.last=key;self.energy=float(energy);self.gradient=gradient.ravel()
                evaluations.append(dict(index=len(evaluations)+1,energy_hartree=float(energy),coordinates_angstrom=coords.tolist()))
                print(json.dumps(dict(progress='pyscf',scf_evaluation=len(evaluations),energy_hartree=float(energy))),flush=True)
        def CalcEnergy(self,positions):self.evaluate(positions);return self.energy
        def CalcGrad(self,positions):self.evaluate(positions);return tuple(self.gradient)
    potential=Potential();initial=np.asarray(xyz).ravel();energy_before=potential.CalcEnergy(initial)
    if evaluator_only:return dict(potential=potential,scanner=scanner,ids=ids,original_xyz=xyz,options=options,masses_amu=masses)
    optimization=None;final_xyz=xyz
    if task in {'opt','optfreq'}:
        max_steps=settings.get('max_steps',200)
        if type(max_steps)is not int or not 1<=max_steps<=2000:raise ValueError('PySCF 优化步数须为 1–2000')
        final_xyz,optimization=minimize_equalities(potential,xyz,ids,rows,[ids[i] for i in frozen],max_steps,
            gradient_tolerance=4.5e-4/nist.BOHR,energy_unit='hartree',solver_ftol=1e-10)
        optimization.update(energy_before=energy_before,gradient_tolerance_hartree_per_bohr=4.5e-4,
            projected_gradient_hartree_per_bohr=optimization['max_projected_gradient']*nist.BOHR)
    final=np.asarray(final_xyz).ravel();energy=potential.CalcEnergy(final);gradient=np.asarray(potential.CalcGrad(final)).reshape((-1,3))
    mf=scanner.base;frequencies=[];modes=[];stability_result=None
    if options['stability']['mode']!='none':
        try:from .electronic_stability import analyze
        except ImportError:from electronic_stability import analyze
        stability_result=analyze(mf,options['stability'])
        with Path('stability.json').open('x') as stream:json.dump(stability_result,stream,ensure_ascii=False,allow_nan=False,indent=2)
        if task=='excited' and not stability_result['requested_checks_passed']:raise ValueError('参考态稳定性检查未通过；未继续计算垂直激发，稳定性记录与原日志已保留')
    excitation_result=excitations(mf,settings,options) if task=='excited' else None
    field_records=fields(mf,options,(excitation_result.get('nto') or {}).get('fields',[]) if excitation_result else ())
    optimized=bool(optimization and optimization['converged'])
    stationary=float(np.max(np.abs(gradient)))*nist.BOHR<=4.5e-4
    if task in {'freq','optfreq'}:
        if task=='optfreq' and not optimized:raise ValueError('结构优化未通过收敛检查，未自动进行后续频率计算')
        from pyscf.hessian import thermo
        hessian=mf.Hessian().kernel()
        if not np.isfinite(hessian).all():raise ValueError('PySCF Hessian 非有限')
        analysis=thermo.harmonic_analysis(mf.mol,hessian,imaginary_freq=False,mass=masses)
        frequencies=np.asarray(analysis['freq_wavenumber'],dtype=float).tolist()
        vectors=np.asarray(analysis['norm_mode'],dtype=float)
        if not np.isfinite(vectors).all() or any(not math.isfinite(v) for v in frequencies):raise ValueError('正常模式包含非有限数值')
        for i,(frequency,vector,mass) in enumerate(zip(frequencies,vectors,analysis['reduced_mass'])):
            modes.append(dict(index=i+1,frequency_cm1=frequency,displacements=vector.tolist(),reduced_mass_amu=float(mass),
                convention='PySCF mass-unweighted Cartesian mode; explicit nuclide masses when labeled, otherwise isotope-average; arbitrary mode phase'))
        np.save('hessian.npy',hessian)
    molden.from_scf(mf,'wavefunction.molden')
    _,charges=mf.mulliken_pop(verbose=0)
    charges=np.asarray(charges,dtype=float)
    if not np.isfinite(charges).all() or abs(float(charges.sum())-charge)>1e-5:raise ValueError('Mulliken 电荷总和不符合指定总电荷')
    channels=[]
    spin_square,effective_multiplicity=mf.spin_square()
    if not math.isfinite(float(spin_square)) or not math.isfinite(float(effective_multiplicity)):raise ValueError('自旋诊断非有限')
    orbital_energies=np.asarray(mf.mo_energy);occupations=np.asarray(mf.mo_occ)
    if orbital_energies.ndim==1:orbital_energies=orbital_energies[None,:];occupations=occupations[None,:]
    for i,(energies,occ) in enumerate(zip(orbital_energies,occupations)):
        if not np.isfinite(energies).all() or not np.isfinite(occ).all():raise ValueError('轨道数据非有限')
        channels.append(dict(spin='restricted' if len(orbital_energies)==1 else ['alpha','beta'][i],
            energy_unit='hartree',energies=energies.tolist(),occupations=occ.tolist()))
    identity=dict(pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__,h5py=h5py.__version__,
        electronic_backend_sha256=LOADED_SHA256,
        bohr_angstrom=nist.BOHR,threads=threads,scf_energy_tolerance_hartree=mf.conv_tol,
        scf_gradient_tolerance=mf.conv_tol_grad,scf_max_cycles=mf.max_cycle,memory_setting_mb=1500,
        memory_setting_scope='Library soft allocation setting; not an operating-system memory limit',
        reference_type=type(mf).__name__,dft_grid_level=mf.grids.level if method!='HF' else None)
    if method!='HF':
        hybrid,components=dft.libxc.parse_xc(METHODS[method])
        identity.update(libxc_version=dft.libxc.__version__,resolved_xc_components=[list(map(float,hybrid)),[[int(component),float(weight)] for component,weight in components]])
        omega,alpha,hybrid_fraction=mf._numint.rsh_and_hybrid_coeff(METHODS[method],spin=mf.mol.spin);identity['xc_range_separation']=dict(omega_bohr_inverse=float(omega),short_range_hf_fraction=float(hybrid_fraction),long_range_hf_fraction=float(alpha))
    solvent_result=dict(options['solvent'],electrostatic_polarization_hartree=float(mf.with_solvent.e) if options['solvent']['model']!='none' else 0.,
        scope='Continuum electrostatic polarization only; not a full solvation free energy or explicit solvent sampling.')
    dipole=np.asarray(mf.dip_moment(unit='Debye',verbose=0),dtype=float)
    if dipole.shape!=(3,) or not np.isfinite(dipole).all():raise ValueError('永久偶极矩数据无效')
    result=dict(kind='molcpmpass_electronic_result',schema_version=1,engine='PySCF',pyscf_version=pyscf.__version__,method=method,basis=basis,charge=charge,multiplicity=multiplicity,
        xc=METHODS[method],basis_functions=int(mf.mol.nao_nr()),energy_unit='hartree',energies=[v['energy_hartree'] for v in evaluations],
        energy_before_hartree=energy_before,energy_hartree=energy,normal=True,scf_converged=True,scf_failed=False,optimized=optimized,
        stationary_geometry=stationary,gradient_hartree_per_bohr=(gradient*nist.BOHR).tolist(),optimization=optimization,
        atoms=[dict(element=a['element'],isotope=a.get('isotope',0),x=p[0],y=p[1],z=p[2]) for a,p in zip(atoms,final_xyz)],coordinate_unit='angstrom',
        atom_ids=ids,atom_identity_source='request-stable-ids' if all(supplied_ids) else 'source-order',masses_amu=masses.tolist(),isotope_numbers=[a.get('isotope',0) for a in atoms],
        dipole=dict(vector_debye=dipole.tolist(),magnitude_debye=float(np.linalg.norm(dipole)),origin_angstrom=[0.,0.,0.],scope='Electronic plus nuclear permanent molecular dipole at source coordinate origin; charged-species dipole is origin dependent. In PCM this is the polarized solute dipole, not a macroscopic solution dipole.'),
        frequencies=frequencies,frequency_unit='cm^-1',normal_modes=modes,scf_cycles=scf_cycles,
        mulliken_charges_e=charges.tolist(),orbitals=channels,
        spin_square=float(spin_square),effective_multiplicity=float(effective_multiplicity),expected_spin_square=(multiplicity-1)*(multiplicity+1)/4,
        calculation=settings,engine_identity=identity,solvent=solvent_result,excited_states=excitation_result,fields=field_records,scf_stability=stability_result,
        source_coordinates_sha256=hashlib.sha256(json.dumps(xyz).encode()).hexdigest(),
        frequency_scope='Analytic Hessian, translation/rotation projected out; no IR/Raman intensities implemented',
        scientific_scope='Finite all-electron '+method+' for H-Ar. '+('This range-separated route supports gas-phase closed-shell SP and vertical response only. ' if method in {'CAM-B3LYP','WB97X'} else 'Optional electrostatic PCM, vertical response and reference wavefunction fields. ')+'Derivative quantities are ground-state quantities; no excited-state geometry/Hessian is inferred. Method/basis accuracy, reference stability and research applicability require separate assessment.')
    with Path('optimized.xyz').open('x') as stream:
        stream.write(str(len(atoms))+'\nPySCF source-order coordinates; angstrom\n'+'\n'.join(a['element']+' '+' '.join(f'{x:.12f}' for x in p) for a,p in zip(atoms,final_xyz))+'\n')
    with Path('methods.json').open('x',encoding='utf-8') as stream:
        json.dump(dict(engine_identity=identity,method=method,basis=basis,xc=METHODS[method],charge=charge,multiplicity=multiplicity,
            task=task,solvent=solvent_result,excited=options['excited'] if task=='excited' else None,fields=field_records,scf_stability=stability_result,
            internal_constraints=rows,atom_ids=ids,frozen_indices_zero_based=frozen,coordinate_unit='angstrom',energy_unit='hartree',
            masses_amu=masses.tolist(),isotope_numbers=result['isotope_numbers'],dipole=result['dipole'],
            original_coordinates=xyz,final_coordinates=final_xyz,scope=result['scientific_scope'],
            software_documentation='https://pyscf.org/'),stream,ensure_ascii=False,indent=2)
    return result

def summary_text(result):
    lines=[f"PySCF {result['pyscf_version']} · {result['method']} / {result['basis']}",
        f"总电荷 {result['charge']} · 自旋多重度 {result['multiplicity']} · {result['basis_functions']} 基函数",
        f"最终能量 {result['energy_hartree']:.12f} hartree",f"SCF 收敛：{result['scf_converged']} · 几何优化收敛：{result['optimized']}",
        f"完整梯度满足所列阈值：{result['stationary_geometry']}",'', 'Mulliken 电荷 / e（按计算输入原子顺序）']
    if 'spin_square' in result:lines.insert(4,f"⟨S²⟩ = {result['spin_square']:.8f}；指定自旋的 S(S+1) = {result['expected_spin_square']:.8f}（单行列式诊断）")
    if result.get('saddle_optimization'):
        saddle=result['saddle_optimization'];lines+=['',f"局部鞍点迭代 {len(saddle['trajectory'])-1} 步 · 完整梯度 {saddle['max_gradient_hartree_bohr']:.7g} Eh/Bohr · 一阶 Hessian 分类：{saddle['final_hessian_first_order_verified']}"]
    stability=result.get('scf_stability')
    if stability:
        status=lambda value:'稳定' if value is True else '不稳定' if value is False else '未检查'
        lines += ['', 'SCF 内部稳定性：'+status(stability['internal_stable']), 'SCF 外部稳定性：'+status(stability['external_stable']),stability['scope']]
    lines.extend(f"{i+1:4d} {a['element']:2s} {q: .8f}" for i,(a,q) in enumerate(zip(result['atoms'],result['mulliken_charges_e'])))
    lines+=['','轨道能量 / hartree；占据数']
    for channel in result['orbitals']:
        lines.append(channel['spin']);lines.extend(f'{i+1:4d} {energy: .10f} {occ:.6f}' for i,(energy,occ) in enumerate(zip(channel['energies'],channel['occupations'])))
    if result['frequencies']:
        lines+=['','振动频率 / cm⁻¹（保留负频率；不含 IR/Raman 强度）'];lines.extend(f'{i+1:4d} {value: .6f}' for i,value in enumerate(result['frequencies']))
    solvent=result.get('solvent',{})
    if solvent.get('model','none')!='none':lines+=['',f"连续介质：{solvent['model']} · ε = {solvent['epsilon']} · 静电极化能 {solvent['electrostatic_polarization_hartree']:.10f} hartree",solvent['scope']]
    excited=result.get('excited_states')
    if excited:
        lines+=['',excited['method']+' 垂直激发；长度规范振子强度；'+excited['solvent_response']]
        lines.extend(f"{r['state']:3d} {r['energy_ev']:.7f} eV · {r['wavelength_nm']:.3f} nm · f = {r['oscillator_strength_length']:.8f} · {r['spin']}" for r in excited['states'])
    if result.get('fields'):lines+=['','真实空间体数据：']+[f"{r['label']} · {r['unit']} · {r['grid_shape']} · {r['path']}" for r in result['fields']]
    lines+=['',result['scientific_scope']]
    return '\n'.join(lines)
