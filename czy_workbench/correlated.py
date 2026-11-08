"""Explicit closed-shell canonical post-HF single points; no derivative/property substitution."""
import copy,hashlib,json,math,re
from collections import Counter
from pathlib import Path
METHODS={'MP2','CCSD','CCSD(T)'}
ELEMENTS={'H','He','Li','Be','B','C','N','O','F','Ne','Na','Mg','Al','Si','P','S','Cl','Ar'}
HARTREE_KJMOL=2625.4996394799

def normalize(request):
    from .molecular_quantum import validate_state
    from .electronic_options import integer,number
    if not isinstance(request,dict) or set(request)-{'atoms','settings','source_molecule','geometry_source'}:raise ValueError('关联单点请求格式无效或含未支持的字段')
    q=copy.deepcopy(request);atoms=q.get('atoms');s=q.get('settings')
    if not isinstance(atoms,list) or not 1<=len(atoms)<=30 or not isinstance(s,dict):raise ValueError('关联单点接受 1–30 个显式原子')
    if set(s)-{'method','basis','charge','multiplicity','threads','frozen_core_orbitals','max_cycles','energy_tolerance','amplitude_tolerance'}:raise ValueError('此气相关联单点不能静默忽略溶剂、约束、激发态或其他任务设置')
    if s.get('multiplicity')!=1 or type(s.get('multiplicity'))is not int:raise ValueError('当前关联单点需要显式闭壳层单重态 RHF 参考')
    validate_state(atoms,s.get('charge'),s['multiplicity']);ids=[a.get('atom_id') for a in atoms]
    if any(not isinstance(i,str) or not i or len(i)>128 for i in ids) or len(set(ids))!=len(ids):raise ValueError('关联单点需要全部原子的唯一稳定身份')
    if any(a['element'] not in ELEMENTS for a in atoms):raise ValueError('此全电子关联路线核验 H–Ar；ECP/相对论需要其他路线')
    if any(abs(float(a[k]))>10000 for a in atoms for k in ('x','y','z')):raise ValueError('坐标超出允许范围')
    for atom in atoms:integer(atom.get('isotope',0),0,300,'核素标记')
    method=s.get('method','').upper();basis=s.get('basis','')
    if method not in METHODS or not isinstance(basis,str) or not re.fullmatch(r'[A-Za-z0-9+_*(),.-]{1,64}',basis):raise ValueError('关联方法或基组未支持')
    s.update(method=method,threads=integer(s.get('threads',2),1,64,'线程数'),frozen_core_orbitals=integer(s.get('frozen_core_orbitals',0),0,14,'冻结最低占据轨道数'),max_cycles=integer(s.get('max_cycles',100),1,300,'CC 迭代上限'),energy_tolerance=number(s.get('energy_tolerance',1e-10),1e-12,1e-6,'相关能收敛阈值'),amplitude_tolerance=number(s.get('amplitude_tolerance',1e-8),1e-10,1e-4,'CC 振幅收敛阈值'))
    return q

def execute(request):
    import numpy as np,pyscf,scipy,h5py
    from pyscf import gto,scf,mp,cc,lib
    from .electronic_stability import analyze
    from .electronic_masses import atomic_masses
    request=normalize(request);atoms=request['atoms'];s=request['settings'];lib.num_threads(s['threads']);root=Path.cwd();loaded_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    mol=gto.M(atom=[(a['element'],[a[k] for k in ('x','y','z')]) for a in atoms],unit='Angstrom',basis=s['basis'],charge=s['charge'],spin=0,verbose=4,max_memory=1500,output='pyscf.log');masses=atomic_masses(atoms,mol);nocc=mol.nelectron//2;nao=int(mol.nao_nr());frozen=s['frozen_core_orbitals']
    if not 1<=nocc<=15 or not nocc<nao<=150 or frozen>=nocc:raise ValueError('此桌面关联路线限 150 基函数、30 电子，且必须保留至少一对相关电子及虚轨道')
    mf=scf.RHF(mol);mf.conv_tol=1e-11;mf.conv_tol_grad=1e-7;mf.max_cycle=150;mf.chkfile=str(root/'reference.chk');reference=float(mf.kernel())
    if not mf.converged or not math.isfinite(reference):raise ValueError('RHF 参考态未收敛；没有继续关联计算')
    stability=analyze(mf,dict(mode='internal_external',tolerance=1e-7,nroots=3));(root/'stability.json').write_text(json.dumps(stability,indent=2)+'\n')
    if not stability['requested_checks_passed']:raise ValueError('RHF 参考态稳定性检查未通过；没有继续关联计算，原始诊断已保留')
    gap=float(mf.mo_energy[nocc]-mf.mo_energy[nocc-1])
    if gap<1e-4:raise ValueError('RHF 参考轨道近简并；此单参考关联路线未核验此情况')
    diagnostic={};triples=0.;iterations=[]
    if s['method']=='MP2':
        solver=mp.MP2(mf,frozen=frozen);correlation,t2=solver.kernel();correlation=float(correlation);np.savez_compressed('amplitudes.npz',t2=t2);convergence=dict(iterative=False,converged=None,scope='Canonical MP2 direct second-order evaluation; no iterative CC convergence is implied.');diagnostic['t2_frobenius_norm']=float(np.linalg.norm(t2))
    else:
        solver=cc.CCSD(mf,frozen=frozen);solver.conv_tol=s['energy_tolerance'];solver.conv_tol_normt=s['amplitude_tolerance'];solver.max_cycle=s['max_cycles'];solver.diis_file=str(root/'ccsd-diis.h5')
        def callback(env):
            row=dict(iteration=int(env['istep'])+1,input_correlation_energy_hartree=float(env['eccsd']));iterations.append(row);(root/'iterations.json').write_text(json.dumps(iterations,indent=2)+'\n');print(json.dumps(dict(progress='ccsd',**row)),flush=True)
        solver.callback=callback;correlation,t1,t2=solver.kernel();correlation=float(correlation);convergence=dict(iterative=True,converged=bool(solver.converged),cycles=int(solver.cycles),energy_tolerance_hartree=s['energy_tolerance'],amplitude_tolerance=s['amplitude_tolerance'])
        (root/'convergence.json').write_text(json.dumps(convergence,indent=2)+'\n')
        if not solver.converged:raise ValueError('CCSD 振幅与能量未同时收敛；没有采用总能量或继续 (T)，迭代与日志已保留')
        np.savez_compressed('amplitudes.npz',t1=t1,t2=t2);diagnostic.update(t1_diagnostic=float(cc.ccsd.get_t1_diagnostic(t1)),t1_definition='sqrt(sum_ia(t1_ia^2)/(2*n_correlated_occupied)); PySCF restricted CCSD convention',t1_implementation='pyscf.cc.ccsd.get_t1_diagnostic',t2_frobenius_norm=float(np.linalg.norm(t2)),scope='Amplitude diagnostics do not establish a universal single-reference validity threshold or correlated-model accuracy.')
        if s['method']=='CCSD(T)':triples=float(solver.ccsd_t())
    total=reference+correlation+triples
    if not all(math.isfinite(v) for v in [reference,correlation,triples,total]) or not np.isfinite(t2).all():raise ValueError('关联能量或振幅包含非有限值')
    mol.stdout.flush();files=[]
    for name in ['pyscf.log','reference.chk','stability.json','amplitudes.npz','ccsd-diis.h5','iterations.json','convergence.json']:
        if Path(name).is_file():files.append(dict(path=name,sha256=hashlib.sha256(Path(name).read_bytes()).hexdigest(),size_bytes=Path(name).stat().st_size))
    result=dict(kind='molcpmpass_correlated_single_point',schema_version=1,normal=True,request=request,method=s['method'],basis=s['basis'],atoms=atoms,atom_ids=[a['atom_id'] for a in atoms],charge=s['charge'],multiplicity=1,coordinate_unit='angstrom',energy_unit='hartree',reference_method='RHF',reference_energy_hartree=reference,correlation_energy_hartree=correlation,perturbative_triples_hartree=triples,energy_hartree=total,correlated_electrons=2*(nocc-frozen),reference_electrons=mol.nelectron,basis_functions=nao,occupied_orbitals=nocc,virtual_orbitals=nao-nocc,frozen_core_orbitals=frozen,masses_amu=masses.tolist(),scf_converged=True,scf_stability=stability,reference_gap_hartree=gap,convergence=convergence,diagnostics=diagnostic,iterations=iterations,artifacts=files,geometry_optimized=False,derivatives_computed=False,properties_computed=False,checkpoint_role='RHF reference.chk contains reference orbitals only; amplitudes.npz contains canonical correlation amplitudes, not a relaxed correlated density or validated restart interface.',engine_identity=dict(pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__,h5py=h5py.__version__,threads=s['threads'],reference_scf_energy_tolerance_hartree=1e-11,reference_scf_gradient_tolerance=1e-7,reference_scf_max_cycles=150,memory_setting_mb=1500,memory_setting_scope='Library allocation setting, not an operating-system memory limit',correlated_backend_sha256=loaded_sha),scientifically_validated=False,scope='Canonical gas-phase closed-shell RHF-MP2/CCSD/CCSD(T) energy at explicit fixed nuclear geometry and frozen occupied-orbital count. No geometry optimization, derivative, correlated density, orbital energy, solvent, ZPE, thermal, free-energy or experimental accuracy is inferred.',references=['https://pyscf.org/user/mp.html','https://pyscf.org/user/cc.html'])
    (root/'methods.json').write_text(json.dumps(dict(request=request,engine_identity=result['engine_identity'],scope=result['scope'],checkpoint_role=result['checkpoint_role']),ensure_ascii=False,allow_nan=False,indent=2)+'\n');result['artifacts'].append(dict(path='methods.json',sha256=hashlib.sha256(Path('methods.json').read_bytes()).hexdigest(),size_bytes=Path('methods.json').stat().st_size));validate(result);return result

def validate(r):
    from .electronic_stability import validate as validate_stability
    if not isinstance(r,dict) or r.get('kind')!='molcpmpass_correlated_single_point' or r.get('schema_version')!=1 or r.get('normal')is not True:raise ValueError('关联单点结果类型或完成状态无效')
    q=normalize(r['request']);s=q['settings'];atoms=q['atoms']
    def scalar(value,label):
        if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value):raise ValueError(label+'须为有限数值')
        return float(value)
    if r.get('atoms')!=atoms or r.get('atom_ids')!=[a['atom_id'] for a in atoms] or r.get('method')!=s['method'] or r.get('basis')!=s['basis'] or r.get('charge')!=s['charge'] or r.get('multiplicity')!=1 or r.get('frozen_core_orbitals')!=s['frozen_core_orbitals']:raise ValueError('关联结果身份、方法、几何或冻结核与请求不一致')
    if r.get('coordinate_unit')!='angstrom' or r.get('energy_unit')!='hartree' or r.get('reference_method')!='RHF' or r.get('scf_converged')is not True:raise ValueError('参考态或单位无效')
    for key in ['geometry_optimized','derivatives_computed','properties_computed']:
        if r.get(key)is not False:raise ValueError('此关联单点没有对应的优化、导数或物性计算证据')
    e=scalar(r.get('reference_energy_hartree'),'参考能量');corr=scalar(r.get('correlation_energy_hartree'),'相关能');triples=scalar(r.get('perturbative_triples_hartree'),'(T)修正');total=scalar(r.get('energy_hartree'),'总能量')
    if abs(e+corr+triples-total)>1e-9 or s['method']!='CCSD(T)' and abs(triples)>1e-14:raise ValueError('参考、相关、(T) 和总能量不一致')
    validate_stability(r.get('scf_stability'),e)
    if r['scf_stability'].get('requested_mode')!='internal_external' or r['scf_stability']['requested_checks_passed']is not True or r['scf_stability'].get('external_stable')is not True or scalar(r.get('reference_gap_hartree'),'参考能隙')<1e-4:raise ValueError('RHF 参考态未通过此路线的内部/外部检查及适用条件')
    identity=r.get('engine_identity')
    if not isinstance(identity,dict) or any(not isinstance(identity.get(key),str) or not identity[key] or len(identity[key])>64 for key in ['pyscf','numpy','scipy','h5py']) or type(identity.get('threads'))is not int or identity['threads']!=s['threads'] or not re.fullmatch('[0-9a-f]{64}',identity.get('correlated_backend_sha256','')):raise ValueError('关联结果缺少实际软件、线程或实现来源记录')
    from .molecular_quantum import ATOMIC_NUMBERS
    electrons=sum(ATOMIC_NUMBERS[a['element']] for a in atoms)-s['charge'];occupied=electrons//2
    if any(type(r.get(key))is not int for key in ['reference_electrons','correlated_electrons','basis_functions','occupied_orbitals','virtual_orbitals']) or r['reference_electrons']!=electrons or r['occupied_orbitals']!=occupied or not 1<=occupied<=15 or r['correlated_electrons']!=electrons-2*s['frozen_core_orbitals'] or not 0<r['correlated_electrons']<=30 or r['basis_functions']!=occupied+r['virtual_orbitals'] or not occupied<r['basis_functions']<=150 or not 1<=r['virtual_orbitals']<=149:raise ValueError('电子数、冻结核或轨道空间不一致')
    masses=r.get('masses_amu')
    if not isinstance(masses,list) or len(masses)!=len(atoms) or any(scalar(v,'质量')<=0 for v in masses):raise ValueError('质量记录无效')
    convergence=r.get('convergence',{})
    if not isinstance(convergence,dict):raise ValueError('关联收敛记录无效')
    if s['method']=='MP2':
        if convergence.get('iterative')is not False or convergence.get('converged')is not None:raise ValueError('MP2 直接计算不应伪造迭代收敛标志')
    elif convergence.get('iterative')is not True or convergence.get('converged')is not True or type(convergence.get('cycles'))is not int or not 1<=convergence['cycles']<=s['max_cycles'] or convergence.get('energy_tolerance_hartree')!=s['energy_tolerance'] or convergence.get('amplitude_tolerance')!=s['amplitude_tolerance']:raise ValueError('CCSD 迭代没有可靠的收敛证据')
    diagnostic=r.get('diagnostics')
    if not isinstance(diagnostic,dict) or 't2_frobenius_norm' not in diagnostic or s['method']!='MP2' and 't1_diagnostic' not in diagnostic:raise ValueError('缺少关联振幅诊断')
    for key,value in r.get('diagnostics',{}).items():
        if key in {'t1_diagnostic','t2_frobenius_norm'} and scalar(value,key)<0:raise ValueError('振幅范数无效')
    artifacts=r.get('artifacts');names=set();total_size=0
    if not isinstance(artifacts,list) or not 5<=len(artifacts)<=8:raise ValueError('关联产物来源清单无效')
    for artifact in artifacts:
        if not isinstance(artifact,dict):raise ValueError('关联产物来源条目无效')
        name=artifact.get('path')
        if name not in {'pyscf.log','reference.chk','stability.json','amplitudes.npz','ccsd-diis.h5','iterations.json','convergence.json','methods.json'} or name in names or not re.fullmatch('[0-9a-f]{64}',artifact.get('sha256','')) or type(artifact.get('size_bytes'))is not int or not 1<=artifact['size_bytes']<=512*1024*1024:raise ValueError('关联产物的路径、摘要或大小无效')
        names.add(name);total_size+=artifact['size_bytes']
    if total_size>1024*1024*1024 or not {'pyscf.log','reference.chk','stability.json','amplitudes.npz','methods.json'}<=names:raise ValueError('关联结果缺少原始产物来源或超过总大小上限')
    return r

def read_result(path):
    p=Path(path);before=p.stat()
    if before.st_size>32*1024*1024:raise ValueError('关联结果超过读取上限')
    raw=p.read_bytes();after=p.stat()
    if (before.st_ino,before.st_size,before.st_mtime_ns,before.st_ctime_ns)!=(after.st_ino,after.st_size,after.st_mtime_ns,after.st_ctime_ns):raise ValueError('读取期间关联来源变化')
    r=json.loads(raw,parse_constant=lambda _:(_ for _ in ()).throw(ValueError('关联结果含非有限数值')));validate(r);missing=[]
    for a in r['artifacts']:
        source=p.parent/a['path']
        if source.is_symlink():raise ValueError('关联产物不接受指向其他位置的符号链接')
        if not source.is_file():missing.append(a['path']);continue
        if source.stat().st_size!=a['size_bytes'] or hashlib.sha256(source.read_bytes()).hexdigest()!=a['sha256']:raise ValueError('关联产物来源已变化：'+a['path'])
    r.update(source=str(p.resolve()),source_sha256=hashlib.sha256(raw).hexdigest(),missing_artifacts=missing);return r

def export_result(result,target):
    import shutil
    source=Path(result['source']);fresh=read_result(source)
    if fresh['source_sha256']!=result['source_sha256']:raise ValueError('关联结果来源已经改变，请重新读取')
    if fresh['missing_artifacts']:raise ValueError('原始产物缺失，不能导出完整来源')
    target=Path(target);target.mkdir(exist_ok=False);raw=source.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=fresh['source_sha256']:raise ValueError('导出期间关联来源已变化')
    (target/'correlated_result.json').write_bytes(raw)
    for a in fresh['artifacts']:
        shutil.copy2(source.parent/a['path'],target/a['path'])
        if hashlib.sha256((target/a['path']).read_bytes()).hexdigest()!=a['sha256']:raise ValueError('导出期间关联产物已变化，保留未完成目录以供核对')
    read_result(target/'correlated_result.json');(target/'export-source.json').write_text(json.dumps(dict(source=str(source),sha256=fresh['source_sha256'],artifacts=fresh['artifacts']),indent=2)+'\n');return target

def compare(first,second):
    validate(first);validate(second)
    def conditions(r):return dict(method=r['method'],basis=r['basis'],charge=r['charge'],multiplicity=r['multiplicity'],frozen_core_orbitals=r['frozen_core_orbitals'],energy_tolerance=r['request']['settings']['energy_tolerance'],amplitude_tolerance=r['request']['settings']['amplitude_tolerance'])
    if conditions(first)!=conditions(second) or Counter((a['element'],a.get('isotope',0)) for a in first['atoms'])!=Counter((a['element'],a.get('isotope',0)) for a in second['atoms']):raise ValueError('能量比较需要相同方法、基组、电子态、核素组成、冻结核和收敛设置')
    difference=second['energy_hartree']-first['energy_hartree'];return dict(kind='molcpmpass_correlated_energy_difference',schema_version=1,conditions=conditions(first),first_energy_hartree=first['energy_hartree'],second_energy_hartree=second['energy_hartree'],difference_hartree=difference,difference_kj_mol=difference*HARTREE_KJMOL,source_results=[dict(path=r.get('source'),sha256=r.get('source_sha256')) for r in [first,second]],scientifically_validated=False,scope='Second minus first electronic energy at the listed conditions and isotope composition. Atom mapping, stationary-point order, reaction identity, ZPE/thermal/solvent corrections and activation free energy are not established.')

def read_comparison(path):
    path=Path(path).resolve()
    if path.stat().st_size>1024*1024:raise ValueError('能差来源超过读取上限')
    raw=path.read_bytes();value=json.loads(raw,parse_constant=lambda _:(_ for _ in ()).throw(ValueError('能差含非有限数值')))
    if not isinstance(value,dict) or value.get('kind')!='molcpmpass_correlated_energy_difference' or value.get('schema_version')!=1 or value.get('portable_sources')!=['first/correlated_result.json','second/correlated_result.json']:raise ValueError('请提供包含两个完整来源的可移植电子能差目录')
    sources=[]
    for name in value['portable_sources']:
        source=(path.parent/name).resolve()
        if not source.is_relative_to(path.parent):raise ValueError('能差来源不在导出目录内')
        sources.append(read_result(source))
    expected=compare(*sources)
    for key in ['first_energy_hartree','second_energy_hartree','difference_hartree','difference_kj_mol']:
        item=value.get(key)
        if isinstance(item,bool) or not isinstance(item,(int,float)) or not math.isfinite(item) or abs(item-expected[key])>1e-9:raise ValueError('能差数值与便携来源不一致')
    if value.get('conditions')!=expected['conditions'] or not isinstance(value.get('source_results'),list) or len(value['source_results'])!=2 or any(not isinstance(row,dict) or row.get('sha256')!=source['source_sha256'] for row,source in zip(value['source_results'],sources)):raise ValueError('能差条件或原始来源摘要不一致')
    if hashlib.sha256(path.read_bytes()).hexdigest()!=hashlib.sha256(raw).hexdigest():raise ValueError('读取期间能差来源变化')
    return dict(values=sources,comparison=expected,imported_source=dict(path=str(path),sha256=hashlib.sha256(raw).hexdigest()))
