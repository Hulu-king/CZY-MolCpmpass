"""Frozen-geometry fragment interaction energies and Boys–Bernardi counterpoise."""
import copy,hashlib,json,math,re
from pathlib import Path
from .molecular_quantum import validate_state,ATOMIC_NUMBERS
from .electronic_backend import METHODS as ELECTRONIC_METHODS
METHODS={key:ELECTRONIC_METHODS[key] for key in ['HF','PBE','B3LYP','PBE0']}

HARTREE_EV=27.211386245988
HARTREE_KJMOL=2625.4996394799

def normalize(request):
    if not isinstance(request,dict):raise ValueError('分片请求格式无效')
    q=copy.deepcopy(request);atoms=q.get('atoms');settings=q.get('settings');fragments=q.get('fragments')
    if not isinstance(atoms,list) or not 2<=len(atoms)<=80 or not isinstance(settings,dict):raise ValueError('分片计算接受 2–80 个显式原子')
    if set(settings)-{'engine','task','method','basis','threads','charge','multiplicity'}:raise ValueError('此分片单点路线不能静默忽略额外约束、溶剂或其他计算设置')
    if settings.get('engine','pyscf')!='pyscf' or settings.get('task','interaction')!='interaction':raise ValueError('分片路线使用 PySCF 固定几何单点')
    validate_state(atoms,settings.get('charge'),settings.get('multiplicity'))
    ids=[a.get('atom_id') for a in atoms]
    if any(not isinstance(i,str) or not i for i in ids) or len(set(ids))!=len(ids):raise ValueError('所有分片原子需要唯一稳定身份')
    if any(a['element'] not in ATOMIC_NUMBERS or ATOMIC_NUMBERS[a['element']]>18 for a in atoms):raise ValueError('当前全电子分片路线核验 H–Ar')
    if any(abs(float(a[k]))>10000 for a in atoms for k in ('x','y','z')):raise ValueError('分片原子坐标超出范围')
    if any(type(a.get('isotope',0))is not int or not 0<=a.get('isotope',0)<=300 for a in atoms):raise ValueError('核素标记无效')
    method=settings.get('method','').upper();basis=settings.get('basis','');threads=settings.get('threads',2)
    if method not in set(METHODS)|{'MP2'} or not isinstance(basis,str) or not re.fullmatch(r'[A-Za-z0-9+_*(),.-]{1,64}',basis):raise ValueError('方法或基组未支持')
    if type(threads)is not int or not 1<=threads<=64:raise ValueError('线程数无效')
    settings.update(method=method,threads=threads)
    if not isinstance(fragments,list) or not 2<=len(fragments)<=8:raise ValueError('请明确给出 2–8 个互不重叠的分片及各自电子态')
    membership=[];spins=[]
    for index,fragment in enumerate(fragments):
        if not isinstance(fragment,dict):raise ValueError('分片格式无效')
        selected=fragment.get('atom_ids');name=fragment.get('name','')
        if not isinstance(name,str) or not name.strip() or len(name)>100:raise ValueError('请给出明确分片名称')
        if not isinstance(selected,list) or not selected or any(i not in ids for i in selected) or len(set(selected))!=len(selected):raise ValueError('分片原子身份为空、重复或不在当前结构中')
        validate_state([atoms[ids.index(i)] for i in selected],fragment.get('charge'),fragment.get('multiplicity'));membership+=selected;spins.append(fragment['multiplicity']-1)
    if len(membership)!=len(ids) or set(membership)!=set(ids):raise ValueError('分片必须恰好覆盖全部原子，且不能重叠或漏原子')
    if sum(f['charge'] for f in fragments)!=settings['charge']:raise ValueError('分片电荷之和不等于复合物总电荷')
    maximum=sum(spins);minimum=max(2*max(spins)-maximum,maximum%2);target=settings['multiplicity']-1
    if not minimum<=target<=maximum or (maximum-target)%2:raise ValueError('复合物自旋与指定分片自旋的角动量耦合范围不一致')
    if method=='MP2' and (settings['multiplicity']!=1 or any(f['multiplicity']!=1 for f in fragments)):raise ValueError('当前相关能路线限闭壳层 RHF-MP2；不静默对开壳层套用限制性公式')
    return q

def execute(request):
    import numpy as np,pyscf
    from pyscf import gto,scf,dft,lib,mp
    from .electronic_masses import atomic_masses
    request=normalize(request);atoms=request['atoms'];settings=request['settings'];fragments=request['fragments'];lib.num_threads(settings['threads']);ids=[a['atom_id'] for a in atoms];root=Path.cwd();points=[];method=settings['method'];basis=settings['basis']
    def evaluate(name,real_ids,ghosts,charge,multiplicity):
        folder=root/name;folder.mkdir(exist_ok=False);all_atoms=atoms if ghosts else [a for a in atoms if a['atom_id'] in real_ids];labels=[a['element'] if a['atom_id'] in real_ids else 'ghost-'+a['element'] for a in all_atoms]
        molecule=gto.M(atom=[(label,[a[k] for k in ('x','y','z')]) for label,a in zip(labels,all_atoms)],basis=basis,charge=charge,spin=multiplicity-1,unit='Angstrom',verbose=4,output=str(folder/'scf.log'),max_memory=1500)
        if molecule.nao_nr()>300:raise ValueError('当前分片路线完整基组上限 300 个基函数')
        if name=='complex':atomic_masses(atoms,molecule)
        if method in {'HF','MP2'}:mf=scf.RHF(molecule) if multiplicity==1 else scf.UHF(molecule)
        else:mf=dft.RKS(molecule) if multiplicity==1 else dft.UKS(molecule);mf.xc=METHODS[method];mf.grids.level=3
        mf.conv_tol=1e-10;mf.conv_tol_grad=1e-6;mf.max_cycle=150;mf.chkfile=str(folder/'wavefunction.chk');energy=float(mf.kernel());spin=float(mf.spin_square()[0]);occupations=np.asarray(mf.mo_occ)
        if not mf.converged or not math.isfinite(energy) or not np.isfinite(occupations).all() or abs(float(occupations.sum())-molecule.nelectron)>1e-6:raise ValueError(name+' SCF/电子数未达标；保留此点的原始文件')
        reference_energy=energy;correlation=0.
        if method=='MP2':
            occupied=mf.mo_energy[mf.mo_occ>0];empty=mf.mo_energy[mf.mo_occ==0]
            if len(empty)==0 or float(empty.min()-occupied.max())<1e-4:raise ValueError('RHF-MP2 参考轨道近简并或无虚轨道，不能假设微扰展开适用')
            correlation=float(mp.MP2(mf).kernel()[0]);energy+=correlation
            if not math.isfinite(correlation) or not math.isfinite(energy):raise ValueError('MP2 相关能非有限')
        point=dict(name=name,energy_hartree=energy,reference_energy_hartree=reference_energy,correlation_energy_hartree=correlation,checkpoint_role='SCF reference orbitals; no correlated density is implied',scf_converged=True,charge=charge,multiplicity=multiplicity,spin_square=spin,expected_spin_square=(multiplicity-1)*(multiplicity+1)/4,real_atom_ids=real_ids,ghost_atom_ids=[a['atom_id'] for a in all_atoms if a['atom_id'] not in real_ids],basis_functions=int(molecule.nao_nr()),electrons=int(molecule.nelectron),nuclear_charges=molecule.atom_charges().tolist(),basis_data_sha256=hashlib.sha256(json.dumps(molecule._basis,sort_keys=True).encode()).hexdigest())
        file=folder/'point.json';file.write_text(json.dumps(point,indent=2)+'\n');point.update(path=name+'/point.json',sha256=hashlib.sha256(file.read_bytes()).hexdigest());points.append(point);(root/'progress.json').write_text(json.dumps(dict(completed_points=points,complete=False),indent=2));print(json.dumps(dict(point=name,energy_hartree=energy)),flush=True);return point
    full=evaluate('complex',ids,False,settings['charge'],settings['multiplicity']);records=[]
    for index,fragment in enumerate(fragments):
        real=[identity for identity in ids if identity in fragment['atom_ids']];own=evaluate(f'fragment-{index+1:02d}-own',real,False,fragment['charge'],fragment['multiplicity']);ghost=evaluate(f'fragment-{index+1:02d}-ghost',real,True,fragment['charge'],fragment['multiplicity']);records.append(dict(definition=fragment,own_basis_energy_hartree=own['energy_hartree'],full_basis_energy_hartree=ghost['energy_hartree'],own_point=own['name'],ghost_point=ghost['name']))
    uncorrected=full['energy_hartree']-sum(r['own_basis_energy_hartree'] for r in records);corrected=full['energy_hartree']-sum(r['full_basis_energy_hartree'] for r in records);bsse=corrected-uncorrected
    components=None
    if method not in {'HF','MP2'}:
        hybrid,terms=dft.libxc.parse_xc(METHODS[method]);components=[list(map(float,hybrid)),[[int(term),float(weight)] for term,weight in terms]]
    identity=dict(pyscf=pyscf.__version__,numpy=np.__version__,threads=settings['threads'],scf_energy_tolerance_hartree=1e-10,scf_gradient_tolerance=1e-6,dft_grid_level=None if method in {'HF','MP2'} else 3,libxc_version=None if method in {'HF','MP2'} else dft.libxc.__version__,resolved_xc_components=components,backend_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    result=dict(kind='molcpmpass_interaction',schema_version=1,normal=True,request=request,complex_energy_hartree=full['energy_hartree'],fragments=records,points=points,uncorrected_interaction_hartree=uncorrected,counterpoise_interaction_hartree=corrected,bsse_correction_hartree=bsse,uncorrected_interaction_kj_per_mol=uncorrected*HARTREE_KJMOL,counterpoise_interaction_kj_per_mol=corrected*HARTREE_KJMOL,counterpoise_interaction_ev=corrected*HARTREE_EV,bsse_correction_kj_per_mol=bsse*HARTREE_KJMOL,engine_identity=identity,scientifically_validated=False,
        scope='Boys–Bernardi counterpoise on explicit fragment states, frozen complex geometry and common basis. Ghosts keep basis functions and zero nuclear charge. MP2 is canonical closed-shell RHF-MP2; the checkpoint contains its SCF reference.',limitations=['Electronic interaction energy is not binding free energy or experimental affinity.','No deformation/relaxation, zero-point/thermal, solvent, empirical dispersion or sampling correction is added. MP2 includes only its defined second-order correlation.','Covalent cuts are not capped; their chemical interpretation and fragment electronic states require explicit review.','SCF convergence does not prove reference stability, basis convergence, correlation accuracy or research transferability.'],references=['https://github.com/pyscf/pyscf/blob/master/examples/gto/03-ghost_atom.py','https://doi.org/10.1080/00268977000101561'])
    validate_result(result);(root/'methods.json').write_text(json.dumps(dict(request=request,engine_identity=identity,scope=result['scope'],limitations=result['limitations']),indent=2)+'\n');(root/'progress.json').write_text(json.dumps(dict(completed_points=points,complete=True),indent=2)+'\n');return result

def validate_result(result):
    if not isinstance(result,dict) or result.get('kind')!='molcpmpass_interaction' or result.get('schema_version')!=1 or result.get('normal')is not True:raise ValueError('分片相互作用结果类型或状态未支持')
    q=normalize(result['request']);points=result['points'];fragments=result['fragments']
    if not isinstance(points,list) or len(points)!=1+2*len(q['fragments']) or len(fragments)!=len(q['fragments']):raise ValueError('分片结果点数不完整')
    for point in points:
        energy=point.get('energy_hartree');name=point.get('name','');path=point.get('path','')
        if point.get('scf_converged')is not True or isinstance(energy,bool) or not isinstance(energy,(float,int)) or not math.isfinite(energy) or not re.fullmatch(r'complex|fragment-\d{2}-(own|ghost)',name) or path!=name+'/point.json' or not re.fullmatch('[0-9a-f]{64}',point.get('sha256','')):raise ValueError('分片点状态、能量或来源路径无效')
        ref=point.get('reference_energy_hartree');corr=point.get('correlation_energy_hartree')
        if any(isinstance(x,bool) or not isinstance(x,(float,int)) or not math.isfinite(x) for x in [ref,corr]) or abs(ref+corr-energy)>1e-10 or q['settings']['method']!='MP2' and abs(corr)>1e-12:raise ValueError('参考与相关能不一致')
        if type(point.get('basis_functions'))is not int or not 1<=point['basis_functions']<=300 or type(point.get('electrons'))is not int or point['electrons']<1:raise ValueError('点的基函数或电子数无效')
    by_name={p['name']:p for p in points}
    if len(by_name)!=len(points) or 'complex' not in by_name:raise ValueError('分片点名称重复或缺少复合物')
    ids=[a['atom_id'] for a in q['atoms']];full=by_name['complex']
    if full['real_atom_ids']!=ids or full['ghost_atom_ids'] or full['charge']!=q['settings']['charge'] or full['multiplicity']!=q['settings']['multiplicity']:raise ValueError('复合物点身份或电子态不一致')
    expected_full_charges=[ATOMIC_NUMBERS[a['element']] for a in q['atoms']]
    if full['nuclear_charges']!=expected_full_charges or full['electrons']!=sum(expected_full_charges)-q['settings']['charge']:raise ValueError('复合物核电荷或电子数不一致')
    for i,(record,definition) in enumerate(zip(fragments,q['fragments'])):
        if record['definition']!=definition or record['own_point']!=f'fragment-{i+1:02d}-own' or record['ghost_point']!=f'fragment-{i+1:02d}-ghost':raise ValueError('分片定义或结果归属不一致')
        real=[v for v in ids if v in definition['atom_ids']]
        for role in ['own','ghost']:
            point=by_name[record[role+'_point']];ghost=[v for v in ids if v not in real] if role=='ghost' else []
            if point['real_atom_ids']!=real or point['ghost_atom_ids']!=ghost or point['charge']!=definition['charge'] or point['multiplicity']!=definition['multiplicity']:raise ValueError('分片原子/ghost 身份或电子态不一致')
            actual_atoms=q['atoms'] if role=='ghost' else [a for a in q['atoms'] if a['atom_id'] in real];expected_charges=[ATOMIC_NUMBERS[a['element']] if a['atom_id'] in real else 0 for a in actual_atoms]
            if point['nuclear_charges']!=expected_charges or point['electrons']!=sum(expected_charges)-definition['charge']:raise ValueError('ghost 核电荷或片段电子数不一致')
            energy=record['own_basis_energy_hartree' if role=='own' else 'full_basis_energy_hartree']
            if abs(energy-point['energy_hartree'])>1e-10:raise ValueError('分片能量与点记录不一致')
            if role=='ghost' and point['basis_functions']!=full['basis_functions']:raise ValueError('ghost 片段未保留完整复合物基组')
    uncorrected=full['energy_hartree']-sum(r['own_basis_energy_hartree'] for r in fragments);cp=full['energy_hartree']-sum(r['full_basis_energy_hartree'] for r in fragments)
    quantities=dict(complex_energy_hartree=full['energy_hartree'],uncorrected_interaction_hartree=uncorrected,counterpoise_interaction_hartree=cp,bsse_correction_hartree=cp-uncorrected,uncorrected_interaction_kj_per_mol=uncorrected*HARTREE_KJMOL,counterpoise_interaction_kj_per_mol=cp*HARTREE_KJMOL,counterpoise_interaction_ev=cp*HARTREE_EV,bsse_correction_kj_per_mol=(cp-uncorrected)*HARTREE_KJMOL)
    for name,expected in quantities.items():
        value=result.get(name)
        if isinstance(value,bool) or not isinstance(value,(float,int)) or not math.isfinite(value) or abs(value-expected)>1e-8:raise ValueError('分片结果能量恒等式或单位不一致：'+name)
    return result
