"""Periodic structures retain lattice, site identities, units and explicit transformations."""
from pathlib import Path
import copy,hashlib,json,math,uuid

def constraint_records(atoms):
    import numpy as np
    records=[]
    for constraint in atoms.constraints:
        value=constraint.todict();name=value['name'];kwargs=value['kwargs']
        if name not in {'FixAtoms','FixCartesian','FixScaled'}:raise ValueError('当前晶体档案尚未核验此约束，不能静默丢弃：'+name)
        records.append(dict(name=name,kwargs={k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in kwargs.items()}))
    return records

def restore_constraints(records,count):
    import numpy as np
    from ase.constraints import FixAtoms,FixCartesian,FixScaled
    if not isinstance(records,list):raise ValueError('周期位点约束格式无效')
    values=[]
    for record in records:
        if not isinstance(record,dict) or record.get('name') not in {'FixAtoms','FixCartesian','FixScaled'}:raise ValueError('周期位点约束未支持')
        name=record['name'];kwargs=record.get('kwargs',{});indices=kwargs.get('indices') if name=='FixAtoms' else kwargs.get('a')
        indices=[indices] if type(indices)is int else indices
        if not isinstance(indices,list) or any(type(i)is not int or not 0<=i<count for i in indices) or len(set(indices))!=len(indices):raise ValueError('位点约束索引无效')
        if name=='FixAtoms':values.append(FixAtoms(indices=indices))
        else:
            mask=kwargs.get('mask')
            if not isinstance(mask,list) or len(mask)!=3 or any(type(v)is not bool for v in mask):raise ValueError('位点约束方向无效')
            values.append((FixCartesian if name=='FixCartesian' else FixScaled)(indices,mask=mask))
    return values

def validate(document):
    import numpy as np
    from ase.data import atomic_numbers
    if not isinstance(document,dict) or document.get('kind')!='molcpmpass_crystal' or document.get('schema_version')!=1 or document.get('coordinate_unit')!='angstrom':raise ValueError('周期结构版本或单位未支持')
    lattice=np.asarray(document.get('lattice_angstrom'),dtype=float);fractional=np.asarray(document.get('fractional_coordinates'),dtype=float);symbols=document.get('symbols');ids=document.get('atom_ids');pbc=document.get('pbc')
    if lattice.shape!=(3,3) or not np.isfinite(lattice).all() or not 1e-4<float(np.linalg.det(lattice))<1e10:raise ValueError('晶胞需要有限、右手且非退化的三个晶格矢量')
    if not isinstance(symbols,list) or not 1<=len(symbols)<=10000 or any(s not in atomic_numbers or atomic_numbers[s]<1 for s in symbols):raise ValueError('周期元素或原子数未支持')
    if fractional.shape!=(len(symbols),3) or not np.isfinite(fractional).all() or np.max(np.abs(fractional))>1e6:raise ValueError('分数坐标维度或数值无效')
    if not isinstance(ids,list) or len(ids)!=len(symbols) or any(not isinstance(i,str) or not i for i in ids) or len(set(ids))!=len(ids):raise ValueError('周期原子身份无效')
    if not isinstance(pbc,list) or len(pbc)!=3 or any(type(v)is not bool for v in pbc) or not any(pbc):raise ValueError('请明确保留周期方向；此结构不是有限分子档案')
    masses=np.asarray(document.get('masses_amu',[1.]*len(symbols)),dtype=float)
    if masses.shape!=(len(symbols),) or not np.isfinite(masses).all() or (masses<=0).any():raise ValueError('周期原子质量无效')
    moments=np.asarray(document.get('initial_magnetic_moments_muB',[0.]*len(symbols)),dtype=float)
    charges=np.asarray(document.get('initial_charges_e',[0.]*len(symbols)),dtype=float)
    if moments.shape not in {(len(symbols),),(len(symbols),3)} or not np.isfinite(moments).all() or charges.shape!=(len(symbols),) or not np.isfinite(charges).all():raise ValueError('周期磁矩或初始电荷记录无效')
    restore_constraints(document.get('site_constraints',[]),len(symbols))
    return document

def to_atoms(document):
    from ase import Atoms
    validate(document)
    atoms=Atoms(symbols=document['symbols'],scaled_positions=document['fractional_coordinates'],cell=document['lattice_angstrom'],pbc=document['pbc'])
    if 'masses_amu' in document:atoms.set_masses(document['masses_amu'])
    if 'initial_magnetic_moments_muB' in document:atoms.set_initial_magnetic_moments(document['initial_magnetic_moments_muB'])
    if 'initial_charges_e' in document:atoms.set_initial_charges(document['initial_charges_e'])
    atoms.set_constraint(restore_constraints(document.get('site_constraints',[]),len(atoms)))
    return atoms

def from_atoms(atoms,*,ids=None,provenance=None):
    occupancy=atoms.info.get('occupancy',{})
    if any(len(v)!=1 or abs(next(iter(v.values()))-1)>1e-8 for v in occupancy.values()):raise ValueError('CIF 含部分占据或无序位点；请先建立明确的有序模型，不能自动取主要组分')
    return validate(dict(kind='molcpmpass_crystal',schema_version=1,coordinate_unit='angstrom',lattice_angstrom=atoms.cell.array.tolist(),
        fractional_coordinates=atoms.get_scaled_positions(wrap=False).tolist(),symbols=atoms.get_chemical_symbols(),pbc=list(map(bool,atoms.pbc)),
        atom_ids=ids if ids is not None else [uuid.uuid4().hex for _ in atoms],masses_amu=atoms.get_masses().tolist(),initial_magnetic_moments_muB=atoms.get_initial_magnetic_moments().tolist(),initial_charges_e=atoms.get_initial_charges().tolist(),site_constraints=constraint_records(atoms),provenance=provenance or {}))

def read_structure(path,index=None):
    from ase.io import read
    path=Path(path)
    if not path.is_file() or path.stat().st_size>32*1024*1024:raise ValueError('晶体文件不存在或超过导入上限')
    stat=path.stat();raw=path.read_bytes();proof=dict(path=str(path.resolve()),sha256=hashlib.sha256(raw).hexdigest())
    if path.suffix.lower()=='.json':
        document=validate(json.loads(raw,parse_constant=lambda value:(_ for _ in ()).throw(ValueError('晶体档案含非有限数值'))));document=copy.deepcopy(document);document['import_source']=proof;return document
    formats={'.cif':'cif','.vasp':'vasp','.extxyz':'extxyz','.xyz':'extxyz'};format='vasp' if path.name.upper() in {'POSCAR','CONTCAR'} else formats.get(path.suffix.lower())
    if format is None:raise ValueError('请选择 CIF、POSCAR/CONTCAR、VASP、扩展 XYZ 或原生晶体档案')
    if format=='cif' and (b'_atom_site_moment' in raw.lower() or b'_space_group_magn' in raw.lower()):raise ValueError('磁性 CIF 尚未核验磁对称性读取，不能静默丢弃磁矩')
    models=read(str(path),index=':',format=format)
    if index is None and len(models)!=1:raise ValueError(f'文件包含 {len(models)} 个模型；请指定模型序号，不能静默选最后一条')
    selected=0 if index is None else index
    if type(selected)is not int or not 0<=selected<len(models):raise ValueError('周期模型序号无效')
    after=path.stat()
    if (stat.st_ino,stat.st_size,stat.st_mtime_ns)!=(after.st_ino,after.st_size,after.st_mtime_ns):raise ValueError('读取期间晶体来源变化')
    atoms=models[selected];source_record=Path(str(path)+'.source.json');ids=None
    if source_record.is_file():
        import numpy as np
        if source_record.stat().st_size>32*1024*1024:raise ValueError('晶体来源记录过大')
        receipt=json.loads(source_record.read_text());original=receipt.get('document')
        if original is not None:
            original_atoms=to_atoms(original)
            if receipt.get('export_sha256')!=proof['sha256'] or original_atoms.get_chemical_symbols()!=atoms.get_chemical_symbols() or not np.allclose(original_atoms.cell.array,atoms.cell.array,atol=1e-4) or not np.allclose(original_atoms.positions,atoms.positions,atol=1e-4):raise ValueError('晶体来源记录与导入内容不一致，未静默沿用原子身份或周期方向')
            atoms.pbc=original_atoms.pbc;ids=original['atom_ids']
            atoms.set_masses(original_atoms.get_masses());atoms.set_initial_magnetic_moments(original_atoms.get_initial_magnetic_moments());atoms.set_initial_charges(original_atoms.get_initial_charges())
            atoms.set_constraint(original_atoms.constraints)
    return from_atoms(atoms,ids=ids,provenance=dict(import_source=proof,model_index=selected,model_count=len(models)))

def describe(document,symprec=.01):
    import numpy as np,ase,spglib
    atoms=to_atoms(document);symmetry=None
    if not math.isfinite(symprec) or not 1e-6<=symprec<=.2:raise ValueError('对称性容差须为 1e-6–0.2 Å')
    if all(document['pbc']):
        dataset=spglib.get_symmetry_dataset((atoms.cell.array,atoms.get_scaled_positions(wrap=False),atoms.numbers),symprec=symprec)
        if dataset:symmetry=dict(international=dataset.international,number=int(dataset.number),hall=dataset.hall,wyckoffs=list(dataset.wyckoffs),equivalent_atoms=list(map(int,dataset.equivalent_atoms)))
    bandpath=None
    if all(document['pbc']):
        try:
            band=atoms.cell.bandpath(npoints=60,pbc=atoms.pbc);x,ticks,labels=band.get_linear_kpoint_axis()
            bandpath=dict(path=band.path,scaled_kpoints=band.kpts.tolist(),axis_inverse_angstrom=x.tolist(),tick_positions_inverse_angstrom=ticks.tolist(),labels=labels,
                cell_angstrom=band.cell.array.tolist(),source='ASE Bravais-lattice path transformed to the actual reciprocal cell; k coordinates remain explicit.')
        except (ValueError,RuntimeError):pass
    return dict(document=document,formula=atoms.get_chemical_formula(),atom_count=len(atoms),volume_angstrom3=float(atoms.get_volume()),
        cell_lengths_angstrom=list(map(float,atoms.cell.lengths())),cell_angles_degree=list(map(float,atoms.cell.angles())),
        reciprocal_vectors_inverse_angstrom=(2*np.pi*np.linalg.inv(atoms.cell.array).T).tolist(),symmetry=symmetry,symprec_angstrom=symprec,
        bandpath=bandpath,ase_version=ase.__version__,spglib_version=spglib.__version__,
        symmetry_scope='Geometry at the explicit tolerance; not a relaxed phase, disorder model or thermodynamic stability proof.')

def transform(document,action,settings):
    import numpy as np
    from ase.build import make_supercell,surface
    atoms=to_atoms(document);ids=document['atom_ids'];provenance=dict(parent_document_sha256=hashlib.sha256(json.dumps(document,sort_keys=True).encode()).hexdigest(),operation=action,settings=settings)
    if action=='supercell':
        matrix=np.asarray(settings['matrix'])
        if matrix.shape!=(3,3) or not np.isfinite(matrix).all() or not np.equal(matrix,np.round(matrix)).all() or not 1<=round(float(np.linalg.det(matrix)))<=1000:raise ValueError('超胞矩阵需要正行列式的 3×3 整数矩阵')
        if len(atoms)*round(float(np.linalg.det(matrix)))>10000:raise ValueError('超胞原子数超过 10000')
        atoms.new_array('site_index',np.arange(len(atoms)));new=make_supercell(atoms,matrix.astype(int),wrap=False)
        new_ids=[]
        for position,index in zip(new.positions,new.arrays['site_index']):
            shift=(position-atoms.positions[index])@np.linalg.inv(atoms.cell.array);integer=np.rint(shift).astype(int)
            if not np.allclose(shift,integer,atol=1e-7):raise ValueError('超胞原子映射无法还原到整数平移')
            new_ids.append(ids[index]+':'+','.join(map(str,integer)))
        constraints=[]
        for record in document.get('site_constraints',[]):
            item=copy.deepcopy(record);key='indices' if item['name']=='FixAtoms' else 'a';original=item['kwargs'][key];original=[original] if type(original)is int else original
            item['kwargs'][key]=[i for i,parent in enumerate(new.arrays['site_index']) if int(parent) in original];constraints.append(item)
        new.set_constraint(restore_constraints(constraints,len(new)))
        return from_atoms(new,ids=new_ids,provenance=provenance)
    if action=='lattice':
        cell=np.asarray(settings['lattice_angstrom'],dtype=float)
        if cell.shape!=(3,3):raise ValueError('晶胞需三个三维晶格矢量')
        preserve=settings.get('preserve','fractional')
        if preserve not in {'fractional','cartesian'}:raise ValueError('请选择保留分数或笛卡尔坐标')
        atoms.set_cell(cell,scale_atoms=preserve=='fractional');return from_atoms(atoms,ids=ids,provenance=provenance)
    if action=='substitute':
        selected=settings['atom_ids'];symbol=settings['element']
        if not selected or any(i not in ids for i in selected):raise ValueError('请选择当前位点的稳定身份')
        from ase.data import atomic_masses,atomic_numbers
        if symbol not in atomic_numbers or atomic_numbers[symbol]<1:raise ValueError('替换元素符号无效')
        masses=atoms.get_masses()
        for identity in selected:index=ids.index(identity);atoms[index].symbol=symbol;masses[index]=atomic_masses[atomic_numbers[symbol]]
        atoms.set_masses(masses)
        return from_atoms(atoms,ids=ids,provenance=provenance)
    if action=='vacancy':
        selected=settings['atom_ids']
        if not selected or any(i not in ids for i in selected) or len(set(selected))!=len(selected) or len(selected)>=len(ids):raise ValueError('空位选择无效')
        keep=[i for i,v in enumerate(ids) if v not in selected];return from_atoms(atoms[keep],ids=[ids[i] for i in keep],provenance=provenance)
    if action=='slab':
        if atoms.constraints:raise ValueError('构建晶面前请先另存并明确解除位点约束；当前不猜测旋转后的约束方向')
        indices=settings['miller'];layers=settings['layers'];vacuum=settings['vacuum_angstrom']
        if not isinstance(indices,list) or len(indices)!=3 or any(type(i)is not int or abs(i)>12 for i in indices) or not any(indices) or type(layers)is not int or not 1<=layers<=30 or not 5<=vacuum<=100:raise ValueError('晶面、层数或真空参数无效')
        if len(atoms)*layers>10000:raise ValueError('表面原子数超过上限')
        atoms.new_array('site_index',np.arange(len(atoms)));new=surface(atoms,indices,layers,vacuum=vacuum,periodic=False)
        new_ids=[ids[parent]+':slab:'+str(i) for i,parent in enumerate(new.arrays['site_index'])]
        provenance['miller_basis']='Miller indices refer to the supplied lattice basis; use a reviewed conventional cell when required.'
        return from_atoms(new,ids=new_ids,provenance=provenance)
    if action=='freeze':
        from ase.constraints import FixAtoms
        selected=settings['atom_ids']
        if not selected or any(i not in ids for i in selected):raise ValueError('请选择要优化冻结的当前位点')
        fixed={i for c in atoms.constraints if isinstance(c,FixAtoms) for i in c.index};fixed.update(ids.index(i) for i in selected)
        atoms.set_constraint([c for c in atoms.constraints if not isinstance(c,FixAtoms)]+[FixAtoms(indices=sorted(fixed))]);return from_atoms(atoms,ids=ids,provenance=provenance)
    if action=='clear_constraints':atoms.set_constraint([]);return from_atoms(atoms,ids=ids,provenance=provenance)
    if action in {'site','site_component'}:
        identity=settings['atom_id'];index=ids.index(identity)
        if action=='site_component':
            component=settings['component'];number=settings['value']
            if type(component)is not int or not 0<=component<=2 or not math.isfinite(number):raise ValueError('位点分量编辑无效')
            position=atoms.get_scaled_positions(wrap=False)[index].copy();position[component]=number
        else:position=settings['fractional_position']
        fraction=atoms.get_scaled_positions(wrap=False);fraction[index]=position;atoms.set_scaled_positions(fraction);return from_atoms(atoms,ids=ids,provenance=provenance)
    raise ValueError('未支持的周期结构操作')

def export_structure(document,path):
    from ase.io import write
    path=Path(path)
    if path.exists() or Path(str(path)+'.source.json').exists():raise ValueError('目标已存在，请选择新名称')
    atoms=to_atoms(document)
    if path.suffix.lower()=='.json':
        with path.open('x') as stream:json.dump(document,stream,ensure_ascii=False,allow_nan=False,indent=2)
    elif path.suffix.lower()=='.cif':
        with path.open('xb') as stream:write(stream,atoms,format='cif',wrap=False)
    elif path.suffix.lower() in {'.vasp',''}:
        with path.open('x') as stream:write(stream,atoms,format='vasp',direct=True,sort=False)
    elif path.suffix.lower()=='.extxyz':
        with path.open('x') as stream:write(stream,atoms,format='extxyz')
    else:raise ValueError('导出格式未支持')
    with Path(str(path)+'.source.json').open('x') as stream:json.dump(dict(document=document,atom_ids=document['atom_ids'],provenance=document.get('provenance'),export_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),coordinate_unit='angstrom'),stream,ensure_ascii=False,indent=2)
    return dict(path=str(path),sha256=hashlib.sha256(path.read_bytes()).hexdigest())

def execute(request):
    operation=request['action']
    if operation=='periodic_result':
        path=Path(request['path'])
        if not path.is_file() or path.stat().st_size>32*1024*1024:raise ValueError('周期结果不存在或过大')
        before=path.stat();raw=path.read_bytes();after=path.stat()
        if (before.st_ino,before.st_size,before.st_mtime_ns)!=(after.st_ino,after.st_size,after.st_mtime_ns):raise ValueError('读取期间周期结果变化')
        result=json.loads(raw,parse_constant=lambda v:(_ for _ in ()).throw(ValueError('周期结果含非有限数值')))
        validate_periodic_data(result);result.update(source=str(path.resolve()),source_sha256=hashlib.sha256(raw).hexdigest());return result
    if operation=='inspect_models':
        path=Path(request['path'])
        if not path.is_file() or path.stat().st_size>32*1024*1024:raise ValueError('晶体来源不存在或过大')
        proof=hashlib.sha256(path.read_bytes()).hexdigest()
        if path.suffix.lower()=='.json':return dict(models=[dict(index=0,label='原生晶体档案')],sha256=proof)
        from ase.io import read
        format='vasp' if path.name.upper() in {'POSCAR','CONTCAR'} or path.suffix.lower()=='.vasp' else {'.cif':'cif','.extxyz':'extxyz','.xyz':'extxyz'}.get(path.suffix.lower())
        if format is None:raise ValueError('周期文件格式未支持')
        models=read(str(path),index=':',format=format)
        if not 1<=len(models)<=1000:raise ValueError('周期模型数超出 1–1000 上限')
        if hashlib.sha256(path.read_bytes()).hexdigest()!=proof:raise ValueError('列出模型期间来源变化')
        return dict(models=[dict(index=i,label=f'{i+1} · {a.get_chemical_formula()} · {len(a)} 位点') for i,a in enumerate(models)],sha256=proof)
    if operation=='read':
        if request.get('expected_source_sha256') and hashlib.sha256(Path(request['path']).read_bytes()).hexdigest()!=request['expected_source_sha256']:raise ValueError('选择模型后来源已变化，请重新读取')
        return describe(read_structure(request['path'],request.get('model_index')))
    if operation=='describe':return describe(request['document'],request.get('symprec',.01))
    if operation=='example':
        from ase.build import bulk
        kind=request['example']
        if kind=='silicon':atoms=bulk('Si','diamond',a=5.43)
        elif kind=='diamond':atoms=bulk('C','diamond',a=3.5668)
        elif kind=='copper':atoms=bulk('Cu','fcc',a=3.6)
        elif kind=='helium':
            from ase import Atoms
            atoms=Atoms('He',positions=[[0,0,0]],cell=[4,4,4],pbc=True)
        else:raise ValueError('材料示例未支持')
        return describe(from_atoms(atoms,provenance=dict(example=kind,scope='Declared model/example, not a relaxed or experimentally accepted phase.')))
    if operation=='export':return export_structure(request['document'],request['path'])
    return describe(transform(request['document'],operation,request.get('settings',{})))

def validate_periodic_data(result):
    import numpy as np
    if not isinstance(result,dict) or result.get('kind')!='molcpmpass_periodic_result' or result.get('schema_version')!=1 or result.get('engine') not in {'PySCF-PBC','ASE-EMT'}:raise ValueError('周期结果类型或版本未支持')
    if result.get('normal')is not True or type(result.get('optimized'))is not bool or isinstance(result.get('energy_ev'),bool) or not isinstance(result.get('energy_ev'),(int,float)) or not math.isfinite(result['energy_ev']):raise ValueError('周期结果缺少明确状态或有效能量')
    validate(result['document'])
    if result.get('source_document') is not None:
        validate(result['source_document'])
        if result['document']['atom_ids']!=result['source_document']['atom_ids'] or result['document']['symbols']!=result['source_document']['symbols']:raise ValueError('周期优化结果改变了原子身份或元素')
    if result['engine']=='PySCF-PBC':
        if result.get('scf_converged')is not True or result['optimized']:raise ValueError('当前周期 DFT 结果 SCF/优化状态不一致')
        if abs(result['energy_hartree']*27.211386245988-result['energy_ev'])>1e-5:raise ValueError('周期能量单位不一致')
        study=result.get('numerical_convergence')
        if study is not None:
            try:from .periodic_convergence import specification,summarize
            except ImportError:from periodic_convergence import specification,summarize
            axis,levels,tolerance=specification(result['settings']);rows=study['rows'];expected=summarize(rows,len(result['document']['symbols']),tolerance)
            if type(study.get('passed'))is not bool or study['passed']!=expected['passed'] or study['axis']!=axis or [r['mesh'] for r in rows]!=levels or abs(rows[-1]['energy_ev']-result['energy_ev'])>1e-8 or study['differences_mev_per_atom']!=expected['differences_mev_per_atom'] or study.get('tolerance_mev_per_atom')!=tolerance:raise ValueError('周期网格收敛状态或能量不一致')
        if result.get('bands'):
            band=result['bands'];values=np.asarray(band['energies_ev'],dtype=float);axis=band['path']['axis_inverse_angstrom']
            if values.ndim!=2 or values.shape[0]!=len(axis) or not np.isfinite(values).all() or not np.isfinite(axis).all():raise ValueError('能带数值或路径维度无效')
    else:
        force=np.asarray(result.get('forces_ev_per_angstrom'),dtype=float);stress=np.asarray(result.get('stress_ev_per_angstrom3'),dtype=float)
        if force.shape!=(len(result['document']['symbols']),3) or stress.shape!=(6,) or not np.isfinite(force).all() or not np.isfinite(stress).all():raise ValueError('金属势力或应力数据无效')
        if result['optimized'] and result.get('optimizer_converged')is not True:raise ValueError('周期优化标志缺少收敛证据')
    return result
