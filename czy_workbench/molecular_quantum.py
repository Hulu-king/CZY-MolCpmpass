"""Explicit molecular input projection and bounded quantum-output readers."""
from __future__ import annotations

import math
import copy
import json
from pathlib import Path
import re
try:from .molecular_geometry import normalize_constraints,constraint_observations
except ImportError:from molecular_geometry import normalize_constraints,constraint_observations

ATOMIC_NUMBERS={'H':1,'He':2,'Li':3,'Be':4,'B':5,'C':6,'N':7,'O':8,'F':9,'Ne':10,
    'Na':11,'Mg':12,'Al':13,'Si':14,'P':15,'S':16,'Cl':17,'Ar':18,'Br':35,'I':53}
CP2K_VALENCE={'H':1,'B':3,'C':4,'N':5,'O':6,'F':7,'Si':4,'P':5,'S':6,'Cl':7,'Br':7,'I':7}


def validate_quantum_draft(value, *, engines=None, tasks=None, complete=False):
    """Validate passive UI state, including unfinished text, without approving a calculation."""
    keys={'engine','task','charge_text','multiplicity_text','method','basis','threads','max_steps','options'}
    if engines is None:engines=('cp2k','gaussian','orca','pyscf')
    if tasks is None:tasks=('opt','sp','freq','optfreq','excited','scan','neb','ts')
    if not isinstance(value,dict):raise ValueError('工作档案中的量化设置须为对象')
    if set(value)-keys or complete and set(value)!=keys:raise ValueError('量化设置快照字段无效或不完整')
    for key,choices in [('engine',engines),('task',tasks)]:
        if key in value and (not isinstance(value[key],str) or value[key]not in choices):
            raise ValueError('量化设置快照含不支持的引擎或任务')
    for key in ('charge_text','multiplicity_text','method','basis'):
        if key in value and (not isinstance(value[key],str) or len(value[key])>32767):
            raise ValueError('量化设置快照的文本无效或过长')
    for key,limit,message in [('threads',64,'量化设置线程数须为 1–64 的整数'),
            ('max_steps',2000,'工作档案中的量化优化步数须为 1–2000 的整数')]:
        if key in value and (type(value[key])is not int or not 1<=value[key]<=limit):raise ValueError(message)
    if 'options'in value and not isinstance(value['options'],dict):raise ValueError('量化附加设置快照须为对象')
    try:
        encoded=json.dumps(value,ensure_ascii=False,allow_nan=False)
        result=json.loads(encoded)
    except (ValueError,TypeError,RecursionError)as exc:raise ValueError('量化设置快照必须使用有限的 JSON 数据')from exc
    if result!=value:raise ValueError('量化设置快照必须使用有限的 JSON 数据')
    if len(encoded.encode('utf-8'))>16*1024*1024:raise ValueError('量化设置快照超过 16 MiB')
    return result


def remap_quantum_atom_order(options,source_ids,graph):
    """Rebind current draft indices; never rewrite calculated or endpoint-source records."""
    target=graph.get('atom_ids')
    def invalid():raise ValueError('计算设置的原子编号与稳定身份不一致，请先核对扫描和 NEB 端点')
    if (not isinstance(source_ids,list) or not isinstance(target,list)
            or not 1<=len(source_ids)<=500 or len(source_ids)!=len(target)
            or any(not isinstance(i,str) or not i for i in source_ids+target)
            or len(set(source_ids))!=len(source_ids) or set(source_ids)!=set(target)):
        invalid()
    if not isinstance(options,dict):invalid()
    result=copy.deepcopy(options)
    if source_ids==target:return result
    index={identity:n for n,identity in enumerate(target)}
    if 'scan' in result or 'scan_atom_ids' in result:
        from .electronic_options import normalize_scan,scan_axes
        raw=result.get('scan');normalize_scan(raw,len(source_ids))
        axes=scan_axes(raw);groups=result.get('scan_atom_ids')
        if not isinstance(groups,list):invalid()
        if 'axes' not in raw:groups=[groups]
        if len(groups)!=len(axes):invalid()
        for axis,group in zip(axes,groups):
            if (not isinstance(group,list) or any(not isinstance(i,str) or i not in index for i in group)
                    or group!=[source_ids[i] for i in axis['atom_indices']]):invalid()
            axis['atom_indices']=[index[identity]for identity in group]
    if 'neb' in result:
        neb=result['neb'];end=neb.get('end_atoms')if isinstance(neb,dict)else None
        if (not isinstance(end,list) or len(end)!=len(target) or any(not isinstance(a,dict) for a in end)):
            invalid()
        identities=[a.get('atom_id')for a in end]
        if (any(not isinstance(i,str) for i in identities) or len(set(identities))!=len(target)
                or set(identities)!=set(target)):invalid()
        atoms=graph.get('atoms');isotopes=graph.get('isotope_numbers')
        if not isinstance(atoms,list) or not isinstance(isotopes,list) or len(atoms)!=len(target) or len(isotopes)!=len(target):invalid()
        for atom in end:
            n=index[atom['atom_id']]
            if (atom.get('element')!=atoms[n]['element'] or type(atom.get('isotope',0))is not int
                    or atom.get('isotope',0)!=isotopes[n]
                    or any(type(atom.get(k))not in {int,float} or not math.isfinite(atom[k]) or abs(atom[k])>10000 for k in ('x','y','z'))):
                invalid()
        by_id={a['atom_id']:a for a in end};neb['end_atoms']=[by_id[identity]for identity in target]
    return result


def validate_state(atoms,charge,multiplicity):
    if type(charge) is not int or type(multiplicity) is not int or multiplicity<1:
        raise ValueError('请明确填写整数总电荷和正整数自旋多重度')
    if not atoms or len(atoms)>500:
        raise ValueError('此分子输入向导接受 1–500 个显式原子')
    if any(a['element'] not in ATOMIC_NUMBERS for a in atoms):
        raise ValueError('此输入向导尚未核验当前元素；可在原有计算输入页使用进阶输入')
    if any(not math.isfinite(float(a[k])) for a in atoms for k in ('x','y','z')):
        raise ValueError('坐标包含非有限值')
    electrons=sum(ATOMIC_NUMBERS[a['element']] for a in atoms)-charge
    unpaired=multiplicity-1
    if electrons<1 or unpaired>electrons or (electrons-unpaired)%2:
        raise ValueError('总电子数与多重度奇偶不匹配，请核对电子态')
    return electrons


def build_input(atoms,settings,frozen_indices=(),*,frame_atoms=None):
    charge=settings.get('charge');multiplicity=settings.get('multiplicity')
    validate_state(atoms,charge,multiplicity)
    frozen=sorted(set(frozen_indices))
    if any(type(i) is not int or not 0<=i<len(atoms) for i in frozen):
        raise ValueError('冻结原子索引无效')
    engine=settings.get('engine','cp2k');task=settings.get('task','opt')
    if frame_atoms is not None and engine!='cp2k':raise ValueError('固定非周期计算盒仅属于 CP2K 输入')
    if engine!='pyscf' and any(a.get('isotope',0) for a in atoms):raise ValueError('当前同位素质量投影通过 PySCF 执行，其他引擎输入尚未投影同位素，不能静默忽略')
    if task not in {'sp','opt','freq','optfreq','excited','scan','neb','irc','ts'}:
        raise ValueError('未知计算类型')
    try:from .electronic_options import normalize_options
    except ImportError:from electronic_options import normalize_options
    options=normalize_options(settings,len(atoms))
    if engine!='pyscf' and options['dft_grid_level'] is not None:raise ValueError('DFT 原子积分网格等级属于 PySCF 设置；其他引擎不能静默忽略，请先在电子结构选项改回默认')
    if engine!='pyscf' and options['stability']['mode']!='none':raise ValueError('此 SCF 稳定性路线通过 PySCF 执行，其他引擎不能静默忽略该请求')
    if engine!='pyscf' and (task in {'excited','scan','neb','irc','ts'} or options['solvent']['model']!='none' or options['fields']['kinds']):
        raise ValueError('此溶剂、激发态、扫描和体数据工作流目前通过 PySCF 执行，请选择该引擎')
    numeric_constraints=settings.get('internal_constraints',[])
    if not isinstance(numeric_constraints,list):raise ValueError('内坐标约束格式无效')
    proxy_ids=[str(i) for i in range(len(atoms))];rows=[]
    for row in numeric_constraints:
        if not isinstance(row,dict):raise ValueError('内坐标约束格式无效')
        indices=row.get('atom_indices',[])
        if not isinstance(indices,list) or any(type(i)is not int or not 0<=i<len(atoms) for i in indices):raise ValueError('内坐标约束索引无效')
        rows.append(dict(kind=row.get('kind'),atom_ids=[str(i) for i in indices],target=row.get('target')))
    constraints=normalize_constraints(rows,proxy_ids)
    if task=='scan':
        from .electronic_options import validate_scan_constraints
        validate_scan_constraints(options['scan'],numeric_constraints,frozen,len(atoms))
    if constraints and task not in {'opt','scan'}:raise ValueError('此向导的内坐标约束仅用于结构优化；单点/完整正常模式请先明确解除约束')
    if constraints and engine=='cp2k':
        raise ValueError('当前 CP2K 向导尚未核验内坐标等式约束，不能静默忽略；请使用分子力场约束优化或导出 Gaussian/ORCA 约束输入')
    threads=settings.get('threads',2)
    if type(threads) is not int or not 1<=threads<=64:
        raise ValueError('线程数须为 1–64')
    if frozen and task in {'freq','optfreq'}:
        raise ValueError('此向导不将冻结结构的频率分析当作完整正常模式计算，请先明确取消冻结')
    method=settings.get('method','PBE' if engine=='cp2k' else 'B3LYP')
    basis=settings.get('basis','DZVP-MOLOPT-SR-GTH' if engine=='cp2k' else 'def2SVP')
    if not re.fullmatch(r'[A-Za-z0-9+_*(),.-]{1,64}',method) or not re.fullmatch(r'[A-Za-z0-9+_*(),.-]{1,64}',basis):
        raise ValueError('方法和基组须为单个明确的名称')
    coords=lambda a:' '.join(f'{float(a[k]):.10f}' for k in ('x','y','z'))
    metadata={'engine':engine,'task':task,'charge':charge,'multiplicity':multiplicity,
        'method':method,'basis':basis,'atom_order':[a['element'] for a in atoms],
        'coordinate_unit':'angstrom','frozen_indices_zero_based':frozen}
    metadata['internal_constraints_zero_based']=numeric_constraints
    if engine=='pyscf':
        if method.upper() not in {'HF','PBE','B3LYP','PBE0','CAM-B3LYP','WB97X'}:raise ValueError('当前 PySCF 路线支持 HF、PBE、B3LYP、PBE0、CAM-B3LYP 和 WB97X')
        if method.upper() in {'CAM-B3LYP','WB97X'} and (task not in {'sp','excited'} or multiplicity!=1 or options['solvent']['model']!='none'):raise ValueError('CAM-B3LYP/WB97X 当前仅开放气相闭壳层单点和垂直响应')
        if task=='ts' and frozen:raise ValueError('当前完整鞍点 Hessian 路线不混用冻结自由度')
        payload=dict(atoms=atoms,settings=settings,frozen_indices=frozen)
        if task=='irc' and frozen:raise ValueError('当前 IRC 路线不混用冻结自由度')
        if task=='neb':
            if frozen:raise ValueError('当前 NEB 路线不混用冻结自由度')
            payload['end_atoms']=settings.get('neb',{}).get('end_atoms')
            if not isinstance(payload['end_atoms'],list):raise ValueError('请明确读取 NEB 终点档案')
        import json
        return dict(filename='pyscf_request.json',text=json.dumps(payload,ensure_ascii=False,allow_nan=False,indent=2)+'\n',metadata=metadata)
    optimization_steps=None
    if engine in {'gaussian','orca'} and task in {'opt','optfreq'}:
        optimization_steps=settings.get('max_steps',500)
        if type(optimization_steps) is not int or not 1<=optimization_steps<=2000:
            raise ValueError('优化步数上限须为 1–2000 的整数')
        metadata['max_steps']=optimization_steps
    if engine=='gaussian':
        keyword={'sp':'SP','opt':'Opt','freq':'Freq','optfreq':'Opt Freq'}[task]
        if task in {'opt','optfreq'}:
            keyword=f'Opt=(MaxCycles={optimization_steps})'+(' Freq' if task=='optfreq' else '')
        if constraints:
            observed=constraint_observations([[a[k] for k in ('x','y','z')] for a in atoms],proxy_ids,constraints)
            if any(not r['satisfied'] for r in observed):raise ValueError('Gaussian 冻结当前内坐标前，请先把几何调整/优化到约束目标；不会把目标值静默换成当前值')
            keyword=f'Opt=(ModRedundant,MaxCycles={optimization_steps})'
        text=f'%nprocshared={threads}\n%mem=4GB\n%chk=molecule.chk\n#p {method}/{basis} {keyword} SCF=Tight NoSymm\n\nMolCpmpass molecular input\n\n{charge} {multiplicity}\n'
        text+='\n'.join(a['element']+(' -1 ' if i in frozen else ' 0 ') + coords(a) for i,a in enumerate(atoms))+'\n\n'
        if constraints:text+='\n'.join(r['kind']+' '+' '.join(str(int(i)+1) for i in r['atom_ids'])+' F' for r in constraints)+'\n\n'
        return {'filename':'molecule.gjf','text':text,'metadata':metadata}
    if engine=='orca':
        keyword={'sp':'SP','opt':'Opt','freq':'Freq','optfreq':'Opt Freq'}[task]
        text=f'! {method} {basis} {keyword} TightSCF\n%pal nprocs {threads} end\n%maxcore 2000\n'
        if task in {'opt','optfreq'} or frozen or constraints:
            text+='%geom\n'
            if task in {'opt','optfreq'}:text+=f' MaxIter {optimization_steps}\n'
            if frozen or constraints:
                text+=' Constraints\n'+''.join('  { C '+str(i)+' C }\n' for i in frozen)
                text+=''.join('  { '+r['kind']+' '+' '.join(r['atom_ids'])+f" {r['target']:.10f} C }}\n" for r in constraints)
                text+=' end\n'
            text+='end\n'
        text+=f'* xyz {charge} {multiplicity}\n'+'\n'.join(a['element']+' '+coords(a) for a in atoms)+'\n*\n'
        return {'filename':'molecule.inp','text':text,'metadata':metadata}
    if engine!='cp2k' or method!='PBE' or basis!='DZVP-MOLOPT-SR-GTH':
        raise ValueError('此 CP2K 分子向导目前采用明确的 PBE / DZVP-MOLOPT-SR-GTH；其他设置使用原有进阶输入')
    if task not in {'sp','opt'}:
        raise ValueError('CP2K 此分子向导支持单点和几何优化；频率任务请使用明确的进阶输入')
    if any(a['element'] not in CP2K_VALENCE for a in atoms):
        raise ValueError('当前元素没有已登记的 GTH-PBE 势')
    # GTH replaces the core electrons. The requested spin must fit the
    # electrons treated explicitly by the potentials written below.
    valence_electrons=sum(CP2K_VALENCE[a['element']] for a in atoms)-charge
    unpaired=multiplicity-1
    if valence_electrons<1 or unpaired>valence_electrons or (valence_electrons-unpaired)%2:
        raise ValueError('所选 GTH 赝势的价电子数与电荷或多重度不匹配，请核对电子态')
    frame=atoms if frame_atoms is None else frame_atoms
    validate_state(frame,charge,multiplicity)
    if [(a['element'],a.get('isotope',0)) for a in frame]!=[(a['element'],a.get('isotope',0)) for a in atoms]:
        raise ValueError('CP2K 固定计算盒来源的原子数、元素或核素与分子不一致')
    if any(a.get('atom_id') is not None and b.get('atom_id') is not None and a['atom_id']!=b['atom_id'] for a,b in zip(atoms,frame)):
        raise ValueError('CP2K 固定计算盒来源的原子身份不一致')
    span=[max(float(a[k]) for a in frame)-min(float(a[k]) for a in frame) for k in ('x','y','z')]
    # The WAVELET Poisson solver in the configured CP2K build requires a
    # cubic cell. Preserve one explicit translation for the round trip.
    lengths=[max(12.,*(2*v+12. for v in span))]*3
    shift=[lengths[i]/2-(max(float(a[k]) for a in frame)+min(float(a[k]) for a in frame))/2 for i,k in enumerate(('x','y','z'))]
    metadata.update(coordinate_translation_angstrom=shift,cell_angstrom=lengths)
    run_type='GEO_OPT' if task=='opt' else 'ENERGY_FORCE'
    metadata['run_type']=run_type
    text=f'''&GLOBAL
  PROJECT molecule
  RUN_TYPE {run_type}
  PRINT_LEVEL LOW
&END GLOBAL
&FORCE_EVAL
  METHOD QUICKSTEP
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    CHARGE {charge}
    MULTIPLICITY {multiplicity}
    UKS {'TRUE' if multiplicity>1 else 'FALSE'}
    &MGRID
      CUTOFF 300
      REL_CUTOFF 40
    &END MGRID
    &POISSON
      PERIODIC NONE
      PSOLVER WAVELET
    &END POISSON
    &SCF
      EPS_SCF 1.0E-6
      MAX_SCF 100
      SCF_GUESS ATOMIC
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_SINGLE_INVERSE
      &END OT
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      ABC {' '.join(f'{v:.8f}' for v in lengths)}
      PERIODIC NONE
    &END CELL
    &COORD
'''
    text+='\n'.join('      '+a['element']+' '+' '.join(f'{float(a[k])+shift[j]:.10f}' for j,k in enumerate(('x','y','z'))) for a in atoms)+'\n    &END COORD\n'
    for element in dict.fromkeys(a['element'] for a in atoms):
        text+=f'    &KIND {element}\n      BASIS_SET {basis}\n      POTENTIAL GTH-PBE-q{CP2K_VALENCE[element]}\n    &END KIND\n'
    text+='  &END SUBSYS\n&END FORCE_EVAL\n'
    if task=='opt':
        steps=settings.get('max_steps',200)
        if type(steps) is not int or not 1<=steps<=2000:raise ValueError('量化优化步数须为 1–2000')
        text+=f'&MOTION\n  &GEO_OPT\n    OPTIMIZER BFGS\n    MAX_ITER {steps}\n    MAX_FORCE 4.5E-4\n  &END GEO_OPT\n'
        if frozen:
            text+='  &CONSTRAINT\n    &FIXED_ATOMS\n      COMPONENTS_TO_FIX XYZ\n      LIST '+' '.join(str(i+1) for i in frozen)+'\n    &END FIXED_ATOMS\n  &END CONSTRAINT\n'
        text+='  &PRINT\n    &TRAJECTORY\n      FORMAT XYZ\n      &EACH\n        GEO_OPT 1\n      &END EACH\n    &END TRAJECTORY\n  &END PRINT\n&END MOTION\n'
    return {'filename':'input.inp','text':text,'metadata':metadata}


def last_xyz(path):
    path=Path(path)
    if path.stat().st_size>100*1024*1024:
        raise ValueError('分子优化轨迹超过 100 MiB，请使用轨迹工具')
    lines=path.read_text().splitlines();cursor=0;frames=[]
    while cursor<len(lines):
        if not lines[cursor].strip():cursor+=1;continue
        count=int(lines[cursor]);cursor+=1
        if not 1<=count<=500 or cursor+count>=len(lines):raise ValueError('XYZ 帧截断或原子数无效')
        comment=lines[cursor];cursor+=1;atoms=[]
        for line in lines[cursor:cursor+count]:
            tokens=line.split()
            if len(tokens)!=4:raise ValueError('XYZ 行格式无效')
            p=[float(v) for v in tokens[1:]]
            if any(not math.isfinite(v) for v in p):raise ValueError('XYZ 含非有限坐标')
            atoms.append(dict(element=tokens[0],x=p[0],y=p[1],z=p[2]))
        cursor+=count;frames.append({'atoms':atoms,'comment':comment})
    if not frames:raise ValueError('没有完整 XYZ 帧')
    return {'frames':len(frames),**frames[-1]}


def cp2k_coordinates(path,metadata,source_atoms):
    result=last_xyz(path);atoms=result['atoms']
    if [a['element'] for a in atoms]!=[a['element'] for a in source_atoms]:
        raise ValueError('优化坐标的原子数、元素或顺序与源分子不一致')
    shift=metadata['coordinate_translation_angstrom']
    for a in atoms:
        for i,k in enumerate(('x','y','z')):a[k]-=shift[i]
    for index in metadata.get('frozen_indices_zero_based',[]):
        if max(abs(atoms[index][k]-source_atoms[index][k]) for k in ('x','y','z'))>2e-5:
            raise ValueError('量化优化的冻结原子发生位移')
    return result


def read_quantum_output(path,job_index=None):
    import hashlib
    from .molecular_results import parse_output_jobs
    path=Path(path)
    if path.stat().st_size>32*1024*1024:raise ValueError('此结果预览入口上限为 32 MiB')
    identity=lambda stat:(stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)
    before=identity(path.stat());raw=path.read_bytes();after=identity(path.stat())
    if before!=after:raise ValueError('读取期间量化来源已变化，请计算结束或保存稳定副本后再读取')
    text=raw.decode('utf-8',errors='replace')
    if path.suffix.lower()=='.json':
        import json
        data=json.loads(text,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('量化结果含非有限 JSON 数值')))
        if not isinstance(data,dict) or data.get('kind')!='molcpmpass_electronic_result' or data.get('schema_version')!=1 or data.get('engine') not in {'PySCF','CP2K'}:raise ValueError('未识别或不支持此量化结果版本')
        if data.get('energy_unit')!='hartree' or data.get('coordinate_unit')!='angstrom' or data.get('frequency_unit')!='cm^-1':raise ValueError('量化结果单位未支持')
        required=['atoms','energies','frequencies','energy_hartree','method','basis','charge','multiplicity','normal_modes','scf_converged','normal','optimized','stationary_geometry']
        if data['engine']=='PySCF':required+=['pyscf_version','basis_functions','mulliken_charges_e','orbitals']
        if any(key not in data for key in required):raise ValueError(data['engine']+' 结果字段不完整')
        def finite_tree(value):
            if isinstance(value,float) and not math.isfinite(value):raise ValueError('量化结果含非有限数值')
            if isinstance(value,dict):
                for item in value.values():finite_tree(item)
            if isinstance(value,list):
                for item in value:finite_tree(item)
        finite_tree(data)
        if not isinstance(data['atoms'],list) or not 1<=len(data['atoms'])<=(100 if data['engine']=='PySCF' else 500):raise ValueError(data['engine']+' 结果原子数无效')
        validate_state(data['atoms'],data['charge'],data['multiplicity'])
        from .electronic_results import validate_result
        validate_result(data,sum(ATOMIC_NUMBERS[a['element']] for a in data['atoms'])-data['charge'])
        data.update(source=str(path),source_sha256=hashlib.sha256(raw).hexdigest(),
            adoption_eligible=bool(data['normal'] and data['scf_converged'] and (data['optimized'] or data.get('saddle_optimization',{}).get('final_hessian_first_order_verified')) and data['atoms']))
        return data
    if 'SCF Done:' in text or 'Entering Gaussian' in text:
        engine='Gaussian'
    elif 'O   R   C   A' in text or 'ORCA TERMINATED' in text:
        engine='ORCA'
    elif 'CP2K' in text and 'FORCE_EVAL' in text:
        from .core import parse_cp2k_output
        from .quality import cp2k_method
        parsed=parse_cp2k_output(path);method=cp2k_method(text)
        if before!=identity(path.stat()):raise ValueError('读取期间 CP2K 来源已变化')
        if parsed['invalid_energy_tokens']:raise ValueError('CP2K 输出含无效能量数值')
        return dict(engine='CP2K',energies=parsed['energies_hartree'],energy_unit='hartree',frequencies=[],
            normal=parsed['program_ended'] and not parsed['scf_failure'] and not parsed['aborted'],optimized=method['run_type']=='GEO_OPT' and method['status']=='passed',
            atoms=[],source=str(path),source_sha256=hashlib.sha256(raw).hexdigest(),scf_failed=parsed['scf_failure'])
    else:
        raise ValueError('未识别为已支持的 Gaussian / ORCA / CP2K 输出')
    jobs=parse_output_jobs(text,engine,ATOMIC_NUMBERS)
    selected=len(jobs)-1 if job_index is None else job_index
    if type(selected)is not int or not 0<=selected<len(jobs):raise ValueError('所选输出作业编号无效')
    return dict(jobs[selected],jobs=jobs,selected_job_index=selected,source=str(path),source_sha256=hashlib.sha256(raw).hexdigest(),
        scope='Bounded G/O text preview with observed native boundaries; not a general wavefunction parser')


def snapshot_quantum_output(result,parent):
    """Keep the exact parsed bytes in a new, non-overwriting source directory."""
    import hashlib,json,uuid
    source=Path(result['source']);stat=source.stat()
    if stat.st_size>32*1024*1024:raise ValueError('量化来源超过此预览入口上限')
    raw=source.read_bytes();current=source.stat()
    if (stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)!=(current.st_ino,current.st_size,current.st_mtime_ns,current.st_ctime_ns) or hashlib.sha256(raw).hexdigest()!=result['source_sha256']:
        raise ValueError('解析后量化来源已变化，未建立结果副本，请重新导入稳定来源')
    directory=Path(parent)/('quantum_source_'+uuid.uuid4().hex);directory.mkdir(parents=True,exist_ok=False)
    target=directory/('source'+source.suffix)
    with target.open('xb') as stream:stream.write(raw)
    proof=dict(original_path=str(source.resolve()),snapshot_path=str(target),sha256=result['source_sha256'],bytes=len(raw),
        selected_job_index=result.get('selected_job_index'),source_original_modified=False)
    if result.get('engine')=='PySCF' and result.get('fields'):
        proof['field_artifacts']=[];proof['unavailable_fields']=[];total=0
        for field in result['fields']:
            name=field.get('path');relative=Path(name) if isinstance(name,str) else Path('')
            if not name or relative.is_absolute() or len(relative.parts)!=1 or relative.suffix.lower()!='.cube':raise ValueError('体数据来源路径无效')
            original=source.parent/relative
            if not original.is_file():proof['unavailable_fields'].append(name);continue
            stat=original.stat()
            if stat.st_size>64*1024*1024 or total+stat.st_size>256*1024*1024:raise ValueError('体数据副本超过当前导入上限')
            field_raw=original.read_bytes();after=original.stat()
            if (stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)!=(after.st_size,after.st_mtime_ns,after.st_ctime_ns) or hashlib.sha256(field_raw).hexdigest()!=field.get('sha256'):raise ValueError('体数据在计算后已变化，未建立不一致副本')
            total+=len(field_raw);copied=directory/relative
            with copied.open('xb') as stream:stream.write(field_raw)
            proof['field_artifacts'].append(dict(name=name,snapshot_path=str(copied),sha256=field['sha256'],bytes=len(field_raw)))
    with (directory/'manifest.json').open('x',encoding='utf-8') as stream:json.dump(proof,stream,ensure_ascii=False,indent=2)
    return proof
