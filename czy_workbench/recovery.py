"""Local process reconciliation and sealed, non-appending GROMACS continuation.

Only mdrun steps observed by this application before launch are eligible. This
never guesses a checkpoint/TPR pairing and never appends to the original outputs.
"""
from pathlib import Path
import json
import math
import os
import re
import uuid
from . import core
from .execution import ExecutionSpec,run_capture,ProjectLock


def process_identity(pid):
    try:
        text=Path(f'/proc/{pid}/stat').read_text();tail=text[text.rindex(')')+2:].split()
        return {'pid':pid,'start_ticks':tail[19], 'boot_id':Path('/proc/sys/kernel/random/boot_id').read_text().strip()}
    except FileNotFoundError:return None
    except (OSError,ValueError,IndexError) as exc:return {'pid':pid,'unavailable':str(exc)}


def observe_process(identity):
    if not identity:return {'status':'unknown','reason':'No recorded process identity; manual review required'}
    now=process_identity(identity['pid'])
    if now is None:return {'status':'not_present','identity':identity}
    if 'unavailable' in now or 'unavailable' in identity:return {'status':'unknown','identity':identity,'observed':now}
    return {'status':'same_process' if now==identity else 'pid_reused','identity':identity,'observed':now}


def reconcile(record):
    value=observe_process(record.get('process_identity'))
    return {'schema_version':1,'run_id':record['id'],'original_status':record['status'],'process':value,
        'action':'observe_only','automatic_submission':False,'scientifically_validated':False}


def _option(args,key,default):
    if key not in args:return default
    i=args.index(key)
    if i+1==len(args):raise ValueError('Missing argument: '+key)
    return args[i+1]


def begin_step(record,spec,cwd):
    args=spec['arguments']
    if not args or args[0]!='mdrun':return
    # External bias, QM/MM, replicas and rerun jobs need additional state. They
    # are explicitly ineligible rather than being restarted without that state.
    blocked=set(args)&{'-plumed','-multidir','-rerun','-table','-tablep','-tableb'}
    work=Path(cwd).resolve();base=_option(args,'-deffnm','md')
    if Path(base).name!=base:blocked.add('nonlocal deffnm')
    tpr=work/_option(args,'-s',base+'.tpr')
    if not tpr.is_file():return
    if record.get('kind')=='cp2k_qmmm':blocked.add('QM/MM external state')
    checkpoint=work/_option(args,'-cpo',base+'.cpt')
    linked=[]
    if not blocked:
        probe=run_capture(ExecutionSpec('ldd',[core.executable(spec['program'])],environment=core.environment(spec['program'],record['threads'])),timeout=15)
        if probe.returncode and 'not a dynamic executable' not in probe.stderr:raise ValueError('Cannot seal linked engine libraries')
        names=set(re.findall(r'=>\s+(/\S+)|^\s*(/\S+)\s+\(',probe.stdout,re.M))
        paths=sorted({str(Path(a or b).resolve()) for a,b in names})
        linked=[{'path':path,'sha256':core.sha256(path)} for path in paths]
    contract={'schema_version':2,'linked_libraries':linked,'tpr':str(tpr.resolve()),'tpr_sha256':core.sha256(tpr),
        'engine':core.executable(spec['program']),'engine_sha256':core.sha256(core.executable(spec['program'])),
        'checkpoint':str(checkpoint.absolute()),'cwd':str(work),'arguments':args,
        'environment':{k:core.environment(spec['program'],record['threads']).get(k,'') for k in ('LD_LIBRARY_PATH','PLUMED_KERNEL','OMP_NUM_THREADS')},
        'eligible':not blocked,'ineligible_reasons':sorted(blocked),
        'started_epoch':__import__('time').time(),
        'preexisting_checkpoint_sha256':core.sha256(checkpoint) if checkpoint.is_file() else None}
    record.setdefault('checkpoint_contracts',[]).append(contract)


def _dump(program,flag,path):
    result=run_capture(ExecutionSpec(program,['dump',flag,str(path)]),timeout=30)
    if result.returncode:raise ValueError('GROMACS cannot read checkpoint/input: '+result.stderr[-1500:])
    return result.stdout


def checkpoint_observation(contract):
    if contract.get('schema_version')!=2:raise ValueError('Checkpoint contract lacks current engine-library identity; manual review required')
    if not contract['eligible']:raise ValueError('Additional state not supported: '+', '.join(contract['ineligible_reasons']))
    pairs=[(contract['tpr'],contract['tpr_sha256']),(contract['engine'],contract['engine_sha256'])]+[(v['path'],v['sha256']) for v in contract['linked_libraries']]
    for path,digest in pairs:
        if core.sha256(path)!=digest:raise ValueError('Sealed TPR or engine changed: '+path)
    cp=Path(contract['checkpoint']);before=core.sha256(cp)
    if before==contract.get('preexisting_checkpoint_sha256'):raise ValueError('Checkpoint was not updated by the observed step')
    cpt=_dump(contract['engine'],'-cp',cp)
    tpr=_dump(contract['engine'],'-s',contract['tpr'])
    def number(pattern,text):
        match=re.search(pattern,text,re.M)
        if not match:raise ValueError('Unrecognized GROMACS state; retain data for manual review')
        value=float(match[1])
        if not math.isfinite(value):raise ValueError('Nonfinite checkpoint metadata')
        return value
    step=int(number(r'^step\s*=\s*(\d+)',cpt));time=number(r'^t\s*=\s*(\S+)',cpt)
    atoms=int(number(r'^#atoms\s*=\s*(\d+)',cpt))
    tpr_atoms=int(number(r'^\s*natoms\s*=\s*(\d+)',tpr))
    nsteps=int(number(r'^\s*nsteps\s*=\s*(-?\d+)',tpr));initial=int(number(r'^\s*init-step\s*=\s*(\d+)',tpr))
    if atoms!=tpr_atoms or atoms<1:raise ValueError('Checkpoint atom count differs from sealed TPR')
    if step<initial or (nsteps>=0 and step>initial+nsteps):raise ValueError('Checkpoint step outside sealed TPR range')
    if core.sha256(cp)!=before:raise ValueError('Checkpoint changed while inspected')
    return {'path':str(cp),'sha256':before,'step':step,'time_ps':time,'atoms':atoms,
        'target_step':None if nsteps<0 else initial+nsteps,'remaining':nsteps<0 or step<initial+nsteps,
        'checkpoint_dump_sha256':__import__('hashlib').sha256(cpt.encode()).hexdigest()}


def finish_checkpoints(record):
    for contract in record.get('checkpoint_contracts',[]):
        try:contract['observation']=checkpoint_observation(contract)
        except (OSError,ValueError) as exc:contract['inspection_error']=str(exc)


def prepare_continuation(record,parent,index=-1):
    if record.get('import_provenance') or (Path(record['directory'])/'import_provenance.json').exists():raise ValueError('Imported packages are view-only; do not execute recorded programs')
    contracts=record.get('checkpoint_contracts',[])
    if not contracts:raise ValueError('没有运行前封存的 TPR / 检查点关系，不能自动判断续跑兼容性。')
    contract=contracts[index]
    observed=observe_process(record.get('process_identity'))
    if observed['status'] in ('same_process','unknown') and record['status']=='running':raise ValueError('原运行仍活动或身份不明，拒绝重复执行。')
    lock=ProjectLock()
    if not lock.acquire(contract['cwd']):raise ValueError('原项目仍有执行器持锁')
    try:
        snapshot=contract.get('observation')
        current=checkpoint_observation(contract)
        if not snapshot:
            if record['status']!='running' or observed['status'] not in ('not_present','pid_reused'):raise ValueError('缺少已验证检查点或原进程状态未知')
            # Reconcile a crashed app into a new observation, never rewrite the
            # original persisted running record or infer a successful finish.
            snapshot=current
            inspection=Path(record['directory'])/('recovery-inspection-'+uuid.uuid4().hex+'.json')
            core.atomic_json(inspection,{'source_run_sha256':core.sha256(Path(record['directory'])/'run.json'),'process':observed,'checkpoint':snapshot,'action':'inspection_only'})
        if current!=snapshot:raise ValueError('检查点或输入已改变，需要新运行和独立核查')
        if not current['remaining']:raise ValueError('检查点已达到 TPR 终点，无需恢复；延长模拟应作为新方案准备。')
        current_env=core.environment(contract['engine'],record['threads'])
        if any(current_env.get(k,'')!=v for k,v in contract['environment'].items()):raise ValueError('恢复环境与原运行不一致')
        claim=Path(record['directory'])/('continuation-'+snapshot['sha256']+'.json')
        with claim.open('x') as stream:json.dump({'status':'preparing','source_id':record['id']},stream)
        # The claim is durable: interruptions cannot silently launch a second job.
        try:
            args=['mdrun','-s','continuation.tpr','-cpi','continuation.cpt','-deffnm','continued','-noappend']
            old=contract['arguments']
            for key in ('-ntmpi','-ntomp','-nb','-pme','-bonded','-update','-pin','-dlb','-npme'):
                if key in old:args.extend([key,_option(old,key,'')])
            if '-reprod' in old:args.append('-reprod')
            new=core.new_run(parent,'gromacs_continuation',contract['engine'],args,
                files=[{'source':contract['tpr'],'relative':'continuation.tpr'},
                       {'source':contract['checkpoint'],'relative':'continuation.cpt'}],threads=record['threads'])
            new['continuation_of']={'run_id':record['id'],'checkpoint':snapshot,'claim':str(claim),'mode':'fresh_directory_noappend','thermodynamic_parameter_changes':False,'target':'Original sealed TPR endpoint; operational stop limits such as -maxh/-nsteps are not re-applied'}
            new['expected_outputs']=[{'glob':'continued.part*.log','format':'gromacs_log'},{'glob':'continued.part*.gro'},{'path':'continued.cpt'}]
            core.atomic_json(Path(new['directory'])/'run.json',new)
            core.atomic_json(claim,{'status':'prepared','run_directory':new['directory'],'run_id':new['id']})
            return new
        except BaseException:
            # Retain an interrupted claim for reconciliation rather than repeat.
            raise
    finally:lock.release()
