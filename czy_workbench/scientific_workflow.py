"""Append-only reconstruction/diagnostic/human-review evidence; no certification."""
from pathlib import Path
from datetime import datetime,timezone
from uuid import uuid4
import hashlib,json
from .core import atomic_json,sha256


def digest(value):return hashlib.sha256(json.dumps(value,sort_keys=True,ensure_ascii=False,allow_nan=False).encode()).hexdigest()


def read_events(directory):
    root=Path(directory)/'scientific_workflow';events=[];previous=None
    paths=sorted(root.glob('*.json'))
    if len(paths)>2000:raise ValueError('Scientific workflow exceeds 2000 events; archive separately')
    for path in paths:
        from .settings import read_json
        value=read_json(path);signature=value.pop('event_sha256',None)
        if value.get('schema_version')!=1 or value.get('previous_sha256')!=previous or digest(value)!=signature:raise ValueError('Scientific workflow evidence chain is invalid: '+str(path))
        value['event_sha256']=signature;events.append(value);previous=signature
    return events


def append(directory,event_type,payload):
    from .execution import ProjectLock
    # A separate short journal lock; never blocks a calculation lease owner.
    import fcntl
    root=Path(directory)/'scientific_workflow';root.mkdir(exist_ok=True)
    with (root/'.journal.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        events=read_events(directory);number=len(events)+1
        value={'schema_version':1,'sequence':number,'type':event_type,'utc':datetime.now(timezone.utc).isoformat(),
            'previous_sha256':events[-1]['event_sha256'] if events else None,'payload':payload}
        value['event_sha256']=digest(value);atomic_json(root/(str(number).zfill(8)+'_'+uuid4().hex+'.json'),value)
    return value


def sources(items):
    result=[]
    for path in items:
        path=Path(path).resolve(strict=True)
        if not path.is_file():raise ValueError('Evidence must be a regular file')
        result.append({'path':str(path),'sha256':sha256(path)})
    return result


def current_fingerprint(events):
    # Obsolete diagnostics remain auditable but do not poison a replacement.
    events=[next((e for e in reversed(events) if e['type']==kind),None) for kind in ('reconstruction','diagnostic')]
    events=[e for e in events if e is not None]
    evidence=[];errors=[]
    for event in events:
        if event['type'] not in ('reconstruction','diagnostic'):continue
        for item in event['payload'].get('sources',[]):
            try:
                observed=sha256(item['path'])
                if observed!=item['sha256']:errors.append('Changed evidence: '+item['path'])
            except OSError:observed=None;errors.append('Missing evidence: '+item['path'])
            evidence.append(dict(item,observed_sha256=observed))
    return digest({'evidence':evidence,'events':[e['event_sha256'] for e in events if e['type'] in ('reconstruction','diagnostic')]}),errors


def record_reconstruction(record):
    if record.get('kind')!='plumed' or record.get('arguments',[])[:1]!=['sum_hills']:return None
    if record.get('output_validation',{}).get('status')!='passed' or record.get('process_status')!='succeeded':return None
    directory=Path(record['directory']);events=read_events(directory)
    if any(e['type']=='reconstruction' for e in events):return None
    refs=[directory/'fes.dat']+[directory/v['staged'] for v in record.get('inputs',[])]
    return append(directory,'reconstruction',{'sources':sources(refs),'program_sha256':record.get('program_sha256'),
        'arguments':record['arguments'],'units':'As defined by PLUMED input; user must verify','scope':'FES reconstruction completed; sampling and scientific conclusions remain unchecked'})


def record_diagnostic(directory,result,source_paths):
    events=read_events(directory)
    if not any(e['type']=='reconstruction' for e in events):raise ValueError('此任务没有重建证据；请先完成 sum_hills')
    _,errors=current_fingerprint([e for e in events if e['type']=='reconstruction'])
    if errors:raise ValueError('; '.join(errors))
    refs=sources(source_paths)
    reconstructed={r['sha256'] for e in events if e['type']=='reconstruction' for r in e['payload']['sources'] if Path(r['path']).name=='fes.dat'}
    if not reconstructed.intersection(r['sha256'] for r in refs):raise ValueError('诊断没有引用此任务的重建自由能面')
    return append(directory,'diagnostic',{'sources':refs,'result':result,'scope':'Same-grid FES difference diagnostic only; no automatic convergence conclusion'})


def state(directory):
    events=read_events(directory);fingerprint,errors=current_fingerprint(events)
    _,recon_errors=current_fingerprint([e for e in events if e['type']=='reconstruction'])
    recon=any(e['type']=='reconstruction' for e in events);diags=[e for e in events if e['type']=='diagnostic'];reviews=[e for e in events if e['type']=='human_review']
    latest=reviews[-1] if reviews else None
    valid=bool(latest and latest['payload']['evidence_fingerprint']==fingerprint and not errors)
    review=('accepted_for_recorded_scope' if latest['payload']['decision']=='accept' else 'rejected_for_recorded_scope') if valid else ('invalidated' if latest else 'not_performed')
    return {'schema_version':1,'reconstruction':'evidence_changed' if recon and recon_errors else ('reconstructed' if recon else 'not_recorded'),
        'diagnostics':'evidence_changed' if diags and errors else ('recorded' if diags else 'not_performed'),
        'scientific_review':review,'review':latest['payload'] if latest else None,'evidence_fingerprint':fingerprint,
        'errors':errors,'events':len(events),'scientifically_validated':False,
        'scope':'Reviewer identity is self-declared local metadata, not an authenticated signature or general certification'}


def human_review(directory,reviewer,decision,scope,rationale,confirmed=False):
    if not confirmed:raise ValueError('需审核者明确确认')
    if decision not in ('accept','reject'):raise ValueError('审核结论只能为 accept/reject')
    if any(not isinstance(v,str) or not v.strip() for v in (reviewer,scope,rationale)):raise ValueError('需填写审核者、审核范围与判断依据')
    current=state(directory)
    if current['reconstruction']!='reconstructed' or current['diagnostics']!='recorded' or current['errors']:raise ValueError('必须先有完整且未变更的重建与诊断证据')
    return append(directory,'human_review',{'reviewer':reviewer.strip(),'decision':decision,'scope':scope.strip(),
        'rationale':rationale.strip(),'explicit_human_confirmation':True,'evidence_fingerprint':current['evidence_fingerprint'],
        'identity_assurance':'self_declared_local_user','scientifically_validated':False})
