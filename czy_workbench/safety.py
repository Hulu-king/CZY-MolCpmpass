"""Read-only scientific-input seals and diagnostic records; no parameter repair."""
from pathlib import Path
import hashlib
import json
import math
import os
import re
import shutil
from .core import sha256, atomic_json


def workflow_seal(project, config, commands, sources=()):
    root = Path(project).expanduser().resolve()
    paths = {p.resolve() for pattern in ('*.mdp','*.top','*.itp','*.gro','*.pdb','*.mol2','*.frcmod','*.tpr','*.cpt') for p in root.glob(pattern) if p.is_file()}
    paths.update(Path(p).expanduser().resolve() for p in sources if str(p).strip() and Path(p).is_file())
    engine = config.get('gmx_path','')
    binary = Path(engine) if Path(engine).is_file() else Path(shutil.which(engine) or '/nonexistent')
    if not binary.is_file(): raise ValueError('Cannot seal GROMACS executable')
    paths.add(binary.resolve())
    topdir = binary.resolve().parents[1]/'share/gromacs/top'
    pending = [p for p in paths if p.suffix in ('.top','.itp')]
    while pending:
        path = pending.pop()
        for name in re.findall(r'^\s*#include\s+["<]([^">]+)',path.read_text(errors='replace'),re.M):
            candidates = [path.parent/name,root/name]+[Path(v)/name for v in os.environ.get('GMXLIB','').split(os.pathsep) if v]+[topdir/name]
            child = next((p.resolve() for p in candidates if p.is_file()),None)
            if child is None: raise ValueError('Unresolved topology dependency: '+name)
            if child not in paths:
                paths.add(child); pending.append(child)
        if len(paths)>2000: raise ValueError('Too many workflow dependencies to seal')
    files = [{'path':str(p),'sha256':sha256(p)} for p in sorted(paths)]
    value = {'schema_version':1,'project':str(root),'config':config,'commands':commands,'files':files,
             'external_sources':[str(v) for v in sources], 'engine_path':str(binary.resolve()),
             'environment':{k:os.environ.get(k,'') for k in ('GMXLIB','PLUMED_KERNEL','LD_LIBRARY_PATH')},
             'scope':'Step retry input identity; not physical checkpoint compatibility or scientific validation'}
    value['digest'] = hashlib.sha256(json.dumps(value,sort_keys=True,ensure_ascii=False).encode()).hexdigest()
    return value


def verify_workflow(state, project, config):
    if state.get('status') == 'running':
        raise ValueError('上次状态仍为运行中；请先核对进程和检查点，不会自动重复提交。')
    seal = state.get('integrity')
    if not isinstance(seal,dict) or seal.get('schema_version') != 1:
        raise ValueError('旧记录没有完整输入校验；可查看原记录，但不能自动续跑。请在新目录重新准备或人工核查。')
    previous = dict(seal); digest = previous.pop('digest',None)
    expected = hashlib.sha256(json.dumps(previous,sort_keys=True,ensure_ascii=False).encode()).hexdigest()
    if expected != digest: raise ValueError('续跑校验记录已改变')
    if str(Path(project).resolve()) != seal['project'] or config != seal['config'] or state.get('commands') != seal['commands']:
        raise ValueError('项目、参数或命令已改变，请创建新运行，不能沿用旧状态。')
    for item in seal['files']:
        p = Path(item['path'])
        if not p.is_file() or sha256(p) != item['sha256']:
            raise ValueError('续跑输入或程序已改变：'+str(p))
    current = workflow_seal(project,config,state['commands'],seal.get('external_sources',[]))
    if current != seal:raise ValueError('依赖集合、符号链接目标或执行环境已改变，请创建新运行。')
    return True


def charge_diagnostic(path, destination):
    path = Path(path)
    charges, section = [], ''
    for line in path.read_text().splitlines():
        clean = line.split(';',1)[0].strip()
        if clean.startswith('['): section = clean.strip('[] ').strip().lower(); continue
        if section == 'atoms' and clean and not clean.startswith('#'):
            tokens = clean.split()
            if len(tokens)<7: raise ValueError('Incomplete ITP atom record')
            value = float(tokens[6])
            if not math.isfinite(value): raise ValueError('Nonfinite atomic charge')
            charges.append(value)
    if not charges: raise ValueError('No atom charges')
    result = {'source':str(path.resolve()),'sha256':sha256(path),'atom_count':len(charges),
              'sum_charge_e':math.fsum(charges),'modified':False,
              'note':'No automatic rounding: verify intended molecular charge, parameter source and all grompp warnings.'}
    atomic_json(destination,result)
    return result


def capture_project_inputs(record,directory):
    """Protect pre-existing native-workflow files before legacy generators run."""
    import shutil
    root=Path(directory).resolve();dest=Path(record['directory'])/'original_project_inputs'
    paths=sorted({p for pattern in ('*.mdp','*.top','*.itp','*.gro','*.pdb','*.mol2','*.frcmod','*.tpr','*.cpt') for p in root.glob(pattern) if p.is_file()})
    if sum(p.stat().st_size for p in paths)>512*1024*1024:raise ValueError('原项目输入快照超过 512 MiB，请使用新的工作目录，避免覆盖已有研究文件。')
    result=[]
    for source in paths:
        relative=source.relative_to(root);target=dest/relative;target.parent.mkdir(parents=True,exist_ok=True)
        digest=sha256(source);shutil.copy2(source,target)
        if sha256(target)!=digest or sha256(source)!=digest:raise ValueError('输入在保护快照期间改变：'+str(source))
        result.append({'source':str(source),'snapshot':str(target.relative_to(Path(record['directory']))),'sha256':digest})
    record['project_input_snapshots']=result


def finish_project_inputs(record):
    import difflib
    root=Path(record['directory']);changes=[]
    for item in record.get('project_input_snapshots',[]):
        original=root/item['snapshot'];source=Path(item['source'])
        if not original.is_file() or sha256(original)!=item['sha256']:raise ValueError('Protected original snapshot was changed')
        after=sha256(source) if source.is_file() else None
        if after!=item['sha256']:
            entry=dict(item,after_sha256=after,original_preserved=True)
            if source.suffix not in ('.tpr','.cpt') and source.is_file() and max(source.stat().st_size,original.stat().st_size)<1024*1024:
                diff=''.join(difflib.unified_diff(original.read_text(errors='replace').splitlines(True),source.read_text(errors='replace').splitlines(True),fromfile='protected_original',tofile='workflow_result'))
                path=root/('input-diff-'+str(len(changes)+1)+'.txt');path.write_text(diff);entry['diff']=path.name
            changes.append(entry)
    record['project_input_changes']=changes
    record['project_input_policy']='Original snapshots retained; all changed pre-existing native workflow inputs are listed with hashes and text diffs where applicable.'


def write_scientific_text(path,text,reason):
    """Explicit editor/template save with immutable revision evidence."""
    import difflib
    import shutil
    import uuid
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    revision=None
    if path.exists() and path.read_text(encoding='utf-8')!=text:
        revision=path.parent/'.molcpmpass_revisions'/uuid.uuid4().hex;revision.mkdir(parents=True,exist_ok=False)
        before=sha256(path);shutil.copy2(path,revision/path.name)
        if sha256(path)!=before or sha256(revision/path.name)!=before:raise ValueError('Original changed during revision save')
        diff=''.join(difflib.unified_diff(path.read_text().splitlines(True),text.splitlines(True),fromfile='original',tofile='edited'))
        (revision/'changes.diff').write_text(diff)
        atomic_json(revision/'revision.json',{'schema_version':1,'source':str(path.resolve()),'before_sha256':before,
            'after_sha256':hashlib.sha256(text.encode()).hexdigest(),'reason':reason,'original_preserved':True})
    temporary=path.with_name('.'+path.name+'.'+__import__('uuid').uuid4().hex+'.tmp')
    try:temporary.write_text(text,encoding='utf-8');temporary.replace(path)
    finally:temporary.unlink(missing_ok=True)
    return str(revision) if revision else None
