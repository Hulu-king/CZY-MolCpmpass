"""Preview by default; remove only an explicitly approved, unchanged cleanup manifest."""
import argparse,hashlib,json,os,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).parent));from inspect_cleanup import CANDIDATES,sha,within
def main():
    p=argparse.ArgumentParser();p.add_argument('plan');p.add_argument('--approved-sha256',required=True);p.add_argument('--apply',action='store_true');a=p.parse_args();source=Path(a.plan).resolve();raw=source.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=a.approved_sha256:raise SystemExit('Approved cleanup plan hash does not match')
    plan=json.loads(raw);assert Path(plan['root']).resolve()==ROOT and not plan['loader_errors'] and not plan['backlinks'] and not plan['active_dependencies'],'Dependency checks did not pass'
    groups=[g for g in plan['groups'] if not g['blocked']];allowed={g['path'] for g in groups};assert allowed<=set(CANDIDATES)
    roots=[ROOT/n for n in allowed];expected={r['path']:r for r in plan['files'] if r['candidate'] in allowed};actual=set()
    for folder in roots:
        assert folder.is_dir() and not folder.is_symlink(),'Cleanup root changed'
        for parent,dirs,files in os.walk(folder,followlinks=False):
            for name in dirs+files:actual.add(str((Path(parent)/name).relative_to(ROOT)))
    assert actual==set(expected),'Cleanup file set changed after approval'
    for name,row in expected.items():
        path=ROOT/name;assert not Path(name).is_absolute() and '..' not in Path(name).parts and within(path.parent.resolve(),ROOT)
        s=path.lstat();assert (s.st_dev,s.st_ino,s.st_mode,s.st_size,s.st_mtime_ns,s.st_nlink)==(row['device'],row['inode'],row['mode'],row['size'],row['mtime_ns'],row['links']),name+' changed'
        if row['type']=='file':assert sha(path)==row['sha256'],name+' content changed'
        elif row['type']=='symlink':assert os.readlink(path)==row['target'],name+' target changed'
    for row in plan['preserved_build_metadata']:assert sha(source.parent/row['preserved'])==row['sha256'],'Preserved build metadata changed'
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():continue
        try:
            executable=(proc/'exe').resolve()
            if any(within(executable,r) for r in roots):raise SystemExit('A running executable uses a cleanup directory')
            maps=(proc/'maps').read_text(errors='replace')
            if any(str(r)+'/' in maps for r in roots):raise SystemExit('A running process maps a file in a cleanup directory')
        except (OSError,PermissionError):pass
    if not a.apply:print(json.dumps(dict(status='preview_only',verified_entries=len(expected),estimated_reclaimable_bytes=sum(g['estimated_reclaimable_bytes'] for g in groups))));return
    receipt=source.parent/'applied.json';assert not receipt.exists(),'Cleanup already recorded'
    progress=source.parent/'deletion-progress.jsonl'
    with progress.open('x') as log:
        for name in sorted(expected,key=lambda n:(len(Path(n).parts),n),reverse=True):
            path=ROOT/name;row=expected[name]
            path.rmdir() if row['type']=='directory' else path.unlink()
            log.write(json.dumps(dict(path=name,removed=True))+'\n')
        for folder in sorted(roots,key=lambda r:len(r.parts),reverse=True):folder.rmdir()
    result=dict(status='removed_approved_recreatable_files',approved_sha256=a.approved_sha256,removed_entries=len(expected),roots=sorted(allowed),installed_environments_retained=True,scientific_inputs_and_evidence_retained=True,preserved_build_metadata=plan['preserved_build_metadata']);receipt.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
if __name__=='__main__':main()
