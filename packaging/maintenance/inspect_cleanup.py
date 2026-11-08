"""Read-only cleanup plan with inode-aware reclaim estimates and dependency checks."""
import argparse,collections,datetime,hashlib,json,os,stat,subprocess,sys,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
CANDIDATES=['runtime/workbench-mamba/pkgs','packaging/workbench/gromacs-build','packaging/workbench/gpu-20261029/gromacs-build','packaging/workbench/gpu-20261029/cp2k-build','packaging/workbench/gpu-20261029/dbcsr-build','__pycache__','czy_workbench/__pycache__','czy_science/__pycache__','tests/workbench/__pycache__','tests/shared/__pycache__']
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for data in iter(lambda:f.read(1024*1024),b''):h.update(data)
    return h.hexdigest()
def within(path,parent):
    try:Path(path).relative_to(parent);return True
    except ValueError:return False
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
    roots=[ROOT/n for n in CANDIDATES if (ROOT/n).is_dir() and not (ROOT/n).is_symlink()];rows=[];inodes=collections.defaultdict(list);cache={}
    for folder in roots:
        for parent,dirs,files in os.walk(folder,followlinks=False):
            for name in dirs+files:
                p=Path(parent)/name;s=p.lstat();row=dict(path=str(p.relative_to(ROOT)),candidate=str(folder.relative_to(ROOT)),device=s.st_dev,inode=s.st_ino,links=s.st_nlink,size=s.st_size,blocks=s.st_blocks*512,mtime_ns=s.st_mtime_ns,mode=s.st_mode)
                if p.is_symlink():row.update(type='symlink',target=os.readlink(p))
                elif p.is_file():
                    key=(s.st_dev,s.st_ino)
                    if key not in cache:cache[key]=sha(p)
                    row.update(type='file',sha256=cache[key]);inodes[key].append(row)
                else:row.update(type='directory')
                rows.append(row)
        print(json.dumps(dict(inspected=str(folder.relative_to(ROOT)),entries=len(rows))),flush=True)
    backlinks=[]
    for parent,dirs,files in os.walk(ROOT,followlinks=False):
        dirs[:]=[n for n in dirs if not any(within(Path(parent)/n,r) for r in roots)]
        for name in dirs+files:
            p=Path(parent)/name
            if not p.is_symlink():continue
            target=p.resolve(strict=False)
            for r in roots:
                if within(target,r):backlinks.append(dict(source=str(p.relative_to(ROOT)),target=str(target),candidate=str(r.relative_to(ROOT))))
    sys.path.insert(0,str(ROOT));from czy_workbench import core
    config=core.configuration();links=[];loader_errors=[]
    for key in ['gromacs','gromacs_qmmm','cp2k','gromacs_qmmm_gpu','cp2k_gpu','chemical_python']:
        program=config[key];resolved=Path(program).resolve();process=subprocess.run(['ldd',str(resolved)],env=core.environment(program,threads=1),capture_output=True,text=True,timeout=30);log=process.stdout+process.stderr;(out/(key+'-ldd.txt')).write_text(log)
        if process.returncode or 'not found' in log:loader_errors.append(dict(tool=key,error=log[-2000:]))
        for r in roots:
            if str(r) in log or within(resolved,r):links.append(dict(tool=key,candidate=str(r.relative_to(ROOT)),reason='Active executable or resolved dynamic-library dependency'))
    groups=[]
    for folder in roots:
        name=str(folder.relative_to(ROOT));items=[r for r in rows if r['candidate']==name];keys={(r['device'],r['inode']) for r in items if r['type']=='file'};reclaim=0
        for key in keys:
            entries=inodes[key]
            if len(entries)==entries[0]['links']:
                # Count a multiply linked file only once across all candidate groups.
                if entries[0]['candidate']==name:reclaim+=entries[0]['blocks']
        blocked=any(x['candidate']==name for x in backlinks+links)
        groups.append(dict(path=name,files=sum(r['type']=='file' for r in items),apparent_bytes=sum(r['size'] for r in items if r['type']=='file'),estimated_reclaimable_bytes=reclaim,blocked=blocked,scope='Recreatable package cache/build products/bytecode only; installed runtime, source archives, scientific inputs and evidence excluded'))
    metadata=[]
    for folder in roots:
        if 'build' not in folder.name:continue
        for item in ['CMakeCache.txt','install_manifest.txt','CMakeFiles/CMakeConfigureLog.yaml','compile_commands.json']:
            original=folder/item
            if original.is_file():
                target=out/'build-metadata'/original.relative_to(ROOT);target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(original,target);assert sha(original)==sha(target);metadata.append(dict(source=str(original.relative_to(ROOT)),preserved=str(target.relative_to(out)),sha256=sha(target)))
    plan=dict(schema_version=1,root=str(ROOT),created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),read_only=True,deletion_performed=False,groups=groups,files=rows,backlinks=backlinks,active_dependencies=links,loader_errors=loader_errors,preserved_build_metadata=metadata,approval_required=True,approval_reason='Earlier user preference: confirm exact deletion/move targets before irreversible changes.',excluded=['All installed environments and active binaries','Source archives and licence materials','All user research originals','All backups, validation reports, original public benchmark inputs and referenced evidence','Synced ChatGPT project sources; CZY-AIDD/shared service sources'])
    raw=json.dumps(plan,ensure_ascii=False,indent=2)+'\n';(out/'plan.json').write_text(raw);digest=hashlib.sha256(raw.encode()).hexdigest();summary=dict(plan_sha256=digest,groups=groups,estimated_reclaimable_bytes=sum(g['estimated_reclaimable_bytes'] for g in groups if not g['blocked']),backlinks=backlinks,active_dependencies=links,loader_errors=len(loader_errors),deletion_performed=False);(out/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
    lines=['清理候选清单（尚未删除）','根目录：'+str(ROOT),'清单 SHA-256：'+digest,'','只删除以下已核对的可再生成缓存/编译产物；任何阻断项保留：']
    for g in groups:lines.append(f"{g['path']} | 预计可释放 {g['estimated_reclaimable_bytes']/1024**2:.1f} MiB | {'保留：有依赖' if g['blocked'] else '可清理候选'}")
    lines+=['',f"合计预计释放 {summary['estimated_reclaimable_bytes']/1024**3:.3f} GiB（已扣除仍被环境硬链接持有的文件）",'原安装环境、科学原始数据、源码包/许可、备份及被引用的验收证据保留。','清理前必须按此清单重新核对内容、硬链接与依赖；清单变化则不继续。']
    (out/'REVIEW.txt').write_text('\n'.join(lines)+'\n');print(json.dumps({k:v for k,v in summary.items() if k not in {'groups','backlinks','active_dependencies'}},ensure_ascii=False))
if __name__=='__main__':main()
