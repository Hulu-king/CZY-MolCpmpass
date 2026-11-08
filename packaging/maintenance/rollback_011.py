"""Review-first source rollback. Never rewrites scientific projects or kills jobs."""
from pathlib import Path
import argparse,json,hashlib,shutil,os,sys,uuid
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
 return h.hexdigest()
def main():
 parser=argparse.ArgumentParser(description='0.11.0 源码回退；默认仅核验与预览，不更改研究数据')
 parser.add_argument('--apply',action='store_true',help='用户正常关闭软件后明确执行回退')
 args=parser.parse_args()
 manifest=json.loads((ROOT/'backups/20261031_011_original_plan/manifest.json').read_text())
 released=json.loads((ROOT/'exports/closure_011/release-files.json').read_text())
 changes=[]
 for item in manifest['files']:
  path=Path(item['path']);backup=Path(item['backup'])
  if not (path.is_relative_to(ROOT) or path==Path.home()/'.local/bin/czy-molcpmpass'):raise ValueError('Unexpected backup target')
  if sha(backup)!=item['sha256']:raise ValueError('Backup hash mismatch: '+str(backup))
  current=sha(path) if path.is_file() else None
  if current==item['sha256']:continue
  relative=path.relative_to(ROOT).as_posix() if path.is_relative_to(ROOT) else 'launcher'
  if current!=released['files'].get(relative):raise ValueError('文件已在发行后改变，拒绝覆盖：'+str(path))
  changes.append(dict(path=str(path),backup=str(backup),before_sha256=current,restored_sha256=item['sha256']))
 result={'mode':'apply' if args.apply else 'preview','changes':changes,
  'scientific_project_files_modified':False,'new_modules_removed':False,
  'note':'新增模块保留但回退后的旧入口不再调用。项目 v2 配置保留；旧界面需要兼容配置副本，见 ROLLBACK.md。'}
 if args.apply:
  from czy_workbench.execution import ProjectLock
  lease=ProjectLock()
  try:
   if not lease.acquire(ROOT/'backups'):raise ValueError('本地计算仍在运行；等待完成并正常关闭软件后再回退')
   rescue=ROOT/'backups'/('rollback_011_rescue_'+uuid.uuid4().hex);rescue.mkdir(exist_ok=False)
   # Save every current file before changing any source.
   for number,item in enumerate(changes):
    path=Path(item['path']);saved=rescue/str(number);shutil.copy2(path,saved)
    if sha(saved)!=item['before_sha256'] or sha(path)!=item['before_sha256']:raise ValueError('Source changed while preparing rollback')
    item['rescue']=str(saved)
   (rescue/'manifest.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
   for item in changes:
    path=Path(item['path'])
    if sha(path)!=item['before_sha256']:raise ValueError('Source changed during rollback')
    temp=path.with_name(path.name+'.rollback_'+uuid.uuid4().hex)
    try:
     shutil.copy2(item['backup'],temp)
     if sha(temp)!=item['restored_sha256']:raise ValueError('Staged restore hash mismatch')
     temp.replace(path)
    finally:temp.unlink(missing_ok=True)
   result['rescue_directory']=str(rescue)
  finally:lease.release()
 print(json.dumps(result,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
