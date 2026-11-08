"""Preview and exercise rollback only in a new isolated source fixture."""
import hashlib,json,shutil,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_continuation_20261104'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    manifest=json.loads((OUT/'patch-manifest.json').read_text());isolated=OUT/'rollback-isolated';isolated.mkdir();names=[i['path'] for i in manifest['modified']+manifest['added']]+['czy_workbench/execution.py']
    for name in names:
        target=isolated/name;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/name,target)
    backup=isolated/'backups/20261104_research_continuation';shutil.copytree(ROOT/'backups/20261104_research_continuation',backup);target=isolated/'exports/research_continuation_20261104';target.mkdir(parents=True);shutil.copy2(OUT/'patch-manifest.json',target/'patch-manifest.json')
    sentinel=isolated/'scientific-original-sentinel.dat';sentinel.write_bytes(b'Isolated research original; preserve exact bytes.\n');original=sha(sentinel);rows=[]
    def run(name,apply=False):
        argv=[sys.executable,'-B',str(isolated/'packaging/maintenance/rollback_research_continuation.py')]+(['--apply'] if apply else []);p=subprocess.run(argv,cwd=isolated,capture_output=True,text=True,timeout=30);(OUT/(name+'.log')).write_text(p.stdout+p.stderr);rows.append(dict(name=name,returncode=p.returncode));return p
    assert run('rollback-preview-isolated').returncode==0
    # A modified owned source must refuse before any mutation.
    owned=isolated/manifest['modified'][0]['path'];saved=owned.read_bytes();owned.write_bytes(saved+b'\n# isolated unexpected edit\n');assert run('rollback-tamper-isolated',True).returncode!=0;owned.write_bytes(saved)
    assert run('rollback-apply-isolated',True).returncode==0;assert run('rollback-repeat-isolated',True).returncode==0
    assert all(sha(isolated/r['path'])==r['before_sha256'] for r in manifest['modified']);assert all(sha(isolated/r['path'])==r['sha256'] for r in manifest['added']);assert sha(sentinel)==original
    result=dict(passed=True,isolated_only=True,live_source_restored=False,baseline_files=len(manifest['modified']),new_files_retained=len(manifest['added']),tampered_source_refused=True,repeat_safe=True,scientific_sentinel_sha256=original,steps=rows);(OUT/'rollback-validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
if __name__=='__main__':main()
