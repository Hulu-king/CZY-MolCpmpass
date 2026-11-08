"""Hash this development delta against the verified dev5 source baseline; no scientific assets."""
import difflib,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_continuation_20261104';BACKUP=ROOT/'backups/20261104_research_continuation'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    baseline=json.loads((BACKUP/'manifest.json').read_text());known={item['path'] for item in baseline['files']};modified=[];added=[];diff=[]
    for item in baseline['files']:
        name=item['path'];before=BACKUP/name;after=ROOT/name
        if sha(before)!=item['sha256']:raise ValueError('Baseline changed: '+name)
        if sha(after)==item['sha256']:continue
        modified.append(dict(path=name,before_sha256=sha(before),after_sha256=sha(after)));diff.extend(difflib.unified_diff(before.read_text().splitlines(True),after.read_text().splitlines(True),fromfile='a/'+name,tofile='b/'+name))
    candidates=[*ROOT.glob('czy_workbench/*.py'),*ROOT.glob('tests/workbench/*.py'),*ROOT.glob('packaging/maintenance/*.py'),*ROOT.glob('docs/workbench/*0.12.0.dev6*')]
    for source in sorted(candidates):
        name=source.relative_to(ROOT).as_posix()
        if name in known:continue
        if source.suffix not in {'.py','.json','.txt'}:raise ValueError('Unexpected source candidate: '+name)
        added.append(dict(path=name,sha256=sha(source)));diff.extend(difflib.unified_diff([],source.read_text().splitlines(True),fromfile='/dev/null',tofile='b/'+name))
    manifest=dict(version='0.12.0.dev6',baseline_version=baseline['baseline'],modified=modified,added=added,scope='Bounded local Linux/CPU scientific and desktop development. Whole-domain and independent scientific acceptance incomplete.',gaussian_executed=False,scientific_originals_modified=False,cleanup_status='Explicitly deferred by user; no live deletion',rollback='packaging/maintenance/rollback_research_continuation.py (preview by default; new files retained)',dependency_changes='None; existing Qt and chemistry environments retained')
    (OUT/'patch-manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n');(OUT/'source.diff').write_text(''.join(diff));print(json.dumps(dict(modified=len(modified),added=len(added),diff_sha256=sha(OUT/'source.diff'))))
if __name__=='__main__':main()
