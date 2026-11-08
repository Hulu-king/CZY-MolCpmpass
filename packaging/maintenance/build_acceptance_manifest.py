"""Source patch for this development phase, excluding scientific assets and live environments."""
import difflib,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_acceptance_20261104';BACKUP=ROOT/'backups/20261104_research_acceptance'
MODULES='thermochemistry molecular_thermo interactions interaction_worker molecular_interactions mdp_parameters'.split()
TESTS='test_thermochemistry test_interactions test_cleanup_guards test_mdp_parameters test_canonical_kinetics benchmark_thermochemistry benchmark_counterpoise benchmark_md_ensembles benchmark_md_time_step_refinement acceptance_scientific_properties acceptance_mdp_roundtrip acceptance_md_kinetics'.split()
TOOLS='inspect_cleanup apply_cleanup run_acceptance_regressions build_acceptance_evidence build_acceptance_manifest rollback_research_acceptance validate_acceptance_snapshot finalize_acceptance_review compare_md_precision'.split()
DOCS=['RESEARCH-WORKFLOWS-0.12.0.dev5.txt','RESEARCH-WORKFLOWS-0.12.0.dev5.en.txt','RESEARCH-SCOPE-0.12.0.dev5.json','FEATURE-MATRIX-0.12.0.dev5.json','ESTER-GAPS-0.12.0.dev5.json','DOMAIN-ACCEPTANCE-0.12.0.dev5.json']
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def main():
    baseline=json.loads((BACKUP/'manifest.json').read_text());modified=[];added=[];diff=[]
    for item in baseline['files']:
        name=item['path'];before=BACKUP/name;after=ROOT/name;assert sha(before)==item['sha256'],name
        if sha(after)==item['sha256']:continue
        modified.append(dict(path=name,before_sha256=sha(before),after_sha256=sha(after)));diff.extend(difflib.unified_diff(before.read_text().splitlines(True),after.read_text().splitlines(True),fromfile='a/'+name,tofile='b/'+name))
    names=['czy_workbench/'+n+'.py' for n in MODULES]+['tests/workbench/'+n+'.py' for n in TESTS]+['packaging/maintenance/'+n+'.py' for n in TOOLS]+['docs/workbench/'+n for n in DOCS]
    for name in names:
        source=ROOT/name;assert source.is_file() and not (BACKUP/name).exists(),name;added.append(dict(path=name,sha256=sha(source)));diff.extend(difflib.unified_diff([],source.read_text().splitlines(True),fromfile='/dev/null',tofile='b/'+name))
    manifest=dict(version='0.12.0.dev5',baseline_version=baseline['baseline'],modified=modified,added=added,scope='Local Linux development snapshot: bounded real numerical, public-model and native desktop checks. All-domain research acceptance remains incomplete.',gaussian_executed=False,research_originals_modified=False,target_source_integrated=False,cleanup_status='deferred_by_explicit_user_request; no live deletion',rollback='packaging/maintenance/rollback_research_acceptance.py (preview only unless --apply)',dependency_changes='None; exact chemistry package versions retained.')
    (OUT/'patch-manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n');(OUT/'source.diff').write_text(''.join(diff));print(json.dumps(dict(modified=len(modified),added=len(added),source_diff_sha256=sha(OUT/'source.diff'))))
if __name__=='__main__':main()
