"""Development patch relative to the preserved dev3 baseline; no research assets."""
import difflib,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'exports/research_extensions_20261104';BACKUP=ROOT/'backups/20261104_research_extensions'
ADDED_MODULES='electronic_options electronic_analysis electronic_paths electronic_neb neb irc electronic_irc electronic_results molecular_quantum_options molecular_fields molecular_spectra molecular_path_view md_diagnostics md_diagnostics_ui docking_metrics docking_metrics_ui materials periodic_backend periodic_worker materials_ui periodic_analysis periodic_convergence electronic_masses'.split()
ADDED_TESTS='test_research_extensions test_research_validation test_neb benchmark_research_extensions benchmark_md_research benchmark_qmmm_derivative benchmark_docking_research benchmark_materials_research acceptance_research_extensions acceptance_neb acceptance_research_validation acceptance_materials prepare_public_references benchmark_public_research validate_materials_contracts validate_electronic_mass_contracts'.split()
ADDED_TOOLS='build_research_manifest build_research_evidence build_research_receipts rollback_research_extensions run_research_regressions validate_research_snapshot'.split()
ADDED_DOCS=['RESEARCH-WORKFLOWS-0.12.0.dev4.txt','RESEARCH-WORKFLOWS-0.12.0.dev4.en.txt','RESEARCH-SCOPE-0.12.0.dev4.json','FEATURE-MATRIX-0.12.0.dev4.json','ESTER-GAPS-0.12.0.dev4.json']
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def main():
    baseline=json.loads((BACKUP/'manifest.json').read_text());modified=[];diff=[]
    for row in baseline['files']:
        name=row['path'];before=BACKUP/name;after=ROOT/name;assert sha(before)==row['sha256'],name
        if sha(after)==row['sha256']:continue
        modified.append(dict(path=name,before_sha256=sha(before),after_sha256=sha(after)));diff.extend(difflib.unified_diff(before.read_text().splitlines(True),after.read_text().splitlines(True),fromfile='a/'+name,tofile='b/'+name))
    added=[];names=['czy_workbench/'+n+'.py' for n in ADDED_MODULES]+['tests/workbench/'+n+'.py' for n in ADDED_TESTS]+['packaging/maintenance/'+n+'.py' for n in ADDED_TOOLS]+['docs/workbench/'+n for n in ADDED_DOCS]+['packaging/workbench/research-extensions-requirements.txt']
    for name in names:
        source=ROOT/name;assert source.is_file() and not (BACKUP/name).exists(),name;added.append(dict(path=name,sha256=sha(source)));diff.extend(difflib.unified_diff([],source.read_text().splitlines(True),fromfile='/dev/null',tofile='b/'+name))
    manifest=dict(version='0.12.0.dev4',baseline_version=baseline['baseline'],modified=modified,added=added,scope='Local Linux development snapshot, scoped real numerical and desktop acceptance. Not all chemistry/biology/drug/materials functions or independent research acceptance.',gaussian_executed=False,research_originals_modified=False,target_source_integrated=False,rollback='packaging/maintenance/rollback_research_extensions.py (preview by default)',dependency_changes='Only ASE 3.29.0 --no-deps added to the application-owned chemistry runtime; existing versions verified unchanged; receipt under dependencies/installed-receipt.json')
    (OUT/'patch-manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n');(OUT/'source.diff').write_text(''.join(diff));print(json.dumps(dict(modified=len(modified),added=len(added),source_diff_sha256=sha(OUT/'source.diff'))))
if __name__=='__main__':main()
