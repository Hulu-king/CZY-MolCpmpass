"""Record the bounded scientific-depth source patch against its preserved baseline."""
from pathlib import Path
import difflib
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'exports/scientific_depth_20261104'
BACKUP = ROOT/'backups/20261104_scientific_depth'
ADDED = [
    'czy_workbench/electronic_backend.py',
    'czy_workbench/electronic_worker.py',
    'czy_workbench/molecular_geometry.py',
    'czy_workbench/molecular_constraints.py',
    'czy_workbench/molecular_geometry_ui.py',
    'czy_workbench/molecular_results.py',
    'czy_workbench/molecular_vibrations.py',
    'tests/workbench/test_scientific_depth.py',
    'tests/workbench/benchmark_constraints.py',
    'tests/workbench/benchmark_open_quantum.py',
    'tests/workbench/acceptance_scientific_depth.py',
    'tests/workbench/acceptance_open_quantum.py',
    'packaging/maintenance/build_scientific_depth_evidence.py',
    'packaging/maintenance/build_scientific_depth_manifest.py',
    'packaging/maintenance/rollback_scientific_depth.py',
    'packaging/workbench/scientific-depth-requirements.txt',
    'docs/workbench/SCIENTIFIC-DEPTH-0.12.txt',
    'docs/workbench/SCIENTIFIC-ROADMAP.json',
    'docs/workbench/SCIENTIFIC-ROADMAP.txt',
    'docs/workbench/FEATURE-MATRIX-0.12.0.dev3.json',
]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    baseline = json.loads((BACKUP/'manifest.json').read_text())
    modified = []
    diff = []
    for row in baseline['files']:
        name = row['path']
        before, after = BACKUP/name, ROOT/name
        assert sha(before) == row['sha256'], name
        if sha(after) == row['sha256']:
            continue
        modified.append(dict(path=name, before_sha256=sha(before), after_sha256=sha(after)))
        diff.extend(difflib.unified_diff(before.read_text().splitlines(True), after.read_text().splitlines(True),
            fromfile='a/'+name, tofile='b/'+name))
    added = []
    for name in ADDED:
        source = ROOT/name
        assert source.is_file() and not (BACKUP/name).exists(), name
        added.append(dict(path=name, sha256=sha(source)))
        diff.extend(difflib.unified_diff([], source.read_text().splitlines(True),
            fromfile='/dev/null', tofile='b/'+name))
    manifest = dict(version='0.12.0.dev3', baseline_version=baseline['baseline'],
        modified=modified, added=added, scope='Installed application development snapshot; reference sources remain read-only.',
        gaussian_executed=False, research_originals_modified=False,
        rollback='packaging/maintenance/rollback_scientific_depth.py (preview by default)',
        dependency_changes='Only additional wheels in the application-owned chemistry runtime; preserved wheel hashes in dependencies/installed-receipt.json')
    (OUT/'patch-manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2)+'\n')
    (OUT/'source.diff').write_text(''.join(diff))
    print(json.dumps(dict(modified=len(modified), added=len(added), source_diff_sha256=sha(OUT/'source.diff'))))

if __name__ == '__main__':
    main()
