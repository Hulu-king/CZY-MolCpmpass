"""Preview by default. Restore only this research-acceptance development patch with --apply."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import uuid

ROOT = Path(__file__).resolve().parents[2]
BACKUP = ROOT/'backups/20261105_research_excited'
MANIFEST = ROOT/'exports/research_excited_20261105/patch-manifest.json'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--apply', action='store_true')
    args = parser.parse_args()
    manifest = json.loads(MANIFEST.read_text())
    errors = []
    states = []
    for item in manifest['modified']:
        name = item['path']
        if digest(BACKUP/name) != item['before_sha256']:
            errors.append('Backup hash mismatch: '+name)
        current = digest(ROOT/name)
        states.append('patched' if current == item['after_sha256'] else 'original' if current == item['before_sha256'] else 'changed')
        if states[-1] == 'changed':
            errors.append('Current source changed after this patch: '+name)
    for item in manifest['added']:
        if digest(ROOT/item['path']) != item['sha256']:
            errors.append('Added file changed after this patch: '+item['path'])
    if errors:
        print(json.dumps({'status': 'refused', 'errors': errors}, indent=2))
        return 1
    if not args.apply:
        print(json.dumps({'status': 'preview_only', 'source_states': states,
            'restore_files': len(states), 'backup_verified': True,
            'research_data_modified': False, 'new_files_deleted': False}, indent=2))
        return 0
    if all(state == 'original' for state in states):
        print('Original source files are already restored; no changes made.')
        return 0
    if any(state != 'patched' for state in states):
        raise SystemExit('Mixed source state. Preserve and review it before restoring.')
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit() or int(proc.name) == os.getpid():
            continue
        try:
            command = (proc/'cmdline').read_bytes().decode(errors='replace').split('\0')
            if command and 'python' in Path(command[0]).name.lower() and any(
                marker in ' '.join(command[1:]) for marker in ('from czy_workbench.standalone import main',
                'CZY_MolCpmpass.py', 'CZY_Gromacs_View_Main_v6_17', 'acceptance_desktop_0111.py', 'acceptance_molecular', 'acceptance_manual_builder', 'acceptance_saddle', 'acceptance_stability_and_fes', 'acceptance_correlated', 'acceptance_qmmm_conditions', 'acceptance_nto', 'acceptance_excited_release', 'benchmark_', 'electronic_worker.py', 'czy_workbench.standalone')):
                raise SystemExit('Close MolCpmpass windows and validation processes before restoring.')
        except (OSError, ProcessLookupError):
            continue
    sys.path.insert(0, str(ROOT))
    from czy_workbench.execution import ProjectLock
    lease = ProjectLock()
    if not lease.acquire(ROOT):
        raise SystemExit('A local scientific job holds the resource lease; no changes made.')
    try:
        rescue = ROOT/'backups'/('rollback_research_excited_rescue_'+uuid.uuid4().hex)
        rescue.mkdir()
        for item in manifest['modified']+manifest['added']:
            source = ROOT/item['path']
            target = rescue/item['path']
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target)
        for item in manifest['modified']:
            target = ROOT/item['path']
            temporary = target.with_name(target.name+'.'+uuid.uuid4().hex+'.restore')
            shutil.copy2(BACKUP/item['path'], temporary)
            os.replace(temporary, target)
        verified = all(digest(ROOT/i['path']) == i['before_sha256'] for i in manifest['modified'])
        result = {'status': 'restored' if verified else 'verification_failed',
            'rescue': str(rescue), 'new_files_retained': True, 'research_data_modified': False}
        (rescue/'result.json').write_text(json.dumps(result, indent=2))
        print(json.dumps(result, indent=2))
        return 0 if verified else 1
    finally:
        lease.release()


if __name__ == '__main__':
    raise SystemExit(main())
