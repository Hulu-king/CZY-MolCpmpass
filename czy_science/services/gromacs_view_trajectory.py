"""Local, explicit GROMACS trajectory preparation; no Qt or project-file aliases.

Every run has a fresh directory and a receipt. Adoption records separate inputs;
neither the imported links nor the original trajectory are rewritten.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile
import threading
import time
from uuid import uuid4

SCHEMA = 1
NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile('w', dir=path.parent, encoding='utf-8', delete=False) as stream:
            temporary = stream.name
            json.dump(value, stream, ensure_ascii=False, indent=2)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if temporary and os.path.exists(temporary):
            os.unlink(temporary)


def fingerprint(path):
    path = Path(path).resolve(strict=True)
    before = path.stat()
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError('文件在检查期间发生变化：' + str(path))
    return dict(path=str(path), bytes=after.st_size, mtime_ns=after.st_mtime_ns, sha256=digest.hexdigest())


def verify_fingerprint(record, full=False):
    path = Path(record['path'])
    stat = path.stat()
    if (stat.st_size, stat.st_mtime_ns) != (record['bytes'], record['mtime_ns']):
        raise ValueError('已检查的文件发生变化，请重新检查：' + str(path))
    if full and fingerprint(path)['sha256'] != record['sha256']:
        raise ValueError('文件校验不一致：' + str(path))


def parse_index(path):
    groups = []
    for raw in Path(path).read_text(encoding='utf-8').splitlines():
        line = raw.split(';', 1)[0].strip()
        if not line:
            continue
        if line.startswith('[') and line.endswith(']'):
            groups.append(dict(id=len(groups), name=line[1:-1].strip(), atoms=[]))
        elif groups:
            groups[-1]['atoms'].extend(int(x) for x in line.split())
        else:
            raise ValueError('index 缺少组名')
    if not groups or any(not g['atoms'] or min(g['atoms']) < 1 or len(g['atoms']) != len(set(g['atoms'])) for g in groups):
        raise ValueError('index 含空组、重复原子或无效编号')
    for group in groups:
        group['atom_count'] = len(group['atoms'])
    return groups


def parse_check(text):
    atoms = re.search(r'#\s*Atoms\s+(\d+)', text)
    frames = re.findall(r'(?:Reading|Last)\s+frame\s+\d+\s+time\s+(' + NUMBER + ')', text)
    rows = {m[0]: (int(m[1]), float(m[2])) for m in re.findall(
        r'^\s*(Step|Time|Coords|Box)\s+(\d+)\s+(' + NUMBER + r')\s*$', text, re.M)}
    if not atoms or len(frames) < 2 or 'Coords' not in rows or 'Time' not in rows:
        raise ValueError('无法从 gmx check 读取完整的原子数、帧数和时间信息')
    first, last = float(frames[0]), float(frames[-1])
    count, step = rows['Coords']
    if not all(math.isfinite(x) for x in (first, last, step)) or count < 1 or last < first:
        raise ValueError('轨迹的时间或帧数无效')
    if rows['Time'][0] != count:
        raise ValueError('坐标帧数和时间帧数不一致')
    if count > 1 and (step <= 0 or not math.isclose(last - first, step * (count - 1), rel_tol=1e-6, abs_tol=0.02)):
        raise ValueError('轨迹存在不规则或缺失的时间间隔，请先核对原始轨迹')
    if re.search(r'timesteps?\s+(?:at|do\s+not|don.t)|incomplete\s+frame|corrupt|invalid\s+frame', text, re.I):
        raise ValueError('gmx check 报告轨迹时间或文件异常，请查看运行日志')
    return dict(atoms=int(atoms[1]), frames=count, first_ps=first, last_ps=last,
                timestep_ps=step, box_frames=rows.get('Box', (0, 0))[0])


class Cancelled(RuntimeError):
    pass


class Commands:
    def __init__(self, gmx, directory, emit=None, cancel=None):
        self.gmx = str(Path(gmx).expanduser().resolve(strict=True)) if '/' in str(gmx) else str(gmx)
        self.directory = Path(directory)
        self.emit = emit or (lambda text: None)
        self.cancel = cancel or threading.Event()
        self.records = []

    def run(self, args, selection='', compact=False):
        if self.cancel.is_set():
            raise Cancelled('用户已停止任务')
        argv = [self.gmx, *map(str, args)]
        self.emit('[RUN] ' + shlex.join(argv) + ('\n[INPUT] ' + repr(selection) if selection else '') + '\n')
        started = time.monotonic()
        process = subprocess.Popen(argv, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, cwd=self.directory, text=True,
                                   encoding='utf-8', errors='replace',start_new_session=True)
        first = True
        cancelled = False
        while True:
            try:
                output, _ = process.communicate(input=selection if first else None, timeout=0.2)
                break
            except subprocess.TimeoutExpired:
                first = False
                if self.cancel.is_set():
                    cancelled = True
                    try:os.killpg(process.pid,__import__('signal').SIGTERM)
                    except ProcessLookupError:pass
                    try:
                        output, _ = process.communicate(timeout=2)
                    except subprocess.TimeoutExpired:
                        try:os.killpg(process.pid,__import__('signal').SIGKILL)
                        except ProcessLookupError:pass
                        output, _ = process.communicate()
                    try:os.killpg(process.pid,__import__('signal').SIGKILL)
                    except ProcessLookupError:pass
                    break
        log_name = f'command_{len(self.records) + 1:02d}.log'
        (self.directory / log_name).write_text(output, encoding='utf-8')
        self.records.append(dict(argv=argv, selection=selection, exit_code=process.returncode,
                                 seconds=round(time.monotonic() - started, 3), log=log_name))
        self.emit((output[-5000:] if compact else output) + '\n')
        if cancelled or self.cancel.is_set():
            raise Cancelled('用户已停止任务；已有输出保留，未采用为分析输入')
        if process.returncode:
            raise ValueError(f'GROMACS 执行失败（退出码 {process.returncode}），详见 {log_name}')
        return output


def inspect_pair(commands, tpr, trajectory):
    result = parse_check(commands.run(['check', '-f', trajectory]))
    dump = commands.run(['dump', '-s', tpr], compact=True)
    match = re.search(r'^\s*natoms\s*=\s*(\d+)', dump, re.M)
    if not match:
        raise ValueError('无法读取 TPR 原子数')
    if int(match[1]) != result['atoms']:
        raise ValueError(f"TPR 原子数 {match[1]} 与轨迹原子数 {result['atoms']} 不一致")
    result['tpr_atoms'] = int(match[1])
    return result


def fresh_run(project, kind, output_parent=None):
    project = Path(project).resolve(strict=True)
    parent = Path(output_parent or project / 'analysis/trajectory_preprocessing').expanduser().resolve()
    parent.mkdir(parents=True, exist_ok=True)
    folder = parent / (dt.datetime.now().strftime('%Y%m%d_%H%M%S_') + kind + '_' + uuid4().hex[:8])
    folder.mkdir(exist_ok=False)
    return folder


def execute(project, gmx, tpr, trajectory, index='', *, whole=True, center=True,
            center_id=None, output_id=None, output_parent=None, action='prepare', emit=None, cancel=None):
    if action not in {'inspect', 'index', 'prepare'}:
        raise ValueError('未知轨迹操作')
    project = Path(project).resolve(strict=True)
    tpr, trajectory = (Path(p).expanduser().resolve(strict=True) for p in (tpr, trajectory))
    if trajectory.suffix.lower() not in {'.xtc', '.trr', '.tng'}:
        raise ValueError('请选择 XTC、TRR 或 TNG 轨迹')
    folder = fresh_run(project, action, output_parent)
    commands = Commands(gmx, folder, emit, cancel)
    receipt = dict(schema=SCHEMA, status='running', action=action, project=str(project),
                   run_directory=str(folder), commands=commands.records)
    path = folder / 'receipt.json'
    atomic_json(path, receipt)
    try:
        if action == 'index':
            target = folder / 'index.ndx'
            commands.run(['make_ndx', '-f', tpr, '-o', target], 'q\n')
            receipt.update(index=str(target), groups=parse_index(target))
        else:
            receipt['source_check'] = inspect_pair(commands, tpr, trajectory)
            receipt['source_files'] = dict(tpr=fingerprint(tpr), trajectory=fingerprint(trajectory))
            if action == 'prepare':
                if not (whole or center):
                    raise ValueError('请至少选择“分子完整化”或“蛋白/受体居中”')
                if receipt['source_check']['box_frames'] != receipt['source_check']['frames']:
                    raise ValueError('周期边界处理需要每一帧都有盒子信息')
                index = Path(index).expanduser().resolve(strict=True)
                groups = parse_index(index)
                atoms = receipt['source_check']['atoms']
                if any(max(group['atoms']) > atoms for group in groups):
                    raise ValueError('index 原子编号超过 TPR/轨迹原子数')
                output_group = next((g for g in groups if str(g['id']) == str(output_id)), None)
                if not output_group or output_group['atoms'] != list(range(1, atoms + 1)):
                    raise ValueError('输出组必须按原始顺序包含全部原子，以保持与 TPR 和后续分析匹配')
                center_group = next((g for g in groups if str(g['id']) == str(center_id)), None)
                if center and not center_group:
                    raise ValueError('请选择有效的居中组')
                receipt['source_files']['index'] = fingerprint(index)
                receipt['parameters'] = dict(whole=whole, center=center, center_id=center_id,
                    center_name=center_group['name'] if center_group else '', output_id=output_id,
                    output_name=output_group['name'], output_atoms=atoms)
                # Copy the selected index so the exact grouping is retained for adoption.
                frozen_index = folder / 'index.ndx'
                frozen_index.write_bytes(index.read_bytes())
                previous = trajectory
                if whole:
                    previous_output = folder / 'whole.xtc'
                    commands.run(['trjconv', '-s', tpr, '-f', previous, '-n', frozen_index,
                                  '-o', previous_output, '-pbc', 'whole'], str(output_id) + '\n')
                    previous = previous_output
                if center:
                    target = folder / 'centered.xtc'
                    commands.run(['trjconv', '-s', tpr, '-f', previous, '-n', frozen_index,
                                  '-o', target, '-pbc', 'mol', '-center', '-ur', 'compact'],
                                 f'{center_id}\n{output_id}\n')
                    previous = target
                check = parse_check(commands.run(['check', '-f', previous]))
                for key in ('atoms', 'frames', 'first_ps', 'last_ps', 'timestep_ps', 'box_frames'):
                    if not math.isclose(check[key], receipt['source_check'][key], rel_tol=1e-6, abs_tol=0.02):
                        raise ValueError('处理后轨迹与原轨迹的 ' + key + ' 不一致，未允许采用')
                reference = folder / 'start.pdb'
                commands.run(['trjconv', '-s', tpr, '-f', previous, '-n', frozen_index,
                              '-o', reference, '-dump', str(check['first_ps'])], str(output_id) + '\n')
                receipt.update(output_check=check, output_files=dict(trajectory=fingerprint(previous),
                    tpr=receipt['source_files']['tpr'], index=fingerprint(frozen_index), reference=fingerprint(reference)))
            for record in receipt['source_files'].values():
                verify_fingerprint(record)
        receipt['status'] = 'complete'
        atomic_json(path, receipt)
        return dict(receipt=receipt, receipt_path=str(path))
    except BaseException as exc:
        receipt.update(status='cancelled' if isinstance(exc, Cancelled) else 'failed', error=str(exc))
        atomic_json(path, receipt)
        raise


def selection_path(project):
    return Path(project) / 'analysis/trajectory_selection.json'


def current_selection(project):
    path = selection_path(project)
    if not path.exists():
        return None
    value = json.loads(path.read_text(encoding='utf-8'))
    if value.get('schema') != SCHEMA or value.get('project') != str(Path(project).resolve()):
        raise ValueError('分析轨迹选择记录不属于当前项目，请恢复原始输入后重新采用')
    for record in value['files'].values():
        verify_fingerprint(record)
    return value


def adopt(project, receipt_path):
    project = Path(project).resolve(strict=True)
    receipt_path = Path(receipt_path).resolve(strict=True)
    receipt = json.loads(receipt_path.read_text(encoding='utf-8'))
    if receipt.get('status') != 'complete' or receipt.get('action') != 'prepare' or receipt.get('project') != str(project):
        raise ValueError('只能采用当前项目中成功完成并通过复查的预处理结果')
    for record in receipt['output_files'].values():
        verify_fingerprint(record, full=True)
    value = dict(schema=SCHEMA, project=str(project), receipt=str(receipt_path),
                 files=receipt['output_files'], check=receipt['output_check'],
                 adopted_at=dt.datetime.now(dt.timezone.utc).isoformat())
    atomic_json(selection_path(project), value)
    return value


def restore(project):
    path = selection_path(project)
    if path.exists():
        archive = path.with_name('trajectory_selection_restored_' + uuid4().hex + '.json')
        path.replace(archive)


def bind_commands(items, selection):
    if not selection:
        return items
    replacements = {'md.tpr': selection['files']['tpr']['path'],
                    'md.xtc': selection['files']['trajectory']['path']}
    # Replace only the known command input flags; never paths inside Python scripts,
    # shell selections, generated outputs, energy files or similarly named files.
    pattern = re.compile(r'(?P<flag>(?:^|\s)-(?:s|f)\s+)(?P<name>md\.(?:tpr|xtc))(?=\s|$)')
    return [(label, pattern.sub(lambda m: m['flag'] + shlex.quote(replacements[m['name']]), command))
            for label, command in items]


def remap_group(old_groups, new_groups, group_id):
    old = next((g for g in old_groups if str(g['id']) == str(group_id)), None)
    if old:
        match = next((g for g in new_groups if g['name'] == old['name'] and g['atoms'] == old['atoms']), None)
        if match:
            return str(match['id'])
    return ''
