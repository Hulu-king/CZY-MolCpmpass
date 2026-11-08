"""Native AMBER endpoint decomposition, independent of project and Qt.

Installed beside the original View as czy_endpoint_decomposition.py. Native
energy solvers and raw output remain the authority; plots use derived CSVs.
"""
from pathlib import Path
import csv
import datetime as dt
import hashlib
import json
import math
import os
import re
import statistics
import subprocess
import sys

TERMS = ('internal', 'vdw', 'eel', 'polar', 'nonpolar', 'total')
TOKENS = ('TDC', 'SDC', 'BDC')


def save_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2))
    temporary.replace(path)


def sha(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def stage_native_inputs(settings):
    """Legacy cpptraj scripts do not quote paths: pass safe relative symlinks.

    Source files remain immutable and their exact paths/hashes are recorded.
    The working directory itself may contain spaces or non-ASCII characters.
    """
    names = {'complex_topology': 'CZY_complex.prmtop', 'receptor_topology': 'CZY_receptor.prmtop',
             'ligand_topology': 'CZY_ligand.prmtop', 'amber_trajectory': 'CZY_trajectory.nc'}
    result = {}
    receipt = {}
    for key, name in names.items():
        source = Path(settings[key]).resolve()
        target = Path(name)
        if target.exists() or target.is_symlink():
            if not target.is_symlink() or target.resolve() != source:
                raise ValueError('原生输入别名已被其他文件占用：' + name)
        else:
            target.symlink_to(source)
        result[key] = name
        receipt[key] = dict(source=str(source), relative_alias=name, sha256=sha(source))
    save_json('native_input_aliases.json', receipt)
    return result


def uncomment(line):
    quote=None
    for index,char in enumerate(line):
        if quote:
            if char==quote:quote=None
        elif char in "'\"":quote=char
        elif char in '!#':return line[:index]
    return line


def number(text, name, default):
    text = '\n'.join(uncomment(line) for line in text.splitlines())
    match = re.search(r'\b' + re.escape(name) + r'\s*=\s*([-+0-9.eEdD]+)', text, re.I)
    return float(match[1].replace('D', 'e').replace('d', 'e')) if match else default


def parse_native_input(path):
    """Use a fresh legacy parser without changing the solver's shared instance."""
    import importlib.util
    from MMPBSA_mods import input_parser
    spec=importlib.util.spec_from_file_location('_czy_amber_input_parser',input_parser.__file__)
    isolated=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(isolated)
    return isolated.input_file.Parse(str(path))


def set_namelist_values(text, block, values):
    pattern = re.compile(r'(&' + re.escape(block) + r'\b)(.*?)(^\s*/)', re.M | re.S | re.I)
    match = pattern.search(text)
    if not match:
        return text.rstrip() + '\n&' + block + '\n ' + ', '.join(k + '=' + str(v) for k, v in values.items()) + ',\n/\n'
    body = match[2]
    for key, value in values.items():
        assignment = re.compile(r'\b' + re.escape(key) + r'''\s*=\s*(?:'[^']*'|"[^"]*"|[^,\n!]+)''', re.I)
        matches=[]
        for item in assignment.finditer(body):
            beginning=body.rfind('\n',0,item.start())+1
            ending=body.find('\n',item.start())
            if ending<0:ending=len(body)
            if item.start()-beginning<len(uncomment(body[beginning:ending])):matches.append(item)
        if matches:
            for item in reversed(matches):body=body[:item.start()]+key+'='+str(value)+body[item.end():]
        else:
            body = '\n ' + key + '=' + str(value) + ',' + body
    return text[:match.start(2)] + body + text[match.end(2):]


def configure_decomposition(text, enabled, idecomp=2, print_res='all'):
    if enabled:
        if int(idecomp) not in (1, 2, 3, 4):
            raise ValueError('无效的分解方案')
        if not print_res.strip() or any(c in print_res for c in "'\"\n\r"):
            raise ValueError('残基范围为空或包含无效引号/换行')
        return set_namelist_values(text, 'decomp', {'idecomp': int(idecomp), 'dec_verbose': 3,
                                                   'print_res': "'" + print_res.strip() + "'", 'csv_format': 1})
    return re.sub(r'^\s*&decomp\b.*?^\s*/[^\n]*\n?', '', text, flags=re.M | re.S | re.I)


def preserve_pb_decomposition_settings(createinput):
    """Legacy AMBER's decomp class omits PB/membrane controls; preserve all.

    This uses the same PB input model as the non-decomposition native solver,
    then adds native REC/LIG/print group cards. It changes no topology/energy.
    """
    cls = createinput.SanderPBDecomp
    for key in ('input_items', 'name_map', 'parent_namelist'):
        setattr(cls, key, dict(getattr(createinput.SanderPBSAInput, key)))

    def initialize(self, inputs, *cards):
        createinput.SanderPBSAInput.__init__(self, inputs)
        for title, contents in cards:
            self.mdin.AddCard(title, contents)
    cls.__init__ = initialize


def parse_mdout(path, surface_tension):
    """Read only native per-residue records; reject overflow and partial blocks."""
    result = {token: [] for token in TOKENS}
    for line in Path(path).read_text().splitlines():
        token = line[:3]
        if token not in result or not line[3:4].isspace():
            continue
        fields = line.split()
        if len(fields) != 7:
            raise ValueError('无法读取原生分解记录（可能数值溢出）：' + line)
        resid = int(fields[1])
        values = [float(v) for v in fields[2:]]
        if not all(math.isfinite(v) for v in values):
            raise ValueError('分解输出含非有限数值')
        values[4] *= surface_tension
        bucket = result[token]
        if bucket and resid <= bucket[-1]['residue']:
            raise ValueError('此导入器要求单快照 mdout；多快照请使用逐帧计算或逐帧 CSV。')
        bucket.append(dict(residue=resid, **dict(zip(TERMS, values + [sum(values)]))))
    if not result['TDC']:
        raise ValueError('没有找到原生 TDC 分解数据：' + str(path))
    return result


def residue_partition(settings):
    import parmed
    from parmed.amber.mask import AmberMask
    complex_top = parmed.load_file(settings['complex_topology'])
    native = parse_native_input(settings['input_file'])
    partition = {}
    for role in ('receptor', 'ligand'):
        mask=native.get(role+'_mask')
        if not mask:
            raise ValueError('缺少 ' + role + '_mask')
        selection = AmberMask(complex_top, mask).Selection()
        selected = []
        for residue in complex_top.residues:
            values = [selection[atom.idx] for atom in residue.atoms]
            if any(values) and not all(values):
                raise ValueError('逐残基分解不能将同一残基拆分给受体和配体。')
            if all(values):
                selected.append(residue.idx + 1)
        partition[role] = selected
    if set(partition['receptor']) & set(partition['ligand']):
        raise ValueError('残基分区有重叠')
    if set(partition['receptor']) | set(partition['ligand']) != set(range(1, len(complex_top.residues) + 1)):
        raise ValueError('残基分区没有覆盖完整复合物')
    pdb = settings.get('reference_pdb')
    records = []
    if pdb and Path(pdb).is_file():
        records = [line for line in Path(pdb).read_text().splitlines() if line.startswith(('ATOM  ', 'HETATM'))]
    verified = len(records) == len(complex_top.atoms) and all(
        line[12:16].strip() == atom.name for line, atom in zip(records, complex_top.atoms))
    mapping = {}
    for residue in complex_top.residues:
        idx = residue.idx + 1
        line = records[residue.atoms[0].idx] if verified else None
        chain = line[21:22].strip() if line else ''
        pdb_resid = line[22:27].strip() if line else ''
        label = (chain + ':' if chain else '') + residue.name + ':' + (pdb_resid or ('AMBER' + str(idx)))
        mapping[idx] = dict(complex_residue=idx, resname=residue.name, chain=chain, pdb_resid=pdb_resid,
                            label=label, role='receptor' if idx in partition['receptor'] else 'ligand')
    return partition, mapping, verified


def write_csv(path, rows, fieldnames=None):
    rows = list(rows)
    if not rows:
        raise ValueError('拒绝写入空结果表：' + str(path))
    with Path(path).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def extract_frame(run_dir, settings, frame=1, time_ps=None):
    """Generate a canonical tidy table from three actual native mdout files."""
    path = Path(run_dir)
    partition, mapping, verified = residue_partition(settings)
    text = Path(settings['input_file']).read_text()
    method = settings['input_properties']['method'].lower()
    factor = number(text, 'cavity_surften', 0.0378) if method == 'pb' else number(text, 'surften', 0.0072)
    data = {}
    for role in ('complex', 'receptor', 'ligand'):
        file = path / ('_MMPBSA_' + role + '_' + method + '.mdout.0')
        parsed = parse_mdout(file, factor)
        indices = list(mapping) if role == 'complex' else partition[role]
        data[role] = {token: {indices[row['residue'] - 1]: row for row in rows} for token, rows in parsed.items()}
    rows = []
    for token in TOKENS:
        for resid, raw in data['complex'][token].items():
            role = mapping[resid]['role']
            if resid not in data[role][token]:
                raise ValueError('受体/配体输出缺少复合物中的选定残基')
            other = data[role][token][resid]
            rows.append(dict(frame=int(frame), time_ps=time_ps, token=token, **mapping[resid],
                             **{term: raw[term] - other[term] for term in TERMS}))
    write_csv(path / 'decomposition_delta.csv', rows)
    write_csv(path / 'residue_map.csv', mapping.values())
    save_json(path / 'decomposition_metadata.json', dict(schema=1, method=method.upper(), units='kcal/mol',
        eneopt=settings['input_properties'].get('eneopt'),
        source='Native AMBER sander per-residue records; complex minus matched receptor/ligand',
        reference_pdb_atom_order_verified=verified, source_decimal_places=3, printed_residues=len(data['complex']['TDC']),
        nonpolar_note='PBSA surface-area energy is not decomposed by this native PB engine; no arbitrary allocation to residues.' if method == 'pb' else '',
        source_mdout_sha256={role: sha(path / ('_MMPBSA_' + role + '_' + method + '.mdout.0')) for role in data}))
    return rows


def read_rows(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream))


def summarize_decomposition(run_dir, rows=None):
    path = Path(run_dir)
    stream=(path/'decomposition_delta.csv').open() if rows is None else None
    rows=csv.DictReader(stream) if stream is not None else rows
    grouped = {}
    try:
        for row in rows:
            key=(row['token'],int(row['complex_residue']))
            if key not in grouped:grouped[key]={'row':row,'n':0,'mean':{term:0. for term in TERMS},'m2':{term:0. for term in TERMS}}
            item=grouped[key];item['n']+=1
            for term in TERMS:
                value=float(row[term]);difference=value-item['mean'][term];item['mean'][term]+=difference/item['n'];item['m2'][term]+=difference*(value-item['mean'][term])
    finally:
        if stream is not None:stream.close()
    summary = []
    for (token, resid), item in sorted(grouped.items()):
        row = {key: item['row'][key] for key in ('token', 'complex_residue', 'resname', 'chain', 'pdb_resid', 'label', 'role')}
        row['frames'] = item['n']
        for term in TERMS:
            row[term + '_mean'] = item['mean'][term]
            row[term + '_sd'] = math.sqrt(max(0.,item['m2'][term])/(item['n']-1)) if item['n']>1 else ''
        summary.append(row)
    write_csv(path / 'decomposition_summary.csv', summary)
    return summary


def check_closure(run_dir):
    from czy_analysis_support import parse_delta_csv
    path = Path(run_dir)
    energies = parse_delta_csv(path / 'per_frame_energies.csv')
    import itertools
    mapping = read_rows(path / 'residue_map.csv')
    lookup={int(energy[next(iter(energy))]):energy for energy in energies}
    checks=[];seen=set()
    with (path/'decomposition_delta.csv').open() as stream:
      for frame,records in itertools.groupby(csv.DictReader(stream),key=lambda row:int(row['frame'])):
        if frame in seen:raise ValueError('分解 CSV 帧顺序重复，不能合并为一个快照')
        seen.add(frame)
        energy=lookup.get(frame)
        if energy is None and len(energies)==1:energy=energies[0]
        if energy is None:raise ValueError('分解帧与端点能量不匹配')
        values={}
        for row in records:
            token=values.setdefault(row['token'],{});resid=int(row['complex_residue'])
            if resid in token:raise ValueError('同一快照/分解类型含重复残基')
            token[resid]=row
        total_rows=values['TDC'];all_residues=len(total_rows)==len(mapping)
        partition_error=None
        if values.get('SDC') and values.get('BDC'):
            partition_error=max(abs(float(row['total'])-float(values['SDC'][idx]['total'])-float(values['BDC'][idx]['total'])) for idx,row in total_rows.items())
            if partition_error>.02:raise ValueError('TDC 与 SDC+BDC 不一致，超出原生三位小数打印精度：'+str(partition_error))
        decomposed=sum(float(row['total']) for row in total_rows.values())
        endpoint=next(value for key,value in energy.items() if 'TOTAL' in key.upper())
        nonpolar=sum(energy.get(key,0.) for key in ('ENPOLAR','EDISPER'))
        residual=endpoint-decomposed-nonpolar;bound=.0005*2*len(mapping)*4
        if all_residues and abs(residual)>max(.05,bound):raise ValueError('逐残基总和与端点能量不一致：'+str(residual))
        checks.append(dict(frame=frame,all_residues=all_residues,delta_total=endpoint,tdc_sum=decomposed,
                           unassigned_pb_nonpolar=nonpolar,native_print_rounding_residual=residual,
                           per_residue_partition_max_error=partition_error,global_print_rounding_bound=bound))
    if len(checks)!=len(energies):raise ValueError('分解和端点能量的快照数不一致')
    result = dict(status='checked', units='kcal/mol', frames=checks,
                  meaning='All-residue TDC sum plus unassigned native PB nonpolar term matches Delta total within native output precision. Selected subsets do not sum to the system total.')
    save_json(path / 'decomposition_closure.json', result)
    return result


def frame_indices(settings):
    from scipy.io import netcdf_file
    with netcdf_file(settings['amber_trajectory'], 'r', mmap=True) as nc:
        count = nc.variables['coordinates'].shape[0]
        times=[None]*count
        if 'time' in nc.variables:
            variable=nc.variables['time'];units=getattr(variable,'units',b'')
            units=units.decode() if isinstance(units,bytes) else str(units)
            scale={'ps':1.,'picosecond':1.,'picoseconds':1.,'ns':1000.,'nanosecond':1000.,'nanoseconds':1000.,'fs':.001,'femtosecond':.001}.get(units.lower().strip())
            if scale is not None:
                times=[float(value)*scale for value in variable[:]]
                if len(times)!=count or any(not math.isfinite(value) for value in times):raise ValueError('NC 时间轴长度或数值无效')
            del variable
    native=parse_native_input(settings['input_file'])
    start=int(native['startframe']);requested_end=int(native['endframe']);interval=int(native['interval'])
    if requested_end>count and requested_end!=9999999:raise ValueError(f'endframe={requested_end} 超出实际轨迹 {count} 帧')
    end=min(requested_end,count)
    if start < 1 or end < start or interval < 1:
        raise ValueError('无效的保存帧范围')
    return [(i, float(times[i - 1]) if times[i - 1] is not None else None) for i in range(start, end + 1, interval)]


def run_sequence(settings, runner_path):
    """Sequential native snapshots with bounded solver count and checkpoints."""
    import signal
    from czy_analysis_support import parse_delta_csv, summarize_run
    run = Path(settings['run_dir'])
    request = dict(settings)
    selections = frame_indices(settings)
    original = Path(settings['input_file']).read_text()
    fingerprint=dict(files={key:sha(settings[key]) for key in ('complex_topology','receptor_topology','ligand_topology','amber_trajectory')},
                     input_sha256=hashlib.sha256(original.encode()).hexdigest(),temperature=settings['temperature'],
                     preserve_orientation=settings.get('preserve_orientation',False),
                     reference_pdb_sha256=sha(settings['reference_pdb']) if settings.get('reference_pdb') and Path(settings['reference_pdb']).is_file() else None)
    identity=run/'sequence_request_fingerprint.json'
    if identity.exists() and json.loads(identity.read_text())!=fingerprint:
        raise ValueError('拓扑、轨迹、参数或参考结构已改变，不能复用旧检查点。请新建计算。')
    if not identity.exists() and any(run.glob('frame_*/run_status.json')):
        raise ValueError('已有检查点缺少请求摘要，不能静默复用；请新建计算。')
    state_path=run/'run_status.json'
    if state_path.exists():
        previous=json.loads(state_path.read_text())
        if previous.get('status')=='completed':raise ValueError('该运行已完成；请读取结果，勿重复运行。')
        if previous.get('status')=='running' and previous.get('pid')!=os.getpid():
            try:os.kill(int(previous['pid']),0)
            except ProcessLookupError:pass
            else:raise ValueError('同一序列仍在运行，不能并发恢复。')
    save_json(identity,fingerprint)
    (run / 'mmpbsa.in').write_text(original)
    request['input_file'] = str(run / 'mmpbsa.in')
    save_json(run / 'settings.json', request)
    status = dict(status='running', requested_frames=len(selections), completed_frames=0,
                  started_utc=dt.datetime.now(dt.timezone.utc).isoformat(), pid=os.getpid(), backend='amber',
                  mode='Sequential native AMBER snapshots', decomposition='decomp' in settings['input_properties']['blocks'])
    save_json(run / 'run_status.json', status)
    energies = []
    decomposition = False
    decomposition_stream=None
    decomposition_writer=None
    sources = []
    child = None
    def stop(signum, frame):
        if child is not None and child.poll() is None:
            os.killpg(child.pid, signal.SIGTERM)
        raise KeyboardInterrupt('Native endpoint sequence interrupted')
    for signum in (signal.SIGINT, signal.SIGTERM):
        signal.signal(signum, stop)
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    try:
        for ordinal, (frame, time_ps) in enumerate(selections, 1):
            local_dir = run / ('frame_%06d' % frame)
            local_dir.mkdir(exist_ok=True)
            text = set_namelist_values(original, 'general', {'startframe': frame, 'endframe': frame, 'interval': 1})
            selected = local_dir / 'selected_snapshot.in'
            if selected.exists() and selected.read_text() != text:
                raise ValueError('已保存的快照输入与当前请求不一致；请新建运行。')
            selected.write_text(text)
            local = dict(settings, input_file=str(selected), run_dir=str(local_dir), frame_mode='batch',
                         open_analyzer_on_completion=False)
            save_json(local_dir / 'request_settings.json', local)
            print(f'Native snapshot {ordinal}/{len(selections)}; saved frame {frame}; time {time_ps} ps', flush=True)
            complete = local_dir / 'run_status.json'
            if not complete.exists() or json.loads(complete.read_text()).get('status') != 'completed':
                if complete.exists():
                    previous=json.loads(complete.read_text())
                    if previous.get('status')=='running':
                        try:os.kill(int(previous['pid']),0)
                        except ProcessLookupError:pass
                        else:raise ValueError('快照子进程仍在运行，不能并发重试。')
                    # Keep the failed attempt and its logs before starting a fresh child.
                    archive=local_dir/'previous_attempts'/dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
                    archive.mkdir(parents=True)
                    for item in list(local_dir.iterdir()):
                        if item.name not in {'selected_snapshot.in','request_settings.json','previous_attempts'}:
                            item.rename(archive/item.name)
                with (local_dir / 'native_stdout.log').open('a') as log:
                    child = subprocess.Popen([sys.executable, '-B', str(runner_path), '--settings', str(local_dir / 'request_settings.json')],
                                             cwd=local_dir, env=env, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
                    if child.wait():
                        raise RuntimeError('原生快照计算失败：' + str(local_dir))
            values = parse_delta_csv(local_dir / 'per_frame_energies.csv')
            if len(values) != 1:
                raise ValueError('每个检查点必须只有一个保存帧的结果')
            energy = values[0]
            energy[next(iter(energy))] = frame
            energies.append(energy)
            if status['decomposition']:
                frame_rows = read_rows(local_dir / 'decomposition_delta.csv')
                for row in frame_rows:
                    row.update(frame=frame, time_ps=time_ps)
                if decomposition_writer is None:
                    decomposition_stream=(run/'decomposition_delta.csv').open('w',newline='')
                    decomposition_writer=csv.DictWriter(decomposition_stream,fieldnames=list(frame_rows[0]));decomposition_writer.writeheader()
                decomposition_writer.writerows(frame_rows);decomposition_stream.flush();decomposition=True
            sources.append(dict(frame=frame, time_ps=time_ps, run_dir=str(local_dir),
                                native_result_sha256=sha(local_dir / 'FINAL_RESULTS_MMPBSA.dat')))
            status.update(completed_frames=ordinal, last_completed_frame=frame)
            save_json(run / 'run_status.json', status)
        with (run / 'per_frame_energies.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(energies[0]))
            stream.write('Delta Energy Terms\n')
            writer.writeheader()
            writer.writerows(energies)
        _, stats = summarize_run(run)
        lines = ['CZY aggregate of genuine sequential native AMBER calculations',
                 'Frames: ' + str(len(energies)), 'Units: kcal/mol; no automatic entropy correction',
                 'Component\tMean\tSample SD']
        lines += [key + '\t' + str(value['mean_kcal_mol']) + '\t' + str(value['sd_kcal_mol']) for key, value in stats.items()]
        (run / 'FINAL_RESULTS_MMPBSA.dat').write_text('\n'.join(lines) + '\n')
        if decomposition:
            decomposition_stream.close();decomposition_stream=None
            summarize_decomposition(run)
            first = Path(sources[0]['run_dir'])
            for name in ('residue_map.csv', 'decomposition_metadata.json'):
                (run / name).write_bytes((first / name).read_bytes())
            check_closure(run)
        save_json(run / 'native_frame_sources.json', sources)
        status.update(status='postprocessing',frames=len(energies));save_json(run/'run_status.json',status)
        from czy_endpoint_analysis import export_all
        export_all(run,run/'figures',copy_data=False)
        status.update(status='completed', frames=len(energies), exit_code=0)
        print('Native sequence completed:', run, flush=True)
        return 0
    except BaseException as error:
        status.update(status='interrupted' if isinstance(error, KeyboardInterrupt) else 'failed', error=repr(error), exit_code=1)
        raise
    finally:
        if decomposition_stream is not None:decomposition_stream.close()
        status['finished_utc'] = dt.datetime.now(dt.timezone.utc).isoformat()
        save_json(run / 'run_status.json', status)
