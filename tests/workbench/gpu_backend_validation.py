"""Compare installed CPU/CUDA backends with immutable teaching water inputs."""
from pathlib import Path
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import threading
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from czy_workbench import core

OUT = ROOT / 'exports/qmmm_gpu_validation_20261029'
EXAMPLES = ROOT / 'packaging/workbench/examples'
THREADS = 4
FLOAT = r'[-+]?\d+(?:\.\d*)?(?:[Ee][-+]?\d+)?'


def execute(program, args, directory, log, stdin=None):
    samples = []
    stopped = threading.Event()
    with (directory/log).open('w') as stream:
        started = time.perf_counter()
        process = subprocess.Popen([str(program), *args], cwd=directory,
            env=core.environment(str(program), THREADS, directory),
            stdin=subprocess.PIPE if stdin is not None else subprocess.DEVNULL,
            stdout=stream, stderr=subprocess.STDOUT, text=True)
        def monitor():
            while not stopped.is_set():
                try:
                    text = subprocess.check_output(['nvidia-smi',
                        '--query-compute-apps=pid,used_memory', '--format=csv,noheader,nounits'],
                        text=True, stderr=subprocess.DEVNULL, timeout=3)
                    for line in text.splitlines():
                        pid, memory = line.split(',')[:2]
                        if int(pid.strip()) == process.pid:
                            samples.append(float(memory.strip()))
                except (OSError, ValueError, subprocess.SubprocessError):
                    pass
                stopped.wait(.25)
        thread = threading.Thread(target=monitor, daemon=True)
        thread.start()
        try:
            process.communicate(input=stdin, timeout=240)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
            raise
        finally:
            elapsed = time.perf_counter()-started
            stopped.set()
            thread.join(timeout=4)
    if process.returncode:
        raise RuntimeError(f'{program}: exit {process.returncode}; see {directory/log}')
    return {'wall_seconds': elapsed, 'gpu_peak_mib': max(samples, default=0),
            'gpu_observed': bool(samples), 'directory': str(directory)}


def standalone_input(case):
    if case == 'water':
        text = (EXAMPLES/'water_energy.inp').read_text()
    else:
        source = ROOT/'packaging/workbench/gpu-20261029/cp2k-2026.2/benchmarks/QS/H2O-32.inp'
        text = source.read_text().replace('RUN_TYPE MD', 'RUN_TYPE ENERGY_FORCE')
        text = text.replace('IGNORE_CONVERGENCE_FAILURE', 'EPS_SCF 1.0E-7\n      MAX_SCF 240')
        text = text.replace('MINIMIZER DIIS', 'MINIMIZER DIIS\n        PRECONDITIONER FULL_SINGLE_INVERSE')
        # Official water coordinates and LDA/TZV2P benchmark; strict SCF here.
    return text.replace('&END FORCE_EVAL', '''  &PRINT
    &FORCES ON
      FILENAME =forces.xyz
    &END FORCES
  &END PRINT
&END FORCE_EVAL''')


def cp2k_result(directory):
    parsed = core.parse_cp2k_output(directory/'cp2k.out')
    if not parsed['program_ended'] or parsed['scf_failure'] or not parsed['energies_hartree']:
        raise RuntimeError(f'Incomplete or unconverged CP2K calculation: {directory}')
    forces = []
    for line in (directory/'forces.xyz').read_text().splitlines()[2:]:
        fields = line.split()
        if len(fields) == 4:
            try:
                forces.extend(float(v) for v in fields[1:])
            except ValueError:
                pass
        elif len(fields) == 6 and fields[0].isdigit() and fields[1].isdigit():
            forces.extend(float(v) for v in fields[3:])
    if not forces:
        raise RuntimeError(f'Missing forces: {directory}')
    return parsed['energies_hartree'][-1], forces


def one_standalone(case, backend, repeat):
    directory = OUT/'runs'/f'{case}_{backend}_{repeat}'
    directory.mkdir(parents=True, exist_ok=False)
    (directory/'input.inp').write_text(standalone_input(case))
    program = Path(core.configuration()['cp2k_gpu' if backend == 'gpu' else 'cp2k'])
    result = execute(program, ['-i','input.inp','-o','cp2k.out'], directory, 'process.log')
    result['energy'], result['forces'] = cp2k_result(directory)
    result.update(backend=backend, repeat=repeat, energy_unit='hartree', force_unit='hartree/bohr')
    return result


def one_joint(backend, repeat):
    directory = OUT/'runs'/f'joint_{backend}_{repeat}'
    directory.mkdir(parents=True, exist_ok=False)
    for name in ['two_water.gro','two_water.top','two_water.ndx']:
        shutil.copy2(EXAMPLES/name, directory/name)
    mdp = (EXAMPLES/'two_water.mdp').read_text()+'\nnstfout = 1\nnstxout = 1\n'
    (directory/'joint.mdp').write_text(mdp)
    (directory/'plumed.dat').write_text('d: DISTANCE ATOMS=1,4 NOPBC\nPRINT ARG=d FILE=COLVAR STRIDE=1\n')
    program = Path(core.configuration()['gromacs_qmmm_gpu' if backend == 'gpu' else 'gromacs_qmmm'])
    execute(program, ['grompp','-c','two_water.gro','-p','two_water.top','-f','joint.mdp',
        '-n','two_water.ndx','-o','run.tpr'], directory, 'grompp.log')
    result = execute(program, ['mdrun','-s','run.tpr','-deffnm','joint','-ntomp',str(THREADS),
        '-plumed','plumed.dat'], directory, 'process.log')
    execute(program, ['energy','-f','joint.edr','-o','potential.xvg'], directory, 'energy.log', 'Potential\n0\n')
    execute(program, ['dump','-f','joint.trr'], directory, 'forces.dump')
    potential = [line.split() for line in (directory/'potential.xvg').read_text().splitlines()
                 if line.strip() and not line.startswith(('#','@'))]
    result['energy'] = float(potential[-1][1])
    forces = re.findall(r'f\[\s*\d+\]\s*=\s*\{\s*('+FLOAT+r'),\s*('+FLOAT+r'),\s*('+FLOAT+r')\s*\}', (directory/'forces.dump').read_text())
    result['forces'] = [float(v) for row in forces for v in row]
    if len(result['forces']) != 18:
        raise RuntimeError(f'Expected six-atom forces: {directory}')
    _, cv = core.parse_colvar(directory/'COLVAR')
    if abs(cv[0][1]-.3)>1e-4:
        raise RuntimeError(f'Unexpected joint PLUMED distance: {directory}')
    cp2k_outputs = list(directory.glob('*cp2k.out'))
    if not cp2k_outputs or any(core.parse_cp2k_output(p)['scf_failure'] for p in cp2k_outputs):
        raise RuntimeError(f'Joint CP2K convergence not verified: {directory}')
    result.update(backend=backend, repeat=repeat, energy_unit='kJ/mol', force_unit='kJ/mol/nm')
    return result


def compare(case, records):
    cpu = [r for r in records if r['backend']=='cpu']
    gpu = [r for r in records if r['backend']=='gpu']
    reference = cpu[0]
    energy_diff = max(abs(r['energy']-reference['energy']) for r in records)
    force_diff = max(abs(a-b) for r in records for a,b in zip(r['forces'],reference['forces']))
    if any(len(r['forces'])!=len(reference['forces']) for r in records):
        raise RuntimeError('Force shape mismatch')
    tolerance = 1e-3 if case=='joint' else 1e-6
    gpu_observed = any(r['gpu_observed'] for r in gpu)
    input_name = 'joint.mdp' if case=='joint' else 'input.inp'
    input_hashes = {core.sha256(Path(r['directory'])/input_name) for r in records}
    if len(input_hashes)!=1:
        raise RuntimeError('CPU/GPU input settings differ')
    timings = {b: {'mean_seconds': statistics.mean(r['wall_seconds'] for r in rows),
                   'stdev_seconds': statistics.stdev(r['wall_seconds'] for r in rows),
                   'median_seconds': statistics.median(r['wall_seconds'] for r in rows)}
               for b,rows in [('cpu',cpu),('gpu',gpu)]}
    return {'case':case, 'passed': energy_diff<=tolerance and force_diff<=tolerance and gpu_observed,
        'max_energy_difference':energy_diff, 'max_force_difference':force_diff,
        'energy_unit':reference['energy_unit'], 'force_unit':reference['force_unit'],
        'energy_tolerance':tolerance, 'force_tolerance':tolerance, 'gpu_observed':gpu_observed,
        'input_sha256':next(iter(input_hashes)),
        'timings':timings, 'cpu_over_gpu_median':timings['cpu']['median_seconds']/timings['gpu']['median_seconds'],
        'records':records}


def main():
    selected = sys.argv[1:] or ['water','water32','joint']
    report_path = OUT/'benchmark.json'
    report = json.loads(report_path.read_text()) if report_path.exists() else {
        'scope':'Software water validation only; no enzyme research calculation',
        'threads':THREADS, 'mpi_ranks':1, 'repetitions':3, 'cases':{}}
    for case in selected:
        records = []
        for repeat in range(3):
            # Alternate order so startup/temperature drift does not always favor one backend.
            for backend in (['cpu','gpu'] if repeat%2==0 else ['gpu','cpu']):
                print(f'{case} {backend} repeat={repeat}', flush=True)
                records.append(one_joint(backend,repeat) if case=='joint' else one_standalone(case,backend,repeat))
        report['cases'][case] = compare(case, records)
        report['passed'] = all(v['passed'] for v in report['cases'].values())
        core.atomic_json(report_path, report)
        print(json.dumps({k:v for k,v in report['cases'][case].items() if k!='records'}),flush=True)
        if not report['cases'][case]['passed']:
            raise RuntimeError(f'{case} validation failed; see {report_path}')


if __name__ == '__main__':
    main()
