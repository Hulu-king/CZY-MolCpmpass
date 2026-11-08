"""Measure the existing response construction in a fresh, isolated CPU process.

This measures performance, not scientific model accuracy. Output directories
are new, and the supplied XYZ is read without modifying it. Peak RSS is sampled
per stage; getrusage also records the process's cumulative high-water mark.
"""

import argparse
from contextlib import contextmanager
import hashlib
import inspect
import json
import os
from pathlib import Path
import resource
import shutil
import sys
import threading
import time
import traceback


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def memory_bytes(path, key):
    for line in Path(path).read_text().splitlines():
        if line.startswith(key + ':'):
            return int(line.split()[1]) * 1024
    raise RuntimeError('Missing Linux memory field: ' + key)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--geometry', required=True)
    parser.add_argument('--method', choices=['HF', 'PBE', 'B3LYP', 'PBE0', 'CAM-B3LYP', 'WB97X'], required=True)
    parser.add_argument('--basis', required=True)
    parser.add_argument('--grid', type=int, choices=range(1, 8), default=5)
    parser.add_argument('--states', type=int, default=3)
    parser.add_argument('--construction', choices=['original', 'bounded'], default='original')
    parser.add_argument('--working-memory-mb', type=int, default=128)
    parser.add_argument('--reference-directory')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    geometry = Path(args.geometry).resolve()
    reference_directory = Path(args.reference_directory).resolve() if args.reference_directory else None
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    geometry_hash = sha256(geometry)
    text = geometry.read_text().splitlines()
    count = int(text[0])
    atoms = [(row.split()[0], tuple(map(float, row.split()[1:4])))
             for row in text[2:2 + count]]
    if len(atoms) != count or not 1 <= args.states <= 30:
        raise ValueError('Invalid first XYZ geometry or state count')
    for key in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
        os.environ[key] = '2'
    os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
    os.chdir(output)
    records = []
    result = {
        'passed': False,
        'scope': 'Existing implementation resource baseline; no model-accuracy acceptance',
        'geometry': str(geometry),
        'geometry_sha256': geometry_hash,
        'geometry_frame_zero_based': 0,
        'method': args.method,
        'basis': args.basis,
        'dft_grid_level': None if args.method == 'HF' else args.grid,
        'threads': 2,
        'construction': args.construction,
        'comparison_thresholds': {'matrix_max_abs_error_hartree': 1e-8,
                                  'energy_max_abs_error_hartree': 1e-7,
                                  'oscillator_max_abs_error': 1e-6},
        'reference_protocol': 'When comparing matrices, use the exact saved reference '
                              'MO frame after an independent SCF energy control. '
                              'Raw A/B entries are not invariant to MO signs or rotations.',
        'stages': records,
        'rss_sampling_interval_seconds': 0.02,
        'sampled_peak_is_not_exact_peak': True,
        'cumulative_high_water_mark_unit': 'bytes; Linux ru_maxrss KiB converted to bytes',
        'scientifically_validated': False,
    }

    def write(name, data):
        (output / name).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')

    @contextmanager
    def stage(name):
        record = {'name': name, 'rss_before_bytes': memory_bytes('/proc/self/status', 'VmRSS')}
        record['host_available_before_bytes'] = memory_bytes('/proc/meminfo', 'MemAvailable')
        if record['host_available_before_bytes'] < 8 * 1024**3:
            raise RuntimeError('Host available memory below the declared 8 GiB reserve')
        peaks = [record['rss_before_bytes']]
        available = [record['host_available_before_bytes']]
        stop = threading.Event()

        def sample():
            while not stop.wait(0.02):
                peaks.append(memory_bytes('/proc/self/status', 'VmRSS'))
                available.append(memory_bytes('/proc/meminfo', 'MemAvailable'))

        monitor = threading.Thread(target=sample, daemon=True)
        monitor.start()
        started = time.perf_counter()
        try:
            yield
            record['completed'] = True
        finally:
            record['seconds'] = time.perf_counter() - started
            stop.set()
            monitor.join()
            record['rss_after_bytes'] = memory_bytes('/proc/self/status', 'VmRSS')
            record['sampled_peak_rss_bytes'] = max(*peaks, record['rss_after_bytes'])
            record['host_available_min_sampled_bytes'] = min(available)
            record['cumulative_process_peak_rss_bytes'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
            record['samples'] = len(peaks)
            records.append(record)
            write('progress.json', result)
            print(json.dumps(record), flush=True)

    write('protocol.json', result)
    try:
        with stage('imports'):
            import numpy as np
            import pyscf
            from pyscf import dft, gto, lib, scf
            from czy_workbench.electronic_response import bounded_matrices, dense_solve
        lib.num_threads(2)
        result['versions'] = {'python': sys.version, 'pyscf': pyscf.__version__, 'numpy': np.__version__}
        result['benchmark_sha256'] = sha256(__file__)
        result['response_source_sha256'] = sha256(ROOT / 'czy_workbench/electronic_response.py')
        with stage('molecule_and_scf'):
            mol = gto.M(atom=atoms, basis=args.basis, unit='Angstrom', charge=0,
                        spin=0, verbose=4, output=str(output / 'pyscf.log'), max_memory=1500)
            if args.method == 'HF':
                mf = scf.RHF(mol)
            else:
                mf = dft.RKS(mol)
                mf.xc = {'PBE': 'pbe', 'PBE0': 'pbe0', 'B3LYP': 'b3lyp',
                         'CAM-B3LYP': 'cam-b3lyp', 'WB97X': 'wb97x'}[args.method]
                mf.grids.level = args.grid
            mf.conv_tol = 1e-9
            mf.conv_tol_grad = 1e-6
            mf.max_cycle = 100
            mf.chkfile = str(output / 'wavefunction.chk')
            energy = mf.kernel()
            if not mf.converged:
                raise RuntimeError('Reference SCF did not converge')
        result['scf_energy_hartree'] = float(energy)
        if reference_directory:
            reference = json.loads((reference_directory / 'result.json').read_text())
            if reference.get('passed') is not True:
                raise ValueError('Reference benchmark did not finish successfully')
            for key in ['geometry_sha256', 'method', 'basis', 'dft_grid_level', 'threads', 'versions']:
                if result[key] != reference[key]:
                    raise ValueError('Reference protocol mismatch: ' + key)
            difference = float(energy) - reference['scf_energy_hartree']
            if abs(difference) > 1e-9:
                raise ValueError('Independent reference SCF energy control failed')
            checkpoint = reference_directory / 'wavefunction.chk'
            copied_checkpoint = output / 'response-reference.chk'
            shutil.copy2(checkpoint, copied_checkpoint)
            if sha256(checkpoint) != sha256(copied_checkpoint):
                raise ValueError('Reference checkpoint copy differs')
            reference_mol, saved = scf.chkfile.load_scf(str(copied_checkpoint))
            if (reference_mol.nao_nr() != mol.nao_nr()
                    or np.max(np.abs(reference_mol.atom_coords() - mol.atom_coords())) > 1e-12):
                raise ValueError('Reference checkpoint molecular identity mismatch')
            for key in ['e_tot', 'mo_energy', 'mo_occ', 'mo_coeff']:
                setattr(mf, key, saved[key])
            result['independent_scf_energy_hartree'] = float(energy)
            result['independent_scf_energy_difference_hartree'] = difference
            result['scf_energy_hartree'] = float(mf.e_tot)
            result['matrix_reference_checkpoint'] = {
                'source': str(checkpoint), 'copy': copied_checkpoint.name,
                'sha256': sha256(copied_checkpoint),
            }
        result['basis_functions'] = mol.nao_nr()
        nocc = int(np.count_nonzero(mf.mo_occ))
        nvir = len(mf.mo_occ) - nocc
        dimension = nocc * nvir
        if not args.states <= dimension <= 1200:
            raise ValueError('Outside current direct-response dimension bounds')
        td = mf.TDHF() if args.method == 'HF' else mf.TDDFT()
        td.singlet = True
        result['get_ab_source_sha256'] = sha256(inspect.getsourcefile(td.get_ab))
        original_integrator = getattr(mf, '_numint', None)
        original_loop = getattr(original_integrator, 'block_loop', None)
        with stage('get_ab' if args.construction == 'original' else 'get_ab_bounded'):
            if args.construction == 'original':
                a, b = td.get_ab()
            else:
                a, b, construction = bounded_matrices(td, mf, args.working_memory_mb)
                result['matrix_construction'] = construction
            a = a.reshape(dimension, dimension)
            b = b.reshape(dimension, dimension)
        if (getattr(mf, '_numint', None) is not original_integrator
                or getattr(original_integrator, 'block_loop', None) != original_loop):
            raise RuntimeError('Original reference/integrator was changed')
        with stage('save_matrices'):
            np.save(output / 'a.npy', a)
            np.save(output / 'b.npy', b)
        result['response_dimension'] = dimension
        result['responses'] = {}
        for response in ['TDA', 'TD']:
            with stage('solve_' + response):
                energies, x, y, proof = dense_solve(a, b, response, args.states)
                td.e = energies
                td.xy = [(x[:, i].reshape(nocc, nvir), y[:, i].reshape(nocc, nvir))
                         for i in range(len(energies))]
                oscillator = td.oscillator_strength(gauge='length')
            result['responses'][response] = {
                'energies_hartree': energies.tolist(),
                'oscillator_strength_length': oscillator.tolist(),
                'solver': proof,
            }
        if reference_directory:
            comparison = {'reference': str(reference_directory),
                          'reference_result_sha256': sha256(reference_directory / 'result.json')}
            result['comparison'] = comparison
            for label, matrix in [('a', a), ('b', b)]:
                previous = np.load(reference_directory / (label + '.npy'), allow_pickle=False)
                if previous.shape != matrix.shape:
                    raise ValueError('Reference matrix shape mismatch')
                error = float(np.max(np.abs(matrix - previous)))
                comparison[label + '_max_abs_error_hartree'] = error
                if error > 1e-8:
                    raise ValueError('Response matrix equivalence failed: ' + label)
            for response in ['TDA', 'TD']:
                old, new = reference['responses'][response], result['responses'][response]
                energy_error = float(np.max(np.abs(np.array(old['energies_hartree']) - new['energies_hartree'])))
                oscillator_error = float(np.max(np.abs(np.array(old['oscillator_strength_length']) - new['oscillator_strength_length'])))
                comparison[response] = {'energy_max_abs_error_hartree': energy_error,
                                        'oscillator_max_abs_error': oscillator_error}
                if energy_error > 1e-7 or oscillator_error > 1e-6:
                    raise ValueError('Excitation equivalence failed: ' + response)
            result['comparison'] = comparison
        if sha256(geometry) != geometry_hash:
            raise RuntimeError('Original geometry changed')
        result['passed'] = True
    except BaseException:
        result['error'] = traceback.format_exc()
    finally:
        write('result.json', result)
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
