"""Register only completed, consistent teaching-water backend validation."""
from pathlib import Path
from datetime import datetime, timezone
import json
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from czy_workbench import core

out=ROOT/'exports/qmmm_gpu_validation_20261029'
report=json.loads((out/'benchmark.json').read_text())
assert set(report['cases'])=={'water','water32','joint'}
assert report['passed'] and all(v['passed'] for v in report['cases'].values())
assert 'found 0 matrix-matrix multiplication errors' in (out/'dbcsr-selected-kernels.log').read_text()
preserved=json.loads((out/'cpu-backends-preserved.json').read_text())
assert all(v['unchanged'] for v in preserved.values())
for case,data in report['cases'].items():
    input_name='joint.mdp' if case=='joint' else 'input.inp'
    hashes={core.sha256(Path(record['directory'])/input_name) for record in data['records']}
    assert len(hashes)==1,(case,hashes)
    data['input_sha256']=next(iter(hashes))
core.atomic_json(out/'benchmark.json',report)

relative_files=['runtime/cp2k-gpu/bin/cp2k','runtime/cp2k-gpu/bin/cp2k.psmp',
    'runtime/cp2k-gpu/lib/libcp2k.so','runtime/cp2k-gpu/lib/libcp2k.so.2026.2',
    'runtime/cp2k-gpu/lib/libdbcsr.so','runtime/cp2k-gpu/lib/libdbcsr.so.2.10',
    'runtime/cp2k-gpu/lib/libdbcsr.so.2.10.0',
    'runtime/gromacs-qmmm-gpu/bin/gmx_mpi_d',
    'runtime/gromacs-qmmm-gpu/lib/libgromacs_mpi_d.so.11',
    'runtime/gromacs-qmmm-gpu/lib/libgromacs_mpi_d.so.11.0.0']
manifest={'schema':1,'created_utc':datetime.now(timezone.utc).isoformat(),
    'qm_gpu':'CUDA','mm_gpu':'disabled','cuda_version':'13.0','cuda_architecture':'sm_120',
    'gpu_model':'NVIDIA GeForce RTX 5070 Ti Laptop GPU',
    'validation':{'passed':True,'scope':report['scope'],'cases':list(report['cases']),
                  'repetitions':report['repetitions'],'enzyme_scientifically_validated':False},
    'validation_report':str(out/'benchmark.json'),
    'files':{str(ROOT/p):core.sha256(ROOT/p) for p in relative_files}}
core.atomic_json(ROOT/'runtime/cp2k-gpu/backend.json',manifest)
print(json.dumps({'registered':True,'cases':list(report['cases']),'files':len(relative_files)}))
