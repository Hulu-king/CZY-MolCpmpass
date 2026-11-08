"""Free-engine execution and independent finite-difference numerical references."""
import argparse,json,math,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
import numpy as np
from pyscf import gto,scf,lib
from pyscf.data import nist
lib.num_threads(2)
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);parser.add_argument('--cp2k',action='store_true');parser.add_argument('--scan-only',action='store_true');parser.add_argument('--scan-case',choices=['all','h2','free-grid','cube','torsion','failures'],default='all');parser.add_argument('--reference-grid')
parser.add_argument('--state-reuse-probe',action='store_true')
parser.add_argument('--scan-wall-seconds',type=int,default=3600)
args=parser.parse_args()
if not 1 <= args.scan_wall_seconds <= 86400:parser.error('--scan-wall-seconds must be 1..86400')
if args.scan_only and not args.cp2k:parser.error('--scan-only requires --cp2k')
if args.scan_case!='all' and not args.scan_only:parser.error('--scan-case requires --scan-only')
if args.reference_grid and not (args.scan_only and args.scan_case=='free-grid'):parser.error('--reference-grid requires the free-grid scan case')
if args.state_reuse_probe and (not args.cp2k or args.scan_only):parser.error('--state-reuse-probe requires --cp2k without --scan-only')
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
cases=[];checks=[]
def check(name,condition,**evidence):
    checks.append(dict(name=name,passed=bool(condition),**evidence))
    (out/'progress.json').write_text(json.dumps(checks,indent=2))
    if not condition:raise AssertionError(name)
def run(name,atoms,**settings):
    directory=out/name;directory.mkdir()
    payload=dict(atoms=atoms,settings=dict(engine='cp2k' if args.cp2k else 'pyscf',task='sp',method='PBE' if args.cp2k else 'HF',basis='DZVP-MOLOPT-SR-GTH' if args.cp2k else 'sto-3g',charge=0,multiplicity=1,threads=2,max_steps=100,**settings.pop('extra',{})),frozen_indices=settings.pop('frozen',[]))
    payload['settings'].update(settings)
    (directory/'request.json').write_text(json.dumps(payload,indent=2))
    with (directory/'worker.log').open('x') as stream:
        process=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=directory,stdout=stream,stderr=subprocess.STDOUT,timeout=(args.scan_wall_seconds if payload['settings']['task']=='scan' else 600) if args.cp2k else 120)
    result=json.loads((directory/'result.json').read_text());cases.append(dict(name=name,returncode=process.returncode,result_path=str(directory/'result.json')))
    return result,process.returncode


def cp2k_cli_energy(name, atoms, input_source, projection):
    """Independent executable, with the exact declared cell and translation."""
    import re
    from czy_workbench import core
    from czy_workbench.execution import ExecutionSpec,run_capture
    from czy_workbench.quality import cp2k_method
    directory=out/name;directory.mkdir()
    shift=projection['coordinate_translation_angstrom']
    block='\n'.join('      '+atom['element']+' '+' '.join(f'{atom[key]+shift[j]:.10f}' for j,key in enumerate(('x','y','z'))) for atom in atoms)
    text,count=re.subn(r'(&COORD\n).*?(\n\s*&END COORD)',lambda match:match[1]+block+match[2],Path(input_source).read_text(),flags=re.S)
    assert count==1
    (directory/'input.inp').write_text(text)
    spec=ExecutionSpec(core.configuration()['cp2k'],['-i','input.inp','-o','cp2k.out'],
                       environment=core.environment(core.configuration()['cp2k'],threads=2),cwd=str(directory),timeout_seconds=300)
    process=run_capture(spec)
    (directory/'execution.log').write_text(process.stdout+process.stderr)
    parsed=core.parse_cp2k_output(directory/'cp2k.out')
    quality=cp2k_method((directory/'cp2k.out').read_text(),{'run_type':'ENERGY_FORCE'})
    check('actual CP2K CLI '+name+' energy completes with fixed source cell',
          process.returncode==0 and parsed['program_ended'] and quality['status']=='passed' and quality['scf_converged_observations']==1)
    return parsed['energies_hartree'][-1]


def cp2k_checks():
    """Actual C API/CLI derivatives and a genuinely free water bond."""
    import copy
    from czy_workbench import core
    from czy_workbench.execution import ExecutionSpec,run_capture
    from czy_workbench.molecular_quantum import read_quantum_output
    limits=dict(energy_hartree=1e-8,gradient_hartree_per_bohr=5e-5,
                finite_difference_step_angstrom=2e-4,free_bond_energy_hartree=1e-7,
                free_bond_angstrom=1e-4,reference_interval_angstrom=[.8,1.2],
                reference_x_tolerance_angstrom=1e-8,frozen_error_angstrom=0)
    (out/'predeclared_limits.json').write_text(json.dumps(limits,indent=2)+'\n')
    h2=[dict(element='H',atom_id='hA',x=0.,y=0.,z=0.),dict(element='H',atom_id='hB',x=.9,y=0.,z=0.)]
    point,code=run('h2-capi-sp',h2)
    check('CP2K actual energy/force worker and bounded result reader agree',
          code==0 and read_quantum_output(out/'h2-capi-sp/result.json')['engine']=='CP2K')
    native=[]
    for name,delta in [('native',0.),('minus',-2e-4),('plus',2e-4)]:
        geometry=copy.deepcopy(h2);geometry[1]['x']+=delta
        native.append(cp2k_cli_energy('h2-cli-'+name,geometry,out/'h2-capi-sp/input.inp',point['projection']))
    error=abs(point['energy_hartree']-native[0])
    check('C API energy agrees with independent executable input',error<=limits['energy_hartree'],difference_hartree=error)
    numerical=(native[2]-native[1])/4e-4*.52917720859
    analytic=point['gradient_hartree_per_bohr'][1][0]
    check('C API gradient sign and units agree with independent executable finite differences',
          abs(analytic-numerical)<=limits['gradient_hartree_per_bohr'],analytic=analytic,numerical=numerical,difference=analytic-numerical)
    constrained,code=run('h2-capi-equality',h2,task='opt',frozen=[0],internal_constraints=[dict(kind='B',atom_indices=[0,1],target=.85)])
    distance=math.dist([constrained['atoms'][0][key] for key in ('x','y','z')],[constrained['atoms'][1][key] for key in ('x','y','z')])
    check('actual C API equality retains exact frozen coordinates and distinguishes full stationarity',
          code==0 and constrained['optimized'] and constrained['atoms'][0]==h2[0]
          and abs(distance-.85)<=1e-5 and not constrained['stationary_geometry'],actual_bond_angstrom=distance)
    for name,change in [('moved-frozen',lambda data:data['atoms'][0].update(x=.02)),
                        ('wrong-Bohr',lambda data:data.update(bohr_angstrom=.52917721092)),
                        ('wrong-target',lambda data:data['calculation']['internal_constraints'][0].update(target=.86)),
                        ('relaxed-threshold',lambda data:data['optimization'].update(projected_gradient_tolerance=.01))]:
        data=copy.deepcopy(constrained);change(data);path=out/(name+'-EXPECTED-REFUSAL.json');path.write_text(json.dumps(data,indent=2)+'\n')
        try:read_quantum_output(path)
        except ValueError as error:check('actual CP2K result refuses '+name,True,refusal=str(error))
        else:raise AssertionError('Tampered CP2K result accepted: '+name)
    theta=math.radians(110.)
    water=[dict(element='O',atom_id='O',x=0.,y=0.,z=0.),dict(element='H',atom_id='H1',x=.98,y=0.,z=0.),
           dict(element='H',atom_id='H2',x=1.1*math.cos(theta),y=1.1*math.sin(theta),z=0.)]
    relaxed,code=run('water-free-bond',water,task='opt',frozen=[0,1],internal_constraints=[dict(kind='A',atom_indices=[1,0,2],target=110.)])
    check('actual CP2K angle-constrained water optimization converges with a genuinely free bond',
          code==0 and relaxed['optimized'] and relaxed['atoms'][:2]==water[:2]
          and all(row['satisfied'] for row in relaxed['optimization']['constraint_observations']))
    directory=out/'water-independent-scalar';directory.mkdir()
    (directory/'request.json').write_bytes((out/'water-free-bond/request.json').read_bytes())
    source='''import json,math,sys
from pathlib import Path
sys.path.insert(0,ROOT_VALUE)
from scipy.optimize import minimize_scalar
from czy_workbench.cp2k_backend import Potential
request=json.loads(Path('request.json').read_text())
potential=Potential(request['atoms'],request['settings'])
theta=math.radians(110.)
def energy(distance):
    return potential.CalcEnergy([0.,0.,0.,.98,0.,0.,distance*math.cos(theta),distance*math.sin(theta),0.])
try:
    minimum=minimize_scalar(energy,bounds=(.8,1.2),method='bounded',options=dict(xatol=1e-8))
    assert minimum.success
    result=dict(success=bool(minimum.success),bond_angstrom=float(minimum.x),energy_hartree=float(minimum.fun),evaluations=len(potential.evaluations),scope='Independent scalar optimizer, identical CP2K cell/plane/potential; not experimental model validation')
finally:potential.close()
Path('reference.json').write_text(json.dumps(result,indent=2)+'\\n')
'''.replace('ROOT_VALUE',repr(str(ROOT)))
    (directory/'reference.py').write_text(source)
    process=run_capture(ExecutionSpec(sys.executable,['-B','reference.py'],cwd=str(directory),
                                     environment=core.environment(sys.executable,threads=2),timeout_seconds=600))
    (directory/'execution.log').write_text(process.stdout+process.stderr)
    check('independent same-cell CP2K scalar minimization completes',process.returncode==0)
    reference=json.loads((directory/'reference.json').read_text())
    distance=math.dist([relaxed['atoms'][0][key] for key in ('x','y','z')],[relaxed['atoms'][2][key] for key in ('x','y','z')])
    difference=relaxed['energy_hartree']-reference['energy_hartree']
    check('shared Cartesian equality solution matches independent free-bond minimization',
          abs(difference)<=limits['free_bond_energy_hartree'] and abs(distance-reference['bond_angstrom'])<=limits['free_bond_angstrom'],
          energy_error_hartree=difference,bond_error_angstrom=distance-reference['bond_angstrom'],reference=reference)
    check('the free water bond really changed from the starting structure',abs(distance-1.1)>1e-4,initial_angstrom=1.1,final_angstrom=distance)
    incomplete,code=run('water-iteration-limit',water,task='opt',max_steps=1,frozen=[0,1],internal_constraints=[dict(kind='A',atom_indices=[1,0,2],target=110.)])
    check('actual iteration limit retains numerical evidence without optimized/adoptable flags',
          code==0 and not incomplete['optimized'] and not incomplete['optimization']['converged']
          and not read_quantum_output(out/'water-iteration-limit/result.json')['adoption_eligible'])
    for name,extra in [('all-frozen',dict(frozen=[0,1])),('frozen-conflict',dict(frozen=[0,1],internal_constraints=[dict(kind='B',atom_indices=[0,1],target=.85)]))]:
        refused,code=run(name,h2,task='opt',**extra)
        check(name+' refuses before CP2K force environment or SCF',code!=0 and refused['normal'] is False and not (out/name/'cp2k.out').exists())
    directory=out/'forced-scf-failure';directory.mkdir()
    (directory/'request.json').write_bytes((out/'h2-capi-sp/request.json').read_bytes())
    source='''import json,sys
from pathlib import Path
sys.path.insert(0,ROOT_VALUE)
from czy_workbench.cp2k_backend import Potential
request=json.loads(Path('request.json').read_text())
potential=Potential(request['atoms'],request['settings'])
path=Path('input.inp');text=path.read_text().replace('MAX_SCF 100','MAX_SCF 1').replace('EPS_SCF 1.0E-6','EPS_SCF 1.0E-30');path.write_text(text)
Path('forced-failure-only.json').write_text(json.dumps(dict(scope='Deliberately impossible SCF for failure validation only; not a normal product request',max_scf=1,eps_scf=1e-30)))
try:
    potential.CalcEnergy([atom[key] for atom in request['atoms'] for key in ('x','y','z')])
    Path('UNEXPECTED_SUCCESS').write_text('SCF failure was incorrectly admitted')
finally:potential.close()
'''.replace('ROOT_VALUE',repr(str(ROOT)))
    (directory/'failure.py').write_text(source)
    process=run_capture(ExecutionSpec(sys.executable,['-B','failure.py'],cwd=str(directory),environment=core.environment(sys.executable,threads=2),timeout_seconds=120))
    (directory/'execution.log').write_text(process.stdout+process.stderr)
    text=(directory/'cp2k.out').read_text()
    check('actual impossible SCF terminates the isolated adapter without a usable evaluation',
          process.returncode!=0 and 'SCF run NOT converged' in text
          and not (directory/'UNEXPECTED_SUCCESS').exists() and not (directory/'evaluations.jsonl').exists(),returncode=process.returncode)


def cp2k_state_reuse_probe():
    """Two fresh serial workers; controlled inputs, no production guess change."""
    import hashlib, textwrap, time
    from czy_workbench import core
    from czy_workbench.execution import ExecutionSpec, run_capture
    limits = dict(energy_hartree=1e-8, gradient_hartree_per_bohr=5e-5,
                  finite_difference_step_angstrom=2e-4, maximum_wall_time_ratio=.8,
                  worker_timeout_seconds=600, threads=2)
    (out/'predeclared_limits.json').write_text(json.dumps(limits,indent=2)+'\n')
    source_files = ['cp2k_backend.py','molecular_constraints.py','electronic_paths.py',
                    'electronic_worker.py','electronic_results.py','molecular_quantum.py']
    before = {name:core.sha256(ROOT/'czy_workbench'/name) for name in source_files}
    (out/'source_start.json').write_text(json.dumps(before,indent=2)+'\n')
    angle = math.radians(110.)
    atoms = [dict(element='O',atom_id='O',x=0.,y=0.,z=0.),
             dict(element='H',atom_id='H1',x=.98,y=0.,z=0.),
             dict(element='H',atom_id='H2',x=1.1*math.cos(angle),y=1.1*math.sin(angle),z=0.)]
    request = dict(atoms=atoms,settings=dict(engine='cp2k',task='sp',method='PBE',
                   basis='DZVP-MOLOPT-SR-GTH',charge=0,multiplicity=1,threads=2,max_steps=100))
    source = textwrap.dedent('''
        import hashlib,json,re,resource,sys,time
        from pathlib import Path
        sys.path.insert(0,ROOT_VALUE)
        import numpy as np
        from czy_workbench.cp2k_backend import Potential,BOHR_ANGSTROM,finalize_runtime
        from czy_workbench.molecular_quantum import build_input
        request=json.loads(Path('request.json').read_text());mode=sys.argv[1]
        potential=Potential(request['atoms'],request['settings'])
        with Path('adapter-original.inp').open('x') as stream:stream.write(Path('input.inp').read_text())
        original=build_input(request['atoms'],request['settings'])['text']
        with Path('builder-original.inp').open('x') as stream:stream.write(original)
        override='    &QS\\n      EXTRAPOLATION USE_PREV_P\\n    &END QS\\n'
        derived=original
        if mode=='use_prev_p':
            assert original.count('    &MGRID\\n')==1 and '&QS' not in original
            derived=original.replace('    &MGRID\\n',override+'    &MGRID\\n')
        potential.bundle['text']=derived
        Path('input.inp').write_text(derived)
        xyz=np.array([[atom[key] for key in ('x','y','z')] for atom in request['atoms']])
        direction=xyz[2]-xyz[0];direction/=np.linalg.norm(direction);step=2e-4
        plus=xyz.copy();plus[2]+=step*direction
        minus=xyz.copy();minus[2]-=step*direction
        records=[];started=time.monotonic();usage=resource.getrusage(resource.RUSAGE_SELF)
        cpu_start=usage.ru_utime+usage.ru_stime
        try:
            for label,positions in [('source',xyz),('plus',plus),('minus',minus),('source-again',xyz)]:
                energy=potential.CalcEnergy(positions.ravel())
                gradient=np.asarray(potential.CalcGrad(positions.ravel())).reshape((-1,3))*BOHR_ANGSTROM
                evaluation=potential.evaluations[-1];begin,end=evaluation['log_byte_range']
                with Path('cp2k.out').open('rb') as stream:
                    stream.seek(begin);observation=stream.read(end-begin).decode(errors='replace')
                iterations=re.findall(r'SCF run converged in\\s+(\\d+)\\s+steps',observation)
                assert len(iterations)==1
                records.append(dict(label=label,energy_hartree=energy,
                    coordinates_angstrom=positions.tolist(),gradient_hartree_per_bohr=gradient.tolist(),
                    scf_iterations=int(iterations[0]),scf_converged=True))
            identity=potential.runtime.identity;projection=potential.bundle['metadata']
            references=potential.references;evaluations=len(potential.evaluations)
        finally:
            potential.close();finalize_runtime()
        usage=resource.getrusage(resource.RUSAGE_SELF)
        result=dict(kind='molcpmpass_cp2k_state_reuse_probe',mode=mode,records=records,
            evaluations=evaluations,projection=projection,validated_references=references,
            engine_identity=identity,direction=direction.tolist(),step_angstrom=step,
            input_sha256=hashlib.sha256(Path('input.inp').read_bytes()).hexdigest(),
            builder_original_sha256=hashlib.sha256(Path('builder-original.inp').read_bytes()).hexdigest(),
            adapter_original_sha256=hashlib.sha256(Path('adapter-original.inp').read_bytes()).hexdigest(),
            physical_wall_seconds=time.monotonic()-started,
            physical_cpu_seconds=usage.ru_utime+usage.ru_stime-cpu_start,
            process_peak_rss_bytes=usage.ru_maxrss*1024)
        with Path('probe.json').open('x') as stream:json.dump(result,stream,allow_nan=False,indent=2)
        ''').replace('ROOT_VALUE',repr(str(ROOT)))
    compile(source,'state-reuse-probe.py','exec')
    results = []
    for mode in ['default','use_prev_p']:
        directory=out/mode;directory.mkdir()
        (directory/'request.json').write_text(json.dumps(request,indent=2)+'\n')
        (directory/'probe.py').write_text(source)
        started=time.monotonic()
        process=run_capture(ExecutionSpec(sys.executable,['-B','probe.py',mode],cwd=str(directory),
            environment=core.environment(sys.executable,threads=2),timeout_seconds=600))
        elapsed=time.monotonic()-started
        (directory/'execution.log').write_text(process.stdout+process.stderr)
        cases.append(dict(name=mode,returncode=process.returncode,result_path=str(directory/'probe.json')))
        check(mode+' actual isolated force sequence completes',process.returncode==0)
        result=json.loads((directory/'probe.json').read_text());result['process_wall_seconds']=elapsed
        check(mode+' retains four actual SCF evaluations and a reversible source pose',
              result['evaluations']==4 and len(result['records'])==4
              and result['records'][0]['coordinates_angstrom']==result['records'][-1]['coordinates_angstrom'])
        values=result['records'];numerical=(values[1]['energy_hartree']-values[2]['energy_hartree'])/(4e-4)*.52917720859
        analytic=float(np.dot(values[0]['gradient_hartree_per_bohr'][2],result['direction']))
        check(mode+' actual radial force agrees with central differences under the original gradient gate',
              abs(numerical-analytic)<=limits['gradient_hartree_per_bohr'],difference_hartree_per_bohr=numerical-analytic)
        check(mode+' returning to the source keeps energy and forces within original numerical limits',
              abs(values[0]['energy_hartree']-values[3]['energy_hartree'])<=limits['energy_hartree']
              and np.max(abs(np.asarray(values[0]['gradient_hartree_per_bohr'])-values[3]['gradient_hartree_per_bohr']))<=limits['gradient_hartree_per_bohr'])
        results.append(result)
    baseline,candidate=results
    comparison=dict(baseline=baseline,candidate=candidate,
        energy_differences_hartree=[b['energy_hartree']-a['energy_hartree'] for a,b in zip(baseline['records'],candidate['records'])],
        maximum_gradient_difference_hartree_per_bohr=float(np.max(abs(
            np.asarray([r['gradient_hartree_per_bohr'] for r in baseline['records']])
            -np.asarray([r['gradient_hartree_per_bohr'] for r in candidate['records']])))),
        wall_time_ratio=candidate['process_wall_seconds']/baseline['process_wall_seconds'],
        scope='Controlled input-only previous-density experiment on one water sequence. No production default change, model or whole-domain acceptance.',
        documentation='https://manual.cp2k.org/cp2k-2026_2-branch/CP2K_INPUT/FORCE_EVAL/DFT/QS.html')
    (out/'comparison.json').write_text(json.dumps(comparison,indent=2)+'\n')
    override='    &QS\n      EXTRAPOLATION USE_PREV_P\n    &END QS\n'
    check('the candidate changes only the explicit previous-density input control',
          (out/'default/input.inp').read_text()==(out/'use_prev_p/input.inp').read_text().replace(override,'')
          and baseline['projection']==candidate['projection']
          and baseline['validated_references']==candidate['validated_references']
          and baseline['engine_identity']==candidate['engine_identity'])
    check('same-pose energy and all atomic forces agree across the two real sequences',
          max(abs(x) for x in comparison['energy_differences_hartree'])<=limits['energy_hartree']
          and comparison['maximum_gradient_difference_hartree_per_bohr']<=limits['gradient_hartree_per_bohr'])
    after={name:core.sha256(ROOT/'czy_workbench'/name) for name in source_files}
    (out/'source_end.json').write_text(json.dumps(after,indent=2)+'\n')
    check('the controlled probe leaves all scientific sources fixed',before==after)
    check('previous-density candidate improves actual wall and CPU time before adoption',
          comparison['wall_time_ratio']<=limits['maximum_wall_time_ratio']
          and candidate['physical_cpu_seconds']<baseline['physical_cpu_seconds'],
          actual_wall_time_ratio=comparison['wall_time_ratio'])


def cp2k_scan_checks():
    import copy,hashlib
    from constraint_reference import water_bond_angle_tangent_gradient
    from czy_workbench import core
    from czy_workbench.execution import ExecutionSpec,run_capture
    from czy_workbench.molecular_quantum import read_quantum_output
    limits=dict(energy_hartree=1e-7,free_bond_angstrom=1e-4,
                B_angstrom=1e-5,A_D_degree=1e-3,gradient_hartree_per_bohr=4.5e-4,
                frozen_error_angstrom=0,scalar_interval_angstrom=[.8,1.2],scalar_x_tolerance_angstrom=1e-8)
    limits.update(case_group=args.scan_case,scan_worker_wall_time_limit_seconds=args.scan_wall_seconds,independent_scalar_wall_time_limit_seconds=1800)
    (out/'predeclared_limits.json').write_text(json.dumps(limits,indent=2)+'\n')
    source_files=['cp2k_backend.py','molecular_constraints.py','electronic_paths.py','electronic_worker.py','electronic_results.py','molecular_quantum.py']
    source_hashes={name:hashlib.sha256((ROOT/'czy_workbench'/name).read_bytes()).hexdigest() for name in source_files}
    (out/'source_start.json').write_text(json.dumps(source_hashes,indent=2)+'\n')
    h2=[dict(element='H',atom_id='hA',x=0.,y=0.,z=0.),dict(element='H',atom_id='hB',x=.8,y=0.,z=0.)]
    if args.scan_case in {'all','h2'}:
        scan,code=run('h2-scan',h2,task='scan',frozen=[0],scan=dict(kind='B',atom_indices=[0,1],start=.8,stop=.85,points=2))
        check('actual CP2K one-axis grid completes in one worker with exact source freeze',
              code==0 and scan['scan']['complete'] and all(point['atoms'][0]==h2[0] for point in scan['scan']['points']))
        references=[]
        for point in scan['scan']['points']:
            geometry=copy.deepcopy(h2);geometry[1]['x']=point['target']
            energy=cp2k_cli_energy('h2-independent-'+str(point['point']),geometry,out/'h2-scan/input.inp',scan['projection'])
            references.append(dict(point=point['point'],energy_hartree=energy,error_hartree=point['energy_hartree']-energy))
        check('every H2 scan point agrees with independent same-frame executable energy',
              max(abs(point['error_hartree']) for point in references)<=limits['energy_hartree'],references=references)
    theta=math.radians(110.)
    water=[dict(element='O',atom_id='O',x=0.,y=0.,z=0.),dict(element='H',atom_id='H1',x=.98,y=0.,z=0.),
           dict(element='H',atom_id='H2',x=1.1*math.cos(theta),y=1.1*math.sin(theta),z=0.)]
    bond=dict(kind='B',atom_indices=[0,1],start=.96,stop=1.,points=2)
    angle=dict(kind='A',atom_indices=[1,0,2],start=105.,stop=110.,points=2)
    if args.scan_case in {'all','free-grid'}:
        oracle_source=Path(__file__).with_name('constraint_reference.py')
        (out/'independent-force-reference.json').write_text(json.dumps(dict(
            source=str(oracle_source.resolve()),source_sha256=core.sha256(oracle_source),
            gradient_gate_hartree_per_bohr=limits['gradient_hartree_per_bohr'],
            scope='Analytic B/A tangent gradient for O,H1,H2 with only O frozen. First-order same-model stationarity; no Hessian, global-minimum or experimental certification.'),indent=2)+'\n')
        if args.reference_grid:
            source=Path(args.reference_grid).resolve()
            grid=read_quantum_output(source)
            parent=source.parent.parent
            previous=json.loads((parent/'result.json').read_text())
            previous_case=next(row for row in previous['cases'] if Path(row['result_path']).resolve()==source and row['returncode']==0)
            before=json.loads((parent/'source_start.json').read_text())
            assert before==source_hashes and grid['source_atoms']==water and grid['calculation']['scan']==dict(axes=[bond,angle])
            code=previous_case['returncode']
            receipt=dict(name='verified_existing_free_grid',observed_prior_returncode=code,
                         result_path=str(source),source_sha256=core.sha256(source),source_parent_record=str(parent/'result.json'),
                         source_parent_sha256=core.sha256(parent/'result.json'),kernel_source_hashes=before,
                         scope='Reuse the actually completed shared-worker grid after a test-only reference-script error; original failed parent unchanged. No reconstructed points or new grid process claimed.')
            cases.append(receipt);(out/'verified-grid-source.json').write_text(json.dumps(receipt,indent=2)+'\n')
        else:
            grid,code=run('water-two-axis-free-bond',water,task='scan',frozen=[0],scan=dict(axes=[bond,angle]))
        check('actual two-axis CP2K grid leaves the second OH free and retains one source frame',
              code==0 and grid['scan']['complete'] and len(grid['scan']['points'])==4
              and all(point['projection']==grid['projection'] and point['atoms'][0]==water[0]
                      and len(point['constraint_observations'])==2 for point in grid['scan']['points']))
        preparation_records=[]
        grid_directory=Path(args.reference_grid).resolve().parent if args.reference_grid else out/'water-two-axis-free-bond'
        for point in grid['scan']['points']:
            point_directory=grid_directory/point['directory']
            request=json.loads((point_directory/'request.json').read_text())
            result=json.loads((point_directory/'electronic_result.json').read_text())
            preparation=result['optimization'].get('initial_geometry_preparation')
            evaluations=[json.loads(line) for line in (point_directory/'evaluations.jsonl').read_text().splitlines()]
            source_xyz=[[atom[key] for key in ('x','y','z')] for atom in request['atoms']]
            check('point '+str(point['point'])+' keeps the actual source energy before physical optimization',
                  evaluations[0]['coordinates_angstrom']==source_xyz
                  and result['optimization']['energy_before']==evaluations[0]['energy_hartree'])
            check('point '+str(point['point'])+' has the canonical fixed-oxygen water force-reference layout',
                  [atom['element'] for atom in result['atoms']]==['O','H','H']
                  and request['frozen_indices']==[0])
            tangent_gradient=water_bond_angle_tangent_gradient(
                [[atom[key] for key in ('x','y','z')] for atom in result['atoms']],
                result['gradient_hartree_per_bohr'])
            analytic_gradient=float(np.max(np.abs(tangent_gradient)))
            check('point '+str(point['point'])+' meets the original raw-force gate using an independent analytic Jacobian',
                  analytic_gradient<=limits['gradient_hartree_per_bohr'],
                  independent_projected_gradient_hartree_per_bohr=analytic_gradient)
            if preparation is not None:
                check('point '+str(point['point'])+' separates archived geometry preparation from physical energy',
                      preparation['physical_energy_included'] is False
                      and preparation['optimization']['converged'] is True
                      and preparation['source_coordinates_angstrom']==source_xyz
                      and all(preparation['prepared_coordinates_angstrom'][i]==source_xyz[i]
                              for i in request['frozen_indices']))
            preparation_records.append(dict(point=point['point'],evaluations=len(evaluations),
                                            geometry_prepared=preparation is not None,
                                            geometry_iterations=preparation['optimization']['iterations'] if preparation else None,
                                            independent_projected_gradient_hartree_per_bohr=analytic_gradient))
        (out/'initial-geometry-preparation-observations.json').write_text(json.dumps(preparation_records,indent=2)+'\n')
        directory=out/'water-independent-free-bonds';directory.mkdir()
        (directory/'grid.json').write_text(json.dumps(grid,indent=2)+'\n')
        source='''import json,math,os,sys
    from pathlib import Path
    sys.path.insert(0,ROOT_VALUE)
    import numpy as np
    from scipy.optimize import minimize_scalar
    from czy_workbench.cp2k_backend import Potential,finalize_runtime
    grid=json.loads(Path('grid.json').read_text());root=Path.cwd();records=[]
    try:
        for point in grid['scan']['points']:
            directory=root/('point_'+str(point['point']).zfill(3));directory.mkdir();os.chdir(directory)
            xyz=np.array([[atom[key] for key in ('x','y','z')] for atom in point['atoms']]);origin=xyz[0]
            u=xyz[1]-origin;u/=np.linalg.norm(u)
            v=xyz[2]-origin;v-=np.dot(v,u)*u;v/=np.linalg.norm(v)
            first,theta=point['axis_values'];theta=math.radians(theta)
            direction=math.cos(theta)*u+math.sin(theta)*v
            potential=Potential(grid['source_atoms'],grid['calculation'],frame_atoms=grid['frame_atoms'],expected_references=grid['validated_references'])
            def energy(distance):
                xyz=np.array([origin,origin+first*u,origin+distance*direction])
                return potential.CalcEnergy(xyz.ravel())
            try:
                minimum=minimize_scalar(energy,bounds=(.8,1.2),method='bounded',options=dict(xatol=1e-8))
                assert minimum.success
                actual=float(np.linalg.norm(xyz[2]-origin))
                record=dict(point=point['point'],reference_bond_angstrom=float(minimum.x),actual_bond_angstrom=actual,
                            reference_energy_hartree=float(minimum.fun),actual_energy_hartree=point['energy_hartree'],
                            bond_error_angstrom=actual-float(minimum.x),energy_error_hartree=point['energy_hartree']-float(minimum.fun),
                            declared_B_A=point['axis_values'],origin=origin.tolist(),first_direction=u.tolist(),second_direction=direction.tolist(),
                            projection=potential.bundle['metadata'],evaluations=len(potential.evaluations),
                            scope='Independent bounded scalar optimization of genuinely free OH; exact B/A targets in the measured Cartesian orientation and identical fixed CP2K cell/potential. No experimental model or minimum-Hessian certification.')
                Path('reference.json').write_text(json.dumps(record,indent=2)+'\\n');records.append(record)
                (root/'reference.json').write_text(json.dumps(records,indent=2)+'\\n')
            finally:potential.close();os.chdir(root)
    finally:finalize_runtime()
    '''.replace('ROOT_VALUE',repr(str(ROOT)))
        import textwrap
        first,remaining=source.split('\n',1)
        source=first+'\n'+textwrap.dedent(remaining)
        compile(source,str(directory/'reference.py'),'exec')
        (directory/'reference.py').write_text(source)
        process=run_capture(ExecutionSpec(sys.executable,['-B','reference.py'],cwd=str(directory),
                                         environment=core.environment(sys.executable,threads=2),timeout_seconds=1800))
        (directory/'execution.log').write_text(process.stdout+process.stderr)
        check('independent scalar free-bond references finish for the actual two-axis grid',process.returncode==0)
        references=json.loads((directory/'reference.json').read_text())
        check('genuine CP2K free-bond grid matches independent scalar minima under original gates',
              len(references)==4 and max(abs(point['energy_error_hartree']) for point in references)<=limits['energy_hartree']
              and max(abs(point['bond_error_angstrom']) for point in references)<=limits['free_bond_angstrom'],references=references)
        check('unselected OH really relaxes across the declared grid',
              all(abs(point['actual_bond_angstrom']-1.1)>1e-4 for point in references))
    if args.scan_case in {'all','cube'}:
        cube,code=run('water-three-axis',water,task='scan',frozen=[0],
                      scan=dict(axes=[bond,dict(bond,atom_indices=[0,2]),angle]))
        check('real CP2K three-axis cube converges eight nodes with one frame and original physical gates',
              code==0 and cube['scan']['complete'] and len(cube['scan']['points'])==8
              and all(point['projection']==cube['projection'] and point['atoms'][0]==water[0]
                      and all(row['satisfied'] for row in point['constraint_observations']) for point in cube['scan']['points']))
        for target in cube['scan']['points']:
            energy=cp2k_cli_energy('water-cube-independent-'+str(target['point']),target['atoms'],
                                  out/'water-three-axis/input.inp',cube['projection'])
            check('actual cube-node '+str(target['point'])+' energy agrees with independent executable at its full Cartesian pose',
                  abs(energy-target['energy_hartree'])<=limits['energy_hartree'],
                  error_hartree=energy-target['energy_hartree'])
        for name,change in [('frame',lambda data:data['scan']['points'][0]['projection']['cell_angstrom'].__setitem__(0,20.)),
                            ('reference',lambda data:data['scan']['points'][0]['validated_references'][0].update(sha256='0'*64)),
                            ('point-geometry',lambda data:data['scan']['points'][0]['atoms'][1].update(x=5.))]:
            data=copy.deepcopy(cube);change(data);path=out/(name+'-EXPECTED-REFUSAL.json');path.write_text(json.dumps(data,indent=2)+'\n')
            try:read_quantum_output(path)
            except ValueError as error:check('actual CP2K grid refuses changed '+name,True,refusal=str(error))
            else:raise AssertionError('Tampered CP2K grid accepted: '+name)
    if args.scan_case in {'all','torsion'}:
        theta=math.radians(101.);torsion=math.radians(170.);length=.96
        peroxide=[dict(element='H',x=length*math.cos(theta),y=length*math.sin(theta),z=0.,atom_id='H1'),dict(element='O',x=0.,y=0.,z=0.,atom_id='O1'),dict(element='O',x=1.45,y=0.,z=0.,atom_id='O2'),dict(element='H',x=1.45-length*math.cos(theta),y=length*math.sin(theta)*math.cos(torsion),z=length*math.sin(theta)*math.sin(torsion),atom_id='H2')]
        fixed=[dict(kind='B',atom_indices=indices,target=value) for indices,value in [([0,1],.96),([1,2],1.45),([2,3],.96)]]+[dict(kind='A',atom_indices=indices,target=101.) for indices in ([0,1,2],[1,2,3])]
        torsion,code=run('peroxide-torsion-crossing',peroxide,task='scan',frozen=[1,2],internal_constraints=fixed,
                         scan=dict(kind='D',atom_indices=[0,1,2,3],start=170.,stop=-170.,points=3,path='shortest'))
        check('actual CP2K dihedral grid retains continuous axes wrapped targets fixed centers and one cell',
              code==0 and torsion['scan']['complete'] and [p['axis_values'][0] for p in torsion['scan']['points']]==[170.,180.,190.]
              and [p['targets'][0] for p in torsion['scan']['points']]==[170.,-180.,-170.]
              and all(point['atoms'][1:3]==peroxide[1:3] and point['projection']==torsion['projection'] for point in torsion['scan']['points']))
        for target in torsion['scan']['points']:
            energy=cp2k_cli_energy('peroxide-torsion-independent-'+str(target['point']),target['atoms'],
                                  out/'peroxide-torsion-crossing/input.inp',torsion['projection'])
            check('actual dihedral-node '+str(target['point'])+' energy agrees with independent executable at its full Cartesian pose',
                  abs(energy-target['energy_hartree'])<=limits['energy_hartree'],
                  error_hartree=energy-target['energy_hartree'])
    if args.scan_case in {'all','failures'}:
        for name,stop,maximum in [('later-nonconvergence',.85,1),
                                  ('later-physical-iteration-limit',.800005,1),
                                  ('later-fixed-cell-bound',20.,30)]:
            failed,code=run(name,h2,task='scan',frozen=[0],max_steps=maximum,
                           scan=dict(kind='B',atom_indices=[0,1],start=.8,stop=stop,points=2))
            kept=json.loads((out/name/'scan.json').read_text())
            check(name+' retains real converged prefix and attempted point without false success',
                  code!=0 and not failed['normal'] and not kept['complete'] and len(kept['points'])==2
                  and kept['points'][0]['converged'] and not kept['points'][1]['converged']
                  and (out/name/'point_002/request.json').exists(),failed_point=kept['points'][1])
            if name=='later-physical-iteration-limit':
                physical_path=out/name/'point_002/electronic_result.json'
                physical=json.loads(physical_path.read_text())
                check('the later native limit is a real physical optimization, separate from geometry preparation',
                      physical['optimized'] is False and physical['optimization']['solver_success'] is False
                      and physical['optimization']['iterations']==1 and physical['evaluations']>0
                      and 'initial_geometry_preparation' not in physical['optimization']
                      and not read_quantum_output(physical_path)['adoption_eligible'])
    after={name:hashlib.sha256((ROOT/'czy_workbench'/name).read_bytes()).hexdigest() for name in source_files}
    (out/'source_end.json').write_text(json.dumps(after,indent=2)+'\n')
    check('all scientific kernel sources stay fixed for this serial benchmark',after==source_hashes)


if args.cp2k:
    try:
        (cp2k_state_reuse_probe if args.state_reuse_probe else cp2k_scan_checks if args.scan_only else cp2k_checks)();passed=True
    except Exception as error:
        import traceback
        passed=False;checks.append(dict(name='cp2k_benchmark_exception',passed=False,error=repr(error),traceback=traceback.format_exc()))
    (out/'result.json').write_text(json.dumps(dict(passed=passed,checks=checks,cases=cases,
        scope='Installed CP2K 2026.2 API/CLI numerical and failure evidence only; no whole-domain, model-accuracy, platform or independent human acceptance'),ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(dict(passed=passed,checks=len(checks))))
    raise SystemExit(not passed)
h2=[dict(element='H',x=0.,y=0.,z=0.),dict(element='H',x=0.,y=0.,z=.74)]
try:
    point,code=run('h2-hf-sp',h2)
    check('HF/STO-3G H2 energy agrees with fixed numerical reference',code==0 and abs(point['energy_hartree']+1.1167593073964255)<1e-8,energy_hartree=point.get('energy_hartree'),tolerance_hartree=1e-8)
    def independent_energy(distance):
        mol=gto.M(atom=f'H 0 0 0;H 0 0 {distance:.12f}',basis='sto-3g',verbose=0)
        mf=scf.RHF(mol);mf.conv_tol=1e-12;energy=mf.kernel()
        if not mf.converged:raise AssertionError('Independent SCF did not converge')
        return energy,mol
    delta=1e-4
    numerical=(independent_energy(.74+delta)[0]-independent_energy(.74-delta)[0])/(2*delta)*nist.BOHR
    analytic=point['gradient_hartree_per_bohr'][1][2]
    check('analytic nuclear gradient agrees with independent energy finite differences',abs(analytic-numerical)<1e-5,analytic_hartree_per_bohr=analytic,finite_difference_hartree_per_bohr=numerical,tolerance=1e-5)
    optimized,code=run('h2-hf-optfreq',h2,task='optfreq')
    check('optimization and analytic Hessian produce one real H2 stretch',code==0 and optimized['optimized'] and optimized['stationary_geometry'] and len(optimized['normal_modes'])==1 and optimized['frequencies'][0]>0)
    positions=np.asarray([[a[k] for k in ('x','y','z')] for a in optimized['atoms']]);distance=float(np.linalg.norm(positions[1]-positions[0]));h=1e-3
    em,mol=independent_energy(distance-h);e0,_=independent_energy(distance);ep,_=independent_energy(distance+h)
    curvature=(ep+em-2*e0)/(h*h);mass=float(mol.atom_mass_list(isotope_avg=True)[0])*nist.ATOMIC_MASS/2
    freq=math.sqrt(curvature*nist.HARTREE2J/1e-20/mass)/(2*math.pi*nist.LIGHT_SPEED_SI*100)
    actual=optimized['frequencies'][0]
    check('Hessian frequency agrees with independent energy-curvature and SI-unit reference',abs(actual-freq)<.5,analytic_cm1=actual,finite_difference_cm1=freq,tolerance_cm1=.5)
    constrained,code=run('h2-hf-constrained',h2,task='opt',frozen=[0],internal_constraints=[dict(kind='B',atom_indices=[0,1],target=.9)])
    frozen_atom=constrained['atoms'][0]
    frozen_exact=(all(frozen_atom[key]==h2[0][key] for key in ('x','y','z'))
                  and frozen_atom['element']==h2[0]['element']
                  and frozen_atom.get('isotope',0)==h2[0].get('isotope',0))
    check('quantum optimization respects exact freeze and distance without claiming a full stationary point',code==0 and constrained['optimized'] and frozen_exact and abs(constrained['atoms'][1]['z']-.9)<1e-5 and not constrained['stationary_geometry'])
    atom,code=run('hydrogen-uhf',h2[:1],multiplicity=2)
    check('open-shell atom retains explicit multiplicity and alpha/beta channels',code==0 and atom['multiplicity']==2 and len(atom['orbitals'])==2 and abs(sum(atom['mulliken_charges_e']))<1e-6)
    water=[dict(element='O',x=0.,y=0.,z=0.),dict(element='H',x=0.,y=0.,z=.97),dict(element='H',x=.94,y=0.,z=-.25)]
    pbe,code=run('water-pbe-def2svp',water,method='PBE',basis='def2-svp')
    check('PBE/def2-SVP water runs with converged SCF and charge closure',code==0 and pbe['scf_converged'] and abs(sum(pbe['mulliken_charges_e']))<1e-6 and math.isfinite(pbe['energy_hartree']))
    hybrid,code=run('h2-b3lyp',h2,method='B3LYP')
    check('B3LYP uses the declared open backend and produces actual wavefunction artifacts',code==0 and hybrid['xc']=='b3lyp' and all((out/'h2-b3lyp'/name).stat().st_size>0 for name in ['wavefunction.molden','wavefunction.chk','pyscf.log']))
    invalid,code=run('invalid-electronic-state',h2,multiplicity=2)
    check('inconsistent electron count and multiplicity fail with retained failure output',code!=0 and invalid['normal'] is False)
    invalid,code=run('unsupported-heavy-ecp', [dict(element='Br',x=0,y=0,z=0)],multiplicity=2)
    check('unverified heavy-element ECP route is rejected rather than guessed',code!=0 and invalid['normal'] is False)
    passed=True
except Exception as exc:
    passed=False;checks.append(dict(name='benchmark_exception',passed=False,error=repr(exc)))
finally:
    (out/'result.json').write_text(json.dumps(dict(passed=passed,checks=checks,cases=cases,scope='Ordinary H2/H2O/H numerical and engine checks, no Gaussian invocation, no general method/basis/research applicability acceptance'),ensure_ascii=False,indent=2))
print(json.dumps(dict(passed=passed,checks=len(checks))))
if not passed:raise SystemExit(1)
