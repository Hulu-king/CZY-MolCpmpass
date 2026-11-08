"""Real continuum, response, fields and scan checks against independent references."""
import argparse,copy,json,math,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
import numpy as np
from pyscf import gto,scf,solvent,lib
from pyscf.data import nist
lib.num_threads(2)
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);parser.add_argument('--scan-only',action='store_true');args=parser.parse_args()
out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False);result=dict(checks=[],cases=[],errors=[])
water=[dict(element='O',x=0.,y=0.,z=0.),dict(element='H',x=0.,y=0.,z=.97),dict(element='H',x=.94,y=0.,z=-.25)]
h2=[dict(element='H',x=0.,y=0.,z=0.),dict(element='H',x=0.,y=0.,z=.74)]
def check(name,value,**evidence):
    result['checks'].append(dict(name=name,passed=bool(value),**evidence));(out/'progress.json').write_text(json.dumps(result,indent=2))
    if not value:raise AssertionError(name)
def run(name,atoms=h2,frozen_indices=(),**extras):
    p=out/name;p.mkdir();settings=dict(task='sp',method='HF',basis='sto-3g',charge=0,multiplicity=1,threads=2,max_steps=100);settings.update(extras)
    request=dict(atoms=atoms,settings=settings,frozen_indices=list(frozen_indices));(p/'request.json').write_text(json.dumps(request,indent=2))
    with (p/'worker.log').open('x') as stream:r=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=p,stdout=stream,stderr=subprocess.STDOUT,timeout=300)
    data=json.loads((p/'result.json').read_text());result['cases'].append(dict(name=name,returncode=r.returncode));return data,r.returncode
def independent_pcm(atoms,model='IEF-PCM',eps=78.3553):
    mol=gto.M(atom=[(a['element'],[a[k] for k in ('x','y','z')]) for a in atoms],basis='sto-3g',verbose=0)
    mf=solvent.PCM(scf.RHF(mol));mf.with_solvent.method=model;mf.with_solvent.eps=eps;mf.conv_tol=1e-12;mf.kernel();assert mf.converged;return mf
try:
    if not args.scan_only:
        pcm,code=run('water-ief-pcm',water,solvent=dict(model='IEF-PCM'))
        independent=independent_pcm(water)
        check('PCM energy agrees with an independent direct API calculation',code==0 and abs(pcm['energy_hartree']-independent.e_tot)<1e-8,difference_hartree=pcm['energy_hartree']-independent.e_tot)
        h=1e-4;plus=copy.deepcopy(water);minus=copy.deepcopy(water);plus[1]['z']+=h;minus[1]['z']-=h
        numeric=(independent_pcm(plus).e_tot-independent_pcm(minus).e_tot)/(2*h)*nist.BOHR;actual=pcm['gradient_hartree_per_bohr'][1][2]
        check('PCM analytic gradient includes solvent derivative in finite differences',abs(actual-numeric)<2e-5,analytic=actual,finite_difference=numeric,tolerance_hartree_per_bohr=2e-5)
        cpcm,code=run('water-c-pcm',water,solvent=dict(model='C-PCM',epsilon=10.))
        check('C-PCM uses the explicitly different dielectric and method',code==0 and abs(cpcm['energy_hartree']-independent_pcm(water,'C-PCM',10.).e_tot)<1e-8)
        freq,code=run('h2-pcm-frequency',task='freq',solvent=dict(model='IEF-PCM'))
        check('PCM analytic Hessian produces finite normal modes',code==0 and len(freq['normal_modes'])==1 and math.isfinite(freq['frequencies'][0]))
        mol=gto.M(atom='H 0 0 0; H 0 0 .74',basis='sto-3g',verbose=0);mf=scf.RHF(mol).run(conv_tol=1e-12);a,b=mf.TDHF().get_ab();a=a.reshape((1,1));b=b.reshape((1,1))
        tda,code=run('h2-tda-fields',task='excited',excited=dict(method='TDA',states=1),fields=dict(kinds=['density','homo','lumo','esp','orbital'],orbital_indices=[1,2],grid=48,margin_bohr=5.))
        target=float(np.linalg.eigvalsh(a)[0]);actual=tda['excited_states']['states'][0]['excitation_hartree']
        check('TDA excitation agrees with direct response-matrix diagonalization',code==0 and abs(actual-target)<1e-8,excitation_hartree=actual,matrix_reference_hartree=target)
        td,code=run('h2-tdhf',task='excited',excited=dict(method='TD',states=1))
        eigenvalues=np.linalg.eigvals(np.block([[a,b],[-b,-a]]));target=float(min(x.real for x in eigenvalues if x.real>0));actual=td['excited_states']['states'][0]['excitation_hartree']
        check('TDHF excitation agrees with full non-Hermitian response matrix',code==0 and abs(actual-target)<1e-8)
        state=tda['excited_states']['states'][0]
        check('eV to wavelength uses independent SI conversion',abs(state['wavelength_nm']-nist.PLANCK*nist.LIGHT_SPEED_SI/(state['energy_ev']*nist.E_CHARGE)*1e9)<1e-8)
        fieldmap={r['kind']+str(r['orbital_index_one_based']):r for r in tda['fields']}
        density=next(r for r in tda['fields'] if r['kind']=='density');orbitals=[r for r in tda['fields'] if r['kind']=='orbital']
        check('finite density grid integrates close to the electron count',abs(density['integral_grid_rectangle']-2)<.01,integral=density['integral_grid_rectangle'],expected=2,tolerance=.01)
        check('squared orbital grids integrate close to unity',len(orbitals)==2 and all(abs(r['squared_integral_grid_rectangle']-1)<.01 for r in orbitals),integrals=[r['squared_integral_grid_rectangle'] for r in orbitals])
        dft,code=run('water-b3lyp-tddft',water,method='B3LYP',task='excited',excited=dict(method='TD',states=2))
        check('real TDDFT returns two converged states and transition properties',code==0 and len(dft['excited_states']['states'])==2 and all(s['converged'] for s in dft['excited_states']['states']))
        solvtd,code=run('water-pcm-tda',water,task='excited',excited=dict(method='TDA',states=2),solvent=dict(model='IEF-PCM',epsilon=20.,optical_epsilon=2.))
        check('solvated vertical excitation retains explicit non-equilibrium response',code==0 and '2.0' in solvtd['excited_states']['solvent_response'])
    scan,code=run('h2-relaxed-scan',task='scan',scan=dict(kind='B',atom_indices=[0,1],start=.65,stop=.85,points=3))
    points=scan['scan']['points'];differences=[]
    for point in points:
        reference=scf.RHF(gto.M(atom=f"H 0 0 0; H 0 0 {point['target']}",basis='sto-3g',verbose=0)).run(conv_tol=1e-12).e_tot;differences.append(abs(point['energy_hartree']-reference))
    check('every relaxed scan point agrees with independent fixed-distance H2 energy',code==0 and scan['scan']['complete'] and max(differences)<1e-7,energy_differences_hartree=differences)
    check('scan preserves point identities and does not imply automatic optimized adoption',not scan['optimized'] and all(p['converged'] and p['atom_ids']==scan['atom_ids'] for p in points))
    fixed_water=[dict(atom,atom_id='water-'+str(i)) for i,atom in enumerate(water)]
    def independent_water(first,second,angle):
        theta=math.radians(angle)
        atoms=[('O',(0.,0.,0.)),('H',(0.,0.,first)),('H',(second*math.sin(theta),0.,second*math.cos(theta)))]
        reference=scf.RHF(gto.M(atom=atoms,basis='sto-3g',verbose=0)).run(conv_tol=1e-12)
        assert reference.converged
        return atoms,float(reference.e_tot)
    bond=dict(kind='B',atom_indices=[0,1],start=.94,stop=1.,points=2)
    angle=dict(kind='A',atom_indices=[1,0,2],start=100.,stop=110.,points=2)
    other_bond=math.dist([water[0][k] for k in ('x','y','z')],[water[2][k] for k in ('x','y','z')])
    for name,axes,constraints in [('water-two-dimensional',[bond,angle],[dict(kind='B',atom_indices=[0,2],target=other_bond)]),('water-three-dimensional',[bond,dict(bond,atom_indices=[0,2]),angle],[])]:
        grid,code=run(name,fixed_water,frozen_indices=[0],task='scan',scan=dict(axes=axes),internal_constraints=constraints)
        references=[]
        for point in grid['scan']['points']:
            values=point['axis_values'];first=values[0];second=values[1] if len(axes)==3 else other_bond;theta=values[-1]
            geometry,energy=independent_water(first,second,theta)
            references.append(dict(point=point['point'],grid_indices=point['grid_indices'],geometry=geometry,reference_energy_hartree=energy,difference_hartree=point['energy_hartree']-energy))
        (out/name/'independent_reference_points.json').write_text(json.dumps(references,indent=2)+'\n')
        check(name+' actual grid matches independent fixed-internal-coordinate RHF energies',code==0 and grid['scan']['complete'] and max(abs(row['difference_hartree']) for row in references)<1e-7,reference_points=references)
        check(name+' retains every stable identity exact frozen oxygen and physical equality gate',all(point['atom_ids']==[a['atom_id'] for a in fixed_water] and [point['atoms'][0][k] for k in ('x','y','z')]==[0.,0.,0.] and point['optimization']['converged'] and all(row['satisfied'] and row['tolerance']==(1e-5 if row['kind']=='B' else 1e-3) for row in point['constraint_observations']) for point in grid['scan']['points']))
        if len(axes)==2:
            from czy_workbench.electronic_results import validate_result
            tampered=copy.deepcopy(grid);tampered['scan']['points'][0]['atoms'][1]['z']+=.05
            (out/name/'tampered-result-EXPECTED-REFUSAL.json').write_text(json.dumps(tampered,indent=2)+'\n')
            try:validate_result(tampered,10);raise AssertionError('Tampered scan accepted')
            except ValueError as error:
                check('actual multi-axis result refuses a tampered point before adoption',True,refusal=str(error),scope='Deliberate invalid fixture; never an accepted scientific result')
    # Unlike the fixed-geometry invariance checks above, leave the second O-H
    # bond genuinely free and compare against an independent scalar minimizer.
    from scipy.optimize import minimize_scalar
    result['predeclared_free_coordinate_limits']=dict(energy_hartree=1e-7,bond_angstrom=1e-4,reference_bond_interval_angstrom=[.75,1.2],reference_x_tolerance_angstrom=1e-8)
    relaxed,code=run('water-two-axis-free-bond',fixed_water,frozen_indices=[0],task='scan',scan=dict(axes=[bond,angle]))
    references=[]
    for point in relaxed['scan']['points']:
        first,theta=point['axis_values']
        minimum=minimize_scalar(lambda distance:independent_water(first,distance,theta)[1],bounds=(.75,1.2),method='bounded',options=dict(xatol=1e-8))
        assert minimum.success
        actual=math.dist([point['atoms'][0][k] for k in ('x','y','z')],[point['atoms'][2][k] for k in ('x','y','z')])
        references.append(dict(point=point['point'],axis_values=point['axis_values'],reference_bond_angstrom=float(minimum.x),actual_bond_angstrom=actual,bond_error_angstrom=actual-float(minimum.x),reference_energy_hartree=float(minimum.fun),energy_error_hartree=point['energy_hartree']-float(minimum.fun)))
    (out/'water-two-axis-free-bond/independent_relaxation_reference.json').write_text(json.dumps(references,indent=2)+'\n')
    check('genuinely relaxed two-axis grid matches independent free-bond energy minimization',code==0 and relaxed['scan']['complete'] and max(abs(row['energy_error_hartree']) for row in references)<1e-7 and max(abs(row['bond_error_angstrom']) for row in references)<1e-4,reference_points=references)
    check('the unconstrained internal bond actually relaxes while only the two chosen axes are fixed',max(abs(row['actual_bond_angstrom']-other_bond) for row in references)>1e-4 and all(len(point['constraint_observations'])==2 and point['optimization']['converged'] for point in relaxed['scan']['points']),original_free_bond_angstrom=other_bond)
    theta=math.radians(101.);torsion=math.radians(170.);length=.96
    peroxide=[dict(element='H',x=length*math.cos(theta),y=length*math.sin(theta),z=0.,atom_id='H1'),dict(element='O',x=0.,y=0.,z=0.,atom_id='O1'),dict(element='O',x=1.45,y=0.,z=0.,atom_id='O2'),dict(element='H',x=1.45-length*math.cos(theta),y=length*math.sin(theta)*math.cos(torsion),z=length*math.sin(theta)*math.sin(torsion),atom_id='H2')]
    constraints=[dict(kind='B',atom_indices=indices,target=value) for indices,value in [([0,1],.96),([1,2],1.45),([2,3],.96)]]+[dict(kind='A',atom_indices=indices,target=101.) for indices in ([0,1,2],[1,2,3])]
    crossed,code=run('peroxide-torsion-crossing',peroxide,frozen_indices=[1,2],task='scan',scan=dict(kind='D',atom_indices=[0,1,2,3],start=170.,stop=-170.,points=3,path='shortest'),internal_constraints=constraints)
    references=[]
    for point in crossed['scan']['points']:
        geometry=copy.deepcopy(peroxide);phi=math.radians(point['axis_values'][0]);geometry[3].update(y=length*math.sin(theta)*math.cos(phi),z=length*math.sin(theta)*math.sin(phi))
        reference=scf.RHF(gto.M(atom=[(a['element'],[a[k] for k in ('x','y','z')]) for a in geometry],basis='sto-3g',verbose=0)).run(conv_tol=1e-12);assert reference.converged
        references.append(dict(point=point['point'],geometry=geometry,reference_energy_hartree=float(reference.e_tot),difference_hartree=point['energy_hartree']-float(reference.e_tot)))
    (out/'peroxide-torsion-crossing/independent_reference_points.json').write_text(json.dumps(references,indent=2)+'\n')
    check('actual torsion crossing preserves continuous axis wrapped targets and independent energies',code==0 and [p['axis_values'][0] for p in crossed['scan']['points']]==[170.,180.,190.] and [p['targets'][0] for p in crossed['scan']['points']]==[170.,-180.,-170.] and max(abs(row['difference_hartree']) for row in references)<1e-7,reference_points=references)
    frozen,code=run('all-frozen-scan-rejected',frozen_indices=[0,1],task='scan',scan=dict(kind='B',atom_indices=[0,1],start=.7,stop=.8,points=2))
    check('fully frozen scan is refused before SCF or point creation',code!=0 and '全部原子均已冻结' in frozen['error'] and not (out/'all-frozen-scan-rejected/point_001').exists() and not (out/'all-frozen-scan-rejected/pyscf.log').exists())
    prefix=copy.deepcopy(h2);prefix[1]['z']=.7
    partial,code=run('later-point-nonconvergence',prefix,task='scan',max_steps=1,scan=dict(kind='B',atom_indices=[0,1],start=.7,stop=.8,points=2))
    kept=json.loads((out/'later-point-nonconvergence/scan.json').read_text())
    check('real later nonconvergence retains the successful prefix and failed input/result',code!=0 and not kept['complete'] and len(kept['points'])==2 and kept['points'][0]['converged'] and not kept['points'][1]['converged'] and (out/'later-point-nonconvergence/point_001/electronic_result.json').is_file() and (out/'later-point-nonconvergence/point_002/request.json').is_file() and (out/'later-point-nonconvergence/point_002/electronic_result.json').is_file())
    failed,code=run('scan-duplicate-rejected',task='scan',internal_constraints=[dict(kind='B',atom_indices=[0,1],target=.74)],scan=dict(kind='B',atom_indices=[0,1],start=.65,stop=.85,points=3))
    check('duplicate scan coordinate constraints fail explicitly',code!=0 and '重复约束' in failed['error'])
    result['passed']=True
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc())
(out/'result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n');print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors'])))
raise SystemExit(not result['passed'])
