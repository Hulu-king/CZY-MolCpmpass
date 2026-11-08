"""Independent EMT derivatives/minimum and periodic grid/translation/folding checks."""
import argparse,copy,json,math,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
import numpy as np
from ase.calculators.emt import EMT
from scipy.optimize import minimize_scalar
from czy_workbench.materials import execute,to_atoms,from_atoms
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False);result=dict(checks=[],cases=[],errors=[])
def check(name,value,**evidence):
 result['checks'].append(dict(name=name,passed=bool(value),**evidence));(out/'progress.json').write_text(json.dumps(result,indent=2))
def run(name,doc,**settings):
 directory=out/name;directory.mkdir();payload=dict(document=doc,settings=settings);(directory/'request.json').write_text(json.dumps(payload,indent=2))
 with (directory/'worker.log').open('x') as stream:process=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/periodic_worker.py'),'request.json','result.json'],cwd=directory,stdout=stream,stderr=subprocess.STDOUT,timeout=300)
 data=json.loads((directory/'result.json').read_text());result['cases'].append(dict(name=name,returncode=process.returncode))
 if process.returncode:raise RuntimeError(name+': '+str(data.get('error')))
 return data
def emt_energy(atoms):atoms=atoms.copy();atoms.calc=EMT();return atoms.get_potential_energy()
try:
 copper=execute(dict(action='example',example='copper'))['document'];supercell=execute(dict(action='supercell',document=copper,settings=dict(matrix=[[2,0,0],[0,1,0],[0,0,1]])))['document'];a=to_atoms(supercell);a.positions[0,0]+=.07;perturbed=from_atoms(a,ids=supercell['atom_ids'])
 point=run('copper-displaced',perturbed,engine='emt',task='sp');h=1e-5;plus=a.copy();minus=a.copy();plus.positions[0,0]+=h;minus.positions[0,0]-=h;numeric=-(emt_energy(plus)-emt_energy(minus))/(2*h);analytic=point['unconstrained_forces_ev_per_angstrom'][0][0]
 check('metal potential force agrees with independent Cartesian energy derivative',abs(numeric-analytic)<1e-5,analytic_ev_per_angstrom=analytic,finite_difference_ev_per_angstrom=numeric,tolerance=1e-5)
 point=run('copper-stress',copper,engine='emt',task='sp');a=to_atoms(copper);cell=a.cell.array.copy();volume=a.get_volume();h=1e-5;plus=a.copy();minus=a.copy();plus.set_cell(cell@np.diag([1+h,1,1]),scale_atoms=True);minus.set_cell(cell@np.diag([1-h,1,1]),scale_atoms=True);numeric=(emt_energy(plus)-emt_energy(minus))/(2*h*volume);analytic=point['stress_ev_per_angstrom3'][0]
 check('positive tensile stress agrees with independent homogeneous-strain derivative',abs(numeric-analytic)<1e-6,analytic_ev_per_angstrom3=analytic,finite_difference_ev_per_angstrom3=numeric,tolerance=1e-6)
 check('stress converts to GPa through independent exact SI electronvolt convention',abs(point['stress_gpa'][0]-analytic*160.2176634)<1e-6)
 optimized=run('copper-volume-optimization',copper,engine='emt',task='opt-cell',force_tolerance_ev_per_angstrom=.0001,steps=1000)
 def isotropic_energy(lattice):
  q=to_atoms(copper);q.set_cell(np.asarray(copper['lattice_angstrom'])*(lattice/3.6),scale_atoms=True);return emt_energy(q)
 minimum=minimize_scalar(isotropic_energy,bounds=(3.4,3.8),method='bounded',options=dict(xatol=1e-10));actual=float(np.linalg.norm(np.asarray(optimized['document']['lattice_angstrom'])[0])*math.sqrt(2))
 check('hydrostatic optimizer minimum agrees with independent bounded scalar search',optimized['optimized'] and abs(actual-minimum.x)<1e-4,optimized_cubic_lattice_angstrom=actual,reference_cubic_lattice_angstrom=float(minimum.x),tolerance_angstrom=1e-4)
 helium=execute(dict(action='example',example='helium'))['document'];settings=dict(engine='pyscf-pbc',task='sp',method='LDA',basis='gth-szv',k_mesh=[1,1,1],threads=2);grid=[]
 for n in [21,31,41]:
  data=run('helium-grid-'+str(n),helium,**dict(settings,fft_mesh=[n,n,n]));grid.append(dict(mesh=n,energy_hartree=data['energy_hartree']))
 delta=abs(grid[-1]['energy_hartree']-grid[-2]['energy_hartree']);check('listed helium FFT refinement reaches the declared 1e-4 hartree target',delta<1e-4,grid_energies=grid,last_difference_hartree=delta,tolerance_hartree=1e-4)
 translated=copy.deepcopy(helium);translated['fractional_coordinates'][0]=[1.,-1.,2.];shift=run('helium-periodic-translation',translated,**dict(settings,fft_mesh=[21,21,21]))
 check('integer periodic translation leaves energy and electron count unchanged',abs(shift['energy_hartree']-grid[0]['energy_hartree'])<1e-8 and shift['electrons']==2)
 primitive=run('helium-kfold-primitive',helium,**dict(settings,k_mesh=[2,1,1],fft_mesh=[21,21,21]));doubled=execute(dict(action='supercell',document=helium,settings=dict(matrix=[[2,0,0],[0,1,0],[0,0,1]])))['document'];superpoint=run('helium-kfold-supercell',doubled,**dict(settings,fft_mesh=[42,21,21]));difference=abs(primitive['energy_hartree']-superpoint['energy_hartree']/2)
 check('primitive two-k sampling agrees with folded doubled-cell Gamma energy',difference<1e-5,primitive_hartree=primitive['energy_hartree'],supercell_hartree_per_primitive=superpoint['energy_hartree']/2,difference_hartree=difference,tolerance_hartree=1e-5)
 result.update(passed=all(c['passed'] for c in result['checks']),scope='Same named EMT potential and finite He pseudopotential lattice numerical references. Does not validate experimental phase stability, metal transferability, silicon basis/k convergence or optical gaps.')
except BaseException:result['passed']=False;result['errors'].append(traceback.format_exc())
(out/'result.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n');print(json.dumps(dict(passed=result['passed'],checks=len(result['checks']),errors=result['errors'])));raise SystemExit(not result['passed'])
