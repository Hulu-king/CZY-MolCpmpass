"""Real covalent-cut QM/MM force projection vs independent central energy differences."""
import argparse,itertools,json,math,re,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT));p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output).resolve();out.mkdir(parents=True,exist_ok=False)
from czy_workbench import core
program=core.configuration()['gromacs_qmmm'];env=core.environment(program,2);protocol=dict(model='Explicit synthetic staggered ethane-like 8-atom topology; interface derivatives only, not a validated alkane force field.',qm_atoms_one_based=[1,2,3,4],expected_cut_qm_atom=1,expected_cut_mm_atom=5,qm_charge=0,qm_multiplicity=1,mm_charges=[0,0,0,0,0,.1,-.05,-.05],step_nm=[.0002,.0001],directions=[dict(name='qm-boundary-y',atom=0,axis=1),dict(name='mm-boundary-x',atom=4,axis=0),dict(name='mm-boundary-y',atom=4,axis=1),dict(name='distal-mm-h-z',atom=5,axis=2)],force_error_limit_kj_mol_nm=2.,fd_step_agreement_limit_kj_mol_nm=2.,scf_tolerance=1e-10,scope='Single energy/force evaluations in a fixed periodic cell, with a real CP2K link and nonzero neutral MM point charges. No NPT virial, mechanism, charge-region convergence, biological system or force-field accuracy acceptance.',reference='https://manual.gromacs.org/2026.2/reference-manual/special/qmmm.html');result=dict(protocol=protocol,checks=[],runs=[],commands=[],errors=[],scientifically_validated=False);(out/'protocol.json').write_text(json.dumps(result,indent=2)+'\n')
coordinates=[[-.077,0,0]];length=.109;radius=length*math.sqrt(8)/3
for angle in [0,2*math.pi/3,4*math.pi/3]:coordinates.append([-.077-length/3,radius*math.cos(angle),radius*math.sin(angle)])
coordinates.append([.077,0,0])
for angle in [math.pi/3,math.pi,5*math.pi/3]:coordinates.append([.077+length/3,radius*math.cos(angle),radius*math.sin(angle)])
coordinates=[[x+1.2 for x in row] for row in coordinates];names=['C1','H11','H12','H13','C2','H21','H22','H23'];bonds=[(1,2),(1,3),(1,4),(1,5),(5,6),(5,7),(5,8)];top='; Synthetic derivative benchmark, not a transferable force field\n[ defaults ]\n1 2 no 1.0 1.0\n[ atomtypes ]\nC 6 12.011 0.0 A 0.34 0.35\nH 1 1.008 0.0 A 0.25 0.12\n[ moleculetype ]\nETH 3\n[ atoms ]\n'
for i,name in enumerate(names):top+=f'{i+1} {name[0]} 1 ETH {name} 1 {protocol["mm_charges"][i]} '+('12.011' if name[0]=='C' else '1.008')+'\n'
top+='[ bonds ]\n'
for i,j in bonds:top+=f'{i} {j} 1 '+('0.154 265000' if (i,j)==(1,5) else '0.109 280000')+'\n'
top+='[ angles ]\n'
for center,neighbors in [(1,[2,3,4,5]),(5,[1,6,7,8])]:
    for i,j in itertools.combinations(neighbors,2):top+=f'{i} {center} {j} 1 109.471220634 330.0\n'
top+='[ dihedrals ]\n2 1 5 6 1 0.0 1.0 3\n[ system ]\nSynthetic covalent boundary derivative model\n[ molecules ]\nETH 1\n';index='[ System ]\n1 2 3 4 5 6 7 8\n[ QMatoms ]\n1 2 3 4\n';base_mdp=(ROOT/'packaging/workbench/examples/two_water.mdp').read_text()+'\nnstfout = 1\nnstxout = 1\n';template=None
def save():core.atomic_json(out/'progress.json',result)
def check(name,value,**evidence):result['checks'].append(dict(name=name,passed=bool(value),**evidence));save()
def command(d,label,args,stdin=''):
    with (d/(label+'.log')).open('x') as stream:r=subprocess.run([program,*args],cwd=d,env=env,input=stdin,text=True,stdout=stream,stderr=subprocess.STDOUT,timeout=240)
    result['commands'].append(dict(case=d.name,label=label,returncode=r.returncode));save()
    if r.returncode:raise ValueError(d.name+'/'+label+' failed; exact logs retained')
def run(name,atom=None,axis=None,shift=0.,bootstrap=False):
    d=out/name;d.mkdir();points=[p.copy() for p in coordinates]
    if atom is not None:points[atom][axis]+=shift
    lines=['Synthetic covalent boundary; nm','8']+[f'{1:5d}{"ETH":<5}{label:>5}{i+1:5d}'+''.join(f'{v:12.7f}' for v in xyz) for i,(label,xyz) in enumerate(zip(names,points))]+['2.4 2.4 2.4'];(d/'system.gro').write_text('\n'.join(lines)+'\n');(d/'system.top').write_text(top);(d/'index.ndx').write_text(index);method='PBE' if bootstrap else 'INPUT';(d/'joint.mdp').write_text(core.qm_mdp(base_mdp,'QMatoms',0,1,method));args=['grompp','-c','system.gro','-p','system.top','-f','joint.mdp','-n','index.ndx','-o','run.tpr']
    if not bootstrap:(d/'custom.inp').write_text(template);args+=['-qmi','custom.inp']
    command(d,'grompp',args);command(d,'mdrun',['mdrun','-s','run.tpr','-deffnm','joint','-ntomp','2']);command(d,'energy',['energy','-f','joint.edr','-o','potential.xvg','-dp'],'Potential\n0\n');command(d,'forces',['dump','-f','joint.trr']);outputs=list(d.glob('*cp2k.out'))
    if not outputs or any(core.parse_cp2k_output(path)['scf_failure'] for path in outputs):raise ValueError('CP2K SCF did not pass')
    rows=[line.split() for line in (d/'potential.xvg').read_text().splitlines() if line.strip() and not line.startswith(('#','@'))];energy=float(rows[-1][1]);token=r'[+\-0-9.eEdD]+';raw=re.findall(r'f\[\s*\d+\]\s*=\s*\{\s*('+token+r'),\s*('+token+r'),\s*('+token+r')\s*\}',(d/'forces.log').read_text());forces=[[float(v.replace('D','E')) for v in row] for row in raw]
    if len(forces)!=8 or not math.isfinite(energy) or not all(math.isfinite(v) for row in forces for v in row):raise ValueError('Nonfinite or incomplete mapped forces')
    row=dict(name=name,shift_nm=shift,atom_index=atom,axis=axis,energy_kj_mol=energy,forces_kj_mol_nm=forces);result['runs'].append(row);save();return row
try:
    run('bootstrap',bootstrap=True);raw=(out/'bootstrap/run_cp2k.inp').read_text();blocks=re.findall(r'&LINK\b(.*?)&END\s+LINK',raw,re.S|re.I);correct=len(blocks)==1 and re.search(r'\bQM_INDEX\s+1\b',blocks[0]) and re.search(r'\bMM_INDEX\s+5\b',blocks[0]);check('actual generated interface contains the exact C1-C2 link mapping',correct,link_sections=blocks)
    if not correct:raise ValueError('Unexpected covalent cut mapping')
    template=raw.replace('EPS_SCF 5.0E-8','EPS_SCF 1.0E-10').replace('MAX_SCF 20','MAX_SCF 100').replace('SCF_GUESS RESTART','SCF_GUESS ATOMIC');core.validate_cp2k_joint(template,0,1);reference=run('reference');estimates=[]
    for direction in protocol['directions']:
        atom,axis=direction['atom'],direction['axis'];analytic=reference['forces_kj_mol_nm'][atom][axis];values=[]
        for step in protocol['step_nm']:
            plus=run(direction['name']+'-plus-'+str(step),atom,axis,step);minus=run(direction['name']+'-minus-'+str(step),atom,axis,-step);finite=-(plus['energy_kj_mol']-minus['energy_kj_mol'])/(2*step);values.append(finite);check(direction['name']+' force-energy derivative at '+str(step),abs(analytic-finite)<=2.,analytic_kj_mol_nm=analytic,finite_difference_kj_mol_nm=finite,error_kj_mol_nm=abs(analytic-finite))
        check(direction['name']+' finite-difference step refinement',abs(values[0]-values[1])<=2.,difference_kj_mol_nm=abs(values[0]-values[1]));estimates.append(dict(direction=direction,values=values))
    result.update(program=program,program_sha256=core.sha256(program),source_example_mdp_sha256=core.sha256(ROOT/'packaging/workbench/examples/two_water.mdp'),estimates=estimates)
except BaseException:result['errors'].append(traceback.format_exc())
result['passed']=not result['errors'] and bool(result['checks']) and all(row['passed'] for row in result['checks']);core.atomic_json(out/'result.json',result);print(json.dumps(dict(passed=result['passed'],checks=result['checks'],errors=result['errors'])));raise SystemExit(not result['passed'])
