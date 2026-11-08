"""Public geometry/property fixtures, model error, dipole invariants and isotope shifts."""
import argparse,copy,json,math,subprocess,sys,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
import numpy as np
from czy_workbench.chemistry import execute as chemistry
from czy_workbench.materials import read_structure,describe
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);parser.add_argument('--references',required=True)
parser.add_argument('--construction-references',action='store_true',help='Only deterministic construction-reference covariance and native role-oracle checks; no quantum calculations')
args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False);reference=Path(args.references).resolve();report=dict(checks=[],cases=[],errors=[],hypothesis='For gas-phase water only, PBE/def2-TZVP reduces equilibrium geometry, harmonic frequency and permanent dipole composite error relative to HF/STO-3G. Predeclared scales: bond .01 A, angle 1 degree, dipole .05 D, frequency 100 cm^-1; not a universal model claim.')
def save(): (out/'progress.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
def check(name,value,**details):report['checks'].append(dict(name=name,passed=bool(value),**details));save()
def run(name,atoms,task='sp',method='HF',basis='sto-3g',charge=0,multiplicity=1):
    directory=out/name;directory.mkdir();q=dict(atoms=atoms,settings=dict(engine='pyscf',task=task,method=method,basis=basis,charge=charge,multiplicity=multiplicity,threads=2,max_steps=300));(directory/'request.json').write_text(json.dumps(q,indent=2))
    with (directory/'worker.log').open('x') as stream:process=subprocess.run([sys.executable,'-B',str(ROOT/'czy_workbench/electronic_worker.py'),'request.json','result.json'],cwd=directory,stdout=stream,stderr=subprocess.STDOUT,timeout=600)
    data=json.loads((directory/'result.json').read_text());report['cases'].append(dict(name=name,returncode=process.returncode));save()
    if process.returncode:raise RuntimeError(name+': '+str(data.get('error')))
    return data
def run_construction_references():
    import hashlib
    from unittest.mock import patch
    from rdkit import Chem,DistanceGeometry
    from rdkit.Chem import AllChem,rdDistGeom
    from czy_workbench.molecular_backend import (_molecule,_geometry_distance_targets,
        GEOMETRY_REFERENCE_COMPLETE_ROLES)
    from czy_workbench.molecular_geometry import DistanceIntervalObjective

    report['hypothesis']='The registered native complete-role construction reference commutes with stable-ID atom permutations and matches the published H/N/O role branch. Construction priors are not equilibrium geometry or binding-energy predictions.'
    report['reference_catalog']=json.loads((reference/'catalog.json').read_text())
    inputs={};source_cases=[]
    for name in ('Water_dimer','Ammonia_dimer','Methane_dimer','nist-water'):
        metadata=reference/('nist-water.json' if name=='nist-water' else 's22-'+name+'.json')
        data=json.loads(metadata.read_text());inputs[str(metadata)]=hashlib.sha256(metadata.read_bytes()).hexdigest()
        if name=='nist-water':
            elements=data['geometry']['elements'];points=data['geometry']['angstrom']
            mol=Chem.AddHs(Chem.MolFromSmiles('O'));conformer=Chem.Conformer(3)
            for i,point in enumerate(points):conformer.SetAtomPosition(i,point)
            mol.AddConformer(conformer);block=Chem.MolToMolBlock(mol)
        else:
            path=reference/('s22-'+name+'.sdf');inputs[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
            loaded=chemistry(dict(operation='load',path=str(path)))
            elements=data['elements'];points=data['coordinates_angstrom'];block=loaded['molblock']
            check('public connectivity and exact JSON coordinate mapping: '+name,
                  [a['element']for a in loaded['atoms']]==elements
                  and max(abs(a[k]-p[j])for a,p in zip(loaded['atoms'],points)
                          for j,k in enumerate(('x','y','z')))<=.000051)
        ids=[name+'-'+str(i)for i in range(len(elements))]
        request=dict(operation='model_geometry_clean',molblock=block,atom_ids=ids,coordinates=points,
                     geometry_reference_policy=GEOMETRY_REFERENCE_COMPLETE_ROLES)
        source_cases.append((name,_molecule(request),request))
    parameters=dict(set15bounds=True,scaleVDW=False,doTriangleSmoothing=False,
                    useMacrocycle14config=False,forceTransAmides=False)
    def role(atom):
        return atom.GetAtomicNum()in(7,8),atom.GetAtomicNum()==1 and any(
            neighbor.GetAtomicNum()in(7,8)for neighbor in atom.GetNeighbors())
    def same(left,right):
        return bool(np.all(np.abs(left-right)<=64*np.finfo(float).eps*np.maximum(1.,np.maximum(np.abs(left),np.abs(right)))))
    with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('No embedding in reference-only benchmark'))as embedding:
        for name,mol,request in source_cases:
            directory=out/name;directory.mkdir();count=mol.GetNumAtoms();original_block=Chem.MolToMolBlock(mol)
            canonical=None;rows=[]
            orders=[list(range(first,count))+list(range(first))for first in range(count)]
            if name=='Water_dimer':orders.append([3,2,0,1,4,5])
            for index,order in enumerate(orders):
                probe=Chem.RenumberAtoms(mol,order);ids=[a.GetProp('_MolCpmpassId')for a in probe.GetAtoms()]
                current=dict(request,molblock=Chem.MolToMolBlock(probe),atom_ids=ids,
                             coordinates=probe.GetConformer().GetPositions().tolist())
                with patch.object(rdDistGeom,'GetMoleculeBoundsMatrix',wraps=rdDistGeom.GetMoleculeBoundsMatrix)as native:
                    payload=_geometry_distance_targets(probe,current)
                model=DistanceIntervalObjective.from_payload(payload)
                expected=rdDistGeom.GetMoleculeBoundsMatrix(probe,**parameters)
                parts={i:p for p,part in enumerate(Chem.GetMolFrags(probe))for i in part}
                table=Chem.GetPeriodicTable()
                for i in range(count):
                    for j in range(i+1,count):
                        if parts[i]==parts[j]:continue
                        a,b=probe.GetAtomWithIdx(i),probe.GetAtomWithIdx(j);aa,ah=role(a);ba,bh=role(b)
                        expected[j,i]=1.8 if (aa and bh)or(ah and ba)else table.GetRvdw(a.GetAtomicNum())+table.GetRvdw(b.GetAtomicNum())
                check('independent native-role triangle consistency: '+name+'/'+str(index),DistanceGeometry.DoTriangleSmoothing(expected,tol=0.))
                actual=np.zeros_like(expected);pulled=np.zeros_like(expected)
                for i,j,lower,upper in model.pairs:
                    actual[j,i]=lower;actual[i,j]=upper;a,b=sorted((order[i],order[j]))
                    pulled[b,a]=lower;pulled[a,b]=upper
                if canonical is None:canonical=pulled.copy()
                check('complete native-role reference oracle: '+name+'/'+str(index),same(actual,expected))
                check('stable-ID permutation covariance: '+name+'/'+str(index),same(pulled,canonical))
                review=payload['reference']['native_hbond_roles']
                check('declared source and raw-query semantics: '+name+'/'+str(index),
                      payload['reference']['geometry_reference_policy']==GEOMETRY_REFERENCE_COMPLETE_ROLES
                      and payload['reference']['parameters']==parameters
                      and review['raw_parameters']==parameters and len(review['auxiliary_queries'])<=2
                      and native.call_count==1+len(review['auxiliary_queries']))
                (directory/('reference-'+str(index)+'.json')).write_text(json.dumps(payload,ensure_ascii=False,indent=2)+'\n')
                np.savez_compressed(directory/('matrix-'+str(index)+'.npz'),actual=actual,independent=expected,order=np.array(order))
                rows.append(dict(order=order,native_raw_queries=native.call_count,
                                 corrected_pairs=len(review['corrections'])))
            observations=model.observations(current['coordinates'],[])
            report['cases'].append(dict(name=name,orders=rows,
                public_geometry_reference_discrepancy=observations,
                physical_energy_prediction=False,experimental_or_model_accuracy_accepted=False))
            check('original public source molecule remains unchanged: '+name,Chem.MolToMolBlock(mol)==original_block)
        report['embedding_calls']=embedding.call_count
    check('all original public files remain byte-identical',all(hashlib.sha256(Path(path).read_bytes()).hexdigest()==digest for path,digest in inputs.items()))
    report['input_sha256']=inputs;report['scientific_acceptance']=False
    report['passed']=all(row['passed']for row in report['checks'])
    report['scope']='Deterministic public construction-reference correctness only. Original public interval discrepancies are retained as model limitations; no quantum calculation or geometry/interaction accuracy acceptance.'

def run_public_reference_workflow():
    catalog=json.loads((reference/'catalog.json').read_text());water=json.loads((reference/'nist-water.json').read_text());geometry=water['geometry'];atoms=[dict(element=e,x=p[0],y=p[1],z=p[2],atom_id='nist-water-'+str(i)) for i,(e,p) in enumerate(zip(geometry['elements'],geometry['angstrom']))]
    crystal=describe(read_structure(str(reference/'cod-9008565-r291735.cif')))
    check('public silicon import retains full conventional-cell symmetry and lattice',crystal['symmetry']['number']==227 and len(crystal['document']['symbols'])==8 and abs(crystal['document']['lattice_angstrom'][0][0]-5.4307)<1e-6)
    for name in ['Water_dimer','Ammonia_dimer','Methane_dimer']:
        source=json.loads((reference/('s22-'+name+'.json')).read_text());loaded=chemistry(dict(operation='load',path=str(reference/('s22-'+name+'.sdf'))))
        xyz=np.array([[a[k] for k in ('x','y','z')] for a in loaded['atoms']]);check('public '+name+' native chemical read preserves geometry and two fragments',loaded['properties']['fragments']==2 and np.max(np.abs(xyz-source['coordinates_angstrom']))<=.000051 and all(x==0 for x in loaded['isotope_numbers']))
    assessments=[]
    for name,method,basis in [('water-hf-minimal','HF','sto-3g'),('water-pbe-svp','PBE','def2-svp'),('water-pbe-tzvp','PBE','def2-tzvp')]:
        data=run(name,atoms,'optfreq',method,basis);xyz=np.array([[a[k] for k in ('x','y','z')] for a in data['atoms']]);v=xyz[1:]-xyz[0];bond=np.linalg.norm(v,axis=1);angle=float(np.degrees(np.arccos(np.dot(v[0],v[1])/np.prod(bond))));freq=sorted(data['frequencies']);target=sorted(water['references']['harmonic_cm1_by_symmetry'].values());dipole=data['dipole']['magnitude_debye'];errors=[(float(bond.mean())-geometry['bond_angstrom'])/.01,(angle-geometry['angle_degree']), (dipole-water['references']['dipole_equilibrium_debye'])/.05,*[(a-b)/100 for a,b in zip(freq,target)]];score=float(np.sqrt(np.mean(np.square(errors))))
        assessments.append(dict(name=name,method=method,basis=basis,bonds_angstrom=bond.tolist(),angle_degree=angle,dipole_debye=dipole,harmonic_cm1=freq,harmonic_reference_cm1=target,scaled_error_rmse=score,model_error_scope='Finite model vs public gas-phase reference; no automatic fitted scaling'))
        check(name+' is a stationary minimum with three real modes and immutable reference source',data['optimized'] and data['stationary_geometry'] and len(freq)==3 and min(freq)>0)
    report['water_model_assessment']=assessments;check('predeclared water-only improvement hypothesis',assessments[-1]['scaled_error_rmse']<assessments[0]['scaled_error_rmse'],baseline=assessments[0]['scaled_error_rmse'],candidate=assessments[-1]['scaled_error_rmse'])
    h2=[dict(element='H',x=0,y=0,z=z,atom_id=str(i)) for i,z in enumerate([-.37,.37])];light=run('hydrogen-harmonic',h2,'optfreq');heavy=copy.deepcopy(h2)
    for a in heavy:a['isotope']=2
    deuterium=run('deuterium-harmonic',heavy,'optfreq');ratio=deuterium['frequencies'][0]/light['frequencies'][0];expected=math.sqrt(light['masses_amu'][0]/deuterium['masses_amu'][0]);check('tabulated isotope mass changes harmonic frequency by the independent reduced-mass law without changing the BO surface',abs(ratio-expected)<1e-7 and abs(light['energy_hartree']-deuterium['energy_hartree'])<1e-9,frequency_ratio=ratio,expected_ratio=expected,masses_amu=[light['masses_amu'][0],deuterium['masses_amu'][0]])
    charged=run('charged-dipole-origin',h2,charge=1,multiplicity=2);translated=copy.deepcopy(h2)
    for a in translated:a['x']+=1.
    moved=run('charged-dipole-translation',translated,charge=1,multiplicity=2);difference=np.array(moved['dipole']['vector_debye'])-charged['dipole']['vector_debye'];expected=1.602176634e-19*1e-10/3.33564e-30;check('charged permanent dipole obeys the charge-times-translation origin law with independent SI conversion',np.max(np.abs(difference-[expected,0,0]))<1e-5,difference_debye=difference.tolist(),expected_x_debye=expected,tolerance_debye=1e-5)
    report['passed']=all(c['passed'] for c in report['checks']);report['scope']='Public import + selected gas-phase water model assessment + nuclear-mass/dipole invariants. S22 correlated interaction prediction and general research acceptance remain separate, unpassed gates.'
try:
    if args.construction_references:run_construction_references()
    else:run_public_reference_workflow()
except BaseException:report['passed']=False;report['errors'].append(traceback.format_exc())
(out/'result.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(json.dumps(dict(passed=report['passed'],checks=len(report['checks']),errors=report['errors'])));raise SystemExit(not report['passed'])
