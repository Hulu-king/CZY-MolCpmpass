"""Auditable local structure, docking, membrane and MD preparation operations.

This module is also a standalone worker: scientific imports are deliberately
local so the Qt client and the Amber/OpenMM runtimes can be separate.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import traceback
import urllib.request

PROTEIN = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HID HIE HIP CYX CYM ASH GLH LYN NLN'.split())
LIPIDS = set('POPC POPE POPS PSM CHL1 CHL PC PE PS PA OL SA SPM'.split())
DEFAULT_STAGES = [
    ['eq1_nvt',125,0.001,4000,1000,'no'],
    ['eq2_nvt',125,0.001,2000,400,'no'],
    ['eq3_npt',250,0.002,1000,200,'C-rescale'],
    ['eq4_npt',250,0.002,200,100,'C-rescale'],
    ['eq5_npt',500,0.002,50,25,'C-rescale'],
    ['eq6_npt',500,0.002,0,0,'C-rescale'],
    ['md',200,0.002,0,0,'Parrinello-Rahman'],
]


def save(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2)+'\n')


def fingerprint(path):
    p=Path(path).expanduser().resolve()
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return {'path':str(p),'bytes':p.stat().st_size,'sha256':h.hexdigest()}


def finite(value, name, lower=None, upper=None):
    result=float(value)
    if not math.isfinite(result) or (lower is not None and result<lower) or (upper is not None and result>upper):
        raise ValueError(f'{name}: invalid value {value}')
    return result


def source(path):
    p=Path(path).expanduser().resolve()
    if not p.is_file():raise ValueError(f'Input file does not exist: {p}')
    return p


def atoms(path):
    """Read the first PDB model, accepting ATOM and HETATM equally."""
    result=[];residue_group=-1;previous=None;segment=0
    for line in source(path).read_text().splitlines():
        if line.startswith('ENDMDL'):break
        if line.startswith('TER'):previous=None;segment+=1
        if line.startswith(('ATOM  ','HETATM')):
            if line[16:17] not in (' ','A',''):continue
            key=(line[21:27],line[17:21])
            if key!=previous:residue_group+=1;previous=key
            result.append({'line':line,'name':line[12:16].strip(),'resname':line[17:21].strip(),
                'chain':line[21:22],'resid':line[22:26].strip(),'icode':line[26:27],
                'xyz':[float(line[k:k+8]) for k in (30,38,46)],'element':line[76:78].strip(),'residue_group':residue_group,'segment':segment})
    if not result:raise ValueError('No PDB atoms found; convert mmCIF using the repair operation first')
    return result


def run(argv, directory, env=None, stdin=None, record_directory=None):
    print('[RUN] '+__import__('shlex').join(map(str,argv)),flush=True)
    with (Path(record_directory or directory)/'commands.jsonl').open('a') as f:f.write(json.dumps([str(v) for v in argv])+'\n')
    subprocess.run([str(v) for v in argv],cwd=directory,env=env,input=stdin,text=True,check=True)


def amber_env(settings):
    home=source(Path(settings['amber_home'])/'bin/tleap').parent.parent
    env=os.environ.copy();env['AMBERHOME']=str(home);env['PATH']=str(home/'bin')+os.pathsep+env.get('PATH','')
    return home,env


def download(settings, out):
    pdbid=str(settings['pdb_id']).strip().lower()
    if not re.fullmatch(r'[0-9][a-z0-9]{3}',pdbid):raise ValueError('A four-character PDB ID is required')
    kind=settings.get('kind','pdb')
    if kind not in ('pdb','cif','opm'):raise ValueError('Unsupported download kind')
    url=(f'https://opm-assets.storage.googleapis.com/pdb/{pdbid}.pdb' if kind=='opm' else f'https://files.rcsb.org/download/{pdbid.upper()}.{kind}')
    target=out/(pdbid+('_OPM.pdb' if kind=='opm' else '.'+kind))
    request=urllib.request.Request(url,headers={'User-Agent':'CZY-AIDD/structure-preparation'})
    with urllib.request.urlopen(request,timeout=60) as response:body=response.read(64*1024*1024+1)
    if len(body)>64*1024*1024 or b'<html' in body[:200].lower():raise ValueError('Invalid or oversized structure response')
    target.write_bytes(body)
    if kind!='cif':atoms(target)
    elif b'_atom_site.' not in body:raise ValueError('Response is not mmCIF')
    return {'source_url':url,'structure':str(target),'evidence':fingerprint(target)}


def _fixer(settings):
    from pdbfixer import PDBFixer
    from openmm import Platform
    p=source(settings['structure']);fixer=PDBFixer(filename=str(p),platform=Platform.getPlatformByName('CPU'))
    chains=[x.strip() for x in settings.get('chains','').split(',') if x.strip()]
    if chains:
        existing={c.id for c in fixer.topology.chains()}
        if not set(chains)<=existing:raise ValueError('Selected chain IDs are absent: '+str(set(chains)-existing))
        fixer.removeChains([c.index for c in fixer.topology.chains() if c.id not in chains])
    fasta=settings.get('fasta','').strip()
    if fasta:
        from pdbfixer.pdbfixer import Sequence
        # FASTA headers explicitly bind chain IDs. No guess based on residue numbers.
        seqs={};key=None
        for line in source(fasta).read_text().splitlines():
            if line.startswith('>'):
                key=line[1:].split()[0]
                if key in seqs:raise ValueError('Duplicate FASTA chain identifier')
                seqs[key]=''
            elif line.strip():
                if key is None:raise ValueError('FASTA header required')
                seqs[key]+=line.strip().upper()
        one='ARNDCQEGHILKMFPSTWYV';three='ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split()
        mapping=dict(zip(one,three))
        if set(seqs)!={c.id for c in fixer.topology.chains()}:raise ValueError('FASTA headers must match all selected chain IDs exactly')
        fixer.sequences=[Sequence(k,[mapping[x] for x in v]) for k,v in seqs.items()]
    fixer.findMissingResidues();fixer.findNonstandardResidues();fixer.findMissingAtoms()
    return fixer


def inspect_repair(settings, out):
    fixer=_fixer(settings);chains=list(fixer.topology.chains());gaps=[]
    for (ci,index),names in fixer.missingResidues.items():
        residues=list(chains[ci].residues());terminal=index in (0,len(residues))
        gaps.append({'key':f'{ci}:{index}','chain':chains[ci].id,'insertion_index':index,
            'terminal':terminal,'length':len(names),'sequence':names,
            'left_residue':residues[index-1].id if index else None,
            'right_residue':residues[index].id if index<len(residues) else None})
    return {'gaps':gaps,'structure_evidence':fingerprint(settings['structure']),
        'fasta_evidence':fingerprint(settings['fasta']) if settings.get('fasta') else None,'sequence_records':len(fixer.sequences),
        'missing_atoms':[{'chain':r.chain.id,'residue':r.id,'names':[a.name for a in aa]} for r,aa in fixer.missingAtoms.items()],
        'nonstandard':[{'chain':r.chain.id,'residue':r.id,'original':r.name,'replacement':name} for r,name in fixer.nonstandardResidues],
        'limitations':['Coordinates are modeled hypotheses; inspect geometry and compare alternative loop models.',
            'An extracellular-only domain cannot supply the missing transmembrane domain.',
            'No SEQRES/explicit sequence means no reliable missing-residue identification.']}


def repair(settings, out):
    from openmm.app import PDBFile
    from openmm import unit
    import numpy as np
    if settings.get('inspection_sha256') and fingerprint(settings['structure'])['sha256']!=settings['inspection_sha256']:raise ValueError('The structure changed after gap inspection; inspect it again')
    if settings.get('inspection_fasta_sha256') and fingerprint(settings['fasta'])['sha256']!=settings['inspection_fasta_sha256']:raise ValueError('The FASTA changed after gap inspection; inspect it again')
    inspection=inspect_repair(settings,out);fixer=_fixer(settings)
    selected={v.strip() for v in settings.get('gap_keys','').split(',') if v.strip()}
    if not selected and settings.get('add_loops',True) and not settings.get('selection_explicit'):
        selected={g['key'] for g in inspection['gaps'] if not g['terminal'] and g['length']<=int(settings.get('max_gap',30))}
    available={g['key'] for g in inspection['gaps']}
    if not selected<=available:raise ValueError('Selected gap keys do not match the inspection')
    if settings.get('add_loops',True) and not inspection['sequence_records']:raise ValueError('Provide PDB SEQRES, mmCIF sequence records or chain-bound FASTA before loop repair')
    fixer.missingResidues={k:v for k,v in fixer.missingResidues.items() if f'{k[0]}:{k[1]}' in selected}
    if settings.get('replace_nonstandard',False):fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms();fixer.addMissingAtoms(seed=int(settings.get('seed',20261027)))
    if settings.get('add_hydrogens',False):fixer.addMissingHydrogens(finite(settings.get('pH',7.4),'pH',0,14))
    path=out/'repaired.pdb'
    with path.open('w') as f:PDBFile.writeFile(fixer.topology,fixer.positions,f,keepIds=True)
    coords=np.asarray(fixer.positions.value_in_unit(unit.angstrom));bad=[]
    for a,b in fixer.topology.bonds():
        if {a.name,b.name}=={'C','N'} and a.residue!=b.residue:
            distance=float(np.linalg.norm(coords[a.index]-coords[b.index]))
            if not 1.1<=distance<=1.6:bad.append({'residues':[a.residue.id,b.residue.id],'C_N_A':distance})
    inspection.update(selected_gap_keys=sorted(selected),structure=str(path),peptide_bond_outliers=bad,
        geometry_status='requires_review' if bad else 'peptide_lengths_checked',
        geometry_scope='Peptide bond lengths only; stereochemistry, clashes, Ramachandran and model uncertainty need review')
    return inspection


def orient(settings, out):
    import numpy as np
    input_atoms=atoms(settings['structure']);reference=atoms(settings['opm'])
    dummies=[a for a in reference if a['resname'] in ('DUM','MEM')]
    if not dummies:raise ValueError('OPM reference has no DUM boundary atoms. Supply the original OPM/PPM coordinate file')
    zs=np.array([a['xyz'][2] for a in dummies]);lower,upper=float(zs.min()),float(zs.max())
    if upper-lower<5:raise ValueError('Two distinct OPM boundary planes are required')
    if np.max(np.minimum(abs(zs-lower),abs(zs-upper)))>.1:raise ValueError('OPM markers are not two flat planes normal to Z; curved membranes require a different model')
    mapping={}
    for v in settings.get('chain_map','').split(','):
        if v.strip():
            a,b=v.strip().split(':');mapping[a]=b
    ref={(a['chain'],a['resid'],a['icode'],a['resname']):a['xyz'] for a in reference if a['name']=='CA' and a['resname'] in PROTEIN}
    pairs=[(a['xyz'],ref[(mapping.get(a['chain'],a['chain']),a['resid'],a['icode'],a['resname'])]) for a in input_atoms if a['name']=='CA' and (mapping.get(a['chain'],a['chain']),a['resid'],a['icode'],a['resname']) in ref]
    if len(pairs)<10:raise ValueError('Fewer than 10 sequence/chain-matched C-alpha atoms. Supply an explicit chain map and corresponding numbering')
    x,y=np.array([p[0] for p in pairs]),np.array([p[1] for p in pairs]);xc,yc=x.mean(0),y.mean(0)
    u,s,vt=np.linalg.svd((x-xc).T@(y-yc));d=np.eye(3);d[2,2]=np.linalg.det(u@vt);rotation=u@d@vt;translation=yc-xc@rotation
    rmsd=float(np.sqrt(np.mean(np.sum((x@rotation+translation-y)**2,axis=1))))
    if rmsd>finite(settings.get('max_rmsd',3.0),'Maximum fit RMSD',0,20):raise ValueError(f'OPM fit RMSD {rmsd:.3f} A exceeds limit; inspect structure correspondence')
    transformed=[];clean=[]
    for atom in input_atoms:
        if atom['resname'] in ('DUM','MEM'):continue
        a=dict(atom);a['xyz']=(np.array(a['xyz'])@rotation+translation).tolist();a['line']=a['line'][:30]+''.join(f'{v:8.3f}' for v in a['xyz'])+a['line'][54:];transformed.append(a);clean.append(a['line'])
    # Keep sequence/connectivity/chain boundaries in the aligned MD source.
    # A crystal box is not meaningful after rotating a membrane preparation.
    clean=[]
    for line in source(settings['structure']).read_text().splitlines():
        if line.startswith('ENDMDL'):break
        if line.startswith(('ATOM  ','HETATM')):
            if line[16:17] not in (' ','A','') or line[17:21].strip() in ('DUM','MEM'):continue
            xyz=np.array([float(line[k:k+8]) for k in (30,38,46)])@rotation+translation
            clean.append(line[:30]+''.join(f'{v:8.3f}' for v in xyz)+line[54:])
        elif not line.startswith(('END','MODEL','MASTER','CRYST1','SCALE','ORIGX')):clean.append(line)
    plain=out/'aligned.pdb';plain.write_text('\n'.join(clean)+'\nEND\n')
    # Markers are visualization-only; the MD source is the separate aligned.pdb.
    xs=np.array([a['xyz'] for a in transformed]);extent=max(float(np.ptp(xs[:,0])),float(np.ptp(xs[:,1])),60)/2+10
    marks=[]
    for z in (lower,upper):
        for xx in np.arange(-extent,extent+1,10):
            for yy in np.arange(-extent,extent+1,10):
                marks.append(f'HETATM{(len(clean)+len(marks)+1)%100000:5d}  DUM DUM M{(len(marks)+1)%10000:4d}    {xx:8.3f}{yy:8.3f}{z:8.3f}  1.00  0.00           X')
    marked=out/'aligned_membrane_planes.pdb';marked.write_text('REMARK 950 DUM PLANES ARE VISUAL MARKERS; DO NOT PARAMETERIZE\n'+'\n'.join(clean+marks)+'\nEND\n')
    tilts=[]
    for token in settings.get('tm_ranges','').replace(';',',').split(','):
        if not token.strip():continue
        match=re.fullmatch(r'([^:]+):(\d+)-(\d+)',token.strip())
        if not match:raise ValueError('TM helix ranges must use A:613-635,B:613-635 syntax')
        chain,start,end=match.group(1),int(match.group(2)),int(match.group(3))
        ca=np.array([a['xyz'] for a in transformed if a['chain']==chain and a['name']=='CA' and start<=int(a['resid'])<=end])
        if len(ca)<5:raise ValueError(f'{token}: fewer than five modeled C-alpha atoms')
        axis=np.linalg.svd(ca-ca.mean(0))[2][0];angle=math.degrees(math.acos(float(np.clip(abs(axis[2]),0,1))))
        tilts.append({'segment':token,'CA_count':len(ca),'tilt_deg_to_Z_acute':angle,'axis':axis.tolist(),'method':'least-squares axis of the specified helix; not the PPM whole-protein tilt'})
    report={'structure':str(plain),'marked_structure':str(marked),'OPM_boundary_Z_A':[lower,upper],'hydrophobic_thickness_A':upper-lower,
        'membrane_center_Z_A':(lower+upper)/2,'matched_CA':len(pairs),'fit_RMSD_A':rmsd,'rotation_row_vector':rotation.tolist(),
        'translation_A':translation.tolist(),'helix_tilts':tilts,'reference':fingerprint(settings['opm']),
        'limitations':['OPM hydrocarbon boundaries are not phosphate-head planes.','Individual helix tilt is not identical to the PPM protein-axis tilt.']}
    save(out/'orientation.json',report);return report


def leaflet(settings, which):
    values=settings[which]
    if not isinstance(values,dict) or not values:raise ValueError(f'{which}: lipid composition required')
    result={str(k).upper():finite(v,f'{which}/{k}',0,100) for k,v in values.items() if float(v)!=0}
    if not result or abs(sum(result.values())-100)>1e-6:raise ValueError(f'{which}: lipid percentages must sum to 100')
    if set(result)-{'POPC','POPE','POPS','PSM','CHL1'}:raise ValueError('Supported validated names: POPC, POPE, POPS, PSM, CHL1')
    return result


def membrane(settings, out):
    home,env=amber_env(settings);pure=bool(settings.get('pure_membrane'))
    p=None if pure else source(settings['structure']);data=[] if pure else atoms(p)
    if pure and not settings.get('patch_side'):raise ValueError('A pure membrane requires an explicit patch side length')
    if any(a['resname'] in ('DUM','MEM') for a in data):raise ValueError('Use aligned.pdb without visualization plane markers')
    if not pure and not settings.get('orientation_verified'):raise ValueError('Confirm the input uses OPM/PPM orientation with bilayer center at Z=0')
    upper,lower=leaflet(settings,'upper'),leaflet(settings,'lower')
    # PACKMOL-Memgen syntax is LOWER//UPPER, the opposite of the GUI table order.
    composition=':'.join(lower)+'//'+':'.join(upper)
    ratios=':'.join(str(x) for x in lower.values())+'//'+':'.join(str(x) for x in upper.values())
    if p:shutil.copyfile(p,out/'input.pdb')
    script=source(home/'bin/packmol-memgen')
    wrapper=out/'run_memgen.py'
    wrapper.write_text("import numpy as np,runpy\nnp.float=float; np.int=int\nrunpy.run_path("+repr(str(script))+",run_name='__main__')\n")
    argv=[str(home/'bin/python'),str(wrapper),'--pdb','None' if pure else 'input.pdb','--preoriented','--notprotonate','--nottrim','--keepligs','--keep','--noprogress',
        '--lipids',composition,'--ratio',ratios,'--dist',str(finite(settings.get('padding_xy',20),'XY padding',10,100)),
        '--dist_wat',str(finite(settings.get('water_padding',20),'Water padding',15,150)),
        '--tolerance',str(finite(settings.get('tolerance',2),'Packing tolerance',1,4)),
        '--apl_offset',str(finite(settings.get('apl_offset',1),'APL packing offset',.8,2)),
        '--nloop',str(int(settings.get('nloop',100))),'--nloop_all',str(int(settings.get('nloop_all',300))),
        '--fflip','lipid21','--ffprot','ff14SB','--ffwat','tip3p','--output','packed.pdb','--salt','--salt_c','Na+','--salt_a','Cl-','--saltcon',str(finite(settings.get('salt',.15),'NaCl molarity',0,2))]
    if settings.get('patch_side'):argv+=['--distxy_fix',str(finite(settings['patch_side'],'Patch side A',30,1000))]
    # Generate the constraints first, then add periodic boundaries explicitly.
    # Memgen's historical default packs without periodic intermolecular clashes.
    argv+=['--notrun']
    run(argv,out,env)
    packing=(out/'packmol.inp').read_text();boxes=[]
    for match in re.finditer(r'inside box\s+([\d.eE+\- ]+)',packing):
        box=list(map(float,match.group(1).split()))
        if len(box)==6:boxes.append(box)
    if not boxes:raise ValueError('Memgen did not generate identifiable box restraints')
    low=[min(b[i] for b in boxes) for i in range(3)];high=[max(b[i+3] for b in boxes) for i in range(3)]
    packing='pbc '+' '.join(str(v) for v in low+high)+'\nseed '+str(int(settings.get('seed',20261027)))+'\n'+packing
    (out/'packmol.inp').write_text(packing)
    if not settings.get('prepare_only'):
        print('[RUN] periodic PACKMOL; full output: '+str(out/'packmol_periodic.log'),flush=True)
        with (out/'commands.jsonl').open('a') as stream:stream.write(json.dumps({'argv':[str(home/'bin/packmol')],'stdin_file':'packmol.inp','cwd':str(out)})+'\n')
        with (out/'packmol.inp').open() as inp,(out/'packmol_periodic.log').open('w') as log:
            process=subprocess.Popen([str(home/'bin/packmol')],cwd=out,env=env,stdin=inp,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            for line in process.stdout:
                log.write(line)
                if any(word in line for word in ('GENCAN loop:','Success!','Maximum violation','ERROR','STOP:','ENDED WITHOUT')):print(line.rstrip(),flush=True)
            process.wait()
    outputs=[str(out/'packed.pdb')] if (out/'packed.pdb').is_file() else []
    if not settings.get('prepare_only') and not outputs:raise ValueError('Memgen returned without a packed structure; inspect its log')
    logs='\n'.join(p.read_text(errors='replace') for p in out.glob('*log'))
    if not settings.get('prepare_only') and 'Success!' not in logs:raise ValueError('PACKMOL convergence was not confirmed; inspect packing logs, adjust box or repack')
    planned={'upper':{},'lower':{}}
    inp=out/'packmol.inp'
    if inp.is_file():
        for filename,block in re.findall(r'^structure\s+(\S+)\s*\n(.*?)^end structure',inp.read_text(),re.M|re.S):
            name=Path(filename).stem.upper()
            if name not in set(upper)|set(lower):continue
            number=re.search(r'^\s*number\s+(\d+)',block,re.M);bbox=re.search(r'inside box\s+([\d.eE+\- ]+)',block)
            if not number or not bbox:continue
            bounds=list(map(float,bbox.group(1).split()))
            if len(bounds)!=6:continue
            side='lower' if bounds[5]<=0 else 'upper' if bounds[2]>=0 else None
            if side:planned[side][name]=planned[side].get(name,0)+int(number.group(1))
    realized={side:{key:100*value/sum(counts.values()) for key,value in counts.items()} for side,counts in planned.items() if counts}
    result={'upper_percent':upper,'lower_percent':lower,'memgen_lower_then_upper':composition,
        'planned_integer_molecule_counts':planned,'integer_count_mol_percent':realized,
        'rounding_note':'Integer molecule counts approximate the requested mol%. Review counts and packing area before accepting the system.',
        'structures':outputs,'packing_executed':not settings.get('prepare_only'),'PACKMOL_converged':not settings.get('prepare_only'),
        'periodic_packing_box_A':{'low':low,'high':high},
        'next':'Inspect clashes, ring penetration and actual leaflet molecule counts; then assemble force-field topology. Initial packing is not equilibration.'}
    if not settings.get('prepare_only'):
        result['geometry_review']=review_packing(dict(settings,structure=str(out/'packed.pdb'),packing_input=str(out/'packmol.inp')),out)
        result['structure']=result['geometry_review']['structure']
    return result


def ligand(settings, out):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    p=source(settings['ligand']);suffix=p.suffix.lower()
    if suffix=='.sdf':
        supplier=Chem.SDMolSupplier(str(p),removeHs=False)
        if len(supplier)!=1:raise ValueError('Select one SDF pose/chemical record first; use the pose-selection control in the docking operation')
        mol=supplier[0]
    else:mol=Chem.MolFromMolFile(str(p),removeHs=False) if suffix in ('.mol','.mdl') else Chem.MolFromMol2File(str(p),removeHs=False)
    if mol is None:raise ValueError('Cannot read chemically defined SDF/MOL/MOL2; a coordinate-only PDB is insufficient for bond-order assignment')
    if len(Chem.GetMolFrags(mol))!=1:raise ValueError('Choose one connected ligand and remove counterions explicitly')
    chiral=Chem.FindMolChiralCenters(mol,includeUnassigned=True)
    if any(s=='?' for _,s in chiral):raise ValueError('Undefined stereocenters; specify the intended chemical identity first')
    expected=int(settings['charge']);actual=Chem.GetFormalCharge(mol)
    if actual!=expected:raise ValueError(f'Drawn formal charge {actual} differs from requested {expected}; choose the intended protonation state in the chemical input')
    mol=Chem.AddHs(mol,addCoords=True)
    if not mol.GetNumConformers():
        options=AllChem.ETKDGv3();options.randomSeed=int(settings.get('seed',20261027))
        if AllChem.EmbedMolecule(mol,options)!=0:raise ValueError('3D conformer generation failed')
        if not AllChem.MMFFHasAllMoleculeParams(mol) or AllChem.MMFFOptimizeMolecule(mol,maxIters=1000)!=0:raise ValueError('Conformer MMFF minimization failed')
    name=settings.get('resname','LIG').strip().upper()
    if not re.fullmatch('[A-Z][A-Z0-9]{1,2}',name) or name in PROTEIN|LIPIDS:raise ValueError('Use a unique two/three-character ligand residue name')
    counters={}
    for atom in mol.GetAtoms():
        element=atom.GetSymbol();counters[element]=counters.get(element,0)+1
        info=Chem.AtomPDBResidueInfo();info.SetName((element+str(counters[element])).rjust(4));info.SetResidueName(name);info.SetResidueNumber(1);info.SetChainId('L');info.SetIsHeteroAtom(True);atom.SetMonomerInfo(info)
    Chem.MolToMolFile(mol,str(out/'ligand.mol'));Chem.MolToPDBFile(mol,str(out/'ligand.pdb'))
    with Chem.SDWriter(str(out/'ligand.sdf')) as writer:writer.write(mol)
    home,env=amber_env(settings)
    run([home/'bin/antechamber','-i','ligand.mol','-fi','mdl','-o','ligand.mol2','-fo','mol2','-at','gaff2','-c','bcc','-nc',expected,'-rn',name,'-s','2'],out,env)
    # Older AmberTools/SQM can leave a small finite charge-rounding residual.
    # Preserve its raw output; never conceal a wrong chemical charge assignment.
    lines=(out/'ligand.mol2').read_text().splitlines();indices=[];in_atoms=False
    for i,line in enumerate(lines):
        if line.startswith('@<TRIPOS>'):in_atoms=line=='@<TRIPOS>ATOM';continue
        if in_atoms and line.strip():indices.append(i)
    if len(indices)!=mol.GetNumAtoms():raise ValueError('Antechamber atom count differs from the chemical ligand')
    charges=[float(lines[i].split()[8]) for i in indices];residual=expected-sum(charges)
    if abs(residual)>.005:raise ValueError(f'AM1-BCC charge discrepancy {residual:.6g} e exceeds numerical-rounding allowance')
    if not all(math.isfinite(q) for q in charges):raise ValueError('Nonfinite AM1-BCC charge')
    raw=out/'ligand.mol2';selected=raw
    report={'raw_sum_e':sum(charges),'target_charge_e':expected,'residual_e':residual,
        'raw_sha256':fingerprint(raw)['sha256'],'modified':False,'changes':[],
        'explicit_opt_in':bool(settings.get('normalize_charge_roundoff',False))}
    if settings.get('normalize_charge_roundoff',False):
        correction=[round(v+residual/len(charges),8) for v in charges];correction[-1]+=expected-sum(correction)
        for i,q in zip(indices,correction):
            fields=lines[i].split();fields[8]=f'{q:.8f}';lines[i]=' '.join(fields)
        selected=out/'ligand_charge_adjusted.mol2';selected.write_text('\n'.join(lines)+'\n')
        report.update(modified=True,output=str(selected),output_sha256=fingerprint(selected)['sha256'],
            changes=[{'atom_index':i+1,'before_e':a,'after_e':b} for i,(a,b) in enumerate(zip(charges,correction))],
            method='Explicitly selected uniform decimal residual distribution; original raw MOL2 retained')
    save(out/'charge_roundoff.json',report)
    if not report['explicit_opt_in'] and abs(residual)>1e-3:raise ValueError('Charge discrepancy requires scientific review; original charges preserved. An explicit new-run option is available for documented decimal-rounding correction.')
    run([home/'bin/parmchk2','-i',selected.name,'-f','mol2','-o','ligand.frcmod','-s','gaff2'],out,env)
    leap='source leaprc.gaff2\nLIG = loadmol2 '+selected.name+'\nloadamberparams ligand.frcmod\ncheck LIG\nsaveoff LIG ligand.lib\nsaveamberparm LIG ligand.prmtop ligand.inpcrd\nquit\n'
    (out/'ligand.leap').write_text(leap);run([home/'bin/tleap','-f','ligand.leap'],out,env)
    import parmed as pmd
    parm=pmd.load_file(str(out/'ligand.prmtop'),str(out/'ligand.inpcrd'))
    if len(parm.atoms)!=mol.GetNumAtoms() or abs(sum(a.charge for a in parm.atoms)-expected)>1e-3:raise ValueError('Ligand atom/charge validation failed')
    parm.save(str(out/'ligand.top'));parm.save(str(out/'ligand.gro'))
    return {'atoms':len(parm.atoms),'formal_charge':expected,'partial_charge_sum':sum(a.charge for a in parm.atoms),'forcefield':'GAFF2 / AM1-BCC',
        'charge_source':selected.name,'charge_correction':report,
        'protonation':'Preserved from input; pH is not an automatic pKa calculation','chemical_identity':Chem.MolToSmiles(Chem.RemoveHs(mol),True),
        'parameters':[str(out/n) for n in ('ligand.mol2','ligand.frcmod','ligand.lib','ligand.prmtop','ligand.top','ligand.gro')],
        'next':'For a complex, keep the docked pose atom correspondence and assemble using the same protein/water force field.'}


def dock(settings, out):
    from vina import Vina
    from meeko import MoleculePreparation,PDBQTWriterLegacy
    from rdkit import Chem
    if not str(settings.get('pocket_basis','')).strip():raise ValueError('Record the basis of the docking box: co-crystal ligand, specific binding-site residues or a reviewed pocket prediction')
    receptor=source(settings['receptor']);lig=source(settings['ligand'])
    if receptor.suffix.lower()!='.pdbqt':raise ValueError('Provide a chemically reviewed receptor PDBQT; do not relabel a PDB extension')
    mol=Chem.SDMolSupplier(str(lig),removeHs=False)[0] if lig.suffix.lower()=='.sdf' else Chem.MolFromMolFile(str(lig),removeHs=False)
    if mol is None or not mol.GetNumConformers():raise ValueError('A chemically defined 3D ligand SDF/MOL is required')
    mol=Chem.AddHs(mol,addCoords=True);setups=MoleculePreparation().prepare(mol)
    if len(setups)!=1:raise ValueError('Exactly one connected prepared ligand is required')
    text,ok,error=PDBQTWriterLegacy.write_string(setups[0])
    if not ok:raise ValueError(error)
    (out/'ligand.pdbqt').write_text(text)
    center=[finite(x,'Box center',-10000,10000) for x in settings['center']];size=[finite(x,'Box size',5,126) for x in settings['size']]
    if len(center)!=3 or len(size)!=3:raise ValueError('Three coordinates and three box dimensions required')
    engine=Vina(sf_name='vina',cpu=int(settings.get('cpu',4)),seed=int(settings.get('seed',20261027)))
    engine.set_receptor(str(receptor));engine.set_ligand_from_file(str(out/'ligand.pdbqt'));engine.compute_vina_maps(center=center,box_size=size)
    poses=int(settings.get('poses',20));exhaust=int(settings.get('exhaustiveness',32))
    if not 1<=poses<=100 or not 1<=exhaust<=512:raise ValueError('Pose count 1–100; exhaustiveness 1–512')
    engine.dock(exhaustiveness=exhaust,n_poses=poses);engine.write_poses(str(out/'poses.pdbqt'),n_poses=poses,energy_range=10,overwrite=False)
    energies=engine.energies(n_poses=poses,energy_range=10).tolist()
    # Meeko reconstructs the chemical molecule and hydrogens; avoid guessing bonds from PDBQT distances.
    from meeko import PDBQTMolecule,RDKitMolCreate
    pmol=PDBQTMolecule.from_file(str(out/'poses.pdbqt'),skip_typing=True)
    sdf_text,failures=RDKitMolCreate.write_sd_string(pmol)
    if failures:raise ValueError('Pose chemical reconstruction failed: '+str(failures))
    (out/'poses.sdf').write_text(sdf_text)
    return {'scores_kcal_mol':energies,'poses_sdf':str(out/'poses.sdf'),'settings':settings,
        'interpretation':'Vina pose ranking score; not a binding Gibbs free energy or experimental affinity.'}


def receptor_pdbqt(settings,out):
    """Use Meeko's template-aware receptor preparation, not file-extension conversion."""
    p=source(settings['structure'])
    import importlib.util
    spec=importlib.util.find_spec('meeko.cli.mk_prepare_receptor')
    if not spec:raise ValueError('Meeko receptor preparation CLI is not installed')
    run([sys.executable,'-m','meeko.cli.mk_prepare_receptor','--read_pdb',p,'-o','receptor','-p'],out)
    q=out/'receptor.pdbqt'
    if not q.is_file():raise ValueError('Meeko did not produce receptor.pdbqt; inspect unresolved residue/chemistry errors')
    return {'receptor':str(q),'retention_policy':'Meeko templates determine supported receptor residues; review retained cofactors/metals explicitly before docking.'}


def select_pose(settings,out):
    from rdkit import Chem
    supplier=Chem.SDMolSupplier(str(source(settings['ligand'])),removeHs=False);index=int(settings.get('pose_index',1))-1
    if not 0<=index<len(supplier):raise ValueError('Pose index is outside the SDF record range')
    molecule=supplier[index]
    if molecule is None:raise ValueError('Selected SDF pose is chemically unreadable')
    molecule=Chem.AddHs(molecule,addCoords=True)
    with Chem.SDWriter(str(out/'selected_pose.sdf')) as writer:writer.write(molecule)
    return {'ligand_sdf':str(out/'selected_pose.sdf'),'selected_pose_one_based':index+1,'total_poses':len(supplier),
        'next':'Inspect the selected chemical pose, then use the GAFF2 parameterization operation; its ligand.pdb retains these coordinates.'}


def assemble_complex(settings,out):
    import numpy as np
    from scipy.spatial import cKDTree
    rec=atoms(settings['structure']);lig=atoms(settings['ligand'])
    if len({a['resname'] for a in lig})!=1:raise ValueError('Provide one selected parameterized ligand PDB, not a whole multicomponent complex')
    chain=next((c for c in 'LXYZ123456789' if c not in {a['chain'] for a in rec}),None)
    if chain is None:raise ValueError('No available ligand chain ID in the PDB output')
    heavy=lambda group:np.array([a['xyz'] for a in group if a['element']!='H' and not a['name'].startswith('H')])
    distances=cKDTree(heavy(rec)).query(heavy(lig))[0];minimum=float(min(distances))
    if minimum<.8:raise ValueError(f'Ligand overlaps the receptor ({minimum:.3f} A); verify coordinate frames/pose correspondence')
    # Retain chain boundaries and reviewed covalent annotations. Dropping TER,
    # LINK or SSBOND here can change the later topology despite unchanged XYZ.
    lines=[]
    for line in source(settings['structure']).read_text().splitlines():
        if line.startswith('ENDMDL'):break
        if line.startswith(('MODEL','END','MASTER','CONECT')):continue
        if line.startswith(('ATOM  ','HETATM')) and line[16:17] not in (' ','A',''):continue
        lines.append(line)
    if not lines or not lines[-1].startswith('TER'):lines.append('TER')
    serial=max(int(a['line'][6:11]) for a in rec)
    if serial+len(lig)>99999:raise ValueError('Complex exceeds PDB serial capacity; use a separately validated mmCIF assembly workflow')
    for i,a in enumerate(lig,serial+1):lines.append(a['line'][:6]+f'{i:5d}'+a['line'][11:21]+chain+f'{1:4d}'+a['line'][26:])
    # Receptor connectivity still refers to its original serial numbers.
    connections=[line for line in source(settings['structure']).read_text().splitlines() if line.startswith('CONECT')]
    target=out/'complex.pdb';target.write_text('\n'.join(lines)+'\nTER\nEND\n')
    if connections:target.write_text('\n'.join(lines)+'\nTER\n'+'\n'.join(connections)+'\nEND\n')
    return {'structure':str(target),'receptor_atoms':len(rec),'ligand_atoms':len(lig),'ligand_chain':chain,
        'closest_heavy_atom_distance_A':minimum,'covalent_ligand':False,
        'note':'Noncovalent coordinate assembly only; retain ligand parameters and review the docking pose before membrane packing.'}


def _leap_quote(path):
    text=str(path)
    if any(x in text for x in ('"','\n','\r')):raise ValueError('Path is not supported by LEaP quoting')
    return '"'+text+'"'


def amber_build(settings,out):
    home,env=amber_env(settings);p=source(settings['structure']);input_structure=p;input_atoms=atoms(p)
    if any(a['resname'] in ('DUM','MEM') for a in input_atoms):raise ValueError('Remove visualization DUM membrane markers before parameterization')
    seen=set()
    for atom in input_atoms:
        key=(atom['residue_group'],atom['name'])
        if key in seen:raise ValueError('Duplicate atom names within a residue: '+str(key)+'. Restore unique names from the matching topology/chemical atom map before reloading through LEaP')
        seen.add(key)
    groups_for_map={};atom_lookup={}
    for atom in input_atoms:
        groups_for_map.setdefault(atom['residue_group'],atom)
        key=(atom['chain'].strip() or '_',atom['resid']+atom['icode'].strip(),atom['name'])
        atom_lookup.setdefault(key,[]).append(atom['residue_group']+1)
    (out/'residue_index_map.tsv').write_text('LEaP_index\tPDB_chain\tPDB_resid\tPDB_icode\tresname\n'+''.join(f"{i+1}\t{a['chain'].strip() or '_'}\t{a['resid']}\t{a['icode'].strip()}\t{a['resname']}\n" for i,a in groups_for_map.items()))
    bond_commands=settings.get('bond_commands','')
    for line in settings.get('pdb_bonds','').splitlines():
        if not line.strip():continue
        tokens=line.split()
        if len(tokens)!=2:raise ValueError('PDB bond syntax: A:465:ND2 G:1:C1; one bond per line')
        endpoints=[]
        for token in tokens:
            fields=tuple(token.split(':'))
            if len(fields)!=3 or len(atom_lookup.get(fields,[]))!=1:raise ValueError('PDB bond atom is absent or ambiguous: '+token)
            endpoints.append('SYS.'+str(atom_lookup[fields][0])+'.'+fields[2])
        bond_commands+='\nbond '+' '.join(endpoints)
    shutil.copyfile(p,out/'input.pdb')
    glycan_groups={a['residue_group'] for a in input_atoms if a['resname'] not in PROTEIN|LIPIDS and re.fullmatch(r'[0-9A-Za-z][A-Z][AB]',a['resname'])}
    if glycan_groups:
        if not settings.get('glycam'):raise ValueError('GLYCAM residue names detected; enable GLYCAM06j and specify glycosidic bonds')
        bonds=bond_commands
        missing=[i+1 for i in sorted(glycan_groups) if not re.search(r'\bSYS\.'+str(i+1)+r'\.',bonds)]
        if missing:raise ValueError('Explicit glycosidic connections are missing for LEaP residue indices: '+str(missing))
        # Free GLYCAM templates carry automatic head/tail connectors. Split the
        # units before loadpdb so reviewed bond commands are the sole links.
        # Preserve protein chain boundaries from input TER records rather than
        # deriving them from connected glycan molecules in a topology writer.
        groups={}
        for atom in input_atoms:groups.setdefault(atom['residue_group'],[]).append(atom)
        clean=[];last_group=None
        for gi,group in groups.items():
            before=groups[last_group] if last_group is not None else None
            boundary=before is not None and (gi in glycan_groups or last_group in glycan_groups or
                group[0]['chain']!=before[0]['chain'] or group[0]['segment']!=before[0]['segment'] or any(a['name']=='OXT' for a in before))
            if boundary and clean and clean[-1]!='TER':clean.append('TER')
            clean.extend(a['line'] for a in group);last_group=gi
        (out/'input.pdb').write_text('\n'.join(clean)+'\nTER\nEND\n')
    commands=['source leaprc.protein.ff14SB','source leaprc.lipid21','source leaprc.water.tip3p']
    if settings.get('glycam'):commands.append('source leaprc.GLYCAM_06j-1')
    commands.append('source leaprc.gaff2')
    for path in settings.get('parameter_files',[]):
        p=source(path);name=p.suffix.lower()
        if name in ('.frcmod','.dat'):commands.append('loadamberparams '+_leap_quote(p))
        elif name in ('.lib','.off'):commands.append('loadoff '+_leap_quote(p))
        elif name in ('.prepi','.prep'):commands.append('loadamberprep '+_leap_quote(p))
        else:raise ValueError('Parameter files must be frcmod/dat, lib/off or prepi/prep')
    commands.append('SYS = loadpdb input.pdb')
    # Explicit covalent bonds (including glycosylation and disulfides) are reviewed inputs.
    for text in bond_commands.splitlines():
        if not text.strip():continue
        if not re.fullmatch(r'bond SYS\.\d+\.[A-Za-z0-9]+ SYS\.\d+\.[A-Za-z0-9]+',text.strip()):raise ValueError('Bond syntax: bond SYS.1.SG SYS.20.SG (LEaP unit residue indices)')
        commands.append(text.strip())
    box_value=settings.get('box_A')
    if not box_value:
        crystal=next((line for line in input_structure.read_text().splitlines() if line.startswith('CRYST1')),None)
        if crystal:box_value=[float(crystal[k:k+9]) for k in (6,15,24)]
    if box_value:
        box=[finite(v,'Box length A',1,10000) for v in box_value]
        if len(box)!=3:raise ValueError('Three orthorhombic box lengths required')
        commands.append('set SYS box { '+' '.join(map(str,box))+' }')
    commands+=['check SYS','saveamberparm SYS system.prmtop system.inpcrd','savepdb SYS parameterized.pdb','quit']
    (out/'system.leap').write_text('\n'.join(commands)+'\n');run([home/'bin/tleap','-f','system.leap'],out,env)
    for name in ('system.prmtop','system.inpcrd'):
        if not (out/name).is_file() or (out/name).stat().st_size==0:raise ValueError('LEaP failed to build a complete topology: inspect unknown atoms/residues and covalent bonds')
    import parmed as pmd
    parm=pmd.load_file(str(out/'system.prmtop'),str(out/'system.inpcrd'))
    import numpy as np
    from scipy.spatial import cKDTree
    original_heavy=np.array([a['xyz'] for a in input_atoms if a['element']!='H' and not a['name'].startswith('H')])
    coordinates=parm.coordinates
    final_heavy=np.array([coordinates[a.idx] for a in parm.atoms if a.atomic_number>1])
    if len(original_heavy)!=len(final_heavy):raise ValueError('LEaP added or removed heavy atoms; repair and inspect the input explicitly before accepting this assembly')
    # LEaP translates a periodic unit into its primary box on saveamberparm.
    # Accept one documented rigid translation, while rejecting internal changes.
    translation=final_heavy.mean(0)-original_heavy.mean(0)
    distances,indices=cKDTree(final_heavy-translation).query(original_heavy)
    if max(distances)>.002 or len(set(indices))!=len(original_heavy):raise ValueError('LEaP heavy-atom coordinate correspondence changed')
    converted=convert_amber({'topology':str(out/'system.prmtop'),'coordinates':str(out/'system.inpcrd')},out)
    return {'forcefields':{'protein':'ff14SB','lipids':'Lipid21','glycans':'GLYCAM06j' if settings.get('glycam') else None,'ligand':'GAFF2 / input AM1-BCC parameters','water':'TIP3P'},
        'input_atoms':len(input_atoms),'parameterized_atoms':len(parm.atoms),'hydrogen_count_change':len(parm.atoms)-len(input_atoms),
        'heavy_atom_coordinates_preserved_up_to_global_translation':True,'parameterization_translation_A':translation.tolist(),**converted}


def convert_amber(settings,out):
    # Import the isolated adapter without monkey-patching other client processes.
    import importlib.util
    path=Path(__file__).with_name('amber_gromacs_pairs.py')
    from parmed.gromacs.gromacstop import GromacsTopologyFile
    previous_writer=GromacsTopologyFile._write_molecule
    try:
        spec=importlib.util.spec_from_file_location('czy_amber_pairs_worker',path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        module.convert(source(settings['topology']),source(settings['coordinates']),out/'system')
    finally:GromacsTopologyFile._write_molecule=staticmethod(previous_writer)
    report=json.loads((out/'system_conversion.json').read_text())
    report['scientific_validation']='Parameter transfer only; energy/force comparison and system QC still required before scientific use'
    return report


def _restraint_topology(text):
    """Add restrained local atoms to each molecule in a preprocessed GMX topology."""
    if re.search(r'^\s*#\s*(include|if|define)',text,re.M):raise ValueError('Use a preprocessed GROMACS topology (grompp -pp) to avoid silently changing existing conditionals/includes')
    if re.search(r'^\s*\[\s*position_restraints\s*\]',text,re.M):raise ValueError('Existing position restraints detected; supply the unrestrained preprocessed topology')
    chunks=re.split(r'(?=^\s*\[\s*moleculetype\s*\])',text,flags=re.M);counts={'solute':0,'lipid_head':0};result=[chunks[0]]
    for chunk in chunks[1:]:
        tail=re.search(r'^\s*\[\s*(?:system|molecules)\s*\]',chunk,re.M)
        body=chunk[:tail.start()] if tail else chunk;ending=chunk[tail.start():] if tail else ''
        section='';solute=[];heads=[]
        for line in body.splitlines():
            match=re.match(r'\s*\[\s*(\w+)\s*\]',line)
            if match:section=match.group(1);continue
            values=line.split(';',1)[0].split()
            if section=='atoms' and len(values)>=8:
                idx,rn,an=int(values[0]),values[3],values[4];mass=float(values[7])
                if rn in PROTEIN and mass>2:solute.append(idx)
                elif rn in LIPIDS and ((rn in ('CHL','CHL1') and an.startswith('O')) or an.startswith('P')):heads.append(idx)
        extra=['\n#ifdef CZY_RESTRAINTS','[ position_restraints ]']
        extra.extend(f'{i} 1 CZY_SOLU_FC CZY_SOLU_FC CZY_SOLU_FC' for i in solute)
        extra.extend(f'{i} 1 0 0 CZY_HEAD_FC' for i in heads);extra+=['#endif','']
        counts['solute']+=len(solute);counts['lipid_head']+=len(heads)
        result.append(body+('\n'.join(extra) if solute or heads else '')+ending)
    if not counts['lipid_head']:raise ValueError('Identifiable membrane head groups must be present for this membrane protocol')
    return ''.join(result),counts


def protocol(settings,out):
    top=source(settings['topology']);gro=source(settings['coordinates']);gmx=source(settings['gmx'])
    text=top.read_text();shutil.copyfile(gro,out/'start.gro')
    if re.search(r'^\s*#\s*(include|if|define)',text,re.M):
        preflight=out/'topology_preflight.mdp'
        preflight.write_text('integrator = steep\nnsteps = 0\ncutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\nrvdw = 1.0\npbc = xyz\nconstraints = h-bonds\n')
        run([gmx,'grompp','-f',preflight,'-c',out/'start.gro','-p',top,'-pp',out/'preprocessed.top','-o',out/'topology_preflight.tpr','-po',out/'topology_preflight_mdout.mdp'],top.parent,record_directory=out)
        text=(out/'preprocessed.top').read_text()
    restrained,counts=_restraint_topology(text);(out/'system.top').write_text(restrained)
    stages=settings.get('stages',DEFAULT_STAGES);temperature=finite(settings.get('temperature',310),'Temperature K',1,600);pressure=finite(settings.get('pressure',1),'Pressure bar',.01,100)
    seed=int(settings.get('seed',20261027));cpu=int(settings.get('cpu',4));commands=[]
    common='cutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\nvdwtype = Cut-off\nvdw-modifier = Potential-shift\nrvdw = 1.0\nDispCorr = EnerPres\npbc = xyz\nconstraints = h-bonds\nconstraint-algorithm = lincs\nnstlist = 20\n'
    restraint_flags=lambda fc,head:'-DCZY_RESTRAINTS '+(f'-DCZY_SOLU_FC={fc} ' if counts['solute'] else '')+f'-DCZY_HEAD_FC={head}'
    em=common+'integrator = steep\nnsteps = 50000\nemtol = 1000\nemstep = 0.001\ndefine = '+restraint_flags(4000,1000)+'\n'
    (out/'em.mdp').write_text(em)
    commands.extend([[str(gmx),'grompp','-f','em.mdp','-c','start.gro','-r','start.gro','-p','system.top','-o','em.tpr'],[str(gmx),'mdrun','-deffnm','em','-ntmpi','1','-ntomp',str(cpu),'-pme','cpu','-nb','gpu' if settings.get('gpu') else 'cpu']])
    prev='em';validated=[]
    if not stages:raise ValueError('At least one dynamics stage is required')
    for i,row in enumerate(stages):
        if len(row)!=6:raise ValueError('Each stage requires name, ps, dt, solute FC, lipid-head FC and barostat')
        name,ps,dt,fc,head,barostat=row
        if not re.fullmatch('[A-Za-z][A-Za-z0-9_]*',str(name)) or name=='em' or any(s[0]==name for s in validated):raise ValueError('Stage names must be unique safe file names')
        ps=finite(ps,'Stage duration ps',.001,1e9);dt=finite(dt,'Time step ps',.0001,.002);fc=finite(fc,'Solute restraint',0,100000);head=finite(head,'Head restraint',0,100000)
        steps=round(ps/dt)
        if abs(steps*dt-ps)>1e-6:raise ValueError('Stage duration must be an integer number of time steps')
        if barostat not in ('no','C-rescale','Parrinello-Rahman'):raise ValueError('Supported barostats: no, C-rescale, Parrinello-Rahman')
        mdp=common+f'integrator = md\ndt = {dt}\nnsteps = {steps}\ntcoupl = V-rescale\ntc-grps = System\ntau-t = 1.0\nref-t = {temperature}\n'
        mdp+=f'continuation = {"no" if i==0 else "yes"}\ngen-vel = {"yes" if i==0 else "no"}\n'
        if i==0:mdp+=f'gen-temp = {temperature}\ngen-seed = {seed}\n'
        mdp+=f'pcoupl = {barostat}\n'
        if barostat!='no':mdp+=f'pcoupltype = semiisotropic\nref-p = {pressure} {pressure}\ntau-p = 5.0\ncompressibility = 4.5e-5 4.5e-5\nrefcoord-scaling = com\n'
        mdp+='define = '+restraint_flags(fc,head)+f'\nnstxout-compressed = {max(1,round(1/dt))}\nnstenergy = {max(1,round(1/dt))}\nnstlog = {max(1,round(1/dt))}\n'
        (out/(name+'.mdp')).write_text(mdp)
        cmd=[str(gmx),'grompp','-f',name+'.mdp','-c',prev+'.gro','-r','start.gro','-p','system.top','-o',name+'.tpr']
        if i>0:cmd+=['-t',prev+'.cpt']
        commands.extend([cmd,[str(gmx),'mdrun','-deffnm',name,'-ntmpi','1','-ntomp',str(cpu),'-pme','cpu','-nb','gpu' if settings.get('gpu') else 'cpu']]);prev=name;validated.append([name,ps,dt,fc,head,barostat])
    if any(v[3] or v[4] for v in validated[-1:]):raise ValueError('The final production stage must release all position restraints')
    save(out/'protocol.json',{'temperature_K':temperature,'pressure_bar':pressure,'stages':validated,'commands':commands,'restraint_atoms_per_unique_molecule':counts,
        'note':'Suggested starting schedule. Duration does not prove equilibration; inspect temperature, pressure, density, area per lipid, thickness and protein/ligand stability.'})
    import shlex
    (out/'run_protocol.sh').write_text('#!/usr/bin/env bash\nset -euo pipefail\ncd -- '+shlex.quote(str(out))+'\n'+ '\n'.join(shlex.join(c) for c in commands)+'\n')
    if settings.get('execute'):
        for cmd in commands:
            run(cmd,out)
            if 'mdrun' in cmd:
                name=cmd[cmd.index('-deffnm')+1];log=(out/(name+'.log')).read_text(errors='replace')
                if 'LINCS WARNING' in log or 'Fatal error' in log:raise ValueError(f'{name}: numerical instability; protocol stopped')
                if name=='em' and 'converged to Fmax' not in log:raise ValueError('EM did not reach its force target; equilibration was not started')
    return {'protocol':str(out/'protocol.json'),'script':str(out/'run_protocol.sh'),'executed':bool(settings.get('execute')),'restraint_counts':counts}


def _bilayer_center(aa,path):
    import numpy as np
    heads=[a for a in aa if a['resname'] in LIPIDS and a['name'].startswith('P')]
    if len(heads)<4:heads=[a for a in aa if a['resname'] in ('CHL','CHL1') and a['name'].startswith('O')]
    if len(heads)<4:raise ValueError('At least four lipid-head markers are required to infer the bilayer center')
    zz=np.array([a['xyz'][2] for a in heads]);box_z=None;origin=None
    for line in source(path).read_text().splitlines():
        if line.startswith('CRYST1'):box_z=float(line[24:33]);break
    if box_z and np.ptp(zz)>box_z/2:
        ordered=np.sort(zz%box_z);gaps=np.diff(np.r_[ordered,ordered[0]+box_z]);origin=float(ordered[(int(np.argmax(gaps))+1)%len(ordered)])
        zz=origin+(zz-origin)%box_z
    means=np.percentile(zz,[25,75])
    for _ in range(30):
        labels=abs(zz-means[1])<abs(zz-means[0])
        if not labels.any() or labels.all():raise ValueError('Two distinct lipid-head layers could not be identified')
        new=np.array([zz[~labels].mean(),zz[labels].mean()])
        if np.max(abs(new-means))<1e-6:break
        means=new
    if means[1]-means[0]<10:raise ValueError('Lipid-head layers are separated by less than 10 A; inspect structure/orientation')
    return {'center_Z_A':float(means.mean()),'phosphate_layer_means_Z_A':means.tolist(),'periodic_origin_Z_A':origin,'box_Z_A':box_z,
        'method':'Two clusters of lipid phosphate Z coordinates; independent of OPM/PPM positioning'}


def projection(settings,out):
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    aa=atoms(settings['structure']);zmin=finite(settings.get('zmin',-16.2),'Lower plane');zmax=finite(settings.get('zmax',16.2),'Upper plane')
    if zmin>=zmax:raise ValueError('Lower plane must lie below upper plane')
    inferred=_bilayer_center(aa,settings['structure']) if settings.get('infer_center') else None
    names=set(settings.get('ligand_names','LIG,GSH').replace(' ',',').split(','));groups={}
    for a in aa:
        rn,an=a['resname'],a['name']
        if rn in PROTEIN and an=='CA':group='Protein C-alpha'
        elif rn in names and a['element']!='H' and not an.startswith('H'):group='Ligand'
        elif rn in LIPIDS and (an.startswith('P') or rn in ('CHL','CHL1') and an.startswith('O')):group={'PC':'POPC','PE':'POPE','PS':'POPS','SPM':'PSM','CHL':'Cholesterol','CHL1':'Cholesterol'}.get(rn,rn)
        else:continue
        xyz=list(a['xyz'])
        if inferred:
            if inferred['periodic_origin_Z_A'] is not None:xyz[2]=inferred['periodic_origin_Z_A']+(xyz[2]-inferred['periodic_origin_Z_A'])%inferred['box_Z_A']
            xyz[2]-=inferred['center_Z_A']
        groups.setdefault(group,[]).append(xyz)
    if not groups:raise ValueError('No protein C-alpha, named ligand or membrane head atoms found')
    fig,axes=plt.subplots(1,2,figsize=(12,8),sharey=True);colors={'Protein C-alpha':'#345975','Ligand':'#d64040','POPC':'#36a2a8','POPE':'#df9b31','POPS':'#bb668a','PSM':'#6b65b4','Cholesterol':'#7e9851'}
    size=finite(settings.get('point_size',5),'Point size',.1,100);alpha=finite(settings.get('alpha',.7),'Alpha',.05,1)
    if inferred:width=zmax-zmin;zmin,zmax=-width/2,width/2
    elif any(name in groups for name in ('POPC','POPE','POPS','PSM','Cholesterol')):
        head_z=[v[2] for key,values in groups.items() if key not in ('Protein C-alpha','Ligand') for v in values]
        if head_z and not min(head_z)<(zmin+zmax)/2<max(head_z):raise ValueError('The specified membrane center lies outside all lipid-head coordinates. Enable lipid-head center inference for a translated trajectory snapshot, or enter matching plane Z coordinates')
    for ax,axis in zip(axes,(0,1)):
        ax.axhspan(zmin,zmax,color='#dbe7ee',alpha=.5,label='Specified core width' if inferred else 'Specified OPM core boundaries');ax.axhline((zmin+zmax)/2,color='#61717b',ls='--',lw=.8)
        for name,xyz in groups.items():
            arr=np.asarray(xyz);ax.scatter(arr[:,axis],arr[:,2],s=size*(3 if name=='Ligand' else 1),alpha=alpha,label=name,color=colors.get(name))
        ax.set_xlabel('XY'[axis]+' (angstrom)');ax.set_aspect('equal',adjustable='box');ax.grid(alpha=.2)
        if settings.get('horizontal_limits'):ax.set_xlim(*settings['horizontal_limits'])
        if settings.get('z_limits'):ax.set_ylim(*settings['z_limits'])
    axes[0].set_ylabel('Z relative to inferred bilayer center (angstrom)' if inferred else 'Z (angstrom)');axes[1].legend(loc='upper left',bbox_to_anchor=(1.02,1),frameon=False)
    fig.suptitle(settings.get('title','Membrane orientation check — XZ and YZ projections'));fig.tight_layout()
    dpi=int(settings.get('dpi',200))
    if not 72<=dpi<=1200:raise ValueError('DPI must be 72–1200')
    for suffix in ('png','pdf','svg'):fig.savefig(out/('membrane_projection.'+suffix),dpi=dpi,bbox_inches='tight')
    plt.close(fig)
    return {'plots':[str(out/('membrane_projection.'+s)) for s in ('png','pdf','svg')],'equal_coordinate_scale':True,'group_counts':{k:len(v) for k,v in groups.items()},'inferred_center':inferred,'settings':settings}


def membrane_qc(settings,out):
    import numpy as np
    from scipy.spatial import cKDTree
    aa=atoms(settings['structure']);lower=finite(settings.get('zmin',-16.2),'Lower boundary');upper=finite(settings.get('zmax',16.2),'Upper boundary')
    if lower>=upper:raise ValueError('Lower boundary must lie below upper boundary')
    inferred=_bilayer_center(aa,settings['structure']) if settings.get('infer_center',True) else None
    center=inferred['center_Z_A'] if inferred else (lower+upper)/2
    if inferred:width=upper-lower;lower,upper=center-width/2,center+width/2
    counts={'upper':{},'lower':{}};head_z={'upper':[],'lower':[]};core_waters=[];water_total=0;protein=[];lipid=[]
    names={'PC':'POPC','PE':'POPE','PS':'POPS','SPM':'PSM','CHL':'Cholesterol','CHL1':'Cholesterol'}
    for atom in aa:
        rn,an,z=atom['resname'],atom['name'],atom['xyz'][2]
        if inferred and inferred['periodic_origin_Z_A'] is not None:z=inferred['periodic_origin_Z_A']+(z-inferred['periodic_origin_Z_A'])%inferred['box_Z_A']
        if rn in LIPIDS:
            if atom['element']!='H' and not an.startswith('H'):lipid.append(atom['xyz'])
            if an.startswith('P') or rn in ('CHL','CHL1') and an.startswith('O'):
                side='upper' if z>center else 'lower';name=names.get(rn,rn);counts[side][name]=counts[side].get(name,0)+1;head_z[side].append(z)
        elif rn in PROTEIN and atom['element']!='H' and not an.startswith('H'):protein.append(atom['xyz'])
        elif rn in ('HOH','WAT','SOL','TIP3','TIP3P') and an in ('O','OW','OH2'):
            water_total+=1
            if lower<z<upper:core_waters.append(atom['xyz'])
    if not all(head_z.values()):raise ValueError('Both membrane leaflets must contain identifiable phosphate/sterol head atoms')
    contact=None
    if protein and lipid:contact=float(cKDTree(np.array(protein)).query(np.array(lipid))[0].min())
    return {'scope':'Single snapshot geometry; not proof of membrane equilibration','head_markers_per_leaflet':counts,
        'molecule_count_mol_percent':{side:{key:100*n/sum(values.values()) for key,n in values.items()} for side,values in counts.items()},
        'median_head_to_head_thickness_A':float(np.median(head_z['upper'])-np.median(head_z['lower'])),
        'closest_protein_lipid_heavy_atom_distance_A':contact,'water_oxygens_in_specified_core':len(core_waters) if water_total else None,'water_oxygens_total':water_total,'inferred_center':inferred,
        'interpretation':['Water in channels/cavities can be physical; inspect its location before treating it as leakage.',
            'Sterol oxygen and phosphate have different mean heights; this combined marker statistic is not a pure phosphate bilayer thickness.',
            'Ring threading, lipid-tail order and area-per-lipid convergence require additional topology/trajectory analysis.']}


def review_packing(settings,out):
    """Review a real Memgen packing seed before an explicitly separate EM.

    An imperfect rigid packing can be usable, but it is never labeled converged
    or equilibrated. Severe overlaps or detected ring threading block export.
    """
    import numpy as np
    from scipy.spatial import cKDTree
    aa=atoms(settings['structure']);pack=source(settings['packing_input']).read_text();boxes=[];expected={'upper':{},'lower':{}}
    for filename,block in re.findall(r'^structure\s+(\S+)\s*\n(.*?)^end structure',pack,re.M|re.S):
        match=re.search(r'inside box\s+([\d.eE+\- ]+)',block)
        if not match:continue
        bounds=list(map(float,match.group(1).split()))
        if len(bounds)!=6:continue
        boxes.append(bounds);name=Path(filename).stem.upper()
        if name in ('POPC','POPE','POPS','PSM','CHL1'):
            n=int(re.search(r'number\s+(\d+)',block).group(1));side='lower' if bounds[5]<=0 else 'upper'
            expected[side][name]=expected[side].get(name,0)+n
    if not boxes:raise ValueError('Packing input has no orthorhombic inside-box restraints')
    low=np.min(np.array(boxes)[:,:3],axis=0);high=np.max(np.array(boxes)[:,3:],axis=0);length=high-low
    if np.any(length<=0):raise ValueError('Invalid packing box')
    groups={};lipid_segments={a['segment'] for a in aa if a['resname'] in LIPIDS}
    for a in aa:
        owner=('lipid',a['segment']) if a['segment'] in lipid_segments else ('residue',a['residue_group'])
        groups.setdefault(owner,[]).append(a)
    actual={'upper':{},'lower':{}};segments=[];owners=[];lipid_groups=set();heavy=[];heavy_owner=[]
    for gi,group in groups.items():
        rn=group[0]['resname']
        if gi[0]=='lipid':
            lipid_groups.add(gi);heads=[a for a in group if a['name'].startswith('P') or a['resname'] in ('CHL','CHL1') and a['name'].startswith('O')]
            if len(heads)!=1:raise ValueError('Expected one phosphate/sterol oxygen marker per raw Memgen lipid molecule')
            rn={'PC':'POPC','PE':'POPE','PS':'POPS','SPM':'PSM','CHL':'CHL1'}.get(heads[0]['resname'],heads[0]['resname'])
            side='upper' if heads[0]['xyz'][2]>0 else 'lower';actual[side][rn]=actual[side].get(rn,0)+1
            carbon=np.array([a['xyz'] for a in group if a['name'].startswith('C')])
            if len(carbon):
                for i,j in cKDTree(carbon).query_pairs(1.7):
                    if np.linalg.norm(carbon[i]-carbon[j])>1.1:segments.append([carbon[i],carbon[j]]);owners.append(gi)
        for a in group:
            if a['element']!='H' and not a['name'].startswith('H'):heavy.append(a['xyz']);heavy_owner.append(gi)
    if actual!=expected:raise ValueError('Packed leaflet molecule counts differ from the input: '+str({'expected':expected,'observed':actual}))
    coords=(np.array(heavy)-low)%length;tree=cKDTree(coords,boxsize=length);clashes=[];threshold=finite(settings.get('min_heavy_distance',1.2),'Severe overlap threshold A',.8,2)
    for i,j in tree.query_pairs(threshold):
        a,b=heavy_owner[i],heavy_owner[j]
        if a!=b and (a in lipid_groups or b in lipid_groups):
            delta=coords[i]-coords[j];delta-=length*np.round(delta/length);clashes.append({'residue_groups':[a,b],'distance_A':float(np.linalg.norm(delta))})
    ring_templates={'PHE':[['CG','CD1','CE1','CZ','CE2','CD2']],'TYR':[['CG','CD1','CE1','CZ','CE2','CD2']],
        'TRP':[['CG','CD1','NE1','CE2','CD2'],['CD2','CE2','CZ2','CH2','CZ3','CE3']],
        'HIS':[['CG','ND1','CE1','NE2','CD2']],'HID':[['CG','ND1','CE1','NE2','CD2']],
        'HIE':[['CG','ND1','CE1','NE2','CD2']],'HIP':[['CG','ND1','CE1','NE2','CD2']],
        'NAG':[['C1','C2','C3','C4','C5','O5']],'0YB':[['C1','C2','C3','C4','C5','O5']],'4YB':[['C1','C2','C3','C4','C5','O5']],
        'CHL1':[['C1','C2','C3','C4','C5','C10'],['C5','C6','C7','C8','C9','C10'],['C8','C9','C11','C12','C13','C14'],['C13','C14','C15','C16','C17']]}
    ring_templates['CHL']=ring_templates['CHL1']
    def crosses(p,q,a,b,c):
        direction=q-p;e1=b-a;e2=c-a;h=np.cross(direction,e2);det=np.dot(e1,h)
        if abs(det)<1e-8:return False
        s=p-a;u=np.dot(s,h)/det
        if not 0<=u<=1:return False
        v=np.dot(direction,np.cross(s,e1))/det
        return v>=0 and u+v<=1 and 0<np.dot(e2,np.cross(s,e1))/det<1
    piercing=set();rings=0
    if segments:
        segments=np.array(segments);mid=segments.mean(1);stree=cKDTree((mid-low)%length,boxsize=length)
        for gi,group in groups.items():
            byname={a['name']:np.array(a['xyz']) for a in group}
            for names in ring_templates.get(group[0]['resname'],[]):
                if not all(n in byname for n in names):continue
                rings+=1;ring=np.array([byname[n] for n in names]);center=ring.mean(0)
                radius=float(np.max(np.linalg.norm(ring-center,axis=1)))+1
                for j in stree.query_ball_point((center-low)%length,radius):
                    if owners[j]==gi:continue
                    delta=mid[j]-center;delta-=length*np.round(delta/length);local=segments[j]-mid[j]+center+delta
                    if any(crosses(*local,center,ring[k],ring[(k+1)%len(ring)]) for k in range(len(ring))):piercing.add(owners[j])
    report={'stage':'initial_seed_requires_EM','strict_PACKMOL_convergence_asserted':False,'leaflet_counts':actual,
        'periodic_box_low_A':low.tolist(),'periodic_box_high_A':high.tolist(),'severe_overlap_threshold_A':threshold,
        'severe_lipid_contact_count':len(clashes),'severe_contacts_first_20':clashes[:20],'rings_checked':rings,
        'C_C_segments_checked':len(segments),'ring_piercing_lipid_groups':sorted(piercing),
        'limitations':['Ring screening uses the listed standard protein/glycan/sterol ring templates and C-C segments inferred from geometry; inspect unsupported ring chemistry separately.',
            'This is an initial geometry review. EM convergence and subsequent membrane equilibration remain mandatory.']}
    save(out/'packing_review.json',report)
    if clashes or piercing:raise ValueError('Initial packing failed overlap/ring checks. Repack; see packing_review.json. No MD-ready structure was exported')
    home,env=amber_env(settings);shutil.copyfile(source(settings['structure']),out/'packing_raw.pdb')
    if any(a['resname'] in ('PC','PE','PS','SPM') for a in aa):
        shutil.copyfile(out/'packing_raw.pdb',out/'reviewed_initial_amber.pdb')
        report.update(structure=str(out/'reviewed_initial_amber.pdb'),next='Naming was already AMBER. Assemble force fields and run EM; this review does not assert PACKMOL or membrane equilibration convergence.')
        return report
    csv=next(home.glob('lib/python*/site-packages/packmol_memgen/lib/charmmlipid2amber/charmmlipid2amber.csv'),None)
    if csv is None:raise ValueError('AmberTools lipid-name conversion table is not installed')
    script=out/'convert_lipid_names.py';script.write_text('from packmol_memgen.lib.charmmlipid2amber.charmmlipid2amber import charmmlipid2amber\ncharmmlipid2amber("packing_raw.pdb","reviewed_initial_amber.pdb",'+repr(str(csv))+')\n')
    run([home/'bin/python',script],out,env)
    report.update(structure=str(out/'reviewed_initial_amber.pdb'),next='Load into force-field assembly; run EM before any dynamics. This review does not mark packing or membrane equilibration converged.')
    return report


OPERATIONS={k:v for k,v in locals().copy().items() if k in ('download','inspect_repair','repair','orient','membrane','ligand','dock','receptor_pdbqt','select_pose','assemble_complex','amber_build','convert_amber','protocol','projection','membrane_qc','review_packing')}


def execute(request,output):
    out=Path(output).expanduser().resolve();out.mkdir(parents=True,exist_ok=False)
    save(out/'request.json',request);status={'status':'running','started_at':time.time(),'operation':request['operation'],
        'worker':fingerprint(__file__),'python':sys.executable,'python_version':sys.version};save(out/'status.json',status)
    try:
        settings=request['settings'];inputs=[]
        for key in ('structure','opm','ligand','receptor','topology','coordinates','fasta','packing_input'):
            if settings.get(key):inputs.append(fingerprint(settings[key]))
        for path in settings.get('parameter_files',[]):inputs.append(fingerprint(path))
        save(out/'input_fingerprints.json',inputs)
        result=OPERATIONS[request['operation']](settings,out)
        for before in inputs:
            if fingerprint(before['path'])!=before:raise ValueError('A source input changed during execution; discard this derived result')
        save(out/'result.json',result);status.update(status='completed',finished_at=time.time(),result='result.json');save(out/'status.json',status)
        print(json.dumps(result,ensure_ascii=False,indent=2),flush=True);return result
    except BaseException as exc:
        status.update(status='failed',finished_at=time.time(),error=str(exc));save(out/'status.json',status);traceback.print_exc();raise


def main():
    import signal
    def cancelled(signum,frame):raise InterruptedError('Stopped by user; partial files preserved')
    signal.signal(signal.SIGTERM,cancelled)
    parser=argparse.ArgumentParser();parser.add_argument('--request',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    execute(json.loads(args.request.read_text()),args.output)


if __name__=='__main__':main()
