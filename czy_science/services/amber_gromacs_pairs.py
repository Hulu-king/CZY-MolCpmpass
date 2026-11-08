"""Preserve per-pair AMBER/GLYCAM 1-4 scaling using GROMACS pairs function 2.

ParmEd 4.3.1's default writer rejects mixed Coulomb 1-4 scaling. GROMACS
supports per-pair fudgeQQ and charges via pairs function 2. This adapter only
changes that output section, preserving the original parameter values.
Reference: GROMACS 2026.1 manual, topology interaction table, pairs type 2.
"""
from pathlib import Path
import argparse, io, json, math
import parmed as pmd
from parmed.gromacs.gromacstop import GromacsTopologyFile, _Defaults
from parmed.topologyobjects import DihedralTypeList

original_writer=GromacsTopologyFile._write_molecule
pair_count=0
scale_counts={}
def write_molecule(struct,dest,title,params,writeparams):
    global pair_count
    if struct.adjusts:raise NotImplementedError('Unexpected explicit nonbonded adjustments; inspect before converting')
    scales={}
    struct.update_dihedral_exclusions()
    for dihed in struct.dihedrals:
        if dihed.ignore_end or dihed.improper:continue
        a,b=dihed.atom1,dihed.atom4
        if a in b.bond_partners or a in b.angle_partners:continue
        types=dihed.type if isinstance(dihed.type,DihedralTypeList) else [dihed.type]
        values={(float(t.scee),float(t.scnb)) for t in types if t.scee and t.scnb}
        if len(values)!=1:raise ValueError(('Ambiguous 1-4 scale',values))
        key=tuple(sorted([a.idx+1,b.idx+1]));value=values.pop()
        if key in scales and scales[key]!=value:raise ValueError(('Conflicting pair scales',key))
        scales[key]=value
    buf=io.StringIO();original_writer(struct,buf,title,params,writeparams)
    in_pairs=False;seen=set()
    for line in buf.getvalue().splitlines():
        if line.lstrip().startswith('['):in_pairs=line.strip()=='[ pairs ]'
        if in_pairs and line.strip() and not line.lstrip().startswith((';','[')):
            cols=line.split();i,j=int(cols[0]),int(cols[1]);key=tuple(sorted([i,j]))
            if key in seen:continue
            seen.add(key)
            scee,scnb=scales[key];a,b=struct.atoms[i-1],struct.atoms[j-1]
            sigma=0.5*(a.sigma_14+b.sigma_14)*0.1
            epsilon=math.sqrt(a.epsilon_14*b.epsilon_14)*4.184/scnb
            line=f'{i:7d} {j:7d} 2 {1/scee:.12g} {a.charge:.12g} {b.charge:.12g} {sigma:.12g} {epsilon:.12g}'
            pair_count+=1;sk=f'scee={scee},scnb={scnb}';scale_counts[sk]=scale_counts.get(sk,0)+1
        dest.write(line+'\n')
    if seen!=set(scales):raise ValueError('Pair enumeration mismatch')
GromacsTopologyFile._write_molecule=staticmethod(write_molecule)

def convert(topology,coordinates,prefix,box_nm=None,normalize_roundoff=False):
    global pair_count
    pair_count=0
    scale_counts.clear()
    p=pmd.load_file(str(topology),str(coordinates))
    if any(abs(v)>1e-12 for v in getattr(p,'parm_data',{}).get('LENNARD_JONES_CCOEF',[])):
        raise NotImplementedError('12-6-4 ion terms require a separately validated export; this adapter supports the specified 12-6 AMBER components')
    if box_nm:
        p.box=[v*10 for v in box_nm]+[90,90,90]
        p.coordinates=p.coordinates+50 # Keep isolated validation coordinates inside a large periodic box.
    if p.box is not None:
        p.rediscover_molecules(solute_ions=True,fix_broken=True)
        p.remake_parm()
        if normalize_roundoff:
            # Normalize after molecule reordering, which can reload source
            # Amber arrays. Each complete molecule must have integer charge.
            original_charge=sum(a.charge for a in p.atoms);offset=0;corrections=[]
            for count in p.parm_data['ATOMS_PER_MOLECULE']:
                atoms=p.atoms[offset:offset+count];offset+=count
                charge=sum(a.charge for a in atoms);delta=round(charge)-charge
                if abs(delta)>5e-5:raise ValueError(('Noninteger molecular charge; inspect covalent connections',atoms[0].residue.name,count,charge))
                if abs(delta)>1e-9:atoms[-1].charge+=delta;corrections.append(delta)
            assert offset==len(p.atoms)
            p.remake_parm()
            final_charge=sum(a.charge for a in p.atoms)
            assert abs(final_charge)<1e-6,('Unexpected overall charge',final_charge)
            Path(str(prefix)+'_charge_roundoff.json').write_text(json.dumps({'source_charge_e':original_charge,'final_charge_e':final_charge,'molecules_corrected':len(corrections),'max_single_atom_correction_e':max(map(abs,corrections),default=0),'scope':'Molecular decimal-rounding drift only; applied after canonical molecule ordering.'},indent=2))
        p.save(str(prefix)+'_canonical.prmtop',overwrite=True)
        p.save(str(prefix)+'_canonical.inpcrd',overwrite=True)
    p.defaults=_Defaults(nbfunc=1,comb_rule=2,gen_pairs='no',fudgeLJ=1.0,fudgeQQ=1.0)
    top=GromacsTopologyFile.from_structure(p,copy=False)
    top.write(str(prefix)+'.top',parameters='inline')
    # Molecules were made contiguous above. Preserve that canonical atom order
    # directly, avoiding quadratic list searches for large hydrated systems.
    p.save(str(prefix)+'.gro',overwrite=True,precision=6,combine='all')
    report={'adapter':'GROMACS pairs function 2; exact per-pair Coulomb/LJ scaling','source_topology':str(topology),'source_coordinates':str(coordinates),'atoms':len(p.atoms),'residues':len(p.residues),'total_charge_e':sum(a.charge for a in p.atoms),'written_unique_molecule_pair_entries':pair_count,'pair_scale_counts':scale_counts,'default_gen_pairs':'no','defaults_fudgeQQ':1.0,'defaults_fudgeLJ':1.0}
    Path(str(prefix)+'_conversion.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('topology',type=Path);ap.add_argument('coordinates',type=Path);ap.add_argument('prefix',type=Path);ap.add_argument('--validation-box',action='store_true');ap.add_argument('--normalize-rounded-charge',action='store_true');a=ap.parse_args()
    convert(a.topology,a.coordinates,a.prefix,[20,20,30] if a.validation_box else None,a.normalize_rounded_charge)
