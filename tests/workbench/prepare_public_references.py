"""Small primary-source research fixtures, immutable downloads and explicit provenance."""
import argparse,datetime,hashlib,json,math,sys,urllib.request,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);parser.add_argument('--cache');args=parser.parse_args();out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
catalog=dict(retrieved_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sources=[],systems=[],scope='Selected public reference fixtures. Numerical implementation checks, model error and experimental prediction are separate. No user research assets are modified.')
def write(name,value):
    with (out/name).open('x') as stream:json.dump(value,stream,ensure_ascii=False,indent=2)
def fetch(name,url,licence):
    cached=Path(args.cache)/name if args.cache else None
    if cached and cached.is_file():raw=cached.read_bytes();resolved=url
    else:
        request=urllib.request.Request(url,headers={'User-Agent':'MolCpmpass-public-reference/0.12 (small scientific validation fixtures)'})
        with urllib.request.urlopen(request,timeout=45) as response:raw=response.read(2_000_001);resolved=response.url
    if len(raw)>2_000_000:raise ValueError('Reference unexpectedly large')
    receipt=dict(path=name,url=url,resolved_url=resolved,sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw),licence=licence,retrieved_utc=catalog['retrieved_utc'],cache_reused_from=str(cached) if cached and cached.is_file() else None)
    with (out/name).open('xb') as stream:stream.write(raw)
    catalog['sources'].append(receipt);write('catalog-progress.json',catalog) if not (out/'catalog-progress.json').exists() else None
    return receipt
fetch('nist-water-properties.html','https://cccbdb.nist.gov/exp2x.asp?casno=7732185',dict(category='NIST SRD 101; public access, not asserted CC0',url='https://www.nist.gov/open/license',usage='Small reference facts and citation; raw page retained locally for research provenance, not a blanket redistribution licence'))
fetch('nist-water-geometry.html','https://cccbdb.nist.gov/expgeom2x.asp?casno=7732185',dict(category='NIST SRD 101; same conditions as properties',url='https://www.nist.gov/open/license'))
water=dict(id='NIST-CCCBDB-H2O',charge=0,multiplicity=1,phase='gas',geometry=dict(kind='experimental equilibrium re, rounded Cartesian coordinates',elements=['O','H','H'],angstrom=[[0.,0.,.1173],[0.,.7572,-.4692],[0.,-.7572,-.4692]],reference_doi='10.1016/0022-2852(79)90019-5',bond_angstrom=.958,angle_degree=104.4776),
    references=dict(dipole_equilibrium_debye=1.857,dipole_vibrational_ground_debye=1.85498,dipole_doi='10.1063/1.460471',harmonic_cm1_by_symmetry={'A1_stretch':3832.,'A1_bend':1649.,'B2_stretch':3943.},fundamental_cm1_by_symmetry={'A1_stretch':3657.,'A1_bend':1595.,'B2_stretch':3756.}),
    comparisons='Computed harmonic frequencies compare with harmonic reference; calculated equilibrium dipole compares with mu_e. No automatic frequency scaling, no comparison of total electronic energy to enthalpy of formation.')
write('nist-water.json',water);catalog['systems'].append(dict(id=water['id'],file='nist-water.json',quantities=['equilibrium geometry','harmonic frequency','permanent dipole'],licence='Public SRD facts; source conditions retained'))
fetch('cod-9008565-r291735.cif','https://www.crystallography.net/cod/9008565.cif@291735',dict(category='CC0',url='https://www.crystallography.net/cod/9008565.html'))
from czy_workbench.materials import read_structure,describe
crystal=read_structure(str(out/'cod-9008565-r291735.cif'))
# The conventional setting and temperature are reference facts, not a 0 K DFT acceptance target.
write('cod-silicon-reference.json',dict(cod_id='9008565',revision=291735,temperature_kelvin=300.,conventional_lattice_angstrom=5.4307,space_group_number=227,source='Wyckoff, Crystal Structures 1 (1963), 7-83',imported=crystal,comparison='Import/symmetry/geometry fixture. No equality of room-temperature experiment and static approximate DFT is assumed.'))
catalog['systems'].append(dict(id='COD-9008565-r291735',file='cod-9008565-r291735.cif',quantities=['periodic import','space group','conventional lattice'],licence='CC0'))
import ase,ase.data.s22 as s22
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds
source=Path(s22.__file__);catalog['sources'].append(dict(path=str(source),sha256=hashlib.sha256(source.read_bytes()).hexdigest(),url='https://docs.ase-lib.org/ase/data.html#s22',licence=dict(category='ASE LGPL-2.1-or-later; references retained',version=ase.__version__),geometry_reference='Jurecka et al., PCCP 8 (2006) 1985-1993',energy_reference='Takatani et al., JCP 132 (2010) 144104; updated CCSD(T)/CBS counterpoise reference'))
for name in ['Water_dimer','Ammonia_dimer','Methane_dimer']:
    atoms=s22.create_s22_system(name);elements=atoms.get_chemical_symbols();xyz=atoms.get_positions().tolist();sizes=list(s22.get_number_of_dimer_atoms(name));reference=dict(id='ASE-S22-'+name,elements=elements,coordinates_angstrom=xyz,fragment_atom_counts=sizes,fragment_states=[dict(charge=0,multiplicity=1)]*2,interaction_energy_ev=s22.get_interaction_energy_s22(name),quantity='Electronic interaction energy, frozen S22 monomer geometries, updated CCSD(T)/CBS CP reference',source_package=ase.__version__)
    write('s22-'+name+'.json',reference)
    xyz_text=str(len(atoms))+'\nS22 public geometry; derived covalent connectivity only\n'+'\n'.join(e+' '+' '.join(f'{v:.12f}' for v in p) for e,p in zip(elements,xyz))+'\n'
    mol=Chem.MolFromXYZBlock(xyz_text);rdDetermineBonds.DetermineBonds(mol,charge=0,allowChargedFragments=True,embedChiral=False)
    if sorted(map(len,Chem.GetMolFrags(mol)))!=sorted(sizes):raise ValueError('S22 fragment inference changed membership')
    mol.SetProp('_Name',name);mol.SetProp('PUBLIC_SOURCE','ASE '+ase.__version__+' S22; Jurecka 2006; Takatani 2010');mol.SetProp('QUANTITY','Counterpoise CCSD(T)/CBS interaction reference; not a binding free energy');mol.SetProp('REFERENCE_INTERACTION_EV',str(reference['interaction_energy_ev']))
    with Chem.SDWriter(str(out/('s22-'+name+'.sdf'))) as writer:writer.write(mol)
    catalog['systems'].append(dict(id=reference['id'],file='s22-'+name+'.sdf',metadata='s22-'+name+'.json',quantities=['fragment geometry','electronic interaction'],licence='ASE LGPL-2.1-or-later with scientific references',connectivity='Derived from public coordinates; fragment sizes checked'))
write('catalog.json',catalog);print(json.dumps(dict(systems=len(catalog['systems']),sources=len(catalog['sources']))))
