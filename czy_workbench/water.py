"""Use installed force-field water definitions and matching solvent site counts."""
import math
import os
from pathlib import Path
import shutil
import uuid

ROOT=Path(__file__).resolve().parents[1]


def top_directory(gmx):
    program=Path(shutil.which(str(gmx)) or str(gmx)).expanduser().resolve()
    candidates=[program.parent.parent/'share/gromacs/top',ROOT/'runtime/gromacs/share/gromacs/top']
    for p in candidates:
        if p.is_dir():return p
    raise ValueError('GROMACS force-field data directory was not found')


def forcefield_directory(gmx,forcefield,project=None):
    name=forcefield if forcefield.endswith('.ff') else forcefield+'.ff'
    candidates=[]
    if project:candidates.append(Path(project)/name)
    if os.environ.get('GMXLIB'):candidates.append(Path(os.environ['GMXLIB'])/name)
    candidates.append(top_directory(gmx)/name)
    for p in candidates:
        if (p/'watermodels.dat').is_file():return p
    raise ValueError('Water-model definitions not found for force field: '+forcefield)


def supported_models(gmx,forcefield,project=None):
    folder=forcefield_directory(gmx,forcefield,project)
    models=[]
    for line in (folder/'watermodels.dat').read_text().splitlines():
        if line.strip() and not line.lstrip().startswith(('#',';')):
            name=line.split()[0].lower()
            if (folder/(name+'.itp')).is_file():models.append(name)
    return models


def validate(gmx,forcefield,model,project=None):
    if model.lower() not in supported_models(gmx,forcefield,project):
        raise ValueError(f'Water model {model} is not supplied by force field {forcefield}. Select a compatible force field/water pair.')


def solvent_source(gmx,forcefield,model,project=None):
    model=model.lower()
    validate(gmx,forcefield,model,project)
    top=top_directory(gmx)
    if model not in {'opc','opc3'}:
        return str(top/('tip5p.gro' if model=='tip5p' else 'tip4p.gro' if model.startswith('tip4') else 'spc216.gro'))
    # Reorient the native packing coordinates to the *selected* model geometry.
    # This is initial packing, not an equilibrated OPC liquid configuration.
    folder=forcefield_directory(gmx,forcefield,project)
    lines=(folder/(model+'.itp')).read_text().splitlines()
    section='';doh=dhh=None;coefficient=None
    for line in lines:
        data=line.split(';',1)[0].strip()
        if data.startswith('['):section=data.strip('[] ').strip()
        elif data and not data.startswith('#'):
            fields=data.split()
            if section=='settles' and len(fields)>=4 and doh is None:doh,dhh=map(float,fields[2:4])
            if section=='virtual_sites3' and len(fields)>=7 and coefficient is None:coefficient=float(fields[5])
    if doh is None or dhh is None or (model=='opc' and coefficient is None):
        raise ValueError('Unsupported OPC geometry definition: '+str(folder/(model+'.itp')))
    from .core import sha256,atomic_json
    template=top/'tip4p.gro'
    digest=sha256(folder/(model+'.itp'))[:12]+sha256(template)[:12]
    output=ROOT/'czy_viewer_assets/water'/f'{model}_{digest}.gro'
    if output.is_file():return str(output)
    source=template.read_text().splitlines();count=int(source[1]);box=[float(v) for v in source[2+count].split()]
    if count%4 or len(box)!=3:raise ValueError('Expected an orthorhombic four-site solvent template')
    atoms=[];half_angle=math.asin(dhh/(2*doh));cosine,sine=math.cos(half_angle),math.sin(half_angle)
    for start in range(0,count,4):
        original=source[2+start:6+start]
        xyz=[[float(line[20+8*i:28+8*i]) for i in range(3)] for line in original]
        vectors=[[xyz[j][i]-xyz[0][i] for i in range(3)] for j in [1,2]]
        for v in vectors:
            for i in range(3):v[i]-=round(v[i]/box[i])*box[i]
            norm=math.sqrt(sum(x*x for x in v))
            for i in range(3):v[i]/=norm
        bis=[vectors[0][i]+vectors[1][i] for i in range(3)]
        diff=[vectors[0][i]-vectors[1][i] for i in range(3)]
        bn=math.sqrt(sum(v*v for v in bis));dn=math.sqrt(sum(v*v for v in diff))
        h1=[xyz[0][i]+doh*(cosine*bis[i]/bn+sine*diff[i]/dn) for i in range(3)]
        h2=[xyz[0][i]+doh*(cosine*bis[i]/bn-sine*diff[i]/dn) for i in range(3)]
        positions=[xyz[0],h1,h2]
        if model=='opc':positions.append([xyz[0][i]+coefficient*(h1[i]+h2[i]-2*xyz[0][i]) for i in range(3)])
        for name,position in zip(['OW','HW1','HW2','MW'],positions):
            atoms.append(f'{start//4+1:5d}{"SOL":<5}{name:>5}{len(atoms)+1:5d}'+''.join(f'{v:10.5f}' for v in position))
    output.parent.mkdir(parents=True,exist_ok=True)
    temporary=output.with_suffix('.'+uuid.uuid4().hex+'.tmp')
    temporary.write_text(f'{model.upper()} initial packing; model geometry; equilibrate before production\n{len(atoms)}\n'+'\n'.join(atoms)+'\n'+source[2+count]+'\n')
    temporary.replace(output)
    atomic_json(str(output)+'.provenance.json',{'model':model,'forcefield':str(folder),'parameter_sha256':sha256(folder/(model+'.itp')),'packing_source':str(template),'packing_sha256':sha256(template),'pre_equilibrated_for_model':False})
    return str(output)


def install_choices(window):
    pairs=[(window.forcefield_combo,window.water_combo),(window.workflow_forcefield_combo,window.workflow_water_combo)]
    def populate(forcefield,combo):
        previous=combo.currentText()
        try:models=supported_models(window.gmx_path_input.text(),forcefield.currentText(),window.project_path_input.text())
        except (ValueError,OSError):return
        blocked=combo.blockSignals(True)
        combo.clear();combo.addItems(models)
        combo.setCurrentText(previous if previous in models else 'tip3p' if 'tip3p' in models else models[0])
        combo.blockSignals(blocked)
    for ff,water in pairs:
        ff.currentIndexChanged.connect(lambda _=0,ff=ff,water=water:populate(ff,water))
        populate(ff,water)
    window.gmx_path_input.editingFinished.connect(lambda:[populate(ff,water) for ff,water in pairs])
