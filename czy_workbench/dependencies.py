"""Explicit file/tool dependency manifests and hash-only relocation checks."""
from pathlib import Path
import hashlib,json,os,re,shlex,shutil
from .core import sha256,atomic_json
from .settings import read_json
VERSION=1
PROJECT_FILES={'pdb_file','ions_mdp','em_mdp','nvt_mdp','npt_mdp','md_mdp','analysis_index_file','docking_ligand_aux_file'}
TOOLS={'gmx_path','gmx','python','plot_python','gmx_mmpbsa','amber_python','plumed','cp2k','chemical_python'}
FILE_KEYS={'structure','ligand','receptor','opm','tpr','trajectory','index','topology','input_file','complex_topology','receptor_topology','ligand_topology','amber_trajectory','reference_pdb'}


def build(project,included=None):
    root=Path(project).expanduser().resolve(strict=True);items={};warnings=[];inspected=set()
    included=set(included) if included is not None else None
    def add(name,origin,kind='data',required=True,base=None):
        if not isinstance(name,str) or not name:return None
        if any(c in name for c in ('$', '*','?')):
            warnings.append({'origin':origin,'reference':name,'reason':'Dynamic reference requires manual resolution'});return None
        path=Path(name).expanduser()
        if kind=='tool' and not path.is_absolute() and len(path.parts)==1:
            resolved=shutil.which(name);path=Path(resolved) if resolved else root/name
        elif not path.is_absolute():path=Path(base or root)/path
        path=path.resolve();key=str(path)
        if key in items:
            items[key]['required'] |= required;items[key]['origins'].append(origin);return path
        internal=path.is_relative_to(root);relative=path.relative_to(root).as_posix() if internal else None
        item={'id':hashlib.sha256((kind+':'+key).encode()).hexdigest()[:20],'kind':kind,'original_path':key,
            'relative_path':relative,'external':not internal,'required':required,'origins':[origin],
            'exists_at_inventory':path.is_file(),'sha256':sha256(path) if path.is_file() else None}
        item['included_in_package']=internal and (included is None or relative in included) and path.is_file()
        items[key]=item
        if path.is_file() and path.suffix.lower() in ('.top','.itp','.inp','.inc','.dat') and path.stat().st_size<4*1024*1024:scan(path)
        return path
    def scan(path):
        if str(path) in inspected:return
        inspected.add(str(path))
        if len(inspected)>2000:raise ValueError('Dependency graph exceeds 2000 files')
        conditional=0
        for number,line in enumerate(path.read_text(errors='replace').splitlines(),1):
            stripped=line.strip();origin=str(path)+':'+str(number)
            if re.match(r'#\s*(if|ifdef|ifndef)\b',stripped):conditional+=1
            if re.match(r'#\s*endif\b',stripped):conditional=max(0,conditional-1)
            m=re.match(r'#\s*include\s*[<"]([^>"]+)[>"]',stripped)
            cp=re.match(r'(?:@INCLUDE|COORD_FILE_NAME|BASIS_SET_FILE_NAME|POTENTIAL_FILE_NAME)\s+(.+)',stripped,re.I)
            if not (m or cp):continue
            name=m[1] if m else shlex.split(cp[1].split('!',1)[0].split('#',1)[0])[0]
            candidates=[path.parent/name,root/name]
            if m:
                for directory in [os.environ.get('GMXLIB',''),str(Path(__file__).resolve().parents[1]/'runtime/gromacs/share/gromacs/top')]:
                    if directory:candidates.append(Path(directory)/name)
            else:
                from .core import configuration
                candidates.append(Path(configuration()['cp2k_data'])/name)
            target=next((p for p in candidates if p.is_file()),candidates[0])
            if conditional:warnings.append({'origin':origin,'reference':name,'reason':'Conditional include inventoried; active preprocessor branch must be checked'})
            add(str(target),origin,required=not conditional)
    config=root/'project_config.json'
    if config.is_file():
        config_value=read_json(config)
        for key,value in config_value.items():
            if key in PROJECT_FILES:add(value,'project_config.json:'+key)
            if key in TOOLS:add(value,'project_config.json:'+key,'tool')
        if config_value.get('forcefield'):
            from .core import configuration
            gmx=Path(config_value.get('gmx_path') or configuration()['gromacs'])
            library=Path(os.environ.get('GMXLIB') or str(gmx.resolve().parent.parent/'share/gromacs/top'))
            ff=library/(config_value['forcefield']+'.ff')
            add(str(ff/'forcefield.itp'),'project_config.json:forcefield')
            water=config_value.get('water_model')
            if water and water!='none':add(str(ff/(water+'.itp')),'project_config.json:water_model')
    for settings in [root/'molecular_workbench_settings.json',root/'analysis/mmpbsa_settings.json']:
        if not settings.is_file():continue
        values=read_json(settings);values=values.get('fields',values)
        for key,value in values.items():
            if key in FILE_KEYS or key.endswith(('_structure','_top','_gro','_sdf')):add(value,str(settings)+':'+key)
            if key in TOOLS:add(value,str(settings)+':'+key,'tool')
    paths=list(root.glob('workbench_runs/*/run.json'))
    if len(paths)>2000:raise ValueError('Select a smaller project; more than 2000 runs')
    for file in paths:
        record=read_json(file)
        for value in record.get('inputs',[])+record.get('generated_inputs',[]):
            if value.get('staged'):add(str(file.parent/value['staged']),str(file)+':staged')
            if value.get('source'):add(value['source'],str(file)+':provenance','source_provenance',False)
        for value in record.get('validated_references',[]):add(value.get('source'),str(file)+':reference')
        for step in record.get('steps') or [record]:
            if step.get('program'):add(step['program'],str(file)+':program','tool')
    for path in root.glob('*.top'):add(str(path),'project topology')
    return {'schema_version':VERSION,'project_root_at_inventory':str(root),'dependencies':list(items.values()),'warnings':warnings,
        'scope':'Declared configuration paths, staged inputs, recorded programs and literal topology/CP2K references. No tool execution, automatic download or license transfer. Dynamic variables, inactive branches, plugins and platform libraries require method-specific review.'}


def validate(manifest):
    if not isinstance(manifest,dict) or type(manifest.get('schema_version')) is not int or manifest.get('schema_version')!=VERSION or not isinstance(manifest.get('dependencies'),list):raise ValueError('Unsupported dependency manifest')
    ids=set()
    for item in manifest['dependencies']:
        if not isinstance(item,dict) or not isinstance(item.get('id'),str) or item['id'] in ids:raise ValueError('Invalid/duplicate dependency id')
        if not isinstance(item.get('kind'),str) or not isinstance(item.get('original_path'),str) or type(item.get('required')) is not bool:raise ValueError('Invalid dependency kind/path/requirement')
        ids.add(item['id']);rel=item.get('relative_path')
        if rel is not None and not isinstance(rel,str):raise ValueError('Invalid relative dependency path')
        if rel and (Path(rel).is_absolute() or '..' in Path(rel).parts):raise ValueError('Unsafe dependency path')
        if item.get('sha256') is not None and not re.fullmatch('[a-f0-9]{64}',item['sha256']):raise ValueError('Invalid dependency hash')
    return manifest


def check(manifest,project,mappings=None):
    validate(manifest);root=Path(project).resolve();mappings=mappings or {};observations=[]
    for item in manifest['dependencies']:
        chosen=mappings.get(item['id']) or (str(root/item['relative_path']) if item.get('relative_path') else item['original_path'])
        path=Path(chosen).expanduser().resolve();observed=sha256(path) if path.is_file() else None
        state='missing' if observed is None else ('unverified_no_baseline' if not item.get('sha256') else ('matched' if observed==item['sha256'] else 'changed'))
        observations.append(dict(id=item['id'],kind=item['kind'],required=item['required'],path=str(path),status=state,expected_sha256=item.get('sha256'),observed_sha256=observed))
    ready=all(v['status']=='matched' for v in observations if v['required'])
    return {'schema_version':VERSION,'status':'declared_dependencies_matched' if ready else 'dependencies_require_attention',
        'observations':observations,'warnings':manifest.get('warnings',[]),'execution_authorized':False,
        'scope':'Hash/path checks only; matched files do not establish runtime compatibility or scientific validity'}


def current(project):
    root=Path(project);package=root/'package_manifest.json'
    manifest=read_json(package).get('dependencies') if package.is_file() else None
    baseline=root/'.molcpmpass/dependencies.json'
    if not manifest:manifest=read_json(baseline) if baseline.is_file() else build(root)
    if not package.is_file() and not baseline.is_file():atomic_json(baseline,manifest)
    saved=root/'.molcpmpass/dependency_resolutions.json';mappings=read_json(saved).get('mappings',{}) if saved.is_file() else {}
    return manifest,mappings,check(manifest,root,mappings)


def resolve(project,manifest,dependency_id,new_path):
    validate(manifest)
    if dependency_id not in {v['id'] for v in manifest['dependencies']}:raise ValueError('Unknown dependency id')
    root=Path(project);saved=root/'.molcpmpass/dependency_resolutions.json'
    value=read_json(saved) if saved.is_file() else {'schema_version':1,'mappings':{}}
    value['mappings'][dependency_id]=str(Path(new_path).expanduser().resolve(strict=True))
    result=check(manifest,root,value['mappings'])
    atomic_json(saved,value);return result


def refresh_baseline(project):
    root=Path(project)
    if (root/'import_provenance.json').exists():raise ValueError('导入包保留原依赖清单；请创建新项目进行方法准备')
    manifest=build(root)
    from .safety import write_scientific_text
    write_scientific_text(root/'.molcpmpass/dependencies.json',json.dumps(manifest,ensure_ascii=False,indent=2,allow_nan=False),'Explicit refresh of dependency baseline; prior baseline preserved')
    return manifest
