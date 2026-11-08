"""Per-step artifact contracts. Integrity is separate from scientific validity."""
from pathlib import Path
import json,math,re,subprocess,shlex
from .core import sha256
FORMATS={'file','directory','xvg','occupancy','fields','gro','pdb','ndx','top','json','csv','xpm','gromacs_log','tpr','trajectory','edr','mol2','amber_top','amber_coords','endpoint_csv'}


def contracts(value):
    if not isinstance(value,list):raise ValueError('expected_outputs must be a list')
    for item in value:
        if not isinstance(item,dict) or set(item)-{'path','glob','format','fresh','allow_empty','validator_program'}:raise ValueError('Invalid output contract')
        key='glob' if 'glob' in item else 'path';path=Path(item.get(key,''))
        if not str(item.get(key,'')) or path.is_absolute() or '..' in path.parts or '\x00' in str(path):raise ValueError('Outputs must be inside working directory')
        if item.get('format','file') not in FORMATS:raise ValueError('Unsupported output format')
    return value


def fmt(path):
    return {'.xvg':'xvg','.gro':'gro','.pdb':'pdb','.ndx':'ndx','.top':'top','.itp':'top','.json':'json','.csv':'csv','.xpm':'xpm','.tpr':'tpr','.xtc':'trajectory','.trr':'trajectory','.edr':'edr','.mol2':'mol2','.prmtop':'amber_top','.inpcrd':'amber_coords'}.get(Path(path).suffix.lower(),'file')


def declared(spec,cwd):
    explicit=spec.get('expected_outputs',[])
    if explicit:return contracts(explicit)
    args=list(spec.get('arguments',[]));program=Path(spec['program']).name
    if '-c' in args and 'python' in program:
        code=args[args.index('-c')+1]
        mark=re.search(r'^# CZY_EXPECTED_OUTPUTS: (.+)$',code,re.M)
        if mark:return contracts(json.loads(mark[1]))
    # micromamba is a transparent argv wrapper, not a new scientific method.
    if program=='micromamba' and len(args)>4 and args[:2]==['run','-p']:
        return declared(dict(spec,program=args[3],arguments=args[4:]),cwd)
    def option(key,default=None):
        return args[args.index(key)+1] if key in args and args.index(key)+1<len(args) else default
    def output(path,format=None,**kw):
        path=Path(path)
        if path.is_absolute():
            try:path=path.relative_to(Path(cwd).resolve())
            except ValueError:raise ValueError('Output is outside selected working directory: '+str(path))
        return dict(path=path.as_posix(),format=format or fmt(path),**kw)
    if program in ('mkdir','cp'):
        paths=[a for a in args if not a.startswith('-')]
        return [output(p,'directory',fresh=False) for p in paths] if program=='mkdir' else ([output(paths[-1])] if paths else [])
    if args and ('gmx' in program):
        cmd=args[0]
        if cmd=='mdrun':
            prefix=option('-deffnm','md');noappend='-noappend' in args
            zero_step=option('-nsteps')=='0'
            input_path=Path(cwd)/option('-s',prefix+'.tpr')
            if not zero_step and input_path.is_file():
                # A zero-step energy/force evaluation has no integrated final
                # coordinate. Determine the contract from sealed input before
                # execution, never from a missing output after execution.
                proc=subprocess.run([spec['program'],'dump','-s',str(input_path)],cwd=cwd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,timeout=30)
                if proc.returncode:raise ValueError('Cannot inspect mdrun input contract')
                match=re.search(r'^\s*nsteps\s*=\s*(-?\d+)\s*$',proc.stdout,re.M)
                zero_step=bool(match and match[1]=='0' and option('-nsteps') in (None,'0'))
            result=[]
            for flag,suffix,form in [('-g','.log','gromacs_log'),('-c','.gro','gro'),('-e','.edr','edr')]:
                if flag=='-c' and (zero_step or '-noconfout' in args):continue
                name=option(flag,prefix+suffix)
                if noappend:
                    p=Path(name);item=output(str(p.with_name(p.stem+'.part*'+p.suffix)),form);item['glob']=item.pop('path')
                else:item=output(name,form)
                item['validator_program']=spec['program'];result.append(item)
            return contracts(result)
        defaults={'pdb2gmx':[('-o','conf.gro'),('-p','topol.top')],
          'editconf':[('-o','out.gro')],'solvate':[('-o','out.gro')],'genion':[('-o','out.gro')],
          'grompp':[('-o','topol.tpr')],'make_ndx':[('-o','index.ndx')],'genrestr':[('-o','posre.itp')],
          'energy':[('-o','energy.xvg')],'rms':[('-o','rmsd.xvg')],'rmsf':[('-o','rmsf.xvg')],
          'gyrate':[('-o','gyrate.xvg')],'sasa':[('-o','area.xvg')],'distance':[('-oall','dist.xvg')],
          'trjconv':[('-o','trajout.xtc')],'covar':[('-o','eigenval.xvg'),('-v','eigenvec.trr'),('-av','average.pdb')],
          'anaeig':[],'sham':[('-ls','gibbs.xpm'),('-lp','prob.xpm')],
          'hbond': [('-num','hbnum.xvg')],'hbond-legacy':[('-num','hbnum.xvg')]}
        if cmd not in defaults:return []
        opts=defaults[cmd]
        # rmsf -oq explicitly requests structure output instead of default RMSF.
        if cmd=='rmsf' and '-oq' in args and '-o' not in args:opts=[]
        extras={'rmsf':['-oq'],'anaeig':['-proj','-2d'],'hbond':['-hbm','-hbn'],'hbond-legacy':['-hbm','-hbn']}
        result=[output(option(flag,default)) for flag,default in opts]
        result += [output(option(flag)) for flag in extras.get(cmd,[]) if flag in args]
        for item in result:
            if item['format'] in ('tpr','trajectory','edr'):item['validator_program']=spec['program']
        if cmd=='trjconv' and '-sep' in args:
            for item in result:
                path=Path(item.pop('path'));item['glob']=str(path.with_name(path.stem+'*'+path.suffix))
        return contracts(result)
    if program in ('antechamber','parmchk2') and option('-o'):return [output(option('-o'))]
    if program=='tleap' and option('-f'):
        script=Path(option('-f'));script=script if script.is_absolute() else Path(cwd)/script
        result=[]
        for line in script.read_text().splitlines():
            tokens=shlex.split(line,comments=True)
            if tokens and tokens[0]=='saveamberparm' and len(tokens)==4:result.extend(output(v) for v in tokens[2:])
            if tokens and tokens[0]=='savepdb' and len(tokens)==3:result.append(output(tokens[2],'pdb'))
        return contracts(result)
    if any(Path(a).name=='czy_endpoint_runner.py' for a in args) and '--settings' in args and '--validate-only' not in args:
        settings=json.loads(Path(option('--settings')).read_text());parent=Path(settings.get('run_directory',settings.get('run_dir',cwd)))
        return [output(parent/'energy_summary.json','json'),output(parent/'per_frame_energies.csv','endpoint_csv')]
    if program=='plumed'  and args and args[0]=='sum_hills':return [output(option('--outfile','fes.dat'),'fields')]
    return []


def fingerprint(path):
    if not path.exists():return None
    stat=path.stat()
    return {'size':stat.st_size,'mtime_ns':stat.st_mtime_ns,'ctime_ns':stat.st_ctime_ns,'inode':stat.st_ino,
        'sha256':sha256(path) if path.is_file() else None}


def begin(spec,cwd):
    expected=declared(spec,cwd);root=Path(cwd).resolve();before={}
    for item in expected:
        for p in (root.glob(item['glob']) if 'glob' in item else [root/item['path']]):
            if not p.resolve().is_relative_to(root):raise ValueError('Output symlink escapes working directory')
            before[p.relative_to(root).as_posix()]=fingerprint(p)
    return {'schema_version':1,'working_directory':str(root),'contracts':expected,'before':before}


def numeric_rows(path,allow_empty=False):
    rows=[];width=None
    for number,raw in enumerate(path.read_text(errors='strict').splitlines(),1):
        line=raw.strip()
        if not line or line.startswith(('#','@','&')):continue
        try:row=[float(v.replace('D','E')) for v in line.split()]
        except ValueError:raise ValueError('Malformed numeric row '+str(number))
        if len(row)<2 or any(not math.isfinite(v) for v in row):raise ValueError('Truncated/nonfinite numeric row '+str(number))
        if width is None:width=len(row)
        if len(row)!=width:raise ValueError('Inconsistent column count')
        rows.append(row)
    if not rows and not allow_empty:raise ValueError('No finite numeric rows')
    return rows


def validate_file(path,item):
    kind=item.get('format','file')
    if kind=='directory':
        if not path.is_dir():raise ValueError('Directory missing')
        return {}
    if not path.is_file() or path.stat().st_size==0:raise ValueError('Missing or empty output')
    result={}
    if kind in ('xvg','occupancy'):
        rows=numeric_rows(path,allow_empty=kind=='occupancy')
        if kind=='occupancy':
            if any(not 0<=r[1]<=1 for r in rows):raise ValueError('Occupancy outside [0,1]')
            if not rows:
                counts=numeric_rows(path.parent/'hbond_num.xvg')
                if any(r[1]!=0 for r in counts):raise ValueError('Empty occupancy requires all measured counts zero')
        result['rows']=len(rows)
    elif kind=='fields':
        from .core import parse_colvar
        result['summary']=parse_colvar(path)
    elif kind=='gro':
        lines=path.read_text().splitlines()
        if len(lines)<4:raise ValueError('Truncated GRO')
        n=int(lines[1]);
        if n<1 or len(lines)!=n+3:raise ValueError('GRO atom/line count mismatch')
        for line in lines[2:2+n]:
            coords=[float(line[k:k+8]) for k in (20,28,36)]
            if any(not math.isfinite(v) for v in coords):raise ValueError('Nonfinite GRO coordinate')
        box=[float(x) for x in lines[-1].split()]
        if len(box) not in (3,9) or any(not math.isfinite(x) for x in box):raise ValueError('Invalid GRO box')
        result['atoms']=n
    elif kind=='pdb':
        atoms=[l for l in path.read_text().splitlines() if l.startswith(('ATOM  ','HETATM'))]
        if not atoms:raise ValueError('No PDB atoms')
        for line in atoms:
            if any(not math.isfinite(float(line[a:b])) for a,b in ((30,38),(38,46),(46,54))):raise ValueError('Nonfinite PDB coordinate')
        result['atoms']=len(atoms)
    elif kind=='ndx':
        from czy_analysis_support import parse_index
        groups=parse_index(path)
        if not groups:raise ValueError('No index groups')
        if any(any(v<1 for v in g['atoms']) for g in groups):raise ValueError('Invalid atom index')
        result['groups']=len(groups)
    elif kind=='top':
        text=path.read_text()
        if not re.search(r'^\s*\[\s*[A-Za-z_]+\s*\]|^\s*#include',text,re.M):raise ValueError('No topology sections/includes')
        from .quality import invalid_numeric_line
        if any(invalid_numeric_line(l.split(';',1)[0]) for l in text.splitlines() if not l.lstrip().startswith(('#',';','['))):raise ValueError('Nonfinite topology value')
    elif kind=='mol2':
        text=path.read_text();section=text.split('@<TRIPOS>ATOM',1)
        if len(section)!=2:raise ValueError('MOL2 atom section missing')
        rows=section[1].split('@<TRIPOS>',1)[0].strip().splitlines()
        if not rows:raise ValueError('MOL2 has no atoms')
        for line in rows:
            row=line.split()
            if len(row)<9 or any(not math.isfinite(float(row[i])) for i in (2,3,4,8)):raise ValueError('Invalid MOL2 coordinate/charge')
    elif kind in ('amber_top','amber_coords'):
        text=path.read_text()
        from .quality import invalid_numeric_line
        if kind=='amber_top' and ('%FLAG POINTERS' not in text or '%FLAG CHARGE' not in text):raise ValueError('Amber topology sections missing')
        if kind=='amber_coords':
            lines=text.splitlines()
            if len(lines)<3 or int(lines[1].split()[0])<1:raise ValueError('Invalid Amber coordinate count')
            values=[float(token) for line in lines[2:] for token in re.findall(r'[+-]?(?:\d+\.\d+|\d+)(?:[EeDd][+-]?\d+)?',line)]
            if len(values)<int(lines[1].split()[0])*3 or any(not math.isfinite(v) for v in values):raise ValueError('Truncated/nonfinite Amber coordinates')
        if any(invalid_numeric_line(l) for l in text.splitlines() if not l.startswith('%')):raise ValueError('Nonfinite Amber output')
    elif kind=='json':
        from .settings import read_json
        read_json(path)
    elif kind=='csv':
        import csv
        rows=list(csv.reader(path.open()));width=len(rows[0]) if rows else 0
        if len(rows)<2 or width<2 or any(len(r)!=width for r in rows):raise ValueError('Empty/truncated CSV')
        from .quality import invalid_numeric_line
        if any(invalid_numeric_line(' '.join(r)) for r in rows[1:]):raise ValueError('Nonfinite CSV')
    elif kind=='endpoint_csv':
        # Native MMPBSA files contain several CSV sections; the whole file is
        # not a single rectangular table. Validate the DELTA frame section.
        import csv
        header=None;active=False;count=0
        for row in csv.reader(path.read_text().splitlines()):
            while row and not row[-1].strip():row.pop()
            if not row:continue
            if row[0].strip().lower().startswith('delta energy terms'):active=True;header=None;continue
            if not active:continue
            if row[0].strip().lower().startswith('frame'):header=row;continue
            if header and re.fullmatch(r'\s*\d+(?:\.0+)?\s*',row[0]):
                if len(row)!=len(header):raise ValueError('Truncated endpoint energy row')
                values=[float(v) for v in row]
                if not all(math.isfinite(v) for v in values):raise ValueError('Nonfinite endpoint energy')
                count+=1
        if not count:raise ValueError('No finite DELTA per-frame energies')
        result['delta_frames']=count
    elif kind=='xpm':
        lines=re.findall(r'^\s*"(.*?)"',path.read_text(),re.M)
        head=next((i for i,l in enumerate(lines) if re.fullmatch(r'\d+\s+\d+\s+\d+\s+\d+',l)),None)
        if head is None:raise ValueError('XPM header missing')
        w,h,c,b=map(int,lines[head].split());pixels=lines[head+1+c:head+1+c+h]
        if w<1 or h<1 or b<1 or len(pixels)!=h or any(len(l)!=w*b for l in pixels):raise ValueError('Truncated XPM matrix')
    elif kind=='gromacs_log':
        from .quality import gromacs_method
        result['method']=gromacs_method(path.read_text(errors='replace'))
        if result['method']['errors']:raise ValueError('; '.join(result['method']['errors']))
    elif kind in ('tpr','trajectory','edr'):
        program=item.get('validator_program')
        if not program:raise ValueError('Binary artifact lacks declared backend validator')
        args=['dump','-s',str(path)] if kind=='tpr' else ['check','-e' if kind=='edr' else '-f',str(path)]
        proc=subprocess.run([program,*args],cwd=path.parent,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=30)
        if proc.returncode or re.search(r'Fatal error:|File input/output error|Invalid magic|incomplete frame',proc.stdout,re.I):raise ValueError('Backend binary integrity check failed: '+proc.stdout[-1500:])
        result['backend_check']={'program':program,'arguments':args,'returncode':proc.returncode,'output_tail':proc.stdout[-1500:]}
    return result


def finish(state):
    root=Path(state['working_directory']);errors=[];artifacts=[]
    for item in state['contracts']:
        paths=list(root.glob(item['glob'])) if 'glob' in item else [root/item['path']]
        if not paths:errors.append(item.get('glob',item.get('path'))+': missing output')
        for path in paths:
            try:
                if not path.resolve().is_relative_to(root):raise ValueError('Output escaped working directory')
                details=validate_file(path,item);after=fingerprint(path);rel=path.relative_to(root).as_posix()
                if item.get('fresh',True) and after==state['before'].get(rel):raise ValueError('Output unchanged since step launch; stale result cannot establish success')
                artifacts.append(dict(path=rel,**(after or {}),**details))
            except (OSError,ValueError,UnicodeError,subprocess.SubprocessError) as exc:errors.append(str(path)+': '+str(exc))
    return {'schema_version':1,'status':'failed' if errors else ('passed' if state['contracts'] else 'not_configured'),
        'working_directory':str(root),'errors':errors,'artifacts':artifacts,'contracts':state['contracts'],
        'scientifically_validated':False,'scope':'Per-step freshness, format, finite results and explicit method failure checks; no scientific certification'}
