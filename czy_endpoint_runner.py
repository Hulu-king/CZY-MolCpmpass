"""Versioned endpoint supervisor; invoked by CZY's existing visible command runner."""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import os
import re
import runpy
import signal
import subprocess
import sys
import traceback
from czy_analysis_support import validate_settings,write_json,summarize_run

class Tee:
    def __init__(self,stream,log): self.stream=stream;self.log=log
    def write(self,s): self.stream.write(s);self.log.write(s);self.flush();return len(s)
    def flush(self): self.stream.flush();self.log.flush()
    def isatty(self): return False
    def __getattr__(self,key): return getattr(self.stream,key)

def validate_amber(s):
    import parmed as pmd
    from parmed.amber.mask import AmberMask
    from scipy.io import netcdf_file
    import numpy as np
    from czy_endpoint_decomposition import parse_native_input
    c,r,l=[pmd.load_file(s[k]) for k in ['complex_topology','receptor_topology','ligand_topology']]
    native_input=parse_native_input(s['input_file'])
    masks={}
    for key in ['receptor_mask','ligand_mask']:
        selection=native_input.get(key)
        if not selection: raise ValueError('AMBER 后端需要在 &general 明确填写 receptor_mask 和 ligand_mask（对应复合物拓扑）')
        masks[key]=[i for i,on in enumerate(AmberMask(c,selection).Selection()) if on]
    rec,lig=[masks[k] for k in ['receptor_mask','ligand_mask']]
    if not rec or not lig or set(rec)&set(lig) or len(rec)+len(lig)!=len(c.atoms):
        raise ValueError('AMBER 受体/配体 mask 必须非空、互不重叠并完整覆盖复合物')
    for indices,top,label in [(rec,r,'受体'),(lig,l,'配体')]:
        if len(indices)!=len(top.atoms): raise ValueError(label+'拓扑与复合物 mask 原子数不一致')
        for ci,atom in zip(indices,top.atoms):
            other=c.atoms[ci]
            if (atom.name!=other.name or abs(atom.charge-other.charge)>1e-5 or abs(atom.mass-other.mass)>1e-4 or atom.type!=other.type):
                raise ValueError(label+'拓扑与复合物的原子次序、电荷、质量或类型不匹配')
    if s.get('groups') and (s['groups']['receptor_atoms']!=len(r.atoms) or s['groups']['ligand_atoms']!=len(l.atoms)):
        raise ValueError('显示的 index 组原子数与 AMBER 受体/配体拓扑不一致，请检查选择')
    ls=set(lig)
    if any((b.atom1.idx in ls)!=(b.atom2.idx in ls) for b in c.bonds):
        raise ValueError('检测到受体—配体共价键；普通分离拓扑端点结合能流程不适用')
    with netcdf_file(s['amber_trajectory'],'r',mmap=True) as f:
        coords=f.variables['coordinates']
        if coords.shape[1:]!=(len(c.atoms),3):raise ValueError('轨迹原子数与 AMBER 复合物拓扑不一致')
        frames=coords.shape[0]
        chunk=max(1,(8*1024*1024)//max(1,len(c.atoms)*3*coords.data.dtype.itemsize))
        for start in range(0,frames,chunk):
            if not np.isfinite(coords[start:start+chunk]).all():raise ValueError('轨迹包含非有限坐标')
        del coords
    end=int(native_input['endframe'])
    if end>frames and end!=9999999:raise ValueError(f'endframe 超出轨迹 {frames} 帧')
    return {'complex_atoms':len(c.atoms),'receptor_atoms':len(r.atoms),'ligand_atoms':len(l.atoms),'trajectory_frames':frames,'mask_partition':'disjoint and complete','atom_identity_order_charge_mass_type':'matched','cross_partition_bonds':0}

def amber(s):
    ah=Path(s['amber_home']);os.environ['AMBERHOME']=str(ah);os.environ['PATH']=str(ah/'bin')+os.pathsep+os.environ.get('PATH','');os.environ['OMP_NUM_THREADS']='1'
    proof=validate_amber(s);write_json('topology_validation.json',proof)
    from MMPBSA_mods import make_trajs,createinput,main as engine
    if s['preserve_orientation']: make_trajs.Trajectory.rms=lambda self,*a,**kw:None
    for cls in (createinput.SanderPBSAInput,createinput.SanderPBSA2Input):
        original=cls.__init__
        def patched(self,INPUT,_original=original):
            _original(self,INPUT);self.mdin.change('pb','pbtemp',float(s['temperature']))
            # inp=1 uses the SASA model; retain legacy engine's established settings.
            if int(INPUT.get('inp',2))==1:
                self.mdin.change('pb','use_sav',0);self.mdin.change('pb','sprob',1.4)
        cls.__init__=patched
    if 'decomp' in s['input_properties']['blocks']:
        from czy_endpoint_decomposition import preserve_pb_decomposition_settings
        preserve_pb_decomposition_settings(createinput)
    process=engine.MMPBSA_App.process_input
    def patched_process(self): process(self);self.INPUT['temp']=float(s['temperature'])
    engine.MMPBSA_App.process_input=patched_process
    from czy_endpoint_decomposition import stage_native_inputs
    staged=stage_native_inputs(s)
    sys.argv=[str(ah/'bin/MMPBSA.py'),'-O','-i',s['input_file'],'-cp',staged['complex_topology'],'-rp',staged['receptor_topology'],'-lp',staged['ligand_topology'],'-y',staged['amber_trajectory'],'-o','FINAL_RESULTS_MMPBSA.dat','-eo','per_frame_energies.csv']
    if 'decomp' in s['input_properties']['blocks']:
        sys.argv.extend(['-do','FINAL_DECOMP_MMPBSA.dat','-deo','per_frame_decomposition_native.csv'])
    print('AMBER topology/trajectory validation:',proof,flush=True)
    print('Temperature:',s['temperature'],'K; preserve membrane orientation:',s['preserve_orientation'],flush=True)
    try:runpy.run_path(str(ah/'bin/MMPBSA.py'),run_name='__main__')
    except SystemExit as e:
        if e.code:raise RuntimeError('MMPBSA.py exit '+str(e.code))

def validate_gromacs(s):
    cmd=[s.get('gmx','gmx'),'check','-f',s['trajectory']]
    checked=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    Path('trajectory_check.log').write_text(checked.stdout)
    if checked.returncode: raise ValueError('GROMACS 轨迹检查失败；见 trajectory_check.log')
    m=re.search(r'# Atoms\s+(\d+)',checked.stdout)
    if not m: raise ValueError('无法解析轨迹原子数；见 trajectory_check.log')
    trajectory_atoms=int(m[1]);tpr_atoms=None
    with subprocess.Popen([s.get('gmx','gmx'),'dump','-s',s['tpr']],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True) as proc:
        for line in proc.stdout:
            if tpr_atoms is None:
                match=re.search(r'natoms\s*=\s*(\d+)',line)
                if match:tpr_atoms=int(match[1])
        if proc.wait():raise ValueError('无法读取 TPR')
    if tpr_atoms!=trajectory_atoms:raise ValueError(f'TPR ({tpr_atoms}) 与轨迹 ({trajectory_atoms}) 原子数不一致；请选择匹配文件')
    from czy_analysis_support import parse_index
    groups=parse_index(s['index'])
    for gid in [s['receptor_id'],s['ligand_id']]:
        if max(groups[int(gid)]['atoms'])>tpr_atoms:raise ValueError('index 原子编号超出 TPR 范围')
    proof={'tpr_atoms':tpr_atoms,'trajectory_atoms':trajectory_atoms,'index_range':'valid','limitation':'Equal counts cannot prove atom identities/order; files must originate from the same system.'}
    write_json('topology_validation.json',proof)
    return proof

def gromacs(s):
    validate_gromacs(s)
    ah=Path(s['amber_home']);os.environ['AMBERHOME']=str(ah)
    os.environ['PATH']=os.pathsep.join([str(Path(s['gmx']).parent),str(ah/'bin'),os.environ.get('PATH','')])
    # Respect explicit temperature in the GUI; engine-specific parameter belongs to the saved run input.
    p=Path(s['input_file']);text=p.read_text()
    from czy_analysis_support import gromacs_temperature
    text=gromacs_temperature(text,s['temperature'])
    p.write_text(text)
    cmd=[s['gmx_mmpbsa'],'-O','-i',str(p),'-cs',s['tpr'],'-ci',s['index'],'-cg',str(s['receptor_id']),str(s['ligand_id']),'-ct',s['trajectory'],'-cp',s['topology'],'-o','FINAL_RESULTS_MMPBSA.dat','-eo','per_frame_energies.csv','-nogui']
    print('Engine command:',cmd,flush=True)
    with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1) as proc:
        for line in proc.stdout:print(line,end='',flush=True)
        code=proc.wait()
    if code:raise RuntimeError('gmx_MMPBSA exit '+str(code))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--settings',type=Path,required=True);ap.add_argument('--validate-only',action='store_true');args=ap.parse_args()
    s=validate_settings(json.loads(args.settings.read_text()))
    if not args.validate_only and not s.get('run_dir'):raise ValueError('Use CZY to create a fresh run directory')
    p=Path(s.get('run_dir',args.settings.resolve().parent/'validation'));p.mkdir(parents=True,exist_ok=True)
    os.chdir(p)
    if args.validate_only:
        if s['backend']=='amber':print(json.dumps(validate_amber(s),indent=2))
        else:print(json.dumps(validate_gromacs(s),indent=2))
        return
    if s['backend']=='amber' and s.get('frame_mode')=='sequential':
        from czy_endpoint_decomposition import run_sequence
        sys.exit(run_sequence(s,Path(__file__).resolve()))
    if (p/'run_status.json').exists():raise ValueError('Run directory already used; create a new run')
    def interrupted(sig,frame):raise KeyboardInterrupt('Calculation interrupted')
    signal.signal(signal.SIGTERM,interrupted);signal.signal(signal.SIGINT,interrupted)
    log=open(p/'calculation.log','a',buffering=1);sys.stdout=Tee(sys.stdout,log);sys.stderr=Tee(sys.stderr,log)
    status={'status':'running','backend':s['backend'],'pid':os.getpid(),'started_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()};write_json(p/'run_status.json',status)
    original=Path(s['input_file']);saved=p/'mmpbsa.in';saved.write_text(original.read_text());s['input_file']=str(saved)
    code=0
    try:
        fingerprints={}
        for key in ['input_file','tpr','topology','index','complex_topology','receptor_topology','ligand_topology','trajectory','amber_trajectory']:
            if s.get(key) and Path(s[key]).is_file():
                source=Path(s[key]);stat=source.stat();item={'path':str(source.resolve()),'bytes':stat.st_size,'mtime_ns':stat.st_mtime_ns}
                if key not in {'trajectory','amber_trajectory'}:
                    h=hashlib.sha256()
                    with source.open('rb') as f:
                        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
                    item['sha256']=h.hexdigest()
                else:item['identity_note']='Trajectory metadata only; no atom identity/order information can be inferred from coordinates alone.'
                fingerprints[key]=item
        write_json(p/'source_fingerprints.json',fingerprints)
        (amber if s['backend']=='amber' else gromacs)(s)
        if not (p/'FINAL_RESULTS_MMPBSA.dat').exists():raise RuntimeError('Engine did not generate final results')
        rows,summary=summarize_run(p);status.update(frames=len(rows),summary_file=str(p/'energy_summary.json'))
        if s['backend']=='amber' and 'decomp' in s['input_properties']['blocks']:
            if len(rows)==1:
                from czy_endpoint_decomposition import extract_frame,summarize_decomposition,number
                extract_frame(p,s,frame=int(number(saved.read_text(),'startframe',1)))
                summarize_decomposition(p)
            else:
                raise ValueError('原始 AMBER 分解的通用图形导入要求逐帧检查点模式；原生多帧 CSV 已保留。')
        if s['input_properties']['eneopt']==1 and s['input_properties']['method']=='PB':
            result=p/'FINAL_RESULTS_MMPBSA.dat';result.write_text('| ENEOPT=1: EEL includes Coulomb + PB reaction field. EPB=0 is expected; Gas/Solv are bookkeeping labels.\n'+result.read_text())
        print('CZY endpoint analysis completed. Results:',p,flush=True)
    except KeyboardInterrupt as e:code=130;status['error']=str(e)
    except BaseException as e:code=1;status['error']=repr(e);traceback.print_exc()
    finally:
        s['input_sha256']=hashlib.sha256(saved.read_bytes()).hexdigest();write_json(p/'settings.json',s)
        status.update(status='completed' if code==0 else ('interrupted' if code==130 else 'failed'),exit_code=code,finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat());write_json(p/'run_status.json',status)
    sys.exit(code)

if __name__=='__main__':main()
