"""File protocol for the local, cancellable open electronic-structure backend."""
import json,sys
from pathlib import Path
from electronic_backend import execute

if __name__=='__main__':
    source,target=map(Path,sys.argv[1:3])
    if target.exists():raise SystemExit('Result already exists')
    if any(Path(name).exists() for name in ['pyscf.log','wavefunction.chk','wavefunction.molden','optimized.xyz','methods.json','point_001','image_000','saddle_check','saddle_iterations','saddle_optimization.json','input.inp','cp2k.out','evaluations.jsonl']):raise SystemExit('Scientific outputs already exist; use a new calculation directory')
    engine='PySCF'
    try:
        request=json.loads(source.read_text())
        if request.get('settings',{}).get('engine')=='cp2k':
            import os
            os.environ['GFORTRAN_UNBUFFERED_ALL']='y'
            sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
            from czy_workbench.cp2k_backend import execute as execute_cp2k, finalize_runtime
            engine='CP2K'
            try:
                if request.get('settings',{}).get('task')=='scan':
                    from czy_workbench.electronic_paths import execute_scan
                    result=execute_scan(request)
                else:result=execute_cp2k(request)
            finally:finalize_runtime()
        elif request.get('settings',{}).get('task')=='scan':
            from electronic_paths import execute_scan
            result=execute_scan(request)
        elif request.get('settings',{}).get('task')=='neb':
            from electronic_neb import execute_neb
            result=execute_neb(request)
        elif request.get('settings',{}).get('task')=='irc':
            from electronic_irc import execute_irc
            result=execute_irc(request)
        elif request.get('settings',{}).get('task')=='ts':
            from electronic_saddle import execute_ts
            result=execute_ts(request)
        else:result=execute(request)
        from electronic_results import validate_result
        if engine=='PySCF':
            from pyscf import gto
            electrons=sum(gto.charge(a['element']) for a in result['atoms'])-result['charge']
        else:electrons=None
        validate_result(result,electrons)
        with target.open('x',encoding='utf-8') as stream:json.dump(result,stream,ensure_ascii=False,allow_nan=False,indent=2)
    except Exception as exc:
        with target.open('x',encoding='utf-8') as stream:json.dump(dict(engine=engine,normal=False,error=str(exc)),stream,ensure_ascii=False,indent=2)
        print(str(exc),file=sys.stderr,flush=True)
        raise SystemExit(1)
