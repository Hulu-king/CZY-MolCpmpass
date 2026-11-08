"""Fresh-directory cancellable post-HF job protocol."""
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from czy_workbench.correlated import execute
if __name__=='__main__':
    source,target=map(Path,sys.argv[1:3])
    if target.exists() or any(Path(n).exists() for n in ['pyscf.log','reference.chk','amplitudes.npz','stability.json','iterations.json']):raise SystemExit('Scientific output exists; use a fresh calculation directory')
    try:
        r=execute(json.loads(source.read_text()))
        encoded=json.dumps(r,ensure_ascii=False,allow_nan=False,indent=2)
        with target.open('x') as stream:stream.write(encoded+'\n')
    except Exception as exc:
        with target.open('x') as stream:json.dump(dict(normal=False,error=str(exc)),stream,ensure_ascii=False,indent=2)
        print(str(exc),file=sys.stderr,flush=True);raise SystemExit(1)
