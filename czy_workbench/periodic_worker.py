"""Cancellable file protocol for explicit periodic calculations."""
from pathlib import Path
import json,sys
from periodic_backend import execute
if __name__=='__main__':
    source,target=map(Path,sys.argv[1:3])
    if target.exists() or any(Path(p).exists() for p in ['periodic.log','periodic.chk','optimizer.log','methods.json']):raise SystemExit('Existing scientific outputs; use a new calculation directory')
    try:
        result=execute(json.loads(source.read_text()))
        from materials import validate_periodic_data
        validate_periodic_data(result)
        with target.open('x') as stream:json.dump(result,stream,ensure_ascii=False,allow_nan=False,indent=2)
    except Exception as exc:
        with target.open('x') as stream:json.dump(dict(normal=False,error=str(exc)),stream,ensure_ascii=False,indent=2)
        print(str(exc),file=sys.stderr);raise SystemExit(1)
