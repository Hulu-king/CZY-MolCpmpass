"""Isolated, cancellable file protocol for fragment/ghost calculations."""
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from czy_workbench.interactions import execute
if __name__=='__main__':
    source,target=map(Path,sys.argv[1:3])
    if target.exists() or Path('complex').exists() or Path('progress.json').exists():raise SystemExit('Scientific output exists; use a fresh job directory')
    try:
        result=execute(json.loads(source.read_text()))
        with target.open('x') as stream:json.dump(result,stream,ensure_ascii=False,allow_nan=False,indent=2)
    except Exception as e:
        with target.open('x') as stream:json.dump(dict(normal=False,error=str(e)),stream,ensure_ascii=False,indent=2)
        print(str(e),file=sys.stderr);raise SystemExit(1)
