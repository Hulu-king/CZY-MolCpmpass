"""File-based, cancellable molecular preparation worker for RunController."""
import json
from pathlib import Path
import sys

from molecular_backend import execute


def main():
    source,target=map(Path,sys.argv[1:3])
    if target.exists():
        raise ValueError('目标结果已存在')
    request=json.loads(source.read_text())
    result=execute(request)
    target.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2))
    print(json.dumps({'completed':True,'result':target.name}),flush=True)


if __name__=='__main__':
    try:main()
    except Exception as exc:
        print('Molecular preparation failed: '+str(exc),file=sys.stderr)
        raise SystemExit(1)
