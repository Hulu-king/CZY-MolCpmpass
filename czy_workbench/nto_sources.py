"""Portable NTO analysis sources; exact electronic bytes and every declared CUBE."""
import csv,hashlib,json
from pathlib import Path

def source_bytes(result):
    proof=result.get('source_proof',{});path=Path(proof.get('snapshot_path') or result['source']);expected=proof.get('sha256') or result['source_sha256']
    if not path.is_file() or path.stat().st_size>32*1024**2:raise ValueError('NTO电子来源不存在或超过读取上限')
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=expected:raise ValueError('NTO电子来源已变化')
    from .molecular_quantum import read_quantum_output
    parsed=read_quantum_output(path)
    if parsed.get('source_sha256')!=expected:raise ValueError('读取期间NTO电子来源变化')
    if parsed.get('kind')!='molcpmpass_electronic_result':raise ValueError('NTO需要原生电子结果的精确来源')
    for key in ['method','basis','atoms','charge','multiplicity','calculation','engine_identity','excited_states','fields']:
        if parsed.get(key)!=result.get(key):raise ValueError('NTO显示内容与电子来源不一致')
    from .electronic_response import validate_excited
    validate_excited(result)
    if not (result.get('excited_states') or {}).get('nto'):raise ValueError('该结果没有NTO分析')
    return path,raw

def field_bytes(result,field):
    name=field.get('path');relative=Path(name) if isinstance(name,str) else Path('')
    if not name or relative.is_absolute() or len(relative.parts)!=1 or relative.suffix.lower()!='.cube':raise ValueError('体数据文件名无效')
    copied=next((r for r in result.get('source_proof',{}).get('field_artifacts',[]) if r.get('name')==name),None);path=Path(copied['snapshot_path']) if copied else Path(result['source']).parent/relative
    if not path.is_file() or path.stat().st_size>64*1024**2:raise ValueError('体数据不存在或超过查看上限，请保留计算目录中的 CUBE 文件')
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=field.get('sha256'):raise ValueError('体数据与计算记录不一致，未显示已改变的文件')
    return path,raw

def export_nto(result,target):
    source,raw=source_bytes(result);files=[];total=0
    for field in result['fields']:
        path,data=field_bytes(result,field);total+=len(data)
        if total>256*1024**2:raise ValueError('NTO来源导出超过256MiB体数据上限')
        files.append((field['path'],data,field['sha256']))
    source_bytes(result);target=Path(target);target.mkdir(parents=False,exist_ok=False);(target/'electronic-source.json').write_bytes(raw)
    for name,data,expected in files:
        with (target/name).open('xb') as stream:stream.write(data)
        if hashlib.sha256((target/name).read_bytes()).hexdigest()!=expected:raise ValueError('NTO导出写入校验失败，未完成目录保留')
    nto=result['excited_states']['nto'];(target/'nto-analysis.json').write_text(json.dumps(nto,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
    with (target/'nto-weights.csv').open('x',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['state','spin','energy_eV','pair','weight','cumulative_weight','cube_pair_exported']);cumulative=0.
        for i,weight in enumerate(nto['weights'],1):cumulative+=weight;writer.writerow([nto['state'],nto['spin'],nto['energy_ev'],i,weight,cumulative,i<=nto['selected_pairs']])
    receipt=dict(kind='molcpmpass_nto_export',schema_version=1,source=str(source),electronic_source_sha256=hashlib.sha256(raw).hexdigest(),exact_source_bytes=True,fields=[dict(path=name,sha256=digest,bytes=len(data)) for name,data,digest in files],scope=nto['scope'],scientifically_validated=False);(target/'export-source.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n')
    if (target/'electronic-source.json').read_bytes()!=raw:raise ValueError('NTO电子来源写回不一致')
    return target
