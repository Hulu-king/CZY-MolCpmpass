"""Record contracts and read-only legacy migrations."""
from pathlib import Path
from . import core
CURRENT_VERSION=3


def normalize_record(value):
    if not isinstance(value,dict):raise ValueError('Run record must be an object')
    version=value.get('schema_version',1)
    if type(version) is not int or version<1 or version>CURRENT_VERSION:raise ValueError('Unsupported run schema version')
    result=dict(value)
    result['source_schema_version']=version
    result['normalized_schema_version']=CURRENT_VERSION
    result.setdefault('scientifically_validated',False)
    result.setdefault('scientific_review','not_performed')
    result.setdefault('method_validation',{'status':'not_configured','observations':[],'scientifically_validated':False})
    return result


def validate_for_execution(record):
    normalize_record(record)
    directory=Path(record['directory']).resolve(strict=True)
    if any((parent/'import_provenance.json').exists() for parent in [directory,*directory.parents]) or record.get('import_provenance'):raise ValueError('导入包只用于查看；不能执行包内程序路径。')
    import json
    durable=json.loads((directory/'run.json').read_text())
    if durable.get('status')!='prepared' or durable.get('id')!=record['id']:raise ValueError('磁盘任务状态已改变，拒绝重复执行；请刷新历史。')
    if record['status']!='prepared':raise ValueError('仅可执行已准备的新运行；失败、已完成和历史运行不能重复提交。')
    if core.sha256(record['program'])!=record.get('program_sha256'):raise ValueError('计算程序已改变，请创建新运行')
    for item in record.get('inputs',[])+record.get('generated_inputs',[]):
        relative=Path(item['staged'])
        if relative.is_absolute() or '..' in relative.parts:raise ValueError('Unsafe staged input')
        if core.sha256(directory/relative)!=item['sha256']:raise ValueError('暂存输入已改变：'+str(relative))
        if 'source' in item and core.sha256(item['source'])!=item['sha256']:raise ValueError('原始输入已改变：'+item['source'])
    for item in record.get('validated_references',[]):
        if core.sha256(item['source'])!=item['sha256']:raise ValueError('计算引用数据已改变')
    from .execution import ExecutionSpec
    for step in record.get('steps') or [{'program':record['program'],'arguments':record['arguments']}]:ExecutionSpec(**step).validate()
    return True
