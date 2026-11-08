"""Versioned project/tool settings. Read migrations never modify source files."""
from pathlib import Path
from dataclasses import fields,asdict
import json,math
PROJECT_VERSION=2
TOOLS_VERSION=1


def read_json(path):
    path=Path(path)
    if path.stat().st_size>4*1024*1024:raise ValueError('配置超过4 MiB')
    def number(token):
        value=float(token)
        if not math.isfinite(value):raise ValueError('配置含非有限数值')
        return value
    result=json.loads(path.read_text(encoding='utf-8'),parse_float=number,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('配置含非有限数值')))
    if not isinstance(result,dict):raise ValueError('配置必须为JSON对象')
    return result


def migrate_project(value,config_class):
    if not isinstance(value,dict):raise ValueError('项目配置必须为对象')
    original=value.get('schema_version',1)
    if type(original) is not int or original not in (1,2):raise ValueError('不支持的项目配置版本：'+str(original))
    names={f.name for f in fields(config_class)}
    extensions=value.get('extensions',{})
    if not isinstance(extensions,dict):raise ValueError('配置extensions须为对象')
    result={k:v for k,v in value.items() if k in names}
    extras={k:v for k,v in value.items() if k not in names}
    conflicts=[k for k in extras if k in extensions and extensions[k]!=extras[k]]
    if conflicts:raise ValueError('旧配置扩展字段冲突，请保留原文件并人工核对：'+', '.join(conflicts))
    result['extensions']={**extensions,**extras};result['schema_version']=PROJECT_VERSION
    for field in fields(config_class):
        if field.name not in result or field.name in ('schema_version','extensions'):continue
        item=result[field.name]
        if field.name=='workflow_use_gpu':
            if original==1 and type(item) is int and item in (0,1):result[field.name]=bool(item)
            elif type(item) is not bool:raise ValueError('workflow_use_gpu必须为布尔值')
        elif not isinstance(item,str):raise ValueError('项目字段须为文字：'+field.name)
    config=config_class(**result)
    return config,{'source_schema_version':original,'normalized_schema_version':PROJECT_VERSION,
        'source_modified':False,'preserved_extension_fields':sorted(result['extensions'])}


def load_project(path,config_class):
    config,migration=migrate_project(read_json(path),config_class)
    from .core import sha256
    return config,dict(migration,source=str(Path(path).resolve()),source_sha256=sha256(path))


def save_project(path,config):
    from .safety import write_scientific_text
    value=asdict(config);value['schema_version']=PROJECT_VERSION
    if Path(path).exists():
        # Preserve extension keys even if a consumer collected only UI fields.
        previous=read_json(path)
        migrate_project(previous,type(config)) # validates version/types before any write
        known=set(value);extras={k:v for k,v in previous.items() if k not in known}
        value['extensions']={**previous.get('extensions',{}),**extras,**value.get('extensions',{})}
    text=json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)
    return write_scientific_text(path,text,'Explicit versioned project configuration save; original and unknown extension fields preserved')


def tool_configuration(path,defaults):
    result=dict(defaults,schema_version=TOOLS_VERSION)
    if not Path(path).exists():return result
    value=read_json(path);version=value.get('schema_version',0)
    if type(version) is not int or version not in (0,1):raise ValueError('不支持的工具配置版本')
    for key,val in value.items():
        if key in defaults and isinstance(defaults[key],str) and not isinstance(val,str):raise ValueError('工具配置路径须为文字：'+key)
    threads=value.get('threads',defaults.get('threads',2))
    if type(threads) is not int or not 1<=threads<=4096:raise ValueError('线程数须为1到4096的整数')
    result.update(value);result['schema_version']=TOOLS_VERSION
    return result


def load_envelope(path,version_key='schema',supported=1):
    value=read_json(path);version=value.get(version_key,1)
    if type(version) is not int or version!=supported:raise ValueError('不支持的设置版本：'+str(version))
    return dict(value,**{version_key:supported})


def save_envelope(path,value,version_key='schema',supported=1):
    previous=load_envelope(path,version_key,supported) if Path(path).exists() else {}
    result={**previous,**value,version_key:supported}
    if 'fields' in value:
        if not isinstance(previous.get('fields',{}),dict):raise ValueError('设置fields须为对象')
        result['fields']={**previous.get('fields',{}),**value['fields']}
    from .safety import write_scientific_text
    return write_scientific_text(path,json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),'Explicit schema-checked settings save; unknown fields retained')
