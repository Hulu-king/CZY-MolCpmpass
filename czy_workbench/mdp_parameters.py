"""Preserve user supplied GROMACS parameters across template editing."""
import re

def fingerprint(key):
    if not isinstance(key,str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_-]*',key):
        raise ValueError('MDP 参数名无效：'+str(key))
    return key.lower().replace('_','-')

def checked(values):
    seen=set()
    for key,value in values.items():
        identity=fingerprint(key)
        if identity in seen:raise ValueError('MDP 参数重复（大小写、连字符和下划线视为相同）：'+key)
        seen.add(identity)
        if not isinstance(value,str) or '\n' in value or '\r' in value or '\0' in value:
            raise ValueError('MDP 参数值须为单行文本：'+key)
    return values

def parse(text):
    values={};seen=set()
    for number,raw in enumerate(text.splitlines(),1):
        line=raw.split(';',1)[0].strip()
        if not line:continue
        if '=' not in line:raise ValueError(f'MDP 第 {number} 行缺少等号')
        key,value=(part.strip() for part in line.split('=',1));identity=fingerprint(key)
        if identity in seen:raise ValueError(f'MDP 第 {number} 行重复参数：{key}')
        seen.add(identity);values[key]=value
    return checked(values)

def merge(defaults,overrides):
    result=dict(checked(defaults));names={fingerprint(key):key for key in result}
    for key,value in checked(overrides).items():
        canonical=names.get(fingerprint(key),key);result[canonical]=value;names[fingerprint(key)]=canonical
    return result

def render(stage,values,fields):
    if stage not in fields:raise ValueError('未知 MDP 阶段：'+stage)
    checked(values);names={fingerprint(key):key for key in values}
    ordered=[];used=set()
    for key in fields[stage]:
        identity=fingerprint(key)
        if identity in names:ordered.append(names[identity]);used.add(identity)
    ordered.extend(key for key in values if fingerprint(key) not in used)
    return '\n'.join(f'{key:<24} = {values[key].strip()}' for key in ordered if values[key].strip())+'\n'
