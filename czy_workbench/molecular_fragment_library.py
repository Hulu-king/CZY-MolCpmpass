"""Personal fragment catalog data and revision-preserving optimistic storage.

Metadata transitions are pure. Store IO belongs in the existing async owner;
the existing chemical worker checks every raw packet before load or write.
QtCore is imported only for the short cross-process save lock, never in that
worker. There is no alternate chemical perception or document owner here.
"""
import copy
import hashlib
import json
import re
import unicodedata
import uuid
from pathlib import Path

try:
    from .molecular_fragments import KIND as PACKET_KIND, MAX_BYTES, _encoded, _fields
except ImportError:
    from molecular_fragments import KIND as PACKET_KIND, MAX_BYTES, _encoded, _fields

KIND = 'molcpmpass_fragment_library'
IDENTITY = re.compile(r'[0-9a-f]{32}\Z')


def _text(value):
    if not isinstance(value,str):raise ValueError('片段名称和分类须为文字')
    result=unicodedata.normalize('NFC',value).strip()
    if not result or len(result)>128 or any(unicodedata.category(c) in {'Cc','Cs'} for c in result):
        raise ValueError('片段名称和分类须为 1–128 字，不能含控制字符')
    return result


def _identity(value):
    if not isinstance(value,str) or not IDENTITY.fullmatch(value):raise ValueError('个人片段身份无效')
    return value


def _packet_ids(packet):
    _fields(packet,{'kind','schema_version','coordinate_unit','source','ports'},'个人片段数据')
    if (packet['kind']!=PACKET_KIND or type(packet['schema_version']) is not int
            or packet['schema_version']!=2 or packet['coordinate_unit']!='angstrom'):
        raise ValueError('个人库只保存选中原子的独立模板，不能保存完整母体剪贴板数据')
    source=packet['source'];ports=packet['ports']
    ids=source.get('atom_ids') if isinstance(source,dict) else None
    if (not isinstance(ids,list) or not 1<=len(ids)<=500 or ids!=['a'+str(i) for i in range(len(ids))]
            or not isinstance(ports,list) or len(ports)>500):raise ValueError('片段本地原子或端口身份无效')
    mapping={}
    for i,port in enumerate(ports):
        if (not isinstance(port,dict) or port.get('id')!='p'+str(i)
                or not isinstance(port.get('inside_id'),str) or port['inside_id'] not in ids):
            raise ValueError('片段端口与本地原子不匹配')
        mapping[port['id']]=port['inside_id']
    return ids,mapping


def validate_entry(value):
    """Metadata only; complete packet checks remain in model_fragment."""
    _fields(value,{'id','name','category','packet','active_atom_id','active_port_id'},'个人片段')
    identity=_identity(value['id']);name=_text(value['name']);category=_text(value['category'])
    ids,ports=_packet_ids(value['packet']);atom=value['active_atom_id'];port=value['active_port_id']
    if (not isinstance(atom,str) or atom not in ids or port is not None and (
            not isinstance(port,str) or port not in ports or ports[port]!=atom)):
        raise ValueError('活动原子或活动端口与片段不匹配')
    return dict(id=identity,name=name,category=category,packet=copy.deepcopy(value['packet']),
                active_atom_id=atom,active_port_id=port)


def empty_library():
    return dict(kind=KIND,schema_version=1,categories=[],fragments=[])


def validate_metadata(value):
    try:_encoded(value)
    except UnicodeError as exc:raise ValueError('片段库文字编码无效') from exc
    _fields(value,{'kind','schema_version','categories','fragments'},'个人片段库')
    if value['kind']!=KIND or type(value['schema_version']) is not int or value['schema_version']!=1:
        raise ValueError('无法识别的个人片段库版本')
    if (not isinstance(value['categories'],list) or len(value['categories'])>1000
            or not isinstance(value['fragments'],list) or len(value['fragments'])>1000):
        raise ValueError('个人片段库的分类或片段数量超过 1000 项')
    categories=[];fragments=[];ids=set();names=set()
    for text in value['categories']:
        category=_text(text)
        if category not in categories:categories.append(category)
    for value in value['fragments']:
        entry=validate_entry(value);key=(entry['category'],entry['name'])
        if entry['id'] in ids or key in names:raise ValueError('个人片段库含重复身份或同分类同名片段')
        ids.add(entry['id']);names.add(key);fragments.append(entry)
        if entry['category'] not in categories:categories.append(entry['category'])
    if len(categories)>1000:raise ValueError('个人片段分类超过 1000 项')
    return dict(kind=KIND,schema_version=1,categories=categories,fragments=fragments)


def make_entry(packet,name,category,*,identity=None,active_atom_id=None,active_port_id=None):
    ids,ports=_packet_ids(packet)
    atom=active_atom_id if active_atom_id is not None else ports.get(active_port_id,ids[0])
    return validate_entry(dict(id=identity if identity is not None else uuid.uuid4().hex,name=name,category=category,packet=packet,
                               active_atom_id=atom,active_port_id=active_port_id))


def put_entry(library,entry,*,replace_id=None):
    base=validate_metadata(library);entry=validate_entry(entry)
    if replace_id is not None:_identity(replace_id)
    known={row['id']:row for row in base['fragments']}
    conflict=next((row['id'] for row in base['fragments']
                   if (row['category'],row['name'])==(entry['category'],entry['name'])),None)
    if replace_id is None:
        if entry['id'] in known or conflict:raise ValueError('已有同身份或同分类同名片段，请改名另存或明确选择替换项')
        base['fragments'].append(entry)
    else:
        if replace_id not in known or conflict not in {None,replace_id} or entry['id'] in known and entry['id']!=replace_id:
            raise ValueError('待替换片段已变化或名称与另一片段冲突，请重新读取后选择')
        entry['id']=replace_id
        base['fragments']=[entry if row['id']==replace_id else row for row in base['fragments']]
    return validate_metadata(base)


def remove_entry(library,identity):
    base=validate_metadata(library)
    if not any(row['id']==identity for row in base['fragments']):raise ValueError('待移除片段已变化，请重新读取')
    base['fragments']=[row for row in base['fragments'] if row['id']!=identity]
    return base


def merge_libraries(current,incoming,*,replacements=None,skip_ids=()):
    base=validate_metadata(current);add=validate_metadata(incoming)
    if replacements is not None and not isinstance(replacements,dict):raise ValueError('导入替换选择须绑定明确片段身份')
    replacements=dict(replacements or {})
    for target in replacements.values():_identity(target)
    incoming_ids={row['id'] for row in add['fragments']}
    if (not isinstance(skip_ids,(list,tuple,set)) or any(not isinstance(i,str) or i not in incoming_ids for i in skip_ids)
            or len(set(skip_ids))!=len(skip_ids) or set(replacements)-incoming_ids or set(replacements)&set(skip_ids)):
        raise ValueError('导入选择引用了未知、重复或同时跳过的片段')
    rows=base['fragments'];used=set()
    for entry in add['fragments']:
        if entry['id'] in skip_ids:continue
        conflicts={row['id'] for row in rows if row['id']==entry['id'] or
                   (row['category'],row['name'])==(entry['category'],entry['name'])}
        target=replacements.get(entry['id'])
        if target is not None:
            _identity(target)
            if conflicts!={target} or target in used:raise ValueError('导入替换目标已变化、重复或与名称冲突，请重新选择')
            candidate=dict(entry,id=target);rows=[candidate if row['id']==target else row for row in rows];used.add(target)
        elif conflicts:raise ValueError('导入片段存在身份或同分类同名冲突：'+entry['category']+' / '+entry['name'])
        else:rows.append(entry)
    base['fragments']=rows;base['categories']+=add['categories']
    return validate_metadata(base)


def _checked(value):
    # This call runs in the existing async owner. Qt GUI imports no RDKit.
    try:from . import core
    except ImportError:import core
    return core.chemical_request('model_fragment',action='validate_library',library=value)['library']


class LibraryStore:
    """Call load/commit from the existing async resource guard, not a GUI slot."""
    def __init__(self,path):self.path=Path(path)

    def _read(self):
        path=self.path
        if path.is_symlink():raise ValueError('个人片段库不能通过符号链接覆盖其他文件')
        if not path.exists():return empty_library(),None
        with path.open('rb') as stream:data=stream.read(MAX_BYTES+1)
        if len(data)>MAX_BYTES:raise ValueError('个人片段库超过 16 MiB')
        def constant(value):raise ValueError('个人片段库含非有限数值')
        try:value=json.loads(data,parse_constant=constant)
        except (UnicodeError,json.JSONDecodeError) as exc:raise ValueError('个人片段库不是有效的 UTF-8 JSON') from exc
        return validate_metadata(value),hashlib.sha256(data).hexdigest()

    def load(self):
        value,version=self._read()
        return dict(library=_checked(value),version=version)

    def commit(self,value,expected_version):
        if expected_version is not None and (not isinstance(expected_version,str) or not re.fullmatch(r'[0-9a-f]{64}',expected_version)):
            raise ValueError('个人片段库版本无效，请重新读取')
        candidate=_checked(validate_metadata(value))
        from PySide6.QtCore import QLockFile
        try:from .safety import write_scientific_text
        except ImportError:from safety import write_scientific_text
        self.path.parent.mkdir(parents=True,exist_ok=True)
        lock=QLockFile(str(self.path)+'.lock');lock.setStaleLockTime(0)
        if not lock.tryLock(0):raise ValueError('个人片段库正在被另一窗口保存，请稍后重新读取')
        try:
            _,version=self._read()
            if version!=expected_version:raise ValueError('个人片段库已被另一窗口修改，未覆盖；请重新读取后重试')
            text=json.dumps(candidate,ensure_ascii=False,indent=2,allow_nan=False)+'\n'
            encoded=text.encode('utf-8')
            if len(encoded)>MAX_BYTES:raise ValueError('个人片段库超过 16 MiB')
            revision=write_scientific_text(self.path,text,'Explicit personal fragment library save after chemical validation and locked version comparison')
            after=hashlib.sha256(encoded).hexdigest()
            if hashlib.sha256(self.path.read_bytes()).hexdigest()!=after:raise ValueError('片段库保存后校验不一致，请保留文件并重新读取')
            return dict(library=candidate,version=after,revision=revision)
        finally:lock.unlock()
