"""Actual shared-service handshake, independent of provider version paths."""
from pathlib import Path
import json,hashlib
SHARED_ID='czy.science.local'
BRIDGE_ID='czy.native.bridge'
SUPPORTED_MAJOR=1


def verify_manifest(path,interface_id,major=1,min_minor=0,code=None):
    path=Path(path)
    if not path.is_file():raise ValueError('缺少组件接口版本清单：'+str(path))
    if path.stat().st_size>65536:raise ValueError('接口清单过大')
    value=json.loads(path.read_text(encoding='utf-8'))
    if type(value.get('schema_version')) is not int or value.get('schema_version')!=1 or value.get('interface_id')!=interface_id:raise ValueError('组件接口标识或清单格式不匹配')
    if type(value.get('major')) is not int or type(value.get('minor')) is not int:raise ValueError('组件版本字段无效')
    if value['major']!=major or value['minor']<min_minor:raise ValueError('组件接口版本不兼容：'+str(value.get('major'))+'.'+str(value.get('minor')))
    if code:
        actual=hashlib.sha256(Path(code).read_bytes()).hexdigest()
        if actual!=value.get('bridge_sha256'):raise ValueError('已登记兼容组件代码发生变化；请先重新验收接口')
    return value


def require_shared(root=None):
    root=Path(root or Path(__file__).resolve().parent)
    manifest=verify_manifest(root/'interface.json',SHARED_ID,SUPPORTED_MAJOR)
    # Verify code declaration agrees with the contract being accepted.
    if root==Path(__file__).resolve().parent:
        from . import INTERFACE_VERSION
        if INTERFACE_VERSION!=manifest['major']:raise ValueError('组件代码与接口版本声明不一致')
    return manifest


def require_bridge(root):
    root=Path(root)
    return verify_manifest(root/'services/gromacs_view_interface.json',BRIDGE_ID,
        SUPPORTED_MAJOR,code=root/'services/gromacs_view_bridge.py')
