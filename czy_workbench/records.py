"""Read-only history discovery, comparison and explicit portable result packages."""
from pathlib import Path
import hashlib
import html
import json
import math
import zipfile
from .core import sha256


def discover(parent, limit=2000):
    parent=Path(parent).expanduser()
    files=sorted(parent.glob('*/run.json')) if parent.is_dir() else []
    records=[];errors=[]
    for file in files[:limit]:
        try:
            if file.stat().st_size>16*1024*1024:raise ValueError('Run record exceeds 16 MiB')
            def finite_float(token):
                value=float(token)
                if not math.isfinite(value):raise ValueError('Nonfinite JSON number: '+token)
                return value
            record=json.loads(file.read_text(),parse_float=finite_float,parse_constant=lambda token:(_ for _ in ()).throw(ValueError('Nonfinite JSON value: '+token)))
            if not isinstance(record,dict) or not all(k in record for k in ('id','kind','status')):raise ValueError('Missing record fields')
            if any(not isinstance(record[k],str) for k in ('id','kind','status')):raise ValueError('Invalid run identity or status')
            if not isinstance(record.get('environment',{}),dict):raise ValueError('Invalid recorded environment')
            if any(not isinstance(record.get(key,[]),list) or any(not isinstance(v,dict) for v in record.get(key,[])) for key in ('inputs','generated_inputs','observations','output_artifacts')):
                raise ValueError('Invalid recorded evidence')
            from .schema import normalize_record
            record=normalize_record(record)
            record['directory']=str(file.parent.resolve())
            record['record_sha256']=sha256(file)
            from .scientific_workflow import state
            try:record['scientific_workflow']=state(file.parent)
            except (OSError,ValueError,KeyError) as exc:record['scientific_workflow']={'errors':[str(exc)],'scientific_review':'invalid_evidence'}
            if record['status']=='running':
                record['observed_status']='requires_reconciliation'
                record['reconciliation_note']='Persisted running state; no process liveness or completion inferred, no resubmission.'
            records.append(record)
        except (OSError,ValueError) as exc:errors.append({'path':str(file),'error':str(exc)})
    if len(files)>limit:errors.append({'path':str(parent),'error':'History limit reached; select a smaller directory'})
    return records,errors


def compare(first,second):
    keys=('kind','task_mode','compute_backend','threads','program','program_sha256','arguments','steps','inputs','generated_inputs','environment','status','output_validation','method_validation','observations','tool_versions')
    return {'first':first['id'],'second':second['id'],
            'differences':{k:{'first':first.get(k),'second':second.get(k)} for k in keys if first.get(k)!=second.get(k)},
            'scope':'Recorded inputs, methods and outputs; differences are not significance or efficacy claims'}


def portable_package(record,destination,include_large=False):
    root=Path(record['directory']).resolve();destination=Path(destination).resolve()
    if destination.exists():raise ValueError('目标文件已存在，请另选名称')
    if destination.is_relative_to(root):raise ValueError('导出包不能放入正在打包的运行目录')
    if not (root/'run.json').is_file():raise ValueError('缺少运行记录')
    if include_large is False: size_limit=25*1024*1024
    else:size_limit=2*1024*1024*1024
    included=[];excluded=[];total=0
    for path in sorted(root.rglob('*')):
        if path.is_symlink():excluded.append({'path':str(path.relative_to(root)),'reason':'symlink not followed'});continue
        if not path.is_file():continue
        if not path.resolve().is_relative_to(root):raise ValueError('运行文件位于目录之外')
        relative=path.relative_to(root).as_posix();size=path.stat().st_size
        if size>size_limit or total+size>2*1024*1024*1024:
            excluded.append({'path':relative,'size':size,'reason':'size limit; original retained'});continue
        total+=size;included.append((path,relative,size,sha256(path)))
    if not any(x[1]=='run.json' for x in included):raise ValueError('运行记录超过包限制')
    manifest={'schema_version':1,'run_id':record['id'],'files':[{'path':rel,'size':size,'sha256':digest} for _,rel,size,digest in included],
              'excluded':excluded,'scope':'Data package only; software, force-field licenses and original external paths require separate provisioning'}
    destination.parent.mkdir(parents=True,exist_ok=True)
    temporary=destination.with_name(destination.name+'.partial')
    try:
        with zipfile.ZipFile(temporary,'x',compression=zipfile.ZIP_DEFLATED) as archive:
            for path,relative,_,digest in included:
                if sha256(path)!=digest:raise ValueError('打包期间输入发生变化')
                archive.write(path,'run/'+relative)
                if sha256(path)!=digest:raise ValueError('打包期间输入发生变化')
            archive.writestr('manifest.json',json.dumps(manifest,ensure_ascii=False,indent=2,allow_nan=False))
        # Exclusive final publication: never overwrite a destination created meanwhile.
        import os
        os.link(temporary,destination)
        temporary.unlink()
    finally:temporary.unlink(missing_ok=True)
    return manifest


def report_html(records,title='CZY MolCpmpass 科研运行报告',notes=''):
    escape=lambda value:html.escape(str(value))
    def table(headers,rows):
        return '<table><thead><tr>'+''.join('<th>'+escape(v)+'</th>' for v in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+escape(v)+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table>'
    sections=[]
    states={'process_succeeded':'程序执行完成','process_failed':'程序执行失败','output_checks_failed':'输出检查未通过','timed_out':'已超时','cancelled':'已取消','prepared':'仅准备输入','running':'记录为运行中，需核对'}
    for record in records:
        summary=[('任务类型',record.get('kind','未记录')),('执行状态',states.get(record.get('status'),record.get('status','未记录'))),
                 ('状态观察',record.get('observed_status','')),('开始记录',record.get('created_utc','未记录')),
                 ('结束记录',record.get('finished_utc','未记录')),('计算模式',record.get('task_mode','未记录')),
                 ('计算后端',record.get('compute_backend','未记录')),('科学审核','未自动认证；需要独立研究审核')]
        content='<h2>'+escape(record['id'])+'</h2>'+table(['项目','记录'],summary)
        content+='<h3>方法与运行参数</h3>'+table(['项目','记录'],[
            ('程序',record.get('program','未记录')),('程序 SHA256',record.get('program_sha256','未记录')),
            ('参数',' '.join(map(str,record.get('arguments',[])))),('线程数',record.get('threads','未记录')),
            ('环境','; '.join(str(k)+'='+str(v) for k,v in record.get('environment',{}).items()))])
        method=record.get('method_validation') or {}
        from .scientific_workflow import state
        try:workflow=state(record['directory'])
        except (OSError,ValueError,KeyError) as exc:workflow={'errors':[str(exc)],'scientific_review':'invalid_evidence'}
        content+='<h3>重建、诊断与人工审核</h3><pre>'+escape(json.dumps(workflow,ensure_ascii=False,indent=2))+'</pre>'
        content+='<h3>方法数值验收</h3><p>'+escape(method.get('status','历史记录未配置'))+'</p>'
        for v in method.get('observations',[]):
            content+='<p>'+escape(v.get('path',''))+' · '+escape(v.get('status',''))+': '+escape('; '.join(v.get('errors',[])+v.get('limitations',[])))+'</p>'
        tools=record.get('tool_versions',{})
        if tools:content+='<h3>实际工具版本</h3>'+table(['工具','版本观察','SHA256'],[(k,v.get('version','未记录'),v.get('sha256','')) for k,v in tools.items()])
        check=record.get('output_validation') or {}
        content+='<h3>输出质量与限制</h3><p>'+escape(check.get('status','此历史记录未配置质量检查'))+'</p>'
        content+='<p>'+escape(check.get('scope','仅记录执行事实，不自动证明收敛或科研结论'))+'</p>'
        if check.get('errors'):content+='<ul>'+''.join('<li>'+escape(v)+'</li>' for v in check['errors'])+'</ul>'
        values=[]
        for observation in record.get('observations',[]):
            values.extend((observation.get('path',''),i+1,v,'hartree',observation.get('program_ended',False),observation.get('scf_failure',False)) for i,v in enumerate(observation.get('energies_hartree',[])))
        if values:content+='<h3>原始结果中的能量记录</h3>'+table(['来源文件','记录序号','能量','单位','结束标记','SCF 失败标记'],values)
        else:content+='<p>本摘要没有可用的能量记录；不补造缺失数值。其他数值请查看运行数据包。</p>'
        inputs=record.get('inputs',[])
        if inputs:content+='<h3>输入证据</h3>'+table(['来源','暂存路径','SHA256'],[(v.get('source',''),v.get('staged',''),v.get('sha256','')) for v in inputs])
        refs=record.get('validated_references',[])
        if refs:content+='<h3>外部计算数据与引用证据</h3>'+table(['输入引用','来源','SHA256'],[(v.get('reference',''),v.get('source',''),v.get('sha256','')) for v in refs])
        snapshots=record.get('project_input_snapshots',[])
        if snapshots:content+='<h3>旧工作流原文件保护</h3>'+table(['原文件','保护副本','SHA256'],[(v['source'],v['snapshot'],v['sha256']) for v in snapshots])
        for v in record.get('project_input_changes',[]):content+='<p>已记录变更：'+escape(v['source'])+'；原始快照保留；差异文件 '+escape(v.get('diff','二进制差异，按哈希核对'))+'</p>'
        generated=record.get('generated_inputs',[])
        if generated:content+='<h3>生成的输入副本</h3>'+table(['运行内路径','SHA256'],[(v.get('staged',''),v.get('sha256','')) for v in generated])
        outputs=record.get('output_artifacts',[])
        if outputs:content+='<h3>经过检查的产物</h3>'+table(['运行内路径','字节数','SHA256'],[(v.get('path',''),v.get('size',''),v.get('sha256','')) for v in outputs])
        sections.append(content)
    return '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><title>'+escape(title)+'</title><style>body{font-family:sans-serif;line-height:1.6;margin:2em;color:#111}table{border-collapse:collapse;width:100%;margin:1em 0}th,td{border:1px solid #d9d9d9;padding:8px;text-align:left;overflow-wrap:anywhere}th{background:#e4eaf0}h1,h2,h3{color:#111}</style></head><body><h1>'+escape(title)+'</h1><p>报告为可编辑的运行事实摘要。进程成功、输出检查和科研结论分别判断；未自动认证科研有效性。所有数值保持来源单位，缺失字段明确说明。</p><p>'+escape(notes)+'</p>'+''.join(sections)+'</body></html>'


def import_package(archive_path,parent):
    """Verify and extract a data package into a fresh directory, without execution."""
    import shutil
    import stat
    import uuid
    archive_path=Path(archive_path);parent=Path(parent).resolve()
    target=parent/('imported_'+uuid.uuid4().hex)
    with zipfile.ZipFile(archive_path) as archive:
        infos=archive.infolist()
        if len(infos)>2001 or len({i.filename for i in infos})!=len(infos):raise ValueError('包文件数量过多或有重复路径')
        if sum(i.file_size for i in infos)>2*1024*1024*1024:raise ValueError('包解压后超过2 GiB')
        if 'manifest.json' not in archive.namelist():raise ValueError('缺少包清单')
        manifest_info=archive.getinfo('manifest.json')
        if manifest_info.file_size>2*1024*1024:raise ValueError('包清单过大')
        manifest=json.loads(archive.read('manifest.json'))
        if manifest.get('schema_version')!=1:raise ValueError('不支持此包版本')
        if 'dependencies' in manifest:
            from .dependencies import validate
            validate(manifest['dependencies'])
        kind=manifest.get('package_kind','run')
        if kind not in ('run','project'):raise ValueError('Unsupported package kind')
        prefix=kind+'/'
        files=manifest.get('files',[])
        expected={}
        for item in files:
            name=item['path'];path=Path(name)
            if path.is_absolute() or '..' in path.parts or '\\' in name or ':' in name or path.as_posix()!=name or name in expected:raise ValueError('无效或重复包路径')
            expected[name]=item
        if kind=='run' and 'run.json' not in expected:raise ValueError('缺少运行记录')
        if set(archive.namelist())!={'manifest.json',*(prefix+name for name in expected)}:raise ValueError('包文件与清单不一致')
        for name,item in expected.items():
            info=archive.getinfo(prefix+name)
            if stat.S_ISLNK(info.external_attr>>16) or info.file_size!=item['size']:raise ValueError('文件类型或大小不一致')
            if info.flag_bits&1:raise ValueError('此导入不接受加密 ZIP')
        parent.mkdir(parents=True,exist_ok=True);target.mkdir(exist_ok=False)
        try:
            for name,item in expected.items():
                destination=target/name;destination.parent.mkdir(parents=True,exist_ok=True)
                digest=hashlib.sha256()
                with archive.open(prefix+name) as source,destination.open('xb') as output:
                    for chunk in iter(lambda:source.read(1024*1024),b''):
                        digest.update(chunk);output.write(chunk)
                if digest.hexdigest()!=item['sha256']:raise ValueError('文件哈希不匹配：'+name)
            manifest_target=target/'package_manifest.json'
            if manifest_target.exists():manifest_target=target/('package_manifest-'+uuid.uuid4().hex+'.json')
            manifest_target.write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
            provenance=target/'import_provenance.json'
            if provenance.exists():provenance=target/('import-receipt-'+uuid.uuid4().hex+'.json')
            provenance.write_text(json.dumps({'archive_sha256':sha256(archive_path),'source_archive':str(archive_path.resolve()),'execution_permitted':False,'scope':'Read-only review import; original run.json retained unchanged'},ensure_ascii=False,indent=2))
            if manifest.get('dependencies'):
                from .dependencies import check
                from .core import atomic_json
                atomic_json(target/'dependency_check.json',check(manifest['dependencies'],target))
        except Exception:
            shutil.rmtree(target)
            raise
    return target


def _portable_project_unlocked(project,destination,include_large=False,max_file_mb=25):
    """Portable project data; explicit exclusions and immutable source hashes."""
    import os
    root=Path(project).expanduser().resolve(strict=True);destination=Path(destination).absolute()
    from .core import ROOT
    if root==ROOT or ROOT.is_relative_to(root):raise ValueError('请选择科研项目目录，不能打包软件安装目录或其父目录')
    if destination.exists():raise FileExistsError(destination)
    excluded=[];included=[];total=0
    for path in sorted(root.rglob('*')):
        relative=path.relative_to(root).as_posix()
        if path.is_symlink():excluded.append({'path':relative,'reason':'symbolic link; original retained'});continue
        if not path.is_file():continue
        if path==destination or path.name.endswith('.partial'):continue
        if any(part in {'backups','.git','__pycache__'} for part in path.relative_to(root).parts):
            excluded.append({'path':relative,'reason':'backup or application cache'});continue
        size=path.stat().st_size
        if (not include_large and size>max_file_mb*1024*1024) or total+size>2*1024*1024*1024 or len(included)>=2000:
            excluded.append({'path':relative,'size':size,'reason':'package size/file limit; original retained'});continue
        total+=size;included.append((path,relative,size,sha256(path)))
    if not included:raise ValueError('项目没有可打包的数据')
    from .dependencies import build
    dependency_manifest=build(root,[rel for _,rel,_,_ in included])
    manifest={'schema_version':1,'dependencies':dependency_manifest,'package_kind':'project','project_name':root.name,
        'files':[{'path':rel,'size':size,'sha256':digest} for _,rel,size,digest in included],
        'excluded':excluded,'large_files_explicitly_included':include_large,
        'scope':'Data only. Software, external file references and licensed parameter libraries are separately provisioned. Imports are view-only.'}
    destination.parent.mkdir(parents=True,exist_ok=True);temporary=destination.with_name(destination.name+'.partial')
    try:
        with zipfile.ZipFile(temporary,'x',compression=zipfile.ZIP_DEFLATED) as archive:
            for path,relative,_,digest in included:
                if sha256(path)!=digest:raise ValueError('项目数据在打包期间改变')
                archive.write(path,'project/'+relative)
                if sha256(path)!=digest:raise ValueError('项目数据在打包期间改变')
            archive.writestr('manifest.json',json.dumps(manifest,ensure_ascii=False,indent=2,allow_nan=False))
        os.link(temporary,destination)
    finally:temporary.unlink(missing_ok=True)
    return manifest


def portable_project(project,destination,include_large=False,max_file_mb=25):
    from .execution import ProjectLock
    from .core import ROOT
    root=Path(project).expanduser().resolve(strict=True)
    if root==ROOT or ROOT.is_relative_to(root):raise ValueError('请选择科研项目目录，不能打包软件安装目录或其父目录')
    lease=ProjectLock()
    try:
        if not lease.acquire(root):raise ValueError('已有本地计算运行中；请结束后再生成一致的项目包')
        return _portable_project_unlocked(root,destination,include_large,max_file_mb)
    finally:lease.release()
