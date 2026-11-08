"""Generic existing-result import and endpoint analysis for CZY Gromacs View.

All calculations use immutable source files and a fresh run directory. Qt is lazy
so validation and result parsing can be regression tested without a display.
"""
from pathlib import Path
import csv
import datetime as dt
import json
import math
import os
import re
import shlex
import shutil
import sys
import uuid

SCHEMA = 1

def read_json(path, default=None):
    p=Path(path)
    return json.loads(p.read_text()) if p.exists() else ({} if default is None else default)

def write_json(path, data):
    p=Path(path); p.parent.mkdir(parents=True, exist_ok=True)
    tmp=p.with_suffix(p.suffix+'.tmp'); tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2)); tmp.replace(p)

_TRAJECTORY_BOUNDS_CACHE={}
def trajectory_bounds(gmx,path):
    """Read actual stored first/last times; never infer them from nsteps or assume t=0."""
    import subprocess
    p=Path(path).resolve();stat=p.stat();key=(str(gmx),str(p),stat.st_mtime_ns,stat.st_size)
    if key not in _TRAJECTORY_BOUNDS_CACHE:
        result=subprocess.run([str(gmx),'check','-f',str(p)],capture_output=True,text=True,timeout=30,cwd=p.parent)
        if result.returncode:raise ValueError('GROMACS 无法检查轨迹时间范围：'+result.stderr[-1200:])
        times=[float(v) for v in re.findall(r'(?:Reading|Last)\s+frame\s+\d+\s+time\s+([0-9eE+\-.]+)',result.stdout+result.stderr)]
        if not times or any(not math.isfinite(t) for t in times):raise ValueError('未能从 gmx check 读取可靠的轨迹起止时间')
        _TRAJECTORY_BOUNDS_CACHE[key]=(times[0],times[-1])
    return _TRAJECTORY_BOUNDS_CACHE[key]

def settings_path(project): return Path(project)/'analysis/mmpbsa_settings.json'

def default_settings(window):
    project=Path(window.project_path_input.text().strip()).expanduser()
    value={'schema':SCHEMA,'backend':'gromacs','temperature':300.,'preserve_orientation':False,'open_analyzer_on_completion':True,'frame_mode':'auto','output_parent':'','reference_pdb':'',
           'gmx':window.gmx_path_input.text().strip() or 'gmx','tpr':str(project/'md.tpr'),'trajectory':str(project/'md.xtc'),
           'topology':str(project/'topol.top'),'index':window.analysis_index_input.text().strip() or str(project/'index.ndx'),
           'complex_topology':'','receptor_topology':'','ligand_topology':'','amber_trajectory':'',
           'input_file':str(project/'analysis/mmpbsa.in')}
    from czy_workbench.settings import load_envelope
    saved=settings_path(project)
    value.update(load_envelope(saved) if saved.exists() else {})
    # Visible group controls are authoritative, including edits since settings were saved.
    value['receptor_id']=window.external_mmpbsa_receptor_id_input.text().strip()
    value['ligand_id']=window.external_mmpbsa_partner_id_input.text().strip()
    return value

def parse_index(path):
    groups=[]; current=None
    for raw in Path(path).read_text().splitlines():
        line=raw.split(';',1)[0].strip()
        if not line: continue
        if line.startswith('[') and line.endswith(']'):
            current={'id':len(groups),'name':line[1:-1].strip(),'atoms':[]}; groups.append(current)
        elif current is not None:
            try: current['atoms'].extend(int(n) for n in line.split())
            except ValueError: raise ValueError('index 含非整数原子编号')
    return groups

def validate_groups(path, receptor, ligand):
    if not str(receptor).isdigit() or not str(ligand).isdigit(): raise ValueError('请选择明确的受体、配体 index 组号')
    groups=parse_index(path); ids=[int(receptor),int(ligand)]
    if ids[0]==ids[1]: raise ValueError('受体和配体不能选择同一组')
    if any(i<0 or i>=len(groups) for i in ids): raise ValueError('组号不存在；请先检查 index 组')
    a,b=[groups[i] for i in ids]
    for group in (a,b):
        atoms=group['atoms']
        if not atoms or min(atoms)<1: raise ValueError(f"{group['name']} 为空或含无效原子编号")
        if len(atoms)!=len(set(atoms)): raise ValueError(f"{group['name']} 含重复原子编号")
        if group['name'].strip().lower() in {'water','sol','ions','ion','solvent','solv','water_and_ions'}:
            raise ValueError(f"{group['name']} 是水/离子组，不能直接用于此端点结合能流程")
    overlap=set(a['atoms']) & set(b['atoms'])
    if overlap: raise ValueError(f"受体 {a['name']} 与配体 {b['name']} 重叠 {len(overlap)} 个原子。需建立互不重叠的组；不能用包含配体的 SOLU/System 作为受体。")
    return {'receptor_name':a['name'],'ligand_name':b['name'],'receptor_atoms':len(a['atoms']),'ligand_atoms':len(b['atoms'])}

def pairs2_files(path, seen=None, include_dirs=None):
    """Conservative check, including locally resolvable topology includes."""
    seen=set() if seen is None else seen; p=Path(path).resolve()
    if p in seen: return []
    seen.add(p); found=[]; section=''
    if include_dirs is None:
        include_dirs=[Path(x) for x in os.environ.get('GMXLIB','').split(os.pathsep) if x]+[Path(__file__).resolve().parent/'runtime/gromacs/share/gromacs/top']
    for line in p.read_text(errors='replace').splitlines():
        include=re.match(r'\s*#include\s+["<]([^">]+)',line)
        if include:
            candidates=[p.parent/include[1]]+[base/include[1] for base in include_dirs]
            child=next((q for q in candidates if q.is_file()),None)
            if child is None: raise ValueError('找不到拓扑 include：'+include[1]+'；请提供完整拓扑目录和正确的 GROMACS 力场库')
            found.extend(pairs2_files(child,seen,include_dirs))
        clean=line.split(';',1)[0].strip()
        if clean.startswith('['): section=clean.strip('[] ').lower()
        elif section=='pairs' and clean and not clean.startswith('#'):
            parts=clean.split()
            if len(parts)>=3 and parts[2]=='2': found.append(str(p)); break
    return sorted(set(found))

def gromacs_temperature(text, temperature):
    if not re.search(r'&general\b',text,re.I):raise ValueError('缺少 &general')
    from czy_endpoint_decomposition import set_namelist_values
    return set_namelist_values(text,'general',{'temperature':float(temperature)})

def input_properties(text):
    from czy_endpoint_decomposition import uncomment
    clean='\n'.join(uncomment(l) for l in text.splitlines())
    blocks={m[1].lower():m[2] for m in re.finditer(r'&([a-zA-Z0-9_]+)\b(.*?)(?:^\s*/|/\s*$)',clean,re.M|re.S)}
    if 'general' not in blocks or not ({'pb','gb'} & blocks.keys()): raise ValueError('输入需包含 &general 和 &pb 或 &gb')
    if {'pb','gb'}<=blocks.keys(): raise ValueError('此界面每次运行选择 PB 或 GB 一种方法，分别保存以便比较')
    def num(key,default,block='pb'):
        m=re.search(r'\b'+key+r'\s*=\s*([-+0-9.eEdD]+)',blocks.get(block,''),re.I)
        return float(m[1].replace('d','e').replace('D','E')) if m else default
    membrane=num('memopt',0)>0
    if 'decomp' in blocks and num('idecomp',0,'decomp') not in (1,2,3,4): raise ValueError('残基分解需要有效的 idecomp=1/2/3/4')
    if membrane and num('mctrdz',0)==0: raise ValueError('膜 PB 的 mctrdz=0 在当前 AMBER 中使用蛋白中心。请设置实际膜中心和厚度，并保持轨迹的膜方向。')
    return {'method':'PB' if 'pb' in blocks else 'GB','membrane':membrane,'eneopt':num('eneopt',2),
            'entropy':num('entropy',0,'general')!=0,'blocks':list(blocks),'decomposition':'decomp' in blocks,'idecomp':int(num('idecomp',0,'decomp'))}

def validate_settings(settings):
    s=dict(settings)
    if s.get('backend') not in {'gromacs','amber'}: raise ValueError('未知 MMPBSA 后端')
    keys=['input_file']+(['tpr','trajectory','topology','index'] if s['backend']=='gromacs' else ['complex_topology','receptor_topology','ligand_topology','amber_trajectory'])
    for key in keys:
        if not s.get(key) or not Path(s[key]).expanduser().is_file(): raise ValueError(f'缺少 {key} 文件：{s.get(key, "")}')
        s[key]=str(Path(s[key]).expanduser().resolve())
    if s['backend']=='amber':
        with Path(s['amber_trajectory']).open('rb') as stream:header=stream.read(4)
        if header not in (b'CDF\x01',b'CDF\x02'):
            raise ValueError('原始 AMBER 检查点输入需要经典 AMBER NetCDF（NC）轨迹；MDCRD/NetCDF4 请先用 cpptraj 转换。')
    if not 0<float(s.get('temperature',300))<1000: raise ValueError('温度必须为 0–1000 K 之间的数值')
    s['input_properties']=input_properties(Path(s['input_file']).read_text())
    mode=s.get('frame_mode','auto')
    if mode not in {'auto','batch','sequential'}: raise ValueError('未知逐帧运行方式')
    if s['backend']=='amber' and s['input_properties']['decomposition'] and s['input_properties']['idecomp'] not in (1,2):
        raise ValueError('原始 AMBER 通用分析当前支持逐残基 idecomp=1/2；逐对分解请使用原生支持的独立流程。')
    if mode=='auto': mode='sequential' if s['backend']=='amber' and (s['input_properties']['membrane'] or s['input_properties']['decomposition']) else 'batch'
    s['frame_mode']=mode
    if s['backend']=='gromacs' and mode=='sequential': raise ValueError('逐帧检查点模式用于原始 AMBER 后端；GROMACS 后端保留原生批量运行。')
    if s['backend']=='amber' and s['input_properties']['decomposition'] and mode!='sequential':
        from czy_endpoint_decomposition import number
        text=Path(s['input_file']).read_text()
        if int(number(text,'startframe',1))!=int(number(text,'endframe',9999999)):
            raise ValueError('原始 AMBER 多帧残基分解请选择“自动”或“逐帧检查点”，以保留完整的通用图形数据。')
    if s['input_properties']['membrane'] and not s.get('preserve_orientation'):
        raise ValueError('膜 PB 必须使用保持膜法向和中心的轨迹，并勾选保持膜方向')
    if s['backend']=='gromacs':
        s['groups']=validate_groups(s['index'],s['receptor_id'],s['ligand_id'])
        include_dirs=[Path(x) for x in os.environ.get('GMXLIB','').split(os.pathsep) if x]
        if s.get('gmx') and Path(s['gmx']).is_file(): include_dirs.append(Path(s['gmx']).resolve().parents[1]/'share/gromacs/top')
        include_dirs.append(Path(__file__).resolve().parent/'runtime/gromacs/share/gromacs/top')
        if pairs2_files(s['topology'],include_dirs=include_dirs):
            raise ValueError('GROMACS 拓扑含 [pairs] function 2，当前 gmx_MMPBSA/ParmEd 不能可靠反向转换混合 1–4 参数。请选择原始 AMBER 拓扑后端并提供匹配的三份拓扑和复合物轨迹；不要删除这些参数。')
        if s['input_properties']['membrane']:
            raise ValueError('当前安装的 gmx_MMPBSA 膜方向处理未验证。膜 PB 请使用原始 AMBER 拓扑后端和预先保持膜方向的轨迹。')
    elif s.get('index') and Path(s['index']).is_file() and s.get('receptor_id') and s.get('ligand_id'):
        s['groups']=validate_groups(s['index'],s['receptor_id'],s['ligand_id'])
    return s

def parse_delta_csv(path):
    rows=list(csv.reader(Path(path).read_text().splitlines())); header=None; result=[]; active=False
    for row in rows:
        if not row or not any(x.strip() for x in row): continue
        if row[0].strip().lower().startswith('delta energy terms'): active=True; header=None; continue
        if not active: continue
        if row[0].strip().lower().startswith('frame'):
            header=[x.strip() for x in row]; continue
        if header and len(row)>=len(header):
            try:
                value={k:float(v) for k,v in zip(header,row)}
                if all(math.isfinite(v) for v in value.values()): result.append(value)
            except ValueError:
                if result: break
    if not result: raise ValueError('未找到逐帧 DELTA 能量；请检查计算是否完成及 CSV 格式')
    return result

def summarize_run(run_dir):
    p=Path(run_dir); rows=parse_delta_csv(p/'per_frame_energies.csv')
    keys=[k for k in rows[0] if not k.lower().startswith('frame')]; summary={}
    for key in keys:
        values=[r[key] for r in rows]; n=len(values); mean=sum(values)/n
        sd=(sum((v-mean)**2 for v in values)/(n-1))**.5 if n>1 else None
        summary[key]={'mean_kcal_mol':mean,'sd_kcal_mol':sd,'mean_kJ_mol':mean*4.184,'frames':n}
    write_json(p/'energy_summary.json',{'components':summary,'uncertainty':'SD describes frame dispersion; correlated frames are not independent replicas. No convergence inferred.'})
    total=next((k for k in keys if 'TOTAL' in k.upper()),None)
    if total:
        cumulative=0.; lines=['@ title "Endpoint energy estimate"','@ xaxis label "Saved frame"','@ yaxis label "Energy (kcal/mol)"','@ s0 legend "Per frame"','@ s1 legend "Cumulative mean"']
        for i,row in enumerate(rows):
            cumulative+=row[total]; lines.append(f'{row[next(iter(row))]} {row[total]} {cumulative/(i+1)}')
        (p/'delta_energy.xvg').write_text('\n'.join(lines)+'\n')
    return rows,summary

def restore_group_controls(window):
    project=window.project_path_input.text().strip()
    if not project: return
    s=read_json(settings_path(project))
    for key,field in [('receptor_id',window.external_mmpbsa_receptor_id_input),('ligand_id',window.external_mmpbsa_partner_id_input)]:
        field.setText(str(s.get(key,'')))
    # No fixed IDs: prefer configured group names only if unambiguous and disjoint.
    if not s:
        index=window.analysis_index_input.text().strip() or str(Path(project)/'index.ndx')
        if Path(index).exists():
            groups=parse_index(index)
            for name,field in [(window.receptor_group_input.text(),window.external_mmpbsa_receptor_id_input),(window.partner_group_input.text(),window.external_mmpbsa_partner_id_input)]:
                hits=[g for g in groups if g['name']==name]
                if len(hits)==1: field.setText(str(hits[0]['id']))

def configure(window):
    from PySide6.QtWidgets import QDialog,QVBoxLayout,QFormLayout,QHBoxLayout,QLabel,QLineEdit,QPushButton,QFileDialog,QComboBox,QPlainTextEdit,QCheckBox,QDialogButtonBox,QMessageBox,QScrollArea,QWidget
    if not window.project_path_input.text().strip(): QMessageBox.warning(window,'缺少项目路径','请先设置分析工作目录');return False
    try: s=default_settings(window)
    except Exception as e: QMessageBox.warning(window,'设置读取失败',str(e)); return False
    d=QDialog(window);d.setWindowTitle('MMPBSA 设置：输入、参数与后端');d.resize(950,850)
    layout=QVBoxLayout(d); hint=QLabel('已有 MD 结果无需重新对接或扫描 HETATM。\n受体与配体必须互不重叠；膜体系需要匹配的膜中心、厚度和轨迹方向。'); hint.setWordWrap(True);layout.addWidget(hint)
    form=QFormLayout(); backend=QComboBox();backend.addItem('GROMACS → gmx_MMPBSA','gromacs');backend.addItem('原始 AMBER 拓扑 → MMPBSA.py','amber');backend.setCurrentIndex(0 if s['backend']=='gromacs' else 1);form.addRow('计算后端',backend)
    scroll=QScrollArea();scroll.setWidgetResizable(True); container=QWidget();path_form=QFormLayout(container);fields={};rowwidgets={}
    for key,label in [('tpr','运行结构 TPR'),('trajectory','轨迹 XTC/TRR'),('topology','GROMACS TOP'),('index','index NDX'),('complex_topology','复合物 PRMTOP'),('receptor_topology','受体 PRMTOP'),('ligand_topology','配体 PRMTOP'),('amber_trajectory','复合物轨迹 NC（AMBER NetCDF）')]:
        row=QWidget(); h=QHBoxLayout(row);h.setContentsMargins(0,0,0,0);f=QLineEdit(s.get(key,''));b=QPushButton('选择…');h.addWidget(f);h.addWidget(b);fields[key]=f;lbl=QLabel(label);path_form.addRow(lbl,row);rowwidgets[key]=(lbl,row)
        def browse(_=False,field=f):
            name,_=QFileDialog.getOpenFileName(d,'选择分析输入',field.text() or str(Path.home()))
            if name: field.setText(name)
        b.clicked.connect(browse)
    scroll.setWidget(container);layout.addLayout(form);layout.addWidget(scroll,2)
    def visibility():
        gmx=backend.currentData()=='gromacs'
        for k,pair in rowwidgets.items():
            for w in pair: w.setVisible((k in {'tpr','trajectory','topology','index'})==gmx)
    backend.currentIndexChanged.connect(visibility);visibility()
    controls=QFormLayout(); rid=QLineEdit(str(s.get('receptor_id','')));lid=QLineEdit(str(s.get('ligand_id','')));temp=QLineEdit(str(s['temperature']));orientation=QCheckBox('轨迹已使膜法向沿 Z，膜中心与 mctrdz 一致；禁止 RMS 拟合');orientation.setChecked(s['preserve_orientation']);controls.addRow('受体 index 组号（GROMACS）',rid);controls.addRow('配体 index 组号（GROMACS）',lid);controls.addRow('温度 K（用于本次计算）',temp);controls.addRow(orientation);layout.addLayout(controls)
    auto_analysis=QCheckBox('计算完成后自动打开分析窗口');auto_analysis.setObjectName('mmpbsa_auto_open_analyzer');auto_analysis.setChecked(s.get('open_analyzer_on_completion',True));layout.addWidget(auto_analysis)
    extra=QFormLayout();frame_mode=QComboBox();frame_mode.addItem('自动（膜 PB/AMBER 分解采用逐帧检查点）','auto');frame_mode.addItem('批量','batch');frame_mode.addItem('逐帧检查点（AMBER）','sequential');frame_mode.setCurrentIndex(max(0,frame_mode.findData(s.get('frame_mode','auto'))));extra.addRow('运行方式',frame_mode)
    output_parent=QLineEdit(s.get('output_parent',''));extra.addRow('结果父目录（可空，使用项目目录）',output_parent)
    reference=QLineEdit(s.get('reference_pdb','') or window.external_snapshot_input.text().strip());extra.addRow('AMBER 映射参考 PDB（可选，复合物原子顺序需匹配）',reference);layout.addLayout(extra)
    editor=QPlainTextEdit(); input_file=Path(s['input_file'])
    editor.setPlainText(input_file.read_text() if input_file.exists() else '&general\n startframe=1, endframe=9999999, interval=1, verbose=1,\n/\n&gb\n igb=5, saltcon=0.15,\n/\n')
    decomposition=QCheckBox('启用逐残基能量分解（TDC / SDC / BDC）');decomposition.setObjectName('mmpbsa_enable_decomposition');decomposition.setChecked(bool(re.search(r'&decomp\b',editor.toPlainText(),re.I)))
    scheme=QComboBox();scheme.setObjectName('mmpbsa_decomposition_scheme');scheme.addItem('2：逐残基，1–4 项归入静电和范德华项',2);scheme.addItem('1：逐残基，1–4 项归入内部能',1);scheme.addItem('3：原生 GROMACS 逐对分解，1–4 归入内部能',3);scheme.addItem('4：原生 GROMACS 逐对分解，1–4 归入静电/范德华',4)
    from czy_endpoint_decomposition import number,configure_decomposition
    scheme.setCurrentIndex(max(0,scheme.findData(int(number(editor.toPlainText(),'idecomp',2)))))
    match=re.search(r'''\bprint_res\s*=\s*['"]([^'"]+)['"]''',editor.toPlainText(),re.I);selection=QLineEdit(match[1] if match else 'all')
    selection.setObjectName('mmpbsa_decomposition_residues')
    decomp_form=QFormLayout();decomp_form.addRow(decomposition);decomp_form.addRow('分解方案',scheme);decomp_form.addRow('残基范围（AMBER：all/编号；GROMACS 可用 within 6）',selection);layout.addLayout(decomp_form)
    def sync_decomp_from_editor():
        from PySide6.QtCore import QSignalBlocker
        text=editor.toPlainText();enabled=bool(re.search(r'&decomp\b',text,re.I))
        with QSignalBlocker(decomposition):decomposition.setChecked(enabled)
        if enabled:
            with QSignalBlocker(scheme):scheme.setCurrentIndex(max(0,scheme.findData(int(number(text,'idecomp',2)))))
            item=re.search(r'''\bprint_res\s*=\s*['"]([^'"]+)['"]''',text,re.I)
            if item:selection.setText(item[1])
    def sync_decomp_from_controls():
        from PySide6.QtCore import QSignalBlocker
        try:
            text=configure_decomposition(editor.toPlainText(),decomposition.isChecked(),scheme.currentData(),selection.text())
            with QSignalBlocker(editor):editor.setPlainText(text)
        except ValueError:pass
    editor.textChanged.connect(sync_decomp_from_editor);decomposition.toggled.connect(sync_decomp_from_controls);scheme.currentIndexChanged.connect(sync_decomp_from_controls);selection.editingFinished.connect(sync_decomp_from_controls)
    layout.addWidget(QLabel('实际参数：帧序号从 1 开始；endframe=9999999 表示全部实际保存帧，interval 为抽帧间隔。'));layout.addWidget(editor,3)
    load=QPushButton('载入已有 mmpbsa.in…');layout.addWidget(load)
    def load_input():
        name,_=QFileDialog.getOpenFileName(d,'载入参数',str(input_file.parent),'Input files (*.in);;All files (*)')
        if name: editor.setPlainText(Path(name).read_text())
    load.clicked.connect(load_input)
    note=QLabel('修改后点保存，再用原页面“运行 MMPBSA”。每次运行独立目录，参数文件不会自动重置。无熵校正时输出端点能量估计。');note.setWordWrap(True);layout.addWidget(note)
    buttons=QDialogButtonBox(QDialogButtonBox.Save|QDialogButtonBox.Cancel);layout.addWidget(buttons)
    def save():
        try:
            t=float(temp.text());actual_input=configure_decomposition(editor.toPlainText(),decomposition.isChecked(),scheme.currentData(),selection.text());input_properties(actual_input)
            if not 0<t<1000: raise ValueError('温度无效')
            s.update({k:f.text().strip() for k,f in fields.items()});s.update(backend=backend.currentData(),temperature=t,preserve_orientation=orientation.isChecked(),receptor_id=rid.text().strip(),ligand_id=lid.text().strip(),open_analyzer_on_completion=auto_analysis.isChecked())
            s.update(frame_mode=frame_mode.currentData(),output_parent=output_parent.text().strip(),reference_pdb=reference.text().strip())
            # Input file is owned by the analysis workspace, never overwrite an external source.
            target=Path(window.project_path_input.text().strip())/'analysis/mmpbsa.in';target.parent.mkdir(parents=True,exist_ok=True)
            if s['backend']=='gromacs': actual_input=gromacs_temperature(actual_input,t)
            target.write_text(actual_input);s['input_file']=str(target.resolve());write_json(settings_path(window.project_path_input.text().strip()),s)
            window.external_mmpbsa_receptor_id_input.setText(s['receptor_id']);window.external_mmpbsa_partner_id_input.setText(s['ligand_id']);d.accept()
        except Exception as e: QMessageBox.warning(d,'无法保存设置',str(e))
    buttons.accepted.connect(save);buttons.rejected.connect(d.reject)
    return d.exec()==QDialog.Accepted

def run(window):
    from PySide6.QtWidgets import QMessageBox
    if window.runner.is_running(): QMessageBox.warning(window,'任务运行中','请先等待当前任务完成');return
    if not window.project_path_input.text().strip():
        QMessageBox.warning(window,'缺少项目路径','请先设置分析工作目录');return
    project=Path(window.project_path_input.text().strip()).expanduser()
    if not settings_path(project).exists() and not configure(window): return
    try:
        s=validate_settings(default_settings(window))
        s['schema']=SCHEMA
        root=Path(__file__).resolve().parent
        s['amber_home']=str(root/'czy_gromacs_extensions/conda_env')
        s['gmx_mmpbsa']=window._tool_command('gmx_MMPBSA','gmx_MMPBSA')
        s['gmx']=window.gmx_path_input.text().strip() or 'gmx'
        output_parent=Path(s['output_parent']).expanduser() if s.get('output_parent') else project/'analysis/mmpbsa_runs'
        run_dir=output_parent/(dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'_'+uuid.uuid4().hex[:6]);run_dir.mkdir(parents=True)
        s['run_dir']=str(run_dir.resolve());s['project']=str(project.resolve());write_json(run_dir/'settings.json',s)
        write_json(project/'analysis/mmpbsa_latest.json',{'run_dir':s['run_dir']})
        write_json(settings_path(project),{k:v for k,v in s.items() if k not in {'run_dir','groups','input_properties'}})
        python=root/'czy_gromacs_extensions/conda_env/bin/python'
        if not python.exists(): python=Path(sys.executable)
        cmd=shlex.join([str(python),'-u',str(root/'czy_endpoint_runner.py'),'--settings',str(run_dir/'settings.json')])
        window.append_log('[INFO] MMPBSA 输入检查通过；结果目录：'+str(run_dir)+'\n')
        window._mmpbsa_pending_analysis={'run_dir':str(run_dir),'auto_open':s.get('open_analyzer_on_completion',True)}
        window._run_external_command(cmd,run_dir,'MMPBSA ('+s['backend']+')')
        if hasattr(window,'log_tab'): window.tabs.setCurrentWidget(window.log_tab)
    except Exception as e: QMessageBox.warning(window,'MMPBSA 输入检查',str(e))

def native_analysis_file(run_dir):
    """Only native gmx_MMPBSA containers belong to gmx_MMPBSA_ana."""
    p=Path(run_dir)
    for name in ['_GMXMMPBSA_info','COMPACT_MMXSA_RESULTS.mmxsa']:
        candidate=p/name
        if candidate.is_file(): return candidate
    for candidate in sorted(p.glob('*_info')):
        if candidate.is_file() and re.search(r"INPUT\[['\"]general['\"]\]\[",candidate.read_text(errors='replace')):return candidate
    return None

def analysis_run_dir(project):
    project=Path(project)
    latest=read_json(project/'analysis/mmpbsa_latest.json')
    return Path(latest['run_dir']).expanduser() if latest.get('run_dir') else project/'analysis/external_templates'

def launch_native_analyzer(window, info_file):
    """Start the original analyzer separately so closing View cannot stop it."""
    from PySide6.QtCore import QProcess,QProcessEnvironment,QStandardPaths
    from PySide6.QtWidgets import QMessageBox
    info_file=Path(info_file).resolve()
    command=window._tool_command('gmx_MMPBSA_ana','gmx_MMPBSA_ana')
    root=Path(__file__).resolve().parent/'czy_gromacs_extensions'
    env=QProcessEnvironment.systemEnvironment()
    # PySide6's plugin paths must not be passed to the separate PyQt analyzer.
    for key in ['QT_PLUGIN_PATH','QT_QPA_PLATFORM_PLUGIN_PATH','QML2_IMPORT_PATH']:
        env.remove(key)
    env.insert('PATH',os.pathsep.join([str(root/'bin'),str(root/'conda_env/bin'),env.value('PATH')]))
    env.insert('AMBERHOME',str(root/'conda_env'))
    logs=Path(QStandardPaths.writableLocation(QStandardPaths.CacheLocation))/'mmpbsa_analyzer'
    logs.mkdir(parents=True,exist_ok=True)
    log=logs/(dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'_'+uuid.uuid4().hex[:6]+'.log')
    process=QProcess();process.setProgram(str(command));process.setArguments(['-f',str(info_file)])
    process.setWorkingDirectory(str(info_file.parent));process.setProcessEnvironment(env)
    process.setProcessChannelMode(QProcess.MergedChannels);process.setStandardOutputFile(str(log))
    result=process.startDetached()
    # PySide6 exposes the instance overload as bool; some bindings return a tuple.
    started,pid=result if isinstance(result,tuple) else (bool(result),None)
    if not started:
        QMessageBox.warning(window,'分析器启动失败','无法启动 gmx_MMPBSA_ana：'+str(command)+'\n'+process.errorString());return False
    launch={'pid':int(pid) if pid is not None else None,'input':str(info_file),'log':str(log),'program':str(command)}
    window._mmpbsa_analyzer_launches=getattr(window,'_mmpbsa_analyzer_launches',[])+[launch]
    window.append_log('[INFO] 已打开原版 gmx_MMPBSA_ana 分析窗口；输入：'+str(info_file)+'\n[INFO] 分析器日志：'+str(log)+'\n')
    return True

def on_calculation_finished(window, exit_code, title):
    if not title.startswith('MMPBSA ('): return False
    pending=getattr(window,'_mmpbsa_pending_analysis',None)
    window._mmpbsa_pending_analysis=None
    if not pending or exit_code or not pending.get('auto_open',True): return False
    window.append_log('[INFO] MMPBSA 计算完成，正在打开对应结果的分析窗口。\n')
    show_results(window,run_dir=pending['run_dir'])
    return True

def show_results(window,run_dir=None):
    from PySide6.QtWidgets import QFileDialog,QMessageBox
    project=Path(window.project_path_input.text().strip())
    run_dir=Path(run_dir) if run_dir is not None else analysis_run_dir(project)
    selected_csv=None
    info=native_analysis_file(run_dir)
    if info is None and not (run_dir/'per_frame_energies.csv').is_file():
        file,_=QFileDialog.getOpenFileName(window,'选择已有 MMPBSA 分析结果',str(project/'analysis'),
            'MMPBSA results (*_info *.mmxsa per_frame_energies.csv);;All files (*)')
        if not file: return
        chosen=Path(file);run_dir=chosen.parent
        info=chosen if chosen.suffix=='.mmxsa' else native_analysis_file(run_dir)
        if chosen.suffix.lower()=='.csv':selected_csv=chosen
    status=read_json(run_dir/'run_status.json')
    if status.get('status') in {'running','failed','interrupted'}:
        QMessageBox.warning(window,'运行尚未成功完成','本次状态：'+status['status']+'。请先查看执行日志；历史结果可通过选择其他分析文件打开。');return
    if info is not None: return launch_native_analyzer(window,info)
    from czy_endpoint_analysis import show_analysis
    return show_analysis(window,selected_csv or run_dir)

def show_endpoint_summary(window,run_dir):
    from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QPushButton,QLabel,QPlainTextEdit,QFileDialog,QMessageBox
    run_dir=Path(run_dir)
    try: rows,stats=summarize_run(run_dir)
    except Exception as e: QMessageBox.warning(window,'结果未就绪',str(e));return
    d=QDialog(window);d.setWindowTitle('MMPBSA 分析');d.resize(1000,800);layout=QVBoxLayout(d)
    settings=read_json(run_dir/'settings.json');prop=settings.get('input_properties',{})
    text=f'目录：{run_dir}\n当前为 AMBER/CSV 端点结果摘要；gmx_MMPBSA 原生结果使用独立的完整分析器。\n帧数：{len(rows)}；单位 kcal/mol（可导出 kJ/mol）。SD 为帧间离散程度，不能当作独立重复的误差。\n'
    if len(rows)==1: text+='单帧结果：可检查计算流程，无法评价帧间变化和统计收敛。\n'
    if not prop.get('entropy'): text+='未计构象熵：这是端点能量估计，不能直接称为完整结合吉布斯自由能。\n'
    if prop.get('eneopt')==1 and prop.get('method')=='PB':text+='ENEOPT=1：EEL 包含库仑与 PB 反应场；EPB=0 为该方案预期，Gas/Solv 仅为引擎记账标签。\n'
    label=QLabel(text);label.setWordWrap(True);layout.addWidget(label)
    total=next((k for k in rows[0] if 'TOTAL' in k.upper()),None)
    if total:
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        fig=Figure(figsize=(8,4));canvas=FigureCanvasQTAgg(fig);ax=fig.add_subplot(111);ys=[r[total] for r in rows];xs=[r[next(iter(r))] for r in rows];means=[sum(ys[:i+1])/(i+1) for i in range(len(ys))];ax.plot(xs,ys,'.-',label='Per frame');ax.plot(xs,means,label='Cumulative mean');ax.set(xlabel='Saved frame',ylabel='Endpoint energy (kcal/mol)');ax.legend();fig.tight_layout();layout.addWidget(canvas)
    report=QPlainTextEdit();report.setReadOnly(True);lines=['Component\tMean (kcal/mol)\tSD\tMean (kJ/mol)']
    for key,v in stats.items():lines.append(f"{key}\t{v['mean_kcal_mol']:.4f}\t{v['sd_kcal_mol'] if v['sd_kcal_mol'] is not None else 'N/A'}\t{v['mean_kJ_mol']:.4f}")
    report.setPlainText('\n'.join(lines));layout.addWidget(report)
    row=QHBoxLayout();export=QPushButton('导出能量表…');raw=QPushButton('查看原始计算摘要');close=QPushButton('关闭');row.addWidget(export);row.addWidget(raw);row.addWidget(close);layout.addLayout(row)
    def save():
        file,_=QFileDialog.getSaveFileName(d,'导出 CSV',str(run_dir/'energy_components_export.csv'),'CSV (*.csv)')
        if file:
            with open(file,'w',newline='') as f:
                writer=csv.writer(f);writer.writerow(['component','mean_kcal_mol','sd_kcal_mol','mean_kJ_mol','frames'])
                for k,v in stats.items():writer.writerow([k,*[v[n] for n in ['mean_kcal_mol','sd_kcal_mol','mean_kJ_mol','frames']]])
    def show_raw():
        p=run_dir/'FINAL_RESULTS_MMPBSA.dat';report.setPlainText(p.read_text() if p.exists() else '摘要文件尚未生成')
    export.clicked.connect(save);raw.clicked.connect(show_raw);close.clicked.connect(d.accept);d.exec()

def import_existing(window):
    from dataclasses import asdict
    from PySide6.QtWidgets import QDialog,QVBoxLayout,QFormLayout,QHBoxLayout,QLabel,QLineEdit,QPushButton,QDialogButtonBox,QFileDialog,QMessageBox
    if window.runner.is_running():QMessageBox.warning(window,'任务运行中','当前任务完成后再切换项目');return
    d=QDialog(window);d.setWindowTitle('打开已有 GROMACS 结果');d.resize(950,550);layout=QVBoxLayout(d)
    label=QLabel('选择外部结果的真实文件名，再选择一个新的分析工作目录。\n原始文件保持原位；工作目录建立标准名称的链接，参数和新计算结果保存在工作目录。\n轨迹分析需要匹配的 TPR；MMPBSA 还需要完整 TOP（及 include 文件）和明确的受体/配体组。');label.setWordWrap(True);layout.addWidget(label);form=QFormLayout();fields={}
    for key,label in [('project','新的分析工作目录'),('tpr','TPR（必选）'),('xtc','轨迹 XTC/TRR（必选）'),('top','TOP（MMPBSA 所需）'),('ndx','NDX（分组分析所需）'),('edr','EDR（能量分析所需）'),('gro','GRO/PDB（可选，需与轨迹原子一致）')]:
        row=QHBoxLayout();f=QLineEdit();b=QPushButton('选择…');row.addWidget(f);row.addWidget(b);form.addRow(label,row);fields[key]=f
        def browse(_=False,key=key,field=f):
            if key=='project':name=QFileDialog.getExistingDirectory(d,'选择空的分析工作目录',str(Path.home()))
            else:name,_=QFileDialog.getOpenFileName(d,'选择 '+key.upper(),str(Path.home()))
            if name:field.setText(name)
        b.clicked.connect(browse)
    layout.addLayout(form);buttons=QDialogButtonBox(QDialogButtonBox.Open|QDialogButtonBox.Cancel);layout.addWidget(buttons)
    def apply():
        try:
            values={k:f.text().strip() for k,f in fields.items()};project=Path(values['project']).expanduser()
            if not values['project']:raise ValueError('请选择分析工作目录')
            if project.exists() and any(project.iterdir()):raise ValueError('请选择空目录；已有 CZY 项目请使用“读取项目配置”')
            for key in ['tpr','xtc']:
                if not values[key] or not Path(values[key]).is_file():raise ValueError(key+' 文件缺失')
            for key,value in values.items():
                if key!='project' and value and not Path(value).is_file():raise ValueError(key+' 文件不存在')
            extension=Path(values['xtc']).suffix.lower()
            if extension not in {'.xtc','.trr','.tng'}:raise ValueError('当前导入支持 XTC、TRR、TNG；其他格式需先转换')
            project.mkdir(parents=True,exist_ok=True);mapping={'tpr':'md.tpr','xtc':'md.xtc','top':'topol.top','ndx':'index.ndx','edr':'md.edr','gro':'md.gro'}
            # TRR/TNG are converted into a new XTC; never relabel their binary format.
            if extension!='.xtc':mapping['xtc']='source_trajectory'+extension
            if values.get('gro') and Path(values['gro']).suffix.lower()=='.pdb':mapping['gro']='analysis/playback_start.pdb'
            (project/'analysis').mkdir(exist_ok=True)
            for key,name in mapping.items():
                if values[key]:(project/name).symlink_to(Path(values[key]).resolve())
            (project/'analysis').mkdir(exist_ok=True)
            cfg=window.collect_config();cfg.forcefield='Imported: refer to supplied topology/TPR';cfg.water_model='Imported: refer to supplied topology/TPR';cfg.project_path=str(project.resolve());cfg.pdb_file=values.get('gro','');cfg.analysis_index_file=str(project/'index.ndx') if values['ndx'] else '';cfg.analysis_receptor_group='';cfg.analysis_partner_group='';cfg.analysis_complex_group='Complex'
            write_json(project/'project_config.json',asdict(cfg));write_json(project/'existing_results.json',{'schema':1,'mode':'analysis_only','sources':{k:str(Path(v).resolve()) for k,v in values.items() if k!='project' and v},'note':'Source coordinates, atom ordering and force field are not changed. Matching TPR/trajectory/topology must be verified.'})
            window.apply_config(cfg);window.analysis_energy_checkbox.setChecked(bool(values['edr']));window.analysis_interaction_energy_checkbox.setChecked(False)
            for checkbox in window._analysis_checkbox_map().values():checkbox.setChecked(False)
            # Use absolute source paths for MMPBSA so topology include files retain their original context.
            s=default_settings(window);s.update({dest:str(Path(values[src]).resolve()) for src,dest in [('tpr','tpr'),('xtc','trajectory'),('top','topology'),('ndx','index')] if values[src]});s['receptor_id']='';s['ligand_id']='';write_json(settings_path(project),s)
            if extension!='.xtc':
                gmx=window.gmx_path_input.text().strip() or 'gmx'
                command="printf '0\\n' | "+shlex.join([gmx,'trjconv','-s',str(project/'md.tpr'),'-f',str(Path(values['xtc']).resolve()),'-o',str(project/'md.xtc')])
                window._run_external_command(command,project,'导入轨迹：'+extension+' → XTC')
            window.tabs.setCurrentWidget(window.analysis_tab);window.append_log('[INFO] 已打开外部 GROMACS 结果。请检查 index 分组并在 MMPBSA 设置中选择受体、配体。\n');d.accept()
        except Exception as e:QMessageBox.warning(d,'无法打开结果',str(e))
    buttons.accepted.connect(apply);buttons.rejected.connect(d.reject);d.exec()

PROTEIN_EXPORT_NAMES={'HID':'HIS','HIE':'HIS','HIP':'HIS','HSD':'HIS','HSE':'HIS','HSP':'HIS','CYX':'CYS','CYM':'CYS','ASH':'ASP','GLH':'GLU','LYN':'LYS'}
PROTEIN_EXPORT_NAMES['NLN']='ASN'
def write_interaction_pdb(source,output):
    """PLIP/PyMOL export labels; never changes MD source, coordinates or hydrogens."""
    from czy_docking_pipeline_module import residue_category
    lines=['REMARK CZY TOOL EXPORT: residue labels normalized, coordinates and hydrogens preserved.'];changes=[]
    for line in Path(source).read_text().splitlines():
        if line.startswith('ENDMDL'):break
        if line[:6].strip() in {'ATOM','HETATM'}:
            name=line[17:20].strip().upper();normalized=PROTEIN_EXPORT_NAMES.get(name,name);category=residue_category(name,[line[12:16].strip()]);rec='ATOM  ' if category=='polymer' else 'HETATM'
            changed=rec+line[6:17]+f'{normalized:>3s}'+line[20:]
            if changed!=line:changes.append({'residue':line[21:27].strip(),'from':name,'to':normalized,'record':rec.strip()})
            lines.append(changed)
        elif not line.startswith(('MODEL','END')):lines.append(line)
    lines.append('END');Path(output).write_text('\n'.join(lines)+'\n');write_json(Path(output).with_suffix('.mapping.json'),{'source':str(Path(source).resolve()),'note':'Display/interaction-tool naming only; protonation, coordinates and MD topology are unchanged.','changes':changes})
    return Path(output)
