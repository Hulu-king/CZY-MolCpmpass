"""Native fragment ownership, real cancellable jobs, readback and portable source export."""
import copy,csv,hashlib,json,re,shutil,uuid
from pathlib import Path
from PySide6.QtWidgets import QWidget,QDialog,QVBoxLayout,QHBoxLayout,QFormLayout,QComboBox,QLineEdit,QSpinBox,QCheckBox,QLabel,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QPlainTextEdit,QFileDialog
from . import core
from .interactions import normalize,validate_result

def atom_indices(text,count):
    values=[]
    for part in text.split(','):
        match=re.fullmatch(r'\s*(\d+)\s*(?:-\s*(\d+)\s*)?',part)
        if not match:raise ValueError('原子序号使用逗号或范围，例如 1-3,5')
        lo=int(match[1]);hi=int(match[2] or match[1])
        if not 1<=lo<=hi<=count:raise ValueError('原子序号超出当前结构')
        values.extend(range(lo-1,hi))
    if len(set(values))!=len(values):raise ValueError('同一片段包含重复原子')
    return values

def read_result(path):
    path=Path(path)
    if not path.is_file() or path.stat().st_size>32*1024*1024:raise ValueError('相互作用结果不存在或超过导入上限')
    raw=path.read_bytes();result=json.loads(raw,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('结果包含非有限数值')));validate_result(result);missing=[]
    for point in result['points']:
        p=path.parent/point['path']
        if not p.exists():missing.append(point['path']);continue
        if core.sha256(p)!=point['sha256']:raise ValueError('分片点文件来源已改变：'+point['path'])
    result.update(source=str(path.resolve()),source_sha256=hashlib.sha256(raw).hexdigest(),missing_point_files=missing);return result

class InteractionDialog(QDialog):
    def __init__(self,workspace):
        super().__init__(workspace);self.ws=workspace;self.wb=workspace.wb;self.job=None;self.result=None;self.source_stamp=workspace.stamp();self.setWindowTitle('分片相互作用与 BSSE');self.resize(900,720);box=QVBoxLayout(self);self.input_panel=QWidget();inputs=QVBoxLayout(self.input_panel);inputs.setContentsMargins(0,0,0,0);box.addWidget(self.input_panel);form=QFormLayout();inputs.addLayout(form)
        self.method=QComboBox();self.method.addItems(['HF','PBE','B3LYP','PBE0','MP2']);self.method.setCurrentText('MP2');self.basis=QLineEdit('aug-cc-pvdz');self.threads=QSpinBox();self.threads.setRange(1,64);self.threads.setValue(workspace.threads.value());self.charge=QLineEdit(workspace.total_charge.text());self.multiplicity=QLineEdit(workspace.multiplicity.text())
        for label,field in [('方法（MP2 限闭壳层）',self.method),('共同基组',self.basis),('线程',self.threads),('复合物总电荷',self.charge),('复合物自旋多重度',self.multiplicity)]:form.addRow(label,field)
        self.table=QTableWidget(0,4);self.table.setHorizontalHeaderLabels(['片段名','当前原子序号（1 起算）','总电荷（必填）','多重度（必填）']);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);inputs.addWidget(self.table);row=QHBoxLayout();inputs.addLayout(row)
        add=QPushButton('增加片段');add.clicked.connect(lambda:self.table.setRowCount(min(8,self.table.rowCount()+1)));row.addWidget(add);remove=QPushButton('移除末片段');remove.clicked.connect(lambda:self.table.setRowCount(max(2,self.table.rowCount()-1)));row.addWidget(remove)
        self.confirmed=QCheckBox('已核对全部分片、电子态与固定几何含义');inputs.addWidget(self.confirmed)
        note=QLabel('计算复合物、各片段自身基组，以及带其他片段 ghost 基组的真实能量；不移动原子，不自动补连接原子。输出为固定几何电子相互作用能及 Boys–Bernardi BSSE 修正，不是结合自由能或实验亲和力。');note.setWordWrap(True);inputs.addWidget(note)
        self.edit_settings=QPushButton('编辑当前分子的计算设置');self.edit_settings.clicked.connect(self.show_settings);self.edit_settings.hide();box.addWidget(self.edit_settings)
        row=QHBoxLayout();box.addLayout(row)
        self.run_button=QPushButton('运行分片计算');self.run_button.clicked.connect(self.start);row.addWidget(self.run_button)
        for label,callback in [('停止',self.stop),('读取相互作用结果',self.choose_result),('导出结果与原始点',self.export)]:b=QPushButton(label);b.clicked.connect(callback);row.addWidget(b)
        self.summary=QPlainTextEdit();self.summary.setReadOnly(True);box.addWidget(self.summary,1);self.build_fragments();self.wb.controller.changed.connect(self.job_changed)
        self.table.itemChanged.connect(lambda *_:self.confirmed.setChecked(False))
        for field in [self.basis,self.charge,self.multiplicity]:field.textChanged.connect(lambda *_:self.confirmed.setChecked(False))
        self.method.currentIndexChanged.connect(lambda *_:self.confirmed.setChecked(False))

    def show_settings(self):
        self.input_panel.show();self.edit_settings.hide();self.run_button.setEnabled(not self.job)

    def build_fragments(self):
        graph=self.ws.page.chemical_graph or {};ids=graph.get('atom_ids',[]);neighbors={i:set() for i in range(len(ids))}
        for b in graph.get('bonds',[]):
            i,j=b['a']-1,b['b']-1
            if i in neighbors and j in neighbors:neighbors[i].add(j);neighbors[j].add(i)
        groups=[];remaining=set(neighbors)
        while remaining:
            group=set();stack=[min(remaining)]
            while stack:
                i=stack.pop()
                if i in group:continue
                group.add(i);stack.extend(neighbors[i]-group)
            remaining-=group;groups.append(sorted(group))
        self.table.setRowCount(max(2,min(8,len(groups))))
        for row,group in enumerate(groups[:8]):self.table.setItem(row,0,QTableWidgetItem('片段 '+str(row+1)));self.table.setItem(row,1,QTableWidgetItem(','.join(str(i+1) for i in group)))

    def request(self):
        if self.ws.stamp()!=self.source_stamp:raise ValueError('当前分子已变化，请重新打开分片设置')
        if not self.confirmed.isChecked():raise ValueError('请明确核对分片及电子态')
        graph=self.ws.page.chemical_graph or {};ids=graph.get('atom_ids',[])
        if graph.get('properties',{}).get('implicit_hydrogens',0) or len(ids)!=len(self.ws.page.model.atoms):raise ValueError('需要完整连接表、稳定身份与显式氢')
        isotopes=graph.get('isotope_numbers',[0]*len(ids));atoms=[dict(element=a.element,x=a.x,y=a.y,z=a.z,atom_id=i,isotope=m) for a,i,m in zip(self.ws.page.model.atoms,ids,isotopes)];fragments=[]
        for row in range(self.table.rowCount()):
            values=[self.table.item(row,col).text().strip() if self.table.item(row,col) else '' for col in range(4)]
            try:charge=int(values[2]);multiplicity=int(values[3])
            except ValueError:raise ValueError('每个片段都必须明确填写整数电荷和多重度')
            fragments.append(dict(name=values[0],atom_ids=[ids[i] for i in atom_indices(values[1],len(ids))],charge=charge,multiplicity=multiplicity))
        try:charge=int(self.charge.text());multiplicity=int(self.multiplicity.text())
        except ValueError:raise ValueError('请明确填写复合物电荷和多重度')
        return normalize(dict(atoms=atoms,fragments=fragments,settings=dict(engine='pyscf',task='interaction',method=self.method.currentText(),basis=self.basis.text().strip(),threads=self.threads.value(),charge=charge,multiplicity=multiplicity),source_molecule=self.ws.current_request('model_info')))

    def start(self):
        if self.job or self.wb.pending or self.wb.controller.busy() or self.wb.window.runner.is_running():self.wb.notice('请先等待或停止当前本地任务');return
        try:
            request=self.request();record=core.new_run(self.wb.output_parent(),'fragment_interaction',core.configuration()['chemical_python'],['-B',str(Path(__file__).with_name('interaction_worker.py')),'interaction_request.json','interaction_result.json'],generated={'interaction_request.json':json.dumps(request,ensure_ascii=False,allow_nan=False,indent=2)},threads=self.threads.value());record['expected_outputs']=[dict(path='interaction_result.json',format='json'),dict(path='methods.json',format='json')]
            for name in ['complex']+[f'fragment-{i+1:02d}-{role}' for i in range(len(request['fragments'])) for role in ['own','ghost']]:record['expected_outputs'] += [dict(path=name+'/point.json',format='json'),dict(path=name+'/scf.log'),dict(path=name+'/wavefunction.chk')]
            record['timeout_seconds']=1800;core.atomic_json(Path(record['directory'])/'run.json',record);self.job=dict(id=record['id'],stamp=self.ws.stamp());self.result=None;self.input_panel.setEnabled(False);self.run_button.setEnabled(False);self.summary.setPlainText('正在计算各点。完整日志和已完成点保留在任务目录。');self.wb.controller.start(record)
        except (ValueError,OSError) as e:self.job=None;self.input_panel.setEnabled(True);self.run_button.setEnabled(True);self.wb.notice(str(e))
    def stop(self):
        if self.job:self.wb.controller.stop()
    def job_changed(self):
        if not self.job or self.wb.controller.busy():return
        record=next((r for r in reversed(self.wb.controller.records) if r['id']==self.job['id']),None)
        if not record:return
        job=self.job;self.job=None;self.input_panel.setEnabled(True);self.run_button.setEnabled(True)
        if record['status']!='process_succeeded':self.summary.setPlainText('任务未通过执行或产物检查；已完成点保留，请查看原始日志。');return
        try:
            self.result=read_result(Path(record['directory'])/'interaction_result.json');self.display()
            if self.ws.stamp()!=job['stamp']:self.summary.appendPlainText('当前分子已改变；此结果保留在原分片与源几何。')
        except (OSError,ValueError,KeyError) as e:self.wb.notice(str(e))
    def display(self):
        r=self.result;s=r['request']['settings'];lines=['结果来源方法：'+s['method']+' / '+s['basis'],f"复合物源电子态：q={s['charge']} · M={s['multiplicity']} · {len(r['request']['atoms'])} atoms",f"未修正相互作用：{r['uncorrected_interaction_kj_per_mol']:.9g} kJ/mol",f"Counterpoise 相互作用：{r['counterpoise_interaction_kj_per_mol']:.9g} kJ/mol",f"BSSE 修正：{r['bsse_correction_kj_per_mol']:.9g} kJ/mol",'', '源片段电子态：']
        for fragment in r['request']['fragments']:lines.append(f"{fragment['name']}: q={fragment['charge']} · M={fragment['multiplicity']} · {len(fragment['atom_ids'])} atoms")
        lines+=['','原始点 / hartree：']
        lines += [p['name']+'：'+format(p['energy_hartree'],'.12f') for p in r['points']];lines += ['','固定几何与明确电子态的电子相互作用；不包含构型松弛、热/溶剂或采样修正。']
        if r.get('missing_point_files'):lines += ['有 '+str(len(r['missing_point_files']))+' 个原始点文件未随结果提供；保留数值来源，完整重现需补齐原始文件。']
        self.summary.setPlainText('\n'.join(lines))
    def choose_result(self):
        name,_=QFileDialog.getOpenFileName(self,'读取相互作用结果','','相互作用结果 (*.json)')
        if name:self.open_result(name)
    def open_result(self,path):
        if self.job:self.wb.notice('请先完成或停止当前分片任务');return False
        try:
            self.result=read_result(path);self.display();self.input_panel.hide();self.run_button.setEnabled(False);self.edit_settings.show();return True
        except (OSError,ValueError,KeyError,TypeError) as e:self.wb.notice(str(e));return False
    def export(self,path=None):
        try:
            if not self.result:raise ValueError('请先执行或读取相互作用结果')
            source=Path(self.result['source']);fresh=read_result(source)
            if fresh['source_sha256']!=self.result['source_sha256']:raise ValueError('结果来源已改变')
            if fresh['missing_point_files']:raise ValueError('完整原始点缺失，不能声称导出了完整来源')
            if not path:
                parent=QFileDialog.getExistingDirectory(self,'选择相互作用导出父目录')
                if not parent:return
                path=Path(parent)/('interaction-'+uuid.uuid4().hex[:10])
            target=Path(path);target.mkdir(exist_ok=False);shutil.copy2(source,target/'interaction_result.json');files=[]
            for point in fresh['points']:
                name=point['name'];(target/name).mkdir()
                for file in ['point.json','scf.log','wavefunction.chk']:
                    p=source.parent/name/file
                    if not p.is_file():raise ValueError('原始日志或波函数缺失：'+str(p))
                    q=target/name/file;shutil.copy2(p,q);digest=core.sha256(q)
                    if digest!=core.sha256(p):raise ValueError('导出期间来源改变')
                    files.append(dict(path=str(q.relative_to(target)),sha256=digest))
            for file in ['methods.json','interaction_request.json']:
                if (source.parent/file).is_file():shutil.copy2(source.parent/file,target/file)
            core.atomic_json(target/'export-source.json',dict(source=str(source),sha256=fresh['source_sha256'],files=files));return target
        except (OSError,ValueError,KeyError) as e:self.wb.notice(str(e))
    def closeEvent(self,event):
        if self.job:self.wb.notice('分片任务仍在运行，请先停止或等待完成');event.ignore();return
        super().closeEvent(event)
