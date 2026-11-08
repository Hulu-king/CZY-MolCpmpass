"""A periodic document owner: lattice/site editing, real jobs and separate result custody."""
import copy,hashlib,json,math
from pathlib import Path
from PySide6.QtCore import Qt,QAbstractTableModel,QModelIndex,QUrl,QObject,Signal,Slot,QItemSelectionModel
from PySide6.QtGui import QAction,QKeySequence
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QFormLayout,QToolBar,QLabel,QComboBox,QLineEdit,QPlainTextEdit,
    QSpinBox,QDoubleSpinBox,QPushButton,QTableView,QSplitter,QTabWidget,QFileDialog,QMessageBox,QInputDialog,QScrollArea,QCheckBox)
from PySide6.QtWebEngineWidgets import QWebEngineView
from . import core

def fingerprint(value):return hashlib.sha256(json.dumps(value,sort_keys=True,ensure_ascii=False,allow_nan=False).encode()).hexdigest()

class CrystalPickBridge(QObject):
    picked=Signal(int)
    @Slot(int)
    def atomPicked(self,index):self.picked.emit(index)

class CrystalSites(QAbstractTableModel):
    def __init__(self,page):super().__init__(page);self.page=page
    def rowCount(self,parent=QModelIndex()):return len(self.page.document['symbols']) if self.page.document else 0
    def columnCount(self,parent=QModelIndex()):return 6
    def headerData(self,section,orientation,role=Qt.DisplayRole):
        if role==Qt.DisplayRole:return ['位点','元素','分数 x','分数 y','分数 z','稳定身份'][section] if orientation==Qt.Horizontal else section+1
    def data(self,index,role=Qt.DisplayRole):
        if not index.isValid() or role not in {Qt.DisplayRole,Qt.EditRole}:return None
        doc=self.page.document;i=index.row();column=index.column()
        return [str(i+1),doc['symbols'][i],*(format(v,'.12g') for v in doc['fractional_coordinates'][i]),doc['atom_ids'][i]][column]
    def flags(self,index):return super().flags(index)|(Qt.ItemIsEditable if index.column() in {1,2,3,4} else Qt.NoItemFlags)
    def setData(self,index,value,role=Qt.EditRole):
        if role!=Qt.EditRole or not index.isValid() or index.column() not in {1,2,3,4} or self.page.replacing:return False
        doc=self.page.document;identity=doc['atom_ids'][index.row()]
        try:
            if index.column()==1:self.page.operate('substitute',dict(atom_ids=[identity],element=str(value)))
            else:
                number=float(value)
                if not math.isfinite(number):raise ValueError('分数坐标非有限')
                self.page.operate('site_component',dict(atom_id=identity,component=index.column()-2,value=number))
            return True
        except (ValueError,TypeError) as exc:self.page.wb.notice(str(exc));return False

class MaterialsPage(QWidget):
    def __init__(self,wb):
        super().__init__();self.wb=wb;self.document=None;self.description=None;self.history=[];self.position=-1;self.saved=None;self.queue=[];self.processing=False;self.replacing=False;self.job=None;self.result=None;self.web_ready=False
        layout=QVBoxLayout(self);self.title=QLabel('晶体与材料');layout.addWidget(self.title);bar=QToolBar();bar.setToolButtonStyle(Qt.ToolButtonTextOnly);layout.addWidget(bar)
        from PySide6.QtWidgets import QSizePolicy
        bar.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Fixed)
        for label,callback in [('打开晶体',self.choose),('保存晶体工作档案',self.save),('导出结构',self.export),('撤销',lambda:self.undo(-1)),('重做',lambda:self.undo(1))]:bar.addAction(label).triggered.connect(lambda _,f=callback:f())
        self.example=QComboBox()
        for label,key in [('硅原胞','silicon'),('金刚石原胞','diamond'),('铜原胞','copper'),('氦晶格（数值示例）','helium')]:self.example.addItem(label,key)
        bar.addWidget(self.example);bar.addAction('载入示例').triggered.connect(self.load_example)
        split=QSplitter(Qt.Horizontal);layout.addWidget(split,1);left=QWidget();controls=QVBoxLayout(left);split.addWidget(left);self.tabs=QTabWidget();controls.addWidget(self.tabs)
        structure=QWidget();form=QFormLayout(structure);self.lattice=QPlainTextEdit();self.lattice.setMaximumHeight(100);form.addRow('晶格矢量 / Å（每行一个）',self.lattice)
        self.preserve=QComboBox();self.preserve.addItem('保持分数坐标','fractional');self.preserve.addItem('保持笛卡尔坐标','cartesian');form.addRow(self.preserve)
        apply=QPushButton('应用晶胞');apply.clicked.connect(self.apply_lattice);form.addRow(apply)
        row=QHBoxLayout();self.repeats=[]
        for _ in range(3):w=QSpinBox();w.setRange(1,10);w.setValue(1);self.repeats.append(w);row.addWidget(w)
        form.addRow('超胞沿三轴的倍数',row);button=QPushButton('构建超胞');button.clicked.connect(self.supercell);form.addRow(button)
        row=QHBoxLayout()
        for label,callback in [('删除选中位点（空位）',self.vacancy),('替换选中元素',self.substitute)]:b=QPushButton(label);b.clicked.connect(callback);row.addWidget(b)
        form.addRow(row);row=QHBoxLayout()
        for label,callback in [('优化冻结选中位点',lambda:self.operate('freeze',dict(atom_ids=self.selected_ids()))),('解除全部位点约束',lambda:self.operate('clear_constraints',{}))]:b=QPushButton(label);b.clicked.connect(callback);row.addWidget(b)
        form.addRow(row);self.miller=QLineEdit('1,1,1');self.layers=QSpinBox();self.layers.setRange(1,30);self.layers.setValue(4);self.vacuum=QDoubleSpinBox();self.vacuum.setRange(5,100);self.vacuum.setValue(12)
        form.addRow('Miller 指数（当前晶格基）',self.miller);form.addRow('晶面层数',self.layers);form.addRow('单侧真空 / Å',self.vacuum);b=QPushButton('构建表面');b.clicked.connect(self.slab);form.addRow(b)
        self.info=QLabel('打开周期结构或载入一个示例。');self.info.setWordWrap(True);form.addRow(self.info);self.add_tab(structure,'结构')
        calculation=QWidget();form=QFormLayout(calculation);self.engine=QComboBox();self.engine.addItem('PySCF 周期 DFT','pyscf-pbc');self.engine.addItem('ASE EMT 金属势','emt');self.task=QComboBox()
        for label,key in [('单点能量','sp'),('能带','bands'),('网格收敛检查','convergence'),('固定晶胞原子优化','opt'),('等比例体积优化','opt-cell')]:self.task.addItem(label,key)
        self.method=QComboBox();self.method.addItems(['PBE','LDA']);self.basis=QComboBox();self.basis.addItems(['gth-szv','gth-dzvp']);self.fft=QLineEdit('21,21,21');self.kmesh=QLineEdit('1,1,1');self.threads=QSpinBox();self.threads.setRange(1,64);self.threads.setValue(2)
        self.force=QDoubleSpinBox();self.force.setDecimals(5);self.force.setRange(.00001,.5);self.force.setValue(.005);self.steps=QSpinBox();self.steps.setRange(1,5000);self.steps.setValue(500)
        for label,field in [('引擎',self.engine),('任务',self.task),('DFT 方法',self.method),('GTH 基组',self.basis),('FFT 网格',self.fft),('k 网格',self.kmesh),('线程',self.threads),('EMT 力阈值 / eV·Å⁻¹',self.force),('EMT 优化步数',self.steps)]:form.addRow(label,field)
        self.convergence_axis=QComboBox();self.convergence_axis.addItem('FFT 网格','fft');self.convergence_axis.addItem('k 网格','k');self.convergence_levels=QLineEdit('41,41,41;51,51,51;61,61,61;71,71,71;81,81,81');self.convergence_tolerance=QDoubleSpinBox();self.convergence_tolerance.setDecimals(4);self.convergence_tolerance.setRange(.0001,100);self.convergence_tolerance.setValue(1.)
        for label,field in [('收敛变量',self.convergence_axis),('逐组网格（分号分隔）',self.convergence_levels),('末两次能差阈值 / meV·atom⁻¹',self.convergence_tolerance)]:form.addRow(label,field)
        note=QLabel('周期 DFT 当前为中性闭壳层三维 He/C/Si；需要分别检查网格、k 点和基组收敛。EMT 为明确的近似金属势，无显式自旋变量。两条路线的能量参考不可混排。');note.setWordWrap(True);form.addRow(note)
        row=QHBoxLayout()
        for label,callback in [('运行周期计算',self.calculate),('停止',lambda:wb.controller.stop() if self.job else None)]:b=QPushButton(label);b.clicked.connect(callback);row.addWidget(b)
        form.addRow(row);self.add_tab(calculation,'计算')
        result_page=QWidget();rbox=QVBoxLayout(result_page);self.summary=QPlainTextEdit();self.summary.setReadOnly(True);rbox.addWidget(self.summary)
        row=QHBoxLayout()
        for label,callback in [('绘制能带',self.plot_bands),('采用优化结构',self.adopt_result),('完整结果与方法',self.result_details)]:b=QPushButton(label);b.clicked.connect(callback);row.addWidget(b)
        rbox.addLayout(row);self.add_tab(result_page,'结果')
        self.model=CrystalSites(self);self.table=QTableView();self.table.setModel(self.model);self.table.setSelectionBehavior(QTableView.SelectRows);self.table.setSelectionMode(QTableView.ExtendedSelection);self.table.selectionModel().selectionChanged.connect(self.highlight_selection);controls.addWidget(self.table,1)
        right=QWidget();view=QVBoxLayout(right);self.neighbors=QCheckBox('预览相邻晶胞（只改变显示）');self.neighbors.toggled.connect(self.render);view.addWidget(self.neighbors);self.web=QWebEngineView();view.addWidget(self.web,1);split.addWidget(right);split.setSizes([420,800])
        self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status);self.init_view();wb.controller.changed.connect(self.job_changed)

    def add_tab(self,widget,name):scroll=QScrollArea();scroll.setWidgetResizable(True);scroll.setWidget(widget);self.tabs.addTab(scroll,name)
    def draft(self):return dict(engine=self.engine.currentData(),task=self.task.currentData(),method=self.method.currentText(),basis=self.basis.currentText(),fft=self.fft.text(),kmesh=self.kmesh.text(),threads=self.threads.value(),force=self.force.value(),steps=self.steps.value(),convergence_axis=self.convergence_axis.currentData(),convergence_levels=self.convergence_levels.text(),convergence_tolerance=self.convergence_tolerance.value())
    def stamp(self):return fingerprint(dict(document=self.document,draft=self.draft(),lattice_draft=self.lattice.toPlainText()))
    @property
    def dirty(self):return self.document is not None and self.stamp()!=self.saved
    def mark_saved(self):self.saved=self.stamp()
    def confirm_replace(self):
        if not self.dirty:return True
        decision=QMessageBox.question(self,'保存晶体修改','当前晶体或计算设置有未保存修改。',QMessageBox.Save|QMessageBox.Discard|QMessageBox.Cancel,QMessageBox.Save)
        if decision==QMessageBox.Cancel:return False
        if decision==QMessageBox.Save:return bool(self.save())
        return True

    def query(self,payload,done):return self.wb.async_call(lambda:core.chemical_request('materials',**payload),done,resource=False)
    def accept(self,value,*,reset=False,saved=False):
        self.model.beginResetModel();self.description=value;self.document=copy.deepcopy(value['document']);self.model.endResetModel();self.lattice.setPlainText('\n'.join(' '.join(f'{v:.12g}' for v in row) for row in self.document['lattice_angstrom']))
        symmetry=value.get('symmetry');group=f"{symmetry['international']}（{symmetry['number']}）· 容差 {value['symprec_angstrom']} Å" if symmetry else '当前周期方向不作三维空间群判定'
        self.info.setText(f"{value['formula']} · {value['atom_count']} 位点 · V = {value['volume_angstrom3']:.6f} Å³\n"+group)
        if reset:self.history=[];self.position=-1
        self.history=self.history[:self.position+1];self.history.append(copy.deepcopy(self.document));self.history=self.history[-40:];self.position=len(self.history)-1
        if saved:
            self.restore_draft(self.document.get('calculation_draft',{}))
            text=self.document.get('lattice_editor_draft')
            if isinstance(text,str) and len(text)<=4096:self.lattice.setPlainText(text)
            self.mark_saved()
        self.render()

    def restore_draft(self,value):
        for widget,key in [(self.engine,'engine'),(self.task,'task'),(self.convergence_axis,'convergence_axis')]:
            index=widget.findData(value.get(key))
            if index>=0:widget.setCurrentIndex(index)
        for widget,key in [(self.method,'method'),(self.basis,'basis')]:
            if value.get(key) in [widget.itemText(i) for i in range(widget.count())]:widget.setCurrentText(value[key])
        for widget,key in [(self.fft,'fft'),(self.kmesh,'kmesh'),(self.convergence_levels,'convergence_levels')]:
            if isinstance(value.get(key),str):widget.setText(value[key])
        for widget,key in [(self.threads,'threads'),(self.force,'force'),(self.steps,'steps'),(self.convergence_tolerance,'convergence_tolerance')]:
            if isinstance(value.get(key),(int,float)):widget.setValue(value[key])

    def choose(self):
        name,_=QFileDialog.getOpenFileName(self,'打开晶体','','周期结构 (*.cif *.vasp *.extxyz *.molcpmpass-crystal.json POSCAR CONTCAR)')
        if name:self.open_path(name)
    def open_path(self,path,model_index=None):
        if self.processing or self.queue or self.wb.pending:self.wb.notice('请等待当前晶体编辑或读取完成');return False
        if not self.confirm_replace():return False
        self.replacing=True;self.processing=True
        def failed(value,error):
            if error:self.replacing=False;self.processing=False
        def listed(value):
            selected=model_index
            if selected is None and len(value['models'])>1:
                labels=[m['label'] for m in value['models']];label,ok=QInputDialog.getItem(self,'选择周期模型','请明确选择数据块/模型',labels,0,False)
                if not ok:self.replacing=False;self.processing=False;return
                selected=labels.index(label)
            def accepted(v):self.accept(v,reset=True,saved=True);self.replacing=False;self.processing=False
            worker=self.query(dict(action='read',path=str(path),model_index=selected,expected_source_sha256=value['sha256']),accepted)
            if worker:worker.reply.done.connect(failed)
            else:self.replacing=False;self.processing=False
        worker=self.query(dict(action='inspect_models',path=str(path)),listed)
        if worker:worker.reply.done.connect(failed)
        else:self.replacing=False;self.processing=False
        return bool(worker)
    def load_example(self,*_):
        if self.processing or self.wb.pending or not self.confirm_replace():return
        self.replacing=True;self.processing=True
        def accepted(value):self.accept(value,reset=True);self.replacing=False;self.processing=False
        worker=self.query(dict(action='example',example=self.example.currentData()),accepted)
        if worker:worker.reply.done.connect(lambda value,error:(setattr(self,'replacing',False),setattr(self,'processing',False)))
        else:self.replacing=False;self.processing=False
    def operate(self,action,settings):
        if not self.document:self.wb.notice('请先打开周期结构');return
        if self.replacing:self.wb.notice('请等待晶体来源读取完成');return
        self.queue.append((action,copy.deepcopy(settings)));self.process_queue()
    def process_queue(self):
        if self.processing or not self.queue:return
        action,settings=self.queue.pop(0);self.processing=True;source=copy.deepcopy(self.document)
        worker=self.query(dict(action=action,settings=settings,document=source),self.accept)
        if worker:
            def finished(value,error):
                self.processing=False
                if error:self.queue=[]
                self.process_queue()
            worker.reply.done.connect(finished)
        else:self.processing=False;self.queue=[]
    def undo(self,direction):
        if self.processing or self.wb.pending or not 0<=self.position+direction<len(self.history):return
        target=self.position+direction;doc=copy.deepcopy(self.history[target]);self.processing=True
        def done(value):
            history=self.history;self.accept(value);self.history=history;self.position=target
        worker=self.query(dict(action='describe',document=doc),done)
        def finished(value,error):self.processing=False;self.process_queue()
        if worker:worker.reply.done.connect(finished)
        else:self.processing=False
    def selected_ids(self):return [self.document['atom_ids'][r.row()] for r in self.table.selectionModel().selectedRows()] if self.document else []
    def apply_lattice(self):
        try:self.operate('lattice',dict(lattice_angstrom=[[float(v) for v in row.split()] for row in self.lattice.toPlainText().splitlines()],preserve=self.preserve.currentData()))
        except ValueError as exc:self.wb.notice(str(exc))
    def supercell(self):self.operate('supercell',dict(matrix=[[self.repeats[i].value() if i==j else 0 for j in range(3)] for i in range(3)]))
    def vacancy(self):self.operate('vacancy',dict(atom_ids=self.selected_ids()))
    def substitute(self):
        symbol,ok=QInputDialog.getText(self,'替换元素','元素符号')
        if ok:self.operate('substitute',dict(atom_ids=self.selected_ids(),element=symbol.strip()))
    def slab(self):
        try:self.operate('slab',dict(miller=[int(v.strip()) for v in self.miller.text().split(',')],layers=self.layers.value(),vacuum_angstrom=self.vacuum.value()))
        except ValueError as exc:self.wb.notice(str(exc))

    def save(self,name=None):
        if not self.document or self.processing or self.queue:self.wb.notice('请先完成晶体编辑');return
        if not name:name,_=QFileDialog.getSaveFileName(self,'保存晶体档案','structure.molcpmpass-crystal.json','晶体档案 (*.molcpmpass-crystal.json)')
        if not name:return
        try:
            if Path(name).exists():raise ValueError('目标已存在，请另存新版本')
            doc=copy.deepcopy(self.document);doc['calculation_draft']=self.draft();doc['lattice_editor_draft']=self.lattice.toPlainText()
            with Path(name).open('x') as stream:json.dump(doc,stream,ensure_ascii=False,allow_nan=False,indent=2)
            self.mark_saved();self.wb.desktop.remember(name);return Path(name)
        except (OSError,ValueError) as exc:self.wb.notice(str(exc))
    def export(self):
        if not self.document:return
        try:self.check_lattice_draft()
        except ValueError as exc:self.wb.notice(str(exc));return
        name,_=QFileDialog.getSaveFileName(self,'导出周期结构','','CIF (*.cif);;VASP (*.vasp);;扩展 XYZ (*.extxyz)')
        if name:self.query(dict(action='export',document=self.document,path=name),lambda value:self.status.setText('已导出：'+value['path']))

    def check_lattice_draft(self):
        editor=[[float(v) for v in row.split()] for row in self.lattice.toPlainText().splitlines() if row.strip()]
        if not self.document or len(editor)!=3 or any(len(row)!=3 for row in editor) or any(not math.isfinite(a) or not math.isclose(a,b,rel_tol=1e-11,abs_tol=1e-9) for x,y in zip(editor,self.document['lattice_angstrom']) for a,b in zip(x,y)):raise ValueError('晶胞草稿尚未应用，请先应用晶胞')

    def calculate(self):
        if self.job or self.wb.controller.busy() or self.wb.pending or self.wb.window.runner.is_running():self.wb.notice('请等待或停止当前本地任务');return
        try:
            if not self.document:raise ValueError('请先读取周期结构')
            self.check_lattice_draft()
            settings=dict(engine=self.engine.currentData(),task=self.task.currentData(),method=self.method.currentText(),basis=self.basis.currentText(),fft_mesh=[int(x.strip()) for x in self.fft.text().split(',')],k_mesh=[int(x.strip()) for x in self.kmesh.text().split(',')],threads=self.threads.value(),force_tolerance_ev_per_angstrom=self.force.value(),steps=self.steps.value(),charge=0,spin=0)
            if settings['task']=='convergence':
                from .periodic_convergence import specification
                settings.update(convergence_axis=self.convergence_axis.currentData(),convergence_levels=[[int(x.strip()) for x in row.split(',')] for row in self.convergence_levels.text().split(';')],convergence_tolerance_mev_per_atom=self.convergence_tolerance.value());specification(settings)
            payload=dict(document=self.document,settings=settings,bandpath=(self.description or {}).get('bandpath'))
            record=core.new_run(self.wb.output_parent(),'periodic_materials',core.configuration()['chemical_python'],['-B',str(Path(__file__).with_name('periodic_worker.py')),'periodic_request.json','periodic_result.json'],generated={'periodic_request.json':json.dumps(payload,ensure_ascii=False,allow_nan=False,indent=2)},threads=self.threads.value())
            record['expected_outputs']=[{'path':'periodic_result.json','format':'json'},{'path':'methods.json','format':'json'}]
            if settings['engine']=='pyscf-pbc' and settings['task']!='convergence':record['expected_outputs'] += [{'path':'periodic.log'},{'path':'periodic.chk'}]
            if settings['task']=='convergence':record['expected_outputs'].append({'path':'convergence.csv','format':'csv'})
            if settings['task']=='bands':record['expected_outputs'].append({'path':'bands.csv','format':'csv'})
            record['timeout_seconds']=1800;core.atomic_json(Path(record['directory'])/'run.json',record);self.job=dict(id=record['id'],stamp=self.stamp());self.result=None;self.summary.setPlainText('正在执行所列周期模型；可在任务页查看完整日志。');self.wb.controller.start(record)
        except (ValueError,OSError) as exc:self.job=None;self.wb.notice(str(exc))
    def job_changed(self):
        if not self.job or self.wb.controller.busy():return
        record=next((r for r in reversed(self.wb.controller.records) if r['id']==self.job['id']),None)
        if not record:return
        job=self.job;self.job=None;self.status.setText(('计算完成' if record['status']=='process_succeeded' else '任务未完成')+' · '+Path(record['directory']).name);self.status.setToolTip(record['directory'])
        if record['status']!='process_succeeded':self.summary.setPlainText('当前任务未通过执行或产物检查；请查看日志，部分结果已保留。');return
        try:
            path=Path(record['directory'])/'periodic_result.json';self.result=json.loads(path.read_text());self.result.update(source=str(path),source_sha256=core.sha256(path),source_stamp=job['stamp'])
            self.display_result();self.tabs.setCurrentIndex(2)
            if job['stamp']!=self.stamp():self.status.setText(self.status.text()+' · 当前晶体或计算设置已变化，结果保留在源状态')
        except (ValueError,OSError) as exc:self.wb.notice(str(exc))
    def display_result(self):
        r=self.result
        if not r:return
        lines=[r['engine'],f"能量：{r['energy_ev']:.12f} eV / 所给晶胞"]
        if r['engine']=='PySCF-PBC':
            lines += [f"{r['method']} / {r['basis']} / {r['pseudopotential']}",f"SCF 已收敛 · 电子数 {r['electrons']} · 基函数 {r['basis_functions']}",f"FFT {r['fft_mesh']} · k 网格 {r['k_mesh']}",'所采样 SCF 网格能隙：'+(f"{r['sampled_scf_gap_ev']:.7g} eV" if r.get('sampled_scf_gap_ev') is not None else '无可用未占据带')]
            study=r.get('numerical_convergence')
            if study:
                lines += [f"{study['axis']} 网格能量检查：{'通过' if study['passed'] else '未达阈值'} · 阈值 {study['tolerance_mev_per_atom']} meV/atom",'相邻网格能差 / meV/atom：'+', '.join(f'{x:.8g}' for x in study['differences_mev_per_atom']),'此结论限当前几何、基组、方法与另一网格。完整逐点结果及 CSV 保留在任务目录。']
            else:lines += ['数值网格收敛尚未检查；SCF 收敛不代表网格、基组或模型误差已收敛。']
            if r.get('bands'):lines += ['所选路径能隙：'+(f"{r['bands']['sampled_path_gap_ev']:.7g} eV" if r['bands'].get('sampled_path_gap_ev') is not None else '未定义')+'；用于当前基态近似模型。']
            lines += ['当前路线为中性闭壳层三维 He/C/Si。能隙需要另行核对基组、k 点及模型误差；不能直接作为实验光学带隙。']
        else:lines += [f"优化收敛：{r['optimized']} · 迭代 {r['iterations']}",f"最大原子力：{r['max_force_ev_per_angstrom']:.8g} eV/Å",'应力 / GPa（xx yy zz yz xz xy，正值为拉伸）：'+', '.join(f'{v:.7g}' for v in r['stress_gpa'])]
        if r['engine']=='ASE-EMT':lines += ['EMT 是指定参数的近似金属势。等比例体积优化不等同于一般晶胞优化，研究结论需要核对适用体系。']
        lines += ['','完整设置、原始数据、限制与来源可在“完整结果与方法”中查看。'];self.summary.setPlainText('\n'.join(lines))

    def result_details(self):
        if self.result:self.wb.show_text('周期计算完整结果与方法',json.dumps(self.result,ensure_ascii=False,indent=2))

    def pick_site(self,index):
        if not self.document or self.processing or self.replacing or type(index)is not int or index<0:return
        row=index%len(self.document['symbols']);item=self.model.index(row,0);self.table.selectionModel().select(item,QItemSelectionModel.ClearAndSelect|QItemSelectionModel.Rows);self.table.selectionModel().setCurrentIndex(item,QItemSelectionModel.NoUpdate);self.table.scrollTo(item)

    def highlight_selection(self,*_):
        if not self.web_ready:return
        selected=[r.row() for r in self.table.selectionModel().selectedRows()];self.web.page().runJavaScript('window.highlightCrystal&&window.highlightCrystal('+json.dumps(selected)+')')

    def import_result(self,path):
        if self.processing or self.wb.pending:self.wb.notice('请等待当前读取或晶体编辑完成');return False
        def received(value):
            self.result=value;source=value.get('source_document') or (value['document'] if not value['optimized'] else None)
            def finish():
                keys=('lattice_angstrom','fractional_coordinates','symbols','pbc','atom_ids','masses_amu','initial_magnetic_moments_muB','initial_charges_e')
                physical=lambda d:{k:d.get(k) for k in keys}
                self.result['source_stamp']=self.stamp() if self.document and source and physical(self.document)==physical(source) else None
                self.display_result();self.tabs.setCurrentIndex(2)
            if self.document is None and source:
                def loaded(description):
                    self.accept(description,reset=True,saved=True);settings=value['settings'];draft=dict(settings,fft=','.join(map(str,settings.get('fft_mesh',[21,21,21]))),kmesh=','.join(map(str,settings.get('k_mesh',[1,1,1]))),force=settings.get('force_tolerance_ev_per_angstrom',.005))
                    if settings.get('task')=='convergence':draft.update(convergence_levels=';'.join(','.join(map(str,row)) for row in settings['convergence_levels']),convergence_tolerance=settings['convergence_tolerance_mev_per_atom'])
                    self.restore_draft(draft);self.mark_saved();finish()
                self.query(dict(action='describe',document=source),loaded)
            else:finish()
        return bool(self.query(dict(action='periodic_result',path=str(path)),received))
    def adopt_result(self):
        if self.processing or self.wb.pending:self.wb.notice('请等待当前晶体编辑完成');return
        if not self.result or not self.result.get('optimized'):self.wb.notice('此结果没有通过优化收敛检查');return
        if self.result.get('source_stamp')!=self.stamp():self.wb.notice('当前晶体或设置已变化，未覆盖编辑');return
        try:
            if core.sha256(self.result['source'])!=self.result['source_sha256']:raise ValueError('结果来源已变化，未采用')
        except (OSError,ValueError) as exc:self.wb.notice(str(exc));return
        doc=copy.deepcopy(self.result['document'])
        if doc['atom_ids']!=self.document['atom_ids'] or doc['symbols']!=self.document['symbols']:self.wb.notice('优化原子身份不一致');return
        doc.setdefault('provenance',{}).update(result_source=self.result['source'],result_sha256=self.result['source_sha256'],engine_identity=self.result['engine_identity'],calculation=self.result['settings'])
        self.processing=True;worker=self.query(dict(action='describe',document=doc),self.accept)
        def finished(value,error):self.processing=False;self.process_queue()
        if worker:worker.reply.done.connect(finished)
        else:self.processing=False
    def plot_bands(self):
        if not self.result or not self.result.get('bands'):self.wb.notice('当前结果没有能带数据');return
        from .molecular_spectra import ScientificPlotDialog
        from .periodic_analysis import band_plot_sections
        dialog=ScientificPlotDialog(self,'周期能带');bands=self.result['bands'];path=bands['path'];reference=bands['reference_vbm_ev'] or 0.
        sections=band_plot_sections(path)
        for column in zip(*bands['energies_ev']):
            for lo,hi in sections['segments']:dialog.axes.plot(path['axis_inverse_angstrom'][lo:hi],[v-reference for v in column[lo:hi]],color='#2563eb')
        for position in sections['ticks']:dialog.axes.axvline(position,color='#cbd5e1',linewidth=.6)
        dialog.axes.axhline(0,color='#64748b',linewidth=.7,linestyle='--');dialog.axes.set_xticks(sections['ticks'],sections['labels']);dialog.axes.set_ylabel('Energy relative to sampled VBM / eV');dialog.figure.tight_layout();dialog.canvas.draw_idle();dialog.table.hide();dialog.note.setText(bands['scope']);self.band_dialog=dialog;dialog.show()

    def init_view(self):
        from PySide6.QtWebChannel import QWebChannel
        self.pick_bridge=CrystalPickBridge(self);self.pick_bridge.picked.connect(self.pick_site);self.channel=QWebChannel(self.web.page());self.channel.registerObject('crystalBridge',self.pick_bridge);self.web.page().setWebChannel(self.channel)
        asset=QUrl.fromLocalFile(str(core.ROOT/'czy_viewer_assets/ngl.js')).toString()
        html='''<!doctype html><html><head><style>html,body,#viewport{height:100%;width:100%;margin:0}</style><script src="'''+asset+'''"></script></head><body><div id="viewport"></div><script>const stage=new NGL.Stage('viewport',{backgroundColor:'#edf2f7'});window.crystalLoaded=false;window.crystalToken=0;window.addEventListener('resize',()=>stage.handleResize());window.showCrystal=async(pdb,edges)=>{const token=++window.crystalToken;window.crystalLoaded=false;const c=await stage.loadFile(new Blob([pdb],{type:'text/plain'}),{ext:'pdb'});if(token!==window.crystalToken){stage.removeComponent(c);return;}for(const old of stage.compList.slice())if(old!==c)stage.removeComponent(old);c.addRepresentation('ball+stick',{color:'element'});const shape=new NGL.Shape('cell',{disablePicking:true});for(const edge of edges)shape.addCylinder(edge[0],edge[1],[.35,.42,.5],.025);stage.addComponentFromObject(shape).addRepresentation('buffer',{disablePicking:true});stage.autoView(0);window.crystalAtoms=c.structure.atomCount;window.crystalLoaded=true;};</script></body></html>'''
        html=html.replace('<script>const stage', '<script src="qrc:///qtwebchannel/qwebchannel.js"></script><script>const stage')
        html=html.replace("window.crystalLoaded=false;window.crystalToken=0;", "window.crystalLoaded=false;window.crystalToken=0;let bridge=null;new QWebChannel(qt.webChannelTransport,c=>bridge=c.objects.crystalBridge);const canvas=stage.viewer.renderer.domElement;let down=null;canvas.addEventListener('mousedown',e=>{if(e.button!==0)return;const r=canvas.getBoundingClientRect(),x=(e.clientX-r.left)*stage.viewer.width/r.width,y=(r.bottom-e.clientY)*stage.viewer.height/r.height;const p=stage.pickingControls.pick(x,y);down={x:e.clientX,y:e.clientY,index:p&&p.atom?p.atom.index:null,token:window.crystalToken};});canvas.addEventListener('mouseup',e=>{const p=down;down=null;if(p&&p.token===window.crystalToken&&p.index!==null&&Math.hypot(e.clientX-p.x,e.clientY-p.y)<5&&bridge)bridge.atomPicked(p.index);});window.highlightCrystal=indices=>{for(const c of stage.compList){if(!c.structure)continue;for(const r of c.reprList.slice())if(r.name==='selection')c.removeRepresentation(r);const n=window.crystalSourceCount||c.structure.atomCount;const selected=[];for(let i=0;i<c.structure.atomCount;i++)if(indices.includes(i%n))selected.push(i);if(selected.length)c.addRepresentation('ball+stick',{name:'selection',sele:'@'+selected.join(','),color:'#eab308',radiusScale:1.25});}};")
        self.web.loadFinished.connect(self.view_ready);self.web.setHtml(html,QUrl.fromLocalFile(str(core.ROOT)+'/'))
    def view_ready(self,ok):self.web_ready=ok;self.render()
    def render(self,*_):
        if not self.document or not self.web_ready:return
        from itertools import product
        doc=self.document;cell=doc['lattice_angstrom'];fraction=doc['fractional_coordinates'];coords=[]
        translations=[(0,0,0)]
        if self.neighbors.isChecked():translations += [v for v in product(*[[-1,0,1] if p else [0] for p in doc['pbc']]) if v!=(0,0,0)]
        if len(fraction)*len(translations)>10000:self.wb.notice('相邻晶胞预览超过 10000 位点，请缩小结构');self.neighbors.setChecked(False);return
        for shift in translations:
            for symbol,position in zip(doc['symbols'],fraction):
                xyz=[sum((position[i]+shift[i])*cell[i][j] for i in range(3)) for j in range(3)];n=len(coords)+1;coords.append(core.Atom(n,n,symbol+str(n),symbol,'MAT','A','1',*xyz))
        corners={v:[sum(v[i]*cell[i][j] for i in range(3)) for j in range(3)] for v in product([0,1],repeat=3)};edges=[]
        for v,p in corners.items():
            for axis in range(3):
                if v[axis]==0:other=list(v);other[axis]=1;edges.append([p,corners[tuple(other)]])
        self.web.page().runJavaScript('window.crystalSourceCount='+str(len(fraction))+';window.showCrystal('+json.dumps(core.pdb_text(coords))+','+json.dumps(edges)+').then(()=>window.highlightCrystal('+json.dumps([r.row() for r in self.table.selectionModel().selectedRows()])+')).catch(e=>window.crystalError=String(e))')

    def install_shortcuts(self,desktop):
        for key,label,shortcut,callback in [('crystal_undo','撤销晶体编辑','Ctrl+Z',lambda:self.undo(-1)),('crystal_redo','重做晶体编辑','Ctrl+Shift+Z',lambda:self.undo(1)),('crystal_fit','晶胞居中','Ctrl+0',lambda:self.web.page().runJavaScript('stage.autoView(0)'))]:
            action=QAction(label,self);action.setShortcut(QKeySequence(shortcut));action.setShortcutContext(Qt.WidgetWithChildrenShortcut);action.triggered.connect(lambda _,f=callback:f());self.table.addAction(action);self.web.addAction(action);desktop.menu.addAction(action);desktop.commands[key]=(action,callback,'crystal material 晶体 材料 '+label,False)
