"""Editable, document-owned solvent, response, field and scan settings."""
import copy,json,hashlib,math
from pathlib import Path
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QFormLayout,QHBoxLayout,QLabel,QComboBox,
    QDoubleSpinBox,QSpinBox,QCheckBox,QLineEdit,QDialogButtonBox,QTabWidget,QWidget,QPushButton,QFileDialog,QScrollArea,QTableWidget,QTableWidgetItem,QHeaderView)
from .electronic_options import normalize_options,normalize_scan,scan_axes,validate_scan_constraints
from .molecular_geometry import coordinate_value
from . import core

class QuantumOptionsDialog(QDialog):
    def __init__(self,workspace):
        super().__init__(workspace);self.workspace=workspace;self.setWindowTitle('电子结构选项');self.resize(650,470)
        self.source_stamp=workspace.stamp();self.source_draft=workspace.quantum_draft();self.closed=False
        self.finished.connect(lambda _:setattr(self,'closed',True))
        value=workspace.quantum_options;layout=QVBoxLayout(self);tabs=QTabWidget();layout.addWidget(tabs);self.tabs=tabs
        def page(name):
            widget=QWidget();form=QFormLayout(widget);scroll=QScrollArea();scroll.setWidgetResizable(True);scroll.setWidget(widget);tabs.addTab(scroll,name);return form
        def real(value,low,high,decimals=4):
            w=QDoubleSpinBox();w.setDecimals(decimals);w.setRange(low,high);w.setValue(value);return w
        form=page('溶剂');self.solvent=QComboBox()
        for label,key in [('气相','none'),('IEF-PCM','IEF-PCM'),('C-PCM','C-PCM')]:self.solvent.addItem(label,key)
        sol=value.get('solvent',{});self.solvent.setCurrentIndex(max(0,self.solvent.findData(sol.get('model','none'))))
        self.epsilon=real(sol.get('epsilon',78.3553),1,1000);self.optical=real(sol.get('optical_epsilon',1.78),1,100)
        form.addRow('连续介质模型',self.solvent);form.addRow('静态介电常数 ε',self.epsilon);form.addRow('光学介电常数 ε∞',self.optical)
        note=QLabel('默认介电常数对应水的常用取值。其他溶剂和温度请明确填写。PCM 当前描述静电极化；垂直激发使用非平衡响应及光学介电常数。');note.setWordWrap(True);form.addRow(note)
        form=page('激发态');exc=value.get('excited',{});self.method=QComboBox();self.method.addItems(['TDA','TD']);self.method.setCurrentText(exc.get('method','TDA'))
        self.spin=QComboBox();self.spin.addItem('单重激发','singlet');self.spin.addItem('三重激发','triplet');self.spin.setCurrentIndex(max(0,self.spin.findData(exc.get('spin','singlet'))))
        self.states=QSpinBox();self.states.setRange(1,30);self.states.setValue(exc.get('states',3))
        form.addRow('响应方法',self.method);form.addRow('激发自旋',self.spin);form.addRow('最低激发态数',self.states)
        self.response_solver=QComboBox()
        for label,key in [('自动（小体系直接求解）','auto'),('直接求解','dense'),('迭代求解','iterative')]:self.response_solver.addItem(label,key)
        self.response_solver.setCurrentIndex(max(0,self.response_solver.findData(exc.get('solver','auto'))));self.response_tolerance=real(exc.get('tolerance',1e-8),1e-10,1e-5,10);self.response_cycles=QSpinBox();self.response_cycles.setRange(1,500);self.response_cycles.setValue(exc.get('max_cycles',100))
        form.addRow('响应求解器',self.response_solver);form.addRow('响应残差阈值 / Eh',self.response_tolerance);form.addRow('响应迭代上限',self.response_cycles)
        self.nto=QCheckBox('生成自然跃迁轨道（NTO，仅气相TDA）');self.nto.setChecked(exc.get('nto',False));self.nto_state=QSpinBox();self.nto_state.setRange(1,30);self.nto_state.setValue(exc.get('nto_state',1));self.nto_pairs=QSpinBox();self.nto_pairs.setRange(1,3);self.nto_pairs.setValue(exc.get('nto_pairs',1));form.addRow(self.nto);form.addRow('NTO激发态编号',self.nto_state);form.addRow('导出NTO配对数',self.nto_pairs)
        note=QLabel('直接求解限气相单重激发、1200个占据–虚轨道变量；完整TD保留X/Y并检查残差。NTO仅限150基函数的气相TDA，给出配对权重和空穴/粒子轨道；不是激发态密度或电子转移量。三维网格沿用体数据页设置。');note.setWordWrap(True);form.addRow(note)
        note=QLabel('选择“垂直激发”任务后执行。当前需要闭壳层单重态参考；输出激发能、跃迁偶极和长度规范振子强度。');note.setWordWrap(True);form.addRow(note)
        form=page('体数据');fields=value.get('fields',{});self.fields={}
        for label,key in [('电子密度','density'),('HOMO','homo'),('LUMO','lumo'),('指定轨道','orbital'),('分子静电势','esp')]:
            w=QCheckBox(label);w.setChecked(key in fields.get('kinds',[]));self.fields[key]=w;form.addRow(w)
        self.indices=QLineEdit(','.join(map(str,fields.get('orbital_indices',[]))));self.indices.setPlaceholderText('从 1 开始，逗号分隔，例如 5,6')
        self.channel=QComboBox();self.channel.addItems(['alpha','beta']);self.channel.setCurrentText(fields.get('spin','alpha'))
        self.grid=QSpinBox();self.grid.setRange(20,100);self.grid.setValue(fields.get('grid',48))
        self.margin=real(fields.get('margin_bohr',5.),2,12)
        form.addRow('指定轨道序号',self.indices);form.addRow('非限制波函数轨道通道',self.channel);form.addRow('每轴网格点数',self.grid);form.addRow('边距 / Bohr',self.margin)
        note=QLabel('按实际波函数生成 CUBE。网格与边距决定分辨率和覆盖范围，不能把显示网格积分当作严格归一化。');note.setWordWrap(True);form.addRow(note)
        form=page('SCF 稳定性');stability=value.get('stability',{});self.stability=QComboBox()
        for label,key in [('不检查','none'),('内部稳定性','internal'),('内部与外部稳定性','internal_external')]:self.stability.addItem(label,key)
        self.stability.setCurrentIndex(max(0,self.stability.findData(stability.get('mode','none'))))
        form.addRow('轨道旋转空间',self.stability)
        self.dft_grid=QComboBox();self.dft_grid.addItem('默认（PySCF 等级 3）',None)
        for level in range(1,8):self.dft_grid.addItem(str(level),level)
        self.dft_grid.setCurrentIndex(max(0,self.dft_grid.findData(value.get('dft_grid_level'))));form.addRow('PySCF DFT 积分网格',self.dft_grid)
        note=QLabel('当前检查气相闭壳层 RHF/RKS 的轨道 Hessian。外部检查包含限制到非限制、实到复轨道通道；不自动改变参考态。不稳定参考态不会继续垂直激发。SCF 能量收敛不等于参考态稳定，局部稳定也不等于全局基态或模型精度。');note.setWordWrap(True);form.addRow(note)
        form=page('局部鞍点');ts=value.get('ts',{});self.ts_steps=QSpinBox();self.ts_steps.setRange(1,300);self.ts_steps.setValue(ts.get('max_steps',80));self.ts_trust=real(ts.get('trust_bohr',.1),.001,.5,4);self.ts_max_trust=real(ts.get('max_trust_bohr',.3),.001,.5,4);self.ts_gradient=real(ts.get('gradient_tolerance',1e-5),1e-7,1e-4,7)
        for label,w in [('鞍点迭代上限',self.ts_steps),('初始信赖半径 / Bohr',self.ts_trust),('最大信赖半径 / Bohr',self.ts_max_trust),('完整梯度阈值 / Eh·Bohr⁻¹',self.ts_gradient)]:form.addRow(label,w)
        note=QLabel('选择“局部鞍点优化”任务，并在 SCF 稳定性页明确启用内部与外部检查。仅接受已有一个负曲率的附近初猜；可先扫描或 NEB。当前限 2–20 原子、150 基函数、气相闭壳层且无约束。每步计算解析 Hessian，末态另做频率分类；两侧连通性仍需 IRC 核对。');note.setWordWrap(True);form.addRow(note)
        form=page('运行设置');self.time_limit=QSpinBox();self.time_limit.setRange(1,1440)
        minutes=value.get('run_time_limit_minutes',60)
        valid_minutes=type(minutes) is int and 1<=minutes<=1440
        self.time_limit.setValue(minutes if valid_minutes else 60)
        form.addRow('最长运行时间（分钟）',self.time_limit)
        note=QLabel('用于新提交的量化任务。达到时限后停止，已生成的输入和结果保留；任务页可随时停止。');note.setWordWrap(True);form.addRow(note)
        if not valid_minutes:
            note=QLabel('原来的运行时间无效，请核对后保存。');note.setWordWrap(True);form.addRow(note)
        buttons=QDialogButtonBox(QDialogButtonBox.Save|QDialogButtonBox.Cancel);buttons.accepted.connect(self.save);buttons.rejected.connect(self.reject);layout.addWidget(buttons)

    def save(self):
        try:
            if self.closed:raise ValueError('电子结构选项窗口已关闭，请重新打开')
            if self.source_stamp!=self.workspace.stamp() or self.source_draft!=self.workspace.quantum_draft():
                raise ValueError('配置电子结构选项期间分子或计算设置已变化，请重新打开')
            value=copy.deepcopy(self.workspace.quantum_options)
            saved_stability=value.get('stability',{})
            value.update(solvent=dict(model=self.solvent.currentData(),epsilon=self.epsilon.value(),optical_epsilon=self.optical.value()),
                stability=dict(mode=self.stability.currentData(),tolerance=saved_stability.get('tolerance',1e-7),nroots=saved_stability.get('nroots',3)),
                ts=dict(max_steps=self.ts_steps.value(),trust_bohr=self.ts_trust.value(),max_trust_bohr=self.ts_max_trust.value(),gradient_tolerance=self.ts_gradient.value()),
                dft_grid_level=self.dft_grid.currentData(),run_time_limit_minutes=self.time_limit.value(),
                excited=dict(method=self.method.currentText(),spin=self.spin.currentData(),states=self.states.value(),solver=self.response_solver.currentData(),tolerance=self.response_tolerance.value(),max_cycles=self.response_cycles.value(),nto=self.nto.isChecked(),nto_state=self.nto_state.value(),nto_pairs=self.nto_pairs.value()),
                fields=dict(kinds=[k for k,w in self.fields.items() if w.isChecked()],orbital_indices=[int(x.strip()) for x in self.indices.text().split(',') if x.strip()],
                    spin=self.channel.currentText(),grid=self.grid.value(),margin_bohr=self.margin.value()))
            normalize_options(dict(value,task='excited' if self.nto.isChecked() else 'sp',multiplicity=int(self.workspace.multiplicity.text()) if self.stability.currentData()!='none' or self.nto.isChecked() else None),len(self.workspace.page.model.atoms))
            if self.ts_trust.value()>self.ts_max_trust.value():raise ValueError('初始鞍点信赖半径不能大于最大值')
            self.workspace.quantum_options=value;self.accept()
        except (ValueError,TypeError) as exc:self.workspace.wb.notice(str(exc))

class ScanOptionsDialog(QDialog):
    def __init__(self,workspace,atom_ids=None):
        engine=workspace.engine.currentData()
        if engine not in {'pyscf','cp2k'}:raise ValueError('当前扫描流程通过 PySCF 或 CP2K 执行，请先选择计算引擎')
        super().__init__(workspace)
        self.workspace=workspace;self.source_stamp=workspace.stamp();self.closed=False
        self.execution_engine=engine
        if workspace.coordinate_draft is not None:raise ValueError('请先应用或取消原子表中的坐标修改')
        graph=workspace.page.chemical_graph or {}
        self.source_ids=list(graph.get('atom_ids',[]))
        self.source_xyz=[[a.x,a.y,a.z] for a in workspace.page.model.atoms]
        self.frozen=[self.source_ids.index(i) for i in graph.get('frozen_atom_ids',[])]
        self.fixed=[dict(kind=row['kind'],atom_indices=[self.source_ids.index(i) for i in row['atom_ids']],target=row['target']) for row in graph.get('internal_constraints',[])]
        self.axes=[];self.loading_axis=False;self.updating_table=False
        self.setWindowTitle('约束势能扫描');self.resize(800,620)
        layout=QVBoxLayout(self)
        note=QLabel('每个坐标轴使用明确的原子顺序。可从画布或原子表加入其他坐标，进行一至三维扫描；先检查共有冻结与固定约束。')
        note.setWordWrap(True);layout.addWidget(note)
        self.table=QTableWidget(0,6);self.table.setHorizontalHeaderLabels(['类型','原子顺序','起点','终点','点数','角路径'])
        self.table.setSelectionBehavior(QTableWidget.SelectRows);self.table.setSelectionMode(QTableWidget.SingleSelection)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setMinimumHeight(130);layout.addWidget(self.table,1)
        row=QHBoxLayout();layout.addLayout(row)
        self.add_axis_button=QPushButton('加入当前选区坐标');self.add_axis_button.clicked.connect(self.add_selected_axis);row.addWidget(self.add_axis_button)
        self.remove_axis_button=QPushButton('移除选中坐标轴');self.remove_axis_button.clicked.connect(self.remove_axis);row.addWidget(self.remove_axis_button)
        self.selection=QLabel();self.selection.setWordWrap(True);layout.addWidget(self.selection)
        form=QFormLayout();layout.addLayout(form)
        self.start=QDoubleSpinBox();self.stop=QDoubleSpinBox()
        for field in (self.start,self.stop):field.setDecimals(12);field.setKeyboardTracking(False)
        self.points=QSpinBox();self.points.setRange(2,81)
        self.path=QComboBox();self.path.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self.path.addItem('按输入范围线性变化','linear');self.path.addItem('跨越 ±180° 的最短角路径','shortest')
        form.addRow('起点',self.start);form.addRow('终点',self.stop);form.addRow('含端点的扫描点数',self.points);form.addRow('二面角路径',self.path)
        self.start.valueChanged.connect(lambda value:self.field_changed('start',value))
        self.stop.valueChanged.connect(lambda value:self.field_changed('stop',value))
        self.points.valueChanged.connect(lambda value:self.field_changed('points',value))
        self.path.currentIndexChanged.connect(lambda _:self.field_changed('path',self.path.currentData()))
        self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status)
        note=QLabel('多维网格按相邻点连续遍历，每点沿用上一点的收敛几何作为初猜，重新计算电子结构。总点数最多 81；未收敛即停止并保留已有记录。曲线或网格不是最低能量反应路径、过渡态或活化自由能证明。')
        note.setWordWrap(True);layout.addWidget(note)
        self.buttons=QDialogButtonBox(QDialogButtonBox.Save|QDialogButtonBox.Cancel)
        self.buttons.accepted.connect(self.save);self.buttons.rejected.connect(self.reject);layout.addWidget(self.buttons)
        self.finished.connect(lambda _:setattr(self,'closed',True))
        self.table.currentCellChanged.connect(self.load_axis)
        saved=copy.deepcopy(workspace.quantum_options.get('scan'))
        saved_ids=copy.deepcopy(workspace.quantum_options.get('scan_atom_ids'))
        if saved is not None:
            normalized=normalize_scan(saved,len(self.source_ids));saved_axes=scan_axes(normalized)
            groups=saved_ids if 'axes' in normalized else [saved_ids]
            if not isinstance(groups,list) or len(groups)!=len(saved_axes):raise ValueError('扫描原子身份与坐标轴不匹配，请重新核对定义')
            for axis,group in zip(saved_axes,groups):
                checked=self.axis_from_ids(group)
                if checked['kind']!=axis['kind']:raise ValueError('扫描原子身份与坐标轴不匹配，请重新核对定义')
                checked.update({key:axis[key] for key in ('start','stop','points')})
                checked['path']=axis.get('path','linear');self.axes.append(checked)
        selected=atom_ids if atom_ids is not None else workspace.selected_ids()
        if atom_ids is not None or not self.axes:
            target=self.axis_from_ids(selected);key=self.axis_key(target)
            selected_row=next((i for i,axis in enumerate(self.axes) if self.axis_key(axis)==key),None)
            if selected_row is None:
                if len(self.axes)>=3:raise ValueError('扫描最多三个坐标轴，请先移除不需要的定义')
                self.axes.append(target);selected_row=len(self.axes)-1
        else:selected_row=0
        self.refresh_table(selected_row)
        self.retranslate()

    def retranslate(self):
        presentation=self.workspace.wb.window.presentation
        if getattr(self,'translated_language',None)==presentation.language:return
        self.translated_language=presentation.language
        text=presentation.english if presentation.language=='en' else lambda value:value
        self.setWindowTitle(('CP2K' if self.execution_engine=='cp2k' else 'PySCF')+' · '+text('约束势能扫描'))
        self.table.setHorizontalHeaderLabels([text(value) for value in ('类型','原子顺序','起点','终点','点数','角路径')])
        for index,caption in enumerate(('按输入范围线性变化','跨越 ±180° 的最短角路径')):self.path.setItemText(index,text(caption))

    def axis_key(self,axis):
        ids=tuple(axis['atom_ids']);return axis['kind'],min(ids,ids[::-1])

    def check_source(self):
        if self.closed:raise ValueError('扫描设置窗口已关闭，请重新打开')
        if self.workspace.coordinate_draft is not None:raise ValueError('请先应用或取消原子表中的坐标修改')
        if self.source_stamp!=self.workspace.stamp():raise ValueError('配置扫描期间分子已变化，请重新打开扫描设置')
        if self.workspace.engine.currentData()!=self.execution_engine:raise ValueError('配置扫描期间计算引擎已变化，请重新打开扫描设置')

    def axis_from_ids(self,ids):
        if (not isinstance(ids,list) or len(ids) not in (2,3,4)
                or any(not isinstance(i,str) or i not in self.source_ids for i in ids) or len(set(ids))!=len(ids)):
            raise ValueError('请按顺序选择 2/3/4 个原子作为扫描坐标')
        kind={2:'B',3:'A',4:'D'}[len(ids)];indices=[self.source_ids.index(i) for i in ids]
        current=coordinate_value(self.source_xyz,kind,indices)
        low,high={'B':(.2,20.),'A':(.1,179.9),'D':(-180.,180.)}[kind]
        delta=.2 if kind=='B' else 20.;stop=min(high,current+delta)
        if abs(stop-current)<1e-8:stop=max(low,current-delta)
        normalize_scan(dict(kind=kind,atom_indices=indices,start=current,stop=stop,points=9),len(self.source_ids))
        return dict(kind=kind,atom_ids=list(ids),start=current,stop=stop,points=9,path='linear')

    def numeric_scan(self):
        axes=[dict(kind=axis['kind'],atom_indices=[self.source_ids.index(i) for i in axis['atom_ids']],
                   start=axis['start'],stop=axis['stop'],points=axis['points'],path=axis['path']) for axis in self.axes]
        raw=axes[0] if len(axes)==1 else dict(axes=axes,traversal='serpentine')
        return normalize_scan(raw,len(self.source_ids))

    def refresh_table(self,selected=None):
        if selected is None:selected=max(0,self.table.currentRow())
        self.updating_table=True;self.table.setRowCount(len(self.axes))
        for row,axis in enumerate(self.axes):
            values=[axis['kind'],'—'.join(str(self.source_ids.index(i)+1) for i in axis['atom_ids']),
                    format(axis['start'],'.12g'),format(axis['stop'],'.12g'),axis['points'],axis['path']]
            for col,value in enumerate(values):self.table.setItem(row,col,QTableWidgetItem(str(value)))
        self.updating_table=False
        if self.axes:self.table.setCurrentCell(min(selected,len(self.axes)-1),0)
        self.load_axis(self.table.currentRow())
        total=math.prod(axis['points'] for axis in self.axes) if self.axes else 0
        try:
            scan=self.numeric_scan();validate_scan_constraints(scan,self.fixed,self.frozen,len(self.source_ids))
            self.status.setText(f"{len(self.axes)} 维 · 共 {total} 点；每点同时满足其他固定内坐标与冻结原子。")
            enabled=True
        except (ValueError,IndexError) as error:self.status.setText(str(error));enabled=False
        self.buttons.button(QDialogButtonBox.Save).setEnabled(enabled)
        self.add_axis_button.setEnabled(len(self.axes)<3);self.remove_axis_button.setEnabled(bool(self.axes))

    def load_axis(self,row,*_):
        if self.updating_table:return
        enabled=0<=row<len(self.axes)
        for field in (self.start,self.stop,self.points):field.setEnabled(enabled)
        self.path.setEnabled(enabled and self.axes[row]['kind']=='D')
        if not enabled:self.selection.setText('请加入要扫描的内坐标');return
        axis=self.axes[row];self.ids=list(axis['atom_ids']);self.kind=axis['kind'];self.loading_axis=True
        low,high={'B':(.2,20.),'A':(.1,179.9),'D':(-180.,180.)}[self.kind]
        for field,key in ((self.start,'start'),(self.stop,'stop')):
            field.setRange(low,high);field.setSuffix(' Å' if self.kind=='B' else ' °');field.setValue(axis[key])
        self.points.setValue(axis['points']);self.path.setCurrentIndex(self.path.findData(axis['path']))
        self.loading_axis=False
        self.selection.setText(self.kind+': '+'—'.join(str(self.source_ids.index(i)+1) for i in self.ids))

    def field_changed(self,key,value):
        row=self.table.currentRow()
        if self.loading_axis or not 0<=row<len(self.axes):return
        self.axes[row][key]=value;self.refresh_table(row)

    def add_selected_axis(self):
        try:
            self.check_source();axis=self.axis_from_ids(self.workspace.selected_ids());key=self.axis_key(axis)
            existing=next((i for i,other in enumerate(self.axes) if self.axis_key(other)==key),None)
            if existing is not None:self.refresh_table(existing);return
            if len(self.axes)>=3:raise ValueError('扫描最多三个坐标轴，请先移除不需要的定义')
            self.axes.append(axis);self.refresh_table(len(self.axes)-1)
        except (ValueError,KeyError) as error:self.workspace.wb.notice(str(error))

    def remove_axis(self):
        row=self.table.currentRow()
        if 0<=row<len(self.axes):self.axes.pop(row);self.refresh_table(max(0,row-1))

    def save(self):
        try:
            self.check_source();scan=self.numeric_scan()
            validate_scan_constraints(scan,self.fixed,self.frozen,len(self.source_ids))
            value=copy.deepcopy(self.workspace.quantum_options);value['scan']=scan
            value['scan_atom_ids']=list(self.axes[0]['atom_ids']) if len(self.axes)==1 else [list(axis['atom_ids']) for axis in self.axes]
            self.workspace.quantum_options=value;self.workspace.quantum_bundle=None
            self.workspace.quantum_task.setCurrentIndex(self.workspace.quantum_task.findData('scan'));self.accept()
        except (ValueError,KeyError,IndexError) as error:self.workspace.wb.notice(str(error))

class NEBOptionsDialog(QDialog):
    def __init__(self,workspace):
        super().__init__(workspace);self.workspace=workspace;self.setWindowTitle('NEB 端点与路径');self.resize(640,430)
        self.value=copy.deepcopy(workspace.quantum_options.get('neb',{}));layout=QVBoxLayout(self);form=QFormLayout();layout.addLayout(form)
        self.source=QLabel(self.value.get('endpoint_source','尚未读取终点分子档案'));self.source.setWordWrap(True);form.addRow(self.source)
        choose=QPushButton('读取终点分子工作档案');choose.clicked.connect(self.choose);form.addRow(choose)
        self.images=QSpinBox();self.images.setRange(3,15);self.images.setValue(self.value.get('images',7))
        self.steps=QSpinBox();self.steps.setRange(1,2000);self.steps.setValue(self.value.get('steps',300))
        self.force=QDoubleSpinBox();self.force.setDecimals(4);self.force.setRange(.0001,1.);self.force.setValue(self.value.get('force_tolerance_ev_per_angstrom',.05))
        self.spring=QDoubleSpinBox();self.spring.setDecimals(4);self.spring.setRange(.001,10.);self.spring.setValue(self.value.get('spring_ev_per_angstrom2',.1))
        self.climb=QCheckBox('攀爬图像（CI-NEB）');self.climb.setChecked(self.value.get('climb',True))
        form.addRow('含两端的总图像数',self.images);form.addRow('迭代上限',self.steps);form.addRow('投影力阈值 / eV·Å⁻¹',self.force);form.addRow('弹簧 / eV·Å⁻²',self.spring);form.addRow(self.climb)
        note=QLabel('先保存起点；在同一文档中编辑并保存终点，再重开起点。两端必须保持相同原子身份、电子态和显式氢，并预先对齐。当前采用线性插值，不处理周期晶胞或冻结/内坐标约束。NEB 收敛后仍需检查端点、Hessian 和 IRC。');note.setWordWrap(True);form.addRow(note)
        buttons=QDialogButtonBox(QDialogButtonBox.Save|QDialogButtonBox.Cancel);buttons.accepted.connect(self.save);buttons.rejected.connect(self.reject);layout.addWidget(buttons)

    def choose(self):
        name,_=QFileDialog.getOpenFileName(self,'读取 NEB 终点','','MolCpmpass (*.molcpmpass.json)')
        if name:self.load_endpoint(name)

    def load_endpoint(self,name):
        try:
            path=Path(name)
            if path.stat().st_size>32*1024*1024:raise ValueError('终点档案过大')
            raw=path.read_bytes();data=json.loads(raw);mol=data['molecule'];quantum=data.get('quantum',{})
            if data.get('kind')!='molcpmpass_molecule' or data.get('schema_version')!=1 or data.get('coordinate_unit')!='angstrom':raise ValueError('终点不是已支持的分子工作档案')
            ids=self.workspace.page.chemical_graph['atom_ids']
            if mol['atom_ids']!=ids:raise ValueError('两端原子身份/顺序不同；未自动猜测原子映射')
            if mol.get('frozen_ids') or mol.get('internal_constraints'):raise ValueError('终点仍包含冻结或内坐标约束，请明确解除并另存')
            if quantum.get('charge_text','').strip()!=self.workspace.total_charge.text().strip() or quantum.get('multiplicity_text','').strip()!=self.workspace.multiplicity.text().strip():raise ValueError('两端总电荷或自旋多重度不一致或未明确填写')
            stamp=self.workspace.stamp()
            def received(result):
                if stamp!=self.workspace.stamp():self.workspace.wb.notice('读取终点时当前分子已变化，未接入');return
                current=[a.element for a in self.workspace.page.model.atoms]
                if [a['element'] for a in result['atoms']]!=current:self.workspace.wb.notice('终点元素顺序不同，未接入');return
                isotopes=result.get('isotope_numbers',[0]*len(ids));source_isotopes=self.workspace.page.chemical_graph.get('isotope_numbers',[0]*len(ids))
                if isotopes!=source_isotopes:self.workspace.wb.notice('两端核素身份不一致，未接入');return
                self.value.update(end_atoms=[dict(a,atom_id=i,isotope=m) for a,i,m in zip(result['atoms'],ids,isotopes)],endpoint_source=str(path),endpoint_sha256=hashlib.sha256(raw).hexdigest())
                self.source.setText('已读取并保存终点坐标副本：'+str(path))
            self.workspace.wb.async_call(lambda:core.chemical_request('model_info',**{k:mol[k] for k in ('molblock','atom_ids','coordinates')}),received)
        except (ValueError,KeyError,TypeError,OSError) as exc:self.workspace.wb.notice(str(exc))

    def save(self):
        try:
            if not self.value.get('end_atoms'):raise ValueError('请先读取具有相同原子身份的终点档案')
            self.value.update(images=self.images.value(),steps=self.steps.value(),climb=self.climb.isChecked(),spring_ev_per_angstrom2=self.spring.value(),force_tolerance_ev_per_angstrom=self.force.value())
            normalize_options(dict(task='neb',neb=self.value),len(self.workspace.page.model.atoms))
            self.workspace.quantum_options['neb']=copy.deepcopy(self.value);self.workspace.quantum_task.setCurrentIndex(self.workspace.quantum_task.findData('neb'));self.accept()
        except (ValueError,TypeError) as exc:self.workspace.wb.notice(str(exc))

class IRCOptionsDialog(QDialog):
    def __init__(self,workspace,result):
        super().__init__(workspace);self.workspace=workspace;self.result=copy.deepcopy(result);self.setWindowTitle('过渡态检查与双向 IRC');self.resize(650,330)
        layout=QVBoxLayout(self);form=QFormLayout();layout.addLayout(form);source=QLabel(result['source']);source.setWordWrap(True);form.addRow('源计算',source)
        form.addRow(QLabel(f"{result['method']} / {result['basis']} · 电荷 {result['charge']} · 多重度 {result['multiplicity']}"))
        self.step=QDoubleSpinBox();self.step.setDecimals(4);self.step.setRange(.0001,.2);self.step.setValue(.03)
        self.initial=QDoubleSpinBox();self.initial.setDecimals(4);self.initial.setRange(.0001,.2);self.initial.setValue(.03)
        self.steps=QSpinBox();self.steps.setRange(1,2000);self.steps.setValue(300)
        form.addRow('跟踪步长 / √amu·Å',self.step);form.addRow('起始位移 / √amu·Å',self.initial);form.addRow('每侧步数上限',self.steps)
        note=QLabel('先重新计算解析 Hessian，要求完整梯度达标且恰好一个明确虚频，再沿该模式两侧跟踪质量加权下降路径。结果保留在独立任务；须用更小步长及两端化学身份核对连接。');note.setWordWrap(True);form.addRow(note)
        button=QPushButton('检查并运行双向 IRC');button.clicked.connect(self.run);layout.addWidget(button)

    def run(self):
        options=dict(step_sqrt_amu_angstrom=self.step.value(),initial_displacement_sqrt_amu_angstrom=self.initial.value(),steps=self.steps.value())
        self.workspace.start_irc(self.result,options);self.accept()
