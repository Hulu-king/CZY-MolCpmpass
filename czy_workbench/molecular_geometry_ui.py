"""Non-owning geometry tools over MolecularWorkspace's current document."""
import copy
import json
import math
from . import core
from .molecular_bonds import is_covalent_single
from PySide6.QtCore import Qt
from PySide6.QtGui import QShortcut,QKeySequence
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,
    QDoubleSpinBox,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QAbstractItemView,
    QWidget,QTabWidget,QCheckBox,QGroupBox,QFormLayout,QGridLayout,QScrollArea,QPlainTextEdit,QLineEdit)
try:from .molecular_geometry import coordinate_value,normalize_constraints,constraint_observations,rigid_selection,layout_edit,coordinate_center
except ImportError:from molecular_geometry import coordinate_value,normalize_constraints,constraint_observations,rigid_selection,layout_edit,coordinate_center


def number(value=0.,lower=-9999.,upper=9999.,decimals=8):
    widget=QDoubleSpinBox();widget.setDecimals(decimals);widget.setRange(lower,upper);widget.setValue(value)
    return widget

class GeometryDialog(QDialog):
    def __init__(self,workspace):
        super().__init__(workspace);self.workspace=workspace;self.key=None
        self.locked_definition=None;self.side_groups={'first':[],'last':[]}
        self.target_dirty=False;self.updating_target=False
        self.setWindowTitle('几何与约束');self.resize(860,600)
        self.tabs=QTabWidget();QVBoxLayout(self).addWidget(self.tabs)
        internal=QWidget();layout=QVBoxLayout(internal);self.tabs.addTab(internal,'内坐标与约束')
        note=QLabel('在画布或原子表中按顺序选择 2、3 或 4 个原子。修改几何会移动相连分支；约束用于后续几何优化。')
        note.setWordWrap(True);layout.addWidget(note)
        self.selection=QLabel();layout.addWidget(self.selection)
        row=QHBoxLayout();layout.addLayout(row)
        self.target=QDoubleSpinBox();self.target.setDecimals(12);self.target.setKeyboardTracking(False);self.target.setRange(-180,180)
        self.target.valueChanged.connect(self.target_changed)
        row.addWidget(QLabel('目标值'));row.addWidget(self.target)
        self.side=QComboBox();self.side.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self.side.addItem('移动最后一端分支','last');self.side.addItem('移动第一端分支','first');self.side.addItem('均分两侧几何变化','both');row.addWidget(self.side)
        self.apply_button=QPushButton('修改几何');self.apply_button.clicked.connect(self.apply_geometry);row.addWidget(self.apply_button)
        self.add_button=QPushButton('加入目标约束');self.add_button.clicked.connect(self.add_constraint);row.addWidget(self.add_button)
        self.lock_definition=QCheckBox('保持当前内坐标，另选两侧原子');self.lock_definition.toggled.connect(self.lock_changed);layout.addWidget(self.lock_definition)
        self.include_group_h=QCheckBox('读取选区时包含末端氢');self.include_group_h.setChecked(True);layout.addWidget(self.include_group_h)
        self.side_modes={};self.side_labels={};self.side_capture={}
        form=QFormLayout();layout.addLayout(form)
        for label,caption in [('first','首侧'),('last','末侧')]:
            host=QWidget();box=QHBoxLayout(host);box.setContentsMargins(0,0,0,0)
            mode=QComboBox();mode.setSizeAdjustPolicy(QComboBox.AdjustToContents)
            for text,key in [('整侧分支','branch'),('仅端原子','endpoint'),('指定选区','selection'),('固定','fixed')]:mode.addItem(text,key)
            box.addWidget(mode);button=QPushButton('读取当前选区');box.addWidget(button)
            summary=QLabel();summary.setWordWrap(True);box.addWidget(summary,1)
            self.side_modes[label]=mode;self.side_capture[label]=button;self.side_labels[label]=summary
            mode.currentIndexChanged.connect(lambda *_:self.refresh())
            button.clicked.connect(lambda _,which=label:self.capture_side(which))
            form.addRow(caption,host)
        self.side.currentIndexChanged.connect(lambda *_:self.refresh())
        help_text=QLabel('均分按几何变化分配，不按质量加权。分支按全部现有连接拆分；闭环可明确使用端点或两侧选区，再按目标约束优化。端点或选区编辑可能改变边界连接长度，尚未优化。')
        help_text.setWordWrap(True);layout.addWidget(help_text)
        self.table=QTableWidget(0,6);self.table.setHorizontalHeaderLabels(['类型','原子顺序','目标','当前值','偏差','单位'])
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows);self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);layout.addWidget(self.table)
        controls=QHBoxLayout();layout.addLayout(controls)
        remove=QPushButton('删除选中约束');remove.clicked.connect(self.remove_constraints);controls.addWidget(remove)
        optimize=QPushButton('按这些约束优化');optimize.clicked.connect(lambda:workspace.start_model_job('model_optimize'));controls.addWidget(optimize)
        self.scan_button=QPushButton('扫描当前内坐标');self.scan_button.clicked.connect(self.configure_scan);controls.addWidget(self.scan_button)
        close=QPushButton('关闭');close.clicked.connect(self.hide);controls.addWidget(close)
        self.status=QLabel('长度使用 Å，角度使用 °。冻结原子与内坐标约束同时生效。')
        self.status.setWordWrap(True);layout.addWidget(self.status)
        self.build_transform_tab()
        self.build_order_tab()
        self.build_crop_tab()
        self.refresh()

    def text(self,value):
        presentation=self.workspace.wb.window.presentation
        return presentation.english(value) if presentation.language=='en' else value

    def retranslate(self):
        language=self.workspace.wb.window.presentation.language
        if language==getattr(self,'translated_language',None):return
        self.translated_language=language
        for index,caption in enumerate(('移动最后一端分支','移动第一端分支','均分两侧几何变化')):
            self.side.setItemText(index,self.text(caption))
        for mode in self.side_modes.values():
            for index,caption in enumerate(('整侧分支','仅端原子','指定选区','固定')):
                mode.setItemText(index,self.text(caption))
        self.translate_crop()
        self.refresh()

    def build_crop_tab(self):
        from .molecular_canvas import MoleculeCanvas
        self.crop_stamp=None;self.crop_quantum=None;self.crop_generation=0;self.crop_busy=False
        self.crop_cuts=[];self.crop_fields=[];self.crop_states={};self.crop_prepared=None;self.crop_preview=None
        self.crop_binding=None;self.crop_updating=False;self.crop_widgets=[]
        page=QWidget();layout=QVBoxLayout(page);self.crop_scroll=QScrollArea();self.crop_scroll.setWidgetResizable(True)
        self.crop_scroll.setWidget(page);self.tabs.addTab(self.crop_scroll,'空间裁切')
        def label(text):
            item=QLabel(text);item.setWordWrap(True);self.crop_widgets.append((item,text));return item
        layout.addWidget(label('保留笛卡尔边界内的原子（含边界），逐条处理断键。不会自动包含末端氢、扩大连通片段或执行能量优化。'))
        grid=QGridLayout();layout.addLayout(grid)
        grid.addWidget(label('坐标 / Å'),0,0);grid.addWidget(label('下界'),0,1);grid.addWidget(label('上界'),0,2)
        self.crop_minimum=[];self.crop_maximum=[]
        for row,axis in enumerate('XYZ',1):
            grid.addWidget(QLabel(axis),row,0)
            for column,fields in ((1,self.crop_minimum),(2,self.crop_maximum)):
                field=QLineEdit();field.setAccessibleName(axis+(' 下界'if column==1 else' 上界'))
                field.setMaxLength(40);grid.addWidget(field,row,column);fields.append(field)
                field.textChanged.connect(lambda *_:self.crop_changed(reset=True))
        row=QHBoxLayout();layout.addLayout(row)
        def button(text,action):
            item=QPushButton(text);item.setAutoDefault(False);item.clicked.connect(action)
            self.crop_widgets.append((item,text));row.addWidget(item);return item
        self.crop_all=button('读取整个分子边界',lambda:self.crop_bounds(False))
        self.crop_selection=button('读取当前选区边界',lambda:self.crop_bounds(True))
        layout.addWidget(label('断键处理'))
        self.crop_table=QTableWidget(0,6);self.crop_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.crop_table.setMinimumHeight(100);self.crop_table.setMaximumHeight(185)
        self.crop_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.crop_table.horizontalHeader().setSectionResizeMode(0,QHeaderView.Fixed);self.crop_table.setColumnWidth(0,230)
        self.crop_table.horizontalHeader().setStretchLastSection(True);layout.addWidget(self.crop_table)
        layout.addWidget(label('未封端原子：请明确填写形式电荷和未配对电子数。同一原子的多条断键共用一份最终状态。'))
        self.crop_state_table=QTableWidget(0,3);self.crop_state_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.crop_state_table.setMinimumHeight(75);self.crop_state_table.setMaximumHeight(145)
        self.crop_state_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);layout.addWidget(self.crop_state_table)
        row=QHBoxLayout();layout.addLayout(row)
        self.crop_preview_button=button('预览裁切',self.preview_crop)
        self.crop_cancel=button('取消预览',self.cancel_crop)
        self.crop_status=label('请读取或填写边界，再预览断键和候选结构。');layout.addWidget(self.crop_status)
        self.crop_canvas=MoleculeCanvas();self.crop_canvas.show_hydrogens=True;self.crop_canvas.setMinimumHeight(210)
        self.crop_canvas.setInteractive(False);self.crop_canvas.setAccessibleName('裁切候选结构');layout.addWidget(self.crop_canvas)
        layout.addWidget(label('新封端氢以橙色标记。候选视图只供审阅；原始分子在应用前保持不变。'))
        self.crop_report=QPlainTextEdit();self.crop_report.setReadOnly(True);self.crop_report.setMinimumHeight(170)
        self.crop_report.setAccessibleName('裁切影响记录');layout.addWidget(self.crop_report)
        self.crop_ack=QCheckBox('已核对断键、移除定义和候选结构');self.crop_widgets.append((self.crop_ack,self.crop_ack.text()))
        self.crop_ack.toggled.connect(self.crop_buttons);layout.addWidget(self.crop_ack)
        row=QHBoxLayout();layout.addLayout(row)
        self.crop_apply=button('应用裁切',self.apply_crop);button('关闭',self.hide)
        self.crop_apply.setToolTip('Ctrl+Enter 应用已核对的候选结构；Esc 关闭并取消预览。')
        self.crop_shortcuts=[]
        for keys,action in [('Alt+P',self.preview_crop),('Ctrl+Return',self.apply_crop),
                ('Ctrl+Z',lambda:self.workspace.page.history.move(-1)),('Ctrl+Shift+Z',lambda:self.workspace.page.history.move(1)),
                ('Ctrl+Y',lambda:self.workspace.page.history.move(1))]:
            shortcut=QShortcut(QKeySequence(keys),page);shortcut.setContext(Qt.WidgetWithChildrenShortcut)
            shortcut.activated.connect(action);self.crop_shortcuts.append(shortcut)
        s=self.workspace
        for field in (s.total_charge,s.multiplicity,s.quantum_method,s.basis):field.textChanged.connect(self.refresh_crop)
        for box in (s.engine,s.quantum_task):box.currentIndexChanged.connect(self.refresh_crop)
        for field in (s.threads,s.quantum_max_steps):field.valueChanged.connect(self.refresh_crop)
        s.quantumDraftChanged.connect(self.refresh_crop)
        self.tabs.currentChanged.connect(self.crop_tab_changed)
        self.translate_crop()

    def crop_tab_changed(self,index):
        if index!=self.tabs.indexOf(self.crop_scroll):self.cancel_crop()

    def translate_crop(self):
        self.tabs.setTabText(3,self.text('空间裁切'))
        for item,text in self.crop_widgets:item.setText(self.text(text))
        for axis,lower,upper in zip('XYZ',self.crop_minimum,self.crop_maximum):
            lower.setAccessibleName(axis+self.text(' 下界'));upper.setAccessibleName(axis+self.text(' 上界'))
        self.crop_canvas.setAccessibleName(self.text('裁切候选结构'));self.crop_report.setAccessibleName(self.text('裁切影响记录'))
        self.crop_table.setHorizontalHeaderLabels([self.text(t)for t in ('保留端 / 移除端','连接类型','处理方式','H 键长 / Å','新 H 的 QM','端口')])
        self.crop_state_table.setHorizontalHeaderLabels([self.text(t)for t in ('未封端原子','形式电荷','未配对电子数')])
        for _,combo,_,qm in self.crop_fields:
            for i in range(combo.count()):combo.setItemText(i,self.text(combo.itemData(i,Qt.UserRole+1)))
            for i in range(qm.count()):qm.setItemText(i,self.text(('待指定','是','否')[i]))
        for row,cut in enumerate(self.crop_cuts):self.crop_table.item(row,1).setText(self.crop_connection(cut))
        if hasattr(self,'crop_status_source'):self.crop_status.setText(self.text(self.crop_status_source))
        self.crop_canvas.language=self.workspace.wb.window.presentation.language
        if self.crop_preview:self.render_crop_report(self.crop_preview)

    def crop_controls(self):
        return ([f.text()for f in self.crop_minimum+self.crop_maximum],
            [(cut['inside_id'],cut['outside_id'],combo.currentData(),length.text(),qm.currentData())
             for cut,combo,length,qm in self.crop_fields],
            [(identity,charge.text(),radical.text())for identity,(charge,radical)in sorted(self.crop_states.items())])

    def crop_identity(self):return (self.workspace.stamp(),self.workspace.quantum_draft(),self.crop_controls())

    def crop_message(self,text):self.crop_status_source=text;self.crop_status.setText(self.text(text))

    def clear_crop_candidate(self):
        self.crop_prepared=None;self.crop_binding=None;self.crop_ack.setChecked(False)
        self.crop_canvas.show_molecule({});self.crop_canvas.setVisible(False)
        web=self.workspace.page.web
        if web:web.page().runJavaScript('window.stopCropPreview&&window.stopCropPreview()')

    def crop_changed(self,*_,reset=False):
        if self.crop_updating:return
        self.crop_generation+=1;self.clear_crop_candidate();self.crop_preview=None;self.crop_report.clear()
        if reset:
            self.crop_cuts=[];self.crop_fields=[];self.crop_states={};self.crop_table.setRowCount(0);self.crop_state_table.setRowCount(0)
        self.crop_message('边界或处理方案已变化，请重新预览。');self.crop_buttons()

    def cancel_crop(self):
        self.crop_generation+=1;self.clear_crop_candidate();self.crop_preview=None;self.crop_report.clear()
        self.crop_message('已取消预览，原分子保持不变。');self.crop_buttons()

    def hideEvent(self,event):
        if hasattr(self,'crop_apply'):self.cancel_crop()
        super().hideEvent(event)

    def refresh_crop(self,*_):
        if not hasattr(self,'crop_apply'):return
        stamp=self.workspace.stamp();draft=self.workspace.quantum_draft()
        changed=self.crop_stamp is not None and (stamp!=self.crop_stamp or draft!=self.crop_quantum)
        source_changed=stamp!=self.crop_stamp
        self.crop_stamp=stamp;self.crop_quantum=copy.deepcopy(draft)
        if changed:
            self.crop_changed(reset=source_changed);self.crop_message('分子或计算设置已变化，请重新预览裁切。')
        if self.workspace.page.model.atoms and not any(f.text()for f in self.crop_minimum+self.crop_maximum):self.crop_bounds(False)
        self.crop_buttons()

    def crop_bounds(self,selection):
        try:
            atoms=self.workspace.page.model.atoms;ids=(self.workspace.page.chemical_graph or {}).get('atom_ids',[])
            selected=set(self.workspace.selected_ids())if selection else set(ids)
            points=[[a.x,a.y,a.z]for i,a in zip(ids,atoms)if i in selected]
            if not points:raise ValueError('请先载入分子并选择需要的原子')
            self.crop_updating=True
            try:
                for axis in range(3):
                    self.crop_minimum[axis].setText(format(min(p[axis]for p in points),'.17g'))
                    self.crop_maximum[axis].setText(format(max(p[axis]for p in points),'.17g'))
            finally:self.crop_updating=False
            self.crop_changed(reset=True)
        except ValueError as exc:self.workspace.wb.notice(str(exc))

    def crop_buttons(self,*_):
        occupied=self.crop_busy or bool(self.workspace.wb.pending) or self.workspace.wb.controller.busy()
        current=self.crop_binding is not None and self.crop_binding==self.crop_identity()
        self.crop_apply.setEnabled(not occupied and current and self.crop_prepared is not None and self.crop_ack.isChecked())
        self.crop_preview_button.setEnabled(not occupied and bool(self.workspace.page.molblock))
        self.crop_ack.setEnabled(not occupied and current and self.crop_prepared is not None)
        self.crop_selection.setEnabled(bool(self.workspace.selected_ids()));self.crop_all.setEnabled(bool(self.workspace.page.molblock))

    def crop_options(self):
        try:lower=[float(f.text())for f in self.crop_minimum];upper=[float(f.text())for f in self.crop_maximum]
        except ValueError as exc:raise ValueError('裁切边界须为三个有限的 Å 坐标，范围为 ±10000 Å')from exc
        if any(not math.isfinite(v)or abs(v)>10000 for v in lower+upper):raise ValueError('裁切边界须为三个有限的 Å 坐标，范围为 ±10000 Å')
        if any(a>b for a,b in zip(lower,upper)):raise ValueError('裁切下界不能大于上界')
        actions=[];states=[]
        for cut,combo,length,qm in self.crop_fields:
            action=combo.currentData()
            if action is None:continue
            item=dict(port=cut['port'],action=action)
            if action=='cap_hydrogen':
                try:value=float(length.text())
                except ValueError as exc:raise ValueError('裁切封端须明确指定 0.2–3 Å 键长和 QM 标记')from exc
                if not math.isfinite(value)or not .2<=value<=3 or type(qm.currentData())is not bool:raise ValueError('裁切封端须明确指定 0.2–3 Å 键长和 QM 标记')
                item.update(length_angstrom=value,qm=qm.currentData())
            actions.append(item)
        for identity,(charge,radical)in self.crop_states.items():
            if not charge.text().strip()or not radical.text().strip():raise ValueError('裁切未封端原子须逐一明确电荷与自由基电子数')
            try:c=int(charge.text());r=int(radical.text())
            except ValueError as exc:raise ValueError('裁切未封端原子须逐一明确电荷与自由基电子数')from exc
            if not -8<=c<=8 or not 0<=r<=8:raise ValueError('裁切未封端原子须逐一明确电荷与自由基电子数')
            states.append(dict(atom_id=identity,formal_charge=c,radical_electrons=r))
        return dict(mode='crop',phase='preview',minimum=lower,maximum=upper,boundary_actions=actions,atom_states=states)

    def populate_crop_cuts(self,cuts):
        if cuts==self.crop_cuts:return
        self.crop_updating=True
        try:
            self.crop_cuts=copy.deepcopy(cuts);self.crop_fields=[];self.crop_table.setRowCount(len(cuts))
            self.crop_states={};self.crop_state_table.setRowCount(0)
            for row,cut in enumerate(cuts):
                connection=cut['connection'];kind=connection['kind']
                item=QTableWidgetItem(self.crop_atom(cut['inside_id'],compact=True)+' / '+self.crop_atom(cut['outside_id'],compact=True))
                item.setToolTip(self.crop_atom(cut['inside_id'])+' / '+self.crop_atom(cut['outside_id']));self.crop_table.setItem(row,0,item)
                self.crop_table.setItem(row,1,QTableWidgetItem(self.crop_connection(cut)))
                combo=QComboBox();choices=[('芳香切边暂不支持'if kind=='aromatic'else'待处理',None)]
                if is_covalent_single(connection):choices.append(('以普通氢封端','cap_hydrogen'))
                if kind in ('dative','zero'):choices.append(('解除连接','detach'))
                if kind!='aromatic':choices.append(('保留未封端状态','open'))
                for text,value in choices:combo.addItem(self.text(text),value);combo.setItemData(combo.count()-1,text,Qt.UserRole+1)
                length=QLineEdit();length.setMaxLength(24);qm=QComboBox()
                for text,value in [('待指定',None),('是',True),('否',False)]:qm.addItem(self.text(text),value)
                self.crop_table.setCellWidget(row,2,combo);self.crop_table.setCellWidget(row,3,length);self.crop_table.setCellWidget(row,4,qm)
                self.crop_table.setItem(row,5,QTableWidgetItem(str(cut['port']+1)))
                self.crop_fields.append((cut,combo,length,qm));length.setEnabled(False);qm.setEnabled(False)
                combo.currentIndexChanged.connect(self.crop_policy_changed);length.textChanged.connect(self.crop_changed);qm.currentIndexChanged.connect(self.crop_changed)
        finally:self.crop_updating=False

    def crop_connection(self,cut):
        connection=cut['connection'];kind=connection['kind']
        return self.text({'dative':'配位连接','zero':'零阶连接','aromatic':'芳香键'}.get(kind,'共价键'))+' '+str(connection['order'])+(' '+cut['a_id']+' → '+cut['b_id']if kind=='dative'else'')

    def crop_atom(self,identity,compact=False):
        ids=(self.workspace.page.chemical_graph or {}).get('atom_ids',[])
        if identity not in ids:return identity
        index=ids.index(identity);a=self.workspace.page.model.atoms[index]
        return f'{index+1} {a.name} ({a.element})'+(''if compact else f' [{identity}]')

    def crop_policy_changed(self,*_):
        previous={i:(c.text(),r.text())for i,(c,r)in self.crop_states.items()};hosts=[]
        for cut,combo,length,qm in self.crop_fields:
            cap=combo.currentData()=='cap_hydrogen';length.setEnabled(cap);qm.setEnabled(cap)
            if combo.currentData()in ('open','detach')and cut['inside_id']not in hosts:hosts.append(cut['inside_id'])
        self.crop_state_table.setRowCount(len(hosts));self.crop_states={}
        for row,identity in enumerate(hosts):
            self.crop_state_table.setItem(row,0,QTableWidgetItem(self.crop_atom(identity)))
            fields=[]
            for column in (1,2):
                field=QLineEdit();field.setMaxLength(4);field.setText(previous.get(identity,('',''))[column-1])
                self.crop_state_table.setCellWidget(row,column,field);fields.append(field);field.textChanged.connect(self.crop_changed)
            self.crop_states[identity]=tuple(fields)
        self.crop_changed()

    def preview_crop(self):
        if self.crop_busy or not self.workspace.fragment_ready():return
        try:
            edit=self.crop_options();request=self.workspace.current_request('model_info');request['operation']='model_geometry';request['structure_transform']=edit
            self.clear_crop_candidate();binding=copy.deepcopy(self.crop_identity());generation=self.crop_generation
            self.crop_busy=True;self.crop_message('正在检查断键与候选结构…');self.crop_buttons()
            def calculate():
                try:
                    response=core.chemical_request('model_geometry',**{k:v for k,v in request.items()if k!='operation'})
                    preview=response['crop_preview'];candidate=None
                    if preview['ready']:
                        apply=copy.deepcopy(request);apply['structure_transform'].update(phase='apply',preview_digest=preview['preview_digest'])
                        candidate=core.chemical_request('model_geometry',**{k:v for k,v in apply.items()if k!='operation'})
                    return dict(preview=preview,candidate=candidate)
                except Exception as exc:return dict(error=str(exc))
            def received(value):
                self.crop_busy=False
                if generation!=self.crop_generation or binding!=self.crop_identity()or not self.isVisible():
                    self.crop_message('分子、计算设置或处理方案已变化，未采用旧预览。');self.crop_buttons();return
                if 'error'in value:self.crop_message(value['error']);self.crop_buttons();return
                preview=value['preview'];self.populate_crop_cuts(preview['cut_bonds']);self.crop_preview=preview
                # The first inspection discovers cut controls; their explicit blank defaults are now part of the binding.
                self.crop_binding=copy.deepcopy(self.crop_identity())
                if preview['ready']:
                    try:self.crop_prepared=self.workspace.prepare_commit(value['candidate'])
                    except ValueError as exc:self.crop_prepared=None;self.crop_message(str(exc))
                    else:self.crop_message('候选结构已就绪，请核对影响记录后应用。')
                    candidate=preview['candidate'];caps={c['atom_id']for c in preview['caps']}
                    self.crop_canvas.setVisible(True);self.crop_canvas.show_molecule(candidate,[i for i,v in enumerate(candidate['atom_ids'])if v in caps],
                        [i for i,v in enumerate(candidate['atom_ids'])if v in candidate['frozen_atom_ids']]);self.crop_canvas.fit_molecule()
                    web=self.workspace.page.web
                    if web:
                        data=dict(stamp=self.workspace.stamp()[1],document_token=self.workspace.page._document_token,
                            candidate=candidate,cap_ids=sorted(caps),minimum=preview['minimum'],maximum=preview['maximum'],label=self.text('裁切候选结构'))
                        web.page().runJavaScript('window.showCropPreview&&window.showCropPreview('+json.dumps(data,ensure_ascii=False,allow_nan=False)+')')
                else:self.crop_message('芳香切边暂不支持，请保留完整芳环或调整裁切边界。'
                    if any(c['connection']['kind']=='aromatic'for c in preview['cut_bonds'])else preview['candidate_error']or'请明确每条切边及未封端原子的化学状态')
                self.render_crop_report(preview);self.crop_buttons()
            if self.workspace.wb.async_call(calculate,received)is None:self.crop_busy=False;self.crop_buttons()
        except (ValueError,KeyError,TypeError)as exc:self.crop_message(str(exc));self.workspace.wb.notice(str(exc))

    def render_crop_report(self,preview):
        lines=[]
        def show(label,value):
            lines.append(self.text(label))
            if isinstance(value,list)and all(isinstance(i,str)for i in value):lines.extend(self.crop_atom(i)for i in value)
            else:lines.append(json.dumps(value,ensure_ascii=False,allow_nan=False,indent=2))
            lines.append('')
        for label,key in [('保留原子','kept_atom_ids'),('移除原子','removed_atom_ids'),('断键记录','cut_bonds'),
                ('明确采用的断键处理','boundary_actions'),('未封端原子的最终状态','atom_states'),('新增封端氢','caps'),
                ('移除的冻结标记','removed_frozen_atom_ids'),('移除的 QM 标记','removed_qm_atom_ids'),
                ('移除的约束','lost_constraints'),('保留的约束','retained_constraints'),('保留约束的当前偏差','retained_constraint_observations'),
                ('受影响的几何位点','affected_geometry_centers'),('几何位点的前后变化','geometry_center_changes'),
                ('受影响的立体绘图偏好','affected_stereo_preferences'),('移除的立体中心','removed_stereocenters'),
                ('移除的双键立体定义','removed_double_bond_stereo'),('保留原子的价态变化','atom_state_changes'),
                ('保留原子的 CIP 变化','atom_CIP_changes'),('保留双键的构型变化','double_bond_stereo_changes'),
                ('原片段来源记录','lineage_before'),('裁切后片段来源记录','lineage_after')]:show(label,preview.get(key,[]))
        if self.crop_prepared and not self.crop_prepared['no_change']:
            lines.extend([self.text('保存与撤销容量'),self.text('保留历史点')+': '+str(len(self.crop_prepared['history']['states'])),
                self.text('将移除的旧历史点')+': '+str(self.crop_prepared['dropped_history']),
                self.text('完整档案字节')+': '+str(self.crop_prepared['archive_bytes']),''])
        lines.append(self.text('应用后需重新明确总电荷和自旋；原扫描及 NEB 设置会清除，旧计算文件保持原样。'
            if preview['removed_atom_ids']else'范围包含整个分子，未产生裁切编辑。'))
        self.crop_report.setPlainText('\n'.join(lines))

    def apply_crop(self):
        if not self.crop_ack.isChecked()or self.crop_prepared is None:return
        if self.crop_binding!=self.crop_identity():self.crop_changed();self.crop_message('分子或计算设置已变化，请重新预览裁切。');return
        if not self.workspace.fragment_ready():return
        result=self.crop_prepared['result'];no_change=self.crop_prepared['no_change']
        if self.workspace.commit(result)is False:return
        self.cancel_crop();self.crop_message('范围包含整个分子，未产生裁切编辑。'if no_change else'裁切已应用，可撤销或保存；当前几何尚未优化。')

    def target_changed(self,*_):
        if not self.updating_target:self.target_dirty=True

    def configure_scan(self):
        try:
            _,ids,_,_=self.selection_definition()
            self.workspace.show_scan_options(atom_ids=list(ids))
        except (ValueError,KeyError) as error:self.workspace.wb.notice(str(error))

    def target_value(self):
        return self.target.value() if self.target_dirty else self.selection_definition()[3]

    def lock_changed(self,checked):
        if checked:
            try:
                kind,ids,_,_=self.selection_definition();self.locked_definition=(kind,list(ids))
            except (ValueError,KeyError):
                self.lock_definition.setChecked(False);return
        else:self.locked_definition=None
        self.refresh()

    def capture_side(self,label):
        try:
            if self.locked_definition is None:raise ValueError('请先保持当前内坐标，再选择并读取两侧原子')
            graph=self.workspace.page.chemical_graph or {};ids=graph.get('atom_ids',[])
            chosen=rigid_selection(ids,graph.get('bonds',[]),dict(selected_ids=self.workspace.selected_ids(),
                include_terminal_hydrogens=self.include_group_h.isChecked()),[a.element for a in self.workspace.page.model.atoms])
            self.side_groups[label]=[ids[i] for i in chosen]
            self.side_modes[label].setCurrentIndex(self.side_modes[label].findData('selection'));self.refresh()
        except (ValueError,KeyError) as exc:self.workspace.wb.notice(str(exc))

    def geometry_options(self):
        kind,ids,_,_=self.selection_definition();side=self.side.currentData()
        result=dict(kind=kind,atom_ids=ids,target=self.target_value(),moving_side=side)
        active=['first','last'] if side=='both' else [side]
        if side=='both' or any(self.side_modes[label].currentData()!='branch' for label in active):
            modes={label:self.side_modes[label].currentData() if label in active else 'fixed' for label in self.side_modes}
            result['side_modes']=modes
            for label,mode in modes.items():
                if mode=='selection':result[label+'_ids']=list(self.side_groups[label])
        return result

    def build_transform_tab(self):
        page=QWidget();layout=QVBoxLayout(page)
        self.transform_scroll=QScrollArea();self.transform_scroll.setWidgetResizable(True)
        self.transform_scroll.setWidget(page);self.tabs.addTab(self.transform_scroll,'选区变换')
        self.transform_selection=QLabel();self.transform_selection.setWordWrap(True);layout.addWidget(self.transform_selection)
        row=QHBoxLayout();layout.addLayout(row);row.addWidget(QLabel('范围'))
        self.scope=QComboBox()
        for label,key in [('当前选区','selection'),('选区所在连通片段','components'),('整个分子','all')]:self.scope.addItem(label,key)
        row.addWidget(self.scope,1);self.include_h=QCheckBox('包含所选骨架的末端氢');self.include_h.setChecked(True)
        self.include_h.setToolTip('包含全部相连的末端氢及其核素标签；冻结原子仍不能移动。');layout.addWidget(self.include_h)
        group=QGroupBox('三维坐标');form=QVBoxLayout(group);layout.addWidget(group)
        self.transform_mode=QComboBox()
        for label,key in [('平移与旋转','rigid'),('移动中心','center'),('对齐主轴','principal_axes'),
                          ('镜像','mirror'),('中心反演','invert')]:
            self.transform_mode.addItem(label,key)
        row=QHBoxLayout();form.addLayout(row);row.addWidget(QLabel('坐标操作'));row.addWidget(self.transform_mode,1)
        self.mass_weighted=QCheckBox('按原子质量加权（含同位素）');form.addWidget(self.mass_weighted)
        self.translation_host=QWidget();row=QHBoxLayout(self.translation_host);row.setContentsMargins(0,0,0,0)
        form.addWidget(self.translation_host)
        self.translation=[number() for _ in range(3)]
        row.addWidget(QLabel('平移 / Å'))
        for axis,field in zip('XYZ',self.translation):row.addWidget(QLabel(axis));row.addWidget(field)
        self.rotation_host=QWidget();rotation_layout=QVBoxLayout(self.rotation_host)
        rotation_layout.setContentsMargins(0,0,0,0);form.addWidget(self.rotation_host)
        self.rotation_input=QComboBox();self.rotation_input.addItem('旋转轴与角度','axis');self.rotation_input.addItem('旋转矩阵','matrix')
        rotation_layout.addWidget(self.rotation_input)
        self.axis=[number(value) for value in (0.,0.,1.)];self.angle=number(0.,-360.,360.,6)
        self.axis_host=QWidget();axis_layout=QVBoxLayout(self.axis_host);axis_layout.setContentsMargins(0,0,0,0)
        rotation_layout.addWidget(self.axis_host);row=QHBoxLayout();axis_layout.addLayout(row);row.addWidget(QLabel('旋转轴'))
        for axis,field in zip('XYZ',self.axis):row.addWidget(QLabel(axis));row.addWidget(field)
        row=QHBoxLayout();axis_layout.addLayout(row)
        row.addWidget(QLabel('角度 / °'));row.addWidget(self.angle)
        self.matrix_host=QWidget();matrix_layout=QGridLayout(self.matrix_host);matrix_layout.setContentsMargins(0,0,0,0)
        rotation_layout.addWidget(self.matrix_host)
        matrix_layout.addWidget(QLabel('主动旋转：列向量 x′ = R(x − o) + o + t'),0,0,1,3)
        self.matrix=[]
        for i in range(3):
            fields=[]
            for j in range(3):
                field=number(float(i==j),-1.,1.,12);matrix_layout.addWidget(field,i+1,j);fields.append(field)
            self.matrix.append(fields)
        self.center_host=QWidget();row=QHBoxLayout(self.center_host);row.setContentsMargins(0,0,0,0)
        form.addWidget(self.center_host);row.addWidget(QLabel('目标中心 / Å'))
        self.center_target=[number() for _ in range(3)]
        for axis,field in zip('XYZ',self.center_target):row.addWidget(QLabel(axis));row.addWidget(field)
        self.mirror_host=QWidget();row=QHBoxLayout(self.mirror_host);row.setContentsMargins(0,0,0,0)
        form.addWidget(self.mirror_host);row.addWidget(QLabel('镜面法向量'))
        self.mirror_normal=[number(value) for value in (0.,0.,1.)]
        for axis,field in zip('XYZ',self.mirror_normal):row.addWidget(QLabel(axis));row.addWidget(field)
        self.origin_mode=QComboBox();self.origin_mode.addItem('选区几何中心','center');self.origin_mode.addItem('指定坐标','explicit')
        self.origin_mode.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self.origin=[number() for _ in range(3)]
        self.origin_host=QWidget();origin_layout=QVBoxLayout(self.origin_host);origin_layout.setContentsMargins(0,0,0,0)
        form.addWidget(self.origin_host)
        self.origin_caption=QLabel('旋转原点')
        row=QHBoxLayout();origin_layout.addLayout(row);row.addWidget(self.origin_caption);row.addWidget(self.origin_mode,1)
        row=QHBoxLayout();origin_layout.addLayout(row);row.addWidget(QLabel('原点 / Å'))
        for axis,field in zip('XYZ',self.origin):row.addWidget(QLabel(axis));row.addWidget(field)
        self.transform_button=QPushButton('应用三维变换');self.transform_button.clicked.connect(self.apply_transform);form.addWidget(self.transform_button)
        self.transform_note=QLabel();self.transform_note.setWordWrap(True);form.addWidget(self.transform_note)
        self.frame_report=QPlainTextEdit();self.frame_report.setReadOnly(True);self.frame_report.setMaximumHeight(155)
        self.frame_report.setAccessibleName('最近坐标操作');form.addWidget(self.frame_report)
        group=QGroupBox('二维绘图布局');form=QVBoxLayout(group);layout.addWidget(group)
        self.layout_translation=[number() for _ in range(2)];self.layout_angle=number(0.,-360.,360.,6)
        self.layout_scale=number(1.,.01,100.,6)
        row=QHBoxLayout();form.addLayout(row);row.addWidget(QLabel('绘图平移'))
        for axis,field in zip('XY',self.layout_translation):row.addWidget(QLabel(axis));row.addWidget(field)
        row=QHBoxLayout();form.addLayout(row)
        row.addWidget(QLabel('旋转 / °'));row.addWidget(self.layout_angle);row.addWidget(QLabel('缩放'));row.addWidget(self.layout_scale)
        self.layout_button=QPushButton('应用绘图布局');self.layout_button.clicked.connect(self.apply_layout);form.addWidget(self.layout_button)
        note=QLabel('仅改变二维示意位置，不改变三维结构、电子态或计算结果。')
        note.setWordWrap(True);form.addWidget(note)
        self.transform_status=QLabel('从空白处拖动可框选多个可见原子；也可在原子表中选择。')
        self.transform_status.setWordWrap(True);layout.addWidget(self.transform_status);layout.addStretch()
        close=QPushButton('关闭');close.clicked.connect(self.hide);layout.addWidget(close)
        self.scope.currentIndexChanged.connect(self.refresh_transform)
        self.include_h.toggled.connect(self.refresh_transform)
        self.origin_mode.currentIndexChanged.connect(self.refresh_transform)
        self.transform_mode.currentIndexChanged.connect(self.refresh_transform)
        self.mass_weighted.toggled.connect(self.refresh_transform)
        self.rotation_input.currentIndexChanged.connect(self.refresh_transform)

    def build_order_tab(self):
        self.order_stamp=None;self.order_original=[];self.order_pending=[];self.order_language=None
        page=QWidget();layout=QVBoxLayout(page);self.tabs.addTab(page,'原子顺序')
        note=QLabel('调整完整原子表的顺序；稳定身份、原子标签、坐标、连接和几何位点保持不变。扫描及 NEB 端点按身份映射；旧计算保留原始编号。')
        note.setWordWrap(True);layout.addWidget(note)
        self.order_table=QTableWidget(0,6);self.order_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.order_table.setSelectionBehavior(QAbstractItemView.SelectRows);self.order_table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.order_table.setWordWrap(False);self.order_table.verticalHeader().hide();layout.addWidget(self.order_table,1)
        self.order_table.setToolTip('Alt+↑/↓ 调整顺序；Ctrl+Z 撤销，Ctrl+Shift+Z 重做。')
        self.order_shortcuts=[]
        for keys,action in [('Alt+Up',lambda:self.move_order(-1)),('Alt+Down',lambda:self.move_order(1)),
                ('Ctrl+Z',lambda:self.workspace.page.history.move(-1)),('Ctrl+Shift+Z',lambda:self.workspace.page.history.move(1)),
                ('Ctrl+Y',lambda:self.workspace.page.history.move(1))]:
            shortcut=QShortcut(QKeySequence(keys),self.order_table);shortcut.setContext(Qt.WidgetWithChildrenShortcut)
            shortcut.activated.connect(action);self.order_shortcuts.append(shortcut)
        header=self.order_table.horizontalHeader()
        for i,width in enumerate((105,110,120,75,55)):
            header.setSectionResizeMode(i,QHeaderView.Fixed);self.order_table.setColumnWidth(i,width)
        header.setSectionResizeMode(5,QHeaderView.Stretch)
        row=QHBoxLayout();layout.addLayout(row)
        self.order_up=QPushButton('上移');self.order_up.clicked.connect(lambda:self.move_order(-1));row.addWidget(self.order_up)
        self.order_down=QPushButton('下移');self.order_down.clicked.connect(lambda:self.move_order(1));row.addWidget(self.order_down)
        self.order_reverse=QPushButton('反转顺序');self.order_reverse.clicked.connect(self.reverse_order);row.addWidget(self.order_reverse)
        self.order_reset=QPushButton('恢复当前顺序');self.order_reset.clicked.connect(self.reset_order);row.addWidget(self.order_reset)
        row=QHBoxLayout();layout.addLayout(row);self.order_sort=QComboBox()
        self.order_sort.addItem('按元素名称排序','element');self.order_sort.addItem('按原子标签序号排序','serial')
        row.addWidget(self.order_sort,1);self.order_sort_button=QPushButton('排序');self.order_sort_button.clicked.connect(self.sort_order);row.addWidget(self.order_sort_button)
        self.order_apply=QPushButton('应用原子顺序');self.order_apply.clicked.connect(self.apply_order);layout.addWidget(self.order_apply)
        self.order_status=QLabel();self.order_status.setWordWrap(True);layout.addWidget(self.order_status)
        self.order_report=QPlainTextEdit();self.order_report.setReadOnly(True);self.order_report.setMaximumHeight(80);layout.addWidget(self.order_report)
        close=QPushButton('关闭');close.clicked.connect(self.hide);layout.addWidget(close)
        self.order_table.itemSelectionChanged.connect(self.order_buttons)

    def refresh_order(self):
        stamp=self.workspace.stamp();graph=self.workspace.page.chemical_graph or {};ids=graph.get('atom_ids',[])
        language=self.workspace.wb.window.presentation.language
        if stamp==self.order_stamp and language==self.order_language:return
        discarded=self.order_stamp is not None and stamp!=self.order_stamp and self.order_pending!=self.order_original
        if stamp!=self.order_stamp:
            self.order_stamp=stamp;self.order_original=list(ids);self.order_pending=list(ids)
        self.render_order()
        if discarded:self.order_status.setText(self.text('分子已变化，未应用旧原子顺序。'))
        provenance=graph.get('coordinate_provenance');last=provenance.get('last_change')if isinstance(provenance,dict)and provenance.get('kind')=='atom_reorder'else None
        self.order_report.setVisible(isinstance(last,dict))
        if isinstance(last,dict):
            old=last.get('source_order_atom_ids');new=last.get('result_order_atom_ids');mapping=last.get('old_to_new_index')
            if (last.get('kind')!='reorder'or type(last.get('index_base'))is not int or last['index_base']!=0
                    or not isinstance(old,list)or not isinstance(new,list)or not isinstance(mapping,list)
                    or not 1<=len(old)<=500 or len(new)!=len(old)or len(mapping)!=len(old)
                    or any(not isinstance(i,str)for i in old+new)or len(set(old))!=len(old)
                    or set(old)!=set(new)or any(type(i)is not int for i in mapping)
                    or sorted(mapping)!=list(range(len(old)))or any(new[n]!=identity for identity,n in zip(old,mapping))):
                self.order_report.setPlainText(self.text('原子重排记录不完整'))
            else:self.order_report.setPlainText(self.text('最近原子重排：旧序号 → 新序号')+'\n'+
                '\n'.join(f'{i+1} → {n+1}  {identity}'for i,(identity,n)in enumerate(zip(old,mapping))))
        else:self.order_report.clear()
        self.order_table.parentWidget().layout().activate()
        item=self.order_table.currentItem()
        if item:self.order_table.scrollToItem(item)

    def render_order(self,selected=None):
        if self.order_stamp!=self.workspace.stamp():self.refresh_order();return
        self.order_language=self.workspace.wb.window.presentation.language
        graph=self.workspace.page.chemical_graph or {};ids=graph.get('atom_ids',[])
        if selected is None and self.order_table.currentRow()>=0:
            item=self.order_table.item(self.order_table.currentRow(),5);selected=item.data(Qt.UserRole)if item else None
        atoms=dict(zip(ids,self.workspace.page.model.atoms));indices={identity:n+1 for n,identity in enumerate(ids)}
        cip={ids[r['atom']-1]:r['CIP']for r in graph.get('stereocenters',[])}
        self.order_table.blockSignals(True);self.order_table.setRowCount(len(self.order_pending))
        self.order_table.setHorizontalHeaderLabels([self.text(v)for v in ('新序号','当前序号','原子标签','元素','CIP','稳定身份')])
        for n,identity in enumerate(self.order_pending):
            atom=atoms[identity]
            for column,value in enumerate((n+1,indices[identity],atom.name,atom.element,cip.get(identity,''),identity)):
                item=QTableWidgetItem(str(value));item.setToolTip(str(value));item.setData(Qt.UserRole,identity);self.order_table.setItem(n,column,item)
            if identity==selected:self.order_table.selectRow(n)
        self.order_table.blockSignals(False);self.order_buttons()

    def order_buttons(self):
        row=self.order_table.currentRow();count=len(self.order_pending)
        self.order_up.setEnabled(row>0);self.order_down.setEnabled(0<=row<count-1)
        for button in (self.order_reverse,self.order_sort_button):button.setEnabled(count>1)
        changed=self.order_pending!=self.order_original
        self.order_reset.setEnabled(changed);self.order_apply.setEnabled(bool(count)and changed)
        self.order_status.setText(self.text('顺序已调整，尚未应用。'if changed else '当前顺序未改变。'))

    def move_order(self,delta):
        row=self.order_table.currentRow();target=row+delta
        if not 0<=row<len(self.order_pending)or not 0<=target<len(self.order_pending):return
        identity=self.order_pending.pop(row);self.order_pending.insert(target,identity);self.render_order(identity)

    def reverse_order(self):self.order_pending.reverse();self.render_order()

    def reset_order(self):self.order_pending=list(self.order_original);self.render_order()

    def sort_order(self):
        if self.order_stamp!=self.workspace.stamp():self.refresh_order();return
        ids=(self.workspace.page.chemical_graph or {}).get('atom_ids',[]);atoms=dict(zip(ids,self.workspace.page.model.atoms))
        key=self.order_sort.currentData();self.order_pending.sort(key=lambda i:getattr(atoms[i],key));self.render_order()

    def apply_order(self):
        try:
            if self.order_stamp!=self.workspace.stamp():
                self.refresh_order();raise ValueError('原子重排期间分子已变化，请重新调整顺序')
            request=self.workspace.current_request('model_info');request['operation']='model_geometry'
            request['structure_transform']=dict(mode='reorder',atom_ids=list(self.order_pending))
            selected=self.workspace.selected_ids()
            def done():
                self.workspace.select_atom_ids(selected);self.refresh_order()
                self.order_status.setText(self.text('原子顺序已应用，可撤销；坐标和连接保持不变。'))
            self.workspace.quick_request(request,done)
        except (ValueError,KeyError)as exc:self.workspace.wb.notice(str(exc))

    def selection_options(self):
        return dict(selected_ids=self.workspace.selected_ids(),scope=self.scope.currentData(),
                    include_terminal_hydrogens=self.include_h.isChecked())

    def refresh_transform(self,*_):
        graph=self.workspace.page.chemical_graph or {};options=self.selection_options()
        mode=self.transform_mode.currentData();manual=mode=='rigid';center_mode=mode=='center'
        mass_mode=mode in {'center','principal_axes'};improper=mode in {'mirror','invert'}
        weighted=mass_mode and self.mass_weighted.isChecked()
        self.mass_weighted.setVisible(mass_mode);self.translation_host.setVisible(manual)
        self.rotation_host.setVisible(manual);self.center_host.setVisible(center_mode)
        self.mirror_host.setVisible(mode=='mirror')
        self.origin_host.setVisible(not center_mode)
        self.origin_caption.setText(self.text('镜面经过点' if mode=='mirror' else '反演中心' if mode=='invert' else '旋转原点'))
        self.transform_note.setText(self.text(
            '镜像与反演改变实际坐标；局部操作也可能改变边界立体构型。冻结原子、连接和约束仍检查；不执行能量优化。'
            if improper else '保持选区内部距离；边界连接、冻结原子和内坐标约束同时检查。相机旋转不改变分子坐标。'))
        self.axis_host.setVisible(self.rotation_input.currentData()=='axis')
        self.matrix_host.setVisible(self.rotation_input.currentData()=='matrix')
        self.origin_mode.setItemText(0,self.text('选区质心' if weighted else '选区几何中心'))
        explicit=self.origin_mode.currentData()=='explicit'
        for field in self.origin:field.setEnabled(explicit)
        scope_enabled=False
        try:
            indices=rigid_selection(graph.get('atom_ids',[]),graph.get('bonds',[]),options,
                                    [a.element for a in self.workspace.page.model.atoms])
            message=f'当前选中 {len(options["selected_ids"])} 个原子，变换范围包含 {len(indices)} 个原子。'
            scope_enabled=bool(self.workspace.page.molblock)
            atoms=self.workspace.page.model.atoms
            computed=coordinate_center([[a.x,a.y,a.z] for a in atoms],indices,
                masses=graph.get('atomic_masses_amu',[]) if weighted else None)
            if not explicit:
                for value,field in zip(computed,self.origin):field.setValue(value)
            enabled=scope_enabled
        except (ValueError,KeyError,IndexError) as exc:
            message=str(exc) if isinstance(exc,ValueError) and graph.get('atom_ids') else '请先载入分子并选择原子，或明确选择整个分子。'
            enabled=False
        presentation=getattr(self.workspace.wb.window,'presentation',None)
        if presentation and presentation.language=='en':message=presentation.english(message)
        self.transform_selection.setText(message)
        self.transform_button.setEnabled(enabled);self.layout_button.setEnabled(scope_enabled)
        self.refresh_frame_report()

    def refresh_frame_report(self):
        self.frame_report.setAccessibleName(self.text('最近坐标操作'))
        provenance=(self.workspace.page.chemical_graph or {}).get('coordinate_provenance')
        improper=isinstance(provenance,dict) and provenance.get('kind')=='improper_transform'
        details=provenance.get('last_change') if isinstance(provenance,dict) and provenance.get('kind') in ('rigid_transform','improper_transform') else None
        self.frame_report.setVisible(isinstance(details,dict))
        if not isinstance(details,dict):self.frame_report.clear();return
        def vector(values):
            if (not isinstance(values,list) or len(values)!=3
                    or any(type(v) not in {int,float} or not math.isfinite(v) for v in values)):
                raise ValueError('坐标操作记录不完整')
            return '  '.join(f'{value:.12f}' for value in values)
        try:
            lines=[self.text('最近坐标操作')]
            matrix=details.get('orthogonal_matrix' if improper else 'rotation')
            if not isinstance(matrix,list) or len(matrix)!=3:raise ValueError('坐标操作记录不完整')
            if improper:
                lines.extend(self.improper_report(details))
            frame=details.get('coordinate_frame')
            if isinstance(frame,dict):
                weighted=frame.get('mass_weighted')
                if type(weighted) is not bool:raise ValueError('坐标操作记录不完整')
                lines.append(self.text('变换前中心 / Å')+': '+vector(frame.get('center_angstrom')))
                if 'target_angstrom' in frame:
                    lines.append(self.text('目标中心 / Å')+': '+vector(frame['target_angstrom']))
                if weighted:
                    mass=frame.get('total_mass_amu')
                    if type(mass) not in {int,float} or not math.isfinite(mass) or mass<=0:raise ValueError('坐标操作记录不完整')
                    lines.append(self.text('范围总原子质量 / u')+f': {mass:.12g}')
                if 'principal_inertia_moments' in frame:
                    if (frame.get('moment_unit')!=('u*angstrom^2' if weighted else 'angstrom^2')
                            or type(frame.get('axes_distinct')) is not bool
                            or type(frame.get('laboratory_gauge_used')) is not bool):
                        raise ValueError('坐标操作记录不完整')
                    lines.append(self.text('主惯性矩' if weighted else '几何主矩')+
                        ' / '+('u·Å²' if weighted else 'Å²')+
                        ': '+vector(frame['principal_inertia_moments']))
                    if frame.get('axes_distinct') is False:
                        lines.append(self.text('主轴存在简并，方向由约定确定'))
                    if frame.get('laboratory_gauge_used'):
                        lines.append(self.text('未确定的方向采用实验室坐标轴约定'))
            lines.append(self.text('实际正交变换矩阵（列向量约定）' if improper else '实际旋转矩阵（列向量约定）'))
            lines.extend(vector(row) for row in matrix)
            origin_label=('镜面经过点 / Å' if details.get('mode')=='mirror' else '反演中心 / Å') if improper else '旋转原点 / Å'
            lines.append(self.text(origin_label)+': '+vector(details.get('origin')))
            if improper and details.get('mode')=='mirror':
                lines.append(self.text('镜面单位法向量')+': '+vector(details.get('plane_unit_normal')))
            lines.append(self.text('实际平移 / Å')+': '+vector(details.get('translation')))
            self.frame_report.setPlainText('\n'.join(lines))
        except ValueError as exc:self.frame_report.setPlainText(self.text(str(exc)))

    def improper_report(self,details):
        """Inspect stored observations; CIP labels and labelled volume are distinct."""
        def invalid():raise ValueError('坐标操作记录不完整')
        def rows(value,limit):
            if not isinstance(value,list) or len(value)>limit or any(not isinstance(r,dict) for r in value):invalid()
            return value
        def identity(value):
            if not isinstance(value,str) or not value or len(value)>256:invalid()
            return value
        def label(value):
            if value is None:return self.text('未定义')
            if not isinstance(value,str) or len(value)>64:invalid()
            names={'STEREOE':'E','STEREOZ':'Z','STEREOCIS':'cis','STEREOTRANS':'trans',
                   'STEREOANY':self.text('未确定'),'STEREONONE':self.text('未定义')}
            return names.get(value,value)
        mode=details.get('mode');whole=details.get('whole_molecule_transform')
        if mode not in ('mirror','invert') or type(whole) is not bool:invalid()
        stereo=details.get('stereochemistry')
        if not isinstance(stereo,dict) or stereo.get('double_bond_label_representation')!='RDKit_3D_bond_stereo_enum':invalid()
        atoms=rows(stereo.get('atom_CIP_changes'),500);bonds=rows(stereo.get('double_bond_stereo_changes'),500)
        hands=rows(stereo.get('local_handedness'),500);sites=rows(details.get('geometry_center_reflections',[]),128)
        lines=[self.text('镜像' if mode=='mirror' else '中心反演')+' · '+self.text('整个分子' if whole else '局部选区'),
               self.text('立体标签按当前三维坐标更新；此操作未执行能量优化。'),
               self.text('原子 CIP 变化')+f': {len(atoms)} · '+self.text('双键构型变化')+f': {len(bonds)}']
        flips=0
        for row in hands:
            identity(row.get('atom_id'))
            if 'local_geometry_scope' in row:continue
            old=row.get('labelled_hand_before');new=row.get('labelled_hand_after')
            if any(v is not None and (type(v) is not int or v not in (-1,1)) for v in (old,new)):invalid()
            if old is not None and new is not None and old!=new:flips+=1
        lines.append(self.text('有向局部体积反号')+f': {flips} · '+self.text('几何位点重排')+f': {len(sites)}')
        for row in atoms:
            lines.append('CIP '+identity(row.get('atom_id'))+': '+label(row.get('before'))+' → '+label(row.get('after')))
        for row in bonds:
            ids=row.get('atom_ids')
            if not isinstance(ids,list) or len(ids)!=2:invalid()
            lines.append(self.text('双键')+' '+identity(ids[0])+' / '+identity(ids[1])+': '+label(row.get('before'))+' → '+label(row.get('after')))
        for row in hands:
            if 'local_geometry_scope' in row:continue
            volumes=[row.get(k) for k in ('volume_before_angstrom3','volume_after_angstrom3')]
            if any(type(v) not in {int,float} or not math.isfinite(v) for v in volumes):invalid()
            lines.append(self.text('有向局部体积 / Å³')+' '+identity(row['atom_id'])+
                f': {volumes[0]:.12g} → {volumes[1]:.12g} · CIP '+label(row.get('CIP_before'))+' → '+label(row.get('CIP_after')))
        for row in sites:
            mapping=row.get('old_to_new_slot')
            if (not isinstance(mapping,list) or not 1<=len(mapping)<=10 or any(type(v) is not int for v in mapping)
                    or sorted(mapping)!=list(range(len(mapping)))):invalid()
            lines.append(self.text('位点')+' '+identity(row.get('center_id'))+': '+', '.join(f'{i+1}→{v+1}' for i,v in enumerate(mapping)))
        return lines

    def apply_transform(self):
        try:
            request=self.workspace.current_request('model_geometry');options=self.selection_options()
            mode=self.transform_mode.currentData()
            if mode=='rigid':
                options['translation']=[f.value() for f in self.translation]
                if self.rotation_input.currentData()=='matrix':options['matrix']=[[f.value() for f in row] for row in self.matrix]
                else:options.update(axis=[f.value() for f in self.axis],degrees=self.angle.value())
            elif mode in {'mirror','invert'}:
                options['mode']=mode
                if mode=='mirror':options['normal']=[f.value() for f in self.mirror_normal]
            else:
                options.update(mode=mode,mass_weighted=self.mass_weighted.isChecked())
                if mode=='center':options['target']=[f.value() for f in self.center_target]
            if mode!='center' and self.origin_mode.currentData()=='explicit':options['origin']=[f.value() for f in self.origin]
            request['rigid_transform']=options;selected=list(options['selected_ids'])
            def done():
                self.workspace.select_atom_ids(selected)
                self.refresh();self.transform_status.setText(self.text('已应用坐标变换，可撤销；尚未重新优化或计算。'))
            self.workspace.quick_request(request,done)
        except (ValueError,KeyError) as exc:self.workspace.wb.notice(str(exc))

    def apply_layout(self):
        try:
            if self.workspace.drawing_busy or self.workspace.draw_queue or self.workspace.wb.pending:
                raise ValueError('请等待当前编辑完成后再调整绘图布局')
            graph=self.workspace.page.chemical_graph or {};options=self.selection_options()
            options.update(translation=[f.value() for f in self.layout_translation],degrees=self.layout_angle.value(),scale=self.layout_scale.value())
            points=layout_edit(graph.get('layout2d'),graph.get('atom_ids',[]),graph.get('bonds',[]),options,
                               [a.element for a in self.workspace.page.model.atoms])
            if points==graph['layout2d']:
                self.transform_status.setText('绘图布局未改变，未产生编辑。');return
            graph['layout2d']=points;self.workspace.page.model.geometryChanged.emit()
            self.transform_status.setText('已调整二维布局，可撤销；三维坐标和计算状态未改变。')
        except (ValueError,KeyError) as exc:self.workspace.wb.notice(str(exc))

    def selection_definition(self):
        ids=(list(self.locked_definition[1]) if self.locked_definition else self.workspace.selected_ids())
        kind={2:'B',3:'A',4:'D'}.get(len(ids))
        if not kind:raise ValueError('请按顺序选择 2、3 或 4 个原子')
        graph=self.workspace.page.chemical_graph or {};all_ids=graph.get('atom_ids',[])
        xyz=[[a.x,a.y,a.z] for a in self.workspace.page.model.atoms]
        indices=[all_ids.index(v) for v in ids]
        value=coordinate_value(xyz,kind,indices)
        return kind,ids,indices,value

    def refresh(self):
        self.refresh_transform()
        self.refresh_order()
        self.refresh_crop()
        current_ids=(self.workspace.page.chemical_graph or {}).get('atom_ids',[])
        if self.locked_definition and any(i not in current_ids for i in self.locked_definition[1]):
            self.lock_definition.setChecked(False)
        try:
            kind,ids,indices,value=self.selection_definition();key=(kind,tuple(ids))
            unit='Å' if kind=='B' else '°';name={'B':'键长','A':'键角','D':'二面角'}[kind]
            self.selection.setText(self.text(name)+': '+'—'.join(str(i+1) for i in indices)+f' · {self.text("当前值")} {value:.8f} {unit}')
            self.target.setSuffix(' '+unit)
            self.updating_target=True
            if key!=self.key:
                self.target_dirty=False;self.side_groups={'first':[],'last':[]}
            if not self.target_dirty:
                self.target.setRange(*({'B':(.2,100),'A':(.1,179.9),'D':(-180,180)}[kind]));self.target.setValue(value)
            self.updating_target=False
            self.key=key;self.apply_button.setEnabled(True);self.add_button.setEnabled(True)
        except (ValueError,IndexError,KeyError):
            self.selection.setText(self.text('请选择 2 个原子测距离、3 个测角度、4 个测二面角。'))
            self.apply_button.setEnabled(False);self.add_button.setEnabled(False);self.key=None
        side=self.side.currentData();all_ids=(self.workspace.page.chemical_graph or {}).get('atom_ids',[])
        for label,mode in self.side_modes.items():
            active=side=='both' or side==label;mode.setEnabled(active)
            self.side_capture[label].setEnabled(active and self.locked_definition is not None)
            values=self.side_groups[label];indices=[str(all_ids.index(i)+1) if i in all_ids else '?' for i in values]
            summary=(str(len(values))+' '+self.text('原子')+' · '+', '.join(indices[:12])+(' …' if len(indices)>12 else '')) if values else self.text('未读取选区')
            self.side_labels[label].setText(summary);self.side_labels[label].setToolTip(', '.join(indices))
        self.lock_definition.setEnabled(self.key is not None or self.lock_definition.isChecked())
        self.scan_button.setEnabled(self.key is not None)
        graph=self.workspace.page.chemical_graph or {};ids=graph.get('atom_ids',[])
        xyz=[[a.x,a.y,a.z] for a in self.workspace.page.model.atoms]
        rows=graph.get('internal_constraints',[]);self.table.setRowCount(len(rows))
        for i,row in enumerate(rows):
            try:
                observation=constraint_observations(xyz,ids,[row])[0]
                values=[{'B':'键长','A':'键角','D':'二面角'}[row['kind']],'—'.join(str(ids.index(v)+1) for v in row['atom_ids']),f"{row['target']:.6f}",f"{observation['value']:.6f}",f"{observation['residual']:.6f}",'Å' if row['kind']=='B' else '°']
            except (ValueError,IndexError,KeyError):values=[row.get('kind','?'),'无效定义',str(row.get('target','?')),'未定义','未定义','']
            for col,value in enumerate(values):self.table.setItem(i,col,QTableWidgetItem(value))

    def apply_geometry(self):
        try:
            kind,ids,_,_=self.selection_definition()
            request=self.workspace.current_request('model_geometry')
            request['geometry_edit']=self.geometry_options()
            def done():
                graph=self.workspace.page.chemical_graph or {}
                for i,identity in enumerate(ids):self.workspace.page.pick(graph['atom_ids'].index(identity)+1,additive=i>0)
                self.refresh();self.status.setText(self.text('已修改内坐标；可撤销。端点或选区的边界连接可能变化，此操作未执行能量优化。'))
            self.workspace.quick_request(request,done)
        except (ValueError,KeyError) as exc:self.workspace.wb.notice(str(exc))

    def add_constraint(self):
        try:
            kind,ids,_,_=self.selection_definition();graph=self.workspace.page.chemical_graph
            if self.workspace.coordinate_draft is not None:raise ValueError('请先应用或取消原子表中的坐标修改')
            rows=normalize_constraints(graph.get('internal_constraints',[])+[dict(kind=kind,atom_ids=ids,target=self.target_value())],graph['atom_ids'])
            graph['internal_constraints']=rows;self.workspace.page.model.geometryChanged.emit()
            self.status.setText(self.text('已保存目标约束；当前坐标尚未因此改变。点击“按这些约束优化”应用。'));self.refresh()
        except (ValueError,KeyError) as exc:self.workspace.wb.notice(str(exc))

    def remove_constraints(self):
        graph=self.workspace.page.chemical_graph
        if not graph:return
        selected={i.row() for i in self.table.selectionModel().selectedRows()}
        graph['internal_constraints']=[r for i,r in enumerate(graph.get('internal_constraints',[])) if i not in selected]
        self.workspace.page.model.geometryChanged.emit();self.refresh()
