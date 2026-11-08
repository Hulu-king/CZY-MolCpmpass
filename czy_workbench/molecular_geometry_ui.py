"""Non-owning geometry tools over MolecularWorkspace's current document."""
import math
from PySide6.QtCore import Qt
from PySide6.QtGui import QShortcut,QKeySequence
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,
    QDoubleSpinBox,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QAbstractItemView,
    QWidget,QTabWidget,QCheckBox,QGroupBox,QFormLayout,QGridLayout,QScrollArea,QPlainTextEdit)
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
        self.refresh()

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
