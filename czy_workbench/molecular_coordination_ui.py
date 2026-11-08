"""Geometric site controls over the workspace's one molecule and undo history."""
import copy

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QFormLayout,QLabel,
    QComboBox,QSpinBox,QDoubleSpinBox,QPushButton,QTableWidget,QTableWidgetItem,
    QHeaderView,QCheckBox,QAbstractItemView)

from .molecular_coordination import CATALOG,LIGANDS,effective_frame,read_connections
from .molecular_backend import FRAGMENTS
from .research import ELEMENT_SYMBOLS
from .electronic_masses import MAX_ISOTOPE_NUMBER


def number(lower,upper,value,decimals=4):
    widget=QDoubleSpinBox();widget.setDecimals(decimals);widget.setRange(lower,upper);widget.setValue(value)
    return widget


class CoordinationDialog(QDialog):
    def __init__(self,workspace):
        super().__init__(workspace);self.workspace=workspace;self.key=None;self.updating=False
        self.setWindowTitle('几何位点与配体');self.resize(860,700)
        layout=QVBoxLayout(self)
        note=QLabel('几何位点用于构建初始结构，不代表杂化、氧化态或优化结果。空位不是原子；完成接入后才能计算或导出结构，未完成的构建可保存为分子工作档案。')
        note.setWordWrap(True);layout.addWidget(note)
        row=QHBoxLayout();layout.addLayout(row)
        row.addWidget(QLabel('中心'));self.center=QComboBox();row.addWidget(self.center,1)
        select=QPushButton('用选中原子作中心');select.clicked.connect(self.use_selected_center);row.addWidget(select)
        row=QHBoxLayout();layout.addLayout(row)
        self.element=QComboBox();self.element.addItems(ELEMENT_SYMBOLS);self.element.setCurrentText('C')
        self.charge=QSpinBox();self.charge.setRange(-8,8)
        self.isotope=QSpinBox();self.isotope.setRange(0,MAX_ISOTOPE_NUMBER);self.isotope.setSpecialValueText('未指定核素')
        for label,widget in [('新中心元素',self.element),('形式电荷',self.charge),('同位素',self.isotope)]:
            row.addWidget(QLabel(label));row.addWidget(widget)
        self.position=[number(-9999,9999,0) for _ in range(3)]
        row=QHBoxLayout();layout.addLayout(row)
        row.addWidget(QLabel('新中心位置 / Å'))
        for label,widget in zip('XYZ',self.position):row.addWidget(QLabel(label));row.addWidget(widget)
        row=QHBoxLayout();layout.addLayout(row)
        self.geometry=QComboBox()
        self.geometry.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        for name,item in CATALOG.items():self.geometry.addItem(item['label']+' · '+str(len(item['directions']))+' 位点',name)
        self.geometry.setCurrentIndex(self.geometry.findData('tetrahedral'))
        row.addWidget(QLabel('初始几何'));row.addWidget(self.geometry,1)
        row=QHBoxLayout();layout.addLayout(row)
        row.addWidget(QLabel('连接预设'))
        self.profile=QComboBox()
        self.profile.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        for label,key in [('全部单键','single'),('sp · 三键 + 单键','sp_triple'),('sp · 两个双键','sp_double'),
                          ('sp² · 双键 + 两个单键','sp2'),('芳香 · 两芳香键 + 单键','aromatic'),
                          ('配体 → 中心','in'),('中心 → 配体','out')]:
            self.profile.addItem(label,key)
        row.addWidget(self.profile,1)
        apply_profile=QPushButton('应用连接预设');apply_profile.clicked.connect(self.apply_profile);row.addWidget(apply_profile)
        row=QHBoxLayout();layout.addLayout(row)
        self.read_button=QPushButton('读取中心现有连接');self.read_button.clicked.connect(self.read_existing)
        self.read_button.setToolTip('按真实连接类型填入兼容位点并读取当前键长，不移动原子；同类连接的行对应关系仍可手动核对。')
        row.addWidget(self.read_button);row.addStretch()
        self.table=QTableWidget(0,4);self.table.setHorizontalHeaderLabels(['位点','连接类型 / 方向','构建键长 / Å','占用原子 / 重排目标'])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows);self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        layout.addWidget(self.table,1)
        row=QHBoxLayout();layout.addLayout(row)
        self.define_button=QPushButton('建立 / 更新位点定义');self.define_button.clicked.connect(self.define);row.addWidget(self.define_button)
        self.preserve=QCheckBox('重排时保留原键长');self.preserve.setChecked(True);row.addWidget(self.preserve)
        self.reorient_button=QPushButton('按占用表重排配体');self.reorient_button.clicked.connect(self.reorient);row.addWidget(self.reorient_button)
        self.clear_button=QPushButton('移除位点定义');self.clear_button.clicked.connect(lambda:self.submit('clear'));row.addWidget(self.clear_button)
        form=QFormLayout();layout.addLayout(form)
        self.attachment=QComboBox();self.attachment.addItem('原子','atom');self.attachment.addItem('已选配体的连接原子','selected')
        for name,(label,*_) in FRAGMENTS.items():self.attachment.addItem('片段 · '+label,'fragment:'+name)
        for name,(label,*_) in LIGANDS.items():self.attachment.addItem('配体 · '+label,'ligand:'+name)
        form.addRow('接入对象',self.attachment)
        row=QHBoxLayout();self.atom_element=QComboBox();self.atom_element.addItems(ELEMENT_SYMBOLS);self.atom_element.setCurrentText('C')
        self.atom_charge=QSpinBox();self.atom_charge.setRange(-8,8)
        self.atom_isotope=QSpinBox();self.atom_isotope.setRange(0,MAX_ISOTOPE_NUMBER)
        self.add_h=QCheckBox('按价态补显式氢');self.add_h.setChecked(False)
        for label,widget in [('元素',self.atom_element),('形式电荷',self.atom_charge),('同位素',self.atom_isotope)]:row.addWidget(QLabel(label));row.addWidget(widget)
        row.addWidget(self.add_h);form.addRow('原子选项',row)
        row=QHBoxLayout();self.twist=number(-180,180,0,2);row.addWidget(self.twist)
        self.attach_button=QPushButton('接入选中位点 / 替换普通末端氢');self.attach_button.clicked.connect(self.attach);row.addWidget(self.attach_button)
        form.addRow('接入转角 / °',row)
        row=QHBoxLayout();layout.addLayout(row)
        self.h_length=number(.2,10,1.09);row.addWidget(QLabel('氢封端键长 / Å'));row.addWidget(self.h_length)
        self.fill_button=QPushButton('以氢填充单键空位');self.fill_button.clicked.connect(lambda:self.submit('fill_hydrogens',length=self.h_length.value()));row.addWidget(self.fill_button)
        close=QPushButton('关闭');close.clicked.connect(self.hide);row.addWidget(close)
        self.status=QLabel('先建立中心与位点，再选择位点接入。多键、配位空位需明确接入对象；冻结和内坐标约束始终生效。')
        self.status.setWordWrap(True);layout.addWidget(self.status)
        self.center.currentIndexChanged.connect(self.center_changed)
        self.geometry.currentIndexChanged.connect(self.geometry_changed)
        self.refresh()

    def graph(self):return self.workspace.page.chemical_graph or {}

    def definition(self):
        return next((item for item in self.graph().get('geometry_centers',[]) if item['center_id']==self.center.currentData()),None)

    def atom_label(self,identity):
        graph=self.graph();index=graph['atom_ids'].index(identity)
        return str(index+1)+' · '+graph['atoms'][index]['element']

    def refresh(self):
        stamp=self.workspace.stamp()
        if stamp==self.key:return
        self.key=stamp;current=self.center.currentData();self.updating=True
        self.center.clear();self.center.addItem('新建中心',None)
        centers={item['center_id'] for item in self.graph().get('geometry_centers',[])}
        for identity in self.graph().get('atom_ids',[]):
            self.center.addItem(self.atom_label(identity)+(' · 已定义位点' if identity in centers else ''),identity)
        index=self.center.findData(current);self.center.setCurrentIndex(max(index,0));self.updating=False
        self.load_center()

    def center_changed(self):
        if not self.updating:self.load_center()

    def load_center(self):
        definition=self.definition();self.updating=True
        if definition:
            self.geometry.setCurrentIndex(self.geometry.findData(definition['geometry']))
        self.populate(definition['slots'] if definition else None);self.updating=False
        is_new=self.center.currentData() is None
        for widget in [self.element,self.charge,self.isotope,*self.position]:widget.setEnabled(is_new)
        for widget in [self.reorient_button,self.clear_button,self.attach_button,self.fill_button]:widget.setEnabled(definition is not None)
        self.define_button.setText('新建中心与位点' if is_new else '建立 / 更新位点定义')

    def geometry_changed(self):
        if not self.updating:self.populate()

    def populate(self,slots=None):
        slots=slots or [dict(bond='1',length=1.5,occupant_id=None) for _ in CATALOG[self.geometry.currentData()]['directions']]
        selected=self.table.currentRow()
        # Qt defers deletion of replaced index widgets. Hide them first so a
        # refresh cannot briefly paint orphaned controls over the first cell.
        for row in range(self.table.rowCount()):
            for column in (1,2,3):
                widget=self.table.cellWidget(row,column)
                if widget:widget.hide()
        self.table.clearContents();self.table.setRowCount(len(slots));center=self.center.currentData()
        for index,slot in enumerate(slots):
            item=QTableWidgetItem(str(index+1));item.setFlags(item.flags() & ~Qt.ItemIsEditable);self.table.setItem(index,0,item)
            bond=QComboBox()
            for label,key in [('单键','1'),('双键','2'),('三键','3'),('芳香键','1.5'),('配体 → 中心','in'),('中心 → 配体','out')]:bond.addItem(label,key)
            bond.setCurrentIndex(bond.findData(slot['bond']));self.table.setCellWidget(index,1,bond)
            self.table.setCellWidget(index,2,number(.2,10,slot['length'],8))
            occupant=QComboBox();occupant.addItem('空位',None)
            for identity in self.graph().get('atom_ids',[]):
                if identity!=center:occupant.addItem(self.atom_label(identity),identity)
            occupant.setCurrentIndex(max(0,occupant.findData(slot['occupant_id'])));self.table.setCellWidget(index,3,occupant)
        self.table.selectRow(max(0,min(selected,len(slots)-1)))

    def slots(self):
        return [dict(bond=self.table.cellWidget(i,1).currentData(),length=self.table.cellWidget(i,2).value(),
                     occupant_id=self.table.cellWidget(i,3).currentData()) for i in range(self.table.rowCount())]

    def apply_profile(self):
        key=self.profile.currentData();shape={'sp_triple':'linear','sp_double':'linear','sp2':'trigonal_planar','aromatic':'trigonal_planar'}.get(key)
        if shape:self.geometry.setCurrentIndex(self.geometry.findData(shape))
        roles={'sp_triple':['3','1'],'sp_double':['2','2'],'sp2':['2','1','1'],'aromatic':['1.5','1.5','1']}.get(key)
        slots=self.slots()
        for i,slot in enumerate(slots):slot['bond']=roles[i] if roles else key if key in {'in','out'} else '1'
        self.populate(slots)

    def read_existing(self):
        try:
            self.populate(read_connections(self.graph(),self.center.currentData(),self.slots()))
            self.status.setText('已读取真实连接和当前键长，尚未修改分子；请核对位点后建立或更新定义。')
        except (ValueError,KeyError) as exc:self.workspace.wb.notice(str(exc))

    def use_selected_center(self):
        selected=self.workspace.selected_ids()
        if len(selected)!=1:self.workspace.wb.notice('请只选中一个中心原子');return
        self.center.setCurrentIndex(self.center.findData(selected[0]))

    def select_site(self,center_id,site):
        self.refresh();index=self.center.findData(center_id)
        if index>=0:self.center.setCurrentIndex(index)
        if 0<=site<self.table.rowCount():self.table.selectRow(site)

    def require_definition(self):
        definition=self.definition()
        if not definition:raise ValueError('请先建立中心与位点定义')
        if (definition['geometry']!=self.geometry.currentData()
                or [s['bond'] for s in definition['slots']]!=[s['bond'] for s in self.slots()]):
            raise ValueError('几何或连接类型已修改，请先明确更新位点定义再接入或重排')
        return definition

    def define(self):
        center=self.center.currentData();values=dict(geometry=self.geometry.currentData(),slots=self.slots())
        if center is None:
            values.update(element=self.element.currentText(),charge=self.charge.value(),isotope=self.isotope.value(),
                          position=[widget.value() for widget in self.position])
        elif self.definition():values['frame']=effective_frame(self.definition(),self.graph()).tolist()
        self.submit('create' if center is None else 'bind',**values)

    def attach(self):
        try:
            self.require_definition();site=self.table.currentRow()
            if site<0:raise ValueError('请选择一个位点')
            kind=self.attachment.currentData()
            if kind=='atom':
                attachment=dict(type='atom',element=self.atom_element.currentText(),charge=self.atom_charge.value(),
                                isotope=self.atom_isotope.value(),add_hydrogens=self.add_h.isChecked())
            elif kind=='selected':
                ids=self.workspace.selected_ids()
                if len(ids)!=1:raise ValueError('请在画布或原子表中只选中现有配体的连接原子；它需与中心断开')
                attachment=dict(type='selected',atom_id=ids[0])
            elif isinstance(kind,str) and ':' in kind:
                category,name=kind.split(':',1);attachment=dict(type=category,name=name)
            else:raise ValueError('请选择明确的接入对象')
            self.submit('attach',site=site,length=self.slots()[site]['length'],twist=self.twist.value(),attachment=attachment)
        except ValueError as exc:self.workspace.wb.notice(str(exc))

    def reorient(self):
        try:
            self.require_definition();slots=self.slots()
            self.submit('reorient',occupants=[s['occupant_id'] for s in slots],
                        lengths=[s['length'] for s in slots],preserve_lengths=self.preserve.isChecked())
        except ValueError as exc:self.workspace.wb.notice(str(exc))

    def submit(self,action,**values):
        try:
            if self.workspace.page.model.atoms and not self.workspace.page.molblock:
                raise ValueError('当前为坐标文件，请先保存并新建分子，或建立明确连接表后再使用几何位点')
            if action in {'fill_hydrogens','attach','reorient'}:self.require_definition()
            request=(self.workspace.current_request('model_coordination') if self.workspace.page.molblock
                     else dict(operation='model_coordination'))
            request.update(action=action,center_id=self.center.currentData(),**copy.deepcopy(values))
            def done():
                self.refresh()
                if action=='create':
                    identity=self.graph().get('active_atom_id');index=self.center.findData(identity)
                    if index>=0:self.center.setCurrentIndex(index)
                self.status.setText('已更新位点定义，分子坐标未改变，可撤销。' if action in {'bind','clear'}
                    else '已更新，可撤销。仅改变初始构建几何；移除定义不会删除原子或连接。')
            self.workspace.quick_request(request,done)
        except ValueError as exc:self.workspace.wb.notice(str(exc))
