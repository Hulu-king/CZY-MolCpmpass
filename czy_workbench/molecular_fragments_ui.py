"""Explicit cut/target choices; the existing workspace owns all execution."""
import copy
import json
import uuid
from pathlib import Path
from PySide6.QtCore import Qt,Signal,QEvent
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTableWidget,
    QTableWidgetItem,QHeaderView,QAbstractItemView,QComboBox,QDoubleSpinBox,
    QCheckBox,QGroupBox,QFormLayout,QPushButton,QListWidget,QListWidgetItem,
    QWidget,QSplitter,QLineEdit,QFileDialog,QMessageBox,QSpinBox)


def number(value=0.,minimum=-9999.,maximum=9999.):
    field=QDoubleSpinBox();field.setDecimals(8);field.setRange(minimum,maximum);field.setValue(value)
    return field


class FragmentTransferDialog(QDialog):
    source_ports_requested=Signal(list)
    submission_requested=Signal()

    def __init__(self,workspace,inspection,action,activity=None):
        super().__init__(workspace)
        self.workspace=workspace;self.action=action;self.original_inspection=inspection
        self.activity=activity
        self.report=inspection['selection_report'];self.targets=inspection.get('graft_targets',[])
        self.language=None;self.updating=False;self.inspection_ready=True;self.submitting=False
        self.resize(850,500 if self.report['cut_bonds'] else 340);self.setWindowModality(Qt.WindowModal)
        layout=QVBoxLayout(self);self.summary=QLabel();self.summary.setWordWrap(True);layout.addWidget(self.summary)
        self.mode=QComboBox();self.mode.addItem('独立放置','append');self.mode.addItem('连接端口','graft')
        self.mode.setVisible(action=='paste');self.mode.setEnabled(bool(workspace.page.model.atoms));layout.addWidget(self.mode)
        self.source_group=QGroupBox('来源离去氢');source_layout=QVBoxLayout(self.source_group);layout.addWidget(self.source_group)
        self.source_note=QLabel();self.source_note.setWordWrap(True);source_layout.addWidget(self.source_note)
        self.source_hydrogens=QListWidget();self.source_hydrogens.setMaximumHeight(100);source_layout.addWidget(self.source_hydrogens)
        for atom in inspection.get('source_hydrogens',[]):
            item=QListWidgetItem('%s · %s → %s · %s'%(atom['index'],atom['name'],atom['host_index'],atom['host_name']))
            item.setData(Qt.UserRole,atom['atom_id']);item.setFlags(item.flags()|Qt.ItemIsUserCheckable)
            item.setCheckState(Qt.Unchecked);self.source_hydrogens.addItem(item)
        self.table=QTableWidget(0,5);self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True);layout.addWidget(self.table)
        self.discard=QCheckBox('不带入跨边界约束');self.discard.toggled.connect(self.refresh);layout.addWidget(self.discard)
        self.placement=QGroupBox('初始放置');form=QFormLayout(self.placement);layout.addWidget(self.placement)
        self.translation=[number() for _ in range(3)];self.drawing_translation=[number() for _ in range(2)]
        self.axis=[number(v) for v in (0.,0.,1.)];self.angle=number(0.,-360.,360.)
        for label,fields in [('平移 / Å',self.translation),('旋转轴',self.axis),('旋转角 / °',[self.angle]),('绘图平移',self.drawing_translation)]:
            row=QHBoxLayout()
            for index,field in enumerate(fields):
                if len(fields)>1:
                    caption=QLabel('XYZ'[index]);caption.setProperty('sourceLabel','XYZ'[index]);row.addWidget(caption)
                row.addWidget(field)
            caption=QLabel(label);caption.setProperty('sourceLabel',label);form.addRow(caption,row)
        convention=('旋转中心取活动原子。绘图平移只调整二维位置。' if activity
                    else '旋转中心取片段全部原子的坐标平均值。绘图平移只调整二维位置。')
        caption=QLabel(convention);caption.setProperty('sourceLabel',convention);caption.setWordWrap(True);form.addRow(caption)
        if action=='paste' and workspace.page.model.atoms:
            self.translation[0].setValue(max(a.x for a in workspace.page.model.atoms)-min(p[0] for p in inspection['coordinates'])+3.)
            target=(workspace.page.chemical_graph or {}).get('layout2d',[])
            if target:self.drawing_translation[0].setValue(max(p[0] for p in target)-min(p[0] for p in inspection['layout2d'])+2.)
        self.twist_group=QGroupBox('接入定向');twist_layout=QFormLayout(self.twist_group);layout.addWidget(self.twist_group)
        self.twist_label=QLabel('单端轴向转角 / °');self.twist=number(0.,-180.,180.);twist_layout.addRow(self.twist_label,self.twist)
        self.twist_note=QLabel();self.twist_note.setWordWrap(True);twist_layout.addRow(self.twist_note)
        self.note=QLabel();self.note.setWordWrap(True);layout.addWidget(self.note)
        buttons=QHBoxLayout();layout.addLayout(buttons)
        self.apply_button=QPushButton();self.cancel_button=QPushButton('取消');buttons.addWidget(self.apply_button);buttons.addWidget(self.cancel_button)
        self.apply_button.clicked.connect(lambda:self.submission_requested.emit());self.cancel_button.clicked.connect(self.reject)
        self.mode.currentIndexChanged.connect(self.mode_changed)
        self.source_hydrogens.itemChanged.connect(self.source_changed)
        self.set_inspection(inspection)

    def grafting(self):return self.action=='paste' and self.mode.currentData()=='graft'

    def source_ids(self):
        return [self.source_hydrogens.item(i).data(Qt.UserRole) for i in range(self.source_hydrogens.count())
                if self.source_hydrogens.item(i).checkState()==Qt.Checked] if self.grafting() else []

    def mode_changed(self,*_):
        self.set_inspection(self.original_inspection)
        if self.grafting() and self.source_ids():self.source_changed()
        if self.grafting():self.resize(1050,720)

    def source_changed(self,*_):
        if self.updating or not self.grafting():return
        self.inspection_ready=False;self.source_hydrogens.setEnabled(False);self.mode.setEnabled(False)
        self.table.setEnabled(False);self.refresh();self.source_ports_requested.emit(self.source_ids())

    def inspection_failed(self):
        self.inspection_ready=False;self.source_hydrogens.setEnabled(True);self.mode.setEnabled(True)
        self.table.setEnabled(True);self.refresh()

    def set_submitting(self,value):
        self.submitting=value
        for widget in [self.mode,self.source_hydrogens,self.table,self.placement,self.twist_group]:widget.setEnabled(not value)
        self.mode.setEnabled(not value and bool(self.workspace.page.model.atoms))
        self.refresh()

    def set_inspection(self,inspection):
        previous={}
        if hasattr(self,'policies'):
            for cut,policy,field,target in zip(self.report['cut_bonds'],self.policies,self.lengths,self.target_fields):
                previous[cut['inside_id'],cut['outside_id']]=(policy.currentData(),field.value(),target.currentData())
        self.updating=True;self.report=inspection['selection_report'];self.targets=inspection.get('graft_targets',self.targets)
        self.table.setRowCount(0);self.table.setRowCount(len(self.report['cut_bonds']))
        self.table.setVisible(bool(self.report['cut_bonds']));self.table.setColumnHidden(3,not self.grafting())
        self.policies=[];self.lengths=[];self.policy_labels=[];self.target_fields=[]
        for row,cut in enumerate(self.report['cut_bonds']):
            self.table.setItem(row,0,QTableWidgetItem(self.atom_label(cut,'inside')+' / '+self.atom_label(cut,'outside')))
            kind,order=cut['connection']['kind'],str(cut['connection']['order'])
            connection=({'1':'单键','2':'双键','3':'三键'}.get(order,'芳香键') if kind in {'covalent','aromatic'}
                        else '配位连接' if kind=='dative' else '零阶连接')
            item=QTableWidgetItem(connection);item.setData(Qt.UserRole,connection);self.table.setItem(row,1,item)
            combo=QComboBox();combo.setSizeAdjustPolicy(QComboBox.AdjustToContents)
            labels=['待处理'];combo.addItem(labels[0],None)
            if kind=='covalent' and order=='1':labels.append('以普通氢封端');combo.addItem(labels[-1],'cap_hydrogen')
            elif kind in {'dative','zero'}:labels.append('解除连接');combo.addItem(labels[-1],'detach')
            else:labels[0]='待多端口接入';combo.setItemText(0,labels[0])
            if self.grafting():labels.append('连接目标端口');combo.addItem(labels[-1],'connect')
            self.table.setCellWidget(row,2,combo);self.policies.append(combo);self.policy_labels.append(labels)
            target=QComboBox();target.setSizeAdjustPolicy(QComboBox.AdjustToContents);target.addItem('选择目标…',None)
            role=('in' if cut['inside_id']==cut['a_id'] else 'out') if kind=='dative' else order
            for candidate in self.targets:
                value=candidate['target']
                compatible=(kind in {'covalent','aromatic'} and order in {'1','1.5'} and value['kind']=='hydrogen'
                            or value['kind']=='site' and candidate['role']==role)
                if compatible:target.addItem(candidate['label'],value)
            self.table.setCellWidget(row,3,target);self.target_fields.append(target)
            element=cut['inside_atom']['element'];value={'C':1.09,'N':1.01,'O':.96,'H':.74,'S':1.34,'P':1.42}.get(element,0.)
            field=number(value,0.,10.);self.table.setCellWidget(row,4,field);self.lengths.append(field)
            saved=previous.get((cut['inside_id'],cut['outside_id']))
            if saved and combo.findData(saved[0])>=0:
                combo.setCurrentIndex(combo.findData(saved[0]));field.setValue(saved[1])
                for index in range(target.count()):
                    if target.itemData(index)==saved[2]:target.setCurrentIndex(index);break
            combo.setProperty('previousAction',combo.currentData())
            combo.currentIndexChanged.connect(lambda _,i=row:self.policy_changed(i))
            target.currentIndexChanged.connect(lambda _,i=row:self.target_changed(i));field.valueChanged.connect(self.refresh)
        self.discard.setVisible(bool(self.report['external_constraints']))
        self.source_group.setVisible(self.grafting());self.twist_group.setVisible(self.grafting())
        self.placement.setVisible(self.action=='paste' and not self.grafting())
        self.inspection_ready=True;self.source_hydrogens.setEnabled(True);self.mode.setEnabled(bool(self.workspace.page.model.atoms))
        self.table.setEnabled(True);self.updating=False
        self.retranslate(self.workspace.wb.window.presentation.language);self.refresh()

    def atom_label(self,cut,side):
        atom=cut[side+'_atom']
        if atom is None:return ('Port ' if self.language=='en' else '端口 ')+cut[side+'_id']
        index=cut['connection']['a'] if cut[side+'_id']==cut['a_id'] else cut['connection']['b']
        return str(index)+' · '+(str(atom['isotope']) if atom['isotope'] else '')+atom['element']

    def policy_changed(self,row):
        if self.updating:return
        combo=self.policies[row]
        if combo.currentData()=='connect' and combo.property('previousAction')!='connect':self.lengths[row].setValue(0.)
        combo.setProperty('previousAction',combo.currentData());self.refresh()

    def target_changed(self,row):
        if self.updating:return
        target=self.target_fields[row].currentData()
        candidate=next((c for c in self.targets if c['target']==target),None)
        if self.policies[row].currentData()=='connect':self.lengths[row].setValue(candidate.get('length_angstrom',0.) if candidate else 0.)
        self.refresh()

    def target_label(self,candidate):
        label=candidate['label']
        if candidate.get('radical_consumption'):
            t=self.workspace.wb.window.presentation.english if self.language=='en' else lambda value:value
            label+=' · '+t('补全构建价态')+' · '+t('未配对电子减少')+' '+str(candidate['radical_consumption'])
        return label

    def refresh(self,*_):
        if self.updating:return
        ready=self.inspection_ready and not self.submitting;connected=0;used=set()
        for combo,field,target in zip(self.policies,self.lengths,self.target_fields):
            kind=combo.currentData();field.setEnabled(self.inspection_ready and kind in {'cap_hydrogen','connect'})
            target.setEnabled(self.inspection_ready and kind=='connect')
            ready=ready and kind is not None
            if kind=='cap_hydrogen':ready=ready and .2<=field.value()<=3.
            if kind=='connect':
                connected+=1;value=target.currentData();key=json.dumps(value,sort_keys=True)
                ready=ready and value is not None and key not in used and .2<=field.value()<=10.;used.add(key)
        if self.grafting():ready=ready and connected>0
        self.twist.setEnabled(connected==1 and self.inspection_ready)
        if connected>1:self.twist.setValue(0.)
        ready=ready and (not self.report['external_constraints'] or self.discard.isChecked())
        self.apply_button.setEnabled(bool(ready))

    def transfer_action(self):return 'graft' if self.grafting() else self.action

    def options(self):
        actions=[]
        for cut,combo,field,target in zip(self.report['cut_bonds'],self.policies,self.lengths,self.target_fields):
            row=dict(port=cut['port'],action=combo.currentData())
            if row['action'] in {'cap_hydrogen','connect'}:row['length_angstrom']=field.value()
            if row['action']=='connect':row['target']=target.currentData()
            actions.append(row)
        result=dict(boundary_actions=actions,discard_external_constraints=self.discard.isChecked())
        if self.activity and self.activity.get('port_id') is not None:result['active_port_id']=self.activity['port_id']
        if self.grafting():result.update(source_hydrogen_ids=self.source_ids(),twist_degrees=self.twist.value())
        elif self.action=='paste':
            result.update(transform=dict(translation=[f.value() for f in self.translation],axis=[f.value() for f in self.axis],degrees=self.angle.value()),
                layout_translation=[f.value() for f in self.drawing_translation])
            if self.activity:result['transform']['origin']=list(self.activity['origin'])
        return result

    def retranslate(self,language):
        self.language=language;t=self.workspace.wb.window.presentation.english if language=='en' else lambda value:value
        self.setWindowTitle(t('粘贴片段' if self.action=='paste' else '提取选区'))
        self.summary.setText(('Selected %d atoms; %d cut bonds; %d external constraints.' if language=='en' else '选区 %d 个原子；切边 %d 条；跨边界约束 %d 条。')%
            (self.report['atom_count'],len(self.report['cut_bonds']),len(self.report['external_constraints'])))
        self.mode.setItemText(0,t('独立放置'));self.mode.setItemText(1,t('连接端口'))
        self.table.setHorizontalHeaderLabels([t(v) for v in ['所选端 / 未选端','连接','处理','目标端口','键长 / Å']])
        for row,labels in enumerate(self.policy_labels):
            cut=self.report['cut_bonds'][row]
            self.table.item(row,0).setText(self.atom_label(cut,'inside')+' / '+self.atom_label(cut,'outside'))
            for index,label in enumerate(labels):self.policies[row].setItemText(index,t(label))
            item=self.table.item(row,1);item.setText(t(item.data(Qt.UserRole)));self.target_fields[row].setItemText(0,t('选择目标…'))
            for index in range(1,self.target_fields[row].count()):
                candidate=next(c for c in self.targets if c['target']==self.target_fields[row].itemData(index))
                self.target_fields[row].setItemText(index,self.target_label(candidate))
        for field in self.lengths:field.setSpecialValueText(t('请输入'))
        self.placement.setTitle(t('初始放置'))
        for label in self.placement.findChildren(QLabel):label.setText(t(label.property('sourceLabel')))
        self.source_group.setTitle(t('来源离去氢'));self.source_note.setText(t('已有切边可直接接入；也可明确选取来源普通氢来新建端口。冻结、QM、约束及核素氢受保护。'))
        self.twist_group.setTitle(t('接入定向'));self.twist_label.setText(t('单端轴向转角 / °'))
        self.twist_note.setText(t('多端口共同作保持手性的刚体对齐，不拉伸片段。位置残差限 0.00001 Å，方向偏差限 0.001°。'))
        self.note.setText(t('端口接入保留来源键型；芳香切边须形成实际闭环。封端和接入均为初始构建几何，需继续检查和优化。'))
        self.discard.setText(t('不带入跨边界约束'));self.cancel_button.setText(t('取消'))
        self.apply_button.setText(t('接入当前分子' if self.grafting() else '粘贴到当前分子' if self.action=='paste' else '另存提取片段…'))


class FragmentConflictDialog(QDialog):
    """Review all import/save conflicts together, bound to existing UUIDs."""
    def __init__(self,catalog,incoming):
        super().__init__(catalog);self.catalog=catalog;self.incoming=copy.deepcopy(incoming);self.rows=[];self.candidate=None
        t=catalog.tr_text;self.setWindowTitle(t('片段冲突处理'));self.resize(850,420)
        layout=QVBoxLayout(self);note=QLabel(t('请选择跳过、替换明确的已有片段，或以新名称另存。'));note.setWordWrap(True);layout.addWidget(note)
        self.table=QTableWidget(0,4);self.table.setHorizontalHeaderLabels([t(s) for s in ['待导入片段','已有片段','处理','另存名称']])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self.table.horizontalHeader().setStretchLastSection(True);layout.addWidget(self.table)
        existing=catalog.snapshot['library']['fragments']
        for entry in self.incoming['fragments']:
            conflicts=[row for row in existing if row['id']==entry['id'] or (row['category'],row['name'])==(entry['category'],entry['name'])]
            if not conflicts:continue
            row=self.table.rowCount();self.table.insertRow(row)
            for column,text in enumerate([entry['category']+' / '+entry['name'],'; '.join(r['category']+' / '+r['name'] for r in conflicts)]):
                item=QTableWidgetItem(text);item.setFlags(item.flags()&~Qt.ItemIsEditable);self.table.setItem(row,column,item)
            choice=QComboBox();choice.addItem(t('跳过'),'skip')
            if len(conflicts)==1:choice.addItem(t('替换已有片段'),'replace')
            choice.addItem(t('另存副本'),'clone');self.table.setCellWidget(row,2,choice)
            name=QLineEdit(entry['name']+' '+t('副本'));name.setEnabled(False);self.table.setCellWidget(row,3,name)
            choice.currentIndexChanged.connect(lambda _,c=choice,n=name:n.setEnabled(c.currentData()=='clone'))
            self.rows.append((entry['id'],conflicts[0]['id'] if len(conflicts)==1 else None,choice,name))
        buttons=QHBoxLayout();layout.addLayout(buttons);apply=QPushButton(t('应用选择'));cancel=QPushButton(t('取消'))
        buttons.addWidget(apply);buttons.addWidget(cancel);apply.clicked.connect(self.accept);cancel.clicked.connect(self.reject)

    def accept(self):
        from .molecular_fragment_library import merge_libraries
        incoming=copy.deepcopy(self.incoming);replacements={};skip=[]
        for identity,target,choice,name in self.rows:
            action=choice.currentData()
            if action=='skip':skip.append(identity)
            elif action=='replace':replacements[identity]=target
            else:
                entry=next(row for row in incoming['fragments'] if row['id']==identity)
                entry.update(id=uuid.uuid4().hex,name=name.text())
        try:self.candidate=merge_libraries(self.catalog.snapshot['library'],incoming,replacements=replacements,skip_ids=skip)
        except ValueError as exc:self.catalog.workspace.wb.notice(str(exc));return
        super().accept()


class PersonalFragmentDialog(QDialog):
    """Catalog drafts only; the workspace still owns molecule execution/history."""
    def __init__(self,workspace,path):
        super().__init__(workspace)
        from .molecular_fragment_library import LibraryStore,empty_library
        self.workspace=workspace;self.store=LibraryStore(path);self.snapshot=dict(library=empty_library(),version=None)
        self.loaded=False;self.busy=False;self.saving=False;self.updating=False;self.dirty=False
        self.draft=None;self.inspection=None;self.origin_id=None;self.generation=0;self.language=None
        self.resize(1000,760);layout=QVBoxLayout(self);self.widgets=[]
        self.body=QSplitter();layout.addWidget(self.body);left=QWidget();right=QWidget();self.body.addWidget(left);self.body.addWidget(right)
        self.body.setSizes([360,640]);rail=QVBoxLayout(left);form=QVBoxLayout(right)
        self.search=QLineEdit();rail.addWidget(self.search);self.category_filter=QComboBox();rail.addWidget(self.category_filter)
        self.list=QListWidget();rail.addWidget(self.list)
        def button(row,text,callback):
            widget=QPushButton(text);widget.setProperty('sourceLabel',text);widget.clicked.connect(callback);row.addWidget(widget);self.widgets.append(widget);return widget
        row=QHBoxLayout();rail.addLayout(row);self.reload_button=button(row,'重新读取',self.reload_library);self.import_button=button(row,'导入片段库…',self.import_library)
        row=QHBoxLayout();rail.addLayout(row);self.export_button=button(row,'导出选中片段…',lambda:self.export_library(False));self.export_all_button=button(row,'导出全部…',lambda:self.export_library(True))
        row=QHBoxLayout();rail.addLayout(row);self.remove_button=button(row,'移出库',self.remove_selected)
        self.info=QLabel();self.info.setWordWrap(True);self.info.setTextFormat(Qt.PlainText);form.addWidget(self.info)
        fields=QFormLayout();form.addLayout(fields);self.name=QLineEdit();self.category=QComboBox();self.category.setEditable(True)
        self.active_atom=QComboBox();self.active_port=QComboBox()
        for text,widget in [('片段名称',self.name),('分类',self.category),('活动原子',self.active_atom),('活动端口',self.active_port)]:
            label=QLabel(text);label.setProperty('sourceLabel',text);fields.addRow(label,widget);self.widgets.append(label)
        self.discard=QCheckBox('不保存跨边界约束');self.discard.setProperty('sourceLabel','不保存跨边界约束');self.widgets.append(self.discard);form.addWidget(self.discard)
        self.capture_button=QPushButton();form.addWidget(self.capture_button);self.capture_button.clicked.connect(self.capture_current)
        self.source_note=QLabel('可明确选择普通末端氢来创建连接端口。冻结、QM、约束及核素氢保持不变。');self.source_note.setProperty('sourceLabel',self.source_note.text());self.source_note.setWordWrap(True);self.widgets.append(self.source_note);form.addWidget(self.source_note)
        self.hydrogens=QListWidget();self.hydrogens.setMaximumHeight(125);form.addWidget(self.hydrogens)
        self.site_note=QLabel('几何空位可创建连接端口。请明确连接完成后的未配对电子数和芳香标记；原片段保持不变。')
        self.site_note.setProperty('sourceLabel',self.site_note.text());self.site_note.setWordWrap(True);self.widgets.append(self.site_note);form.addWidget(self.site_note)
        self.sites=QTableWidget(0,3);self.sites.setEditTriggers(QAbstractItemView.NoEditTriggers);self.sites.setMaximumHeight(155)
        self.sites.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self.sites.horizontalHeader().setStretchLastSection(True);form.addWidget(self.sites)
        row=QHBoxLayout();form.addLayout(row);self.ports_button=button(row,'创建所选连接端口',self.open_hydrogen_ports)
        row=QHBoxLayout();form.addLayout(row);self.save_button=button(row,'另存到库',self.save_new);self.update_button=button(row,'更新所选项',self.update_entry)
        self.use_button=button(row,'使用当前片段',self.use_draft);form.addStretch(1)
        self.status=QLabel();self.status_source='';self.status_suffix='';self.status.setWordWrap(True);self.status.setTextFormat(Qt.PlainText);layout.addWidget(self.status)
        self.close_button=QPushButton('关闭');self.close_button.setProperty('sourceLabel','关闭');self.widgets.append(self.close_button);layout.addWidget(self.close_button);self.close_button.clicked.connect(self.reject)
        self.search.textChanged.connect(self.filter_list);self.category_filter.currentIndexChanged.connect(self.filter_list)
        self.list.currentItemChanged.connect(self.entry_selected);self.name.textChanged.connect(self.changed);self.category.currentTextChanged.connect(self.changed)
        self.active_atom.currentIndexChanged.connect(self.atom_changed);self.active_port.currentIndexChanged.connect(self.port_changed)
        self.hydrogens.itemChanged.connect(self.changed);self.sites.itemChanged.connect(self.changed)
        self.retranslate(workspace.wb.window.presentation.language);self.refresh()
        workspace.wb.window.installEventFilter(self)
        workspace.page.model.geometryChanged.connect(self.refresh)
        workspace.page.table.selectionModel().selectionChanged.connect(self.refresh)
        workspace.wb.controller.changed.connect(self.refresh)

    def tr_text(self,text):
        return self.workspace.wb.window.presentation.english(text) if self.workspace.wb.window.presentation.language=='en' else text

    def set_status(self,text,suffix=''):
        self.status_source=text;self.status_suffix=suffix
        self.status.setText(self.tr_text(text)+suffix)

    def update_info(self):
        if self.draft is not None:
            self.info.setText(self.tr_text('当前片段')+' · '+str(len(self.draft['source']['atoms']))+' '+self.tr_text('原子')+' · '+str(len(self.draft['ports']))+' '+self.tr_text('端口'))

    def run(self,function,done,message,saving=False):
        if self.busy or not self.workspace.fragment_ready():return False
        self.busy=True;self.saving=saving;self.set_status(message);self.refresh()
        def calculate():
            try:return dict(value=function())
            except Exception as exc:return dict(error=str(exc))
        def received(result):
            if self.workspace.fragment_library_dialog is not self:return
            self.busy=False;self.saving=False;self.refresh()
            if 'error' in result:self.set_status(result['error']);self.workspace.wb.notice(result['error']);return
            self.set_status('片段处理已完成。')
            try:done(result['value'])
            except Exception as exc:self.set_status(str(exc));self.workspace.wb.notice(str(exc))
            self.refresh()
        if self.workspace.wb.async_call(calculate,received) is None:
            self.busy=False;self.saving=False;self.refresh();return False
        return True

    def refresh(self,*_):
        self.body.setEnabled(not self.busy);self.close_button.setEnabled(not self.saving)
        wb=self.workspace.wb
        occupied=bool(self.busy or wb.pending or wb.controller.busy() or wb.window.runner.is_running()
                      or self.workspace.drawing_busy or self.workspace.draw_queue)
        ready=self.draft is not None and self.loaded and not occupied;pending=bool(self.hydrogen_ids() or self.selected_site_rows())
        named=bool(self.name.text().strip() and self.category.currentText().strip())
        self.save_button.setEnabled(ready and named and not pending);self.update_button.setEnabled(ready and named and self.origin_id is not None and not pending)
        self.use_button.setEnabled(ready and not pending);self.ports_button.setEnabled(ready and pending)
        self.export_button.setEnabled(self.loaded and not occupied and self.list.currentItem() is not None);self.export_all_button.setEnabled(self.loaded and not occupied)
        self.remove_button.setEnabled(self.loaded and not occupied and self.list.currentItem() is not None)
        for field in [self.list,self.search,self.category_filter,self.reload_button,self.import_button]:field.setEnabled(not occupied)
        self.capture_button.setEnabled(self.loaded and not occupied and bool(self.workspace.page.model.atoms))
        self.capture_button.setText(self.tr_text('读取当前选区' if self.workspace.selected_ids() else '读取当前分子'))

    def changed(self,*_):
        if self.updating:return
        self.dirty=True;self.refresh()

    def atom_changed(self,*_):
        if self.updating:return
        port=self.active_port.currentData()
        if port and self.draft:
            host=next(p['inside_id'] for p in self.draft['ports'] if p['id']==port)
            if self.active_atom.currentData()!=host:
                self.updating=True;self.active_port.setCurrentIndex(0);self.updating=False
        self.changed()

    def port_changed(self,*_):
        if self.updating:return
        port=self.active_port.currentData()
        if port and self.draft:
            host=next(p['inside_id'] for p in self.draft['ports'] if p['id']==port)
            self.updating=True;self.active_atom.setCurrentIndex(self.active_atom.findData(host));self.updating=False
        self.changed()

    def hydrogen_ids(self):
        return [self.hydrogens.item(i).data(Qt.UserRole) for i in range(self.hydrogens.count()) if self.hydrogens.item(i).checkState()==Qt.Checked]

    def selected_site_rows(self):
        return [row for row in range(self.sites.rowCount()) if self.sites.item(row,0).checkState()==Qt.Checked]

    def site_state_changed(self,row):
        if self.updating:return
        identity=self.sites.item(row,0).data(Qt.UserRole)['center_id']
        radicals=self.sites.cellWidget(row,1).value();aromatic=self.sites.cellWidget(row,2).currentData()
        self.updating=True
        for other in range(self.sites.rowCount()):
            if self.sites.item(other,0).data(Qt.UserRole)['center_id']==identity:
                self.sites.cellWidget(other,1).setValue(radicals)
                field=self.sites.cellWidget(other,2);field.setCurrentIndex(field.findData(aromatic))
        self.updating=False;self.changed()

    def source_site_options(self):
        choices=[];states={}
        for row in self.selected_site_rows():
            descriptor=self.sites.item(row,0).data(Qt.UserRole);identity=descriptor['center_id']
            choices.append(dict(center_id=identity,site=descriptor['site']))
            states[identity]=dict(atom_id=identity,radical_electrons=self.sites.cellWidget(row,1).value(),
                                  aromatic=self.sites.cellWidget(row,2).currentData())
        return choices,list(states.values())

    def discard_draft(self):
        return not self.dirty or QMessageBox.question(self,self.tr_text('未保存的片段'),self.tr_text('放弃当前片段尚未保存的修改？'),QMessageBox.Discard|QMessageBox.Cancel,QMessageBox.Cancel)==QMessageBox.Discard

    def reject(self):
        if self.saving:return
        if self.discard_draft():super().reject()

    def eventFilter(self,watched,event):
        if watched is self.workspace.wb.window and event.type()==QEvent.Close:
            if self.saving or not self.discard_draft():event.ignore();return True
        return False

    def reload_library(self):
        self.run(self.store.load,lambda value:self.set_snapshot(value,keep_draft=True),'正在读取片段库…')

    def set_category(self,value):
        index=self.category.findText(value,Qt.MatchExactly)
        self.category.setCurrentIndex(index)
        if index<0:self.category.setEditText(value)

    def set_snapshot(self,value,select_id=None,keep_draft=False):
        self.snapshot=value;self.loaded=True;self.updating=True
        category=self.category.currentText();self.category.clear();self.category.addItems(value['library']['categories']);self.set_category(category or self.tr_text('未分类'))
        filtered=self.category_filter.currentData();self.category_filter.clear();self.category_filter.addItem(self.tr_text('全部分类'),None)
        for text in value['library']['categories']:self.category_filter.addItem(text,text)
        self.category_filter.setCurrentIndex(max(0,self.category_filter.findData(filtered)))
        self.list.blockSignals(True);self.list.clear()
        for entry in value['library']['fragments']:
            item=QListWidgetItem(entry['name']+' · '+entry['category']);item.setData(Qt.UserRole,entry['id']);self.list.addItem(item)
        self.list.blockSignals(False);self.updating=False;self.filter_list()
        if keep_draft and self.draft is not None:
            if not any(e['id']==self.origin_id for e in value['library']['fragments']):self.origin_id=None
            self.set_status('片段库已重新读取，当前草稿保留。');return
        identity=select_id or (value['library']['fragments'][0]['id'] if value['library']['fragments'] else None)
        if identity:
            self.category_filter.setCurrentIndex(0);self.search.clear()
            item=next(self.list.item(i) for i in range(self.list.count()) if self.list.item(i).data(Qt.UserRole)==identity)
            self.dirty=False;self.list.setCurrentItem(item)
        self.set_status('片段库已读取。');self.refresh()

    def filter_list(self,*_):
        if self.updating:return
        text=self.search.text().strip().casefold();category=self.category_filter.currentData()
        entries={e['id']:e for e in self.snapshot['library']['fragments']}
        for i in range(self.list.count()):
            item=self.list.item(i);entry=entries[item.data(Qt.UserRole)]
            item.setHidden(bool(category and entry['category']!=category) or text not in (entry['name']+' '+entry['category']).casefold())
        self.refresh()

    def entry_selected(self,item,previous):
        if self.updating or item is None:return
        if not self.discard_draft():
            self.list.blockSignals(True);self.list.setCurrentItem(previous);self.list.blockSignals(False);return
        identity=item.data(Qt.UserRole);entry=next(e for e in self.snapshot['library']['fragments'] if e['id']==identity)
        self.load_draft(entry['packet'],entry['name'],entry['category'],entry['active_atom_id'],entry['active_port_id'],identity)

    def load_draft(self,packet,name,category,atom=None,port=None,origin=None,inspection=None,dirty=False):
        self.generation+=1;generation=self.generation;self.draft=copy.deepcopy(packet);self.origin_id=origin;self.inspection=None;self.updating=True
        self.name.setText(name);self.set_category(category);self.active_atom.clear();self.active_port.clear();self.hydrogens.clear();self.sites.setRowCount(0)
        for identity,row in zip(packet['source']['atom_ids'],packet['source']['atoms']):
            self.active_atom.addItem(identity+' · '+str(row['properties']['isotope'] or '')+row['element']+' · '+row['labels']['name'],identity)
        self.active_port.addItem(self.tr_text('无优先端口'),None)
        for p in packet['ports']:self.active_port.addItem(p['id']+' · '+p['inside_id']+' · '+str(p['connection']['order'] or p['connection']['kind']),p['id'])
        self.active_atom.setCurrentIndex(max(0,self.active_atom.findData(atom)));self.active_port.setCurrentIndex(max(0,self.active_port.findData(port)))
        self.update_info()
        self.updating=False;self.dirty=dirty
        def received(value):
            if self.generation!=generation:return
            self.inspection=value;self.updating=True;self.hydrogens.clear()
            for h in value.get('source_hydrogens',[]):
                item=QListWidgetItem(h['name']+' → '+h['host_name']);item.setData(Qt.UserRole,h['atom_id']);item.setFlags(item.flags()|Qt.ItemIsUserCheckable);item.setCheckState(Qt.Unchecked);self.hydrogens.addItem(item)
            sites=value.get('source_sites',[]);self.sites.setRowCount(len(sites))
            for row,descriptor in enumerate(sites):
                item=QTableWidgetItem(descriptor['center_id']+' · '+descriptor['name']+' / '+str(descriptor['site']+1)+' · '+descriptor['bond'])
                item.setData(Qt.UserRole,descriptor);item.setFlags(item.flags()|Qt.ItemIsUserCheckable);item.setCheckState(Qt.Unchecked);self.sites.setItem(row,0,item)
                radicals=QSpinBox();radicals.setRange(0,descriptor['radical_electrons']);radicals.setValue(descriptor['final_state']['radical_electrons']);self.sites.setCellWidget(row,1,radicals)
                aromatic=QComboBox();aromatic.addItem(self.tr_text('非芳香'),False);aromatic.addItem(self.tr_text('芳香'),True)
                aromatic.setCurrentIndex(aromatic.findData(descriptor['final_state']['aromatic']));self.sites.setCellWidget(row,2,aromatic)
                aromatic.setEnabled(descriptor['final_state']['aromatic'] or any(s['center_id']==descriptor['center_id'] and s['bond']=='1.5' for s in sites))
                radicals.valueChanged.connect(lambda _,index=row:self.site_state_changed(index))
                aromatic.currentIndexChanged.connect(lambda _,index=row:self.site_state_changed(index))
            self.sites.setVisible(bool(sites));self.site_note.setVisible(bool(sites))
            self.updating=False;self.refresh()
        if inspection is not None:received(inspection)
        else:
            from . import core
            self.run(lambda:core.chemical_request('model_fragment',action='inspect',packet=packet),received,'正在读取片段…')
        self.refresh()

    def capture_current(self):
        if self.busy or not self.workspace.fragment_ready():return
        if not self.discard_draft():return
        from . import core
        try:
            stamp=self.workspace.stamp();request=self.workspace.current_request('model_fragment');request.pop('operation')
            selected=self.workspace.selected_ids() or request['atom_ids']
            request.update(action='capture_selection',selected_ids=selected,include_terminal_hydrogens=self.workspace.copy_hydrogens_action.isChecked(),discard_external_constraints=self.discard.isChecked())
            def received(value):
                if stamp!=self.workspace.stamp():raise ValueError('读取期间分子已变化，未采用旧选区')
                self.load_draft(value['packet'],'',self.category.currentText() or self.tr_text('未分类'),inspection=value,dirty=True)
                self.set_status('已读取片段；未带入的跨边界约束数：',' '+str(value['omitted_external_constraint_count']))
            self.run(lambda:core.chemical_request('model_fragment',**request),received,'正在读取片段…')
        except (ValueError,TypeError) as exc:self.workspace.wb.notice(str(exc))

    def open_hydrogen_ports(self):
        from . import core
        removed=self.hydrogen_ids();packet=self.draft;atom=self.active_atom.currentData();port=self.active_port.currentData();name=self.name.text();category=self.category.currentText();origin=self.origin_id
        sites,states=self.source_site_options()
        if not removed and not sites:return
        host=next((h['host_id'] for h in self.inspection.get('source_hydrogens',[]) if h['atom_id']==atom),None) if self.inspection else None
        def received(value):
            mapping=value['source_id_map'];active=mapping.get(atom,mapping.get(host))
            self.load_draft(value['packet'],name,category,active,port,origin,inspection=value,dirty=True)
        self.run(lambda:core.chemical_request('model_fragment',action='capture',packet=packet,source_hydrogen_ids=removed,
                                           source_sites=sites,source_states=states),received,'正在创建连接端口…')

    def current_entry(self,require_name=True):
        from .molecular_fragment_library import make_entry
        if self.draft is None or self.hydrogen_ids() or self.selected_site_rows():raise ValueError('请先读取片段并完成端口选择')
        name=self.name.text() if require_name else self.name.text().strip() or self.tr_text('未命名片段')
        return make_entry(self.draft,name,self.category.currentText(),identity=self.origin_id,
                          active_atom_id=self.active_atom.currentData(),active_port_id=self.active_port.currentData())

    def commit_candidate(self,candidate,select_id=None,keep_draft=False):
        version=self.snapshot['version']
        def received(value):
            self.set_snapshot(value,select_id,keep_draft);self.set_status('片段库已保存。')
        self.run(lambda:self.store.commit(candidate,version),received,'正在保存片段库…',saving=True)

    def save_new(self):
        if self.busy or not self.workspace.fragment_ready():return
        from .molecular_fragment_library import empty_library,put_entry
        try:
            entry=self.current_entry();entry['id']=uuid.uuid4().hex;incoming=put_entry(empty_library(),entry)
            self.merge_incoming(incoming,entry['id'])
        except ValueError as exc:self.workspace.wb.notice(str(exc))

    def update_entry(self):
        if self.busy or not self.workspace.fragment_ready():return
        from .molecular_fragment_library import put_entry
        try:
            entry=self.current_entry();old=next(e for e in self.snapshot['library']['fragments'] if e['id']==self.origin_id)
            if QMessageBox.question(self,self.tr_text('更新片段'),old['category']+' / '+old['name']+'\n'+self.tr_text('用当前片段替换此项？'),QMessageBox.Yes|QMessageBox.Cancel,QMessageBox.Cancel)!=QMessageBox.Yes:return
            self.commit_candidate(put_entry(self.snapshot['library'],entry,replace_id=old['id']),old['id'])
        except (ValueError,StopIteration) as exc:self.workspace.wb.notice(str(exc))

    def merge_incoming(self,incoming,select_id=None):
        from .molecular_fragment_library import merge_libraries
        try:candidate=merge_libraries(self.snapshot['library'],incoming)
        except ValueError:
            dialog=FragmentConflictDialog(self,incoming)
            if dialog.exec()!=QDialog.Accepted:return
            candidate=dialog.candidate;select_id=None
        if candidate==self.snapshot['library']:self.set_status('片段库未修改。');return
        self.commit_candidate(candidate,select_id,keep_draft=self.dirty and select_id is None)

    def import_library(self):
        if self.busy or not self.workspace.fragment_ready():return
        from .molecular_fragment_library import LibraryStore
        name,_=QFileDialog.getOpenFileName(self,self.tr_text('导入片段库'),'','MolCpmpass (*.molcpmpass-fragments.json *.json)')
        if name:self.run(lambda:LibraryStore(name).load(),lambda value:self.merge_incoming(value['library']),'正在读取片段库…')

    def export_library(self,whole):
        if self.busy or not self.workspace.fragment_ready():return
        from .molecular_fragment_library import LibraryStore,empty_library,put_entry
        value=self.snapshot['library']
        if not whole:
            item=self.list.currentItem()
            if item is None:return
            entry=next(e for e in value['fragments'] if e['id']==item.data(Qt.UserRole));value=put_entry(empty_library(),entry)
        name,_=QFileDialog.getSaveFileName(self,self.tr_text('导出片段库'),'fragments.molcpmpass-fragments.json','MolCpmpass (*.molcpmpass-fragments.json)')
        if not name:return
        path=Path(name if name.lower().endswith('.json') else name+'.molcpmpass-fragments.json')
        if path.resolve()==self.store.path.resolve():self.workspace.wb.notice(self.tr_text('导出请选择另一文件，当前库由保存按钮维护。'));return
        def write():
            target=LibraryStore(path);old=target.load();return target.commit(value,old['version'])
        self.run(write,lambda value:self.set_status('已导出片段库：',' '+str(path)),'正在导出片段库…',saving=True)

    def remove_selected(self):
        if self.busy or not self.workspace.fragment_ready():return
        from .molecular_fragment_library import remove_entry
        item=self.list.currentItem()
        if item is None:return
        identity=item.data(Qt.UserRole);entry=next(e for e in self.snapshot['library']['fragments'] if e['id']==identity)
        if QMessageBox.question(self,self.tr_text('移出库'),entry['name']+'\n'+self.tr_text('从当前库中移出此片段？'),QMessageBox.Yes|QMessageBox.Cancel,QMessageBox.Cancel)!=QMessageBox.Yes:return
        self.commit_candidate(remove_entry(self.snapshot['library'],identity),keep_draft=True)

    def use_draft(self):
        try:self.workspace.use_library_entry(self.current_entry(False),self)
        except ValueError as exc:self.workspace.wb.notice(str(exc))

    def retranslate(self,language):
        self.language=language;self.setWindowTitle(self.tr_text('个人片段库'))
        for widget in self.widgets:
            text=self.tr_text(widget.property('sourceLabel'))
            widget.setText(text)
        self.search.setPlaceholderText(self.tr_text('搜索片段名称或分类'))
        if self.category_filter.count():self.category_filter.setItemText(0,self.tr_text('全部分类'))
        if self.active_port.count():self.active_port.setItemText(0,self.tr_text('无优先端口'))
        self.sites.setHorizontalHeaderLabels([self.tr_text(text) for text in ('创建端口的位点','最终未配对电子数','芳香原子')])
        for row in range(self.sites.rowCount()):
            field=self.sites.cellWidget(row,2)
            if field is not None:
                field.setItemText(0,self.tr_text('非芳香'));field.setItemText(1,self.tr_text('芳香'))
        self.update_info();self.set_status(self.status_source,self.status_suffix)
        self.refresh()
