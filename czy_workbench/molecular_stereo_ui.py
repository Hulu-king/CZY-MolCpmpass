"""Explicit non-rigid ring/cage targets over the existing molecule/job owner."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QPushButton,
    QTableWidget,QTableWidgetItem,QHeaderView,QComboBox,QSpinBox,QAbstractItemView)


class StereoRebuildDialog(QDialog):
    def __init__(self,workspace):
        super().__init__(workspace);self.workspace=workspace;self.key=None;self.definitions=[]
        self.setWindowTitle('环与笼立体重建');self.resize(850,560)
        layout=QVBoxLayout(self)
        note=QLabel('勾选并明确指定要改变的四面体中心或双键。重建会调整整个相连片段的键长、键角和构象；冻结原子、已有内坐标约束及未选择中心的局部朝向仍须保留。')
        note.setWordWrap(True);layout.addWidget(note)
        self.table=QTableWidget(0,5);self.table.setHorizontalHeaderLabels(['指定目标','类型','原子编号','当前标记','目标标记'])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows);layout.addWidget(self.table,1)
        row=QHBoxLayout();layout.addLayout(row)
        opposite=QPushButton('目标改为相反标记');opposite.clicked.connect(self.opposite);row.addWidget(opposite)
        reset=QPushButton('清除目标选择');reset.clicked.connect(self.reset_targets);row.addWidget(reset)
        row=QHBoxLayout();layout.addLayout(row)
        self.method=QComboBox()
        for value in ['auto','MMFF94','MMFF94s','UFF']:self.method.addItem(value,value)
        self.method.setCurrentIndex(max(0,self.method.findData(workspace.method.currentData())))
        self.count=QSpinBox();self.count.setRange(1,32);self.count.setValue(8)
        self.steps=QSpinBox();self.steps.setRange(1,5000);self.steps.setValue(workspace.max_steps.value())
        self.seed=QSpinBox();self.seed.setRange(1,2147483646);self.seed.setValue(min(workspace.seed.value(),2147483646))
        for label,widget in [('分子力场',self.method),('构象数',self.count),('优化步数上限',self.steps),('随机种子',self.seed)]:
            row.addWidget(QLabel(label));row.addWidget(widget)
        row=QHBoxLayout();layout.addLayout(row)
        self.run=QPushButton('按目标重建当前片段');self.run.clicked.connect(self.start);row.addWidget(self.run)
        self.stop=QPushButton('停止当前分子计算');self.stop.clicked.connect(workspace.stop_job);row.addWidget(self.stop)
        close=QPushButton('关闭');close.clicked.connect(self.hide);row.addWidget(close)
        self.status=QLabel('需先生成三维并补显式氢。r/s 属于耦合描述符，未移动中心的标记也可能改变；局部朝向会另行核对。这里仅执行力场预优化，不证明全局最低能或实验稳定性。')
        self.status.setWordWrap(True);layout.addWidget(self.status)
        self.status.setToolTip(self.status.text())
        workspace.wb.controller.changed.connect(self.refresh)
        self.refresh()

    def refresh(self):
        busy=bool(self.workspace.job)
        self.run.setEnabled(not busy);self.stop.setEnabled(busy)
        stamp=self.workspace.stamp()
        if stamp==self.key:return
        self.status.setText('目标表已按当前分子更新；请勾选并明确指定目标后开始重建。未选择中心的局部朝向、冻结和内坐标约束仍须保留。')
        self.key=stamp;graph=self.workspace.page.chemical_graph or {}
        atoms={item['atom']:item['CIP'] for item in graph.get('stereocenters',[])}
        bonds={frozenset((item['a'],item['b'])):item['CIP'] for item in graph.get('double_bond_stereo',[])}
        self.definitions=graph.get('potential_stereochemistry',[])
        # Older in-memory result objects can still expose all defined targets.
        if not self.definitions:
            ids=graph.get('atom_ids',[])
            self.definitions=[dict(kind='atom',atom_ids=[ids[i-1]],atom_indices=[i]) for i in atoms]
            self.definitions+=[dict(kind='double',atom_ids=[ids[i-1] for i in sorted(edge)],atom_indices=sorted(edge)) for edge in bonds]
        for row in range(self.table.rowCount()):
            widget=self.table.cellWidget(row,4)
            if widget:widget.hide()
        self.table.clearContents();self.table.setRowCount(len(self.definitions))
        for row,item in enumerate(self.definitions):
            choice=QTableWidgetItem();choice.setFlags(Qt.ItemIsUserCheckable|Qt.ItemIsEnabled|Qt.ItemIsSelectable);choice.setCheckState(Qt.Unchecked)
            self.table.setItem(row,0,choice)
            current=atoms.get(item['atom_indices'][0]) if item['kind']=='atom' else bonds.get(frozenset(item['atom_indices']))
            for col,value in [(1,'四面体中心' if item['kind']=='atom' else '双键'),(2,'—'.join(str(i) for i in item['atom_indices'])),(3,current or '未指定')]:
                field=QTableWidgetItem(value);field.setFlags(field.flags() & ~Qt.ItemIsEditable);self.table.setItem(row,col,field)
            combo=QComboBox();combo.addItems(['R','S','r','s'] if item['kind']=='atom' else ['E','Z'])
            if current:combo.setCurrentText(current)
            self.table.setCellWidget(row,4,combo)

    def opposite(self):
        mapping={'R':'S','S':'R','r':'s','s':'r','E':'Z','Z':'E'}
        selected={index.row() for index in self.table.selectionModel().selectedRows()}
        if not selected:selected={row for row in range(self.table.rowCount()) if self.table.item(row,0).checkState()==Qt.Checked}
        for row in selected:
            combo=self.table.cellWidget(row,4);combo.setCurrentText(mapping[combo.currentText()]);self.table.item(row,0).setCheckState(Qt.Checked)

    def reset_targets(self):
        self.key=None;self.refresh()

    def start(self):
        if self.key!=self.workspace.stamp():
            self.refresh();self.workspace.wb.notice('当前分子已变化，请重新选择立体目标');return
        targets=[dict(kind=item['kind'],atom_ids=list(item['atom_ids']),configuration=self.table.cellWidget(row,4).currentText())
                 for row,item in enumerate(self.definitions) if self.table.item(row,0).checkState()==Qt.Checked]
        if not targets:self.workspace.wb.notice('请至少勾选一个明确的立体目标');return
        self.workspace.start_model_job('model_stereo',dict(action='rebuild',targets=targets,count=self.count.value(),
            method=self.method.currentData(),max_steps=self.steps.value(),seed=self.seed.value()))
        self.refresh()
