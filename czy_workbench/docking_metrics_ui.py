"""Pose comparison that preserves the receptor frame and chemical symmetry."""
import json
from pathlib import Path
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QLineEdit,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QFileDialog
from . import core

class PoseComparisonDialog(QDialog):
    def __init__(self,wb):
        super().__init__(wb.window);self.wb=wb;self.result=None;self.closed=False;self.setWindowTitle('对接构象与参考比较');self.resize(950,570);layout=QVBoxLayout(self)
        self.paths={}
        for key,label in [('reference','单个参考构象 SDF'),('poses','对接构象 SDF（可多条）')]:
            row=QHBoxLayout();layout.addLayout(row);row.addWidget(QLabel(label));field=QLineEdit();self.paths[key]=field;row.addWidget(field,1);button=QPushButton('选择');button.clicked.connect(lambda _,k=key:self.choose(k));row.addWidget(button)
        note=QLabel('两份结构须使用同一受体坐标系。比较时按化学图和立体化学处理原子置换/对称性，排除氢；不拟合移动配体，以免把错误位置对齐成低 RMSD。');note.setWordWrap(True);layout.addWidget(note)
        row=QHBoxLayout();layout.addLayout(row);self.run=QPushButton('比较重原子 RMSD');self.run.clicked.connect(self.compare);row.addWidget(self.run)
        save=QPushButton('保存比较及来源副本');save.clicked.connect(self.save);row.addWidget(save)
        self.table=QTableWidget(0,4);self.table.setHorizontalHeaderLabels(['构象序号','RMSD / Å','对称性映射数','说明']);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);layout.addWidget(self.table,1)
        self.status=QLabel('尚未比较');self.status.setWordWrap(True);layout.addWidget(self.status)

    def choose(self,key):
        name,_=QFileDialog.getOpenFileName(self,'选择构象','','SDF (*.sdf)')
        if name:self.paths[key].setText(name)

    def compare(self):
        if self.wb.pending:self.wb.notice('请等待当前读取完成');return
        request={k:w.text() for k,w in self.paths.items()};self.result=None;self.table.setRowCount(0);self.run.setEnabled(False)
        def received(result):
            if self.closed:return
            self.run.setEnabled(True)
            try:
                if any(core.sha256(Path(result[k]['path']))!=result[k]['sha256'] for k in ['reference','poses_source']):raise ValueError('比较期间来源文件发生变化，请重新读取')
            except (OSError,ValueError) as exc:self.wb.notice(str(exc));return
            self.result=result;self.table.setRowCount(len(result['poses']))
            for i,row in enumerate(result['poses']):
                values=[row['pose'],f"{row['rmsd_angstrom']:.6f}" if row['comparable'] else '不可比较',row.get('symmetry_mappings',''),row.get('error','受体坐标系；未拟合')]
                for j,value in enumerate(values):self.table.setItem(i,j,QTableWidgetItem(str(value)))
            self.status.setText('最佳几何匹配构象：'+str(result['best_pose'])+'；'+str(result['heavy_atoms'])+' 个重原子。RMSD 评价构象几何，不等同于亲和力。')
        future=self.wb.async_call(lambda:core.chemical_request('pose_metrics',**request),received)
        # A failed worker uses the workbench notice and leaves a retry available.
        from PySide6.QtCore import QTimer
        QTimer.singleShot(100,self.enable_when_idle)

    def enable_when_idle(self):
        from PySide6.QtCore import QTimer
        if self.closed:return
        if self.wb.pending:QTimer.singleShot(100,self.enable_when_idle)
        else:self.run.setEnabled(True)

    def closeEvent(self,event):
        self.closed=True;super().closeEvent(event)

    def save(self):
        if not self.result:self.wb.notice('请先完成构象比较');return
        name,_=QFileDialog.getSaveFileName(self,'保存构象比较','','JSON (*.json)')
        if not name:return
        try:
            path=Path(name);directory=path.with_name(path.stem+'_sources')
            if path.exists() or directory.exists():raise ValueError('目标已存在，请选择新名称')
            sources=[]
            for key,label in [('reference','reference.sdf'),('poses_source','poses.sdf')]:
                data=Path(self.result[key]['path']).read_bytes()
                import hashlib
                if hashlib.sha256(data).hexdigest()!=self.result[key]['sha256']:raise ValueError('原始构象已经变化，无法保存原比较的来源；请重新比较')
                sources.append((label,data))
            directory.mkdir()
            for label,data in sources:
                with (directory/label).open('xb') as stream:stream.write(data)
            with path.open('x') as stream:json.dump(dict(self.result,source_copies=str(directory)),stream,ensure_ascii=False,allow_nan=False,indent=2)
        except (ValueError,OSError) as exc:self.wb.notice(str(exc))
