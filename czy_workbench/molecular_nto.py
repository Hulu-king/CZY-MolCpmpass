"""Immutable state/pair inspection, existing signed CUBE view and portable NTO export."""
import uuid
from pathlib import Path
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTableWidget,QTableWidgetItem,QHeaderView,QPushButton,QFileDialog
from .nto_sources import source_bytes,export_nto

class NTODialog(QDialog):
    def __init__(self,workspace,result):
        source_bytes(result)
        super().__init__(workspace);self.workspace=workspace;self.result=result;self.nto=result['excited_states']['nto'];self.setWindowTitle('自然跃迁轨道（NTO）');self.resize(900,630);self.field_view=None;self.exported=None;self.exporting=False;box=QVBoxLayout(self);n=self.nto
        symbol='S' if n['spin']=='singlet' else 'T';self.summary=QLabel(f"{result['method']} / {result['basis']} · TDA · {symbol}{n['state']} · {n['spin']} · {n['energy_ev']:.7f} eV\n来源：{result['source']}");self.summary.setWordWrap(True);box.addWidget(self.summary)
        self.table=QTableWidget(len(n['weights']),4);self.table.setHorizontalHeaderLabels(['配对','权重','累计权重','三维体数据']);self.table.setSelectionBehavior(QTableWidget.SelectRows);self.table.setEditTriggers(QTableWidget.NoEditTriggers);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);box.addWidget(self.table,1);cumulative=0.
        for i,weight in enumerate(n['weights']):
            cumulative+=weight
            for j,value in enumerate([i+1,f'{weight:.10f}',f'{cumulative:.10f}','hole / particle' if i<n['selected_pairs'] else '未生成']):self.table.setItem(i,j,QTableWidgetItem(str(value)))
        self.table.selectRow(0);note=QLabel('权重来自归一化TDA跃迁矩阵的成对奇异值平方，和为1；不是轨道占据数、电子转移量或激发态密度。空穴/粒子轨道成对显示。整体相位无物理意义；简并配对内的单个轨道不唯一。');note.setWordWrap(True);box.addWidget(note);row=QHBoxLayout();box.addLayout(row);self.view_button=QPushButton('查看选中配对');self.view_button.clicked.connect(self.show_pair);row.addWidget(self.view_button);self.export_button=QPushButton('导出NTO、电子结果与CUBE');self.export_button.clicked.connect(self.export);row.addWidget(self.export_button);self.status=QLabel();self.status.setWordWrap(True);box.addWidget(self.status)
    def show_pair(self):
        try:
            source_bytes(self.result);index=self.table.currentRow()
            if not 0<=index<self.nto['selected_pairs']:raise ValueError('该配对没有生成三维网格，请选择已生成的配对或按原计算条件重新生成')
            from .molecular_fields import FieldDialog
            if self.field_view:self.field_view.close()
            self.field_view=FieldDialog(self.workspace,self.result);self.field_view.setWindowTitle('NTO 空穴 / 粒子轨道');target=next(i for i,f in enumerate(self.result['fields']) if f.get('kind')=='nto' and f.get('nto_pair')==index+1 and f.get('nto_role')=='hole');self.field_view.field.setCurrentIndex(target);self.field_view.show()
        except (ValueError,OSError,KeyError) as exc:self.workspace.wb.notice(str(exc))
    def export(self,path=None):
        if self.exporting:return
        if not path:
            parent=QFileDialog.getExistingDirectory(self,'选择NTO导出父目录')
            if not parent:return
            path=Path(parent)/('nto-'+uuid.uuid4().hex[:10])
        self.exporting=True;self.exported=None;self.export_button.setEnabled(False);self.status.setText('正在导出并核对来源…')
        def work():return export_nto(self.result,path)
        def done(target):self.exported=target;self.status.setText('已导出：'+str(target))
        worker=self.workspace.wb.async_call(work,done,resource=False)
        def finished(value=None,error=None):
            self.exporting=False;self.export_button.setEnabled(True)
            if error:self.status.setText('导出未完成：'+str(error))
        if worker:worker.reply.done.connect(finished)
        else:finished()
    def closeEvent(self,event):
        if self.exporting:self.workspace.wb.notice('NTO导出仍在进行，请等待完成');event.ignore();return
        if self.field_view:self.field_view.close()
        super().closeEvent(event)
