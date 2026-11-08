"""Display-only normal-mode preview; never writes animated coordinates to a model."""
import json,math,time
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,QDoubleSpinBox,QPushButton

class VibrationDialog(QDialog):
    def __init__(self,workspace,result):
        super().__init__(workspace);self.workspace=workspace;self.result=result;self.stamp=None
        self.setWindowTitle('振动预览');self.resize(620,220)
        layout=QVBoxLayout(self)
        layout.addWidget(QLabel(f"{result['engine']} · {result.get('method','')} / {result.get('basis','')}"))
        self.mode=QComboBox()
        for row in result.get('normal_modes',[]):self.mode.addItem(f"模式 {row['index']} · {row['frequency_cm1']:.4f} cm⁻¹"+(' · 虚频方向' if row['frequency_cm1']<0 else ''),row)
        layout.addWidget(self.mode);row=QHBoxLayout();layout.addLayout(row)
        self.amplitude=QDoubleSpinBox();self.amplitude.setDecimals(2);self.amplitude.setRange(.01,1);self.amplitude.setValue(.2);self.amplitude.setSuffix(' Å')
        row.addWidget(QLabel('显示振幅'));row.addWidget(self.amplitude)
        self.play=QPushButton('播放');self.play.clicked.connect(self.start);row.addWidget(self.play)
        self.pause=QPushButton('停止');self.pause.clicked.connect(self.stop);row.addWidget(self.pause)
        self.note=QLabel('预览使用正常模式位移。显示速度与振幅仅用于观察；测量和保存仍使用源结构坐标。')
        self.note.setWordWrap(True);layout.addWidget(self.note)
        self.timer=QTimer(self);self.timer.setInterval(40);self.timer.timeout.connect(self.frame)
        self.mode.currentIndexChanged.connect(self.stop)

    def start(self):
        try:
            if not self.workspace.page.web:raise ValueError('三维查看器未配置')
            rows=self.result.get('normal_modes',[]);index=self.mode.currentIndex()
            if not 0<=index<len(rows):raise ValueError('此结果没有可用的正常模式位移向量')
            atoms=self.result['atoms'];source=self.workspace.page.model.atoms
            if len(atoms)!=len(source) or any(a['element']!=b.element or math.dist([a[k] for k in ('x','y','z')],[b.x,b.y,b.z])>2e-5 for a,b in zip(atoms,source)):
                raise ValueError('当前几何与该频率结果不一致，请先采用对应的优化结构')
            self.base=[[a[k] for k in ('x','y','z')] for a in atoms];vectors=rows[index]['displacements']
            if len(vectors)!=len(atoms) or any(len(p)!=3 or any(not math.isfinite(float(x)) for x in p) for p in vectors):raise ValueError('正常模式位移与原子顺序不匹配')
            maximum=max(math.sqrt(sum(x*x for x in p)) for p in vectors)
            if maximum<1e-12:raise ValueError('正常模式位移为零')
            self.vector=[[v/maximum for v in p] for p in vectors];self.stamp=self.workspace.stamp()
            self.started=time.monotonic();self.workspace.view_tabs.setCurrentIndex(0)
            self.workspace.drag_mode.setEnabled(False);self.timer.start();self.frame()
        except (ValueError,KeyError,TypeError) as exc:self.workspace.wb.notice(str(exc))

    def frame(self):
        if self.workspace.stamp()!=self.stamp:self.stop();return
        scale=self.amplitude.value()*math.sin(2*math.pi*(time.monotonic()-self.started)/1.2)
        payload=json.dumps(dict(base=self.base,vector=self.vector,scale=scale,stamp=self.stamp[1]),allow_nan=False)
        def accepted(value):
            if value is False and self.timer.isActive():
                self.stop();self.workspace.wb.notice('三维来源尚未就绪或已变化，请等待结构载入后再播放')
        self.workspace.page.web.page().runJavaScript('window.showNormalMode?window.showNormalMode('+payload+'):false',accepted)

    def stop(self,*_):
        running=self.timer.isActive();self.timer.stop();self.workspace.drag_mode.setEnabled(True)
        if running and self.workspace.page.web:
            self.workspace.page.web.page().runJavaScript('window.stopNormalMode&&window.stopNormalMode()')
            self.workspace.update_drag_mode()

    def closeEvent(self,event):self.stop();super().closeEvent(event)
    def hideEvent(self,event):self.stop();super().hideEvent(event)
