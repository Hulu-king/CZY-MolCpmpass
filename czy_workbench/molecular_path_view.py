"""Read-only NEB/IRC and local-saddle iteration playback on a separate canvas."""
import json,math
from PySide6.QtCore import QUrl,QTimer,Qt
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QComboBox,QSlider,QPushButton,QLabel
from PySide6.QtWebEngineWidgets import QWebEngineView
from . import core

class PathViewDialog(QDialog):
    def __init__(self,workspace,result):
        super().__init__(workspace);self.workspace=workspace;self.result=result;self.ready=False;self.closed=False;self.groups=[]
        self.setWindowTitle('反应路径播放');self.resize(950,700);layout=QVBoxLayout(self);row=QHBoxLayout();layout.addLayout(row);self.group=QComboBox();row.addWidget(self.group,1)
        if result.get('path'):
            self.groups.append(('NEB',[dict(coordinates_angstrom=[[a[k] for k in ('x','y','z')] for a in f['atoms']],energy_hartree=f['energy_hartree']) for f in result['path']['frames']]))
        if result.get('irc'):
            for branch in result['irc']['branches']:self.groups.append(('IRC '+branch['direction'],branch['points']))
        if result.get('saddle_optimization'):
            scale=result.get('engine_identity',{}).get('bohr_angstrom',.52917721092)
            if not isinstance(scale,(int,float)) or not math.isfinite(scale) or abs(scale-.52917721092)>1e-7:raise ValueError('鞍点轨迹的 Bohr 换算常数无效')
            self.groups.append(('鞍点迭代',[dict(coordinates_angstrom=[[v*scale for v in p] for p in row['coordinates_bohr']],energy_hartree=row['energy_hartree']) for row in result['saddle_optimization']['trajectory']]))
        atoms=result['atoms']
        for label,frames in self.groups:
            if not frames or any(len(f['coordinates_angstrom'])!=len(atoms) or any(len(p)!=3 or not all(math.isfinite(v) for v in p) for p in f['coordinates_angstrom']) for f in frames):raise ValueError('路径图像与原子顺序不匹配')
            self.group.addItem(label)
        if not self.groups:raise ValueError('没有可播放路径')
        self.play=QPushButton('播放');self.play.clicked.connect(self.toggle);row.addWidget(self.play);fit=QPushButton('适合视图');fit.clicked.connect(lambda:self.web.page().runJavaScript('window.pathComponent&&window.pathComponent.autoView(0)'));row.addWidget(fit)
        self.web=QWebEngineView();layout.addWidget(self.web,1);self.slider=QSlider(Qt.Horizontal);layout.addWidget(self.slider);self.status=QLabel();layout.addWidget(self.status)
        note=QLabel('图像按计算顺序播放，速度供观察，不表示真实动力学时间。采用原子序号着色与球体显示；不从原子距离断言化学键级。当前分子文档坐标与撤销记录保持不变。');note.setWordWrap(True);layout.addWidget(note)
        asset=QUrl.fromLocalFile(str(core.ROOT/'czy_viewer_assets/ngl.js')).toString()
        html='''<!doctype html><html><head><style>html,body,#viewport{width:100%;height:100%;margin:0}</style><script src="'''+asset+'''"></script></head><body><div id="viewport"></div><script>
        const stage=new NGL.Stage('viewport',{backgroundColor:'#edf2f7'});window.pathLoaded=false;window.pathComponent=null;window.addEventListener('resize',()=>stage.handleResize());
        window.initPath=async pdb=>{const c=await stage.loadFile(new Blob([pdb],{type:'text/plain'}),{ext:'pdb'});window.pathComponent=c;c.addRepresentation('spacefill',{colorScheme:'atomindex',radiusScale:.25});c.autoView(0);window.pathLoaded=true;};
        window.showPathFrame=xyz=>{const c=window.pathComponent;if(!c||c.structure.atomCount!==xyz.length)return false;c.structure.eachAtom(a=>{a.x=xyz[a.index][0];a.y=xyz[a.index][1];a.z=xyz[a.index][2];});c.updateRepresentations({position:true});return true;};
        </script></body></html>'''
        self.web.loadFinished.connect(self.loaded);self.web.setHtml(html,QUrl.fromLocalFile(str(core.ROOT)+'/'))
        self.timer=QTimer(self);self.timer.setInterval(130);self.timer.timeout.connect(self.advance);self.slider.valueChanged.connect(self.frame);self.group.currentIndexChanged.connect(self.select_group);self.select_group()

    def loaded(self,ok):
        self.ready=ok
        if not ok:self.status.setText('三维查看器未载入');return
        atoms=self.result['atoms'];pdb=core.pdb_text([core.Atom(i,i,a['element']+str(i),a['element'],'MOL','A','1',a['x'],a['y'],a['z']) for i,a in enumerate(atoms,1)])
        self.web.page().runJavaScript('window.initPath('+json.dumps(pdb)+').then(()=>window.showPathFrame('+json.dumps(self.groups[self.group.currentIndex()][1][self.slider.value()]['coordinates_angstrom'])+')).catch(e=>window.pathError=String(e))')

    def select_group(self,*_):
        self.timer.stop();self.play.setText('播放');self.slider.setRange(0,len(self.groups[self.group.currentIndex()][1])-1);self.slider.setValue(0);self.frame()

    def frame(self,*_):
        row=self.groups[self.group.currentIndex()][1][self.slider.value()];self.status.setText(f"{self.group.currentText()} · 图像 {self.slider.value()+1}/{self.slider.maximum()+1} · {row['energy_hartree']:.12f} hartree")
        if self.ready:self.web.page().runJavaScript('window.showPathFrame('+json.dumps(row['coordinates_angstrom'])+')')

    def toggle(self):
        if self.timer.isActive():self.timer.stop();self.play.setText('播放')
        else:self.timer.start();self.play.setText('停止')

    def advance(self):self.slider.setValue((self.slider.value()+1)%(self.slider.maximum()+1))

    def closeEvent(self,event):
        if not self.closed:self.closed=True;self.ready=False;self.timer.stop();self.web.stop();self.web.deleteLater()
        super().closeEvent(event)
