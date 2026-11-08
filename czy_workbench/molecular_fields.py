"""A separate source-bound CUBE view; no writes to the molecular document."""
from pathlib import Path
import hashlib,json,math
from PySide6.QtCore import QUrl,QTimer
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,QDoubleSpinBox,QPushButton
from PySide6.QtWebEngineWidgets import QWebEngineView
from . import core
from .nto_sources import field_bytes

def checked_field_path(result,field):
    path,raw=field_bytes(result,field)
    return path,raw.decode('utf-8')

class FieldDialog(QDialog):
    def __init__(self,workspace,result):
        super().__init__(workspace);self.workspace=workspace;self.result=result;self.ready=False;self.generation=0
        self.setWindowTitle('轨道与体数据');self.resize(1000,740);layout=QVBoxLayout(self);row=QHBoxLayout();layout.addLayout(row)
        self.field=QComboBox()
        for record in result.get('fields',[]):self.field.addItem(record['label']+' · '+record['unit'],record)
        row.addWidget(self.field,1);row.addWidget(QLabel('等值面绝对值'))
        self.level=QDoubleSpinBox();self.level.setDecimals(5);self.level.setRange(.00001,10.);self.level.setValue(.04);row.addWidget(self.level)
        self.opacity=QDoubleSpinBox();self.opacity.setRange(.05,1.);self.opacity.setSingleStep(.05);self.opacity.setValue(.65);row.addWidget(QLabel('不透明度'));row.addWidget(self.opacity)
        self.fit=QPushButton('适合视图');row.addWidget(self.fit)
        self.web=QWebEngineView();layout.addWidget(self.web,1)
        self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status)
        self.note=QLabel('显示计算来源结构。蓝/红分别表示正/负值；轨道相位整体变号没有物理意义。等值面取值、单位、网格和边距均保留在原始 CUBE 与方法记录中。');self.note.setWordWrap(True);layout.addWidget(self.note)
        asset=QUrl.fromLocalFile(str(core.ROOT/'czy_viewer_assets/ngl.js')).toString()
        html='''<!doctype html><html><head><style>html,body,#viewport{width:100%;height:100%;margin:0}</style><script src="'''+asset+'''"></script></head><body><div id="viewport"></div><script>
        const stage=new NGL.Stage('viewport',{backgroundColor:'#edf2f7'});window.fieldLoaded=false;window.fieldComponent=null;window.fieldGeneration=0;
        window.addEventListener('resize',()=>stage.handleResize());
        window.drawField=(level,opacity,signed)=>{const c=window.fieldComponent;if(!c)return;for(const r of c.reprList.slice())c.removeRepresentation(r);c.addRepresentation('surface',{isolevelType:'value',isolevel:level,color:'#2563eb',opacity:opacity,useWorker:false,opaqueBack:false});if(signed)c.addRepresentation('surface',{isolevelType:'value',isolevel:-level,negateIsolevel:false,color:'#dc2626',opacity:opacity,useWorker:false,opaqueBack:false});};
        window.loadField=async(data,pdb,level,opacity,signed)=>{const token=++window.fieldGeneration;window.fieldLoaded=false;window.fieldError=null;const c=await stage.loadFile(new Blob([data],{type:'text/plain'}),{ext:'cube'});const m=await stage.loadFile(new Blob([pdb],{type:'text/plain'}),{ext:'pdb'});if(token!==window.fieldGeneration){stage.removeComponent(c);stage.removeComponent(m);return false;}for(const old of stage.compList.slice())if(old!==c&&old!==m)stage.removeComponent(old);window.fieldComponent=c;m.addRepresentation('ball+stick',{color:'element'});window.drawField(level,opacity,signed);m.autoView(0);window.fieldLoaded=true;return true;};
        </script></body></html>'''
        self.web.loadFinished.connect(self.loaded);self.web.setHtml(html,QUrl.fromLocalFile(str(core.ROOT)+'/'))
        self.field.currentIndexChanged.connect(self.load_field);self.level.valueChanged.connect(self.draw);self.opacity.valueChanged.connect(self.draw)
        self.fit.clicked.connect(lambda:self.web.page().runJavaScript('stage.autoView(0)'))
        self.poll=QTimer(self);self.poll.setInterval(500);self.poll.timeout.connect(self.check_error);self.poll.start();self.closed=False

    def loaded(self,ok):
        self.ready=ok
        if ok:self.load_field()

    def load_field(self,*_):
        if not self.ready:return
        try:
            record=self.field.currentData();path,text=checked_field_path(self.result,record)
            atoms=self.result['atoms'];pdb=core.pdb_text([core.Atom(i,i,a['element']+str(i),a['element'],'MOL','A','1',a['x'],a['y'],a['z']) for i,a in enumerate(atoms,1)])
            self.signed=record['kind']!='density';self.level.blockSignals(True);self.level.setValue(.02 if record['kind']=='density' else .04);self.level.blockSignals(False)
            self.status.setText(f"{record['label']} · {record['unit']} · 网格 {record['grid_shape']} · 来源 {path}")
            payload=','.join(json.dumps(x,ensure_ascii=False) for x in [text,pdb,self.level.value(),self.opacity.value(),self.signed])
            self.web.page().runJavaScript('window.loadField('+payload+').catch(e=>{window.fieldError=String(e);return false;})')
        except (ValueError,OSError,KeyError,TypeError) as exc:self.status.setText(str(exc))

    def draw(self,*_):
        if self.ready:self.web.page().runJavaScript(f'window.drawField({self.level.value()},{self.opacity.value()},{json.dumps(getattr(self,"signed",False))})')

    def check_error(self):
        if self.ready:self.web.page().runJavaScript('window.fieldError||null',lambda value:self.status.setText('三维载入失败：'+value) if isinstance(value,str) and value else None)

    def closeEvent(self,event):
        if not self.closed:
            self.closed=True;self.ready=False;self.poll.stop();self.web.stop();self.web.deleteLater()
        super().closeEvent(event)
