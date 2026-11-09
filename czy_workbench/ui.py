"""Unified navigation, geometry editing and real external-engine execution."""
from __future__ import annotations

from dataclasses import asdict
import copy
import json
import math
import os
import signal
import shutil
from pathlib import Path
import sys
import traceback
import uuid

from PySide6.QtCore import (QAbstractTableModel, QModelIndex, QObject, QProcess,
                            QProcessEnvironment, QRunnable, QSortFilterProxyModel,
                            QThreadPool, Qt, QTimer, QUrl, Signal, Slot)
from PySide6.QtGui import QAction, QColor, QDesktopServices, QPalette, QTextCursor
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QComboBox, QDialog,
    QDialogButtonBox, QDoubleSpinBox, QFileDialog, QFormLayout, QFrame, QGridLayout,
    QGroupBox, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QListWidget, QMenu,
    QMessageBox, QPlainTextEdit, QPushButton, QScrollArea, QSpinBox, QSplitter,
    QStackedWidget, QTableView, QTableWidget, QTableWidgetItem, QTextBrowser,
    QTreeWidget, QTreeWidgetItem, QVBoxLayout, QWidget, QLayout, QSizePolicy, QToolBar)

from . import __version__
from . import core
from .molecular_bonds import table_order


class Reply(QObject):
    done = Signal(object, object)


class Worker(QRunnable):
    def __init__(self, function):
        super().__init__()
        self.function = function
        self.reply = Reply()

    def run(self):
        try:
            value, error = self.function(), None
        except Exception as exception:
            value, error = None, str(exception)
        # QApplication can destroy the reply while a backend probe finishes.
        from shiboken6 import isValid
        if not isValid(self.reply):
            return
        try:
            self.reply.done.emit(value, error)
        except RuntimeError:
            if isValid(self.reply):
                raise


def button(label, handler, layout=None):
    item = QPushButton(label)
    item.clicked.connect(handler)
    if layout is not None:
        layout.addWidget(item)
    return item


def heading(layout, title, text=""):
    label = QLabel(title)
    label.setObjectName("WorkbenchHeading")
    layout.addWidget(label)
    if text:
        note = QLabel(text)
        note.setWordWrap(True)
        layout.addWidget(note)


def file_field(parent, title, pattern="所有文件 (*)", directory=False, *, save=False):
    row = QWidget()
    layout = QHBoxLayout(row)
    layout.setContentsMargins(0, 0, 0, 0)
    field = QLineEdit()
    layout.addWidget(field, 1)
    def browse():
        if directory:
            name = QFileDialog.getExistingDirectory(parent, title, field.text())
        elif save:
            name, _ = QFileDialog.getSaveFileName(parent, title, field.text(), pattern)
        else:
            name, _ = QFileDialog.getOpenFileName(parent, title, field.text(), pattern)
        if name:
            field.setText(name)
    button("选择…", browse, layout)
    return row, field


class RunController(QObject):
    changed = Signal()
    output = Signal(str)

    def __init__(self, window):
        super().__init__(window)
        self.window = window
        self.process = QProcess(self)
        self.process.setProcessChannelMode(QProcess.MergedChannels)
        self.process.readyReadStandardOutput.connect(self.read_output)
        self.process.finished.connect(self.finished)
        self.process.errorOccurred.connect(self.error)
        self.record = None
        self.records = []
        self.step = 0
        self.cancelled = False
        self.log = None
        self.process_group = None
        self.generation = 0
        self.cancel_pid = None
        from .execution import ProjectLock
        self.project_lock = ProjectLock()
        self.process.started.connect(self.process_started)

    def process_started(self):
        from .recovery import process_identity
        if self.record:
            self.record['process_identity']=process_identity(int(self.process.processId()))
            core.atomic_json(Path(self.record['directory'])/'run.json',self.record)
            command=(self.record.get('steps') or [self.record])[self.step]
            if command.get('stdin'):self.process.write(command['stdin'].encode())
            self.process.closeWriteChannel()
            timeout=command.get('timeout_seconds',self.record.get('timeout_seconds',0))
            if timeout:
                generation,pid=self.generation,int(self.process.processId())
                QTimer.singleShot(int(timeout*1000),lambda:self.timeout_step(generation,pid))

    def timeout_step(self,generation,pid):
        if generation==self.generation and self.record and int(self.process.processId())==pid and self.process.state()!=QProcess.NotRunning:
            self.record['timeout']=True;self.stop()

    def busy(self):
        return self.record is not None

    def start(self, record):
        if self.busy() or self.window.runner.is_running():
            raise ValueError("已有计算运行中，请等待完成或停止当前任务")
        from .schema import validate_for_execution
        validate_for_execution(record)
        directory=Path(record['directory']);project=directory.parent.parent if directory.parent.name=='workbench_runs' else directory
        if not self.project_lock.acquire(project):raise ValueError('当前项目已有本地执行器持锁')
        self.generation += 1
        self.record = record
        self.records.append(record)
        self.cancelled = False
        self.cancel_pid = None
        self.step = 0
        try:
            self.log = (Path(record["directory"])/"execution.log").open("a", encoding="utf-8")
            self.next_step()
        except BaseException:
            self.record=None;self.project_lock.release();raise

    def next_step(self):
        steps = self.record.get("steps") or [{"program": self.record["program"], "arguments": self.record["arguments"]}]
        command = steps[self.step]
        core.record_tool(self.record,command["program"])
        self.record.update(status="running", step=self.step+1, steps_total=len(steps))
        core.atomic_json(Path(self.record["directory"])/"run.json", self.record)
        from .recovery import begin_step
        try:
            from .outputs import begin
            contract=dict(command)
            if self.step==len(steps)-1 and self.record.get('expected_outputs'):
                from .outputs import declared
                derived=declared(contract,command.get('cwd') or self.record['directory'])
                produced={v['path'] for step in self.record.get('completed_steps',[]) for v in step.get('output_validation',{}).get('artifacts',[])}
                extra=[dict(v,fresh=False) if v.get('path') in produced else dict(v) for v in self.record['expected_outputs'] if v.get('path',v.get('glob')) not in {i.get('path',i.get('glob')) for i in derived}]
                contract['expected_outputs']=derived+extra
            self.step_output_state=begin(contract,command.get('cwd') or self.record['directory'])
            begin_step(self.record,command,command.get('cwd') or self.record['directory'])
        except (OSError,ValueError) as exc:
            self.record.setdefault('execution_errors',[]).append({'stage':'step_preflight','message':str(exc),'spec':command});self.output.emit(str(exc));self.complete(-1);return
        self.process.setWorkingDirectory(command.get('cwd') or self.record["directory"])
        environment = core.environment(command["program"], self.record["threads"], self.record["directory"])
        environment.update(command.get("environment",{}))
        qenv = QProcessEnvironment()
        for key, value in environment.items():
            qenv.insert(key, value)
        self.process.setProcessEnvironment(qenv)
        self.output.emit("\n执行："+json.dumps([command["program"], *command["arguments"]], ensure_ascii=False)+"\n")
        setsid = shutil.which('setsid') if sys.platform.startswith('linux') else None
        self.process_group = bool(setsid)
        if setsid:
            self.process.start(setsid, [command["program"], *command["arguments"]])
        else:
            self.process.start(command["program"], command["arguments"])
        self.changed.emit()

    def read_output(self):
        text = bytes(self.process.readAllStandardOutput()).decode("utf-8", errors="replace")
        if self.log:
            self.log.write(text)
            self.log.flush()
        self.output.emit(text)

    def error(self, value):
        if value == QProcess.FailedToStart and self.record:
            self.record.setdefault('execution_errors',[]).append({'stage':'start','message':self.process.errorString()})
            self.output.emit(self.process.errorString()+"\n")
            self.complete(-1)

    def finished(self, code, status):
        if self.record and self.process_group and (self.cancelled or code!=0 or status==QProcess.CrashExit):
            pid=self.record.get('process_identity',{}).get('pid')
            if pid:
                try:os.killpg(pid,signal.SIGKILL)
                except ProcessLookupError:pass
        if status == QProcess.CrashExit and code == 0: code = -1
        self.read_output()
        if not self.record:
            return
        steps = self.record.get("steps", [])
        from .outputs import finish
        check=finish(self.step_output_state) if code==0 and not self.cancelled else {'status':'not_checked','errors':[]}
        self.record.setdefault('completed_steps',[]).append(dict(step=self.step,returncode=code,spec=(steps or [self.record])[self.step] if steps else {k:self.record[k] for k in ('program','arguments')},output_validation=check))
        core.atomic_json(Path(self.record['directory'])/'run.json',self.record)
        if check['status']=='failed':
            self.output.emit('步骤输出检查失败：'+'; '.join(check['errors'])+'\n');self.complete(code);return
        if code == 0 and not self.cancelled and self.step+1 < len(steps):
            self.step += 1
            self.next_step()
        else:
            self.complete(code)

    def complete(self, code):
        if not self.record:
            return
        if self.cancelled and self.process_group and self.cancel_pid:
            try: os.killpg(self.cancel_pid, signal.SIGKILL)
            except ProcessLookupError: pass
        if self.log:
            self.log.close()
            self.log = None
        try:
            final = core.finish_record(self.record, code, self.cancelled)
        except Exception as exc:
            final = dict(self.record, status='recording_failed', recording_error=str(exc), scientifically_validated=False)
            self.output.emit("记录失败；保留日志与输出，请人工核查：" + str(exc) + "\n")
        self.records[-1] = final
        self.record = None
        self.project_lock.release()
        self.output.emit("\n任务状态："+final["status"]+"；结果目录："+final["directory"]+"\n")
        self.changed.emit()

    def stop(self):
        if self.record:
            self.cancelled = True
            pid, generation = int(self.process.processId()), self.generation
            self.cancel_pid = pid
            try:
                if self.process_group and pid: os.killpg(pid, signal.SIGTERM)
                else: self.process.terminate()
            except ProcessLookupError:
                pass
            QTimer.singleShot(3000, lambda:self.kill_if_needed(pid, generation))

    def kill_if_needed(self, pid=None, generation=None):
        if generation is not None and generation != self.generation: return
        if self.cancelled and self.process.state() != QProcess.NotRunning:
            try:
                if self.process_group and pid: os.killpg(pid, signal.SIGKILL)
                else: self.process.kill()
            except ProcessLookupError:
                pass


class AtomModel(QAbstractTableModel):
    headers = ["QM", "序号", "原子名", "元素", "链", "残基", "残基号", "X / Å", "Y / Å", "Z / Å"]
    attributes = ["qm", "index", "name", "element", "chain", "residue", "resid", "x", "y", "z"]
    geometryChanged = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.atoms = []
        self.coordinate_editor = None
        self.coordinate_draft = {}
        self.coordinate_draft_hint = '未应用的坐标；检查后应用，或取消修改。'

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.atoms)

    def columnCount(self, parent=QModelIndex()):
        return len(self.headers)

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if role == Qt.DisplayRole:
            return self.headers[section] if orientation == Qt.Horizontal else section+1

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid():
            return None
        atom = self.atoms[index.row()]
        if index.column() == 0:
            if role == Qt.CheckStateRole:
                return Qt.Checked if atom.qm else Qt.Unchecked
            return None
        pending = (index.row(), index.column()) in self.coordinate_draft
        if pending and role == Qt.ForegroundRole:
            return QColor('#a45b12')
        if pending and role == Qt.ToolTipRole:
            return self.coordinate_draft_hint
        value = self.coordinate_draft.get((index.row(), index.column()), getattr(atom, self.attributes[index.column()]))
        if role in (Qt.DisplayRole, Qt.EditRole):
            if isinstance(value, float):
                return repr(value) if role == Qt.EditRole else f"{value:.5f}"
            return str(value)

    def flags(self, index):
        flags = Qt.ItemIsEnabled | Qt.ItemIsSelectable
        if index.column() == 0:
            flags |= Qt.ItemIsUserCheckable
        elif index.column() >= 7:
            flags |= Qt.ItemIsEditable
        return flags

    def setData(self, index, value, role=Qt.EditRole):
        if (not index.isValid() or index.model() != self or not 0 <= index.row() < len(self.atoms)
                or not 0 <= index.column() < len(self.headers)):
            return False
        atom = self.atoms[index.row()]
        if index.column() == 0 and role == Qt.CheckStateRole:
            atom.qm = value == Qt.Checked or value == Qt.Checked.value
        elif index.column() >= 7 and role == Qt.EditRole:
            try:
                if isinstance(value, bool):
                    return False
                number = float(value)
                if not math.isfinite(number) or abs(number) > 9999:
                    return False
            except (ValueError, TypeError):
                return False
            if self.coordinate_editor is not None:
                return self.coordinate_editor(index.row(), index.column(), number)
            setattr(atom, self.attributes[index.column()], number)
        else:
            return False
        self.dataChanged.emit(index, index)
        self.geometryChanged.emit()
        return True

    def replace(self, atoms):
        self.beginResetModel()
        self.coordinate_draft.clear()
        self.atoms = atoms
        self.endResetModel()
        self.geometryChanged.emit()


class PickBridge(QObject):
    picked = Signal(int)
    selected = Signal(int, bool)
    geometryProposed = Signal(int, str)
    buildProposed = Signal(str)
    geometrySiteSelected = Signal(int,int,str)
    selectionProposed = Signal(str)

    @Slot(int)
    def atomPicked(self, index):
        self.picked.emit(index)

    @Slot(int, bool)
    def selectAtom(self, index, additive):
        self.selected.emit(index, additive)

    @Slot(int,str)
    def proposeGeometry(self,index,payload):
        self.geometryProposed.emit(index,payload)

    @Slot(str)
    def proposeBuild(self,payload):
        self.buildProposed.emit(payload)

    @Slot(int,int,str)
    def selectGeometrySite(self,index,site,stamp):
        self.geometrySiteSelected.emit(index,site,stamp)

    @Slot(str)
    def proposeSelection(self,payload):
        self.selectionProposed.emit(payload)


class StructurePage(QWidget):
    def __init__(self, workbench):
        super().__init__()
        self.workbench = workbench
        self.source = None
        self.molblock = None
        self.chemical_graph = None
        self._document_token = 0
        self._view_token = 0
        self._fit_next_render = True
        self._measurement_order = []
        layout = QVBoxLayout(self)
        heading(layout, "结构工作台", "三维查看、坐标编辑、几何测量、小分子构建及原子选择；另存为新文件并保留来源。")
        self.toolbar = QToolBar()
        self.toolbar.setToolButtonStyle(Qt.ToolButtonTextOnly)
        self.toolbar.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        self.toolbar.setStyleSheet('QToolButton#qt_toolbar_ext_button { padding: 2px; min-width: 20px; }')
        for label, handler in [("打开结构…", self.open_file),
                ("读取当前项目 PDB", lambda: self.load(workbench.window.pdb_input.text())),
                ("刷新三维视图", self.render), ("另存结构…", self.save)]:
            action = self.toolbar.addAction(label)
            action.triggered.connect(lambda _=False, fn=handler: fn())
        self.style = QComboBox()
        self.style.addItems(["蛋白卡通＋配体球棍", "球棍", "空间填充"])
        self.style.currentIndexChanged.connect(self.render)
        self.toolbar.addWidget(self.style)
        layout.addWidget(self.toolbar)
        split = QSplitter(Qt.Horizontal)
        self.splitter = split
        split.setChildrenCollapsible(False)
        layout.addWidget(split, 1)
        left = QWidget()
        self.atom_panel = left
        left.setMinimumWidth(280)
        controls = QVBoxLayout(left)
        self.filter = QLineEdit()
        self.filter.setPlaceholderText("筛选原子名、元素、链、残基或残基号")
        controls.addWidget(self.filter)
        self.model = AtomModel(self)
        self.proxy = QSortFilterProxyModel(self)
        self.proxy.setSourceModel(self.model)
        self.proxy.setFilterKeyColumn(-1)
        self.proxy.setFilterCaseSensitivity(Qt.CaseInsensitive)
        self.filter.textChanged.connect(self.proxy.setFilterFixedString)
        self.table = QTableView()
        self.table.setModel(self.proxy)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.table.setMinimumHeight(120)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        controls.addWidget(self.table, 1)
        self.qm_toolbar = QToolBar()
        self.qm_toolbar.setToolButtonStyle(Qt.ToolButtonTextOnly)
        self.qm_toolbar.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        self.qm_toolbar.setStyleSheet('QToolButton#qt_toolbar_ext_button { padding: 2px; min-width: 20px; }')
        for label, handler in [("选中行加入 QM", lambda: self.mark(True)),
                ("移出 QM", lambda: self.mark(False)), ("导出 QM 索引…", self.save_qm)]:
            action = self.qm_toolbar.addAction(label)
            action.triggered.connect(lambda _=False, fn=handler: fn())
        controls.addWidget(self.qm_toolbar)
        self.measurement = QLabel("选择 2 行测距离，选择 3 行测角度。坐标单位：Å。")
        self.measurement.setWordWrap(True)
        controls.addWidget(self.measurement)
        self.table.selectionModel().selectionChanged.connect(self.measure)
        split.addWidget(left)
        self.web = None
        try:
            from PySide6.QtWebEngineWidgets import QWebEngineView
            from PySide6.QtWebChannel import QWebChannel
            self.web = QWebEngineView()
            self.web.setMinimumHeight(220)
            self.bridge = PickBridge(self)
            self.bridge.picked.connect(self.pick)
            self.bridge.selected.connect(self.pick)
            channel = QWebChannel(self.web.page())
            channel.registerObject("selectionBridge", self.bridge)
            self.web.page().setWebChannel(channel)
            self.channel = channel
            asset = core.ROOT / "czy_viewer_assets/ngl.js"
            html = '''<!doctype html><html><head><meta charset="utf-8"><style>html,body,#viewport{width:100%;height:100%;margin:0;background:#edf2f7}#status{position:absolute;top:8px;left:10px;font:13px sans-serif;color:#18324d;pointer-events:none}</style>
            <script src="qrc:///qtwebchannel/qwebchannel.js"></script><script src="''' + QUrl.fromLocalFile(str(asset)).toString() + '''"></script></head><body><div id="viewport"></div><div id="status">打开结构后显示三维模型；单击原子定位表格。</div><script>
            const stage=new NGL.Stage('viewport',{backgroundColor:'#edf2f7'});let bridge=null;window.loaded=false;let loadGeneration=0;window.renderedAtoms=0;window.modelComponent=null;
            new QWebChannel(qt.webChannelTransport,c=>bridge=c.objects.selectionBridge);
            window.addEventListener('resize',()=>stage.handleResize());
            stage.signals.clicked.add(p=>{if(window.cropPreview||window.builderMode===9)return;const name=p&&p.object&&p.object.name,port=typeof name==='string'&&name.match(/^geometry-site:([0-9]+):([0-9]+)$/);if(port&&bridge){bridge.selectGeometrySite(Number(port[1]),Number(port[2]),window.documentStamp);return;}if(window.builderMode>=2&&window.builderMode<=6){window.builderPick(p);return;}if(p&&p.atom&&bridge)bridge.selectAtom(p.atom.index+1,stage.mouseObserver.ctrlKey||stage.mouseObserver.metaKey)});
            window.fitModel=()=>{const c=window.cropPreview&&window.cropPreview.component||window.modelComponent;if(c)c.autoView(0);};
            window.highlightAtoms=ids=>{window.selectedAtomIndices=ids.slice();const c=window.modelComponent;if(!c)return;for(const r of c.reprList.slice()){if(r.name==='selection')c.removeRepresentation(r);}if(ids.length)c.addRepresentation('ball+stick',{name:'selection',sele:'@'+ids.map(i=>i-1).join(','),color:'#e69519',radiusScale:1.2});};
            window.molecularLinks=[];window.molecularLinksComponent=null;window.renderedMolecularLinks=[];
            window.geometryPorts=[];window.renderedGeometryPorts=[];
            window.updateMolecularLinks=()=>{
                if(window.molecularLinksComponent){stage.removeComponent(window.molecularLinksComponent);window.molecularLinksComponent=null;}
                window.renderedMolecularLinks=[];
                window.renderedGeometryPorts=[];
                const c=window.modelComponent;if(!c||(!window.molecularLinks.length&&!window.geometryPorts.length))return;
                const shape=new NGL.Shape('molecular-links');
                for(const link of window.molecularLinks){
                    const a=c.structure.getAtomProxy(link.a-1),b=c.structure.getAtomProxy(link.b-1);
                    const from=[a.x,a.y,a.z],to=[b.x,b.y,b.z],delta=to.map((v,i)=>v-from[i]);
                    const length=Math.hypot(...delta);if(length<1e-8)continue;
                    const start=from.map((v,i)=>v+delta[i]*.18),end=to.map((v,i)=>v-delta[i]*.22);
                    const name='molecular-link:'+link.a+':'+link.b;
                    if(link.kind==='dative')shape.addArrow(start,end,[.16,.48,.64],.09,name);
                    else{for(let i=0;i<6;i++){const p=start.map((v,k)=>v+(end[k]-v)*i/6),q=start.map((v,k)=>v+(end[k]-v)*(i+.5)/6);shape.addCylinder(p,q,[.55,.46,.56],.045,name);}}
                    window.renderedMolecularLinks.push({a:link.a,b:link.b,kind:link.kind,from:start,to:end});
                }
                for(const port of window.geometryPorts){
                    const a=c.structure.getAtomProxy(port.atom-1),from=[a.x,a.y,a.z];
                    const position=from.map((v,i)=>v+port.direction[i]*port.length),name='geometry-site:'+port.atom+':'+port.site;
                    shape.addCylinder(from,position,[.48,.65,.68],.025,name);
                    shape.addSphere(position,[.32,.70,.73],.17,name);
                    shape.addText(position,[.12,.27,.3],.35,String(port.site+1));
                    window.renderedGeometryPorts.push({...port,position,name});
                }
                window.molecularLinksComponent=stage.addComponentFromObject(shape);
                window.molecularLinksComponent.addRepresentation('buffer');
            };
            ''' + Path(__file__).with_name('molecular_viewer_edit.js').read_text(encoding='utf-8') + '''
            window.clearModel=(stamp,documentToken)=>{window.stopCropPreview();window.normalModePreview=null;window.cancelRectangleSelection();window.cancelAtomDrag();window.documentToken=documentToken;loadGeneration++;stage.removeAllComponents();window.modelComponent=null;window.molecularLinksComponent=null;window.molecularLinks=[];window.renderedMolecularLinks=[];window.geometryPorts=[];window.renderedGeometryPorts=[];window.atomIds=[];window.frozenIndices=[];window.documentStamp=stamp;window.renderedAtoms=0;window.loaded=false;document.getElementById('status').textContent='点击“新建分子”开始绘制，或打开结构文件。';};
            window.loadModel=async function(text,style,qm,ext,preserve,selected,viewToken,frozen,atomIds,documentStamp,links,ports,documentToken){window.stopCropPreview();window.normalModePreview=null;window.cancelRectangleSelection();window.cancelAtomDrag();const generation=++loadGeneration;window.loaded=false;
            let c;try{c=await stage.loadFile(new Blob([text],{type:'text/plain'}),{ext:ext||'pdb'});}
            catch(error){if(generation===loadGeneration){document.getElementById('status').textContent=String(error);window.renderedAtoms=0;}return 0;}
            if(generation!==loadGeneration){stage.removeComponent(c);return 0;}
            const orientation=preserve&&window.modelComponent&&window.modelToken===viewToken?stage.viewerControls.getOrientation().clone():null;
            for(const previous of stage.compList.slice()){if(previous!==c)stage.removeComponent(previous);}
            if(style===0){c.addRepresentation('cartoon',{sele:'protein',color:'chainname'});c.addRepresentation('ball+stick',{sele:'not protein and not water',color:'element'});c.addRepresentation('line',{sele:'protein',opacity:0.3});}
            else c.addRepresentation(style===1?'ball+stick':'spacefill',{color:'element'});
            if(qm.length)c.addRepresentation('ball+stick',{sele:'@'+qm.map(i=>i-1).join(','),color:'#d437a5',radiusScale:1.4});
            window.modelComponent=c;window.molecularLinksComponent=null;window.molecularLinks=links||[];window.geometryPorts=ports||[];window.updateMolecularLinks();window.modelToken=viewToken;window.frozenIndices=frozen||[];window.atomIds=atomIds||[];window.documentStamp=documentStamp;window.documentToken=documentToken;if(frozen&&frozen.length)c.addRepresentation('ball+stick',{name:'frozen',sele:'@'+frozen.map(i=>i-1).join(','),color:'#3376af',radiusScale:1.3});if(orientation)stage.viewerControls.orient(orientation);else if(window.geometryPorts.length)stage.autoView(0);else c.autoView(0);window.highlightAtoms(selected||[]);window.renderedAtoms=c.structure.atomCount;window.loaded=true;document.getElementById('status').textContent=c.structure.atomCount+' atoms · QM '+qm.length;stage.handleResize();return c.structure.atomCount;};
            </script></body></html>'''
            self.web.loadFinished.connect(lambda ok: self.render() if ok else None)
            self.web.setHtml(html, QUrl.fromLocalFile(str(core.ROOT)+"/"))
            split.addWidget(self.web)
        except ImportError:
            split.addWidget(QLabel("Qt WebEngine 未安装；仍可使用原子表和外部可视化工具。"))
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        split.setSizes([360, 1000])
        group = QGroupBox("小分子构建与外部工具")
        form = QFormLayout(group)
        self.smiles = QLineEdit()
        self.smiles.setPlaceholderText("输入明确的 SMILES；有手性时保留 @ / @@")
        form.addRow("SMILES", self.smiles)
        tools = QToolBar()
        tools.setToolButtonStyle(Qt.ToolButtonTextOnly)
        tools.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        tools.setStyleSheet('QToolButton#qt_toolbar_ext_button { padding: 2px; min-width: 20px; }')
        for label, handler in [("从 SMILES 生成三维结构", self.build_molecule),
                ("编辑原子 / 化学键…", self.edit_graph), ("优化小分子几何", self.optimize),
                ("用 Avogadro 打开", lambda: self.external("avogadro")),
                ("用 PyMOL 打开", lambda: self.external("pymol")), ("PyMOL 出图…", self.render_pymol)]:
            action = tools.addAction(label)
            action.triggered.connect(lambda _=False, fn=handler: fn())
        form.addRow(tools)
        layout.addWidget(group)
        self.summary = QLabel("尚未载入结构")
        self.summary.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        layout.addWidget(self.summary)
        self.model.geometryChanged.connect(self.update_summary)
        self.model.geometryChanged.connect(self.measure)
        self.render_timer = QTimer(self)
        self.render_timer.setSingleShot(True)
        self.render_timer.timeout.connect(self.render)
        self.model.geometryChanged.connect(lambda:self.render_timer.start(120))
        from .desktop import StructureHistory
        self.history = StructureHistory(self)

    def open_file(self):
        name, _ = QFileDialog.getOpenFileName(self, "打开结构", "", "结构 (*.pdb *.gro *.xyz *.sdf *.mol *.mol2)")
        if name:
            self.load(name)

    def load(self, name):
        if not name or not Path(name).is_file():
            self.workbench.notice("请选择存在的结构文件")
            return False
        path = Path(name).resolve()
        if path.suffix.lower() not in {'.pdb', '.gro', '.xyz', '.sdf', '.mol', '.mol2'}:
            self.workbench.notice('不支持的结构格式')
            return False
        if not self.history.confirm_replace():
            return False
        self._document_token += 1
        self._view_token += 1
        token = self._document_token
        if path.suffix.lower() in {".sdf", ".mol", ".mol2"}:
            signature = self.history.signature(self.history.capture())
            def received(result):
                if token != self._document_token:
                    return
                if signature != self.history.signature(self.history.capture()):
                    self.workbench.notice('读取期间结构已修改，已保留当前编辑；请重新打开文件')
                    return
                self.accept_molecule(result, path, reset_history=True)
                self.remember_source(path)
            self.workbench.async_call(lambda: core.chemical_request("load", path=str(path)),
                                      received)
        else:
            try:
                atoms = core.load_simple_atoms(path)
                self.source, self.molblock = path, None
                self.chemical_graph = None
                self.smiles.clear()
                self._fit_next_render = True
                self._measurement_order = []
                self.model.replace(atoms)
                self.history.reset()
                self.render()
                self.remember_source(path)
            except Exception as error:
                self.workbench.notice(str(error))
                return False
        return True

    def remember_source(self, path):
        if hasattr(self.workbench, 'desktop'):
            self.workbench.desktop.remember(path)

    def accept_molecule(self, result, source=None, reset_history=False):
        self.source = source
        self.chemical_graph = result
        self.molblock = result["molblock"]
        self.smiles.setText(result["smiles"])
        if reset_history:
            self._fit_next_render = True
            self._measurement_order = []
        self.model.replace([core.Atom(**a) for a in result["atoms"]])
        if reset_history:
            self.history.reset()
        self.render()
        details = ""
        if result.get("optimization_method"):
            details += f" · {result['optimization_method']} "+('已收敛' if result['optimization_returncode']==0 else '未收敛')
        stereo=['CIP: '+', '.join(str(c['atom'])+' '+c['CIP'] for c in result.get('stereocenters',[]))]
        if result.get('double_bond_stereo'):
            stereo.append('E/Z: '+', '.join(str(b['a'])+'–'+str(b['b'])+' '+b['CIP'] for b in result['double_bond_stereo']))
        self.summary.setToolTip('\n'.join(stereo) if result.get('stereocenters') or result.get('double_bond_stereo') else '')
        self.summary.setText(self.summary.text()+details)

    def build_molecule(self):
        if not self.smiles.text().strip():
            self.workbench.notice("请先输入 SMILES")
            return
        text = self.smiles.text().strip()
        if not self.history.confirm_replace():
            return
        self._document_token += 1
        self._view_token += 1
        token = self._document_token
        signature = self.history.signature(self.history.capture())
        def received(result):
            if token == self._document_token and signature == self.history.signature(self.history.capture()):
                self.accept_molecule(result, reset_history=True)
                # A generated molecule has not yet been saved to a file.
                self.history.saved_geometry = None
        self.workbench.async_call(lambda: core.chemical_request("from_smiles", smiles=text), received)

    def edit_graph(self):
        if not self.model.atoms or len(self.model.atoms)>300:
            self.workbench.notice('原子与化学键编辑接受 1–300 个原子；请先载入或构建小分子')
            return
        graph=self.chemical_graph or {}
        dialog = QDialog(self)
        dialog.setWindowTitle('小分子原子与化学键编辑')
        dialog.resize(950,700)
        layout = QVBoxLayout(dialog)
        note = QLabel('编号从 1 开始。键类型：1、2、3、1.5；-> 为原子 1（供体）到原子 2（受体）的配位键；zero 为零阶连接。核素、自由基和显式氢标记保留。修改后请核对几何、电子态及所选方法的参数。')
        note.setWordWrap(True); layout.addWidget(note)
        tables = QSplitter(Qt.Horizontal)
        atoms = QTableWidget(len(self.model.atoms),5)
        atoms.setHorizontalHeaderLabels(['元素','形式电荷','X / Å','Y / Å','Z / Å'])
        charges = graph.get('formal_charges',[])
        identities=graph.get('atom_ids',[])
        for i,a in enumerate(self.model.atoms):
            for j,value in enumerate([a.element,charges[i] if i<len(charges) else 0,a.x,a.y,a.z]):
                atoms.setItem(i,j,QTableWidgetItem(str(value)))
            if i<len(identities):atoms.item(i,0).setData(Qt.UserRole,identities[i])
            properties=graph.get('atom_properties',[])
            if i<len(properties):atoms.item(i,0).setData(int(Qt.UserRole)+1,properties[i])
        bonds = QTableWidget(0,3)
        bonds.setHorizontalHeaderLabels(['原子 1','原子 2','键级'])
        for bond in graph.get('bonds',[]):
            i=bonds.rowCount();bonds.insertRow(i)
            for j,value in enumerate([bond['a'],bond['b'],table_order(bond)]):bonds.setItem(i,j,QTableWidgetItem(str(value)))
        tables.addWidget(atoms);tables.addWidget(bonds);layout.addWidget(tables,1)
        row = QHBoxLayout()
        def add_atom():
            i=atoms.rowCount();atoms.insertRow(i)
            for j,v in enumerate(['C','0','0','0','0']):atoms.setItem(i,j,QTableWidgetItem(v))
        def delete_atom():
            i=atoms.currentRow()
            if i<0:return
            n=i+1
            for b in reversed(range(bonds.rowCount())):
                try: ends=[int(bonds.item(b,k).text()) for k in (0,1)]
                except (ValueError,AttributeError): bonds.removeRow(b);continue
                if n in ends:bonds.removeRow(b)
                else:
                    for k,value in enumerate(ends):bonds.item(b,k).setText(str(value-1 if value>n else value))
            atoms.removeRow(i)
        def add_bond():
            i=bonds.rowCount();bonds.insertRow(i)
            for j,v in enumerate(['1','2','1']):bonds.setItem(i,j,QTableWidgetItem(v))
        button('增加原子',add_atom,row);button('删除当前原子',delete_atom,row)
        button('增加键',add_bond,row);button('删除当前键',lambda:bonds.removeRow(bonds.currentRow()) if bonds.currentRow()>=0 else None,row)
        layout.addLayout(row)
        hydrogens=QCheckBox('按化学价补充氢原子');layout.addWidget(hydrogens)
        result_buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel)
        result_buttons.accepted.connect(dialog.accept);result_buttons.rejected.connect(dialog.reject);layout.addWidget(result_buttons)
        if not dialog.exec():return
        try:
            atom_values=[]
            for i in range(atoms.rowCount()):
                values=[atoms.item(i,j).text().strip() for j in range(5)]
                xyz=[float(v) for v in values[2:]]
                if not all(math.isfinite(v) for v in xyz):raise ValueError('坐标必须是有限数值')
                atom_values.append(dict(element=values[0],charge=int(values[1]),x=xyz[0],y=xyz[1],z=xyz[2],
                    atom_id=atoms.item(i,0).data(Qt.UserRole) or uuid.uuid4().hex,
                    properties=atoms.item(i,0).data(int(Qt.UserRole)+1) or {}))
            bond_values=[dict(a=int(bonds.item(i,0).text()),b=int(bonds.item(i,1).text()),order=bonds.item(i,2).text().strip()) for i in range(bonds.rowCount())]
            add_hydrogens=hydrogens.isChecked()
            token = self._document_token
            signature = self.history.signature(self.history.capture())
            source = self.source
            def received(result):
                if token == self._document_token and signature == self.history.signature(self.history.capture()):
                    studio=getattr(self.workbench,'molecular_workspace',None)
                    if studio:studio.commit(result)
                    else:self.accept_molecule(result, source)
                else:
                    self.workbench.notice('建模期间结构已修改，已保留当前编辑；请重新操作')
            self.workbench.async_call(lambda:core.chemical_request('edit_graph',atoms=atom_values,bonds=bond_values,add_hydrogens=add_hydrogens),received)
        except (ValueError,AttributeError) as error:self.workbench.notice('请核对表格：'+str(error))

    def optimize(self):
        studio=getattr(self.workbench,'molecular_workspace',None)
        if studio is not None:
            studio.tabs.setCurrentIndex(1)
            studio.start_model_job('model_optimize')
            return
        if not self.molblock:
            self.workbench.notice("请先载入带化学连接关系的 SDF/MOL2，或从 SMILES 构建小分子")
            return
        coordinates = [[a.x, a.y, a.z] for a in self.model.atoms]
        source, molblock = self.source, self.molblock
        signature = self.history.signature(self.history.capture())
        token = self._document_token
        marks = [a.qm for a in self.model.atoms]
        def received(result):
            if token != self._document_token or signature != self.history.signature(self.history.capture()):
                self.workbench.notice('优化期间结构已修改，已保留当前编辑；请重新优化')
                return
            if not result.get('optimization',{}).get('converged'):
                self.workbench.notice('优化未收敛，未采用末态坐标；请增加步数或检查起始结构')
                return
            if len(result['atoms']) == len(marks):
                for atom, marked in zip(result['atoms'], marks):
                    atom['qm'] = marked
            self.accept_molecule(result, source)
        self.workbench.async_call(lambda: core.chemical_request("optimize", molblock=molblock,
                                                              coordinates=coordinates), received)

    def selected_rows(self):
        return sorted({self.proxy.mapToSource(i).row() for i in self.table.selectionModel().selectedRows()})

    def mark(self, value):
        for row in self.selected_rows():
            self.model.atoms[row].qm = value
        if self.model.atoms:
            self.model.dataChanged.emit(self.model.index(0, 0), self.model.index(len(self.model.atoms)-1, 0))
        self.update_summary()
        self.model.geometryChanged.emit()
        self.render()

    def update_summary(self):
        self.summary.setText(f"{self.source.name if self.source else '未命名分子'} · {len(self.model.atoms)} 原子 · QM {sum(a.qm for a in self.model.atoms)}")
        self.summary.setToolTip(str(self.source or '未命名分子')+'\n原子索引按当前文件顺序。')

    def pick(self, index, additive=False):
        if not 1 <= index <= len(self.model.atoms):
            return
        model_index = self.proxy.mapFromSource(self.model.index(index-1, 0))
        if not model_index.isValid():
            self.filter.clear()
            model_index = self.proxy.mapFromSource(self.model.index(index-1, 0))
        if additive:
            from PySide6.QtCore import QItemSelectionModel
            self.table.selectionModel().select(model_index, QItemSelectionModel.Toggle | QItemSelectionModel.Rows)
        else:
            self.table.selectRow(model_index.row())
        self.table.scrollTo(model_index)

    def measure(self, *args):
        rows = self.selected_rows()
        self._measurement_order = [r for r in self._measurement_order if r in rows]
        self._measurement_order.extend(r for r in rows if r not in self._measurement_order)
        rows = self._measurement_order
        xyz = [(self.model.atoms[i].x, self.model.atoms[i].y, self.model.atoms[i].z) for i in rows]
        if len(rows) == 2:
            value = math.dist(*xyz)
            self.measurement.setText(f"原子 {rows[0]+1}—{rows[1]+1}：{value:.5f} Å")
        elif len(rows) == 3:
            a = [xyz[0][i]-xyz[1][i] for i in range(3)]
            b = [xyz[2][i]-xyz[1][i] for i in range(3)]
            norm = math.sqrt(sum(v*v for v in a)*sum(v*v for v in b))
            if norm:
                angle = math.degrees(math.acos(max(-1, min(1, sum(x*y for x,y in zip(a,b))/norm))))
                self.measurement.setText(f"原子 {rows[0]+1}—{rows[1]+1}—{rows[2]+1}：{angle:.4f}°")
            else:
                self.measurement.setText('所选原子重合，角度未定义')
        elif len(rows) == 4:
            from .desktop import dihedral_degrees
            try:
                value = dihedral_degrees(xyz)
                self.measurement.setText('原子 '+'—'.join(str(r+1) for r in rows)+f'：{value:.4f}°（二面角）')
            except ValueError as error:
                self.measurement.setText(str(error))
        else:
            self.measurement.setText('按选择顺序：2 个原子测距离，3 个测角度，4 个测二面角；Ctrl+单击追加选择。')
        if self.web:
            self.web.page().runJavaScript('window.highlightAtoms&&window.highlightAtoms('+json.dumps([r+1 for r in rows])+')')

    def fit_view(self):
        studio=getattr(self.workbench,'molecular_workspace',None)
        if studio and studio.view_tabs.currentIndex()==1:
            studio.canvas.fit_molecule();return
        if self.web:
            self.web.page().runJavaScript('window.fitModel&&window.fitModel()')

    def render(self, *args):
        if not self.web:
            return
        if not self.model.atoms:
            stamp=self.history.signature(self.history.capture()) if hasattr(self,'history') else None
            self.web.page().runJavaScript('window.clearModel&&window.clearModel('+json.dumps(stamp)+','+json.dumps(self._document_token)+')')
            return
        try:
            graph=self.chemical_graph or {}
            block=graph.get('viewer_molblock',self.molblock)
            text = core.molblock_coordinates(block,self.model.atoms)+'\n$$$$\n' if self.molblock else core.pdb_text(self.model.atoms)
            links=[b for b in graph.get('bonds',[]) if b.get('kind','covalent') not in {'covalent','aromatic'}]
            atom_ids=graph.get('atom_ids',[])
            from .molecular_coordination import port_descriptors
            ports=[dict(port,atom=atom_ids.index(port['center_id'])+1) for port in port_descriptors(graph) if port['occupant_id'] is None]
            frozen=[i+1 for i,identity in enumerate(atom_ids) if identity in graph.get('frozen_atom_ids',[])]
            if self._fit_next_render:
                # Bind a requested fit to these molecular data. A refresh of
                # the previous document may have used the pending open token;
                # its camera must not survive a superseding asynchronous load.
                self._view_token += 1
            expression = "window.loadModel&&window.loadModel("+",".join(json.dumps(v) for v in
                (text, self.style.currentIndex(), [a.index for a in self.model.atoms if a.qm], 'sdf' if self.molblock else 'pdb', not self._fit_next_render,
                 [r+1 for r in self.selected_rows()], self._view_token,frozen,atom_ids,
                 self.history.signature(self.history.capture()) if hasattr(self,'history') else None,links,ports,self._document_token))+")"
            self.web.page().runJavaScript(expression)
            self._fit_next_render = False
        except Exception as error:
            self.workbench.notice(str(error))

    def save(self):
        if self.history.save_binding()['pending_coordinates']:
            self.workbench.notice('请先应用或取消原子表中的坐标修改');return
        if not self.model.atoms:
            self.workbench.notice('请先打开或构建结构');return
        try:
            from .molecular_coordination import require_complete
            require_complete(self.chemical_graph or {})
            binding=self.history.save_binding();atoms=copy.deepcopy(self.model.atoms)
            source=self.source;molblock=self.molblock;origin=core.source_snapshot(source)
            from .molecular_backend import _has_periodic_metadata
            periodic=_has_periodic_metadata(self.chemical_graph or {})or origin['periodic_record']is True
            centers=bool((self.chemical_graph or {}).get('geometry_centers'))
            name,_=QFileDialog.getSaveFileName(self,'导出几何','edited_structure.pdb','PDB (*.pdb);;XYZ (*.xyz);;SDF (*.sdf)')
            if not name:return
            if binding!=self.history.save_binding():raise ValueError('导出期间分子或计算设置已变化，请重新导出。')
            core.export_structure(name,atoms,source,molblock=molblock,source_binding=origin)
            parts=['已导出几何']
            if self.history.dirty:parts.append('分子工作档案仍有未保存的修改。')
            if [a.qm for a in self.model.atoms]!=self.history.saved_qm:parts.append('QM 原子选择尚未保存。')
            if centers:parts.append('位点定义请保存为分子工作档案。')
            if periodic:parts.append('几何文件未保留晶胞或周期信息；请保留原始周期结构。')
            if binding!=self.history.save_binding():parts.append('已导出的是选择文件名前的结构快照。')
            presentation=getattr(self.workbench.window,'presentation',None)
            if presentation is not None and presentation.language=='en':parts=[presentation.english(text)for text in parts]
            self.workbench.status.setText(parts[0]+'：'+name+(' · '+' '.join(parts[1:])if len(parts)>1 else''))
        except Exception as error:self.workbench.notice(str(error))

    def save_qm(self):
        from .molecular_backend import _has_periodic_metadata
        from .molecular_coordination import require_complete
        presentation=getattr(self.workbench.window,'presentation',None)
        def tr(text):return presentation.english(text)if presentation is not None and presentation.language=='en'else text
        try:
            binding=self.history.save_binding()
            if binding['pending_coordinates']:raise ValueError('请先应用或取消原子表中的坐标修改')
            atoms=core._export_atoms(self.model.atoms,selection=True)
            source=self.source;origin=core.source_snapshot(source);graph=self.chemical_graph
            atom_ids=core._export_atom_ids((graph or {}).get('atom_ids'),len(atoms))
            periodic=({'represented_periodic_fields':True}if _has_periodic_metadata(graph)else{})if isinstance(graph,dict)else None
            pair_errors={}
            for fmt in ('pdb','xyz'):
                try:
                    core._check_bundle_periodicity(origin,periodic);require_complete(graph or {})
                    core._coordinate_export_bytes(atoms,fmt);pair_errors[fmt]=''
                except ValueError as exc:pair_errors[fmt]=str(exc)
            try:core._verified_coordinate_source(origin,atoms);existing_error=''
            except (ValueError,OSError)as exc:existing_error=str(exc)
            if binding!=self.history.save_binding():raise ValueError('导出期间分子或计算设置已变化，请重新导出。')
            dialog=QDialog(self);dialog.setObjectName('QMExportDialog');dialog.setWindowTitle(tr('导出 QM 原子选择'))
            layout=QVBoxLayout(dialog);form=QFormLayout();layout.addLayout(form)
            row,field=file_field(dialog,tr('选择索引文件'),tr('GROMACS 索引 (*.ndx)'),save=True)
            field.setObjectName('qm_export_path')
            parent=Path(source).expanduser().absolute().parent if source else Path(core.configuration().get('workspace')or Path.home())
            field.setText(str(parent/'qm_selection.ndx'));form.addRow(tr('索引文件'),row)
            mode=QComboBox();mode.setObjectName('qm_export_mode')
            mode.addItem(tr('成套导出当前坐标与索引'),'paired');mode.addItem(tr('只导出索引，核对已有坐标'),'existing_coordinate')
            form.addRow(tr('导出方式'),mode)
            fmt=QComboBox();fmt.setObjectName('qm_export_format');fmt.addItem('PDB','pdb');fmt.addItem('XYZ','xyz')
            form.addRow(tr('坐标格式'),fmt)
            count=QLabel(tr('已选择 QM 原子')+'：'+str(sum(a.qm for a in atoms)));layout.addWidget(count)
            preview=QLabel();preview.setObjectName('qm_export_preview');preview.setWordWrap(True);layout.addWidget(preview)
            buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);buttons.setObjectName('qm_export_buttons')
            buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject);layout.addWidget(buttons)
            def update():
                paired=mode.currentData()=='paired';fmt.setEnabled(paired);name=field.text().strip()
                reason=pair_errors[fmt.currentData()]if paired else existing_error
                lines=[]
                if name:
                    if paired:
                        paths=core._qm_bundle_paths(name,fmt.currentData())
                        lines=[tr('坐标文件')+'：'+str(paths['coordinate']),tr('索引文件')+'：'+str(paths['index']),
                            tr('附属记录')+'：'+paths['provenance'].name+' / '+paths['mapping'].name]
                    else:lines=[tr('已有坐标')+'：'+str(origin['path']or''),tr('索引文件')+'：'+name]
                if reason:lines.append(tr(reason))
                else:lines.append(tr('导出不改变当前分子或 QM/MM 配置；拓扑、电荷和边界仍需核对。'))
                if paired and fmt.currentData()=='xyz':lines.append(tr('XYZ 不用于 GROMACS 成套输入。'))
                preview.setText('\n'.join(lines));buttons.button(QDialogButtonBox.Ok).setEnabled(bool(name)and not reason)
            field.textChanged.connect(update);mode.currentIndexChanged.connect(update);fmt.currentIndexChanged.connect(update);update()
            if dialog.exec()!=QDialog.Accepted:return
            if binding!=self.history.save_binding():raise ValueError('导出期间分子或计算设置已变化，请重新导出。')
            name=field.text().strip()
            if mode.currentData()=='paired':
                result=core.export_qm_bundle(name,atoms,source,atom_ids=atom_ids,coordinate_format=fmt.currentData(),
                    periodic_metadata=periodic,source_binding=origin)
                message=tr('已导出当前坐标与原子选择')+'：'+str(result['coordinate'])+' / '+str(result['index'])
            else:
                core.export_qm_index(name,atoms,source,atom_ids=atom_ids,source_binding=origin)
                message=tr('已导出原子选择及来源记录')+'：'+name
            if binding!=self.history.save_binding():message+=' · '+tr('已导出的是选择文件名前的结构快照。')
            self.workbench.status.setText(message)
        except (OSError,ValueError,TypeError,KeyError)as error:self.workbench.notice(tr(str(error)))

    def snapshot(self):
        if not self.model.atoms:
            raise ValueError("请先打开结构")
        from .molecular_coordination import require_complete
        require_complete(self.chemical_graph or {})
        folder = self.workbench.output_parent()/"viewer_exports"
        folder.mkdir(parents=True, exist_ok=True)
        import uuid
        path = folder/("structure_"+uuid.uuid4().hex[:10]+('.sdf' if self.molblock else '.pdb'))
        if self.molblock:
            path.write_text(core.molblock_coordinates(self.molblock,self.model.atoms)+'\n$$$$\n',encoding='utf-8')
            core.atomic_json(str(path)+'.provenance.json',{'source':str(self.source or ''),'source_sha256':core.sha256(self.source) if self.source else None,'output_sha256':core.sha256(path),'kind':'molecular_geometry_snapshot'})
        else:core.export_structure(path, self.model.atoms, self.source)
        return path

    def external(self, tool):
        try:
            self.workbench.launch_external(tool, self.snapshot())
        except Exception as error:
            self.workbench.notice(str(error))

    def render_pymol(self):
        try:
            path = self.snapshot()
            name, _ = QFileDialog.getSaveFileName(self, "导出 PyMOL 图片", "structure.png", "PNG (*.png)")
            if not name:
                return
            if Path(name).exists():
                raise ValueError("目标图片已存在，请另选名称")
            code = "from pymol import cmd\ncmd.load("+repr(path.name)+")\ncmd.show('cartoon','polymer.protein')\ncmd.show('sticks','not polymer.protein and not solvent')\ncmd.bg_color('white')\ncmd.orient()\ncmd.png("+repr(str(Path(name).absolute()))+",width=1600,height=1200,ray=1)\ncmd.quit()\n"
            config = core.configuration()
            record = core.new_run(self.workbench.output_parent(), "pymol_render", config["pymol"],
                                  ["-cq", "render.py"], files=[path], generated={"render.py": code})
            self.workbench.start(record)
        except Exception as error:
            self.workbench.notice(str(error))


class InputPage(QWidget):
    def __init__(self, workbench, kind):
        super().__init__()
        self.workbench, self.kind = workbench, kind
        self.assets = []
        self.input_source = None
        layout = QVBoxLayout(self)
        heading(layout, "QM/MM 与 CP2K" if kind == "cp2k" else "PLUMED 与自由能分析",
                "在同一工作区准备输入、检查依赖、执行任务及读取输出。只有通过实际运行，才会记录运行结果。")
        form = QFormLayout()
        self.mode = QComboBox()
        self.mode.addItems(["CP2K 独立计算", "GROMACS–CP2K 联合计算"] if kind == "cp2k" else
                           ["现有轨迹后处理（driver）", "GROMACS＋PLUMED 运行", "自由能重建（sum_hills）"])
        form.addRow("任务类型", self.mode)
        if kind == "cp2k":
            self.backend = QComboBox()
            self.backend.addItem("CPU（现有后端）", "cpu")
            self.backend.addItem("GPU（CP2K CUDA；GROMACS CPU）", "gpu")
            form.addRow("计算后端", self.backend)
        row, self.coordinate = file_field(self, "选择坐标 / 轨迹", "坐标与轨迹 (*.pdb *.gro *.xyz *.xtc *.trr);;所有文件 (*)")
        form.addRow("坐标 / 轨迹", row)
        self.coordinate_row = row
        row, self.topology = file_field(self, "选择拓扑 / TPR", "拓扑与 TPR (*.top *.tpr);;所有文件 (*)")
        form.addRow("拓扑 / TPR", row)
        self.topology_row = row
        row, self.mdp = file_field(self, "选择 MDP / HILLS", "输入/数值文件 (*.mdp *.dat HILLS HILLS.*);;所有文件 (*)")
        form.addRow("MDP / HILLS", row)
        self.mdp_row = row
        row, self.index = file_field(self, "选择索引", "索引 (*.ndx)")
        form.addRow("原子索引（联合计算）", row)
        self.index_row = row
        self.threads = QSpinBox()
        self.threads.setRange(1, 64)
        self.threads.setValue(core.configuration()["threads"])
        form.addRow("CPU 线程数", self.threads)
        layout.addLayout(form)
        self.form = form
        if kind == "cp2k":
            self.qm_options = QGroupBox("QM 区域设置（在所选 MDP 的副本中写入）")
            qm_form = QFormLayout(self.qm_options)
            self.qm_group = QLineEdit("QMatoms")
            self.qm_charge = QLineEdit()
            self.qm_charge.setPlaceholderText("明确填写 QM 区域总电荷（整数）")
            self.qm_multiplicity = QLineEdit()
            self.qm_multiplicity.setPlaceholderText("明确填写自旋多重度（正整数）")
            self.qm_method = QComboBox()
            self.qm_method.addItems(["PBE（由 GROMACS 生成 CP2K 输入）", "INPUT（使用下方完整自定义输入）"])
            values = QHBoxLayout()
            for label, field in [("组名",self.qm_group),("电荷",self.qm_charge),("多重度",self.qm_multiplicity)]:
                values.addWidget(QLabel(label)); values.addWidget(field)
            qm_form.addRow(values)
            qm_form.addRow("方法", self.qm_method)
            row, self.qm_plumed = file_field(self, "选择联合运行的 PLUMED 输入", "PLUMED (*.dat *.inp);;所有文件 (*)")
            qm_form.addRow("PLUMED 输入（可选）", row)
            layout.addWidget(self.qm_options)
        else:
            self.length_units = QComboBox()
            self.length_units.addItems(["nm（GROMACS 轨迹）", "Å（常见 XYZ 坐标）"])
            form.addRow("driver 输入坐标单位", self.length_units)
            self.coordinate.textChanged.connect(lambda t:self.length_units.setCurrentIndex(1 if Path(t).suffix.lower()=='.xyz' else 0))
        tools = QHBoxLayout()
        button("打开输入文件…", self.load_input, tools)
        button("添加配套文件…", self.add_assets, tools)
        button("添加配套目录…", self.add_directory, tools)
        button("查看配套清单", self.show_assets, tools)
        button("清空配套清单", lambda: self.assets.clear(), tools)
        layout.addLayout(tools)
        if kind == "cp2k":
            button("载入水分子能量示例（教学）", self.water_example, tools)
            button("载入双水 QM/MM 示例", self.qmmm_example, tools)
        else:
            self.cv_type = QComboBox()
            self.cv_type.addItems(["距离", "角度", "二面角"])
            self.cv_atoms = QLineEdit()
            self.cv_atoms.setPlaceholderText("1-based 原子编号，逗号分隔")
            tools2 = QHBoxLayout()
            tools2.addWidget(self.cv_type)
            tools2.addWidget(self.cv_atoms)
            button("插入 CV 与输出", self.insert_cv, tools2)
            layout.addLayout(tools2)
            self.cv_controls = tools2
        self.editor = QPlainTextEdit()
        self.editor.setPlaceholderText("打开已有输入，或明确填写研究设置。输入文件会暂存到新的运行目录，原文件保持不变。")
        layout.addWidget(self.editor, 1)
        self.review = QLabel("配套目录会保留目录名及内部相对路径。相对 include/坐标/拓扑引用须与清单一致。")
        self.review.setWordWrap(True)
        layout.addWidget(self.review)
        row = QHBoxLayout()
        button("检查设置并导出运行包", lambda: self.prepare(False), row)
        self.run_button = button("检查并运行", lambda: self.prepare(True), row)
        button("打开结果文件并画图…", self.analyze, row)
        layout.addLayout(row)
        self.mode.currentIndexChanged.connect(self.update_mode)
        if kind == "cp2k":
            self.qm_method.currentIndexChanged.connect(self.update_mode)
        self.update_mode()

    def update_mode(self, *args):
        mode = self.mode.currentIndex()
        if self.kind == 'cp2k':
            visibility = [True, mode==1, mode==1, mode==1]
            self.qm_options.setVisible(mode==1)
            self.editor.setEnabled(mode==0 or self.qm_method.currentIndex()==1)
        else:
            visibility = [mode==0, mode==1, mode==2, False]
            self.editor.setEnabled(mode!=2)
            self.length_units.setVisible(mode==0)
            self.form.labelForField(self.length_units).setVisible(mode==0)
            for i in range(self.cv_controls.count()): self.cv_controls.itemAt(i).widget().setVisible(mode!=2)
        for widget, visible in zip([self.coordinate_row,self.topology_row,self.mdp_row,self.index_row],visibility):
            widget.setVisible(visible)
            self.form.labelForField(widget).setVisible(visible)
        if self.kind == 'plumed':
            self.form.labelForField(self.mdp_row).setText('HILLS 文件')
            self.form.labelForField(self.topology_row).setText('GROMACS TPR')
        else:
            self.form.labelForField(self.coordinate_row).setText('系统坐标（PDB/GRO）' if mode==1 else '关联坐标（可选）')
            self.form.labelForField(self.topology_row).setText('体系拓扑（TOP）')
            self.form.labelForField(self.mdp_row).setText('基础 MDP')

    def qmmm_example(self):
        base = core.ROOT/'packaging/workbench/examples'
        self.mode.setCurrentIndex(1)
        self.coordinate.setText(str(base/'two_water.gro'))
        self.topology.setText(str(base/'two_water.top'))
        self.mdp.setText(str(base/'two_water.mdp'))
        self.index.setText(str(base/'two_water.ndx'))
        self.qm_group.setText('QMatoms')
        self.qm_charge.setText('0')
        self.qm_multiplicity.setText('1')
        self.qm_method.setCurrentIndex(0)
        self.review.setText('双水示例只执行一次能量/力计算，用于验证软件接口。生产计算需另行设计并检查收敛。')

    def load_input(self):
        path, _ = QFileDialog.getOpenFileName(self, "打开计算输入", "", "输入文件 (*.inp *.in *.dat);;所有文件 (*)")
        if path:
            self.input_source = Path(path)
            self.editor.setPlainText(self.input_source.read_text(encoding="utf-8"))

    def add_assets(self):
        paths, _ = QFileDialog.getOpenFileNames(self, "添加配套输入文件")
        self.assets.extend({"source": p, "relative": Path(p).name} for p in paths)

    def add_directory(self):
        path = QFileDialog.getExistingDirectory(self, "添加配套目录（例如力场目录）")
        if path:
            base = Path(path)
            files = [p for p in base.rglob("*") if p.is_file()]
            if len(files) > 2000 or sum(p.stat().st_size for p in files) > 256*1024*1024:
                self.workbench.notice("配套目录超过 2000 个文件或 256 MiB；请选择必要的输入目录")
                return
            self.assets.extend({"source": str(p), "relative": str(Path(base.name)/p.relative_to(base))} for p in files)

    def show_assets(self):
        self.workbench.show_text("配套输入清单", "\n".join(str(a) for a in self.assets) or "尚未添加")

    def water_example(self):
        path = core.ROOT/"packaging/workbench/examples/water_energy.inp"
        if path.exists():
            self.input_source = path
            self.editor.setPlainText(path.read_text())
            self.mode.setCurrentIndex(0)

    def insert_cv(self):
        try:
            ids = [int(v.strip()) for v in self.cv_atoms.text().split(",")]
            count = self.cv_type.currentIndex()+2
            if len(ids) != count or min(ids) < 1 or len(set(ids)) != len(ids):
                raise ValueError(f"此变量需要 {count} 个互不重复的正整数原子编号")
            command = ["DISTANCE", "ANGLE", "TORSION"][self.cv_type.currentIndex()]
            self.editor.insertPlainText("cv1: "+command+" ATOMS="+",".join(map(str, ids))+"\nPRINT ARG=cv1 FILE=COLVAR STRIDE=1\n")
        except ValueError as error:
            self.workbench.notice(str(error))

    def prepare(self, run):
        try:
            text = self.editor.toPlainText().strip()
            mode = self.mode.currentIndex()
            config = core.configuration()
            files = list(self.assets)
            generated = {}
            steps = None
            if self.kind == "cp2k":
                gpu_backend = self.backend.currentData() == "gpu"
                cp2k_key = "cp2k_gpu" if gpu_backend else "cp2k"
                joint_key = "gromacs_qmmm_gpu" if gpu_backend else "gromacs_qmmm"
                custom = mode==0 or self.qm_method.currentIndex()==1
                if custom:
                    if not text or "&GLOBAL" not in text.upper() or "&FORCE_EVAL" not in text.upper():
                        raise ValueError("请提供包含 GLOBAL / FORCE_EVAL 的完整 CP2K 输入")
                    generated["input.inp"] = text+"\n"
                if mode == 0:
                    program = config[cp2k_key]
                    arguments = ["-i", "input.inp", "-o", "cp2k.out"]
                    if self.coordinate.text().strip():
                        files.append(self.coordinate.text().strip())
                else:
                    info = core.probe_tool(joint_key, config[joint_key])
                    if not info["ready"]:
                        raise ValueError("所选 GROMACS 未检测到可用 CP2K 接口；请到环境设置查看检测详情")
                    selected = [self.coordinate.text(), self.topology.text(), self.mdp.text(), self.index.text()]
                    if not all(p and Path(p).is_file() for p in selected):
                        raise ValueError("联合计算需要坐标、完整拓扑、MDP 和明确的 QM 索引")
                    if Path(selected[0]).suffix.lower() not in {'.pdb','.gro'} or Path(selected[1]).suffix.lower()!='.top':
                        raise ValueError('联合计算请选择 PDB/GRO 坐标及 TOP 拓扑文件')
                    files.extend([selected[0],selected[1],{'source':selected[2],'relative':'original_mdp/'+Path(selected[2]).name},selected[3]])
                    atoms = core.load_simple_atoms(selected[0])
                    core.validate_qm_group(selected[3], self.qm_group.text().strip(), len(atoms))
                    method = 'INPUT' if custom else 'PBE'
                    generated['workbench_qmmm.mdp'] = core.qm_mdp(Path(selected[2]).read_text(),
                        self.qm_group.text(), self.qm_charge.text().strip(), self.qm_multiplicity.text().strip(), method)
                    if custom:core.validate_cp2k_joint(text,self.qm_charge.text(),self.qm_multiplicity.text())
                    program = config[joint_key]
                    arguments = ["grompp", "-c", Path(selected[0]).name, "-p", Path(selected[1]).name,
                                 "-f", "workbench_qmmm.mdp", "-n", Path(selected[3]).name,
                                 "-o", "run.tpr"]
                    if custom: arguments.extend(['-qmi','input.inp'])
                    steps = [{"program": core.executable(program), "arguments": arguments},
                             {"program": core.executable(program), "arguments": ["mdrun", "-s", "run.tpr", "-deffnm", "qmmm", "-ntomp", str(self.threads.value())]}]
                    if self.qm_plumed.text().strip():
                        plumed_file = self.qm_plumed.text().strip()
                        if not Path(plumed_file).is_file(): raise ValueError('PLUMED 输入不存在')
                        if not info['capabilities'].get('plumed','').lower().startswith('enabled'):
                            raise ValueError('此 QM/MM 后端未启用 PLUMED')
                        files.append(plumed_file)
                        steps[1]['arguments'].extend(['-plumed',Path(plumed_file).name])
            elif mode == 2:
                hills = self.mdp.text()
                if not Path(hills).is_file():
                    raise ValueError("请在 MDP / HILLS 字段选择 HILLS 文件")
                files.append(hills)
                program = config["plumed"]
                arguments = ["sum_hills", "--hills", Path(hills).name, "--outfile", "fes.dat"]
            else:
                if not text:
                    raise ValueError("请先提供 PLUMED 输入")
                generated["plumed.dat"] = text+"\n"
                if mode == 0:
                    trajectory = self.coordinate.text()
                    if not trajectory or not Path(trajectory).is_file():
                        raise ValueError("请选择轨迹文件")
                    extension = Path(trajectory).suffix.lower()
                    flag = {".xyz": "--ixyz", ".xtc": "--mf_xtc", ".trr": "--mf_trr"}.get(extension)
                    if not flag:
                        raise ValueError("driver 在此工作区接受 XYZ、XTC、TRR；请核对轨迹单位与周期盒设置")
                    files.append(trajectory)
                    program = config["plumed"]
                    arguments = ["driver", "--plumed", "plumed.dat", flag, Path(trajectory).name]
                    arguments.extend(['--length-units', 'A' if self.length_units.currentIndex()==1 else 'nm'])
                else:
                    tpr = self.topology.text()
                    if not tpr or not Path(tpr).is_file() or Path(tpr).suffix.lower() != ".tpr":
                        raise ValueError("请选择经过准备的 TPR")
                    info = core.probe_tool("gromacs", config["gromacs"])
                    if not info["capabilities"].get("plumed", "").lower().startswith("enabled"):
                        raise ValueError("当前 GROMACS 未启用 PLUMED")
                    files.append(tpr)
                    program = config["gromacs"]
                    arguments = ["mdrun", "-s", Path(tpr).name, "-deffnm", "plumed_run", "-plumed", "plumed.dat", "-ntomp", str(self.threads.value())]
            relevant_original=bool(self.input_source and self.input_source.is_file() and ((self.kind=='cp2k' and custom) or (self.kind=='plumed' and mode!=2)))
            if relevant_original:files.append({'source':str(self.input_source),'relative':'original_input/'+self.input_source.name})
            # Exact duplicate references may occur when a file is both an asset
            # and a main input; one copy is sufficient, name collisions are not.
            unique = []
            seen = set()
            for value in files:
                source = value["source"] if isinstance(value, dict) else value
                relative = value.get("relative", Path(source).name) if isinstance(value, dict) else Path(source).name
                key = (str(Path(source).resolve()), relative)
                if key not in seen:
                    unique.append(value)
                    seen.add(key)
            references = core.validate_cp2k_references(text, unique, config['cp2k_data']) if self.kind=='cp2k' and mode==0 else []
            run_kind='cp2k_qmmm' if self.kind=='cp2k' and mode==1 else self.kind
            record = core.new_run(self.workbench.output_parent(), run_kind, program, arguments,
                                  files=unique, generated=generated, threads=self.threads.value())
            record['validated_references'] = references
            if self.kind=='cp2k' and mode==0:
                from .quality import cp2k_request
                record['method_request']=cp2k_request(text)
            if self.kind == 'cp2k':
                record['expected_outputs'] = ([{'path':'cp2k.out'}] if mode == 0 else
                    [{'path':'qmmm.log','format':'gromacs_log'}, {'path':'qmmm.edr'}, {'path':'run.tpr'}])
            elif mode == 2:
                record['expected_outputs'] = [{'path':'fes.dat','format':'fields'}]
            else:
                import re
                outputs = re.findall(r'\bPRINT\b[^\n]*?\bFILE=([^\s#]+)', text, re.I)
                record['expected_outputs'] = [{'path':name,'format':'fields'} for name in outputs]
                if mode == 1: record['expected_outputs'].append({'path':'plumed_run.log','format':'gromacs_log'})
            record['task_mode']=self.mode.currentText()
            if self.kind == 'cp2k':
                record['compute_backend'] = self.backend.currentData()
            record['engine_probe']=next((r for r in self.workbench.settings.results if r['path']==program),None)
            if steps:
                record["steps"] = steps
                core.atomic_json(Path(record["directory"])/"run.json", record)
            if relevant_original:
                import difflib
                original=self.input_source.read_text(encoding="utf-8")
                diff="".join(difflib.unified_diff(original.splitlines(True),(text+"\n").splitlines(True),fromfile="original_input",tofile="submitted_input"))
                (Path(record["directory"])/"input_changes.diff").write_text(diff)
                record["input_edit_diff"]="input_changes.diff"
                record["edited_from"] = {"source": str(self.input_source), "sha256": core.sha256(self.input_source)}
            core.atomic_json(Path(record["directory"])/"run.json", record)
            self.review.setText("已导出："+record["directory"]+"。这表示输入包准备完成；尚不代表科学计算已完成。")
            if run:
                self.workbench.start(record)
            else:
                self.workbench.show_text("运行包与参数", json.dumps(record, ensure_ascii=False, indent=2))
        except Exception as error:
            self.workbench.notice(str(error))

    def analyze(self):
        path, _ = QFileDialog.getOpenFileName(self, "打开数值输出", "", "输出 (*.out *.dat);;所有文件 (*)")
        if not path:
            return
        try:
            if self.kind == "cp2k":
                result = core.parse_cp2k_output(path)
                if not result["energies_hartree"]:
                    raise ValueError("没有读取到 CP2K Total FORCE_EVAL 能量")
                self.workbench.plot(list(range(1,len(result["energies_hartree"])+1)), result["energies_hartree"],
                                    "能量记录序号", "Total FORCE_EVAL / hartree", path,
                                    json.dumps({k:v for k,v in result.items() if k != "energies_hartree"}, ensure_ascii=False))
            else:
                fields, rows = core.parse_colvar(path)
                self.workbench.plot_columns(fields, rows, path)
        except Exception as error:
            self.workbench.notice(str(error))


class SettingsPage(QWidget):
    def __init__(self, workbench, legacy_environment):
        super().__init__()
        self.workbench = workbench
        layout = QVBoxLayout(self)
        layout.setSizeConstraint(QLayout.SetMinimumSize)
        heading(layout, "计算环境与开源组件", "程序路径、编译能力和实际探测结果集中管理；界面入口与后端就绪状态分别显示。")
        form = QFormLayout()
        self.fields = {}
        config = core.configuration()
        for key, (label, _) in core.TOOLS.items():
            row, field = file_field(self, "选择 "+label)
            field.setText(config[key])
            self.fields[key] = field
            form.addRow(label, row)
        row, self.data = file_field(self, "选择 CP2K 数据目录", directory=True)
        self.data.setText(config["cp2k_data"])
        form.addRow("CP2K 数据目录", row)
        row, self.workspace = file_field(self, "选择默认输出目录", directory=True)
        self.workspace.setText(config.get("workspace", ""))
        form.addRow("默认输出目录", row)
        layout.addLayout(form)
        row = QHBoxLayout()
        button("保存工具路径", self.save, row)
        button("重新检测", self.refresh, row)
        button("第三方组件与许可证", self.licenses, row)
        layout.addLayout(row)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["组件", "状态", "路径 / 编译能力"])
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self.table.setMinimumHeight(180)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.itemDoubleClicked.connect(self.details)
        layout.addWidget(self.table, 1)
        self.results = []
        if legacy_environment:
            legacy_environment.setMaximumHeight(16777215)
            legacy_environment.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Minimum)
            layout.addWidget(legacy_environment)
        self.legacy_environment = legacy_environment

    def save(self):
        config = core.configuration()
        config.update({key: field.text().strip() for key, field in self.fields.items()})
        config.update(cp2k_data=self.data.text().strip(), workspace=self.workspace.text().strip())
        core.atomic_json(core.SETTINGS, config)
        self.workbench.status.setText("已保存工具配置")

    def refresh(self):
        values = {key: field.text().strip() for key, field in self.fields.items()}
        self.workbench.async_call(lambda: [core.probe_tool(k, v) for k,v in values.items()], self.received, resource=False)

    def received(self, results):
        self.results = results
        self.table.setRowCount(len(results))
        for row, info in enumerate(results):
            capabilities = str(info["capabilities"])
            if info['key'].endswith('_gpu'):
                values = info['capabilities']
                capabilities = ' · '.join(
                    [f'MM GPU: {values["mm_gpu"]}'] if 'mm_gpu' in values else [])
                capabilities += (' · ' if capabilities else '') + 'QM GPU: ' + values.get('qm_gpu', 'not verified')
                capabilities += ' · water test: ' + values.get('water_test', 'not verified')
            for column, value in enumerate([info["label"], "可用" if info["ready"] else ("检测未通过" if info["available"] else "未配置"),
                                            info["path"]+" "+capabilities ]):
                self.table.setItem(row, column, QTableWidgetItem(value))
        self.workbench.overview_status.setText("环境检测："+" · ".join(i["label"]+(" ✓" if i["ready"] else " —") for i in results))

    def details(self, item):
        if item.row() < len(self.results):
            self.workbench.show_text("检测详情", json.dumps(self.results[item.row()], ensure_ascii=False, indent=2))

    def licenses(self):
        english=getattr(getattr(self.workbench.window,'presentation',None),'language','zh_CN')=='en'
        path = core.ROOT/('docs/workbench/THIRD_PARTY_NOTICES.en.md' if english else 'docs/workbench/THIRD_PARTY_NOTICES.md')
        self.workbench.show_text("第三方组件与许可证", path.read_text(encoding="utf-8") if path.exists() else "许可证清单尚未生成")


class Workbench(QObject):
    def __init__(self, window):
        super().__init__(window)
        self.window = window
        self.pending = set()
        self.controller = RunController(window)
        original_run_many=window.runner.run_many
        def guarded_run_many(*args,**kwargs):
            if self.controller.busy():
                self.notice('工作台计算仍在运行，请先等待或停止当前任务')
                return
            return original_run_many(*args,**kwargs)
        window.runner.run_many=guarded_run_many
        old_root = window.takeCentralWidget()
        self.old_root = old_root
        old_layout = old_root.layout()
        legacy_environment = old_layout.itemAt(0).widget()
        old_layout.removeWidget(legacy_environment)
        self.legacy_splitter = old_layout.itemAt(0).widget()
        self.legacy_left = self.legacy_splitter.widget(0)
        right = self.legacy_splitter.widget(1)
        shared = right.layout().itemAt(0).widget()
        right.layout().removeWidget(shared)
        self.original_tabs = window.tabs
        self.original_tabs.tabBar().hide()
        self.original_tabs.setDocumentMode(True)
        root = QWidget()
        root.setObjectName("WorkbenchRoot")
        outer = QVBoxLayout(root)
        outer.setContentsMargins(12, 10, 12, 8)
        header = QHBoxLayout()
        title = QLabel("CZY MolCpmpass")
        title.setObjectName("WorkbenchTitle")
        header.addWidget(title)
        header.addWidget(QLabel("分子建模与模拟 · v"+__version__))
        header.addStretch()
        toggle = QCheckBox("显示项目输入")
        self.project_toggle = toggle
        toggle.setChecked(False)
        toggle.toggled.connect(shared.setVisible)
        header.addWidget(toggle)
        outer.addLayout(header)
        shared.setTitle("当前项目")
        outer.addWidget(shared)
        shared.setVisible(False)
        project_summary = QLabel()
        project_summary.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        def update_project_summary(text):
            project_summary.setText('当前项目：'+(Path(text).name if text.strip() else '尚未选择'))
            project_summary.setToolTip(text)
        window.project_path_input.textChanged.connect(update_project_summary)
        update_project_summary(window.project_path_input.text())
        outer.addWidget(project_summary)
        body = QSplitter(Qt.Horizontal)
        self.body_splitter = body
        outer.addWidget(body, 1)
        self.navigation = QTreeWidget()
        self.navigation.setHeaderHidden(True)
        self.navigation.setObjectName("WorkbenchNavigation")
        self.navigation.setMinimumWidth(205)
        self.navigation.setMaximumWidth(285)
        body.addWidget(self.navigation)
        self.stack = QStackedWidget()
        body.addWidget(self.stack)
        body.setStretchFactor(1, 1)
        body.setSizes([220, 1220])
        self.status = QLabel("就绪 · 现有研究文件保持原位；计算在新的运行目录中执行。")
        self.status.setWordWrap(True)
        outer.addWidget(self.status)
        self.pages = {}
        self.nav_items = {}
        self.legacy_items = {}
        overview = QWidget()
        layout = QVBoxLayout(overview)
        heading(layout, "项目总览", "按工作阶段组织结构准备、计算任务与结果分析。旧版工作流继续使用原有参数和执行器。")
        self.overview_status = QLabel("可在环境设置中检测计算后端。")
        self.overview_status.setWordWrap(True)
        layout.addWidget(self.overview_status)
        cards = QGridLayout()
        for i, (label, text, target) in enumerate([
            ("结构准备", "查看与编辑坐标、构建小分子、原子选择、Avogadro / PyMOL", "structure"),
            ("分子动力学", "已有 Docking→MD、分步参数与执行日志", "legacy:0"),
            ("QM/MM", "CP2K 输入、联合接口、运行包及输出分析", "qmmm"),
            ("增强采样", "PLUMED 变量、轨迹后处理、HILLS 与数值绘图", "plumed"),
            ("轨迹与报告", "原有三维轨迹、分析绘图与报告入口", "legacy:3"),
            ("任务与环境", "真实任务记录、停止操作及计算后端状态", "tasks")]):
            group = QGroupBox(label)
            box = QVBoxLayout(group)
            note = QLabel(text)
            note.setWordWrap(True)
            box.addWidget(note)
            button("进入", lambda _=False,t=target:self.navigate(t), box)
            cards.addWidget(group, i//2, i%2)
        layout.addLayout(cards)
        layout.addStretch()
        self.add_page("overview", overview)
        self.add_page("legacy", old_root)
        self.structure = StructurePage(self)
        self.add_page("structure", self.structure)
        from .materials_ui import MaterialsPage
        self.materials = MaterialsPage(self)
        self.add_page('materials',self.materials)
        self.qmmm = InputPage(self, "cp2k")
        self.add_page("qmmm", self.qmmm)
        self.plumed = InputPage(self, "plumed")
        self.add_page("plumed", self.plumed)
        tasks = QWidget()
        layout = QVBoxLayout(tasks)
        heading(layout, "任务与运行记录", "运行结束表示程序执行结束；结构、能垒和采样结果仍需按研究目的检查。")
        self.task_table = QTableWidget(0, 4)
        self.task_table.setHorizontalHeaderLabels(["任务", "类型", "状态", "输出目录"])
        self.task_table.horizontalHeader().setSectionResizeMode(3, QHeaderView.Stretch)
        self.task_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.task_table.itemDoubleClicked.connect(self.show_record)
        layout.addWidget(self.task_table)
        self.task_log = QPlainTextEdit()
        self.task_log.setReadOnly(True)
        layout.addWidget(self.task_log, 1)
        row = QHBoxLayout()
        button("停止当前工作台任务", self.controller.stop, row)
        button("查看原有 MD 日志", lambda:self.navigate("legacy:5"), row)
        button("读取运行记录目录…", self.import_records, row)
        button("打开所选结果目录", self.open_run_directory, row)
        layout.addLayout(row)
        self.add_page("tasks", tasks)
        self.settings = SettingsPage(self, legacy_environment)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.settings)
        self.add_page("settings", scroll)
        from .research_ui import install as install_research
        install_research(self)
        for group_label, items in [
            ("项目", [("项目总览", "overview"), ("项目配置", "legacy:1")]),
            ("结构与建模", [("结构工作台", "structure"), ("晶体与材料", "materials"), ("结构工具", "molecular")]),
            ("计算", [("Docking→MD", "legacy:0"), ("MD 分步参数", "legacy:2"), ("QM/MM · CP2K", "qmmm"), ("PLUMED", "plumed")]),
            ("结果", [("分析与报告", "legacy:3"), ("三维轨迹", "legacy:4"), ("任务与日志", "tasks")]),
            ("设置", [("环境与许可证", "settings")])]:
            group = QTreeWidgetItem([group_label])
            group.setFlags(Qt.ItemIsEnabled)
            self.navigation.addTopLevelItem(group)
            for label, target in items:
                item = QTreeWidgetItem([label])
                item.setData(0, Qt.UserRole, target)
                group.addChild(item)
                self.nav_items[target] = item
                if target.startswith("legacy:"):
                    self.legacy_items[int(target.split(":")[1])] = item
            group.setExpanded(True)
        self.navigation.currentItemChanged.connect(self.nav_changed)
        self.original_tabs.currentChanged.connect(self.legacy_changed)
        self.controller.output.connect(self.append_output)
        self.controller.changed.connect(self.refresh_tasks)
        window.setCentralWidget(root)
        window.setMinimumSize(1024, 720)
        window.setWindowTitle("CZY MolCpmpass · 分子建模与模拟 v"+__version__)
        menu = window.menuBar().addMenu("分子建模与模拟")
        for label, target in [("结构工作台", "structure"), ("QM/MM", "qmmm"), ("PLUMED", "plumed"), ("任务与日志", "tasks"), ("环境与许可证", "settings")]:
            action = QAction(label, window)
            action.triggered.connect(lambda _=False,t=target:self.navigate(t))
            menu.addAction(action)
        help_action=QAction('本版使用说明',window)
        help_action.triggered.connect(self.show_guide)
        menu.addAction(help_action)
        window.installEventFilter(self)
        self.navigate("overview")
        QTimer.singleShot(1200, self.settings.refresh)

    def show_guide(self):
        english=getattr(getattr(self.window,'presentation',None),'language','zh_CN')=='en'
        name='RESEARCH-WORKFLOWS-'+__version__+('.en.txt' if english else '.txt')
        title='User Guide' if english else '使用说明'
        self.show_text('CZY MolCpmpass v'+__version__+' '+title,
                       (core.ROOT/'docs/workbench'/name).read_text(encoding='utf-8'))

    def eventFilter(self, watched, event):
        from PySide6.QtCore import QEvent
        managed = getattr(self.window, 'aidd_context', {}).get('execution_policy') == 'original-view-managed-execution/1'
        if watched is self.window and event.type() == QEvent.Close and (self.controller.busy() or (self.window.runner.is_running() and not managed)):
            self.notice("工作台任务仍在运行，请先停止任务或等待完成再关闭窗口")
            event.ignore()
            return True
        return super().eventFilter(watched, event)

    def add_page(self, key, widget):
        self.pages[key] = self.stack.addWidget(widget)

    def nav_changed(self, current, previous):
        if current:
            target = current.data(0, Qt.UserRole)
            if target:
                self.navigate(target)

    def navigate(self, target):
        if target == "molecular":
            self.window.open_molecular_workbench()
            return
        if target.startswith("legacy:"):
            index = int(target.split(":")[1])
            self.stack.setCurrentIndex(self.pages["legacy"])
            self.original_tabs.setCurrentIndex(index)
            self.legacy_left.setVisible(index in {0, 2})
            self.legacy_splitter.setSizes([260 if index in {0,2} else 0, 1200])
        else:
            self.stack.setCurrentIndex(self.pages[target])
        item = self.nav_items.get(target)
        if item and self.navigation.currentItem() is not item:
            self.navigation.setCurrentItem(item)

    def legacy_changed(self, index):
        target = "legacy:"+str(index)
        self.stack.setCurrentIndex(self.pages["legacy"])
        self.legacy_left.setVisible(index in {0, 2})
        item = self.nav_items.get(target)
        if item:
            self.navigation.setCurrentItem(item)

    def output_parent(self):
        project = self.window.project_path_input.text().strip()
        base = project or core.configuration().get("workspace")
        if not base:
            raise ValueError("请先选择当前项目，或在环境设置中指定输出目录")
        return Path(base).expanduser()/"workbench_runs"

    def notice(self, text):
        self.status.setText(text)
        QMessageBox.warning(self.window, "需要核对", text)

    def show_text(self, title, text):
        dialog = QDialog(self.window)
        dialog.setWindowTitle(title)
        dialog.resize(1000, 700)
        layout = QVBoxLayout(dialog)
        view = QPlainTextEdit(text)
        view.setReadOnly(True)
        layout.addWidget(view)
        buttons = QDialogButtonBox(QDialogButtonBox.Close)
        buttons.rejected.connect(dialog.reject)
        layout.addWidget(buttons)
        dialog.exec()

    def async_call(self, function, done, resource=True):
        from .execution import ProjectLock
        lease=ProjectLock()
        project=(self.window.project_path_input.text().strip() or core.configuration().get('workspace')
                 or getattr(self.window,'molcpmpass_session',Path.home()/'.local/state/czy-molcpmpass/editor'))
        if resource and not lease.acquire(project):self.notice('已有本地计算运行中');return
        worker = Worker(function)
        self.pending.add(worker)
        self.status.setText("正在处理…")
        def finished(value, error):
            lease.release()
            self.pending.discard(worker)
            if error:
                self.notice(error)
            else:
                try:
                    done(value)
                    self.status.setText("处理完成")
                except Exception as exception:
                    self.notice(str(exception))
        worker.reply.done.connect(finished)
        QThreadPool.globalInstance().start(worker)
        return worker

    def launch_external(self, key, path):
        program = core.executable(core.configuration()[key])
        process = QProcess(self)
        env = QProcessEnvironment()
        for name, value in core.environment(program).items():
            env.insert(name, value)
        process.setProcessEnvironment(env)
        process.setProgram(program)
        process.setArguments([str(path)])
        process.setWorkingDirectory(str(Path(path).parent))
        ok, pid = process.startDetached()
        if not ok:
            raise ValueError("外部程序启动失败："+program)
        self.status.setText(f"已启动 {key}，PID {pid}；输入副本：{path}")

    def start(self, record):
        self.task_log.clear()
        self.controller.start(record)
        self.navigate("tasks")

    def append_output(self, text):
        cursor = self.task_log.textCursor()
        cursor.movePosition(QTextCursor.MoveOperation.End)
        cursor.insertText(text)
        self.task_log.setTextCursor(cursor)

    def refresh_tasks(self):
        query = self.history_filter.text().strip().lower() if hasattr(self,'history_filter') else ''
        self.visible_records = [r for r in self.controller.records if not query or query in (' '.join(str(r.get(k,'')) for k in ('id','kind','status','directory')) + ' ' + {'prepared':'已准备','running':'运行中','process_succeeded':'程序执行完成','process_failed':'程序执行失败','output_checks_failed':'输出检查未通过','timed_out':'已超时','cancelled':'已停止'}.get(r.get('status'),r.get('status',''))).lower()]
        self.task_table.setRowCount(len(self.visible_records))
        for row, record in enumerate(self.visible_records):
            for column, key in enumerate(["id", "kind", "status", "directory"]):
                value=str(record.get(key,''))
                if key=='status':
                    value=record.get('observed_status',value)
                    value={'prepared':'已准备','running':'运行中','process_succeeded':'程序执行完成',
                        'process_failed':'程序执行失败','output_checks_failed':'输出检查未通过','timed_out':'已超时','cancelled':'已停止',
                        'requires_reconciliation':'状态待核对','recording_failed':'运行记录写入失败'}.get(value,value)
                self.task_table.setItem(row, column, QTableWidgetItem(value))

    def show_record(self,item):
        if item.row()<len(self.visible_records):
            self.show_text('运行详情',json.dumps(self.visible_records[item.row()],ensure_ascii=False,indent=2))

    def open_run_directory(self):
        row=self.task_table.currentRow()
        if 0<=row<len(self.visible_records):
            path=self.visible_records[row]['directory']
            if Path(path).is_dir():QDesktopServices.openUrl(QUrl.fromLocalFile(path))

    def import_records(self):
        from .records import discover
        path = QFileDialog.getExistingDirectory(self.window, "选择运行记录目录")
        if path:
            values, errors = discover(path)
            existing={r['directory']:r for r in self.controller.records}
            existing.update({r['directory']:r for r in values})
            self.controller.records=list(existing.values())
            self.refresh_tasks()
            if errors:self.status.setText('部分记录无法读取，原文件保持不变。')

    def plot(self, x, y, xlabel, ylabel, source, note=""):
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
        dialog = QDialog(self.window)
        dialog.setWindowTitle("数值结果 · "+Path(source).name)
        dialog.resize(1000, 720)
        layout = QVBoxLayout(dialog)
        figure = Figure(tight_layout=True)
        canvas = FigureCanvasQTAgg(figure)
        axes = figure.add_subplot(111)
        from matplotlib import font_manager
        candidates = {f.name for f in font_manager.fontManager.ttflist}
        family=next((name for name in ['Noto Sans CJK SC','WenQuanYi Zen Hei','WenQuanYi Micro Hei'] if name in candidates),None)
        axes.plot(x, y, linewidth=1.2)
        axes.set_xlabel(xlabel)
        axes.set_ylabel(ylabel)
        if family:
            axes.xaxis.label.set_fontfamily(family)
            axes.yaxis.label.set_fontfamily(family)
        axes.grid(alpha=0.25)
        layout.addWidget(canvas)
        label = QLabel(note or "来源："+str(source))
        label.setWordWrap(True)
        layout.addWidget(label)
        def save():
            name, _ = QFileDialog.getSaveFileName(dialog, "保存图表", "result.png", "PNG (*.png);;PDF (*.pdf);;SVG (*.svg)")
            if name:
                figure.savefig(name, dpi=200)
        button("保存图表…", save, layout)
        dialog.exec()

    def plot_columns(self, fields, rows, source):
        dialog = QDialog(self.window)
        dialog.setWindowTitle("选择数值列")
        form = QFormLayout(dialog)
        x, y = QComboBox(), QComboBox()
        x.addItems(fields)
        y.addItems(fields)
        y.setCurrentIndex(min(1,len(fields)-1))
        form.addRow("横轴", x)
        form.addRow("纵轴", y)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(dialog.accept)
        buttons.rejected.connect(dialog.reject)
        form.addRow(buttons)
        if dialog.exec():
            self.plot([r[x.currentIndex()] for r in rows], [r[y.currentIndex()] for r in rows],
                      x.currentText(), y.currentText(), source,
                      "PLUMED 数据单位取决于输入中的 UNITS 和对应变量定义。")
