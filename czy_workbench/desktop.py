"""Native desktop interaction. Commands never start scientific jobs implicitly."""
from __future__ import annotations

import copy
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
import re

from PySide6.QtCore import QByteArray, QEvent, QObject, Qt, QTimer, QUrl
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (QApplication, QDialog, QFileDialog, QInputDialog,
    QLabel, QLineEdit, QListWidget, QListWidgetItem, QMenu, QMessageBox,
    QVBoxLayout, QWidget)

from . import core

STRUCTURES = {'.pdb', '.gro', '.xyz', '.sdf', '.mol', '.mol2'}
TRAJECTORIES = {'.xtc', '.trr', '.dcd'}


def dihedral_degrees(points):
    """Signed Cartesian torsion in degrees; degenerate geometry has no value."""
    def dot(a, b): return sum(x*y for x,y in zip(a,b))
    def sub(a, b): return [x-y for x,y in zip(a,b)]
    b0, b1, b2 = sub(points[0], points[1]), sub(points[2], points[1]), sub(points[3], points[2])
    length = math.sqrt(dot(b1,b1))
    if length < 1e-12:
        raise ValueError('中间原子重合，二面角未定义')
    axis = [x/length for x in b1]
    v = [x-dot(b0,axis)*u for x,u in zip(b0,axis)]
    w = [x-dot(b2,axis)*u for x,u in zip(b2,axis)]
    if dot(v,v) < 1e-24 or dot(w,w) < 1e-24:
        raise ValueError('所选原子共线，二面角未定义')
    cross = [axis[1]*v[2]-axis[2]*v[1], axis[2]*v[0]-axis[0]*v[2], axis[0]*v[1]-axis[1]*v[0]]
    return math.degrees(math.atan2(dot(cross,w), dot(v,w)))


def file_kind(path):
    """Conservative routing: .inp/.dat alone do not identify an engine."""
    path = Path(path)
    if path.is_dir():
        return 'project' if (path/'project_config.json').is_file() else None
    if not path.is_file():
        return None
    if path.suffix.lower() in {'.cif','.vasp','.extxyz'} or path.name.upper() in {'POSCAR','CONTCAR'}:return 'crystal'
    if path.suffix.lower()=='.xyz':
        with path.open(errors='replace') as stream:stream.readline();comment=stream.readline()
        if 'Lattice=' in comment:return 'crystal'
    if path.name.lower().endswith('.molcpmpass.json'):
        return 'molecule_document'
    if path.suffix.lower() in STRUCTURES:
        return 'structure'
    if path.suffix.lower() in TRAJECTORIES:
        return 'trajectory'
    if path.name == 'project_config.json':
        return 'project'
    if path.suffix.lower()=='.json':
        if path.stat().st_size>32*1024*1024:return None
        try:value=json.loads(path.read_text(encoding='utf-8'))
        except (ValueError,UnicodeError):return None
        if isinstance(value,dict) and value.get('kind')=='molcpmpass_electronic_result' and value.get('engine')=='PySCF':return 'quantum_output'
        if isinstance(value,dict) and value.get('kind')=='molcpmpass_crystal':return 'crystal'
        if isinstance(value,dict) and value.get('kind')=='molcpmpass_periodic_result':return 'periodic_result'
        if isinstance(value,dict) and value.get('kind')=='molcpmpass_interaction':return 'interaction_result'
        if isinstance(value,dict) and value.get('kind')=='molcpmpass_correlated_single_point':return 'correlated_result'
        if isinstance(value,dict) and value.get('kind')=='molcpmpass_correlated_energy_difference':return 'correlated_comparison'
        return None
    if path.suffix.lower() in {'.out','.log'}:
        if path.stat().st_size>32*1024*1024:return None
        text=path.read_text(errors='replace')
        if any(token in text for token in ('SCF Done:','Entering Gaussian','O   R   C   A','ORCA TERMINATED')) or ('CP2K' in text and 'FORCE_EVAL' in text):
            return 'quantum_output'
        return None
    if path.suffix.lower() not in {'.inp', '.in', '.dat'}:
        return None
    if path.stat().st_size > 8*1024*1024:
        return None
    text = path.read_text(encoding='utf-8-sig')
    if re.search(r'^\s*&(?:GLOBAL|FORCE_EVAL)\b', text, re.M | re.I):
        return 'qmmm'
    if re.search(r'^\s*(?:[\w.-]+:\s*)?(?:UNITS|DISTANCE|ANGLE|TORSION|METAD|PRINT|WHOLEMOLECULES|RESTRAINT)\b', text, re.M):
        return 'plumed'
    return None


class StructureHistory(QObject):
    """Bounded in-memory history for coordinates, QM marks and chemical graphs."""
    def __init__(self, page):
        super().__init__(page)
        self.page = page
        self.entries = []
        self.position = -1
        self.restoring = False
        self.saved_geometry = None
        self.saved_qm = []
        self.saved_frozen = []
        self.saved_layout = None
        self.saved_constraints = []
        self.saved_stereo_bond_preferences = []
        self.saved_geometry_centers = []
        self.saved_quantum_draft = None
        self.undo_action = self.redo_action = None
        self.reset()
        page.model.geometryChanged.connect(self.record)

    def capture(self):
        p = self.page
        return copy.deepcopy({'atoms': [asdict(a) for a in p.model.atoms],
            'source': str(p.source) if p.source else None, 'molblock': p.molblock,
            'chemical_graph': getattr(p, 'chemical_graph', None), 'smiles': p.smiles.text()})

    @staticmethod
    def signature(state):
        return hashlib.sha256(json.dumps(state, sort_keys=True).encode()).hexdigest()

    def geometry_signature(self):
        state = self.capture()
        for atom in state['atoms']:
            atom.pop('qm', None)
        # Text being typed in the builder is not yet a change to the structure.
        return self.signature({'atoms': state['atoms'], 'molblock': state['molblock']})

    @property
    def dirty(self):
        qm=[atom.qm for atom in self.page.model.atoms]
        frozen=(self.page.chemical_graph or {}).get('frozen_atom_ids',[])
        layout=(self.page.chemical_graph or {}).get('layout2d')
        constraints=(self.page.chemical_graph or {}).get('internal_constraints',[])
        stereo=(self.page.chemical_graph or {}).get('stereo_bond_preferences',[])
        centers=(self.page.chemical_graph or {}).get('geometry_centers',[])
        studio=getattr(self.page.workbench,'molecular_workspace',None)
        draft=studio.quantum_draft() if studio else None
        coordinate_draft = getattr(studio, 'coordinate_draft', None)
        return bool(self.page.model.atoms) and (coordinate_draft is not None or bool(getattr(self.page.model,'coordinate_draft',{})) or qm!=self.saved_qm or self.geometry_signature() != self.saved_geometry or sorted(frozen)!=self.saved_frozen or layout!=self.saved_layout or constraints!=self.saved_constraints or stereo!=self.saved_stereo_bond_preferences or centers!=self.saved_geometry_centers or draft!=self.saved_quantum_draft)

    def reset(self):
        self.entries = []
        self.position = -1
        self.record()
        self.mark_saved()

    def mark_saved(self):
        self.saved_geometry = self.geometry_signature()
        self.saved_qm = [atom.qm for atom in self.page.model.atoms]
        self.saved_frozen = sorted((self.page.chemical_graph or {}).get('frozen_atom_ids',[]))
        self.saved_layout = copy.deepcopy((self.page.chemical_graph or {}).get('layout2d'))
        self.saved_constraints = copy.deepcopy((self.page.chemical_graph or {}).get('internal_constraints',[]))
        self.saved_stereo_bond_preferences = copy.deepcopy((self.page.chemical_graph or {}).get('stereo_bond_preferences',[]))
        self.saved_geometry_centers = copy.deepcopy((self.page.chemical_graph or {}).get('geometry_centers',[]))
        studio=getattr(self.page.workbench,'molecular_workspace',None)
        self.saved_quantum_draft = copy.deepcopy(studio.quantum_draft()) if studio else None

    def save_binding(self):
        """Own the current document operation state without acknowledging a save."""
        studio=getattr(self.page.workbench,'molecular_workspace',None)
        return dict(document_token=getattr(self.page,'_document_token',None),
            signature=self.signature(self.capture()),
            quantum_draft=copy.deepcopy(studio.quantum_draft())if studio else None,
            coordinate_generation=getattr(studio,'coordinate_generation',None),
            pending_coordinates=getattr(studio,'coordinate_draft',None)is not None
                or bool(getattr(self.page.model,'coordinate_draft',{})))

    def checkpoint_quantum(self,draft):
        """Attach settings only to an explicit transaction, outside structural signatures."""
        if self.position<0:return
        signature,state,old_size=self.entries[self.position]
        state=copy.deepcopy(state);state['quantum_draft']=copy.deepcopy(draft)
        size=len(json.dumps(state,sort_keys=True,allow_nan=False).encode())
        if sum(e[2]for e in self.entries)-old_size+size>32*1024*1024:
            raise ValueError('撤销记录空间不足以保留完整计算设置，未改变结构')
        self.entries[self.position]=(signature,state,size)

    def check_crop_capacity(self,result,before,after,receipt=None):
        first=self.capture();first['quantum_draft']=before
        last=copy.deepcopy(first);last.update(atoms=[asdict(core.Atom(**a))for a in result['atoms']],
            molblock=result['molblock'],chemical_graph=result,smiles=result['smiles'],quantum_draft=after)
        if receipt is not None:last['crop_receipt']=copy.deepcopy(receipt)
        if sum(len(json.dumps(s,sort_keys=True,allow_nan=False).encode())for s in (first,last))>32*1024*1024:
            raise ValueError('撤销记录空间不足以保留完整裁切前后状态（32 MiB），未改变结构')

    def record(self,*,quantum_draft=None,crop_receipt=None):
        if self.restoring:
            return
        self.entries,self.position=self.recorded_entries(self.entries,self.position,self.capture(),
            quantum_draft=quantum_draft,crop_receipt=crop_receipt)
        self.update_actions()

    def recorded_entries(self,entries,position,state,*,quantum_draft=None,crop_receipt=None):
        """The same bounded history policy for a real edit and its read-only preflight."""
        entries=list(entries);state=copy.deepcopy(state)
        signature=self.signature(state)
        if position>=0 and entries[position][0]==signature:
            if quantum_draft is not None:
                _,current,old_size=entries[position];current=copy.deepcopy(current)
                current['quantum_draft']=copy.deepcopy(quantum_draft)
                size=len(json.dumps(current,sort_keys=True,allow_nan=False).encode())
                if sum(e[2]for e in entries)-old_size+size>32*1024*1024:
                    raise ValueError('撤销记录空间不足以保留完整计算设置，未改变结构')
                entries[position]=(signature,current,size)
            return entries,position
        if quantum_draft is not None:
            state['quantum_draft']=copy.deepcopy(quantum_draft)
        if crop_receipt is not None:
            state['crop_receipt']=copy.deepcopy(crop_receipt)
        encoded=json.dumps(state,sort_keys=True,allow_nan=False)
        entries=entries[:position+1]
        entries.append((signature,state,len(encoded.encode())))
        # A single very large model remains usable without retaining many copies.
        while len(entries)>1 and (len(entries)>50 or sum(e[2]for e in entries)>32*1024*1024):entries.pop(0)
        return entries,len(entries)-1

    def prospective_crop_history(self,result,before,after,receipt):
        self.check_crop_capacity(result,before,after,receipt)
        first=self.capture()
        entries,position=self.recorded_entries(self.entries,self.position,first,quantum_draft=before)
        last=copy.deepcopy(first);last.update(atoms=[asdict(core.Atom(**a))for a in result['atoms']],
            molblock=result['molblock'],chemical_graph=copy.deepcopy(result),smiles=result['smiles'])
        before_count=len(entries)
        entries,position=self.recorded_entries(entries,position,last,quantum_draft=after,crop_receipt=receipt)
        return dict(schema_version=1,position=position,states=[copy.deepcopy(e[1])for e in entries]),max(0,before_count+1-len(entries))

    def update_actions(self):
        if self.undo_action:
            self.undo_action.setEnabled(self.position > 0)
            self.redo_action.setEnabled(self.position+1 < len(self.entries))

    def export_crop_history(self,draft):
        if not any('crop_receipt'in e[1]for e in self.entries):return None
        states=[copy.deepcopy(e[1])for e in self.entries]
        current=self.capture()
        if 'crop_receipt'in states[self.position]:current['crop_receipt']=states[self.position]['crop_receipt']
        current['quantum_draft']=copy.deepcopy(draft);states[self.position]=current
        if sum(len(json.dumps(s,sort_keys=True,allow_nan=False).encode())for s in states)>32*1024*1024:
            raise ValueError('裁切历史超过 32 MiB')
        return dict(schema_version=1,position=self.position,states=states)

    def install_crop_history(self,history,path):
        states=copy.deepcopy(history['states']);position=history['position']
        states[position]['source']=str(path)
        entries=[]
        for state in states:
            structural={k:v for k,v in state.items()if k not in ('quantum_draft','crop_receipt')}
            entries.append((self.signature(structural),state,len(json.dumps(state,sort_keys=True,allow_nan=False).encode())))
        self.restoring=True
        try:
            self.entries=entries;self.position=position
            self.restore_state(states[position])
        finally:self.restoring=False
        self.mark_saved();self.update_actions()

    def restore_state(self,state):
        p=self.page
        p.source=Path(state['source'])if state['source']else None
        p.molblock=state['molblock'];p.chemical_graph=copy.deepcopy(state['chemical_graph'])
        p.smiles.setText(state['smiles']);p.model.replace([core.Atom(**a)for a in state['atoms']])
        p._document_token+=1;p.render()
        studio=getattr(p.workbench,'molecular_workspace',None)
        if studio:
            studio.cancel_drawing()
            if 'quantum_draft'in state:studio.restore_quantum_draft(state['quantum_draft'])
            studio.refresh()

    def move(self, delta):
        target = self.position + delta
        if not 0 <= target < len(self.entries):
            return
        state = copy.deepcopy(self.entries[target][1])
        studio=getattr(self.page.workbench,'molecular_workspace',None)
        if studio:
            try:
                if 'quantum_draft'in state:studio.check_quantum_draft(state['quantum_draft'],complete=True)
                else:studio.order_options_for(state.get('chemical_graph')or {})
                if 'quantum_draft'in self.entries[self.position][1] or 'quantum_draft'in state:
                    self.checkpoint_quantum(studio.quantum_draft())
            except ValueError as exc:self.page.workbench.notice(str(exc));return
        self.restoring = True
        try:
            self.position = target
            self.restore_state(state)
        finally:
            self.restoring = False
        self.update_actions()

    def confirm_replace(self):
        if not self.dirty:return True
        studio=getattr(self.page.workbench,'molecular_workspace',None)
        title='保留结构修改'
        parts=['当前分子工作档案有尚未保存的修改。继续会放弃这些修改。']
        if studio and hasattr(studio,'_document_save_snapshot'):
            try:
                studio._document_save_snapshot()
                parts.append('需要保留时，请先取消并保存分子工作档案。')
            except (OSError,ValueError,TypeError,KeyError,RecursionError)as exc:
                parts.extend([str(exc),'几何和原子选择导出只保留部分数据；继续将放弃尚未保存的修改。'])
        else:parts.append('需要保留时，请先取消并保存分子工作档案。')
        presentation=getattr(getattr(self.page.workbench,'window',None),'presentation',None)
        if presentation is not None and presentation.language=='en':
            title=presentation.english(title);parts=[presentation.english(text)for text in parts]
        return QMessageBox.question(self.page,title,'\n'.join(parts),
            QMessageBox.Discard|QMessageBox.Cancel,QMessageBox.Cancel)==QMessageBox.Discard


class DesktopInteraction(QObject):
    def __init__(self, workbench, preferences):
        super().__init__(workbench.window)
        self.wb = workbench
        self.window = workbench.window
        self.path = Path(preferences)
        self.commands = {}
        self.recent = []
        self.restoring = False
        self.palette = None
        self.pane_sizes = {'body': [220,1200], 'structure': [360,1000]}
        self.menu = self.window.menuBar().addMenu('快捷操作')
        self.recent_menu = self.menu.addMenu('最近打开')
        self.add('open', '打开文件…', 'Ctrl+O', self.open_dialog, 'open import 导入 文件')
        self.add('palette', '查找操作…', 'Ctrl+K', self.show_palette, 'search command 搜索 命令')
        self.add('save_structure', '导出当前几何…', 'Ctrl+Shift+S', self.wb.structure.save, 'save export 保存 导出', structure=True)
        self.add('fit', '模型居中', 'Ctrl+0', self.wb.structure.fit_view, 'fit center 相机 居中', structure=True)
        self.add('focus_atoms', '筛选原子', 'Ctrl+F', self.focus_atoms, 'filter atom 原子 残基', structure=True)
        self.add('undo', '撤销结构编辑', 'Ctrl+Z', lambda: self.wb.structure.history.move(-1), 'undo 撤销', structure=True, table=True)
        self.add('redo', '重做结构编辑', 'Ctrl+Shift+Z', lambda: self.wb.structure.history.move(1), 'redo 重做', structure=True, table=True)
        history = self.wb.structure.history
        history.undo_action, history.redo_action = self.commands['undo'][0], self.commands['redo'][0]
        history.update_actions()
        for number, label, target in [(1, '项目总览', 'overview'), (2, '结构工作台', 'structure'),
                (3, 'QM/MM · CP2K', 'qmmm'), (4, 'PLUMED', 'plumed'), (5, '任务与日志', 'tasks')]:
            self.add('page_'+target, label, 'Alt+'+str(number), lambda t=target: self.wb.navigate(t), 'navigate 导航 '+target)
        self.add('navigation', '显示 / 隐藏导航栏', 'F9', self.toggle_navigation, 'layout panel 面板 布局')
        self.add('atom_panel', '显示 / 隐藏原子表', 'Ctrl+Shift+Space', self.toggle_atoms, 'layout canvas 视图 原子表', structure=True)
        self.add('reset_layout', '恢复默认布局', '', self.reset_layout, 'reset layout 布局 重置')
        self.add('shortcuts', '快捷键与鼠标操作', '', self.show_shortcuts, 'help keyboard mouse 帮助 快捷键 鼠标')
        if hasattr(self.wb,'materials'):self.wb.materials.install_shortcuts(self)
        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.timeout.connect(self.save_layout)
        for split in (self.wb.body_splitter, self.wb.structure.splitter):
            split.splitterMoved.connect(lambda *_: self.timer.start(400))
        self.wb.project_toggle.toggled.connect(lambda *_: self.timer.start(400))
        self.window.centralWidget().setAcceptDrops(True)
        if self.wb.structure.web:
            self.wb.structure.web.setAcceptDrops(True)
        # Restrict filters to known widgets. A QApplication-wide Python filter
        # forces wrappers for transient QtQuick/WebEngine internals and can
        # recurse inside PySide's wrapper creation on this runtime.
        self.drop_targets = [self.window, *self.window.findChildren(QWidget)]
        for widget in self.drop_targets:
            widget.installEventFilter(self)
        self.restore_layout()
        self.rebuild_recent()
        self.wb.structure.toolbar.addSeparator()
        for key in ('undo', 'redo', 'fit', 'atom_panel'):
            self.wb.structure.toolbar.addAction(self.commands[key][0])
        self.wb.structure.toolbar.addAction(self.commands['palette'][0])
        self.wb.navigation.setToolTip('Alt+1 总览 · Alt+2 结构 · Alt+3 QM/MM · Alt+4 PLUMED · Alt+5 任务 · F9 隐藏')

    def add(self, key, label, shortcut, callback, keywords, structure=False, table=False):
        action = QAction(label, self.window)
        if shortcut:
            action.setShortcut(QKeySequence(shortcut))
        if structure:
            host = self.wb.structure.table if table else self.wb.structure
            action.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        else:
            host = self.window
        host.addAction(action)
        action.setToolTip(label + (' ('+shortcut+')' if shortcut else ''))
        action.triggered.connect(lambda _=False: callback())
        self.menu.addAction(action)
        self.commands[key] = (action, callback, keywords, structure)
        return action

    def focus_atoms(self):
        self.wb.structure.atom_panel.show()
        self.wb.structure.filter.setFocus()
        self.wb.structure.filter.selectAll()

    def toggle_navigation(self):
        self.save_layout()
        self.wb.navigation.setVisible(self.wb.navigation.isHidden())
        self.save_layout()

    def toggle_atoms(self):
        self.save_layout()
        panel = self.wb.structure.atom_panel
        panel.setVisible(panel.isHidden())
        self.save_layout()

    def show_palette(self):
        if self.palette is not None:
            self.palette.raise_()
            self.palette.activateWindow()
            return
        dialog = QDialog(self.window)
        self.palette = dialog
        dialog.setWindowTitle('查找操作')
        dialog.resize(580, 430)
        layout = QVBoxLayout(dialog)
        field = QLineEdit()
        field.setPlaceholderText('输入操作名称、英文关键词或快捷键…')
        layout.addWidget(field)
        items = QListWidget()
        layout.addWidget(items)
        layout.addWidget(QLabel('↑ / ↓ 选择 · Enter 执行 · Esc 关闭'))
        def populate(text=''):
            items.clear()
            for key, (action, _, keywords, _) in self.commands.items():
                label = action.text()+'    '+action.shortcut().toString()
                if text.casefold() not in (label+' '+keywords).casefold():
                    continue
                item = QListWidgetItem(label)
                item.setData(Qt.UserRole, key)
                if not action.isEnabled():
                    item.setFlags(item.flags() & ~Qt.ItemIsEnabled)
                items.addItem(item)
            for row in range(items.count()):
                if items.item(row).flags() & Qt.ItemIsEnabled:
                    items.setCurrentRow(row)
                    break
        def run(item=None):
            item = item or items.currentItem()
            if not item or not item.flags() & Qt.ItemIsEnabled:
                return
            key = item.data(Qt.UserRole)
            _, callback, _, structure = self.commands[key]
            dialog.accept()
            if structure:
                self.wb.navigate('structure')
            callback()
        # Keep typing in the search box while using arrows to choose a command.
        def search_key(event):
            if event.key() in (Qt.Key_Down, Qt.Key_Up):
                delta = 1 if event.key() == Qt.Key_Down else -1
                for row in range(items.currentRow()+delta, items.count() if delta > 0 else -1, delta):
                    if items.item(row).flags() & Qt.ItemIsEnabled:
                        items.setCurrentRow(row)
                        break
            else:
                QLineEdit.keyPressEvent(field, event)
        field.keyPressEvent = search_key
        field.textChanged.connect(populate)
        field.returnPressed.connect(run)
        items.itemActivated.connect(run)
        populate()
        field.setFocus()
        try:
            dialog.exec()
        finally:
            self.palette = None

    def open_dialog(self):
        paths, _ = QFileDialog.getOpenFileNames(self.window, '打开分子、计算输入或轨迹', '',
            '支持的文件 (*.molcpmpass.json *.molcpmpass-crystal.json *.cif *.vasp *.extxyz POSCAR CONTCAR *.pdb *.gro *.xyz *.sdf *.mol *.mol2 *.inp *.in *.dat *.out *.log *.xtc *.trr *.dcd project_config.json);;所有文件 (*)')
        if paths:
            self.open_paths(paths)

    def open_paths(self, names):
        try:
            paths = list(dict.fromkeys(str(Path(n).expanduser().resolve()) for n in names))
            if not paths or len(paths) > 64:
                raise ValueError('一次请选择 1–64 个文件')
            kinds = {p: file_kind(p) for p in paths}
            if any(kind is None for kind in kinds.values()):
                raise ValueError('无法识别或不支持的文件：\n'+'\n'.join(p for p,k in kinds.items() if k is None))
            traj = [p for p,k in kinds.items() if k == 'trajectory']
            topology = [p for p in paths if Path(p).suffix.lower() in {'.pdb', '.gro'}]
            if len(traj) == 1 and len(paths) == len(traj)+len(topology) and len(topology) <= 1:
                if topology:
                    self.window.viewer_primary_struct_input.setText(topology[0])
                self.window.viewer_primary_traj_input.setText(traj[0])
                self.wb.navigate('legacy:4')
                self.wb.status.setText('已填入轨迹文件；核对配套结构后点击原有载入按钮。')
                for p in paths:
                    self.remember(p)
                return True
            if len(paths) > 1:
                name, ok = QInputDialog.getItem(self.window, '选择要打开的文件',
                    '本次文件不是唯一的结构 / 轨迹配对，请明确选择一个文件打开：', paths, 0, False)
                if not ok:
                    return False
            else:
                name = paths[0]
            kind = kinds[name]
            if kind in {'crystal','periodic_result'}:
                self.wb.navigate('materials')
                ok=self.wb.materials.open_path(name) if kind=='crystal' else self.wb.materials.import_result(name)
                if ok:self.remember(name)
                return bool(ok)
            if kind == 'molecule_document':
                self.wb.navigate('structure')
                return self.wb.molecular_workspace.open_document(name)
            if kind == 'structure':
                self.wb.navigate('structure')
                return self.wb.structure.load(name)
            if kind == 'quantum_output':
                self.wb.navigate('structure')
                if not self.wb.molecular_workspace.import_quantum_output(name):return False
                self.remember(name)
                return True
            if kind == 'interaction_result':
                self.wb.navigate('structure')
                if not self.wb.molecular_workspace.open_interaction_result(name):return False
                self.remember(name);return True
            if kind == 'correlated_result':
                self.wb.navigate('structure')
                if not self.wb.molecular_workspace.open_correlated_result(name):return False
                self.remember(name);return True
            if kind == 'correlated_comparison':
                self.wb.navigate('structure')
                if not self.wb.molecular_workspace.open_correlated_comparison(name):return False
                self.remember(name);return True
            if kind in {'qmmm', 'plumed'}:
                page = self.wb.qmmm if kind == 'qmmm' else self.wb.plumed
                if page.editor.document().isModified() and page.editor.toPlainText().strip():
                    if QMessageBox.question(self.window, '保留输入修改', '当前输入有修改，是否放弃并打开所选文件？',
                            QMessageBox.Discard | QMessageBox.Cancel, QMessageBox.Cancel) != QMessageBox.Discard:
                        return False
                text = Path(name).read_text(encoding='utf-8-sig')
                page.input_source = Path(name)
                page.editor.setPlainText(text)
                page.editor.document().setModified(False)
                self.wb.navigate(kind)
            elif kind == 'project':
                path = Path(name)
                config = path/'project_config.json' if path.is_dir() else path
                self.window.load_project_config_file(config, project_override=str(config.parent))
                self.wb.navigate('overview')
            else:
                raise ValueError('请将一条轨迹和它唯一对应的 PDB/GRO 一起拖入')
            self.remember(name)
            self.wb.status.setText('已打开：'+name)
            return True
        except (OSError, ValueError, UnicodeError) as error:
            self.wb.notice(str(error))
            return False

    def remember(self, path):
        path = str(Path(path).resolve())
        self.recent = ([path]+[p for p in self.recent if p != path])[:12]
        self.rebuild_recent()
        self.save_layout()

    def rebuild_recent(self):
        self.recent_menu.clear()
        for path in self.recent:
            action = self.recent_menu.addAction(Path(path).name)
            action.setToolTip(path)
            action.setStatusTip(path)
            action.setEnabled(Path(path).exists())
            action.triggered.connect(lambda _=False,p=path: self.open_paths([p]))
        if not self.recent:
            self.recent_menu.addAction('尚未打开文件').setEnabled(False)

    def reset_layout(self):
        self.wb.navigation.show()
        self.wb.project_toggle.setChecked(False)
        self.wb.structure.atom_panel.show()
        self.wb.body_splitter.setSizes([220, 1200])
        self.wb.structure.splitter.setSizes([360, 1000])
        if hasattr(self.wb,'molecular_workspace'):
            self.wb.molecular_workspace.vertical_splitter.setSizes([600,230])
        self.save_layout()

    def restore_layout(self):
        self.restoring = True
        try:
            value = json.loads(self.path.read_text(encoding='utf-8'))
            if not isinstance(value, dict) or value.get('schema_version') != 1:
                return
            self.recent = [p for p in value.get('recent', []) if isinstance(p, str)][:12]
            for split, key in [(self.wb.body_splitter, 'body'), (self.wb.structure.splitter, 'structure')]:
                sizes = value.get(key)
                if isinstance(sizes, list) and len(sizes) == 2 and all(type(v) is int and 0 < v < 20000 for v in sizes):
                    split.setSizes(sizes)
                    self.pane_sizes[key] = sizes
            self.wb.navigation.setVisible(value.get('navigation_visible') is not False)
            self.wb.structure.atom_panel.setVisible(value.get('atoms_visible') is not False)
            self.wb.project_toggle.setChecked(value.get('project_visible') is not False)
            if isinstance(value.get('geometry'), str) and len(value['geometry']) < 4096:
                self.window.restoreGeometry(QByteArray.fromBase64(value['geometry'].encode()))
        except (OSError, ValueError, TypeError):
            pass
        finally:
            self.restoring = False

    def save_layout(self):
        if self.restoring:
            return
        try:
            for split, key in [(self.wb.body_splitter, 'body'), (self.wb.structure.splitter, 'structure')]:
                sizes = split.sizes()
                if all(v > 0 for v in sizes):
                    self.pane_sizes[key] = sizes
            # A separate file cannot overwrite language or scientific preferences.
            core.atomic_json(self.path, {'schema_version': 1, 'recent': self.recent,
                'body': self.pane_sizes['body'], 'structure': self.pane_sizes['structure'],
                'navigation_visible': not self.wb.navigation.isHidden(),
                'atoms_visible': not self.wb.structure.atom_panel.isHidden(),
                'project_visible': self.wb.project_toggle.isChecked(),
                'molecular_splitter':self.wb.molecular_workspace.vertical_splitter.sizes() if hasattr(self.wb,'molecular_workspace') else None,
                'geometry': bytes(self.window.saveGeometry().toBase64()).decode()})
        except OSError as error:
            self.wb.status.setText('界面偏好未保存：'+str(error))

    def show_shortcuts(self):
        english = getattr(getattr(self.window, 'presentation', None), 'language', 'zh_CN') == 'en'
        lines = ['Mouse: left drag rotates; wheel zooms; right drag pans; click selects; Ctrl+click toggles selection.',
            'Measure distance, angle or torsion in atom selection order.',
            'Undo shortcuts apply in the atom table and molecular canvas. Text fields retain their own undo.',
            'Move atoms: select the canvas edit mode; release commits, Esc cancels. Frozen atoms stay fixed.',
            'Geometry and constraints: select 2/3/4 atoms in order, then open Model → Geometry and constraints.',
            'Quantum calculation: choose PySCF and specify charge/multiplicity. Results → Vibration preview plays actual normal modes.', ''] if english else [
            '鼠标：左键旋转；滚轮缩放；右键平移；单击原子定位表格；Ctrl+单击追加选择。',
            '原子表可多选；按选择顺序测量距离、角度或二面角。',
            '撤销 / 重做快捷键在原子表和分子画布中生效；文本框继续使用自身的撤销。',
            '画布右上角可切换移动原子：松开提交，Esc 取消；冻结原子不会移动。',
            '按顺序选择 2/3/4 个原子，在“建模 → 几何与约束”编辑键长、键角、二面角或保存优化约束。',
            '在“量化计算”选择 PySCF，并明确总电荷和多重度；真实正常模式可在“计算结果 → 振动预览”播放。', '']
        lines.extend(a.text()+'    '+a.shortcut().toString() for a,_,_,_ in self.commands.values() if not a.shortcut().isEmpty())
        self.wb.show_text('Keyboard and mouse' if english else '快捷键与鼠标操作', '\n'.join(lines))

    def eventFilter(self, watched, event):
        if not isinstance(watched, QWidget) or watched.window() is not self.window:
            return False
        if event.type() in (QEvent.DragEnter, QEvent.DragMove, QEvent.Drop) and event.mimeData().hasUrls():
            urls = event.mimeData().urls()
            local = urls and all(u.isLocalFile() for u in urls)
            if local:
                event.setDropAction(Qt.CopyAction)
                event.accept()
                if event.type() == QEvent.Drop:
                    self.open_paths([u.toLocalFile() for u in urls])
            else:
                event.ignore()
            return True
        if watched is self.window and event.type() == QEvent.Close:
            if self.wb.controller.busy() or self.window.runner.is_running():
                return False
            if self.wb.pending:
                self.wb.notice('结构或数据读取仍在进行，请等待完成后再关闭窗口');event.ignore();return True
            if not self.wb.structure.history.confirm_replace():
                event.ignore()
                return True
            if hasattr(self.wb,'materials') and not self.wb.materials.confirm_replace():event.ignore();return True
            self.save_layout()
        return False


def install(workbench, preferences):
    if not hasattr(workbench, 'desktop'):
        workbench.desktop = DesktopInteraction(workbench, preferences)
    return workbench.desktop
