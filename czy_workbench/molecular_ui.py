"""Canvas-centred modeling and computation over the existing structure owner."""
from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path
import uuid

from PySide6.QtCore import Qt, Signal, QPointF, QTimer,QItemSelection,QItemSelectionModel,QMimeData
from PySide6.QtGui import QColor, QFont, QPen, QBrush
from PySide6.QtWidgets import (QWidget,QGraphicsView,QGraphicsScene,QGraphicsEllipseItem,
    QVBoxLayout,QHBoxLayout,QFormLayout,QLabel,QComboBox,QLineEdit,QPushButton,
    QSpinBox,QTabWidget,QSplitter,QPlainTextEdit,QFileDialog,QTableWidget,
    QTableWidgetItem,QHeaderView,QAbstractItemView,QScrollArea,QToolBar,QMessageBox,QToolButton,QMenu,QInputDialog,QApplication)

from . import core
from .molecular_quantum import build_input,cp2k_coordinates,read_quantum_output,snapshot_quantum_output,remap_quantum_atom_order,validate_quantum_draft
from .electronic_paths import validate_scan_report
from .molecular_canvas import MoleculeCanvas
from .molecular_geometry import (normalize_constraints,constraint_observations,rigid_selection,layout_edit,
    optimization_scope,validate_optimization_scope_result,geometry_cleanup_source)
from .molecular_drawing import RING_TEMPLATES
from .molecular_bonds import is_covalent_single
from .research import ELEMENT_SYMBOLS
from .electronic_masses import MAX_ISOTOPE_NUMBER
from .molecular_backend import (ATOM_LABEL_FIELDS, remap_new_serials, _has_periodic_metadata,
    _hydrogen_inference_options, GENERATION_POLICY_JOINT, GEOMETRY_REFERENCE_DECLARED_INTERNAL,electronic_settings_identity)
from .molecular_fragments import MIME as FRAGMENT_MIME, MAX_BYTES as FRAGMENT_MAX_BYTES, validate_transfer_metadata,encode_crop_history,decode_crop_history,_check_crop_context

FRAGMENT_GENERATION_SCOPE = '片段间位置仅用于构建，尚未进行相互作用能量优化'
IMPROPER_TRANSFORM_SCOPE = '立体标签按当前三维坐标更新；此操作未执行能量优化。'
REORDER_SCOPE = '仅调整原子顺序，坐标和连接保持不变；旧计算保留原始编号。'


def _default_reference_notice(observations):
    count=observations.get('violated_pair_count')if isinstance(observations,dict)else None
    return f'{count} 对原子距离偏离默认构建参考'if type(count)is int and count>0 else ''


class MolecularWorkspace(QWidget):
    quantumDraftChanged=Signal()

    @property
    def quantum_options(self):return self._quantum_options

    @quantum_options.setter
    def quantum_options(self,value):
        self._quantum_options=value
        self.quantumDraftChanged.emit()

    def __init__(self,wb):
        super().__init__(wb.structure)
        self.wb=wb;self.page=wb.structure;self.job=None;self.last_result=None
        self.coordinate_draft = None
        self.coordinate_generation = 0
        self.coordinate_worker = None
        self.coordinate_apply_requested = False
        self.coordinate_error = ''
        self.coordinate_timer = QTimer(self)
        self.coordinate_timer.setSingleShot(True)
        self.coordinate_timer.timeout.connect(self.drain_coordinate_edits)
        self.frames=[];self.frame_stamp=None;self.quantum_bundle=None;self.external_result=None
        self.result_mode='none';self.quantum_display_stamp=None
        self.computed_signature=None
        self.electronic_graph=None
        self.electronic_atom_ids=[]
        self.drawing_anchor=None;self.connect_anchor=None
        self.draw_queue=[];self.drawing_busy=False;self.draw_expected=None;self.draw_stamps=set()
        self.draw_last_stamp=None
        self.controls=[]
        self.geometry_dialog=None
        self.coordination_dialog=None
        self.stereo_rebuild_dialog=None
        self.vibration_dialog=None
        self.fragment_dialog=None
        self.fragment_library_dialog=None
        self.quantum_options={};self.options_dialog=None;self.scan_options_dialog=None
        self.scan_adoption_result=None;self.scan_adoption_stamp=None
        self.field_dialog=None;self.spectrum_dialog=None;self.scan_results_dialog=None;self.neb_options_dialog=None;self.irc_options_dialog=None;self.path_view_dialog=None
        page=self.page
        self.view_tabs=QTabWidget()
        old=page.splitter.replaceWidget(1,self.view_tabs)
        self.view_tabs.addTab(old,'三维视图')
        self.canvas=MoleculeCanvas()
        self.view_tabs.addTab(self.canvas,'二维绘图')
        self.drag_mode=QComboBox();self.drag_mode.addItems(['选择','移动原子','绘制原子/键','连接原子','替换元素','删除','放置环','实楔键','虚楔键','框选','移动选区'])
        self.drag_mode.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self.drag_mode.setToolTip('移动原子：左键拖动原子，松开提交；Esc 取消预览。冻结原子不会移动。')
        self.view_tabs.setCornerWidget(self.drag_mode)
        self.drag_mode.currentIndexChanged.connect(self.update_drag_mode)
        self.view_tabs.currentChanged.connect(self.update_drag_mode)
        if page.web:
            page.bridge.geometryProposed.connect(self.accept_drag)
            page.bridge.buildProposed.connect(self.accept_build_pick)
            page.bridge.geometrySiteSelected.connect(self.accept_geometry_site)
            page.bridge.selectionProposed.connect(self.accept_viewer_selection)
            page.web.loadFinished.connect(lambda *_:self.update_drag_mode())
        self.canvas.atomClicked.connect(page.pick)
        self.canvas.groupSelected.connect(self.select_canvas_group)
        self.canvas.portClicked.connect(self.select_geometry_site)
        self.canvas.gesture.connect(self.canvas_gesture)
        self.canvas.cancelled.connect(self.cancel_drawing)
        self.canvas.deleteRequested.connect(self.erase_selected)
        self.tabs=QTabWidget()
        self.tabs.setMinimumHeight(195)
        self.tabs.setMaximumHeight(390)
        self.identity=QLabel('当前分子：尚未载入')
        self.identity.setWordWrap(True)
        page.layout().insertWidget(1,self.identity)
        # The shared identity line replaces the old descriptive banner.
        description=page.layout().itemAt(2).widget()
        if isinstance(description,QLabel):description.hide()
        old_group=page.smiles.parentWidget()
        page.layout().removeWidget(old_group)
        page.layout().removeWidget(page.splitter)
        vertical=QSplitter(Qt.Vertical)
        vertical.addWidget(page.splitter);vertical.addWidget(self.tabs)
        vertical.setStretchFactor(0,1);vertical.setStretchFactor(1,0);vertical.setSizes([600,230])
        self.vertical_splitter=vertical
        page.layout().insertWidget(page.layout().count()-1,vertical,1)
        self.build_model_page(old_group)
        self.build_optimization_page()
        self.build_quantum_page()
        self.build_results_page()
        first=page.toolbar.actions()[0]
        from PySide6.QtGui import QAction
        self.new_action=QAction('新建分子',self);self.new_action.triggered.connect(self.new_molecule)
        self.generate_action=QAction('生成三维',self);self.generate_action.triggered.connect(self.generate_3d)
        page.toolbar.insertAction(first,self.new_action);page.toolbar.insertAction(first,self.generate_action)
        self.build_coordinate_controls()
        page.model.coordinate_editor = self.propose_coordinate_edit
        page.model.geometryChanged.connect(self.refresh)
        page.table.selectionModel().selectionChanged.connect(self.selection_changed)
        wb.controller.changed.connect(self.job_changed)
        self.refresh()
        self.update_drag_mode()

    def scroll_tab(self,widget,label):
        scroll=QScrollArea();scroll.setWidgetResizable(True);scroll.setWidget(widget)
        self.tabs.addTab(scroll,label)

    def action(self,toolbar,label,callback):
        action=toolbar.addAction(label);action.triggered.connect(lambda _=False:callback())
        return action

    def toolbar(self):
        bar=QToolBar();bar.setToolButtonStyle(Qt.ToolButtonTextOnly)
        from PySide6.QtWidgets import QSizePolicy
        bar.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Fixed)
        bar.setStyleSheet('QToolButton#qt_toolbar_ext_button { padding:2px; min-width:20px; }')
        return bar

    def build_model_page(self,old_group):
        host=QWidget();layout=QVBoxLayout(host)
        old_tools=old_group.findChild(QToolBar)
        old_group.setParent(host);old_group.hide()
        entry=self.toolbar();entry.addWidget(QLabel('SMILES'));entry.addWidget(self.page.smiles)
        self.action(entry,'构建三维',self.page.build_molecule)
        more=QToolButton();more.setText('更多工具');more.setPopupMode(QToolButton.InstantPopup)
        menu=QMenu(more)
        if old_tools:menu.addActions(old_tools.actions()[1:])
        menu.addSeparator();self.copy_hydrogens_action=menu.addAction('复制时包含末端氢')
        self.copy_hydrogens_action.setCheckable(True);self.copy_hydrogens_action.setChecked(True)
        more.setMenu(menu);entry.addWidget(more)
        bar=self.toolbar();layout.addWidget(bar)
        self.element=QComboBox();self.element.addItems(['C','N','O','H','S','P','F','Cl','Br','I','B','Si'])
        self.element.addItems([symbol for symbol in ELEMENT_SYMBOLS if self.element.findText(symbol)<0])
        self.element.setToolTip('元素符号定义原子序数；同位素、形式电荷和电子态需分别设置。金属不会自动补成氢化物。')
        bar.addWidget(QLabel('元素 '));bar.addWidget(self.element)
        self.action(bar,'几何位点',self.show_coordination_tools)
        self.action(menu,'替换所选元素',lambda:self.edit('element',element=self.element.currentText()))
        self.action(menu,'删除所选原子',self.erase_selected)
        self.bond_order=QComboBox();self.bond_order.addItems(['单键','双键','三键','断键','配位键（供体→受体）'])
        self.bond_order.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self.bond_order.setToolTip('配位键的起点是供体，终点是受体；不会按普通单键扣减供体的氢。')
        bar.addWidget(QLabel(' 连接 '));bar.addWidget(self.bond_order)
        self.action(menu,'设置所选两原子成键',lambda:self.connect_selected())
        from PySide6.QtWidgets import QCheckBox
        self.show_h=QCheckBox('显示氢');bar.addWidget(self.show_h)
        self.show_h.toggled.connect(lambda value:(setattr(self.canvas,'show_hydrogens',value),self.selection_changed()))
        self.charge=QSpinBox();self.charge.setRange(-8,8);self.charge.setPrefix('形式电荷 ');bar.addWidget(self.charge)
        self.action(bar,'设置原子电荷',lambda:self.edit('charge',charge=self.charge.value()))
        self.isotope_action=self.action(bar,'设置原子核素…',self.set_isotope)
        ring_bar=self.toolbar();layout.addWidget(ring_bar)
        self.ring_template=QComboBox()
        self.ring_template.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        for key,spec in RING_TEMPLATES.items():
            self.ring_template.addItem(spec['label'],key)
        ring_bar.addWidget(QLabel('环模板 '));ring_bar.addWidget(self.ring_template)
        self.ring_connection=QComboBox()
        self.ring_connection.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        for label,key in [('单键接入','attach'),('共用原子（螺环）','spiro'),('共用键（稠环）','fused')]:
            self.ring_connection.addItem(label,key)
        ring_bar.addWidget(self.ring_connection)
        self.ring_port=QComboBox();self.ring_port.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        ring_bar.addWidget(QLabel('接入位置 '));ring_bar.addWidget(self.ring_port)
        self.ring_reverse=QCheckBox('反向接入');ring_bar.addWidget(self.ring_reverse)
        self.ring_template.currentIndexChanged.connect(self.update_ring_ports)
        self.ring_connection.currentIndexChanged.connect(self.update_ring_ports)
        self.ring_port.setToolTip('编号按模板环顺序；共用原子的元素与形式电荷必须匹配，不会自动替换。')
        self.ring_reverse.setToolTip('交换模板共用键两端与现有键的对应关系；只适用于共用键接入。')
        self.update_ring_ports()
        self.fragment=QComboBox()
        for key,label in [('methyl','甲基'),('hydroxyl','羟基'),('amino','氨基'),('carbonyl','醛基'),
                ('carboxyl','羧基'),('amide','酰胺基'),('phenyl','苯基'),('pyridyl','吡啶基'),
                ('cyclohexyl','环己基'),('ethyl','乙基'),('fluoro','氟'),('chloro','氯')]:
            self.fragment.addItem(label,key)
        bar2=self.toolbar();layout.addWidget(bar2)
        self.copy_selection_action=self.action(bar2,'复制选区',self.copy_selection)
        self.extract_selection_action=self.action(bar2,'提取选区…',self.extract_selection)
        self.paste_fragment_action=self.action(bar2,'粘贴片段…',self.paste_fragment)
        self.fragment_library_action=self.action(bar2,'个人片段库…',self.show_fragment_library)
        for action in [self.copy_selection_action,self.extract_selection_action]:
            action.setToolTip('默认包含相连末端氢；可在更多工具中关闭。原文档保持不变。')
        bar2.addSeparator();bar2.addWidget(self.fragment)
        self.action(bar2,'替换末端氢',lambda:self.edit('attach_fragment',fragment=self.fragment.currentData()))
        self.action(bar2,'生成三维并补氢',self.generate_3d)
        self.action(bar2,'冻结所选原子',lambda:self.freeze(True))
        self.action(bar2,'解除全部冻结',lambda:self.freeze(False))
        self.action(bar2,'几何与约束',self.show_geometry_tools)
        self.action(bar2,'选区变换',lambda:self.show_geometry_tools(tab=1))
        self.action(bar2,'空间裁切',lambda:self.show_geometry_tools(tab=3))
        self.stereo_configuration=QComboBox();self.stereo_configuration.addItems(['R','S','E','Z','r','s'])
        self.stereo_configuration.setToolTip('R/S：选择一个四面体中心；E/Z：选择双键两端。编辑会改变实际三维构型，尚未优化。')
        bar2.addWidget(self.stereo_configuration)
        self.stereo_action=self.action(bar2,'设置构型',self.set_stereo_configuration)
        self.action(bar2,'环与笼立体重建',self.show_stereo_rebuild)
        layout.addWidget(entry)
        self.model_note=QLabel('点击“新建分子”，选择元素后即可在画布上绘制。')
        self.model_note.setWordWrap(True);layout.addWidget(self.model_note)
        note=QLabel('二维：单击空白接入原子，拖动连键；Esc 断开连续绘制。三维：选择“绘制原子/键”，点击原子可接入新原子。')
        host.setToolTip(note.text());note.deleteLater()
        self.scroll_tab(host,'建模')

    def build_optimization_page(self):
        host=QWidget();form=QFormLayout(host)
        self.method=QComboBox()
        for value in ['auto','MMFF94','MMFF94s','UFF']:self.method.addItem(value,value)
        self.max_steps=QSpinBox();self.max_steps.setRange(1,5000);self.max_steps.setValue(500)
        self.conformer_count=QSpinBox();self.conformer_count.setRange(1,100);self.conformer_count.setValue(20)
        self.seed=QSpinBox();self.seed.setRange(1,2147483647);self.seed.setValue(20261104)
        form.addRow('分子力场',self.method);form.addRow('整理与优化步数上限',self.max_steps)
        form.addRow('构象尝试数',self.conformer_count);form.addRow('构象随机种子',self.seed)
        bar=self.toolbar();self.action(bar,'优化当前分子',lambda:self.start_model_job('model_optimize'))
        self.action(bar,'构象搜索与能量比较',lambda:self.start_model_job('model_conformers'))
        self.action(bar,'停止当前分子计算',self.stop_job);form.insertRow(0,bar)
        local=self.toolbar()
        self.optimize_selection_action=self.action(local,'整理选区',self.optimize_selected)
        self.optimize_outside_action=self.action(local,'整理非选区',lambda:self.optimize_selected(invert=True))
        for action in [self.optimize_selection_action,self.optimize_outside_action]:
            action._molecular_scope_tooltip='仅移动指定范围内未冻结的原子；保留整分子的力场相互作用和永久冻结设置。'
            action.setToolTip(action._molecular_scope_tooltip)
        self.geometry_cleanup_button=QToolButton();self.geometry_cleanup_button.setText('几何整理')
        self.geometry_cleanup_button.setPopupMode(QToolButton.InstantPopup)
        menu=QMenu(self.geometry_cleanup_button)
        self.cleanup_all_action=menu.addAction('全部原子',lambda:self.clean_geometry())
        self.cleanup_selection_action=menu.addAction('当前选区',lambda:self.clean_geometry(scope='selection'))
        self.cleanup_outside_action=menu.addAction('选区以外',lambda:self.clean_geometry(scope='outside'))
        for action in [self.geometry_cleanup_button,self.cleanup_all_action,self.cleanup_selection_action,self.cleanup_outside_action]:
            action._molecular_scope_tooltip='按连接关系与已声明的配位几何整理坐标，保留冻结与内坐标约束；不计算物理能量，也不代表能量优化。'
            action.setToolTip(action._molecular_scope_tooltip)
        self.geometry_cleanup_button.setMenu(menu);local.addWidget(self.geometry_cleanup_button)
        form.insertRow(1,local)
        self.optimization_status=QLabel('建模后可先进行几何整理，再选择力场或电子结构方法优化。')
        self.optimization_status.setWordWrap(True);form.addRow(self.optimization_status)
        self.scroll_tab(host,'几何优化')

    def build_quantum_page(self):
        host=QWidget();layout=QVBoxLayout(host);form=QFormLayout();layout.addLayout(form)
        self.engine=QComboBox()
        for label,key in [('CP2K（开源计算）','cp2k'),('Gaussian（导出输入）','gaussian'),('ORCA（导出输入）','orca'),('PySCF（开源计算）','pyscf')]:self.engine.addItem(label,key)
        self.quantum_task=QComboBox()
        for label,key in [('结构优化','opt'),('单点能量','sp'),('振动频率','freq'),('优化后频率','optfreq'),('垂直激发','excited'),('约束势能扫描','scan'),('最低能量路径（NEB）','neb'),('局部鞍点优化','ts')]:self.quantum_task.addItem(label,key)
        self.total_charge=QLineEdit();self.total_charge.setPlaceholderText('明确填写总电荷')
        self.multiplicity=QLineEdit();self.multiplicity.setPlaceholderText('明确填写自旋多重度')
        self.quantum_method=QLineEdit('PBE');self.basis=QLineEdit('DZVP-MOLOPT-SR-GTH')
        self.threads=QSpinBox();self.threads.setRange(1,64);self.threads.setValue(2)
        self.quantum_max_steps=QSpinBox();self.quantum_max_steps.setRange(1,2000);self.quantum_max_steps.setValue(500)
        form.addRow('计算引擎',self.engine);form.addRow('计算任务',self.quantum_task)
        row=QWidget();line=QHBoxLayout(row);line.setContentsMargins(0,0,0,0)
        for label,field in [('电荷',self.total_charge),('多重度',self.multiplicity),('线程',self.threads)]:line.addWidget(QLabel(label));line.addWidget(field)
        form.addRow(row);form.addRow('方法',self.quantum_method);form.addRow('基组',self.basis)
        form.addRow('量化优化步数上限',self.quantum_max_steps)
        bar=self.toolbar();layout.addWidget(bar)
        self.action(bar,'预览输入',self.preview_quantum)
        self.action(bar,'导出输入',self.export_quantum)
        self.run_quantum_action=self.action(bar,'运行量化计算',self.start_quantum)
        self.action(bar,'在进阶模式编辑输入',self.send_to_expert)
        more=self.toolbar();layout.addWidget(more)
        self.action(more,'电子结构选项',self.show_quantum_options)
        self.action(more,'关联单点与电子能差',self.show_correlated)
        self.action(more,'设置扫描坐标与范围',self.show_scan_options)
        self.action(more,'设置 NEB 端点与路径',self.show_neb_options)
        self.quantum_preview=QPlainTextEdit();self.quantum_preview.setReadOnly(True);self.quantum_preview.setMinimumHeight(90)
        layout.addWidget(self.quantum_preview)
        self.engine.currentIndexChanged.connect(self.engine_changed)
        self.engine.setCurrentIndex(self.engine.findData('pyscf'))
        note=QLabel('请填写总电荷和自旋多重度。PySCF / CP2K 可在本机计算；Gaussian / ORCA 用于格式兼容导出。')
        note.setWordWrap(True);layout.addWidget(note)
        self.scroll_tab(host,'量化计算')

    def build_results_page(self):
        host=QWidget();layout=QVBoxLayout(host)
        self.result_status=QLabel('暂无计算结果');self.result_status.setWordWrap(True);layout.addWidget(self.result_status)
        self.result_table=QTableWidget(0,5);self.result_table.setHorizontalHeaderLabels(['构象','方法','能量 / kcal·mol⁻¹','相对能量 / kcal·mol⁻¹','收敛'])
        self.result_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.result_table.setSelectionBehavior(QAbstractItemView.SelectRows);layout.addWidget(self.result_table)
        self.quantum_summary=QPlainTextEdit();self.quantum_summary.setReadOnly(True);self.quantum_summary.hide();layout.addWidget(self.quantum_summary)
        self.quantum_summary.setMinimumHeight(110)
        bar=self.toolbar();layout.insertWidget(1,bar)
        self.adopt_conformer_action=self.action(bar,'采用选中构象',self.adopt_conformer)
        self.action(bar,'导入量化输出',self.choose_quantum_output)
        self.action(bar,'载入计算结构',self.adopt_external)
        self.action(bar,'用于 MD 配体',self.send_to_md)
        self.action(bar,'量化详情',self.show_quantum_details)
        self.action(bar,'振动预览',self.show_vibrations)
        more=self.toolbar();layout.insertWidget(2,more)
        self.action(more,'轨道与体数据',self.show_fields)
        self.action(more,'自然跃迁轨道（NTO）',self.show_nto)
        self.action(more,'吸收谱',self.show_spectrum)
        self.action(more,'气相热化学',self.show_thermochemistry)
        self.action(more,'分片相互作用与 BSSE',self.show_interactions)
        self.action(more,'扫描结果',self.show_scan_results)
        self.action(more,'NEB 路径',self.show_neb_results)
        self.action(more,'过渡态检查与 IRC',self.show_irc_options)
        self.action(more,'路径播放',self.show_path_view)
        self.scroll_tab(host,'计算结果')

    def show_result_kind(self,kind):
        self.result_mode=kind
        self.result_table.setVisible(kind=='conformers')
        self.quantum_summary.setVisible(kind=='quantum')
        self.adopt_conformer_action.setEnabled(kind=='conformers')

    def update_quantum_summary(self):
        result=self.external_result
        if not result:return
        task=result.get('calculation',{}).get('task')
        optimization='已收敛' if result['optimized'] else '此任务未优化几何' if task in {'sp','freq','excited'} else '按扫描点分别核对' if task=='scan' else '按路径图像分别核对' if task=='neb' else '起点驻点已核对；末端见 IRC 记录' if task=='irc' else '局部一阶鞍点已核对；请检查 IRC 连通性' if task=='ts' and result.get('saddle_optimization',{}).get('final_hessian_first_order_verified') else '未确认收敛'
        if result.get('calculation',{}).get('internal_constraints'):optimization='约束下'+optimization
        scf='已收敛' if result.get('scf_converged') else '有未收敛记录' if result.get('scf_failed') else '参见原始输出'
        lines=[result['engine']+(' · '+result.get('method','')+' / '+result.get('basis','') if result.get('method') else ''),
            ('正常结束' if result['normal'] else '未确认正常结束')+' · SCF：'+scf+' · 几何优化：'+optimization,
            ('扫描末点能量：' if task=='scan' else '最终能量：')+(f"{result['energies'][-1]:.12f} hartree" if result.get('energies') else '无可用记录'),
            f"振动频率：{len(result.get('frequencies',[]))} 项 · 正常模式向量：{len(result.get('normal_modes',[]))} 项",
            '来源：'+result.get('source','')]
        historical=self.quantum_display_stamp!=self.display_stamp()
        if historical:lines.insert(0,'当前分子已修改；这里保留的是原计算结果。')
        self.result_status.setText(lines[0] if historical else lines[0]+' · '+lines[2])
        if result.get('solvent',{}).get('model','none')!='none':lines+=['溶剂：'+result['solvent']['model']+' · ε = '+str(result['solvent']['epsilon'])]
        if result.get('excited_states'):lines+=['垂直激发：'+str(len(result['excited_states']['states']))+' 态']
        if result.get('fields'):lines+=['轨道与体数据：'+str(len(result['fields']))+' 项']
        if result.get('dipole'):lines+=['永久偶极矩：'+f"{result['dipole']['magnitude_debye']:.7g}"+' Debye（带电体系取当前坐标原点）']
        stability=result.get('scf_stability')
        if stability:
            status=lambda value:'稳定' if value is True else '不稳定' if value is False else '未检查'
            lines += ['SCF 内部稳定性：'+status(stability['internal_stable'])+' · 外部稳定性：'+status(stability['external_stable'])]
        if result.get('scan'):
            detail=('波函数、轨道与偶极矩均来自扫描末点。选取其他点后需重新计算相应性质。' if result['engine']=='PySCF'
                    else '能量与梯度来自扫描末点。选取其他点后可重新计算所需性质。')
            lines+=['扫描：'+str(len(result['scan']['points']))+' 点 · 完成 '+str(result['scan']['complete']),detail]
        if result.get('path'):lines+=['NEB：'+str(len(result['path']['frames']))+' 图像 · 投影力收敛 '+str(result['path']['converged'])+' · 过渡态与 IRC 待独立核验']
        if result.get('irc'):lines+=['IRC 双向末端梯度通过：'+str(result['irc']['complete'])+' · 仍需检查步长收敛与两端化学身份']
        if result.get('calculation',{}).get('derived_from'):lines+=['计算几何来自已选的量化结果图像；当前分子文档坐标保留。']
        self.quantum_summary.setPlainText('\n'.join(lines))

    def build_coordinate_controls(self):
        self.coordinate_controls = QWidget(self.page.atom_panel)
        layout = QVBoxLayout(self.coordinate_controls)
        layout.setContentsMargins(0, 0, 0, 0)
        self.coordinate_status = QLabel()
        self.coordinate_status.setWordWrap(True)
        self.coordinate_status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.coordinate_status)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.coordinate_apply = QPushButton('应用坐标')
        self.coordinate_cancel = QPushButton('取消坐标修改')
        row.addWidget(self.coordinate_apply)
        row.addWidget(self.coordinate_cancel)
        self.coordinate_apply.clicked.connect(self.apply_coordinate_edits)
        self.coordinate_cancel.clicked.connect(self.cancel_coordinate_edits)
        self.page.atom_panel.layout().insertWidget(2, self.coordinate_controls)
        from PySide6.QtGui import QAction
        self.coordinate_cancel_action = QAction('取消坐标修改', self.page.table)
        self.coordinate_cancel_action.setShortcut('Escape')
        self.coordinate_cancel_action.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        self.coordinate_cancel_action.triggered.connect(self.cancel_coordinate_edits)
        self.page.table.addAction(self.coordinate_cancel_action)
        self.refresh_coordinate_controls()

    def refresh_coordinate_controls(self):
        self.coordinate_controls.setVisible(self.coordinate_draft is not None)
        self.page.qm_toolbar.setVisible(self.coordinate_draft is None)
        if self.coordinate_draft is not None:
            self.page.measurement.hide()
        self.coordinate_apply.setEnabled(self.coordinate_draft is not None and self.coordinate_worker is None)
        self.coordinate_cancel.setEnabled(self.coordinate_draft is not None)
        self.coordinate_cancel_action.setEnabled(self.coordinate_draft is not None)
        text = ('修改未通过，请调整坐标或取消。' if self.coordinate_error else
                '坐标修改等待当前任务结束。' if self.coordinate_apply_requested and self.coordinate_worker is None else
                '正在检查坐标修改…' if self.coordinate_worker is not None else
                '坐标尚未应用；三维视图保留已确认结构。')
        translate = self.wb.window.presentation.english if self.wb.window.presentation.language == 'en' else lambda value: value
        message = translate(self.coordinate_error.strip()) if self.coordinate_error else translate(text)
        self.coordinate_status.setText(message)
        self.coordinate_status.setToolTip(message)
        self.page.model.coordinate_draft_hint = translate('未应用的坐标；检查后应用，或取消修改。')
        self.coordinate_apply.setText(translate('应用坐标'))
        self.coordinate_cancel.setText(translate('取消坐标修改'))
        self.coordinate_cancel_action.setText(translate('取消坐标修改'))

    def coordinate_cells_changed(self):
        model = self.page.model
        if model.atoms:
            model.dataChanged.emit(model.index(0, 7), model.index(len(model.atoms)-1, 9))
        self.refresh_coordinate_controls()

    def propose_coordinate_edit(self, row, column, value):
        model = self.page.model
        key = (row, column)
        original = getattr(model.atoms[row], model.attributes[column])
        if value == model.coordinate_draft.get(key, original):
            return True
        try:
            if self.coordinate_draft is None:
                if self.page.molblock:
                    request = self.current_request('model_geometry')
                    if len(request.get('atom_ids') or []) != len(model.atoms):
                        raise ValueError('坐标表与化学连接的原子身份不匹配')
                else:
                    if self.page.chemical_graph:
                        raise ValueError('坐标表缺少明确化学连接，未按普通坐标文件覆盖')
                    request = dict(atom_ids=['row/'+str(i) for i in range(len(model.atoms))],
                                   coordinates=[[a.x, a.y, a.z] for a in model.atoms])
                # A running result must not auto-adopt over an explicit draft.
                # The confirmed graph and its history remain unchanged.
                self.page._document_token += 1
                self.coordinate_draft = dict(request=request, stamp=self.stamp(),
                    parsed=bool(self.page.molblock),
                    transfer=copy.deepcopy((self.page.chemical_graph or {}).get('fragment_transfer')))
            self.coordinate_generation += 1
            self.coordinate_apply_requested = False
            self.coordinate_timer.stop()
            self.coordinate_error = ''
            if value == original:
                model.coordinate_draft.pop(key, None)
            else:
                model.coordinate_draft[key] = value
            if not model.coordinate_draft:
                self.cancel_coordinate_edits()
            else:
                self.coordinate_cells_changed()
                self.refresh()
            return True
        except (ValueError, KeyError, TypeError) as error:
            self.wb.notice(str(error))
            return False

    def cancel_coordinate_edits(self, *_):
        self.coordinate_generation += 1
        self.coordinate_draft = None
        self.coordinate_apply_requested = False
        self.coordinate_error = ''
        self.coordinate_timer.stop()
        self.page.model.coordinate_draft.clear()
        self.coordinate_cells_changed()
        self.selection_changed()

    def apply_coordinate_edits(self, *_):
        if self.coordinate_draft is None:
            return
        self.coordinate_error = ''
        self.coordinate_apply_requested = True
        self.drain_coordinate_edits()

    def drain_coordinate_edits(self):
        draft = self.coordinate_draft
        if draft is None or not self.coordinate_apply_requested:
            return
        if (self.coordinate_worker is not None or self.wb.pending or self.wb.controller.busy()
                or self.wb.window.runner.is_running() or self.drawing_busy or self.draw_queue):
            self.coordinate_timer.start(250)
            self.refresh_coordinate_controls()
            return
        if draft['stamp'] != self.stamp():
            self.cancel_coordinate_edits()
            self.wb.notice('分子已变化，未应用原坐标表的修改')
            return
        request = copy.deepcopy(draft['request'])
        updates = {}
        for (row, column), value in self.page.model.coordinate_draft.items():
            identity = request['atom_ids'][row]
            point = updates.setdefault(identity, list(request['coordinates'][row]))
            point[column-7] = value
        request['coordinate_updates'] = [dict(atom_id=identity, position=point) for identity, point in updates.items()]
        generation = self.coordinate_generation
        self.coordinate_apply_requested = False
        self.coordinate_worker = generation

        def calculate():
            try:
                if draft['parsed']:
                    return core.chemical_request(request['operation'], **{k:v for k,v in request.items() if k!='operation'})
                from .molecular_geometry import coordinate_update
                points, details = coordinate_update(request['coordinates'], request['atom_ids'], request['coordinate_updates'])
                return dict(points=points, geometry_edit=details)
            except Exception as error:
                return dict(coordinate_error=str(error))

        def received(result):
            self.coordinate_worker = None
            if self.coordinate_draft is not draft or generation != self.coordinate_generation:
                self.refresh_coordinate_controls()
                if self.coordinate_apply_requested:
                    self.coordinate_timer.start(0)
                return
            if draft['stamp'] != self.stamp():
                self.cancel_coordinate_edits()
                self.wb.notice('分子已变化，未应用原坐标表的修改')
                return
            if 'coordinate_error' in result:
                self.coordinate_error = result['coordinate_error']
                self.coordinate_cells_changed()
                return
            if draft['parsed'] and draft['transfer'] is not None:
                try:
                    result['fragment_transfer'] = validate_transfer_metadata(draft['transfer'], result['atom_ids'])
                except ValueError as error:
                    self.coordinate_error = str(error)
                    self.coordinate_cells_changed()
                    return
            pending = dict(self.page.model.coordinate_draft)
            self.coordinate_draft = None
            self.page.model.coordinate_draft.clear()
            if not result['geometry_edit'].get('moved_atom_ids'):
                self.coordinate_cells_changed()
                return
            if draft['parsed']:
                if self.commit(result) is False:
                    self.coordinate_draft = draft
                    self.page.model.coordinate_draft.update(pending)
                    self.coordinate_error = '坐标修改未通过最终检查'
            else:
                from dataclasses import replace
                atoms = [replace(atom, x=point[0], y=point[1], z=point[2])
                         for atom, point in zip(self.page.model.atoms, result['points'])]
                self.page.model.replace(atoms)
            self.coordinate_cells_changed()
            self.model_note.setText('坐标已更新，当前几何尚未优化。' if draft['parsed'] else
                                    '坐标已更新；此文件未解析化学连接。')

        if self.wb.async_call(calculate, received) is None:
            self.coordinate_worker = None
            self.coordinate_error = '当前资源不可用，请稍后应用坐标修改。'
        self.refresh_coordinate_controls()

    def current_request(self,operation):
        if self.coordinate_draft is not None:
            raise ValueError('请先应用或取消原子表中的坐标修改')
        p=self.page
        if not p.molblock or not p.model.atoms:
            raise ValueError('请先新建或打开分子')
        graph=p.chemical_graph or {}
        if _has_periodic_metadata(graph):
            raise ValueError('当前分子含晶胞或周期镜像信息，此建模操作尚未支持，未改变结构')
        properties=graph.get('atom_properties')
        if not isinstance(properties,list) or any(not isinstance(row,dict) for row in properties):
            raise ValueError('原子补氢标记须与当前原子逐一对应，并使用布尔值')
        request=dict(operation=operation,molblock=p.molblock,atom_ids=graph.get('atom_ids'),
            **_hydrogen_inference_options(dict(no_implicit_hydrogens=[row.get('no_implicit') for row in properties]),len(p.model.atoms)),
            coordinates=[[a.x,a.y,a.z] for a in p.model.atoms],frozen_ids=graph.get('frozen_atom_ids',[]),layout2d=graph.get('layout2d'),
            internal_constraints=normalize_constraints(graph.get('internal_constraints',[]),graph.get('atom_ids',[])),
            coordinate_provenance=copy.deepcopy(graph.get('coordinate_provenance')),
            preparation_state=graph.get('preparation_state'),
            geometry_centers=copy.deepcopy(graph.get('geometry_centers',[])),
            protected_ids=[identity for identity,a in zip(graph.get('atom_ids',[]),p.model.atoms) if a.qm],
            stereo_bond_preferences=copy.deepcopy(graph.get('stereo_bond_preferences',[])))
        if operation in {'model_fragment','model_info'}:
            request['atom_metadata']=[dict(atom_id=identity,**{key:getattr(atom,key) for key in ATOM_LABEL_FIELDS})
                for identity,atom in zip(graph.get('atom_ids',[]),p.model.atoms)]
        if operation=='model_info' and 'fragment_transfer' in graph:
            request['fragment_transfer']=validate_transfer_metadata(graph['fragment_transfer'],graph['atom_ids'])
        return request

    def quantum_draft(self):
        return dict(engine=self.engine.currentData(),task=self.quantum_task.currentData(),
            charge_text=self.total_charge.text(),multiplicity_text=self.multiplicity.text(),
            method=self.quantum_method.text(),basis=self.basis.text(),threads=self.threads.value(),
            max_steps=self.quantum_max_steps.value(),options=copy.deepcopy(self.quantum_options))

    def check_quantum_draft(self,value,*,complete=False):
        return validate_quantum_draft(value,engines=[self.engine.itemData(n)for n in range(self.engine.count())],
            tasks=[self.quantum_task.itemData(n)for n in range(self.quantum_task.count())],complete=complete)

    def restore_quantum_draft(self,value):
        value=self.check_quantum_draft(value)
        for box,key in [(self.engine,'engine'),(self.quantum_task,'task')]:
            if key in value:box.setCurrentIndex(box.findData(value[key]))
        for field,key in [(self.total_charge,'charge_text'),(self.multiplicity,'multiplicity_text'),
                (self.quantum_method,'method'),(self.basis,'basis')]:
            if key in value:field.setText(value[key])
        if 'threads'in value:self.threads.setValue(value['threads'])
        if 'max_steps'in value:self.quantum_max_steps.setValue(value['max_steps'])
        if 'options'in value:self.quantum_options=copy.deepcopy(value['options'])
        graph=self.page.chemical_graph or {}
        self.electronic_graph=electronic_settings_identity(graph);self.electronic_atom_ids=list(graph.get('atom_ids',[]))
        self.quantum_bundle=None;self.quantum_preview.clear()
        self.scan_adoption_result=None;self.scan_adoption_stamp=None

    def show_geometry_tools(self,tab=0):
        if self.geometry_dialog is None:
            from .molecular_geometry_ui import GeometryDialog
            self.geometry_dialog=GeometryDialog(self)
        self.geometry_dialog.refresh();self.geometry_dialog.tabs.setCurrentIndex(tab)
        self.geometry_dialog.show();self.geometry_dialog.raise_()

    def select_atom_ids(self,identities,additive=False):
        ids=(self.page.chemical_graph or {}).get('atom_ids',[])
        mapping={identity:i for i,identity in enumerate(ids)}
        if (not isinstance(identities,list) or any(not isinstance(identity,str) or identity not in mapping for identity in identities)
                or len(set(identities))!=len(identities)):raise ValueError('选区原子身份已变化或重复')
        self.page.filter.clear()
        selection=QItemSelection()
        for identity in identities:
            index=self.page.proxy.mapFromSource(self.page.model.index(mapping[identity],0))
            selection.select(index,index)
        flags=QItemSelectionModel.Select if additive else QItemSelectionModel.ClearAndSelect
        self.page.table.selectionModel().select(selection,flags|QItemSelectionModel.Rows)

    def select_canvas_group(self,event):
        if event.get('document_token')!=self.page._document_token or event.get('stamp')!=self.stamp()[1]:
            self.wb.notice('框选期间分子已变化，未采用旧选区');return
        self.select_atom_ids(event['atom_ids'],event['additive'])

    def accept_viewer_selection(self,payload):
        try:
            event=json.loads(payload)
            if not isinstance(event,dict):raise ValueError('框选请求格式无效')
            if type(event.get('additive')) is not bool:raise ValueError('框选追加标记无效')
            self.select_canvas_group(event)
        except (ValueError,KeyError,TypeError) as exc:self.wb.notice(str(exc))

    def drag_selection(self):
        graph=self.page.chemical_graph or {};ids=graph.get('atom_ids',[])
        indices=rigid_selection(ids,graph.get('bonds',[]),
            dict(selected_ids=self.selected_ids(),include_terminal_hydrogens=True),
            [a.element for a in self.page.model.atoms])
        return [ids[i] for i in indices]

    def show_coordination_tools(self):
        if self.coordination_dialog is None:
            from .molecular_coordination_ui import CoordinationDialog
            self.coordination_dialog=CoordinationDialog(self)
        self.coordination_dialog.refresh();self.coordination_dialog.show();self.coordination_dialog.raise_()

    def show_stereo_rebuild(self):
        if self.stereo_rebuild_dialog is None:
            from .molecular_stereo_ui import StereoRebuildDialog
            self.stereo_rebuild_dialog=StereoRebuildDialog(self)
        self.stereo_rebuild_dialog.refresh();self.stereo_rebuild_dialog.show();self.stereo_rebuild_dialog.raise_()

    def select_geometry_site(self,center_id,site):
        if center_id not in (self.page.chemical_graph or {}).get('atom_ids',[]):return
        self.show_coordination_tools();self.coordination_dialog.select_site(center_id,site)

    def accept_geometry_site(self,index,site,stamp):
        ids=(self.page.chemical_graph or {}).get('atom_ids',[])
        if stamp==self.stamp()[1] and 1<=index<=len(ids):self.select_geometry_site(ids[index-1],site)

    def stamp(self):
        return (self.page._document_token,self.page.history.signature(self.page.history.capture()))

    def display_stamp(self):
        # Presentation-only layout changes do not invalidate a displayed
        # scientific result. Adoption and in-flight edits still use stamp().
        state=self.page.history.capture()
        if isinstance(state.get('chemical_graph'),dict):state['chemical_graph'].pop('layout2d',None)
        return (self.page._document_token,self.page.history.signature(state))

    def selected_ids(self):
        ids=(self.page.chemical_graph or {}).get('atom_ids',[])
        return [ids[i] for i in self.page._measurement_order if 0<=i<len(ids)]

    def order_options_for(self,graph):
        old=self.page.chemical_graph or {};old_ids=old.get('atom_ids',[])
        if (old_ids!=graph.get('atom_ids',[]) and electronic_settings_identity(old)==electronic_settings_identity(graph)):
            return remap_quantum_atom_order(self.quantum_options,old_ids,graph)
        return None

    def prepare_commit(self,result):
        """Validate a candidate without changing the document, settings or history."""
        result=copy.deepcopy(result)
        graph=self.page.chemical_graph or {};old_ids=graph.get('atom_ids',[])
        crop=result.get('geometry_edit',{}).get('kind')=='crop';caps={}
        try:
            order_options=self.order_options_for(result)
            if crop:
                preview=result['geometry_edit']['preview']
                source=self.current_request('model_info')
                source_digest=hashlib.sha256(json.dumps(source,ensure_ascii=False,allow_nan=False,sort_keys=True).encode()).hexdigest()
                candidate={k:v for k,v in result.items()if k not in ('geometry_edit','coordinate_provenance')}
                if (preview.get('ready')is not True or source_digest!=preview.get('source_sha256')
                        or candidate!=preview.get('candidate')):
                    raise ValueError('裁切来源或候选结构已变化，请重新预览')
                caps={row['atom_id']:row['qm']for row in preview['caps']}
                if (set(caps)!=set(result['atom_ids'])-set(old_ids) or any(type(v)is not bool for v in caps.values())):
                    raise ValueError('裁切封端原子的 QM 标记与预览不一致')
                if result['geometry_edit'].get('no_change'):return dict(result=result,no_change=True)
        except (KeyError,TypeError)as exc:
            if not crop:raise
            raise ValueError('裁切预览记录不完整，未采用结果')from exc
        marks={identity:self.page.model.atoms[i].qm for i,identity in enumerate(old_ids) if i<len(self.page.model.atoms)}
        labels={identity:self.page.model.atoms[i] for i,identity in enumerate(old_ids) if i<len(self.page.model.atoms)}
        provenance=result.get('coordinate_provenance')
        parents=(result.get('geometry_generation',{}).get('added_hydrogen_parent_ids',{})
                 if isinstance(provenance,dict) and provenance.get('kind')=='3d_generation' else {})
        for atom,identity in zip(result['atoms'],result.get('atom_ids',[])):
            atom['qm']=marks.get(identity,caps.get(identity,marks.get(parents.get(identity),False)))
        for atom,identity in zip(result['atoms'],result.get('atom_ids',[])):
            if identity in labels:
                old=labels[identity]
                for key in ATOM_LABEL_FIELDS:
                    if key!='name' or old.element==atom['element']:atom[key]=getattr(old,key)
        serial_map=remap_new_serials(result,old_ids)
        if serial_map:
            result.setdefault('coordinate_provenance',{})['atom_serial_remapping']=serial_map
        if result.get('atom_ids')==old_ids and result.get('graph_fingerprint')==graph.get('graph_fingerprint'):
            if 'fragment_transfer' in graph and 'fragment_transfer' not in result:
                result['fragment_transfer']=validate_transfer_metadata(graph['fragment_transfer'],old_ids)
            if ('optimization' in result and 'coordinate_provenance' not in result
                    and isinstance(graph.get('coordinate_provenance'),dict)):
                prior=copy.deepcopy(graph['coordinate_provenance'])
                if prior.get('kind')=='forcefield_optimization':prior=prior.get('geometry_source')
                result['coordinate_provenance']=dict(kind='forcefield_optimization',
                    optimized=bool(result['optimization']['converged']),method=result['optimization']['method'],geometry_source=prior)
        result['frozen_atom_ids']=[i for i in graph.get('frozen_atom_ids',[]) if i in result.get('atom_ids',[])]
        ids=set(result.get('atom_ids',[]))
        if 'geometry_centers' not in result:
            from .molecular_coordination import normalize_centers
            result['geometry_centers']=normalize_centers(graph.get('geometry_centers',[]),result,prune=True)
        if 'stereo_bond_preferences' not in result:
            singles={frozenset((result['atom_ids'][b['a']-1],result['atom_ids'][b['b']-1]))
                     for b in result.get('bonds',[]) if is_covalent_single(b)}
            result['stereo_bond_preferences']=[copy.deepcopy(p) for p in graph.get('stereo_bond_preferences',[])
                if frozenset((p['center_id'],p['neighbor_id'])) in singles]
        prior=graph.get('internal_constraints',[])
        retained=[r for r in prior if set(r['atom_ids'])<=ids]
        result['internal_constraints']=normalize_constraints(retained,result.get('atom_ids',[]))
        if crop:
            if {k:v for k,v in result.items()if k not in ('geometry_edit','coordinate_provenance')}!=preview['candidate']:
                raise ValueError('裁切来源或候选结构已变化，请重新预览')
            before=self.quantum_draft();after=copy.deepcopy(before)
            after['charge_text']='';after['multiplicity_text']=''
            for key in ('scan','scan_atom_ids','neb'):after['options'].pop(key,None)
            self.check_quantum_draft(before,complete=True)
            receipt=dict(source_sha256=preview['source_sha256'],preview_digest=preview['preview_digest'],
                source_quantum_sha256=hashlib.sha256(json.dumps(before,ensure_ascii=False,allow_nan=False,sort_keys=True).encode()).hexdigest())
            result['coordinate_provenance']['source_quantum_context']=dict(schema_version=1,
                source_sha256=preview['source_sha256'],quantum=copy.deepcopy(before))
            history,dropped=self.page.history.prospective_crop_history(result,before,after,receipt)
            from .molecular_fragments import history_state_request
            request=history_state_request(history['states'][history['position']])
            encoded=self.encode_document(request,after,[i for i,a in zip(result['atom_ids'],result['atoms'])if a['qm']],self.page.source,history)
            return dict(result=result,no_change=False,before=before,after=after,receipt=receipt,
                history=history,dropped_history=dropped,archive_bytes=len(encoded.encode('utf-8')),order_options=order_options,retained=retained,prior=prior)
        return dict(result=result,no_change=False,order_options=order_options,retained=retained,prior=prior)

    def commit(self,result):
        try:prepared=self.prepare_commit(result)
        except ValueError as exc:self.wb.notice(str(exc));return False
        if prepared['no_change']:return True
        result=prepared['result'];order_options=prepared['order_options']
        retained=prepared['retained'];prior=prepared['prior']
        crop=result.get('geometry_edit',{}).get('kind')=='crop'
        if crop:
            history=self.page.history
            # record() replaces its list rather than mutating retained states.
            # Hold those existing states and assigned result caches by reference;
            # only the current document needs a separate rollback copy.
            rollback=dict(state=history.capture(),entries=history.entries,position=history.position,
                restoring=history.restoring,selected=self.selected_ids(),filter=self.page.filter.text(),
                preview=self.quantum_preview.toPlainText(),electronic={key:getattr(self,key)for key in
                    ('electronic_graph','electronic_atom_ids','quantum_bundle','scan_adoption_result','scan_adoption_stamp')})
        try:
            if crop:
                receipt=prepared['receipt'];history.record(quantum_draft=prepared['before'])
            if order_options is not None:
                self.quantum_options=order_options
                self.electronic_graph=electronic_settings_identity(result);self.electronic_atom_ids=list(result['atom_ids'])
                self.quantum_bundle=None;self.quantum_preview.clear()
                self.scan_adoption_result=None;self.scan_adoption_stamp=None
            if crop:
                history.restoring=True
                try:
                    self.page.accept_molecule(result,self.page.source)
                    self.refresh()
                finally:history.restoring=rollback['restoring']
                history.record(quantum_draft=self.quantum_draft(),crop_receipt=receipt)
            else:self.page.accept_molecule(result,self.page.source)
            self.refresh()
        except Exception as exc:
            if not crop:raise
            restore_error=None;history.restoring=True
            try:history.restore_state(dict(rollback['state'],quantum_draft=prepared['before']))
            except Exception as error:restore_error=error
            finally:
                history.entries=rollback['entries'];history.position=rollback['position']
                try:
                    self.restore_quantum_draft(prepared['before'])
                    for key,value in rollback['electronic'].items():setattr(self,key,value)
                    self.quantum_preview.setPlainText(rollback['preview'])
                    self.select_atom_ids(rollback['selected']);self.page.filter.setText(rollback['filter'])
                finally:history.restoring=rollback['restoring'];history.update_actions()
            if history.capture()!=rollback['state']or self.quantum_draft()!=prepared['before']:
                raise RuntimeError('裁切失败，未能完整恢复原分子和计算设置。')from exc
            self.wb.notice('裁切应用失败，已恢复原分子和计算设置。'+'\n'+str(exc))
            if restore_error:self.wb.notice('界面刷新未完成，请重试刷新。'+'\n'+str(restore_error))
            return False
        if len(retained)!=len(prior):self.wb.notice('涉及已删除原子的约束已移除；其余约束保留')
        return True

    def edit(self,action,**values):
        try:
            request=self.current_request('model_edit');request.update(action=action,selected_ids=self.selected_ids(),**values)
            self.quick_request(request)
        except (ValueError,KeyError) as exc:self.wb.notice(str(exc))

    def set_stereo_configuration(self):
        try:
            request=self.current_request('model_stereo')
            target=self.stereo_configuration.currentText()
            request.update(action='atom' if target in {'R','S','r','s'} else 'double',
                           selected_ids=self.selected_ids(),configuration=target)
            self.quick_request(request)
        except (ValueError,KeyError) as exc:self.wb.notice(str(exc))

    def set_isotope(self):
        try:
            if not self.page.molblock:raise ValueError('请先载入或建立带明确连接表的分子，再设置核素')
            selected=self.selected_ids()
            if len(selected)!=1:raise ValueError('请只选择一个要设置核素的原子')
            request=self.current_request('model_edit');identity=selected[0]
            graph=self.page.chemical_graph;index=graph['atom_ids'].index(identity)
            old=graph.get('isotope_numbers',[0]*len(graph['atom_ids']))[index]
            stamp=self.stamp();element=self.page.model.atoms[index].element
            value,accepted=QInputDialog.getInt(self,'设置原子核素',
                f'原子 {index+1} · {element}，当前质量数 {old}。\n输入核素质量数；0 表示未指定核素。',
                old if 0<=old<=MAX_ISOTOPE_NUMBER else 0,0,MAX_ISOTOPE_NUMBER)
            if not accepted:return
            if stamp!=self.stamp():raise ValueError('输入期间分子已变化，未采用旧原子的核素设置')
            if value==old:return
            request.update(action='isotope',selected_ids=[identity],isotope=value)
            def done():
                ids=(self.page.chemical_graph or {}).get('atom_ids',[])
                if identity in ids:self.page.pick(ids.index(identity)+1)
            self.quick_request(request,done)
        except (ValueError,KeyError) as exc:self.wb.notice(str(exc))

    def add_atom_at(self,x,y):
        self.enqueue_drawing(dict(kind='raw',request=dict(action='stroke',end_position=[x,y],element=self.element.currentText())))

    def new_molecule(self):
        if self.wb.controller.busy() or self.wb.pending or self.wb.window.runner.is_running() or self.draw_queue:
            self.wb.notice('请先结束当前操作，再新建分子');return
        if not self.page.history.confirm_replace():return
        p=self.page;self.cancel_drawing();p._document_token+=1;p._view_token+=1
        p.source=None;p.molblock=None;p.chemical_graph=None;p.smiles.clear();p._fit_next_render=True
        p.model.replace([]);p.history.reset();p.render()
        self.frames=[];self.frame_stamp=None;self.result_table.setRowCount(0);self.external_result=None
        self.show_result_kind('none');self.quantum_display_stamp=None
        self.result_status.setText('暂无计算结果')
        self.view_tabs.setCurrentIndex(1);self.tabs.setCurrentIndex(0);self.drag_mode.setCurrentIndex(2)
        self.canvas.setFocus();self.refresh()

    def cancel_drawing(self):
        self.drawing_anchor=None;self.connect_anchor=None
        self.canvas.cancel_gesture()
        self.update_mode_hint()

    def update_mode_hint(self):
        if not hasattr(self,'model_note'):return
        hints=['单击选择原子；空白处拖动框选；Ctrl+单击或框选可追加。','三维：拖动原子后松开；Esc 取消。二维：拖动调整绘图位置。',
            '二维：单击空白接原子，拖动连键；Esc 断开。三维：点击原子接入新原子。',
            '依次点击两个原子，或从一个原子拖到另一个原子。',
            '先选择元素，再点击要替换的原子。','点击要删除的原子或键；Delete 删除所选原子。',
            {'attach':'环模板：点击空白放置；点击原子以单键接入，也可拖动指定绘图方向。',
             'spiro':'共用原子：点击骨架原子，或由该原子向外拖动。请选择化学价允许的饱和接入原子。',
             'fused':'共用键：点击现有键，或从键向一侧拖动；接入位置和反向接入决定杂原子的位置。'}[self.ring_connection.currentData()],
            '实楔键：在二维绘图中，从手性中心拖向相邻原子；会改变实际三维构型。',
            '虚楔键：在二维绘图中，从手性中心拖向相邻原子；会改变实际三维构型。',
            '框选：拖动矩形选择原子；Ctrl 追加，Esc 取消。三维包含投影范围内被遮挡的原子。',
            '移动选区：先选择原子，再从选区内原子拖动；包含相连末端氢，冻结和约束仍生效。二维只移动绘图布局。']
        note=hints[self.drag_mode.currentIndex()]
        graph=self.page.chemical_graph or {};provenance=graph.get('coordinate_provenance')
        if isinstance(provenance,dict) and provenance.get('kind')=='improper_transform':
            note+=' · '+IMPROPER_TRANSFORM_SCOPE
        if isinstance(provenance,dict) and provenance.get('kind')=='atom_reorder':
            note+=' · '+REORDER_SCOPE
        if (isinstance(provenance,dict) and provenance.get('kind')=='3d_generation'
                and graph.get('properties',{}).get('fragments',0)>1):
            note+=' · '+FRAGMENT_GENERATION_SCOPE
        default=None
        if isinstance(provenance,dict):
            if provenance.get('kind')=='3d_generation':
                summary=provenance.get('generation_summary')
                review=summary.get('refinement_review')if isinstance(summary,dict)else None
                default=review.get('default_reference_observations')if isinstance(review,dict)else None
            elif provenance.get('kind')=='geometry_cleanup':
                observations=provenance.get('default_reference_observations')
                default=observations.get('after')if isinstance(observations,dict)else None
        notice=_default_reference_notice(default)
        if notice:note+=' · '+notice
        self.model_note.setText(note)
        self.drag_mode.setToolTip(hints[self.drag_mode.currentIndex()])

    def update_ring_ports(self):
        template=RING_TEMPLATES[self.ring_template.currentData()]
        elements=template['elements']
        fused=self.ring_connection.currentData()=='fused'
        previous=self.ring_port.currentData()
        self.ring_port.clear()
        for index,element in enumerate(elements):
            label=f'{element}{index+1}'
            if fused:
                following=(index+1)%len(elements)
                order=template.get('orders',[1]*len(elements))[index]
                symbol=':' if template.get('aromatic') else {1:'—',2:'=',3:'≡'}[order]
                label+=f'{symbol}{elements[following]}{following+1}'
            self.ring_port.addItem(label,index)
        self.ring_port.setCurrentIndex(previous if type(previous) is int and previous<len(elements) else 0)
        self.ring_reverse.setEnabled(fused)
        self.update_mode_hint()

    def ring_settings(self):
        return dict(ring=self.ring_template.currentData(),ring_connection=self.ring_connection.currentData(),
                    ring_port=self.ring_port.currentData(),
                    ring_reverse=self.ring_reverse.isEnabled() and self.ring_reverse.isChecked())

    def canvas_gesture(self,event):
        if event.get('document_token')!=self.page._document_token or (event.get('stamp')!=self.stamp()[1] and not(event.get('stamp')in self.draw_stamps and self.draw_last_stamp==self.stamp())):
            self.wb.notice('分子已变化，请重新绘制');return
        event=dict(event,kind='canvas',element=self.element.currentText(),order=[1,2,3,0,'dative'][self.bond_order.currentIndex()],**self.ring_settings())
        self.enqueue_drawing(event)

    def accept_build_pick(self,payload):
        try:
            event=json.loads(payload)
            if event['stamp']!=self.stamp()[1] and not(event['stamp']in self.draw_stamps and self.draw_last_stamp==self.stamp()):return
            event.update(kind='3d',element=self.element.currentText(),order=[1,2,3,0,'dative'][self.bond_order.currentIndex()],**self.ring_settings())
            self.enqueue_drawing(event)
        except (ValueError,KeyError,TypeError) as exc:self.wb.notice(str(exc))

    def erase_selected(self):
        ids=self.selected_ids()
        if not ids:return
        self.enqueue_drawing(dict(kind='raw',request=dict(action='erase_atoms',selected_ids=ids)))

    def connect_selected(self):
        ids=self.selected_ids()
        if len(ids)!=2:self.wb.notice('请选择两个原子');return
        self.enqueue_drawing(dict(kind='raw',request=dict(action='bond',start_id=ids[0],end_id=ids[1],order=[1,2,3,0,'dative'][self.bond_order.currentIndex()])))

    def enqueue_drawing(self,event):
        if not self.drawing_busy and not self.draw_queue:
            if self.wb.pending or self.wb.controller.busy() or self.wb.window.runner.is_running():
                self.wb.notice('请等待当前操作完成后再绘制');return
            self.draw_expected=self.stamp()
            if self.draw_last_stamp!=self.stamp():self.draw_stamps.clear()
            self.draw_stamps.add(self.draw_expected[1])
        if len(self.draw_queue)>=64:self.wb.notice('请稍候，正在处理绘图操作');return
        self.draw_queue.append(event);self.drain_drawing()

    def drawing_request(self,event):
        if self.page.model.atoms and not self.page.molblock:raise ValueError('此结构没有化学连接表。请先新建分子，或打开 SDF / MOL。')
        request=self.current_request('model_draw') if self.page.molblock else dict(operation='model_draw')
        request['protected_ids']=[identity for identity,a in zip((self.page.chemical_graph or {}).get('atom_ids',[]),self.page.model.atoms) if a.qm]
        if event['kind']=='raw':request.update(event['request']);return request
        mode=event['mode'];element=event['element'];order=event['order']
        request.update(element=element,order=order)
        if event['kind']=='canvas':
            a=event['start'].get('atom_id');b=event['end'].get('atom_id');bond=event['start'].get('bond_ids',[])
            dragged=event['dragged'];point=event['end_position']
            if mode in (7,8):
                if not dragged or not a or not b or a==b:
                    raise ValueError('请从手性中心拖向相邻原子，明确楔键的起点')
                request.update(operation='model_stereo',action='wedge',center_id=a,neighbor_id=b,
                               style='wedge' if mode==7 else 'dash')
                return request
            if mode==1:
                if a and dragged:
                    graph=self.page.chemical_graph;index=graph['atom_ids'].index(a)
                    graph['layout2d'][index]=point;self.page.model.geometryChanged.emit()
                return None
            if mode==10:
                if not a:return None
                if not dragged:
                    if a not in self.selected_ids():self.select_atom_ids([a])
                    return None
                group=self.drag_selection()
                if a not in group:raise ValueError('请从当前选区内的原子开始拖动')
                graph=self.page.chemical_graph
                delta=[b-a for a,b in zip(event['start_position'],event['end_position'])]
                graph['layout2d']=layout_edit(graph['layout2d'],graph['atom_ids'],graph['bonds'],
                    dict(selected_ids=group,translation=delta),[a.element for a in self.page.model.atoms])
                self.page.model.geometryChanged.emit();return None
            if mode==2:
                if bond and order=='dative':raise ValueError('请从供体原子拖向受体原子，或依次选择这两个原子；点击键本身不能重新指定配位方向')
                if bond and not dragged:request.update(action='bond',start_id=bond[0],end_id=bond[1]);return request
                if a and not dragged:
                    self.drawing_anchor=a;self.page.pick(self.page.chemical_graph['atom_ids'].index(a)+1);return None
                request.update(action='stroke',start_id=a if dragged else self.drawing_anchor,end_id=b,
                    start_position=event['start_position'],end_position=point,dragged=dragged)
                return request
        else:
            if mode in (7,8):raise ValueError('请切换到二维绘图来绘制实楔或虚楔')
            a=event.get('atom_id');b=a;bond=event.get('bond_ids',[]);dragged=False
            point=event.get('position',[0,0,0])
            request['add_hydrogens']=mode!=5
            if mode==2:
                if bond and order=='dative':raise ValueError('请从供体原子拖向受体原子，或依次选择这两个原子；点击键本身不能重新指定配位方向')
                if a:request.update(action='extend',atom_id=a)
                else:request.update(action='stroke',end_position=point[:2],position3d=point)
                return request
        if mode==3 and order=='dative' and bond:
            raise ValueError('请从供体原子拖向受体原子，或依次选择这两个原子；点击键本身不能重新指定配位方向')
        if mode==3:
            if bond:request.update(action='bond',start_id=bond[0],end_id=bond[1]);return request
            if dragged and a and b and a!=b:request.update(action='bond',start_id=a,end_id=b);return request
            if not a:return None
            if self.connect_anchor and self.connect_anchor!=a:
                request.update(action='bond',start_id=self.connect_anchor,end_id=a);self.connect_anchor=None;return request
            self.connect_anchor=a;self.page.pick(self.page.chemical_graph['atom_ids'].index(a)+1);return None
        if mode==4 and a:request.update(action='replace',atom_id=a);return request
        if mode==5:
            if bond:request.update(action='erase_bond',start_id=bond[0],end_id=bond[1]);return request
            if a:request.update(action='erase_atom',atom_id=a);return request
        if mode==6:
            connection=event['ring_connection']
            if connection=='attach' and bond:
                raise ValueError('单键接入请选择原子或空白；要在键上稠合，请选择共用键')
            request.update(action='ring',atom_id=a,edge_ids=bond,position=point[:2],
                ring=event['ring'],ring_connection=connection,ring_port=event['ring_port'],
                ring_reverse=event['ring_reverse'],ring_directed=dragged)
            if event['kind']=='3d':request['position3d']=point
            return request
        return None

    def drain_drawing(self):
        if self.drawing_busy:return
        if not self.draw_queue:self.draw_expected=None;return
        if self.draw_expected!=self.stamp():
            self.draw_queue.clear();self.cancel_drawing();self.draw_expected=None;self.draw_stamps.clear()
            self.wb.notice('分子已修改，未继续执行之前的绘图操作');return
        event=self.draw_queue.pop(0)
        try:request=self.drawing_request(event)
        except (ValueError,KeyError) as exc:self.wb.notice(str(exc));self.draw_queue.clear();return
        if request is None:
            self.draw_expected=self.stamp();self.draw_stamps.add(self.draw_expected[1]);QTimer.singleShot(0,self.drain_drawing);return
        self.drawing_busy=True;stamp=self.stamp()
        def calculate():
            try:return core.chemical_request(request['operation'],**{k:v for k,v in request.items() if k!='operation'})
            except Exception as exc:return dict(_drawing_error=str(exc))
        def received(result):
            self.drawing_busy=False
            if stamp!=self.stamp():
                self.draw_queue.clear();self.draw_expected=None;self.draw_stamps.clear();self.cancel_drawing()
                self.wb.notice('分子已修改，未载入之前的绘图结果');return
            if '_drawing_error'in result:
                self.draw_queue.clear();self.cancel_drawing();self.wb.notice(result['_drawing_error'])
            else:
                self.commit(result)
                self.draw_last_stamp=self.stamp()
                self.drawing_anchor=result.get('active_atom_id')
                if self.drawing_anchor:self.page.pick(result['atom_ids'].index(self.drawing_anchor)+1)
                self.update_mode_hint()
            self.draw_expected=self.stamp();self.draw_stamps.add(self.draw_expected[1]);QTimer.singleShot(0,self.drain_drawing)
        if self.wb.async_call(calculate,received)is None:
            self.drawing_busy=False;self.draw_queue.clear();self.draw_expected=None;self.draw_stamps.clear()

    def generate_3d(self):
        try:
            if self.drawing_busy or self.draw_queue:raise ValueError('请等待绘图完成后再生成三维')
            if (self.page.chemical_graph or {}).get('frozen_atom_ids'):
                raise ValueError('重新生成三维会改变全部坐标，请先明确解除冻结')
            self.start_model_job('model_embed')
        except ValueError as exc:self.wb.notice(str(exc))

    def quick_request(self,request,after=None):
        stamp=self.stamp()
        edit=request.get('structure_transform')
        crop_draft=self.quantum_draft()if isinstance(edit,dict)and edit.get('mode')=='crop'else None
        def received(result):
            if stamp!=self.stamp():self.wb.notice('当前分子已变化，未采用过期建模结果');return
            if crop_draft is not None and crop_draft!=self.quantum_draft():
                self.wb.notice('裁切期间计算设置已变化，请重新预览');return
            if result.get('geometry_edit',{}).get('no_change'):
                self.wb.notice('参数未改变坐标或位点定义，未产生编辑')
                return
            if request['operation']=='model_info' and request.get('coordinate_provenance'):
                result['coordinate_provenance']=copy.deepcopy(request['coordinate_provenance'])
            if self.commit(result) is False:return
            self.model_note.setText('立体构型已更新；当前几何尚未优化。' if request['operation']=='model_stereo'
                                    else '核素已更新，坐标未改变；质量相关结果需重新计算。' if request['operation']=='model_edit' and request.get('action')=='isotope'
                                    else '几何位点已更新；空位需完成接入，当前坐标尚未优化。' if request['operation']=='model_coordination'
                                    else '结构已更新，可生成三维或优化几何。')
            provenance=result.get('coordinate_provenance')
            if isinstance(provenance,dict) and provenance.get('kind') in ('improper_transform','atom_reorder'):self.update_mode_hint()
            if after:after()
        self.wb.async_call(lambda:core.chemical_request(request['operation'],**{k:v for k,v in request.items() if k!='operation'}),received)

    def freeze(self,enabled):
        graph=self.page.chemical_graph
        if not graph:self.wb.notice('请先载入分子');return
        selected=self.selected_ids()
        if enabled and not selected:self.wb.notice('请先选择要冻结的原子');return
        graph['frozen_atom_ids']=list(dict.fromkeys(graph.get('frozen_atom_ids',[])+selected)) if enabled else []
        self.page.model.geometryChanged.emit()

    def selection_changed(self,*_):
        result=self.page.chemical_graph or {}
        ids=result.get('atom_ids',[]);frozen=result.get('frozen_atom_ids',[])
        self.canvas.revision=self.stamp()[1]
        self.canvas.document_token=self.page._document_token
        self.canvas.show_molecule(result,self.page.selected_rows(),[i for i,v in enumerate(ids) if v in frozen])
        selected=self.page.selected_rows()
        if len(selected)==1 and len(result.get('atom_ids',[]))==len(self.page.model.atoms):
            index=selected[0];isotope=result.get('isotope_numbers',[0]*len(ids))[index]
            label=(str(isotope) if isotope else '')+self.page.model.atoms[index].element
            masses=result.get('atomic_masses_amu',[]);mass=masses[index] if index<len(masses) else None
            value=('质量未登记' if mass is None else f'质量 {mass:.8f} u')
            convention='核素表' if isotope else '未指定核素，元素表默认'
            self.page.measurement.setText(f'原子 {index+1}：{label} · {value}（{convention}）')
        elif len(selected)==1:
            index=selected[0]
            self.page.measurement.setText(f'原子 {index+1}：{self.page.model.atoms[index].element} · 坐标视图，未解析核素信息')
        self.page.measurement.setVisible(bool(selected) and self.coordinate_draft is None)
        self.page.measurement.setToolTip(self.page.measurement.text())
        if self.geometry_dialog:self.geometry_dialog.refresh()
        if self.coordination_dialog:self.coordination_dialog.refresh()
        if self.stereo_rebuild_dialog:self.stereo_rebuild_dialog.refresh()
        if self.page.web:
            try:group=self.drag_selection()
            except ValueError:group=[]
            payload=dict(atom_ids=group,stamp=self.stamp()[1],document_token=self.page._document_token)
            self.page.web.page().runJavaScript('window.setGroupDragSelection&&window.setGroupDragSelection('+json.dumps(payload)+')')

    def update_drag_mode(self,*_):
        mode=self.drag_mode.currentIndex();self.canvas.set_mode(mode)
        self.drawing_anchor=None;self.connect_anchor=None;self.update_mode_hint()
        if self.page.web:
            self.page.web.page().runJavaScript('window.setMolecularEditMode&&window.setMolecularEditMode('+str(mode if mode<7 or mode in (9,10) else 0)+')')

    def accept_drag(self,index,payload):
        try:
            value=json.loads(payload);graph=self.page.chemical_graph or {};ids=graph.get('atom_ids',[])
            if (type(index)is not int or not 1<=index<=len(ids) or ids[index-1]!=value['atom_id'] or value['stamp']!=self.stamp()[1]
                    or ('document_token' in value and value['document_token']!=self.page._document_token)):
                raise ValueError('拖动期间分子状态已变化，未提交旧坐标')
            if ids[index-1] in graph.get('frozen_atom_ids',[]):raise ValueError('该原子已冻结')
            before=value['before'];after=value['after']
            if (not isinstance(before,list) or not isinstance(after,list) or len(before)!=3 or len(after)!=3
                    or any(isinstance(v,bool) or not math.isfinite(float(v)) or abs(float(v))>9999 for v in before+after)):
                raise ValueError('拖动坐标无效')
            before=[float(v) for v in before];after=[float(v) for v in after]
            atom=self.page.model.atoms[index-1]
            # The viewer reads V2000 coordinates rounded to 4 decimals into
            # float32 buffers. Keep the document's full-precision origin and
            # apply only the observed drag displacement.
            tolerance=.5e-4+max(abs(float(v)) for v in before)*2**-23+1e-6
            if max(abs(a-b) for a,b in zip((atom.x,atom.y,atom.z),before))>tolerance:raise ValueError('拖动来源坐标不匹配')
            if max(abs(a-b) for a,b in zip(before,after))<1e-9:return
            if self.wb.pending or self.wb.controller.busy() or self.drawing_busy or self.draw_queue:
                raise ValueError('请先完成当前任务或编辑，再提交拖动')
            delta=[b-a for a,b in zip(before,after)]
            request=self.current_request('model_geometry');kind=value.get('kind','atom')
            selected=self.selected_ids()
            if kind=='group':
                members=value.get('selected_atom_ids')
                if members!=self.drag_selection() or value['atom_id'] not in members:
                    raise ValueError('拖动期间选区已变化，未采用旧选区位移')
                request['rigid_transform']=dict(selected_ids=members,translation=delta)
            elif kind=='atom':request['atom_displacement']=dict(atom_id=value['atom_id'],translation=delta)
            else:raise ValueError('拖动类型无效')
            self.quick_request(request,lambda:self.select_atom_ids(selected))
        except (ValueError,KeyError,TypeError) as exc:
            self.wb.notice(str(exc));self.page.render()

    def refresh(self,*_):
        if self.coordinate_draft is not None and self.coordinate_draft['stamp'] != self.stamp():
            self.cancel_coordinate_edits()
            self.wb.notice('分子已变化，未应用原坐标表的修改')
        if self.vibration_dialog and self.vibration_dialog.timer.isActive():self.vibration_dialog.stop()
        graph=self.page.chemical_graph or {};props=graph.get('properties',{})
        electronic_graph=electronic_settings_identity(graph);atom_ids=graph.get('atom_ids',[])
        if self.electronic_graph!=electronic_graph:
            self.total_charge.clear();self.multiplicity.clear();self.quantum_bundle=None
            self.quantum_preview.clear()
            self.scan_adoption_result=None;self.scan_adoption_stamp=None
            self.quantum_options.pop('scan',None);self.quantum_options.pop('scan_atom_ids',None)
            self.quantum_options.pop('neb',None)
            self.electronic_graph=electronic_graph
        elif self.electronic_atom_ids!=atom_ids:
            try:self.quantum_options=remap_quantum_atom_order(self.quantum_options,self.electronic_atom_ids,graph)
            except ValueError as exc:
                self.total_charge.clear();self.multiplicity.clear();self.wb.notice(str(exc))
            self.quantum_bundle=None;self.quantum_preview.clear()
            self.scan_adoption_result=None;self.scan_adoption_stamp=None
        self.electronic_atom_ids=list(atom_ids)
        if props:
            self.identity.setText(f"当前分子：{props.get('formula','')} · {len(self.page.model.atoms)} 原子 · 形式电荷 {props.get('formal_charge')} · 冻结 {len(graph.get('frozen_atom_ids',[]))}")
        else:self.identity.setText((str(len(self.page.model.atoms))+' 原子 · 坐标文件') if self.page.model.atoms else '新建分子，或打开结构文件。')
        self.identity.setToolTip('环为初始构建几何，尚未优化；请生成三维并优化后用于计算。'
            if (graph.get('coordinate_provenance') or {}).get('kind')=='ring_construction' else '')
        if self.computed_signature and self.computed_signature!=self.page.history.geometry_signature():
            self.optimization_status.setText('当前分子已修改；之前的结果来自旧分子状态，请核对并重新计算。')
        if self.result_mode=='conformers' and self.frames and self.frame_stamp!=self.stamp():
            self.result_status.setText('构象结果来自先前的分子状态；当前结构已修改，请重新搜索后比较。')
        if self.result_mode=='quantum':self.update_quantum_summary()
        self.selection_changed()
        self.update_mode_hint()

    def fragment_ready(self):
        if self.coordinate_draft is not None:
            self.wb.notice('请先应用或取消原子表中的坐标修改');return False
        if self.wb.pending or self.wb.controller.busy() or self.wb.window.runner.is_running() or self.drawing_busy or self.draw_queue:
            self.wb.notice('请先完成当前任务或编辑，再传递选区');return False
        return True

    def copy_selection(self):
        self.capture_selection('copy')

    def extract_selection(self):
        self.capture_selection('extract')

    def capture_selection(self,action):
        if not self.fragment_ready():return
        try:
            request=self.current_request('model_fragment');request.update(action='copy',selected_ids=self.selected_ids(),include_terminal_hydrogens=self.copy_hydrogens_action.isChecked())
            stamp=self.stamp()
            def received(result):
                if stamp!=self.stamp():self.wb.notice('复制期间分子已变化，未采用旧选区');return
                if action=='copy':
                    encoded=json.dumps(result['packet'],ensure_ascii=False,allow_nan=False).encode('utf-8')
                    data=QMimeData();data.setData(FRAGMENT_MIME,encoded);data.setText(encoded.decode('utf-8'))
                    QApplication.clipboard().setMimeData(data)
                    self.model_note.setText('已复制选区。')
                elif not result['selection_report']['cut_bonds'] and not result['selection_report']['external_constraints']:
                    self.apply_fragment(result['packet'],'extract',{},stamp)
                else:self.show_fragment_transfer(result['packet'],result,'extract',stamp)
            self.wb.async_call(lambda:core.chemical_request('model_fragment',**{k:v for k,v in request.items() if k!='operation'}),received)
        except (ValueError,TypeError) as exc:self.wb.notice(str(exc))

    def paste_fragment(self):
        if not self.fragment_ready():return
        try:
            data=QApplication.clipboard().mimeData()
            raw=bytes(data.data(FRAGMENT_MIME)) if data and data.hasFormat(FRAGMENT_MIME) else (data.text().encode('utf-8') if data else b'')
            if not raw or len(raw)>FRAGMENT_MAX_BYTES:raise ValueError('剪贴板没有受支持的选区，或超过 16 MiB')
            packet=json.loads(raw.decode('utf-8'));stamp=self.stamp()
            request=self.fragment_inspection_request(packet,[])
            def received(inspection):
                if stamp!=self.stamp():self.wb.notice('读取片段期间目标已变化，未继续粘贴');return
                self.show_fragment_transfer(packet,inspection,'paste',stamp)
            self.wb.async_call(lambda:core.chemical_request('model_fragment',**request),received)
        except (ValueError,UnicodeError,TypeError) as exc:self.wb.notice(str(exc))

    def show_fragment_library(self):
        if self.fragment_library_dialog:
            self.fragment_library_dialog.show();self.fragment_library_dialog.raise_();return self.fragment_library_dialog
        if not self.fragment_ready():return
        from .molecular_fragments_ui import PersonalFragmentDialog
        path=self.wb.desktop.path.with_name('personal-fragments.json')
        dialog=PersonalFragmentDialog(self,path);self.fragment_library_dialog=dialog
        def finished(*_):
            if self.fragment_library_dialog is dialog:self.fragment_library_dialog=None
            dialog.deleteLater()
        dialog.finished.connect(finished);dialog.show();dialog.reload_library();return dialog

    def use_library_entry(self,entry,catalog):
        from .molecular_fragment_library import validate_entry
        if self.fragment_dialog:
            self.wb.notice('请先完成或取消当前片段放置');return
        try:
            entry=validate_entry(entry);packet=entry['packet'];index=packet['source']['atom_ids'].index(entry['active_atom_id'])
            activity=dict(atom_id=entry['active_atom_id'],port_id=entry['active_port_id'],
                          origin=packet['source']['atoms'][index]['coordinates'])
            stamp=self.stamp();request=self.fragment_inspection_request(packet,[],activity)
            def received(inspection):
                if stamp!=self.stamp():raise ValueError('读取片段期间目标已变化，未继续放置')
                catalog.hide();self.show_fragment_transfer(packet,inspection,'paste',stamp,activity)
                def restore(*_):
                    if self.fragment_library_dialog is catalog:catalog.show();catalog.raise_()
                self.fragment_dialog.finished.connect(restore)
            catalog.run(lambda:core.chemical_request('model_fragment',**request),received,'正在读取片段…')
        except (ValueError,TypeError) as exc:self.wb.notice(str(exc))

    def fragment_inspection_request(self,packet,identities,activity=None):
        request=dict(action='inspect',packet=packet,source_hydrogen_ids=list(identities))
        if activity and activity.get('port_id') is not None:request['active_port_id']=activity['port_id']
        if self.page.model.atoms:
            target=self.current_request('model_fragment');target.pop('operation')
            request['target']=target
        return request

    def inspect_fragment_ports(self,packet,identities,stamp,dialog):
        if self.fragment_dialog is not dialog:return
        if stamp!=self.stamp():
            self.wb.notice('目标分子已变化，未采用旧片段放置');dialog.reject();return
        if not self.fragment_ready():dialog.inspection_failed();return
        try:request=self.fragment_inspection_request(packet,identities,dialog.activity)
        except ValueError as exc:dialog.inspection_failed();self.wb.notice(str(exc));return
        def calculate():
            try:return core.chemical_request('model_fragment',**request)
            except Exception as exc:return dict(_fragment_error=str(exc))
        def received(result):
            if self.fragment_dialog is not dialog:return
            if stamp!=self.stamp():
                self.wb.notice('读取片段期间目标已变化，未继续粘贴');dialog.reject();return
            if '_fragment_error' in result:
                dialog.inspection_failed();raise ValueError(result['_fragment_error'])
            dialog.set_inspection(result)
        if self.wb.async_call(calculate,received) is None:dialog.inspection_failed()

    def show_fragment_transfer(self,packet,inspection,action,stamp,activity=None):
        from .molecular_fragments_ui import FragmentTransferDialog
        if self.fragment_dialog:self.fragment_dialog.close()
        dialog=FragmentTransferDialog(self,inspection,action,activity);self.fragment_dialog=dialog
        def submit():self.apply_fragment(packet,dialog.transfer_action(),dialog.options(),stamp,dialog=dialog)
        def finished(*_):
            if self.fragment_dialog is dialog:self.fragment_dialog=None
            dialog.deleteLater()
        dialog.source_ports_requested.connect(lambda identities:self.inspect_fragment_ports(packet,identities,stamp,dialog))
        dialog.submission_requested.connect(submit);dialog.finished.connect(finished);dialog.open()

    def apply_fragment(self,packet,action,options,stamp,dialog=None):
        if stamp!=self.stamp():
            self.wb.notice('目标分子已变化，未采用旧片段放置')
            if dialog:dialog.reject()
            return
        if not self.fragment_ready():return
        try:
            destination=None
            if action=='extract':
                name,_=QFileDialog.getSaveFileName(self,'另存提取片段','fragment.molcpmpass.json','MolCpmpass (*.molcpmpass.json)')
                if not name:return
                destination=Path(name if name.lower().endswith('.molcpmpass.json') else name+'.molcpmpass.json')
                if destination.exists():raise ValueError('目标文件已存在，请选择新的文件名。')
                if stamp!=self.stamp():raise ValueError('选择保存位置期间分子已变化，未提取旧选区')
                request=dict(operation='model_fragment')
            else:request=self.current_request('model_fragment') if self.page.model.atoms else dict(operation='model_fragment')
            request.update(action=action,packet=packet,**options)
            source=self.page.source;quantum=copy.deepcopy(self.quantum_draft())
            quantum.update(charge_text='',multiplicity_text='',options={})
            old_ids=set((self.page.chemical_graph or {}).get('atom_ids',[]))
            def received(result):
                if dialog and self.fragment_dialog is not dialog:return
                if stamp!=self.stamp():
                    self.wb.notice('片段处理期间分子已变化，未采用旧结果')
                    if dialog:dialog.reject()
                    return
                if '_fragment_error' in result:
                    if dialog:dialog.set_submitting(False)
                    raise ValueError(result['_fragment_error'])
                if action=='extract':
                    molecule=dict(operation='model_info',molblock=result['molblock'],atom_ids=result['atom_ids'],
                        coordinates=[[a[k] for k in ('x','y','z')] for a in result['atoms']],layout2d=result['layout2d'],
                        frozen_ids=result['frozen_atom_ids'],internal_constraints=result['internal_constraints'],
                        geometry_centers=result['geometry_centers'],stereo_bond_preferences=result['stereo_bond_preferences'],
                        coordinate_provenance=result['coordinate_provenance'],preparation_state=result['preparation_state'],
                        fragment_transfer=validate_transfer_metadata(result['fragment_transfer'],result['atom_ids']),
                        atom_metadata=[dict(atom_id=i,**{key:a[key] for key in ATOM_LABEL_FIELDS}) for i,a in zip(result['atom_ids'],result['atoms'])])
                    payload=dict(kind='molcpmpass_molecule',schema_version=1,coordinate_unit='angstrom',molecule=molecule,
                        qm_atom_ids=[i for i,a in zip(result['atom_ids'],result['atoms']) if a['qm']],quantum=quantum,source=str(source or ''))
                    try:
                        with destination.open('x',encoding='utf-8') as stream:stream.write(json.dumps(payload,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
                    except Exception:
                        if dialog:dialog.set_submitting(False)
                        raise
                    self.wb.desktop.remember(destination);self.model_note.setText('已另存：'+str(destination))
                else:
                    self.page._fit_next_render=True;self.canvas.fitted=False
                    self.page.accept_molecule(result,source)
                    selected=[i for i in result['atom_ids'] if i not in old_ids]
                    if dialog and dialog.activity:
                        active=dialog.activity['atom_id']
                        mapping=result.get('coordinate_provenance',{}).get('original_id_map',result['fragment_transfer']['id_map'])
                        if active not in mapping:
                            active=next((h['host_id'] for h in dialog.original_inspection.get('source_hydrogens',[]) if h['atom_id']==active),None)
                        if active in mapping:selected=[mapping[active]]
                    self.select_atom_ids(selected)
                    self.model_note.setText('片段已接入；请检查几何与电子态，再优化或计算。' if action=='graft'
                                           else '片段已放置；请检查连接与电子态，再优化或计算。')
                if dialog:dialog.accept()
            def calculate():
                try:return core.chemical_request('model_fragment',**{k:v for k,v in request.items() if k!='operation'})
                except Exception as exc:return dict(_fragment_error=str(exc))
            if dialog:dialog.set_submitting(True)
            if self.wb.async_call(calculate,received) is None and dialog:dialog.set_submitting(False)
        except (OSError,ValueError,TypeError) as exc:self.wb.notice(str(exc))

    def encode_document(self,request,quantum,qm_atom_ids,source,history):
        payload=dict(kind='molcpmpass_molecule',schema_version=1,coordinate_unit='angstrom',molecule=request,
            qm_atom_ids=qm_atom_ids,quantum=quantum,source=str(source or ''))
        self.check_quantum_draft(quantum,complete=True)
        if history is not None:payload['crop_history']=encode_crop_history(history)
        encoded=json.dumps(payload,ensure_ascii=False,allow_nan=False,indent=2)+'\n'
        if len(encoded.encode('utf-8'))>16*1024*1024:raise ValueError('分子工作档案超过 16 MiB')
        return encoded

    def _document_save_values(self):
        p=self.page
        request=copy.deepcopy(self.current_request('model_info'))
        ids=request.get('atom_ids')
        if (not isinstance(ids,list)or len(ids)!=len(p.model.atoms)
                or any(not isinstance(i,str)or not i for i in ids)or len(set(ids))!=len(ids)
                or any(type(atom.qm)is not bool for atom in p.model.atoms)):
            raise ValueError('当前原子身份或 QM 标记不完整，无法保存分子工作档案。')
        qm=[identity for identity,atom in zip(ids,p.model.atoms)if atom.qm]
        if qm!=request.get('protected_ids'):raise ValueError('当前 QM 标记与档案来源不一致')
        quantum=copy.deepcopy(self.quantum_draft())
        return dict(request=request,quantum=quantum,qm_atom_ids=qm,
            source=str(p.source)if p.source else None,
            history=copy.deepcopy(p.history.export_crop_history(quantum)))

    def _document_save_snapshot(self):
        p=self.page;binding=p.history.save_binding()
        if not p.model.atoms:raise ValueError('当前没有可保存的原子。')
        if binding['pending_coordinates']:raise ValueError('请先应用或取消原子表中的坐标修改')
        if _has_periodic_metadata(p.chemical_graph or {})or core._simple_coordinate_periodicity(p.source)is True:
            raise ValueError('分子工作档案尚不能完整保留晶胞或周期信息；请保留原始周期结构文件。')
        if len(p.model.atoms)>500:
            raise ValueError('分子工作档案目前支持最多 500 个原子；请保留大型体系的原始结构和计算文件。')
        if not p.molblock:
            raise ValueError('当前结构未解析化学连接；分子工作档案暂不能完整保存此结构，请保留原始文件。')
        values=self._document_save_values()
        encoded=self.encode_document(values['request'],values['quantum'],values['qm_atom_ids'],values['source'],values['history'])
        if binding!=p.history.save_binding():raise ValueError('准备保存期间数据已变化，请重新保存。')
        return dict(binding=binding,values=values,encoded=encoded)

    def _require_document_save_current(self,snapshot):
        message='保存期间分子、计算设置或编辑记录已变化；当前修改尚未保存，请重新保存。'
        try:
            binding=self.page.history.save_binding()
            if binding!=snapshot['binding']or binding['pending_coordinates']:raise ValueError(message)
            values=self._document_save_values()
            if values!=snapshot['values']or binding!=self.page.history.save_binding():raise ValueError(message)
        except (OSError,ValueError,TypeError,KeyError,RecursionError)as exc:
            raise ValueError(message)from exc

    def save_document(self,name=None):
        """Write one owned pre-chooser snapshot; acknowledge only that current state."""
        written=False;path=None
        try:
            snapshot=self._document_save_snapshot()
            if not name:
                name,_=QFileDialog.getSaveFileName(self,'保存分子工作档案','molecule.molcpmpass.json','MolCpmpass (*.molcpmpass.json)')
                if not name:return
                if not name.lower().endswith('.molcpmpass.json'):name+='.molcpmpass.json'
            path=Path(name).expanduser();source=snapshot['values']['source']
            if source and path.resolve()==Path(source).expanduser().resolve():
                raise ValueError('请另存为新文件，原始结构保持不变')
            self._require_document_save_current(snapshot)
            with path.open('x',encoding='utf-8',newline='\n')as stream:
                stream.write(snapshot['encoded'])
            written=True
            self._require_document_save_current(snapshot)
            self.page.history.mark_saved();self.wb.desktop.remember(path)
            self.wb.status.setText('已另存：'+str(path));return path
        except (OSError,ValueError,TypeError,KeyError,RecursionError)as exc:
            message=str(exc)
            if written:
                prefix='快照已写出，当前修改尚未标为已保存。'
                presentation=getattr(self.wb.window,'presentation',None)
                if presentation is not None and presentation.language=='en':
                    prefix=presentation.english(prefix);message=presentation.english(message)
                message=prefix+' '+str(path)+'\n'+message
            self.wb.notice(message)

    def open_document(self,name):
        try:
            path=Path(name)
            if path.stat().st_size>16*1024*1024:raise ValueError('分子工作档案超过 16 MiB')
            data=json.loads(path.read_text(encoding='utf-8'))
            if data.get('kind')!='molcpmpass_molecule' or data.get('schema_version')!=1 or data.get('coordinate_unit')!='angstrom':raise ValueError('无法识别的分子工作档案或坐标单位')
            quantum=data.get('quantum',{})
            if not isinstance(quantum,dict):raise ValueError('工作档案中的量化设置须为对象')
            if 'max_steps' in quantum and (type(quantum['max_steps'])is not int or not 1<=quantum['max_steps']<=2000):
                raise ValueError('工作档案中的量化优化步数须为 1–2000 的整数')
            quantum=self.check_quantum_draft(quantum)
            portable=data.get('crop_history')
            if 'crop_history'in data and not isinstance(portable,dict):raise ValueError('裁切历史的数量或当前位置无效')
            if portable is not None:
                portable=decode_crop_history(portable)
                if not isinstance(portable,dict)or not isinstance(portable.get('states'),list):raise ValueError('裁切历史的数量或当前位置无效')
                for state in portable['states']:
                    if not isinstance(state,dict):raise ValueError('裁切历史状态字段无效或不完整')
                    if 'quantum_draft'in state:self.check_quantum_draft(state['quantum_draft'],complete=True)
            request=data['molecule'];ids=request['atom_ids'];frozen=request.get('frozen_ids',[]);qm=data.get('qm_atom_ids',[])
            if not isinstance(ids,list) or not 1<=len(ids)<=500 or len(set(ids))!=len(ids) or any(not isinstance(i,str) or not i for i in ids):raise ValueError('工作档案的原子身份无效')
            if not isinstance(request.get('coordinates'),list) or len(request['coordinates'])!=len(ids):raise ValueError('工作档案缺少逐原子的坐标')
            if not isinstance(frozen,list) or not isinstance(qm,list):raise ValueError('工作档案的原子标记格式无效')
            if any(i not in ids for i in frozen+qm):raise ValueError('工作档案的冻结或 QM 原子身份不匹配')
            constraints=normalize_constraints(request.get('internal_constraints',[]),ids)
            _check_crop_context(request.get('coordinate_provenance'))
            transfer=validate_transfer_metadata(request['fragment_transfer'],ids) if 'fragment_transfer' in request else None
            if not self.page.history.confirm_replace():return False
            self.page._document_token+=1;self.page._view_token+=1;stamp=self.stamp();opening_draft=self.quantum_draft()
            def received(result):
                if stamp!=self.stamp():self.wb.notice('读取档案期间分子已变化，未覆盖当前编辑');return
                if portable is not None and opening_draft!=self.quantum_draft():
                    self.wb.notice('读取裁切档案期间计算设置已变化，未覆盖当前编辑');return
                if portable is not None:
                    self.page._fit_next_render=True;self.page._measurement_order=[]
                    self.page.history.install_crop_history(result['crop_history'],path)
                    self.model_note.setText('已恢复裁切前后的撤销与重做记录。'if result['restorable_crop_origins']==result['historical_crop_origins']
                        else '已恢复保留的编辑记录；较早裁切只保留来源记录。')
                    self.wb.desktop.remember(path);return
                result['frozen_atom_ids']=list(frozen)
                result['internal_constraints']=constraints
                if transfer is not None:result['fragment_transfer']=copy.deepcopy(transfer)
                provenance=request.get('coordinate_provenance')
                if isinstance(provenance,dict):result['coordinate_provenance']=copy.deepcopy(provenance)
                preparation=request.get('preparation_state')
                if isinstance(preparation,str) and preparation and len(preparation)<=128:
                    result['preparation_state']=preparation
                for identity,a in zip(result['atom_ids'],result['atoms']):a['qm']=identity in qm
                self.page.accept_molecule(result,path,reset_history=True)
                self.restore_quantum_draft(dict({'options':{}},**quantum))
                self.page.history.mark_saved()
                self.wb.desktop.remember(path)
            def calculate():
                if portable is not None:return core.chemical_request('model_document',document=data)
                return core.chemical_request('model_info',**dict(
                {key:request.get(key) for key in ('molblock','atom_ids','coordinates','layout2d')},
                geometry_centers=request.get('geometry_centers',[]),
                stereo_bond_preferences=request.get('stereo_bond_preferences',[]),
                **({'no_implicit_hydrogens':request['no_implicit_hydrogens']} if 'no_implicit_hydrogens'in request else {}),
                **({'atom_metadata':request['atom_metadata']} if 'atom_metadata'in request else {})))
            self.wb.async_call(calculate,received)
            return True
        except (OSError,ValueError,KeyError,TypeError,AttributeError) as exc:self.wb.notice(str(exc));return False

    def optimize_selected(self,checked=False,*,invert=False):
        try:
            request=self.current_request('model_optimize');selected=self.selected_ids()
            if not selected:raise ValueError('请先选择需要整理或保留不动的原子')
            movable=([i for i in request['atom_ids'] if i not in selected] if invert else selected)
            optimization_scope(request['atom_ids'],request['frozen_ids'],movable)
            self.start_model_job('model_optimize',dict(movable_atom_ids=movable))
        except ValueError as exc:self.wb.notice(str(exc))

    def clean_geometry(self,checked=False,*,scope='all'):
        try:
            request=self.current_request('model_geometry_clean')
            options={}
            if scope!='all':
                selected=self.selected_ids()
                if not selected:raise ValueError('请先选择需要整理或保留不动的原子')
                options['movable_atom_ids']=([i for i in request['atom_ids'] if i not in selected]
                                            if scope=='outside' else selected)
            optimization_scope(request['atom_ids'],request['frozen_ids'],options.get('movable_atom_ids'))
            self.start_model_job('model_geometry_clean',options)
        except ValueError as exc:self.wb.notice(str(exc))

    def start_model_job(self,operation,options=None):
        if self.job or self.wb.controller.busy() or self.wb.pending or self.wb.window.runner.is_running():
            self.wb.notice('已有本地任务运行中，请等待完成或停止当前任务');return
        try:
            from .molecular_coordination import require_complete
            require_complete(self.page.chemical_graph or {})
            request=self.current_request(operation);request['max_steps']=self.max_steps.value()
            if operation in {'model_embed','model_geometry_clean'}:
                request['geometry_reference_policy']=GEOMETRY_REFERENCE_DECLARED_INTERNAL
            if operation=='model_embed':
                request.update(seed=self.seed.value(),generation_policy=GENERATION_POLICY_JOINT)
            elif operation!='model_geometry_clean':
                request.update(method=self.method.currentData(),count=self.conformer_count.value(),seed=self.seed.value())
            if options:request.update(copy.deepcopy(options))
            if operation in {'model_optimize','model_geometry_clean'}:
                optimization_scope(request['atom_ids'],request['frozen_ids'],request.get('movable_atom_ids'))
            source_graph=geometry_cleanup_source(self.page.chemical_graph) if operation in {'model_geometry_clean','model_embed'} else None
            record=core.new_run(self.wb.output_parent(),'molecular_'+operation.removeprefix('model_'),
                core.configuration()['chemical_python'],['-B',str(Path(__file__).with_name('molecular_worker.py')),'molecule_request.json','molecule_result.json'],
                generated={'molecule_request.json':json.dumps(request,ensure_ascii=False)})
            # Pin complete output bytes first. These two operations then use
            # their mandatory32MiB scientific reader, not the4MiB settings parser.
            result_format='file' if operation in {'model_geometry_clean','model_embed'} else 'json'
            record['expected_outputs']=[{'path':'molecule_result.json','format':result_format}]
            record['molecular_source']={'document_token':self.page._document_token,'fingerprint':self.stamp()[1],'source':str(self.page.source or '')}
            record['timeout_seconds']=300
            core.atomic_json(Path(record['directory'])/'run.json',record)
            self.job={'id':record['id'],'operation':operation,'stamp':self.stamp(),'request':copy.deepcopy(request)}
            if source_graph is not None:self.job['source_graph']=source_graph
            self.wb.controller.start(record)
            self.optimization_status.setText('正在计算，可在任务页查看进度。')
            if operation=='model_embed':self.model_note.setText('正在生成三维，可在任务页查看进度。')
        except (OSError,ValueError) as exc:self.job=None;self.wb.notice(str(exc))

    def stop_job(self):
        if self.job and self.job.get('reading'):
            self.job['adoption_cancelled']=True
            self.optimization_status.setText('结果核对已取消，未采用新坐标。')
            if self.job['operation']=='model_embed':self.model_note.setText(self.optimization_status.text())
        elif self.job and self.wb.controller.record and self.wb.controller.record['id']==self.job['id']:
            self.wb.controller.stop()

    def engine_changed(self,*_):
        cp2k=self.engine.currentData()=='cp2k';pyscf=self.engine.currentData()=='pyscf'
        self.quantum_method.setText('PBE' if cp2k or pyscf else 'B3LYP')
        self.basis.setText('DZVP-MOLOPT-SR-GTH' if cp2k else 'def2-svp' if pyscf else 'def2SVP')
        self.run_quantum_action.setText('运行 PySCF' if pyscf else '运行 CP2K' if cp2k else '运行量化计算')
        self.run_quantum_action.setEnabled(cp2k or pyscf)
        self.quantum_bundle=None

    def quantum_runtime_seconds(self):
        minutes=self.quantum_options.get('run_time_limit_minutes',60)
        if type(minutes) is not int or not 1<=minutes<=1440:
            raise ValueError('最长运行时间须为 1–1440 分钟，请在电子结构选项中核对')
        return minutes*60

    def quantum_settings(self):
        try:charge=int(self.total_charge.text().strip());multiplicity=int(self.multiplicity.text().strip())
        except ValueError:raise ValueError('请明确填写总电荷和自旋多重度')
        settings=dict(engine=self.engine.currentData(),task=self.quantum_task.currentData(),charge=charge,multiplicity=multiplicity,
            method=self.quantum_method.text().strip(),basis=self.basis.text().strip(),threads=self.threads.value(),max_steps=self.quantum_max_steps.value())
        if set(self.quantum_options)-{'solvent','excited','fields','scan','scan_atom_ids','neb','stability','ts','dft_grid_level','run_time_limit_minutes'}:raise ValueError('量化附加设置含未支持的字段')
        options=copy.deepcopy(self.quantum_options);options.pop('run_time_limit_minutes',None)
        settings.update(options)
        if settings['task']!='excited':settings.pop('excited',None)
        if settings['task']=='scan':
            ids=(self.page.chemical_graph or {}).get('atom_ids',[]);selected=settings.pop('scan_atom_ids',[])
            from .electronic_options import normalize_scan,scan_axes
            scan=settings.get('scan');axes=scan_axes(normalize_scan(scan,len(ids)))
            groups=selected if 'axes' in scan else [selected]
            if not isinstance(groups,list) or len(groups)!=len(axes):raise ValueError('请为当前分子设置扫描原子与范围')
            for axis,group in zip(axes,groups):
                if (not isinstance(group,list) or len(group)!=len(axis['atom_indices'])
                        or any(not isinstance(i,str) or i not in ids for i in group) or len(set(group))!=len(group)):
                    raise ValueError('请为当前分子设置扫描原子与范围')
                axis['atom_indices']=[ids.index(i) for i in group]
            settings['scan']=normalize_scan(dict(axes=axes) if 'axes' in scan else axes[0],len(ids))
        return settings

    def make_quantum(self):
        if self.coordinate_draft is not None:
            raise ValueError('请先应用或取消原子表中的坐标修改')
        graph=self.page.chemical_graph or {}
        from .molecular_coordination import require_complete
        require_complete(graph)
        if graph.get('properties',{}).get('implicit_hydrogens',0):
            raise ValueError('当前连接表仍有未显式表示的氢，请先“生成三维并补氢”并核对结构')
        atoms=[dict(element=a.element,x=a.x,y=a.y,z=a.z) for a in self.page.model.atoms]
        ids=graph.get('atom_ids',[]);frozen=[i for i,v in enumerate(ids) if v in graph.get('frozen_atom_ids',[])]
        for atom,identity in zip(atoms,ids):atom['atom_id']=identity
        isotopes=graph.get('isotope_numbers',[])
        if isotopes and len(isotopes)!=len(atoms):raise ValueError('同位素信息与原子数不一致')
        masses=graph.get('atomic_masses_amu',[])
        if len(masses)==len(atoms) and any(isotope and mass is None for isotope,mass in zip(isotopes,masses)):
            raise ValueError('当前分子含未登记质量的核素，请核对或明确清除标记后计算；不能用质量数代替原子质量')
        for atom,isotope in zip(atoms,isotopes):atom['isotope']=isotope
        settings=self.quantum_settings()
        settings['internal_constraints']=[dict(kind=r['kind'],atom_indices=[ids.index(i) for i in r['atom_ids']],target=r['target'])
            for r in normalize_constraints(graph.get('internal_constraints',[]),ids)]
        bundle=build_input(atoms,settings,frozen)
        bundle['source_atoms']=atoms;bundle['stamp']=self.stamp();bundle['quantum_draft']=self.quantum_draft()
        self.quantum_bundle=bundle;self.quantum_preview.setPlainText(bundle['text']);return bundle

    def preview_quantum(self):
        try:return self.make_quantum()
        except ValueError as exc:self.wb.notice(str(exc))

    def export_quantum(self):
        try:
            bundle=self.make_quantum()
            source=(self.current_request('model_info') if self.page.molblock
                    else dict(operation='explicit_quantum_source',atoms=bundle['source_atoms']))
            input_bytes=bundle['text'].encode('utf-8')
            proof=dict(bundle['metadata'],source_molecule=source,
                       input_sha256=hashlib.sha256(input_bytes).hexdigest())
            proof_text=json.dumps(proof,ensure_ascii=False,allow_nan=False,indent=2)+'\n'
            name,_=QFileDialog.getSaveFileName(self,'导出输入',bundle['filename'],'计算输入 (*.inp *.gjf *.json)')
            if not name:return
            if bundle['stamp']!=self.stamp() or bundle['quantum_draft']!=self.quantum_draft():
                raise ValueError('选择导出位置期间分子或计算设置已变化，请重新生成输入')
            path=Path(name)
            if path.exists() or Path(name+'.molecule.json').exists():raise ValueError('目标已存在，请选择新名称')
            with path.open('xb') as stream:stream.write(input_bytes)
            with Path(name+'.molecule.json').open('x',encoding='utf-8',newline='\n') as stream:
                stream.write(proof_text)
            self.wb.status.setText('已导出：'+name)
        except (OSError,ValueError) as exc:self.wb.notice(str(exc))

    def send_to_expert(self):
        try:
            bundle=self.make_quantum()
            if bundle['metadata']['engine']!='cp2k':raise ValueError('此编辑器使用 CP2K 输入；Gaussian / ORCA 请另存输入文件')
            if bundle['metadata'].get('driver')=='energy_force_equalities':
                raise ValueError('此约束优化或扫描请在分子计算工作区运行；进阶编辑器接受原生 CP2K 输入')
            self.wb.qmmm.mode.setCurrentIndex(0);self.wb.qmmm.editor.setPlainText(bundle['text'])
            self.wb.qmmm.coordinate.clear();self.wb.qmmm.input_source=None;self.wb.navigate('qmmm')
        except ValueError as exc:self.wb.notice(str(exc))

    def start_quantum(self,bundle=None):
        if self.coordinate_draft is not None:
            self.wb.notice('请先应用或取消原子表中的坐标修改');return
        if self.job or self.wb.controller.busy() or self.wb.pending or self.wb.window.runner.is_running():
            self.wb.notice('已有本地任务运行中，请等待完成或停止当前任务');return
        try:
            if bundle is None:bundle=self.make_quantum()
            if not isinstance(bundle,dict) or bundle.get('stamp')!=self.stamp():
                raise ValueError('量化输入来自先前的分子状态，请重新生成输入')
            if bundle.get('quantum_draft',self.quantum_draft())!=self.quantum_draft():
                raise ValueError('量化输入来自先前的计算设置，请重新生成输入')
            time_limit=self.quantum_runtime_seconds()
            engine=bundle['metadata']['engine']
            cp2k_equalities=engine=='cp2k' and bundle['metadata'].get('driver')=='energy_force_equalities'
            if engine=='pyscf' or cp2k_equalities:
                config=core.configuration()
                if engine=='pyscf':
                    observed=next((r for r in self.wb.settings.results if r['key']=='chemical_python'),None)
                    version=(observed or {}).get('capabilities',{}).get('pyscf','')
                    if not version or not version[0].isdigit():raise ValueError('当前化学计算环境尚未配置可用的 PySCF；请先检查环境设置')
                else:
                    program=Path(config['cp2k']).resolve()
                    library=program.parent.parent/'lib/libcp2k.so'
                    if not program.is_file() or not library.is_file():
                        raise ValueError('配置的 CP2K 安装缺少已核验的 libcp2k 能量/力接口')
                    refs=core.validate_cp2k_references(bundle['force_input'],[],config['cp2k_data'])
                    engine_contract=dict(program_path=str(program),program_sha256=core.sha256(program),
                                         library_path=str(library),library_sha256=core.sha256(library),
                                         validated_references=refs)
                source=self.current_request('model_info') if self.page.molblock else dict(operation='explicit_quantum_source',atoms=bundle['source_atoms'])
                filename=bundle['filename']
                generated={filename:bundle['text'],'source_molecule.json':json.dumps(source)}
                if bundle.get('derived_source_text'):generated['derived_source.json']=bundle['derived_source_text']
                kind='cp2k_molecular' if cp2k_equalities else 'pyscf_molecular'
                record=core.new_run(self.wb.output_parent(),kind,config['chemical_python'],
                    ['-B',str(Path(__file__).with_name('electronic_worker.py')),filename,'electronic_result.json'],
                    generated=generated,threads=self.threads.value())
                record['expected_outputs']=[{'path':'electronic_result.json','format':'json'},{'path':'methods.json'}]
                if cp2k_equalities:
                    record['expected_outputs'] += [{'path':name} for name in ('cp2k.out','input.inp','evaluations.jsonl','optimized.xyz')]
                    record['method_request']={'run_type':'ENERGY_FORCE'}
                    record['validated_references']=refs
                    record['engine_contract']=engine_contract
                else:
                    record['expected_outputs'] += [{'path':name} for name in ('pyscf.log','wavefunction.molden','wavefunction.chk')]
                settings=json.loads(bundle['text'])['settings']
                if settings.get('fields',{}).get('kinds') or settings.get('excited',{}).get('nto'):record['expected_outputs'] += [{'path':'fields.json','format':'json'},{'glob':'*.cube'}]
                if settings['task']=='excited':record['expected_outputs'].append({'path':'excitations.csv'})
                if settings['task']=='scan':record['expected_outputs'] += [{'path':'scan.json','format':'json'},{'path':'scan.csv'}]
                if settings['task']=='neb':record['expected_outputs'] += [{'path':'neb.json','format':'json'}]
                if settings['task']=='irc':record['expected_outputs'] += [{'path':'irc.json','format':'json'},{'path':'hessian.npy'}]
                if settings['task'] in {'freq','optfreq'}:record['expected_outputs'].append({'path':'hessian.npy'})
                if settings['task']=='ts':record['expected_outputs'] += [{'path':'saddle_optimization.json','format':'json'},{'path':'hessian.npy'}]
                if settings.get('stability',{}).get('mode','none')!='none':record['expected_outputs'].append({'path':'stability.json','format':'json'})
                record['timeout_seconds']=time_limit
                record['molecular_source']=dict(document_token=self.page._document_token,fingerprint=self.stamp()[1])
                core.atomic_json(Path(record['directory'])/'run.json',record)
                self.job=dict(id=record['id'],operation='cp2k_equalities' if cp2k_equalities else 'pyscf',stamp=self.stamp(),display_stamp=self.display_stamp(),quantum_draft=self.quantum_draft(),request=source,bundle=bundle)
                if cp2k_equalities:self.job['engine_contract']=engine_contract
                name='CP2K' if cp2k_equalities else 'PySCF'
                self.wb.controller.start(record);self.optimization_status.setText(name+' 正在计算，可在任务页查看日志。');return
            if bundle['metadata']['engine']!='cp2k':raise ValueError('此按钮执行已配置的 CP2K；Gaussian/ORCA 当前仅生成输入')
            config=core.configuration()
            refs=core.validate_cp2k_references(bundle['text'],[],config['cp2k_data'])
            source=self.current_request('model_info')
            record=core.new_run(self.wb.output_parent(),'cp2k_molecular',config['cp2k'],['-i','input.inp','-o','cp2k.out'],
                generated={'input.inp':bundle['text'],'source_molecule.json':json.dumps(source),'molecular_projection.json':json.dumps(bundle['metadata'])},threads=self.threads.value())
            record['expected_outputs']=[{'path':'cp2k.out'}]
            if bundle['metadata']['task']=='opt':record['expected_outputs'].append({'path':'molecule-pos-1.xyz'})
            record['method_request']={'run_type':bundle['metadata']['run_type']};record['validated_references']=refs;record['timeout_seconds']=time_limit
            core.atomic_json(Path(record['directory'])/'run.json',record)
            self.job={'id':record['id'],'operation':'cp2k','stamp':self.stamp(),'display_stamp':self.display_stamp(),'quantum_draft':self.quantum_draft(),'request':source,'bundle':bundle}
            self.wb.controller.start(record);self.optimization_status.setText('CP2K 正在计算。')
        except (OSError,ValueError) as exc:self.job=None;self.wb.notice(str(exc))

    def job_changed(self):
        if not self.job or self.job.get('reading') or self.wb.controller.busy():return
        matching=[r for r in self.wb.controller.records if r['id']==self.job['id']]
        if not matching:return
        record=matching[-1];job=self.job;self.job=None
        self.result_status.setText('任务：'+record['status']+' · '+record['directory'])
        self.optimization_status.setText(self.result_status.text())
        if record['status']!='process_succeeded':
            if job['operation']=='model_embed':
                message='三维生成未完成，未采用结果。'
                self.optimization_status.setText(message);self.model_note.setText(message)
                if record['status']!='cancelled':self.wb.notice(message)
            if job['operation']=='model_optimize' and self.geometry_dialog:
                message='几何优化未完成，未采用结果。'
                detail=None
                try:
                    with (Path(record['directory'])/'execution.log').open(errors='replace') as stream:
                        lines=stream.read(4096).splitlines()
                    prefix='Molecular preparation failed: '
                    detail=next((line[len(prefix):] for line in lines if line.startswith(prefix)),None)
                    if detail:message+='\n'+detail
                except OSError:pass
                self.optimization_status.setText(message);self.geometry_dialog.status.setText(message)
            return
        try:
            directory=Path(record['directory'])
            if job['operation'] in {'model_geometry_clean','model_embed'}:
                generation=job['operation']=='model_embed'
                self.optimization_status.setText('正在核对三维生成结果。' if generation else '正在核对几何整理结果。')
                job['reading']=True;self.job=job
                def adoption(status):
                    record['molecular_adoption']=dict(status=status,operation=job['operation'])
                    try:core.atomic_json(directory/'run.json',record)
                    except OSError as exc:self.wb.notice(str(exc))
                def validate():
                    try:
                        return core.chemical_request('model_generation_validate' if generation else 'model_geometry_validate',result_path=str(directory/'molecule_result.json'),
                            record=record,submitted_request=job['request'],source_graph=job['source_graph'])
                    except Exception as exc:return dict(error=str(exc))
                def received(value):
                    self.job=None
                    if job.get('adoption_cancelled'):
                        adoption('cancelled_during_validation')
                        self.optimization_status.setText('结果核对已取消，未采用新坐标。')
                        if generation:self.model_note.setText(self.optimization_status.text())
                        return
                    if 'error' in value:
                        adoption('validation_failed')
                        self.optimization_status.setText('三维生成结果核对失败，未采用。' if generation else '几何整理结果核对失败，未采用。')
                        if generation:self.model_note.setText(self.optimization_status.text())
                        self.wb.notice(value['error']);return
                    result=value['candidate'];proof=value['validation'];self.last_result=result
                    note=(f"三维生成 · 补入 {len(proof['added_hydrogen_atom_ids'])} 个氢原子 · 约束 {len(proof['constraint_observations'])} 项" if generation
                          else f"几何整理 · 无量纲偏差 {proof['cost_before']:.6g} → {proof['cost_after']:.6g}")
                    if job['stamp']!=self.stamp():
                        adoption('source_changed')
                        note+=' · 分子已修改，未采用';self.wb.notice('三维生成结果已保留，但当前分子已修改，未覆盖编辑' if generation else '几何整理结果已保留，但当前分子已修改，未覆盖编辑')
                    elif not proof['complete']:
                        adoption('incomplete')
                        note+=' · 未通过完整检查，未采用';self.wb.notice('三维生成未通过完整检查，结果已保留，未自动采用' if generation else '几何整理未通过完整检查，结果已保留，未自动采用')
                        if generation:
                            reasons=dict(defined_stereochemistry='已定义立体构型未保留',hard_constraints='内坐标约束未满足',
                                refinement_error='约束调整失败，请核对约束或查看任务记录',atomic_overlap='存在严重原子重合',
                                native_convergence='约束调整未收敛',geometric_reference='仍有未满足的几何参考',declared_geometry='配位几何或位点顺序未保留')
                            note+=' · '+'；'.join(reasons[k] for k in proof['incomplete_reasons'])
                    elif not proof['coordinates_changed']:
                        adoption('unchanged')
                        note+=' · 坐标未改变' if generation else ' · 已满足几何目标，坐标未改变'
                    else:
                        result['coordinate_provenance'].update(result_path=proof['result_path'],result_sha256=proof['result_sha256'])
                        if generation:self.canvas.fitted=False;self.page._fit_next_render=True
                        if self.commit(result) is False:adoption('document_rejected');return
                        adoption('adopted')
                        note+=' · 坐标已更新，尚未进行能量优化'
                        if generation:
                            self.view_tabs.setCurrentIndex(0);self.drag_mode.setCurrentIndex(0)
                            self.computed_signature=None
                    if generation:
                        if result['properties']['fragments']>1:
                            note+=' · '+FRAGMENT_GENERATION_SCOPE
                        conflicts=(proof.get('refinement_review') or {}).get('explicit_distance_prior_conflicts',[])
                        if conflicts:note+=f' · {len(conflicts)} 处指定距离超出几何参考区间'
                        if (proof['newly_defined_stereocenter_atom_ids'] or proof['newly_defined_double_bond_atom_ids']
                                or proof['unassigned_stereochemistry']):
                            note+=' · 生成的构象含此前未指定的立体构型，请核对'
                        if proof['added_qm_hydrogen_atom_ids']:
                            note+=' · 新增氢沿用所连原子的QM/MM划分'
                        self.model_note.setText(note)
                    default=((proof.get('refinement_review')or{}).get('default_reference_observations')if generation
                             else(proof.get('default_reference_observations')or{}).get('after'))
                    notice=_default_reference_notice(default)
                    if notice:
                        note+=' · '+notice
                        if generation:self.model_note.setText(note)
                    self.optimization_status.setText(note)
                    if self.geometry_dialog:
                        self.geometry_dialog.refresh();self.geometry_dialog.status.setText(note)
                if self.wb.async_call(validate,received) is None:
                    self.job=None
                    adoption('validation_not_started')
                    self.optimization_status.setText('三维生成结果尚未核对，请保留结果目录。' if generation else '几何整理结果尚未核对，请保留结果目录。')
                    if generation:self.model_note.setText(self.optimization_status.text())
                return
            if job['operation'] in {'pyscf','cp2k_equalities'}:
                parsed=read_quantum_output(directory/'electronic_result.json')
                if parsed.get('scan'):validate_scan_report(parsed,json.loads(job['bundle']['text']))
                name='CP2K' if job['operation']=='cp2k_equalities' else 'PySCF'
                if parsed['engine']!=name or parsed['calculation']!=json.loads(job['bundle']['text'])['settings']:
                    raise ValueError('计算结果的引擎或设置与提交作业不一致，未采用')
                if job['operation']=='cp2k_equalities':
                    expected=job['engine_contract'];actual=parsed.get('engine_identity',{})
                    if (any(actual.get(key)!=expected[key] for key in ('program_path','program_sha256','library_path','library_sha256'))
                            or parsed.get('validated_references')!=expected['validated_references']):
                        raise ValueError('计算结果的引擎或设置与提交作业不一致，未采用')
                parsed['_stamp']=job['stamp'];parsed['_quantum_draft']=job['quantum_draft'];self.external_result=parsed
                self.quantum_display_stamp=job.get('display_stamp',job['stamp']);self.show_result_kind('quantum');self.update_quantum_summary()
                if not parsed.get('normal') or not parsed.get('scf_converged'):raise ValueError(name+' 结果未通过 SCF 检查，未采用')
                self.optimization_status.setText(self.result_status.text())
                if parsed['optimized']:
                    if job['stamp']!=self.stamp() or job['quantum_draft']!=self.quantum_draft():
                        self.wb.notice(name+' 结果已保留，但分子或计算设置已修改，未自动采用')
                    else:
                        request=copy.deepcopy(job['request']);request['coordinates']=[[a[k] for k in ('x','y','z')] for a in parsed['atoms']]
                        request['require_same_stereo']=True
                        observations=constraint_observations(request['coordinates'],request['atom_ids'],request['internal_constraints'])
                        if any(not r['satisfied'] for r in observations):raise ValueError(name+' 结果未满足当前内坐标约束')
                        for identity in request['frozen_ids']:
                            i=request['atom_ids'].index(identity)
                            if request['coordinates'][i]!=job['request']['coordinates'][i]:raise ValueError(name+' 结果改变了冻结原子')
                        proof=dict(engine=name,engine_identity=parsed.get('engine_identity'),method=parsed['method'],basis=parsed['basis'],charge=parsed['charge'],multiplicity=parsed['multiplicity'],
                            source_proof=dict(snapshot_path=str(directory/'electronic_result.json'),sha256=core.sha256(directory/'electronic_result.json')),energy_hartree=parsed['energy_hartree'],calculation=parsed['calculation'])
                        proof['cp2k_version' if name=='CP2K' else 'pyscf_version']=parsed['cp2k_version' if name=='CP2K' else 'pyscf_version']
                        request['coordinate_provenance']=proof
                        stamp=self.stamp()
                        def received(result):
                            if stamp!=self.stamp() or job['quantum_draft']!=self.quantum_draft():self.wb.notice('读取结果时分子或计算设置已变化，未采用');return
                            result['coordinate_provenance']=proof;result['quantum_result']=parsed;self.commit(result)
                            self.computed_signature=self.page.history.geometry_signature()
                            self.quantum_display_stamp=self.display_stamp();self.update_quantum_summary()
                        self.wb.async_call(lambda:core.chemical_request('model_info',**{k:v for k,v in request.items() if k!='operation'}),received)
                elif job['bundle']['metadata']['task'] in {'opt','optfreq'}:self.wb.notice(name+' 优化未通过收敛检查，结果已保留，未自动采用')
                self.tabs.setCurrentIndex(3);return
            if job['operation']=='cp2k':
                parsed=read_quantum_output(directory/'cp2k.out');parsed['_stamp']=job['stamp'];self.external_result=parsed
                self.quantum_display_stamp=job.get('display_stamp',job['stamp']);self.show_result_kind('quantum');self.update_quantum_summary()
                if job['bundle']['metadata']['task']=='opt':
                    if not parsed['optimized']:raise ValueError('CP2K 未报告几何优化收敛，未回写当前分子')
                    geometry=cp2k_coordinates(directory/'molecule-pos-1.xyz',job['bundle']['metadata'],job['bundle']['source_atoms'])
                    request=copy.deepcopy(job['request']);request['coordinates']=[[a[k] for k in ('x','y','z')] for a in geometry['atoms']]
                    request['require_same_stereo']=True
                    if job['stamp']==self.stamp() and job.get('quantum_draft',self.quantum_draft())==self.quantum_draft():
                        stamp=self.stamp()
                        def received(result):
                            if stamp!=self.stamp() or job.get('quantum_draft',self.quantum_draft())!=self.quantum_draft():self.wb.notice('结果读取期间分子或计算设置发生变化，未采用旧几何');return
                            result['quantum_result']=parsed;self.commit(result)
                            self.computed_signature=self.page.history.geometry_signature()
                            self.quantum_display_stamp=self.display_stamp();self.update_quantum_summary()
                            self.optimization_status.setText('CP2K 优化完成，已载入新坐标。')
                        self.wb.async_call(lambda:core.chemical_request('model_info',**{k:v for k,v in request.items() if k!='operation'}),received)
                    else:self.wb.notice('CP2K 结果已保留，但当前分子或计算设置已修改，未覆盖编辑')
                return
            result=json.loads((directory/'molecule_result.json').read_text())
            self.last_result=result
            if job['operation']=='model_stereo':
                metadata=result['stereo_edit']
                if metadata.get('action')!='rebuild' or not metadata['optimization']['converged']:
                    raise ValueError('立体重建未通过完整构型与力场检查，未采用')
                if job['stamp']!=self.stamp():
                    self.wb.notice('立体重建结果已保留，但当前分子已修改，未覆盖编辑');return
                result['coordinate_provenance'].update(result_path=str(directory/'molecule_result.json'),
                    result_sha256=core.sha256(directory/'molecule_result.json'))
                if self.commit(result) is False:return
                note=f"立体重建完成 · {metadata['forcefield']} · 通过 {metadata['accepted_conformers']}/{metadata['generated_conformers']} 个构象；已改变环骨架，尚未进行量化优化。"
                self.model_note.setText(note);self.optimization_status.setText(note)
                if self.stereo_rebuild_dialog:self.stereo_rebuild_dialog.status.setText(note)
                return
            if job['operation']=='model_conformers':
                self.show_result_kind('conformers')
                self.frames=result['frames'];self.frame_stamp=job['stamp'];self.result_table.setRowCount(len(self.frames))
                for row,frame in enumerate(self.frames):
                    relative='未参与比较' if frame['relative_energy'] is None else f"{frame['relative_energy']:.6f}"
                    for col,value in enumerate([frame['id'],frame['method'],f"{frame['energy']:.6f}",relative,'是' if frame['converged'] else '否']):self.result_table.setItem(row,col,QTableWidgetItem(str(value)))
                self.result_table.selectRow(0);self.tabs.setCurrentIndex(3)
                self.result_status.setText(f"生成 {len(self.frames)} 个构象；同一分子与力场下比较，选择后采用。结果目录：{directory}"+(' · 当前分子已修改，结果不可直接采用' if job['stamp']!=self.stamp() else ''))
            else:
                if job['operation']=='model_optimize':
                    validate_optimization_scope_result(result,job['request'])
                    result['coordinate_provenance'].update(result_path=str(directory/'molecule_result.json'),
                        result_sha256=core.sha256(directory/'molecule_result.json'))
                metadata=result['optimization']
                is_current=job['stamp']==self.stamp()
                if metadata['converged'] and is_current:
                    self.commit(result);self.computed_signature=self.page.history.geometry_signature()
                elif not is_current:self.wb.notice('优化结果已保留，但当前分子已修改，未覆盖编辑')
                else:self.wb.notice('优化未通过收敛或约束检查，末态已保留在结果目录，未自动采用')
                self.optimization_status.setText(('旧结构的优化结果（未载入） · ' if not is_current else '')+f"{metadata['method']} · {metadata['energy_before']:.6f} → {metadata['energy_after']:.6f} kcal/mol · 收敛：{metadata['converged']}")
                if self.geometry_dialog:
                    self.geometry_dialog.refresh()
                    self.geometry_dialog.status.setText(self.optimization_status.text())
        except (OSError,ValueError,KeyError) as exc:self.wb.notice(str(exc))

    def show_quantum_details(self):
        result=self.external_result
        if not result:self.wb.notice('暂无量化结果');return
        if result.get('engine')=='PySCF':
            from .electronic_backend import summary_text
            text=summary_text(result)
        else:text=json.dumps(result,ensure_ascii=False,indent=2,default=str)
        self.wb.show_text('量化结果',text)

    def show_quantum_options(self):
        from .molecular_quantum_options import QuantumOptionsDialog
        previous=self.options_dialog;self.options_dialog=None
        if previous:previous.close();previous.deleteLater()
        try:
            self.options_dialog=QuantumOptionsDialog(self);self.options_dialog.show()
        except (ValueError,TypeError) as exc:self.wb.notice(str(exc))

    def show_scan_options(self,checked=False,*,atom_ids=None):
        try:
            from .molecular_quantum_options import ScanOptionsDialog
            previous=self.scan_options_dialog;self.scan_options_dialog=None
            if previous:previous.close();previous.deleteLater()
            self.scan_options_dialog=ScanOptionsDialog(self,atom_ids=atom_ids);self.scan_options_dialog.show()
        except (ValueError,KeyError) as exc:self.wb.notice(str(exc))

    def show_fields(self):
        if not self.external_result or not self.external_result.get('fields'):
            self.wb.notice('此结果没有体数据；请在“电子结构选项”选择密度、轨道或静电势后计算。');return
        from .molecular_fields import FieldDialog
        if self.field_dialog:self.field_dialog.close()
        self.field_dialog=FieldDialog(self,self.external_result);self.field_dialog.show()

    def show_nto(self):
        if not ((self.external_result or {}).get('excited_states') or {}).get('nto'):
            self.wb.notice('此结果没有NTO；请在电子结构选项启用气相TDA的自然跃迁轨道后计算。');return
        try:
            from .molecular_nto import NTODialog
            old=getattr(self,'nto_dialog',None)
            if old and old.exporting:old.show();old.raise_();return old
            if old:old.close()
            self.nto_dialog=NTODialog(self,self.external_result);self.nto_dialog.show();return self.nto_dialog
        except (ValueError,OSError,KeyError) as exc:self.wb.notice(str(exc))

    def show_neb_options(self):
        from .molecular_quantum_options import NEBOptionsDialog
        if self.neb_options_dialog:self.neb_options_dialog.close()
        self.neb_options_dialog=NEBOptionsDialog(self);self.neb_options_dialog.show()

    def show_thermochemistry(self):
        if not self.external_result or self.external_result.get('engine')!='PySCF':self.wb.notice('请先读取 PySCF 驻点频率结果');return
        from .molecular_thermo import ThermochemistryDialog
        old=getattr(self,'thermo_dialog',None)
        if old:old.close()
        self.thermo_dialog=ThermochemistryDialog(self,self.external_result);self.thermo_dialog.show()

    def show_interactions(self):
        from .molecular_interactions import InteractionDialog
        old=getattr(self,'interaction_dialog',None)
        if old and old.job:old.show();old.raise_();return old
        if old:old.close()
        self.interaction_dialog=InteractionDialog(self);self.interaction_dialog.show();return self.interaction_dialog

    def show_correlated(self):
        from .molecular_correlated import CorrelatedDialog
        old=getattr(self,'correlated_dialog',None)
        if old:
            if old.job:old.show();old.raise_();return old
            old.close()
        self.correlated_dialog=CorrelatedDialog(self);self.correlated_dialog.show();return self.correlated_dialog

    def open_correlated_result(self,path):
        return self.show_correlated().open_result(path)

    def open_correlated_comparison(self,path):
        return self.show_correlated().open_comparison(path)

    def open_interaction_result(self,path):
        dialog=self.show_interactions();return dialog.open_result(path)

    def show_neb_results(self):
        if not self.external_result or not self.external_result.get('path'):
            self.wb.notice('此结果没有 NEB 路径，请先设置端点和路径参数。');return
        from .molecular_spectra import NEBResultsDialog
        if self.scan_results_dialog:self.scan_results_dialog.close()
        self.scan_results_dialog=NEBResultsDialog(self,self.external_result);self.scan_results_dialog.show()

    def show_irc_options(self):
        result=self.external_result
        if not result or result.get('engine')!='PySCF':self.wb.notice('请先读取 PySCF 路径结果或驻点频率结果');return
        if result.get('path') and not result['path']['converged']:self.wb.notice('请先收敛 NEB 路径，再核对其最高图像');return
        if not result.get('path') and not result.get('normal_modes'):self.wb.notice('IRC 需要已收敛路径的最高图像，或具有正常模式的驻点结果');return
        from .molecular_quantum_options import IRCOptionsDialog
        if self.irc_options_dialog:self.irc_options_dialog.close()
        self.irc_options_dialog=IRCOptionsDialog(self,result);self.irc_options_dialog.show()

    def start_irc(self,result,options):
        try:
            proof=result.get('source_proof',{});source=Path(proof.get('snapshot_path',result['source']));raw=source.read_bytes()
            import hashlib
            digest=hashlib.sha256(raw).hexdigest()
            if digest!=proof.get('sha256',result.get('source_sha256')):raise ValueError('所选量化来源已变化，请重新读取')
            if result.get('scf_stability') is not None and not result['scf_stability']['requested_checks_passed']:raise ValueError('源电子参考态稳定性检查未通过，不能直接据此启动 IRC')
            settings=dict(engine='pyscf',task='irc',method=result['method'],basis=result['basis'],charge=result['charge'],multiplicity=result['multiplicity'],threads=self.threads.value(),
                solvent=result.get('calculation',{}).get('solvent',{}),stability=result.get('calculation',{}).get('stability',{}),dft_grid_level=result.get('calculation',{}).get('dft_grid_level'),irc=options,derived_from=dict(path=str(source),sha256=digest,role='Highest converged NEB image' if result.get('path') else 'Frequency source geometry'))
            atoms=[dict(a,atom_id=i) for a,i in zip(result['atoms'],result['atom_ids'])]
            bundle=build_input(atoms,settings);bundle.update(source_atoms=atoms,stamp=self.stamp(),derived_source_text=raw.decode('utf-8'))
            self.start_quantum(bundle)
        except (ValueError,KeyError,TypeError,OSError) as exc:self.wb.notice(str(exc))

    def show_path_view(self):
        result=self.external_result
        if not result or not (result.get('path') or result.get('irc') or result.get('saddle_optimization')):self.wb.notice('此结果没有可播放的路径或鞍点迭代图像');return
        from .molecular_path_view import PathViewDialog
        if self.path_view_dialog:self.path_view_dialog.close()
        self.path_view_dialog=PathViewDialog(self,result);self.path_view_dialog.show()

    def show_spectrum(self):
        if not self.external_result or not self.external_result.get('excited_states'):
            self.wb.notice('此结果没有垂直激发数据，请选择“垂直激发”任务计算。');return
        from .molecular_spectra import SpectrumDialog
        if self.spectrum_dialog:self.spectrum_dialog.close()
        self.spectrum_dialog=SpectrumDialog(self,self.external_result);self.spectrum_dialog.show()

    def show_scan_results(self):
        if not self.external_result or not self.external_result.get('scan'):
            self.wb.notice('此结果没有势能扫描数据，请先设置扫描坐标与范围。');return
        from .molecular_spectra import ScanResultsDialog
        try:
            previous=self.scan_results_dialog;self.scan_results_dialog=None
            if previous:previous.close();previous.deleteLater()
            self.scan_results_dialog=ScanResultsDialog(self,self.external_result);self.scan_results_dialog.show()
        except (ValueError,KeyError,TypeError) as error:self.wb.notice(str(error))

    def adopt_scan_point(self,result,index):
        try:
            points=result['scan']['points']
            if not 0<=index<len(points):raise ValueError('请选择一个已收敛扫描点')
            point=points[index]
            if not point.get('converged'):raise ValueError('未收敛扫描点不能采用')
            source_matches=result.get('_stamp')==self.stamp()
            adopted_matches=self.scan_adoption_result is result and self.scan_adoption_stamp==self.stamp()
            if not (source_matches or adopted_matches) or result.get('_quantum_draft')!=self.quantum_draft():raise ValueError('扫描来源文档或计算设置已变化，请重新核对结果')
            from .electronic_paths import validate_scan_report
            validate_scan_report(result)
            request=self.current_request('model_info')
            if point['atom_ids']!=request['atom_ids']:raise ValueError('扫描原子身份与当前分子不匹配')
            request['coordinates']=[[a[k] for k in ('x','y','z')] for a in point['atoms']];request['require_same_stereo']=True
            if any(not r['satisfied'] for r in constraint_observations(request['coordinates'],request['atom_ids'],request['internal_constraints'])):raise ValueError('扫描结构不满足当前内坐标约束')
            for identity in request['frozen_ids']:
                i=request['atom_ids'].index(identity);a=self.page.model.atoms[i]
                if request['coordinates'][i]!=[a.x,a.y,a.z]:raise ValueError('扫描结构改变了当前冻结坐标')
            source=Path(result['source']);proof=result.get('source_proof',{})
            checked=Path(proof.get('snapshot_path',source));digest=proof.get('sha256',result.get('source_sha256'))
            if digest and core.sha256(checked)!=digest:raise ValueError('扫描来源数据已变化')
            request['coordinate_provenance']=dict(engine=result['engine'],source=str(checked),source_sha256=core.sha256(checked),
                scan_point=point['point'],scan_definition=result['scan']['definition'],target=point['target'],energy_hartree=point['energy_hartree'],
                calculation=result['calculation'],scope='Constrained scan geometry, not a full stationary point')
            def remember_adoption():
                self.scan_adoption_result=result;self.scan_adoption_stamp=self.stamp()
            self.quick_request(request,remember_adoption)
        except (ValueError,KeyError,TypeError,OSError) as exc:self.wb.notice(str(exc))

    def show_vibrations(self):
        result=self.external_result
        if not result or not result.get('normal_modes'):
            self.wb.notice('此结果没有正常模式位移向量；可使用 PySCF 频率计算生成，频率数字本身不足以播放振动。');return
        if self.vibration_dialog:self.vibration_dialog.close()
        from .molecular_vibrations import VibrationDialog
        self.vibration_dialog=VibrationDialog(self,result);self.vibration_dialog.show()

    def adopt_conformer(self):
        row=self.result_table.currentRow()
        if not 0<=row<len(self.frames):return
        if self.frame_stamp!=self.stamp():self.wb.notice('构象来源分子已经变化，请重新搜索');return
        if not self.frames[row]['converged']:
            self.wb.notice('此构象未收敛，已保留结果；请增加优化步数或检查起始结构后重新优化。');return
        self.commit(copy.deepcopy(self.frames[row]['result']));self.frame_stamp=self.stamp()
        self.computed_signature=self.page.history.geometry_signature()
        frame=self.frames[row]
        self.optimization_status.setText(f"采用构象 {frame['id']} · {frame['method']} · {frame['energy']:.6f} kcal/mol")
        self.result_status.setText(self.optimization_status.text())

    def choose_quantum_output(self):
        name,_=QFileDialog.getOpenFileName(self,'读取量化输出','','计算输出 (*.out *.log *.json)')
        if name:self.import_quantum_output(name)

    def import_quantum_output(self,name):
        try:
            result=read_quantum_output(name)
            if len(result.get('jobs',[]))>1:
                choices=[f"作业 {i+1} · 能量记录 {len(job['energies'])} 项 · 正常结束 {job['normal']} · 优化完成 {job['optimized']}" for i,job in enumerate(result['jobs'])]
                selected,ok=QInputDialog.getItem(self,'选择输出中的作业','不同作业分别读取，不混用几何或能量：',choices,len(choices)-1,False)
                if not ok:return None
                result=read_quantum_output(name,choices.index(selected))
            parent=getattr(self.wb.window,'molcpmpass_session',Path.home()/'.local/state/czy-molcpmpass/editor')
            result['source_proof']=snapshot_quantum_output(result,Path(parent)/'imported_results')
            result['_stamp']=self.stamp();result['_quantum_draft']=self.quantum_draft();self.external_result=result
            self.quantum_display_stamp=self.display_stamp();self.show_result_kind('quantum');self.update_quantum_summary()
            self.tabs.setCurrentIndex(3)
            if result['energies']:self.wb.plot(list(range(1,len(result['energies'])+1)),result['energies'],'Recorded SCF evaluation','Energy / hartree',name)
            if result['frequencies']:self.wb.plot(list(range(1,len(result['frequencies'])+1)),result['frequencies'],'Normal mode','Frequency / cm⁻¹',name)
            return result
        except (OSError,ValueError) as exc:self.wb.notice(str(exc))

    def adopt_external(self):
        result=self.external_result
        try:
            if result and 'adoption_eligible' in result:
                eligible=result['adoption_eligible']
            else:
                eligible=bool(result and result.get('normal') and result.get('scf_converged')
                    and (result.get('optimized') or result.get('saddle_optimization',{}).get('final_hessian_first_order_verified'))
                    and result.get('atoms'))
            if not eligible:
                raise ValueError('此作业未满足正常结束、SCF、优化或完整坐标检查，未采用结果')
            if result.get('_stamp')!=self.stamp():raise ValueError('导入输出后当前分子已变化，请对正确的源分子重新导入')
            if result.get('_quantum_draft',self.quantum_draft())!=self.quantum_draft():raise ValueError('导入输出后电荷、自旋或计算设置已变化，请重新核对并导入')
            proof=result.get('source_proof')
            if not proof and result.get('source') and result.get('source_sha256'):proof=dict(snapshot_path=result['source'],sha256=result['source_sha256'])
            if proof and core.sha256(Path(proof['snapshot_path']))!=proof['sha256']:raise ValueError('已导入的量化来源副本已变化，未采用结果')
            atoms=result['atoms']
            if [a['element'] for a in atoms]!=[a.element for a in self.page.model.atoms]:raise ValueError('输出的原子顺序或元素与当前分子不匹配，未猜测原子映射')
            request=self.current_request('model_info');request['coordinates']=[[a[k] for k in ('x','y','z')] for a in atoms]
            request['require_same_stereo']=True
            ids=request['atom_ids'];frozen=request['frozen_ids']
            for identity in frozen:
                i=ids.index(identity)
                source=self.page.model.atoms[i]
                if math.dist(request['coordinates'][i],[source.x,source.y,source.z])>2e-5:raise ValueError('输出改变了冻结原子坐标，未采用')
            observations=constraint_observations(request['coordinates'],ids,request['internal_constraints'])
            if any(not r['satisfied'] for r in observations):raise ValueError('输出未满足当前内坐标约束，未采用')
            if result.get('atom_identity_source')=='request-stable-ids':
                if result.get('atom_ids')!=ids:raise ValueError('原生量化输出的原子身份与当前文档不同，未采用')
            elif QMessageBox.question(self,'核对输出原子顺序','输出没有原子身份标记。请确认它来自当前分子、原子顺序完全一致且电子态正确，再采用坐标。',QMessageBox.Yes|QMessageBox.Cancel,QMessageBox.Cancel)!=QMessageBox.Yes:return
            request['coordinate_provenance']=dict(engine=result['engine'],job_index=result.get('selected_job_index'),
                source_proof=proof,source_sha256=result.get('source_sha256'),energy_hartree=result['energies'][-1] if result['energies'] else None,
                scf_failed=result.get('scf_failed'),normal=result['normal'],optimized=result['optimized'],
                calculation=result.get('calculation'),atom_identity_source=result.get('atom_identity_source'),
                user_confirmed_atom_order_and_state=result.get('atom_identity_source')!='request-stable-ids')
            self.quick_request(request)
        except (OSError,ValueError,KeyError,TypeError) as exc:self.wb.notice(str(exc))

    def send_to_md(self):
        try:
            graph=self.page.chemical_graph or {}
            if graph.get('frozen_atom_ids') or graph.get('internal_constraints'):
                raise ValueError('当前分子包含冻结或内坐标约束；MD 配体入口尚不转换这些约束。请先保存分子档案，再明确解除约束后交接。')
            if any(graph.get('isotope_numbers',[])):
                raise ValueError('此 MD 交接入口尚未核验核素到拓扑质量的投影；请保存带核素的结构，在 MD 参数化流程明确核对质量。不能忽略标记直接交接。')
            path=self.page.snapshot()
            if path.suffix.lower()!='.sdf':raise ValueError('MD 配体交接需要明确连接表的 SDF')
            self.wb.window.docking_aux_input.setText(str(path));self.wb.navigate('legacy:0')
            self.wb.status.setText('已填入 MD 配体文件。请检查配体参数和体系设置。')
        except (OSError,ValueError) as exc:self.wb.notice(str(exc))


def install(wb):
    if hasattr(wb,'molecular_workspace'):return wb.molecular_workspace
    studio=MolecularWorkspace(wb);wb.molecular_workspace=studio
    wb.structure.layout().itemAt(0).widget().setText('分子建模')
    if 'structure' in wb.nav_items:wb.nav_items['structure'].setText(0,'分子建模')
    if hasattr(wb,'desktop'):
        for key,label,callback,keywords in [
            ('molecular_copy','复制选区',studio.copy_selection,'copy selection clipboard 复制 选区'),
            ('molecular_extract','提取选区…',studio.extract_selection,'extract fragment 提取 片段'),
            ('molecular_library','个人片段库…',studio.show_fragment_library,'personal library fragment template 个人 片段 模板 库'),
            ('molecular_paste','粘贴片段…',studio.paste_fragment,'paste clipboard 粘贴 片段')]:
            wb.desktop.add(key,label,'',callback,keywords,structure=True)
        from PySide6.QtGui import QShortcut,QKeySequence
        studio.fragment_shortcuts=[]
        for host in [studio.canvas,wb.structure.table,wb.structure.web]:
            if host is None:continue
            for sequence,callback in [(QKeySequence.Copy,studio.copy_selection),
                    (QKeySequence.Paste,studio.paste_fragment),('Ctrl+Shift+C',studio.extract_selection)]:
                shortcut=QShortcut(QKeySequence(sequence),host)
                shortcut.setContext(Qt.WidgetShortcut if host is wb.structure.table else Qt.WidgetWithChildrenShortcut)
                shortcut.activated.connect(callback);studio.fragment_shortcuts.append(shortcut)
        for key,label,shortcut,callback,keywords in [
            ('molecular_2d','二维 / 三维画布','Ctrl+Shift+B',lambda:studio.view_tabs.setCurrentIndex(1-studio.view_tabs.currentIndex()),'2d 3d modeling 建模 画布'),
            ('molecular_embed','重新生成三维并补氢','Ctrl+Shift+M',studio.generate_3d,'embed hydrogen 三维 补氢'),
            ('molecular_optimize','优化当前分子','Ctrl+Shift+E',lambda:studio.start_model_job('model_optimize'),'forcefield minimize 优化'),
            ('molecular_quantum','预览当前分子量化输入','Ctrl+Shift+G',studio.preview_quantum,'quantum gaussian orca cp2k 量化')]:
            wb.desktop.add(key,label,shortcut,callback,keywords,structure=True)
        save_action=wb.desktop.add('molecular_save','保存分子工作档案…','Ctrl+S',studio.save_document,'save document 保存 分子 档案',structure=True)
        save_action.setShortcuts([QKeySequence('Ctrl+S'),QKeySequence('Ctrl+Alt+S')])
        save_action.setToolTip('保存分子工作档案… (Ctrl+S / Ctrl+Alt+S)')
        for key in ('undo','redo'):
            studio.view_tabs.addAction(wb.desktop.commands[key][0])
        try:
            saved=json.loads(wb.desktop.path.read_text()).get('molecular_splitter')
            if isinstance(saved,list) and len(saved)==2 and all(type(v)is int and 100<=v<20000 for v in saved):studio.vertical_splitter.setSizes(saved)
        except (OSError,ValueError,TypeError):pass
        studio.vertical_splitter.splitterMoved.connect(lambda *_:wb.desktop.timer.start(400))
        known=set(wb.desktop.drop_targets)
        for widget in wb.window.findChildren(QWidget):
            if widget not in known:widget.installEventFilter(wb.desktop);wb.desktop.drop_targets.append(widget)
    wb.navigate('structure')
    return studio
