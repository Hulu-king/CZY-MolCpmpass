"""Reusable local molecular preparation dialog shared with the legacy View."""
from __future__ import annotations
import json
import os
from pathlib import Path
import signal
import sys
from uuid import uuid4

# Legacy AIDD loads this authoritative file by path rather than as a package.
import sys
_shared_root=str(Path(__file__).resolve().parents[2])
if _shared_root not in sys.path:sys.path.insert(0,_shared_root)

from PySide6.QtCore import QEvent,QProcess,QProcessEnvironment,QTimer,QUrl,Qt
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (QApplication,QCheckBox,QComboBox,QDialog,QDoubleSpinBox,
    QFileDialog,QFormLayout,QHBoxLayout,QLabel,QLineEdit,QMessageBox,QPlainTextEdit,
    QPushButton,QScrollArea,QSpinBox,QSplitter,QTableWidget,QTableWidgetItem,QVBoxLayout,QWidget,QHeaderView)


def default_paths():
    # Shared service deployment is resolved relative to the independent app.
    root=Path(__file__).resolve().parents[2]
    return {'python':str(root/'runtime/preparation-env/bin/python'),
        'amber_home':str(root/'czy_gromacs_extensions/conda_env'),
        'gmx':str(root/'runtime/gromacs/bin/gmx'),'plot_python':sys.executable}


class MolecularWorkbench(QDialog):
    def __init__(self,workspace=None,parent=None):
        super().__init__(parent)
        from czy_science.interfaces import require_shared
        from czy_workbench.execution import ProjectLock
        require_shared();self.resource_lock=ProjectLock()
        self.setWindowTitle('CZY MolCpmpass · 结构、对接与膜体系准备');self.resize(1160,850)
        self.process=None;self.last_output=None;self.current_request=None;self.widgets={};self.buttons={};self.repair_inspection=None;self.populating_gaps=False
        layout=QVBoxLayout(self);self.workspace=QLineEdit(str(workspace or Path.home()/'CZY_MolCpmpass_projects'))
        row=QHBoxLayout();row.addWidget(QLabel('当前项目 / 输出目录'));row.addWidget(self.workspace,1)
        b=QPushButton('选择目录…');b.clicked.connect(self.choose_workspace);row.addWidget(b);layout.addLayout(row)
        note=QLabel('通用流程：结构检查/补环 → OPM 定位 → 受体/配体准备与对接 → 膜构建 → 力场组装 → 最小化/分段平衡 → 正式 MD。各操作生成独立目录，原始文件只读。');note.setWordWrap(True);layout.addWidget(note)
        row=QHBoxLayout();self.step=QComboBox();row.addWidget(QLabel('操作'));row.addWidget(self.step,1);layout.addLayout(row)
        split=QSplitter(Qt.Vertical);layout.addWidget(split,1);self.form_host=QWidget();self.forms=QVBoxLayout(self.form_host);self.forms.setContentsMargins(0,0,0,0)
        self.scroll=QScrollArea();self.scroll.setWidgetResizable(True);self.scroll.setWidget(self.form_host);split.addWidget(self.scroll)
        self.log=QPlainTextEdit();self.log.setReadOnly(True);split.addWidget(self.log);split.setSizes([500,220]);self.pages=[]
        self.build_tools();self.build_repair();self.build_opm();self.build_ligand();self.build_docking();self.build_membrane();self.build_amber();self.build_protocol();self.build_projection()
        bar=QHBoxLayout();layout.addLayout(bar)
        for key,label,slot in [('save','保存本项目设置',self.save_settings),('open','打开最近结果目录',self.open_output),('load','将最近结构载入主视角',self.load_structure),('stop','停止当前操作',self.stop)]:
            if key=='load' and not hasattr(parent,'viewer_primary_struct_input'):label='打开最近结构（系统关联程序）'
            b=QPushButton(label);b.clicked.connect(slot);bar.addWidget(b);self.buttons[key]=b
        self.state=QLabel('就绪');layout.addWidget(self.state);self.step.currentIndexChanged.connect(self.show_page);self.show_page(0)
        self.load_settings()
        self.setProperty('czy_molecular_workbench',True)
        if parent is not None:parent.installEventFilter(self)

    def page(self,label):
        widget=QWidget();form=QFormLayout(widget);form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        self.forms.addWidget(widget);self.pages.append(widget);self.step.addItem(label);return form

    def line(self,form,key,label,default='',file_filter=None,directory=False):
        edit=QLineEdit(str(default));self.widgets[key]=edit
        if file_filter is None and not directory:form.addRow(label,edit);return edit
        row=QWidget();box=QHBoxLayout(row);box.setContentsMargins(0,0,0,0);box.addWidget(edit,1)
        b=QPushButton('选择…');box.addWidget(b)
        def choose():
            value=QFileDialog.getExistingDirectory(self,label,edit.text()) if directory else QFileDialog.getOpenFileName(self,label,edit.text(),file_filter)[0]
            if value:edit.setText(value)
        b.clicked.connect(choose);form.addRow(label,row);return edit

    def number(self,form,key,label,value,minimum,maximum,decimals=3):
        box=QDoubleSpinBox();box.setDecimals(decimals);box.setRange(minimum,maximum);box.setValue(value);self.widgets[key]=box;form.addRow(label,box);return box

    def check(self,form,key,label,value=False):
        box=QCheckBox(label);box.setChecked(value);self.widgets[key]=box;form.addRow(box);return box

    def text(self,form,key,label,value='',height=75):
        edit=QPlainTextEdit(value);edit.setMaximumHeight(height);self.widgets[key]=edit;form.addRow(label,edit);return edit

    def action(self,form,key,label,operation,settings):
        def invoke():
            try:self.launch(operation,settings())
            except Exception as exc:QMessageBox.warning(self,'参数错误',str(exc))
        b=QPushButton(label);b.setObjectName('molecular_'+key);b.clicked.connect(invoke);form.addRow(b);self.buttons[key]=b;return b

    def value(self,key):
        w=self.widgets[key]
        if isinstance(w,QLineEdit):return w.text().strip()
        if isinstance(w,QCheckBox):return w.isChecked()
        if isinstance(w,QPlainTextEdit):return w.toPlainText().strip()
        if isinstance(w,QComboBox):return w.currentData() or w.currentText()
        return w.value()

    def values(self,*keys):return {key:self.value(key) for key in keys}

    def build_tools(self):
        form=self.page('1 · 本地工具与结构下载');paths=default_paths()
        for key,label in [('python','PDBFixer / OpenMM / RDKit / Vina Python'),('amber_home','AmberTools 根目录'),('gmx','GROMACS 可执行文件'),('plot_python','Matplotlib Python')]:
            self.line(form,key,label,paths[key],file_filter='All files (*)' if key!='amber_home' else None,directory=key=='amber_home')
        self.line(form,'pdb_id','下载 PDB ID','7M3F');kind=QComboBox();kind.addItem('RCSB PDB','pdb');kind.addItem('RCSB mmCIF','cif');kind.addItem('OPM 定向坐标','opm');self.widgets['kind']=kind;form.addRow('来源',kind)
        self.action(form,'download','下载结构','download',lambda:self.values('pdb_id','kind'))
        b=QPushButton('检查本地工具（真实导入 / 执行）');b.clicked.connect(self.probe_tools);form.addRow(b);self.buttons['tools']=b

    def build_repair(self):
        form=self.page('2 · PDBFixer 缺失片段与原子修补')
        self.line(form,'repair_structure','输入 PDB / mmCIF','',file_filter='Structure (*.pdb *.cif *.mmcif)')
        self.line(form,'chains','保留链（逗号分隔，空=全部）');self.line(form,'fasta','可选 FASTA（每条序列标题为链 ID）','',file_filter='FASTA (*.fa *.fasta *.faa);;All (*)')
        self.line(form,'gap_keys','所选片段（由下表勾选生成）').setReadOnly(True)
        self.gap_table=QTableWidget(0,6);self.gap_table.setHorizontalHeaderLabels(['补入','链','左侧残基','右侧残基','缺失长度','末端片段']);self.gap_table.setMaximumHeight(210);self.gap_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);form.addRow('检查后勾选缺失片段',self.gap_table);self.gap_table.itemChanged.connect(self.gaps_changed)
        self.number(form,'max_gap','未指定片段时，仅选择长度不超过（残基）的内部缺口',30,1,200,0)
        self.check(form,'add_loops','修补所选缺失片段',True);self.check(form,'replace_nonstandard','将非标准氨基酸替换为标准等价物（会改变化学形式）')
        self.check(form,'add_hydrogens','按 pH 添加蛋白氢原子');self.number(form,'pH','加氢参考 pH',7.4,0,14,1)
        self.number(form,'seed','建模 / 对接随机种子',20261027,0,2147483647,0)
        label=QLabel('PDBFixer 生成近似环构象；长片段、缺失跨膜域需模板/全长预测模型。默认不重建 N/C 端。先检查，指定片段，再修补；输出需检查碰撞、手性和主链几何。');label.setWordWrap(True);form.addRow(label)
        keys=('chains','fasta','gap_keys','max_gap','add_loops','replace_nonstandard','add_hydrogens','pH','seed')
        get=lambda:dict(self.values(*keys),structure=self.value('repair_structure'))
        self.action(form,'inspect','检查缺失片段与原子','inspect_repair',get)
        def selected():
            settings=get()
            if settings['add_loops']:
                if not self.repair_inspection:raise ValueError('请先检查缺失片段，再勾选希望补入的区域。')
                report,inspected=self.repair_inspection
                for key in ('structure','chains','fasta'):
                    if settings.get(key,'')!=inspected.get(key,''):raise ValueError('输入结构、链或序列设置已变化，请重新检查缺失片段。')
                settings.update(inspection_sha256=report['structure_evidence']['sha256'],selection_explicit=True)
                if report.get('fasta_evidence'):settings['inspection_fasta_sha256']=report['fasta_evidence']['sha256']
            return settings
        self.action(form,'repair','执行所选片段 / 原子修补','repair',selected)

    def gaps_changed(self,*args):
        if self.populating_gaps:return
        keys=[]
        for i in range(self.gap_table.rowCount()):
            item=self.gap_table.item(i,0)
            if item.checkState()==Qt.Checked:keys.append(item.data(Qt.UserRole))
        self.widgets['gap_keys'].setText(','.join(keys))

    def populate_gaps(self,result,settings):
        self.repair_inspection=(result,settings);self.populating_gaps=True;self.gap_table.setRowCount(len(result['gaps']))
        for i,gap in enumerate(result['gaps']):
            item=QTableWidgetItem();item.setFlags(item.flags()|Qt.ItemIsUserCheckable);item.setData(Qt.UserRole,gap['key']);item.setCheckState(Qt.Checked if not gap['terminal'] and gap['length']<=self.value('max_gap') else Qt.Unchecked);self.gap_table.setItem(i,0,item)
            for j,value in enumerate((gap['chain'],gap['left_residue'] or '—',gap['right_residue'] or '—',gap['length'],'是' if gap['terminal'] else '否'),1):self.gap_table.setItem(i,j,QTableWidgetItem(str(value)))
        self.populating_gaps=False;self.gaps_changed()

    def build_opm(self):
        form=self.page('3 · OPM 对齐、跨膜倾角与膜平面')
        self.line(form,'opm_structure','待定向完整结构 PDB','',file_filter='PDB (*.pdb)');self.line(form,'opm','原始 OPM / PPM PDB（含 DUM 平面）','',file_filter='PDB (*.pdb)')
        self.line(form,'chain_map','链对应关系（输入链:OPM链，如 A:A,B:B）');self.line(form,'tm_ranges','跨膜螺旋区间（如 A:613-635,A:646-668）')
        self.number(form,'max_rmsd','允许的匹配 Cα RMSD（Å）',3,.01,20,2)
        form.addRow(QLabel('按同名残基 Cα 刚体匹配；倾角按指定螺旋轴计算。不会用整个胞外结构的主轴冒充跨膜轴。'))
        self.action(form,'orient','计算定位并生成带膜平面标记的结构','orient',lambda:dict(self.values('opm','chain_map','tm_ranges','max_rmsd'),structure=self.value('opm_structure')))

    def build_ligand(self):
        form=self.page('4 · 配体化学准备与 GAFF2 参数化')
        self.line(form,'ligand','已指定键级、手性、质子化状态的 SDF / MOL / MOL2','',file_filter='Chemical structure (*.sdf *.mol *.mol2)')
        self.number(form,'charge','净形式电荷（必须与输入化学结构一致）',-1,-20,20,0);self.line(form,'resname','MD 配体残基名','GSH')
        form.addRow(QLabel('实际调用 antechamber（GAFF2/AM1-BCC）→ parmchk2 → tleap → ParmEd；输出原始 AMBER 参数及 GROMACS TOP/GRO。'))
        self.check(form,'normalize_charge_roundoff','明确选择：在新文件中分配已核实的电荷舍入残差（保留原始电荷及逐原子差异）',False)
        self.action(form,'ligand','生成 MD 配体参数','ligand',lambda:self.values('ligand','charge','resname','seed','normalize_charge_roundoff'))

    def build_docking(self):
        form=self.page('5 · AutoDock Vina 实际对接')
        self.line(form,'receptor_structure','Meeko 受体准备：已修补并确定化学形式的 PDB','',file_filter='PDB (*.pdb)')
        self.action(form,'receptor','使用 Meeko 生成受体 PDBQT','receptor_pdbqt',lambda:{'structure':self.value('receptor_structure')})
        self.line(form,'receptor','对接受体 PDBQT','',file_filter='PDBQT (*.pdbqt)');self.line(form,'dock_ligand','对接配体 3D SDF / MOL','',file_filter='Ligand (*.sdf *.mol)')
        self.line(form,'center','口袋中心 x,y,z（Å）','0,0,0');self.line(form,'size','口袋盒长 x,y,z（Å）','26,26,26')
        self.line(form,'pocket_basis','口袋依据（共晶配体 / 残基范围 / 预测结果）')
        self.number(form,'exhaustiveness','搜索充分度 exhaustiveness',32,1,512,0);self.number(form,'poses','输出构象数',20,1,100,0);self.number(form,'cpu','CPU 线程',4,1,64,0)
        label=QLabel('先用共晶配体或明确口袋确定盒子；默认 26 Å 只是可编辑起点。Vina 分数用于构象排序。输出 poses.sdf 可逐个检查后再参数化、组装复合物。');label.setWordWrap(True);form.addRow(label)
        self.action(form,'dock','运行 Vina 对接','dock',lambda:dict(self.values('receptor','pocket_basis','exhaustiveness','poses','cpu','seed'),ligand=self.value('dock_ligand'),center=self.vector('center'),size=self.vector('size')))
        self.line(form,'pose_sdf','对接输出多构象 SDF','',file_filter='SDF (*.sdf)');self.number(form,'pose_index','采用构象序号（从 1 开始）',1,1,10000,0)
        self.action(form,'select_pose','提取所选构象，用于后续参数化','select_pose',lambda:dict(ligand=self.value('pose_sdf'),pose_index=self.value('pose_index')))
        self.line(form,'complex_receptor','拼合复合物：原坐标系受体 PDB','',file_filter='PDB (*.pdb)');self.line(form,'complex_ligand','拼合复合物：参数化后的 ligand.pdb','',file_filter='PDB (*.pdb)')
        self.action(form,'assemble','拼合非共价受体–配体复合物（检查严重重叠）','assemble_complex',lambda:dict(structure=self.value('complex_receptor'),ligand=self.value('complex_ligand')))

    def build_membrane(self):
        form=self.page('6 · PACKMOL 非对称脂质双层')
        self.line(form,'membrane_structure','已完成对接并按 OPM 定向的复合物 PDB','',file_filter='PDB (*.pdb)')
        self.check(form,'pure_membrane','纯脂质双层对照（不使用蛋白输入，需指定膜片边长）')
        self.check(form,'orientation_verified','已核对膜中心 Z=0、跨膜区与朝向；输入不包含 DUM 标记')
        self.composition=QTableWidget(5,3);self.composition.setHorizontalHeaderLabels(['脂质种类','上层 mol%（+Z）','下层 mol%（−Z）'])
        for i,row in enumerate([('POPC',45,35),('POPE',10,25),('POPS',0,5),('PSM',15,0),('CHL1',30,35)]):
            for j,v in enumerate(row):
                item=QTableWidgetItem(str(v));self.composition.setItem(i,j,item)
                if j==0:item.setFlags(item.flags()&~Qt.ItemIsEditable)
        self.composition.setMinimumHeight(190);self.composition.setMaximumHeight(210);self.composition.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);form.addRow('两层分别合计 100%；PSM=棕榈酰鞘磷脂，CHL1=胆固醇',self.composition)
        self.number(form,'padding_xy','蛋白到 XY 边缘最小距离（Å）',20,10,100,1);self.number(form,'water_padding','Z 方向水层距离（Å）',20,15,150,1)
        self.line(form,'patch_side','可选膜片边长（Å，留空自动估算）');self.number(form,'salt','NaCl 浓度（M）',.15,0,2,3);self.number(form,'tolerance','PACKMOL 原子间容差（Å）',2,1,4,2)
        self.number(form,'nloop','单组分优化循环',100,1,10000,0);self.number(form,'nloop_all','整体优化循环',300,1,10000,0)
        self.number(form,'apl_offset','每脂面积估算倍数（>1 初始堆积较松，需充分平衡）',1,.8,2,2)
        self.check(form,'prepare_only','只生成可审阅的 PACKMOL 输入，暂不运行堆积')
        self.action(form,'membrane','生成 / 执行 PACKMOL-Memgen 膜构建','membrane',self.membrane_settings)
        self.line(form,'packing_raw','可选：已有 Memgen 原始初始堆积 PDB','',file_filter='Packing (*.pdb *.pdb_FORCED);;All (*)');self.line(form,'packing_input','对应的原始 PACKMOL 输入','',file_filter='PACKMOL (*.inp);;All (*)')
        self.action(form,'review_packing','审查已有堆积：分叶数量、严重重叠、穿环；合格后转换 AMBER 命名','review_packing',lambda:dict(structure=self.value('packing_raw'),packing_input=self.value('packing_input')))

    def membrane_settings(self):
        value=self.values('orientation_verified','pure_membrane','padding_xy','water_padding','patch_side','salt','tolerance','nloop','nloop_all','apl_offset','prepare_only','seed')
        for col,key in ((1,'upper'),(2,'lower')):value[key]={self.composition.item(i,0).text():float(self.composition.item(i,col).text()) for i in range(5)}
        value['structure']=self.value('membrane_structure');return value

    def build_amber(self):
        form=self.page('7 · AMBER 力场组装与 GROMACS 转换')
        self.line(form,'amber_structure','含脂质、水、离子和配体的已准备 PDB','',file_filter='PDB (*.pdb)')
        for label,choice in [('蛋白','ff14SB'),('脂质','Lipid21'),('配体','GAFF2 / 输入 AM1-BCC 参数'),('水','TIP3P')]:
            combo=QComboBox();combo.addItem(choice);form.addRow(label,combo)
        self.check(form,'glycam','糖链使用 GLYCAM06j（需正确残基名和显式糖苷键）')
        self.text(form,'parameter_files','非标准组分参数文件（每行一个 frcmod / lib / off / prepi）')
        self.text(form,'bond_commands','显式共价键：bond SYS.残基索引.原子 SYS.残基索引.原子')
        self.text(form,'pdb_bonds','也可按 PDB 编号指定：A:465:ND2 G:1:C1（空链用 _）')
        self.line(form,'box_A','正交盒长 x,y,z（Å；留空读取输入 CRYST1）')
        label=QLabel('力场选项实际写入并执行 LEaP。仅加载 GLYCAM 不会自动识别糖苷连接；结构钙需保留并核对离子模型。转换保留各组分的 1–4 缩放。');label.setWordWrap(True);form.addRow(label)
        self.action(form,'amber','调用 tleap 组装并转换到 GROMACS','amber_build',lambda:dict(self.values('glycam','bond_commands','pdb_bonds'),structure=self.value('amber_structure'),parameter_files=self.value('parameter_files').splitlines(),box_A=self.vector('box_A') if self.value('box_A') else None))
        self.line(form,'topology','或已有 AMBER PRMTOP','',file_filter='AMBER (*.prmtop *.parm7)');self.line(form,'coordinates','AMBER INPCRD / RST7','',file_filter='AMBER coordinates (*.inpcrd *.rst7 *.restrt)')
        self.action(form,'convert','转换已有 AMBER 拓扑（保留混合 1–4 缩放）','convert_amber',lambda:self.values('topology','coordinates'))

    def build_protocol(self):
        form=self.page('8 · 膜最小化与可编辑分段平衡')
        self.line(form,'protocol_top','无现有位置约束的 TOP（自动预处理相对 include）','',file_filter='Topology (*.top)');self.line(form,'protocol_gro','与拓扑同原子顺序的 GRO','',file_filter='Coordinates (*.gro)')
        self.number(form,'temperature','温度（K）',310,1,600,2);self.number(form,'pressure','压力（bar）',1,.01,100,2);self.check(form,'gpu','短程非键作用使用 GPU（PME 使用 CPU）')
        self.stage_table=QTableWidget(7,6);self.stage_table.setHorizontalHeaderLabels(['阶段名','时长 ps','步长 ps','蛋白重原子约束','脂质头 Z 约束','控压'])
        defaults=[['eq1_nvt',125,.001,4000,1000,'no'],['eq2_nvt',125,.001,2000,400,'no'],['eq3_npt',250,.002,1000,200,'C-rescale'],['eq4_npt',250,.002,200,100,'C-rescale'],['eq5_npt',500,.002,50,25,'C-rescale'],['eq6_npt',500,.002,0,0,'C-rescale'],['md',200,.002,0,0,'Parrinello-Rahman']]
        for i,row in enumerate(defaults):
            for j,value in enumerate(row):self.stage_table.setItem(i,j,QTableWidgetItem(str(value)))
        self.stage_table.setMinimumHeight(270);self.stage_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self.stage_table.horizontalHeader().setStretchLastSection(True);form.addRow('约束单位 kJ/mol/nm²；NPT 使用半各向同性控压',self.stage_table)
        row=QHBoxLayout();b=QPushButton('添加阶段');b.clicked.connect(self.add_stage);row.addWidget(b);b=QPushButton('删除所选阶段');b.clicked.connect(self.remove_stage);row.addWidget(b);form.addRow(row)
        self.action(form,'protocol','生成 MDP、约束拓扑与执行脚本（预览）','protocol',lambda:self.protocol_settings(False))
        self.action(form,'run_protocol','从最小化开始实际运行全部阶段','protocol',lambda:self.protocol_settings(True))
        label=QLabel('每段继承前段检查点；最小化未收敛或出现 LINCS 警告时停止。默认 1.75 ns 平衡 + 200 ps 正式 MD 仅为起始方案，需检查膜厚、每脂面积和密度等。');label.setWordWrap(True);form.addRow(label)

    def protocol_settings(self,execute):
        rows=[]
        for i in range(self.stage_table.rowCount()):rows.append([self.stage_table.item(i,j).text().strip() if self.stage_table.item(i,j) else '' for j in range(6)])
        return dict(self.values('temperature','pressure','cpu','gpu','seed'),topology=self.value('protocol_top'),coordinates=self.value('protocol_gro'),stages=rows,execute=execute)

    def add_stage(self):
        i=self.stage_table.rowCount();self.stage_table.insertRow(i)
        for j,v in enumerate([f'stage{i+1}',100,.002,0,0,'C-rescale']):self.stage_table.setItem(i,j,QTableWidgetItem(str(v)))

    def remove_stage(self):
        row=self.stage_table.currentRow()
        if row>=0:self.stage_table.removeRow(row)

    def build_projection(self):
        form=self.page('9 · 膜等比例 XZ / YZ 散点投影')
        self.line(form,'projection_structure','完整膜体系 PDB（可去水）','',file_filter='PDB (*.pdb)');self.line(form,'ligand_names','配体残基名（逗号分隔）','GSH,LIG')
        self.number(form,'zmin','OPM 下边界 Z（Å）',-16.2,-1000,1000,3);self.number(form,'zmax','OPM 上边界 Z（Å）',16.2,-1000,1000,3)
        self.check(form,'infer_center','轨迹快照：按脂质头推断膜中心；上述边界只提供显示厚度（不冒充 OPM 定位）',True)
        self.number(form,'point_size','点面积',5,.1,100,1);self.number(form,'alpha','透明度',.7,.05,1,2);self.number(form,'dpi','PNG 分辨率 DPI',200,72,1200,0)
        self.line(form,'horizontal_limits','两个投影的水平轴范围 min,max（Å，空=自动）');self.line(form,'z_limits','Z 轴范围 min,max（Å，空=自动）');self.line(form,'title','图标题','Membrane orientation check — XZ and YZ')
        self.action(form,'projection','绘制 / 导出 PNG、PDF、SVG','projection',lambda:dict(self.values('ligand_names','zmin','zmax','infer_center','point_size','alpha','dpi','title'),structure=self.value('projection_structure'),horizontal_limits=self.vector('horizontal_limits',2) if self.value('horizontal_limits') else None,z_limits=self.vector('z_limits',2) if self.value('z_limits') else None))
        self.action(form,'membrane_qc','检查单帧膜组成、层间距离、接触和核心区水分子','membrane_qc',lambda:dict(self.values('zmin','zmax','infer_center'),structure=self.value('projection_structure')))

    def vector(self,key,length=3):
        values=[float(x) for x in self.value(key).replace('，',',').split(',')]
        if len(values)!=length:raise ValueError(f'{key}: enter {length} comma-separated numbers')
        return values

    def show_page(self,index):
        for i,page in enumerate(self.pages):page.setVisible(i==index)
        QTimer.singleShot(0,self.fit_composition_table)

    def fit_composition_table(self):
        # Account for the inherited AIDD font/style and desktop DPI. All five
        # composition rows should remain visible, including cholesterol.
        table=self.composition
        table.setFixedHeight(sum(table.rowHeight(i) for i in range(table.rowCount()))+table.horizontalHeader().height()+2*table.frameWidth()+6)

    def choose_workspace(self):
        value=QFileDialog.getExistingDirectory(self,'选择当前项目',self.workspace.text())
        if value:self.workspace.setText(value);self.load_settings()

    def settings_path(self):return Path(self.workspace.text()).expanduser()/'molecular_workbench_settings.json'

    def settings_payload(self):
        return {'schema':1,'fields':{k:self.value(k) for k in self.widgets},'composition':self.membrane_settings()['upper']|{'_lower':self.membrane_settings()['lower']},'stages':self.protocol_settings(False)['stages']}

    def save_settings(self,quiet=False):
        try:
            payload=self.settings_payload();path=self.settings_path()
            from czy_workbench.settings import save_envelope
            save_envelope(path,payload)
            if not quiet:self.state.setText('设置已保存：'+str(path))
        except Exception as exc:QMessageBox.warning(self,'设置错误',str(exc))

    def load_settings(self):
        path=self.settings_path()
        if not path.is_file():return
        try:
            from czy_workbench.settings import load_envelope
            data=load_envelope(path)
            for k,v in data.get('fields',{}).items():
                if k not in self.widgets:continue
                w=self.widgets[k]
                if isinstance(w,QLineEdit):w.setText(str(v))
                elif isinstance(w,QPlainTextEdit):w.setPlainText(str(v))
                elif isinstance(w,QCheckBox):w.setChecked(bool(v))
                elif isinstance(w,QComboBox):w.setCurrentIndex(max(0,w.findData(v)))
                else:w.setValue(float(v))
            composition=data.get('composition',{})
            for i in range(5):
                name=self.composition.item(i,0).text()
                for col,values in [(1,composition),(2,composition.get('_lower',{}))]:
                    if name in values:self.composition.item(i,col).setText(str(values[name]))
            if data.get('stages'):
                self.stage_table.setRowCount(len(data['stages']))
                for i,row in enumerate(data['stages']):
                    for j,v in enumerate(row):self.stage_table.setItem(i,j,QTableWidgetItem(str(v)))
        except Exception as exc:self.log.appendPlainText('设置读取失败：'+str(exc))

    def worker_path(self):return Path(__file__).resolve().parents[1]/'services/molecular_workbench.py'

    def launch(self,operation,settings):
        if self.process is not None and self.process.state()!=QProcess.NotRunning:QMessageBox.warning(self,'当前操作运行中','请等待当前操作完成或停止。');return
        try:
            settings=dict(settings,amber_home=self.value('amber_home'),gmx=self.value('gmx'))
            root=Path(self.workspace.text()).expanduser().resolve()
            if not self.resource_lock.acquire(root):raise ValueError('已有本地计算运行中，请等待完成或停止后再操作')
            root.mkdir(parents=True,exist_ok=True)
            runs=root/'molecular_preparation';runs.mkdir(exist_ok=True);uid=operation+'_'+uuid4().hex[:12]
            request={'schema':1,'operation':operation,'settings':settings};path=runs/(uid+'_request.json');path.write_text(json.dumps(request,ensure_ascii=False,indent=2));out=runs/uid
            self.current_request=request;self.last_output=out;self.log.clear();self.log.appendPlainText(json.dumps(request,ensure_ascii=False,indent=2))
            python=self.value('plot_python') if operation=='projection' else self.value('python')
            if not Path(python).is_file():raise ValueError('Configure a valid scientific Python executable in step 1')
            # Freeze the worker used by this run; later software updates must
            # not change tracebacks or parameter-conversion code mid-calculation.
            import shutil
            code=runs/(uid+'_code');code.mkdir(exist_ok=False)
            worker=self.worker_path();shutil.copy2(worker,code/worker.name)
            shutil.copy2(worker.with_name('amber_gromacs_pairs.py'),code/'amber_gromacs_pairs.py')
            self.save_settings();self._start(python,[str(code/worker.name),'--request',str(path),'--output',str(out)])
        except Exception as exc:
            self.resource_lock.release();QMessageBox.warning(self,'无法启动操作',str(exc))

    def _start(self,python,args):
        if not self.resource_lock.acquire(Path(self.workspace.text()).expanduser()):raise ValueError('已有本地计算运行中')
        self.cancelled=False;self.active_pid=None;self.operation_generation=getattr(self,"operation_generation",0)+1
        process=QProcess(self);self.process=process;environment=QProcessEnvironment.systemEnvironment()
        for key in ('PYTHONPATH','PYTHONHOME','VIRTUAL_ENV'):environment.remove(key)
        environment.insert('PYTHONUNBUFFERED','1');process.setProcessEnvironment(environment);process.setProcessChannelMode(QProcess.MergedChannels)
        if sys.platform!='win32':
            params=QProcess.UnixProcessParameters();params.flags=QProcess.UnixProcessFlag.CreateNewSession;process.setUnixProcessParameters(params)
        process.readyReadStandardOutput.connect(lambda:self.log.appendPlainText(bytes(process.readAllStandardOutput()).decode(errors='replace')))
        process.started.connect(lambda:setattr(self,"active_pid",int(process.processId())))
        process.finished.connect(self.process_finished);process.errorOccurred.connect(self.process_error)
        self.state.setText('运行中；可在本窗口查看完整命令和输出');process.start(python,args)

    def process_error(self,error):
        self.state.setText('进程错误：'+self.process.errorString())
        if error==QProcess.FailedToStart:self.resource_lock.release()

    def process_finished(self,code,status):
        if (self.cancelled or code!=0 or status==QProcess.CrashExit) and self.active_pid:
            try:os.killpg(self.active_pid,signal.SIGKILL)
            except ProcessLookupError:pass
        self.resource_lock.release()
        if self.cancelled and code==0:code=-15
        if status==QProcess.CrashExit and code==0:code=-1
        self.state.setText('执行完成' if code==0 else f'执行失败 / 已停止（退出码 {code}），请查看日志')
        if self.last_output and self.last_output.exists():
            (self.last_output/'interface.log').write_text(self.log.toPlainText())
            p=self.last_output/'result.json'
            if code==0 and p.is_file():
                result=json.loads(p.read_text());structure=result.get('structure')
                operation=self.current_request['operation'] if self.current_request else ''
                if operation=='inspect_repair':self.populate_gaps(result,self.current_request['settings'])
                destinations={'repair':('opm_structure','receptor_structure','complex_receptor'),
                    'orient':('receptor_structure','complex_receptor','membrane_structure'),
                    'assemble_complex':('membrane_structure',),'membrane':('amber_structure','projection_structure'),
                    'review_packing':('amber_structure','projection_structure')}
                if structure:
                    for key in destinations.get(operation,()):self.widgets[key].setText(structure)
                    if operation=='download':
                        key='opm' if self.current_request['settings'].get('kind')=='opm' else 'repair_structure';self.widgets[key].setText(structure)
                if result.get('OPM_boundary_Z_A'):
                    self.widgets['zmin'].setValue(result['OPM_boundary_Z_A'][0]);self.widgets['zmax'].setValue(result['OPM_boundary_Z_A'][1])
                if operation in ('membrane','review_packing'):
                    box=result.get('periodic_packing_box_A')
                    low=box['low'] if box else result.get('periodic_box_low_A');high=box['high'] if box else result.get('periodic_box_high_A')
                    if low and high:self.widgets['box_A'].setText(','.join(f'{b-a:.6g}' for a,b in zip(low,high)))
                if result.get('receptor'):self.widgets['receptor'].setText(result['receptor'])
                if result.get('poses_sdf'):self.widgets['pose_sdf'].setText(result['poses_sdf'])
                if result.get('ligand_sdf'):self.widgets['ligand'].setText(result['ligand_sdf'])
                if self.current_request and self.current_request['operation']=='ligand':self.widgets['complex_ligand'].setText(str(self.last_output/'ligand.pdb'))
                if self.current_request and self.current_request['operation'] in ('amber_build','convert_amber'):
                    self.widgets['protocol_top'].setText(str(self.last_output/'system.top'));self.widgets['protocol_gro'].setText(str(self.last_output/'system.gro'))
        self.save_settings(quiet=True)

    def probe_tools(self):
        if self.process is not None and self.process.state()!=QProcess.NotRunning:return
        script="import importlib,subprocess,json; names=['pdbfixer','openmm','rdkit','meeko','vina','parmed']; r={};\nfor name in names:\n try: m=importlib.import_module(name);r[name]=getattr(m,'__version__','import OK')\n except Exception as e:r[name]=str(e)\nprint(json.dumps(r,indent=2));\n"
        script+="from pathlib import Path; h=Path("+repr(self.value('amber_home'))+");print('Amber executables:',{n:(h/'bin'/n).is_file() for n in ['tleap','antechamber','parmchk2','packmol','packmol-memgen']});subprocess.run(["+repr(self.value('gmx'))+",'--version'],check=True)"
        try:
            self.log.clear();self.last_output=None;self._start(self.value('python'),['-c',script])
        except (OSError,ValueError) as exc:QMessageBox.warning(self,'工具检查',str(exc))

    def open_output(self):
        if self.last_output and self.last_output.exists():QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.last_output)))

    def load_structure(self):
        if not self.last_output:return
        result_path=self.last_output/'result.json';result=json.loads(result_path.read_text()) if result_path.is_file() else {}
        files=[Path(result[key]) for key in ('marked_structure','structure') if result.get(key) and Path(result[key]).is_file()]
        files.extend(self.last_output/n for n in ('aligned_membrane_planes.pdb','repaired.pdb','parameterized.pdb','ligand.pdb','complex.pdb') if (self.last_output/n).is_file())
        if not files:return
        parent=self.parent()
        if parent is not None and hasattr(parent,'viewer_primary_struct_input'):
            parent.viewer_primary_struct_input.setText(str(files[0]));parent.viewer_primary_traj_input.clear();parent.tabs.setCurrentWidget(parent.viewer_tab);parent.load_primary_trajectory_view()
        else:QDesktopServices.openUrl(QUrl.fromLocalFile(str(files[0])))

    def stop(self):
        if self.process is None or self.process.state()==QProcess.NotRunning:return
        try:os.killpg(self.process.processId(),signal.SIGTERM)
        except ProcessLookupError:pass
        except OSError:self.process.terminate()
        self.cancelled=True
        generation,pid=self.operation_generation,int(self.process.processId())
        def escalate():
            if generation!=self.operation_generation or self.process.state()==QProcess.NotRunning:return
            try:os.killpg(pid,signal.SIGKILL)
            except ProcessLookupError:pass
        QTimer.singleShot(3000,escalate)
        self.state.setText('已请求停止整个计算进程组；已有输出保留')

    def closeEvent(self,event):
        if self.process is not None and self.process.state()!=QProcess.NotRunning:
            QMessageBox.information(self,'操作运行中','请先停止或等待计算完成，再关闭此窗口。');event.ignore();return
        super().closeEvent(event)

    def eventFilter(self,watched,event):
        if watched is self.parent() and event.type()==QEvent.Close and self.process is not None and self.process.state()!=QProcess.NotRunning:
            QMessageBox.information(self,'计算仍在运行','结构与膜体系窗口仍有计算。请先停止或等待计算完成，再关闭软件。');event.ignore();return True
        return super().eventFilter(watched,event)


def show_workbench(workspace=None,parent=None):
    if parent is not None:
        for child in parent.findChildren(QDialog):
            if child.property('czy_molecular_workbench'):
                child.show();child.raise_();child.activateWindow();return child
    dialog=MolecularWorkbench(workspace,parent);dialog.setAttribute(Qt.WA_DeleteOnClose);dialog.show()
    return dialog


if __name__=='__main__':
    app=QApplication(sys.argv);window=MolecularWorkbench(sys.argv[1] if len(sys.argv)>1 else None);window.show();sys.exit(app.exec())
