"""Functional configuration wizard: scan, choose, apply and generate the real plan."""
import math
from pathlib import Path
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QWizard,QWizardPage,QVBoxLayout,QFormLayout,QHBoxLayout,QLabel,QLineEdit,QPushButton,QFileDialog,QListWidget,QListWidgetItem,QMessageBox,QComboBox
from czy_docking_pipeline_module import DockingPDBScanner

def show_config_wizard(window):
    class Wizard(QWizard):
        def __init__(self):
            super().__init__(window);self.setWindowTitle('Docking→MD 参数向导');self.resize(950,700);self.scanner=DockingPDBScanner();self.report=None;self.candidates=[]
            first=QWizardPage();first.setTitle('选择新建模拟项目和输入');form=QFormLayout(first);self.paths={}
            for key,label,value in [('project','项目目录',window.project_path_input.text()),('pdb','对接后的复合物 PDB',window.pdb_input.text()),('aux','配体 SDF/MOL2（可选）',window.docking_aux_input.text())]:
                row=QHBoxLayout();field=QLineEdit(value);button=QPushButton('选择…');row.addWidget(field);row.addWidget(button);form.addRow(label,row);self.paths[key]=field
                def browse(_=False,key=key,field=field):
                    if key=='project':p=QFileDialog.getExistingDirectory(self,'选择新建模拟项目',field.text())
                    else:p,_=QFileDialog.getOpenFileName(self,'选择输入文件',field.text())
                    if p:field.setText(p)
                button.clicked.connect(browse)
            warning=QLabel('此向导用于已有对接构象的参数准备，不执行配体搜索对接。\n已有 GROMACS 结果请用“文件 → 打开已有 GROMACS 结果”。');warning.setWordWrap(True);form.addRow(warning);self.addPage(first)
            second=QWizardPage();second.setTitle('实际扫描并选择一个配体');v=QVBoxLayout(second);self.summary=QLabel();self.summary.setWordWrap(True);self.list=QListWidget();v.addWidget(self.summary);v.addWidget(self.list);self.addPage(second)
            third=QWizardPage();third.setTitle('设置实际工作流参数');f=QFormLayout(third);self.values={}
            for key,label,field in [('temperature','温度 K',window.workflow_temperature_input),('dt','时间步长 ps',window.workflow_dt_input),('em','最小化步数',window.workflow_em_steps_input),('nvt','NVT 步数',window.workflow_nvt_steps_input),('npt','NPT 步数',window.workflow_npt_steps_input),('md','正式 MD 步数',window.workflow_md_steps_input)]:
                editor=QLineEdit(field.text());self.values[key]=(editor,field);f.addRow(label,editor)
            self.ff=QComboBox();self.ff.addItems([window.workflow_forcefield_combo.itemText(i) for i in range(window.workflow_forcefield_combo.count())]);self.ff.setCurrentText(window.workflow_forcefield_combo.currentText());self.water=QComboBox();self.water.addItems([window.workflow_water_combo.itemText(i) for i in range(window.workflow_water_combo.count())]);self.water.setCurrentText(window.workflow_water_combo.currentText());f.addRow('蛋白力场（须与 GAFF2 兼容）',self.ff);f.addRow('水模型',self.water)
            note=QLabel('现有主流程采用 GAFF2 配体参数；膜、糖链、特殊金属和混合力场需另行准备已验证的体系。此向导不能自动构建缺失跨膜区或脂质膜。');note.setWordWrap(True);f.addRow(note);self.addPage(third)
            fourth=QWizardPage();fourth.setTitle('核对并生成命令计划');v=QVBoxLayout(fourth);self.review=QLabel();self.review.setWordWrap(True);v.addWidget(self.review);v.addWidget(QLabel('完成后应用到原 Docking→MD 页面并生成实际命令计划。\n查看计划后，可通过原页面的“运行 Docking→MD”启动计算。'));self.addPage(fourth);self.setButtonText(QWizard.FinishButton,'应用并生成命令计划')
        def validateCurrentPage(self):
            try:
                if self.currentId()==0:
                    p=self.paths['project'].text().strip();pdb=self.paths['pdb'].text().strip();aux=self.paths['aux'].text().strip()
                    if not p or not Path(pdb).is_file():raise ValueError('请填写新建项目目录和存在的复合物 PDB')
                    if (Path(p)/'existing_results.json').exists():raise ValueError('该目录是已有结果分析项目，请为新 MD 选择其他目录')
                    if aux and not Path(aux).is_file():raise ValueError('辅助配体文件不存在')
                    self.report=self.scanner.scan(pdb);self.candidates=self.report.candidate_ligands;self.list.clear()
                    for i,g in enumerate(self.candidates):self.list.addItem(f'{g.resname} | chain {g.chain} | residue {g.resid} | {g.atom_count} atoms | {",".join(g.record_types)}')
                    self.summary.setText(f'实际扫描：ATOM {self.report.total_atom_records}；HETATM {self.report.total_hetatm_records}；候选 {len(self.candidates)}。请核对化学身份。')
                    if len(self.candidates)==1:self.list.setCurrentRow(0)
                elif self.currentId()==1:
                    if self.list.currentRow()<0:raise ValueError('请选择一个配体；多残基肽或不常见组分需使用主流程的明确结构/拓扑选择')
                elif self.currentId()==2:
                    for key,(field,_) in self.values.items():
                        value=float(field.text())
                        if not math.isfinite(value) or value<=0 or (key in {'em','nvt','npt','md'} and not value.is_integer()):raise ValueError('温度、步长和步数必须为有效正值；步数为整数')
                    if not self.ff.currentText().lower().startswith('amber') or self.water.currentText().startswith('Imported:'):raise ValueError('请为新体系选择明确的力场和水模型')
                    ligand=self.candidates[self.list.currentRow()];self.review.setText(f'项目：{self.paths["project"].text()}\n输入：{self.paths["pdb"].text()}\n配体：{ligand.resname} {ligand.chain}:{ligand.resid}\n力场：{self.ff.currentText()} / GAFF2\n温度：{self.values["temperature"][0].text()} K\n正式 MD：{self.values["md"][0].text()} 步 × {self.values["dt"][0].text()} ps')
                return True
            except Exception as e:QMessageBox.warning(self,'需要修正输入',str(e));return False
        def accept(self):
            ligand=self.candidates[self.list.currentRow()];window.project_path_input.setText(self.paths['project'].text().strip());window.pdb_input.setText(self.paths['pdb'].text().strip());window.docking_aux_input.setText(self.paths['aux'].text().strip());window.workflow_forcefield_combo.setCurrentText(self.ff.currentText());window.workflow_water_combo.setCurrentText(self.water.currentText())
            for editor,target in self.values.values():target.setText(editor.text().strip())
            window.docking_scan_report=self.report;window._populate_docking_scan_table()
            for row,g in enumerate(self.report.het_groups):
                item=window.docking_scan_table.item(row,0)
                if item:item.setCheckState(Qt.Checked if (g.resname,g.resid,g.chain)==(ligand.resname,ligand.resid,ligand.chain) else Qt.Unchecked)
            window.apply_workflow_parameter_panel(regenerate_mdps=False,silent=True);window.tabs.setCurrentWidget(window.docking_tab);window.generate_docking_command_plan();super().accept()
    return Wizard().exec()
