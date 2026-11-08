"""Native post-HF job ownership, immutable readback and explicit electronic-energy comparisons."""
import csv,json,uuid
from pathlib import Path
from PySide6.QtWidgets import QDialog,QWidget,QTabWidget,QVBoxLayout,QHBoxLayout,QFormLayout,QLabel,QLineEdit,QComboBox,QSpinBox,QDoubleSpinBox,QCheckBox,QPushButton,QPlainTextEdit,QFileDialog,QSplitter,QScrollArea
from . import core
from .correlated import normalize,read_result,export_result,compare,read_comparison

class CorrelatedDialog(QDialog):
    def __init__(self,workspace):
        super().__init__(workspace);self.ws=workspace;self.wb=workspace.wb;self.result=None;self.job=None;self.comparison=None;self.generation=0;self.setWindowTitle('关联单点与电子能差');self.resize(950,760);box=QVBoxLayout(self);tabs=QTabWidget();box.addWidget(tabs);self.tabs=tabs
        page=QWidget();layout=QVBoxLayout(page);tabs.addTab(page,'关联单点');split=QSplitter();layout.addWidget(split,1);self.input_panel=QWidget();inputs=QFormLayout(self.input_panel);inputs.addRow(QLabel('新作业设置（固定当前分子几何）'));self.input_scroll=QScrollArea();self.input_scroll.setWidgetResizable(True);self.input_scroll.setWidget(self.input_panel);split.addWidget(self.input_scroll);self.method=QComboBox();self.method.addItems(['MP2','CCSD','CCSD(T)']);self.basis=QLineEdit('cc-pvdz');self.charge=QLineEdit(workspace.total_charge.text());self.multiplicity=QLineEdit(workspace.multiplicity.text());self.frozen=QSpinBox();self.frozen.setRange(0,14);self.cycles=QSpinBox();self.cycles.setRange(1,300);self.cycles.setValue(100);self.threads=QSpinBox();self.threads.setRange(1,64);self.threads.setValue(workspace.threads.value());self.energy_tol=QDoubleSpinBox();self.energy_tol.setDecimals(12);self.energy_tol.setRange(1e-12,1e-6);self.energy_tol.setValue(1e-10);self.amplitude_tol=QDoubleSpinBox();self.amplitude_tol.setDecimals(10);self.amplitude_tol.setRange(1e-10,1e-4);self.amplitude_tol.setValue(1e-8)
        for label,field in [('关联方法',self.method),('全电子基组',self.basis),('总电荷（必填）',self.charge),('多重度（当前仅 1）',self.multiplicity),('冻结最低占据轨道数',self.frozen),('线程',self.threads),('CC 迭代上限',self.cycles),('相关能阈值 / Eh',self.energy_tol),('CC 振幅阈值',self.amplitude_tol)]:inputs.addRow(label,field)
        note=QLabel('固定当前分子几何，在本页明确设置气相闭壳层 RHF 关联单点。先核对 RHF 内部与外部稳定性，再计算相关能。当前限 H–Ar、30 原子、30 电子及 150 基函数。这里不计算优化、梯度、相关密度或自由能；波函数检查点保留的是 RHF 参考态。');note.setWordWrap(True);inputs.addRow(note);self.confirmed=QCheckBox('已核对当前几何、电子态、冻结核及关联单点含义');inputs.addRow(self.confirmed)
        self.new_settings=QPushButton('使用当前分子设置新作业');self.new_settings.clicked.connect(self.show_settings);self.new_settings.hide();layout.addWidget(self.new_settings);row=QHBoxLayout();layout.addLayout(row);self.run=QPushButton('运行关联单点');self.run.clicked.connect(self.start);row.addWidget(self.run)
        for label,callback in [('停止',self.stop),('读取关联结果',self.choose_result),('导出结果与完整来源',self.export)]:b=QPushButton(label);b.clicked.connect(callback);row.addWidget(b)
        self.summary=QPlainTextEdit();self.summary.setReadOnly(True);split.addWidget(self.summary);split.setSizes([420,530])
        page=QWidget();layout=QVBoxLayout(page);tabs.addTab(page,'电子能差');form=QFormLayout();layout.addLayout(form);self.paths=[]
        for i,label in enumerate(['第一个关联结果','第二个关联结果']):
            host=QWidget();row=QHBoxLayout(host);row.setContentsMargins(0,0,0,0);field=QLineEdit();self.paths.append(field);row.addWidget(field,1);button=QPushButton('选择结果');button.clicked.connect(lambda _,index=i:self.choose_comparison(index));row.addWidget(button);form.addRow(label,host);field.textChanged.connect(self.invalidate_comparison)
        note=QLabel('按“第二个减第一个”计算电子能差。要求相同方法、基组、电子态、核素组成、冻结核和收敛设置；不据此认证原子映射、反应身份、鞍点或活化自由能。');note.setWordWrap(True);layout.addWidget(note);row=QHBoxLayout();layout.addLayout(row);self.compare_button=QPushButton('计算电子能差');self.compare_button.clicked.connect(self.calculate_comparison);row.addWidget(self.compare_button);button=QPushButton('导出能差及两个来源');button.clicked.connect(self.export_comparison);row.addWidget(button);self.comparison_output=QPlainTextEdit();self.comparison_output.setReadOnly(True);layout.addWidget(self.comparison_output,1)
        for w in [self.basis,self.charge,self.multiplicity]:w.textChanged.connect(lambda *_:self.confirmed.setChecked(False))
        self.method.currentIndexChanged.connect(lambda *_:self.confirmed.setChecked(False))
        for w in [self.frozen,self.cycles,self.threads,self.energy_tol,self.amplitude_tol]:w.valueChanged.connect(lambda *_:self.confirmed.setChecked(False))
        workspace.page.model.geometryChanged.connect(lambda:self.confirmed.setChecked(False));self.wb.controller.changed.connect(self.job_changed)
    def request(self):
        if not self.confirmed.isChecked():raise ValueError('请核对关联单点条件后再运行')
        if (self.ws.page.chemical_graph or {}).get('properties',{}).get('implicit_hydrogens',0):raise ValueError('当前连接表仍有未显式表示的氢，请先“生成三维并补氢”并核对结构')
        molecule=self.ws.current_request('model_info');ids=molecule['atom_ids'];isotopes=(self.ws.page.chemical_graph or {}).get('isotope_numbers',[0]*len(ids))
        if len(ids)!=len(self.ws.page.model.atoms) or len(isotopes)!=len(ids):raise ValueError('当前原子身份或核素信息不完整，未截断结构')
        atoms=[dict(element=a.element,atom_id=identity,isotope=isotope,x=a.x,y=a.y,z=a.z) for a,identity,isotope in zip(self.ws.page.model.atoms,ids,isotopes)]
        return normalize(dict(atoms=atoms,source_molecule=molecule,settings=dict(method=self.method.currentText(),basis=self.basis.text().strip(),charge=int(self.charge.text()),multiplicity=int(self.multiplicity.text()),threads=self.threads.value(),frozen_core_orbitals=self.frozen.value(),max_cycles=self.cycles.value(),energy_tolerance=self.energy_tol.value(),amplitude_tolerance=self.amplitude_tol.value())))
    def start(self):
        if self.job or self.wb.pending or self.wb.controller.busy() or self.wb.window.runner.is_running():self.wb.notice('请先结束当前本地任务');return
        try:
            request=self.request();record=core.new_run(self.wb.output_parent(),'correlated_single_point',core.configuration()['chemical_python'],['-B',str(Path(__file__).with_name('correlated_worker.py')),'correlated_request.json','correlated_result.json'],generated={'correlated_request.json':json.dumps(request,ensure_ascii=False,allow_nan=False,indent=2)},threads=request['settings']['threads']);record['expected_outputs']=[dict(path='correlated_result.json',format='json'),dict(path='methods.json',format='json'),dict(path='stability.json',format='json'),dict(path='reference.chk'),dict(path='pyscf.log'),dict(path='amplitudes.npz')];record['timeout_seconds']=1800;core.atomic_json(Path(record['directory'])/'run.json',record);self.job=dict(id=record['id'],stamp=self.ws.stamp());self.result=None;self.input_panel.setEnabled(False);self.run.setEnabled(False);self.summary.setPlainText('正在计算参考态与相关能，原始日志和已完成诊断保留在任务目录。');self.wb.controller.start(record)
        except (ValueError,OSError,TypeError) as exc:self.job=None;self.input_panel.setEnabled(True);self.run.setEnabled(True);self.wb.notice(str(exc))
    def stop(self):
        if self.job and self.wb.controller.record and self.wb.controller.record['id']==self.job['id']:self.wb.controller.stop()
    def job_changed(self):
        if not self.job or self.wb.controller.busy():return
        record=next((r for r in reversed(self.wb.controller.records) if r['id']==self.job['id']),None)
        if record is None:return
        job=self.job;self.job=None;self.input_panel.setEnabled(True);self.run.setEnabled(True)
        if record['status']!='process_succeeded':self.summary.setPlainText('作业未通过执行或产物检查；请查看保留的日志、参考态或迭代记录。');return
        try:
            self.result=read_result(Path(record['directory'])/'correlated_result.json');self.display()
            if self.ws.stamp()!=job['stamp']:self.summary.appendPlainText('当前分子已变化；此结果仍属于记录中的源几何。')
        except (OSError,ValueError,KeyError) as exc:self.wb.notice(str(exc))
    def display(self):
        r=self.result;lines=[r['method']+' / '+r['basis'],f"q={r['charge']} · M={r['multiplicity']} · 冻结占据轨道 {r['frozen_core_orbitals']} · 相关电子 {r['correlated_electrons']}",f"RHF 参考能 {r['reference_energy_hartree']:.12f} Eh",f"{('MP2' if r['method']=='MP2' else 'CCSD')} 相关能 {r['correlation_energy_hartree']:.12f} Eh",f"(T) 修正 {r['perturbative_triples_hartree']:.12f} Eh",f"总电子能 {r['energy_hartree']:.12f} Eh",'RHF 内部与外部稳定性检查通过。','MP2 直接求和，不适用 CC 迭代收敛状态。' if r['method']=='MP2' else f"CCSD 收敛：{r['convergence']['converged']} · {r['convergence']['cycles']} 次迭代"]
        if 't1_diagnostic' in r['diagnostics']:lines.append(f"T1 = {r['diagnostics']['t1_diagnostic']:.7g}（归一化定义见原始结果；不自动据此认证单参考适用性）")
        lines+=['','固定源几何的气相电子能；没有优化、梯度、相关密度、热/溶剂或自由能修正。','来源：'+r['source']]
        if r['missing_artifacts']:lines.append('缺少原始产物：'+', '.join(r['missing_artifacts'])+'；完整来源导出不可用。')
        self.summary.setPlainText('\n'.join(lines))
    def choose_result(self):
        name,_=QFileDialog.getOpenFileName(self,'读取关联结果','','关联结果 (*.json)')
        if name:self.open_result(name)
    def open_result(self,path):
        if self.job:self.wb.notice('请先结束当前关联任务');return False
        try:self.result=read_result(path);self.display();self.input_panel.hide();self.input_scroll.hide();self.run.setEnabled(False);self.new_settings.show();self.tabs.setCurrentIndex(0);return True
        except (OSError,ValueError,KeyError,TypeError) as exc:self.wb.notice(str(exc));return False
    def show_settings(self):self.result=None;self.input_scroll.show();self.input_panel.show();self.run.setEnabled(True);self.new_settings.hide();self.confirmed.setChecked(False)
    def export(self,path=None):
        try:
            if self.result is None:raise ValueError('请先计算或读取关联结果')
            if not path:
                parent=QFileDialog.getExistingDirectory(self,'选择关联结果导出父目录')
                if not parent:return
                path=Path(parent)/('correlated-'+uuid.uuid4().hex[:10])
            return export_result(self.result,path)
        except (ValueError,OSError,KeyError) as exc:self.wb.notice(str(exc))
    def choose_comparison(self,index):
        name,_=QFileDialog.getOpenFileName(self,'选择关联单点结果','','关联结果 (*.json)')
        if name:self.paths[index].setText(name)
    def invalidate_comparison(self,*_):self.generation+=1;self.comparison=None;self.comparison_output.clear()
    def open_comparison(self,path):
        if self.job:self.wb.notice('请先结束当前关联任务');return False
        try:
            payload=read_comparison(path)
            for field,value in zip(self.paths,payload['values']):field.setText(value['source'])
            self.comparison=payload;self.display_comparison();self.tabs.setCurrentIndex(1);return True
        except (OSError,ValueError,KeyError,TypeError) as exc:self.wb.notice(str(exc));return False
    def display_comparison(self):
        d=self.comparison['comparison'];c=d['conditions'];lines=[f"第二个 − 第一个：{d['difference_hartree']:.12f} Eh",f"电子能差：{d['difference_kj_mol']:.9g} kJ/mol",'',c['method']+' / '+c['basis'],f"q={c['charge']} · M={c['multiplicity']} · 冻结占据轨道 {c['frozen_core_orbitals']}",f"相关能阈值 {c['energy_tolerance']:.3g} Eh · 振幅阈值 {c['amplitude_tolerance']:.3g}",f"第一个总电子能：{d['first_energy_hartree']:.12f} Eh",f"第二个总电子能：{d['second_energy_hartree']:.12f} Eh",'']
        for label,value in zip(['第一个来源：','第二个来源：'],self.comparison['values']):
            lines+=[label+value['source']]
            if value['missing_artifacts']:lines+=['缺少原始产物：'+', '.join(value['missing_artifacts'])+'；完整来源导出不可用。']
        lines+=['','完整计算条件、原始日志、参考态和振幅随两个来源一同导出。','此处为固定几何电子能差；反应身份、原子映射、驻点性质及自由能修正需分别确认。'];self.comparison_output.setPlainText('\n'.join(lines))
    def calculate_comparison(self):
        if not self.compare_button.isEnabled():return
        paths=[w.text() for w in self.paths];generation=self.generation;self.comparison=None;self.compare_button.setEnabled(False)
        def work():
            try:
                values=[read_result(path) for path in paths];return dict(values=values,comparison=compare(*values))
            except Exception as exc:return dict(error=str(exc))
        def ready(payload):
            self.compare_button.setEnabled(True)
            if payload.get('error'):self.wb.notice(payload['error']);return
            if generation!=self.generation:self.wb.notice('读取期间选择已改变，请重新比较');return
            try:
                for value in payload['values']:
                    if core.sha256(value['source'])!=value['source_sha256']:raise ValueError('关联来源已变化，请重新比较')
                self.comparison=payload;self.display_comparison()
            except (OSError,ValueError) as exc:self.wb.notice(str(exc))
        if self.wb.async_call(work,ready) is None:self.compare_button.setEnabled(True)
    def export_comparison(self,path=None):
        try:
            if self.comparison is None:raise ValueError('请先按当前两个来源计算能差')
            imported=self.comparison.get('imported_source')
            if imported and core.sha256(imported['path'])!=imported['sha256']:raise ValueError('所读能差报告已变化，请重新读取')
            values=self.comparison['values']
            for value in values:
                fresh=read_result(value['source'])
                if fresh['source_sha256']!=value['source_sha256'] or fresh['missing_artifacts']:raise ValueError('比较来源变化或缺少原始产物，请重新核对')
            if not path:
                parent=QFileDialog.getExistingDirectory(self,'选择能差导出父目录')
                if not parent:return
                path=Path(parent)/('energy-difference-'+uuid.uuid4().hex[:10])
            target=Path(path);target.mkdir(exist_ok=False)
            for name,value in zip(['first','second'],values):export_result(value,target/name)
            d=dict(self.comparison['comparison'],portable_sources=['first/correlated_result.json','second/correlated_result.json']);(target/'energy-difference.json').write_text(json.dumps(d,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
            with (target/'energy-difference.csv').open('x',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(['quantity','value','unit']);writer.writerows([['second_minus_first',d['difference_hartree'],'hartree'],['second_minus_first',d['difference_kj_mol'],'kJ/mol']])
            return target
        except (OSError,ValueError,KeyError) as exc:self.wb.notice(str(exc))
    def closeEvent(self,event):
        if self.job:self.wb.notice('关联任务仍在运行，请先停止或等待结束');event.ignore();return
        super().closeEvent(event)
