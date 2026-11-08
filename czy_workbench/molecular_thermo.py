"""Source-bound thermochemical calculations and immutable, reusable exported conditions."""
import copy,csv,hashlib,json
from pathlib import Path
from PySide6.QtWidgets import QDialog,QVBoxLayout,QFormLayout,QDoubleSpinBox,QSpinBox,QCheckBox,QPushButton,QPlainTextEdit,QFileDialog,QLabel,QHBoxLayout
from .thermochemistry import calculate
from .molecular_quantum import read_quantum_output

class ThermochemistryDialog(QDialog):
    def __init__(self,workspace,result):
        super().__init__(workspace);self.workspace=workspace;self.source=copy.deepcopy(result);self.result=None;self.raw=None;self.setWindowTitle('气相热化学');self.resize(790,670)
        box=QVBoxLayout(self);form=QFormLayout();box.addLayout(form);self.temperature=QDoubleSpinBox();self.temperature.setDecimals(3);self.temperature.setRange(1,5000);self.temperature.setValue(298.15);self.pressure=QDoubleSpinBox();self.pressure.setDecimals(8);self.pressure.setRange(.00000001,10000);self.pressure.setValue(1.);self.symmetry=QSpinBox();self.symmetry.setRange(1,120);self.symmetry.setValue(1);self.confirmed=QCheckBox('已核对转动对称数、核素和气相标准态')
        form.addRow('温度 / K',self.temperature);form.addRow('压力 / bar',self.pressure);form.addRow('转动对称数 σ',self.symmetry);form.addRow(self.confirmed)
        note=QLabel('使用当前结果记录的完整几何、质量与实频率。需为极小值，且未混用溶剂或内坐标约束。输出为电子能加理想气体 RRHO 修正。普通 H₂O / CO₂ 的 σ=2，NH₃ 为 3；核素替换或实际几何改变后须重新核对。软振动需要另行处理。');note.setWordWrap(True);box.addWidget(note)
        row=QHBoxLayout();box.addLayout(row);run=QPushButton('计算热化学');run.clicked.connect(self.compute);row.addWidget(run);export=QPushButton('导出结果与来源');export.clicked.connect(self.export);row.addWidget(export);self.summary=QPlainTextEdit();self.summary.setReadOnly(True);box.addWidget(self.summary,1)
        for field in [self.temperature,self.pressure,self.symmetry]:field.valueChanged.connect(self.invalidate)
        self.confirmed.toggled.connect(self.invalidate)
    def invalidate(self,*_):
        if self.result:self.result=None;self.summary.setPlainText('条件已修改，请重新计算。')
    def checked_source(self):
        proof=self.source.get('source_proof',{});path=Path(proof.get('snapshot_path',self.source.get('source','')));raw=path.read_bytes();digest=hashlib.sha256(raw).hexdigest()
        if digest!=proof.get('sha256',self.source.get('source_sha256')):raise ValueError('量化来源已变化，请重新读取来源')
        return read_quantum_output(path),raw,str(path.resolve()),digest
    def compute(self):
        self.result=None
        try:
            if not self.confirmed.isChecked():raise ValueError('请先核对转动对称数、核素和标准态')
            data,raw,path,digest=self.checked_source();value=calculate(data,temperature_kelvin=self.temperature.value(),pressure_pascal=self.pressure.value()*100000.,symmetry_number=self.symmetry.value());value['source']=dict(path=path,sha256=digest);self.result=value;self.raw=raw
            r=value;lines=[f"T = {r['temperature_kelvin']:.6g} K · p = {r['pressure_pascal']:.7g} Pa · σ = {r['symmetry_number']} · {r['rotor']}",f"ZPE：{r['zpe_kj_per_mol']:.9g} kJ/mol",f"焓修正：{r['enthalpy_correction_kj_per_mol']:.9g} kJ/mol",f"Gibbs 修正：{r['gibbs_correction_kj_per_mol']:.9g} kJ/mol",f"熵：{r['entropy_j_per_mol_kelvin']:.9g} J/(mol·K)",f"Cp：{r['cp_j_per_mol_kelvin']:.9g} J/(mol·K)",f"电子能 + 焓修正：{r['enthalpy_electronic_plus_rrho_hartree']:.12f} hartree",f"电子能 + Gibbs 修正：{r['gibbs_electronic_plus_rrho_hartree']:.12f} hartree",'','熵分量 / J/(mol·K)：']
            for key,label in [('electronic','电子'),('translation','平动'),('rotation','转动'),('vibration','振动')]:lines.append(label+'：'+format(r['entropy_contributions_j_per_mol_kelvin'][key],'.9g'))
            lines+=['',*r['warnings'],'','这些结果不是生成焓或生成自由能；未包括构象布居、受阻转子、非谐或溶剂效应。'];self.summary.setPlainText('\n'.join(lines));return value
        except (OSError,ValueError,KeyError,TypeError) as exc:self.workspace.wb.notice(str(exc))
    def export(self,path=None):
        try:
            if self.result is None:raise ValueError('请先用当前条件计算热化学')
            _,raw,source,digest=self.checked_source()
            if raw!=self.raw:raise ValueError('结果来源变化，请重新计算')
            if not path:
                parent=QFileDialog.getExistingDirectory(self,'选择导出父目录')
                if not parent:return
                import uuid
                path=Path(parent)/('thermochemistry-'+uuid.uuid4().hex[:10])
            target=Path(path);target.mkdir(exist_ok=False);(target/'electronic-source.json').write_bytes(raw);result=copy.deepcopy(self.result);result['source']['snapshot']='electronic-source.json';(target/'thermochemistry.json').write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
            with (target/'quantities.csv').open('x',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(['quantity','value','unit'])
                for key,unit in [('zpe_kj_per_mol','kJ/mol'),('enthalpy_correction_kj_per_mol','kJ/mol'),('gibbs_correction_kj_per_mol','kJ/mol'),('entropy_j_per_mol_kelvin','J/(mol K)'),('cp_j_per_mol_kelvin','J/(mol K)')]:writer.writerow([key,result[key],unit])
            return target
        except (OSError,ValueError,KeyError) as exc:self.workspace.wb.notice(str(exc))
