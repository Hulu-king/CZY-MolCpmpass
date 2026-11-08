"""Explicit ensemble, units and user-defined numerical MD checks."""
import json
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QFormLayout,QLineEdit,QLabel,QComboBox,QPushButton,QPlainTextEdit,QFileDialog
from . import core
from .md_diagnostics import load_energy_xvg,analyze_energy

class MDDiagnosticsDialog(QDialog):
    def __init__(self,wb):
        super().__init__(wb.window);self.wb=wb;self.result=None;self.data=None;self.setWindowTitle('MD 能量与温压检查');self.resize(860,700)
        layout=QVBoxLayout(self);row=QHBoxLayout();layout.addLayout(row);self.path=QLineEdit();row.addWidget(self.path,1)
        choose=QPushButton('读取 GROMACS 能量 XVG');choose.clicked.connect(self.choose);row.addWidget(choose)
        form=QFormLayout();layout.addLayout(form);self.ensemble=QComboBox();self.ensemble.addItems(['NVE','NVT','NPT']);self.ensemble.setCurrentIndex(-1);form.addRow('实际计算系综（必选）',self.ensemble)
        self.fields={}
        for key,label in [('atom_count','原子数（可空）'),('degrees_of_freedom','总温度自由度（按 mdrun 日志；可空）'),('target_temperature_K','目标温度 / K（可空）'),('expected_duration_ps','所选区间预期时长 / ps（可空）'),('drift_limit_kj_mol_atom_ns','守恒量漂移阈值 / kJ·mol⁻¹·atom⁻¹·ns⁻¹（可空）'),('start_ps','检查区间起点 / ps（可空）'),('end_ps','检查区间终点 / ps（可空）')]:
            value=QLineEdit();self.fields[key]=value;form.addRow(label,value)
        note=QLabel('用 gmx energy 导出 Total Energy、Kinetic En.、Temperature，以及需要的 Pressure/Density/Conserved En.。NVE 检查总能量；NVT/NPT 的总能量本来就不守恒，须使用扩展守恒量。空白参数不自动猜测。');note.setWordWrap(True);layout.addWidget(note)
        row=QHBoxLayout();layout.addLayout(row)
        for label,callback in [('读取并检查',self.analyze),('绘制守恒量',self.plot),('保存检查结果 JSON',self.save)]:
            button=QPushButton(label);button.clicked.connect(callback);row.addWidget(button)
        self.output=QPlainTextEdit();self.output.setReadOnly(True);layout.addWidget(self.output,1)
        self.path.textChanged.connect(self.invalidate);self.ensemble.currentIndexChanged.connect(self.invalidate)
        for field in self.fields.values():field.textChanged.connect(self.invalidate)

    def invalidate(self,*_):
        if self.result:self.output.setPlainText('检查条件已改变，请重新读取并检查。')
        self.result=None;self.data=None

    def choose(self):
        name,_=QFileDialog.getOpenFileName(self,'读取能量 XVG','','GROMACS XVG (*.xvg)')
        if name:self.path.setText(name)

    def analyze(self):
        self.result=None;self.output.clear()
        try:
            if self.ensemble.currentIndex()<0:raise ValueError('请明确选择实际使用的系综')
            data=load_energy_xvg(self.path.text());settings={key:float(w.text()) if w.text().strip() else None for key,w in self.fields.items()}
            self.result=analyze_energy(data,ensemble=self.ensemble.currentText(),**settings);self.data=data
            r=self.result;lines=[f"{r['ensemble']} · {r['samples']} 个采样点 · {r['interval_ps'][0]} 至 {r['interval_ps'][1]} ps",'来源 SHA-256：'+r['source_sha256']]
            for name,value in r['summaries'].items():lines.append(f"{name}：均值 {value['mean']:.8g} {value['unit']}；SD {value['sample_sd']:.8g}")
            if r['drift']:lines+=['守恒量漂移：'+json.dumps(r['drift'],ensure_ascii=False)]
            canonical=r.get('canonical_kinetic_diagnostics')
            if canonical:lines += [f"动能方差（实际/正则理论）：{canonical['kinetic_variance_ratio']:.8g}",f"均值/宽度对应温度：{canonical['effective_temperature_from_mean_K']:.8g} / {canonical['effective_temperature_from_width_K']:.8g} K",'相关采样的分布描述；不自动判定平衡或给出独立样本 p 值。']
            lines+=['','已配置的数值检查：']+[c['name']+'：'+('通过' if c['passed'] else '未通过') for c in r['checks']]
            lines+=['','平衡、采样与模型适用性仍需独立检查。','',json.dumps(r,ensure_ascii=False,indent=2)];self.output.setPlainText('\n'.join(lines))
        except (ValueError,OSError,KeyError,TypeError) as exc:self.wb.notice(str(exc))

    def plot(self):
        if not self.result:self.wb.notice('请先读取并检查能量数据');return
        key=(self.result.get('drift') or {}).get('quantity')
        if not key:self.wb.notice('当前系综缺少可用的守恒量列');return
        self.wb.plot(self.data['time_ps'],self.data['fields'][key],'Time / ps',key+' / kJ mol⁻¹',self.data['source'],'已配置检查区间与数值结论见检查记录。')

    def save(self):
        if not self.result:self.wb.notice('请先生成检查结果');return
        name,_=QFileDialog.getSaveFileName(self,'保存 MD 检查','','JSON (*.json)')
        if not name:return
        try:
            if load_energy_xvg(self.result['source'])['sha256']!=self.result['source_sha256']:raise ValueError('来源能量文件已变化，请重新读取并检查。')
            with open(name,'x') as stream:json.dump(self.result,stream,ensure_ascii=False,allow_nan=False,indent=2)
        except (OSError,ValueError) as exc:self.wb.notice(str(exc))
