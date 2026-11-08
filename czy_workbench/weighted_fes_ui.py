"""Native explicit COLVAR reweighting with condition invalidation and portable source export."""
import copy,csv,json,uuid
from pathlib import Path
from PySide6.QtWidgets import QDialog,QVBoxLayout,QFormLayout,QHBoxLayout,QLineEdit,QLabel,QComboBox,QSpinBox,QCheckBox,QPushButton,QPlainTextEdit,QFileDialog,QWidget,QScrollArea,QSplitter,QTabWidget
from . import core
from .weighted_fes import read_colvar,from_colvar

class WeightedFESDialog(QDialog):
    def __init__(self,wb):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg,NavigationToolbar2QT
        super().__init__(wb.window);self.wb=wb;self.result=None;self.generation=0;self.setWindowTitle('一维重加权自由能');self.resize(1100,760);self.setAcceptDrops(True);box=QVBoxLayout(self);row=QHBoxLayout();box.addLayout(row);self.path=QLineEdit();row.addWidget(self.path,1);choose=QPushButton('读取 COLVAR');choose.clicked.connect(self.choose);row.addWidget(choose)
        split=QSplitter();box.addWidget(split,1);scroll=QScrollArea();scroll.setWidgetResizable(True);settings_host=QWidget();form=QFormLayout(settings_host);scroll.setWidget(settings_host);split.addWidget(scroll);self.tabs=QTabWidget();split.addWidget(self.tabs);split.setSizes([420,680])
        self.cv=QComboBox();self.weight=QComboBox();form.addRow('集体变量列',self.cv);form.addRow('无量纲对数权重列',self.weight)
        plot=QWidget();plot_box=QVBoxLayout(plot);self.figure=Figure(tight_layout=True);self.canvas=FigureCanvasQTAgg(self.figure);self.axes=self.figure.add_subplot(111);self.axes.set_xlabel('CV');self.axes.set_ylabel('Free energy');plot_box.addWidget(NavigationToolbar2QT(self.canvas,self));plot_box.addWidget(self.canvas);self.tabs.addTab(plot,'自由能曲线');self.output=QPlainTextEdit();self.output.setReadOnly(True);self.tabs.addTab(self.output,'数值与条件')
        self.fields={}
        for key,label in [('cv_unit','CV 原始单位'),('time_unit','时间原始单位'),('lower','网格下限'),('upper','网格上限'),('bandwidth','高斯核带宽（CV 单位）'),('start','舍弃之前的时间（可空）'),('stop','区间终点（可空）')]:w=QLineEdit();self.fields[key]=w;form.addRow(label,w)
        self.units=QComboBox();self.units.addItems(['kJ/mol','kcal/mol','kBT']);self.temperature=QLineEdit('300');self.periodic=QCheckBox('CV 按所给区间周期连接');self.points=QSpinBox();self.points.setRange(41,2001);self.points.setValue(201);self.blocks=QSpinBox();self.blocks.setRange(2,20);self.blocks.setValue(5)
        for label,w in [('输出能量单位',self.units),('温度 / K（kBT 单位时不用）',self.temperature),('网格点数',self.points),('连续时间分块数',self.blocks)]:form.addRow(label,w)
        form.addRow(self.periodic);self.confirmed=QCheckBox('已核对 CV 测度、周期性和对数权重含义；原始偏置能不直接当作对数权重');box.addWidget(self.confirmed)
        row=QHBoxLayout();box.addLayout(row);self.run=QPushButton('计算自由能与分块误差');self.run.clicked.connect(self.calculate);row.addWidget(self.run);export=QPushButton('导出自由能、曲线与来源');export.clicked.connect(self.export);row.addWidget(export)
        for w in [self.path,self.temperature,*self.fields.values()]:w.textChanged.connect(self.invalidate)
        for w in [self.cv,self.weight,self.units]:w.currentIndexChanged.connect(self.invalidate)
        for w in [self.points,self.blocks]:w.valueChanged.connect(self.invalidate)
        self.periodic.toggled.connect(self.invalidate);self.confirmed.toggled.connect(self.invalidate)
        for widget in [self.path,self.temperature,*self.fields.values(),self.output]:widget.setAcceptDrops(False)
    def invalidate(self,*_):
        self.generation+=1
        if self.sender() is not self.confirmed and self.confirmed.isChecked():self.confirmed.setChecked(False)
        if self.result:
            self.output.setPlainText('来源或条件已改变，请重新计算。');self.axes.clear();self.canvas.draw_idle()
        self.result=None
    def choose(self):
        name,_=QFileDialog.getOpenFileName(self,'读取 COLVAR','','COLVAR (COLVAR* *.dat);;所有文件 (*)')
        if name:self.load(name)
    def load(self,path):
        try:
            data=read_colvar(path);self.path.setText(str(Path(path).resolve()));self.cv.clear();self.weight.clear();self.cv.addItems([name for name in data['fields'] if name!='time']);self.cv.setCurrentIndex(-1);self.weight.addItem('明确的无偏采样（等权）',None)
            for name in data['fields']:
                if name!='time':self.weight.addItem(name,name)
            self.weight.setCurrentIndex(-1);self.confirmed.setChecked(False);return True
        except (OSError,ValueError,UnicodeError) as exc:self.wb.notice(str(exc));return False
    def settings(self):
        if not self.confirmed.isChecked() or self.cv.currentIndex()<0 or self.weight.currentIndex()<0:raise ValueError('请明确选择 CV 和对数权重并完成核对')
        values={key:w.text().strip() for key,w in self.fields.items()};unit=self.units.currentText();temperature=float(self.temperature.text()) if unit!='kBT' else None
        if temperature is not None and not 1<=temperature<=5000:raise ValueError('温度须为 1–5000 K')
        kbt=1. if unit=='kBT' else .00831446261815324*temperature/(4.184 if unit=='kcal/mol' else 1)
        return dict(cv_field=self.cv.currentText(),weight_field=self.weight.currentData(),start=float(values['start']) if values['start'] else None,stop=float(values['stop']) if values['stop'] else None,cv_unit=values['cv_unit'],time_unit=values['time_unit'],lower=float(values['lower']),upper=float(values['upper']),bandwidth=float(values['bandwidth']),points=self.points.value(),blocks=self.blocks.value(),periodic=self.periodic.isChecked(),kbt=kbt,energy_unit=unit)
    def calculate(self):
        if not self.run.isEnabled():self.wb.notice('当前自由能分析尚未结束');return
        try:
            settings=self.settings();path=self.path.text();generation=self.generation;self.result=None;self.run.setEnabled(False)
            def work():
                try:return dict(value=from_colvar(path,**settings))
                except Exception as exc:return dict(error=str(exc))
            def ready(payload):
                self.run.setEnabled(True)
                if payload.get('error'):self.wb.notice(payload['error']);return
                if generation!=self.generation:self.wb.notice('计算期间条件已改变，请重新计算。');return
                r=payload['value']
                try:
                    if core.sha256(r['source'])!=r['source_sha256']:raise ValueError('来源文件已变化，请重新读取')
                    self.result=r;self.output.setPlainText(f"{r['samples']} 个采样点 · 权重有效样本数 {r['weight_effective_samples']:.6g}（未扣除时间相关性）\n网格密度积分 {r['grid_probability_mass']:.7g}\n能量单位 {r['settings']['energy_unit']} · CV 单位 {r['settings']['cv_unit']}\n分块误差需要另行核对块间独立性，不自动判定收敛。\n"+'\n'.join(r['warnings'])+'\n\n'+json.dumps(r,ensure_ascii=False,allow_nan=False,indent=2));self.plot_result(r)
                except (OSError,ValueError) as exc:self.wb.notice(str(exc))
            if self.wb.async_call(work,ready) is None:self.run.setEnabled(True)
        except (ValueError,TypeError) as exc:self.wb.notice(str(exc))
    def plot_result(self,r):
        import numpy as np
        x=np.asarray(r['grid']);y=np.asarray(r['free_energy']);se=np.asarray(r['block_standard_error'],dtype=float);self.axes.clear();self.axes.plot(x,y,label='Weighted KDE');valid=np.isfinite(y)&np.isfinite(se)
        lo,hi=r['sampled_cv_range'];unsupported=(np.asarray(r['local_weight_effective_samples'])<20)
        if not r['settings']['periodic']:unsupported|=(x<lo)|(x>hi)
        if unsupported.any():
            self.axes.lines[0].set_alpha(.25);self.axes.lines[0].set_linestyle('--');self.axes.lines[0].set_label('KDE tails / low local weight ESS');self.axes.plot(x,np.where(unsupported,np.nan,y),label='Sampled CV range; local weight ESS >= 20');valid&=~unsupported
        self.axes.fill_between(x,y-se,y+se,where=valid,alpha=.22,label='1 block SE (independence assumed)');self.axes.set_xlabel(r['cv_field']+' ['+r['settings']['cv_unit']+']');self.axes.set_ylabel('Free energy ['+r['settings']['energy_unit']+']');self.axes.legend(fontsize=8);self.axes.grid(alpha=.2);self.canvas.draw_idle();self.tabs.setCurrentIndex(0)
    def export(self,path=None):
        try:
            if self.result is None:raise ValueError('请先按当前条件计算自由能')
            r=copy.deepcopy(self.result);raw=Path(r['source']).read_bytes()
            import hashlib
            if hashlib.sha256(raw).hexdigest()!=r['source_sha256']:raise ValueError('来源 COLVAR 已变化，拒绝导出旧来源报告')
            if not path:
                parent=QFileDialog.getExistingDirectory(self,'选择自由能导出父目录')
                if not parent:return
                path=Path(parent)/('weighted-fes-'+uuid.uuid4().hex[:10])
            target=Path(path);target.mkdir(exist_ok=False);(target/'source.COLVAR').write_bytes(raw);r['source_snapshot']='source.COLVAR';(target/'fes.json').write_text(json.dumps(r,ensure_ascii=False,allow_nan=False,indent=2)+'\n')
            with (target/'fes.csv').open('x',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(['cv','free_energy','block_se_independence_assumed','local_weight_ess']);writer.writerows(zip(r['grid'],r['free_energy'],r['block_standard_error'],r['local_weight_effective_samples']))
            self.figure.savefig(target/'fes.png',dpi=180);self.figure.savefig(target/'fes.svg')
            return target
        except (OSError,ValueError) as exc:self.wb.notice(str(exc))
    def dragEnterEvent(self,event):
        urls=event.mimeData().urls()
        if len(urls)==1 and urls[0].isLocalFile():event.acceptProposedAction()
    def dropEvent(self,event):
        urls=event.mimeData().urls()
        if len(urls)==1 and urls[0].isLocalFile() and self.load(urls[0].toLocalFile()):event.acceptProposedAction()
