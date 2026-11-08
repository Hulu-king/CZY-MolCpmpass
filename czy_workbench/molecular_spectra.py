"""Inspectable vertical absorption spectra and relaxed coordinate scan results."""
import math,csv,json
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,QDoubleSpinBox,
    QPushButton,QSpinBox,QTableWidget,QTableWidgetItem,QHeaderView,QFileDialog)

def absorption_curve(states,width_ev=.2,axis='eV',points=1800):
    import numpy as np
    if not states or not math.isfinite(width_ev) or not .001<=width_ev<=3 or axis not in {'eV','nm'}:raise ValueError('吸收谱参数无效')
    energies=np.array([r['energy_ev'] for r in states]);strengths=np.array([r['oscillator_strength_length'] for r in states])
    if not np.isfinite(energies).all() or not np.isfinite(strengths).all() or min(energies)<=0 or min(strengths)<0:raise ValueError('激发能或振子强度无效')
    low=max(.001,float(energies.min())-4*width_ev);high=float(energies.max())+4*width_ev;sigma=width_ev/(2*math.sqrt(2*math.log(2)))
    x=np.linspace(low,high,points) if axis=='eV' else np.linspace(1239.8419843320026/high,1239.8419843320026/low,points)
    ev=x if axis=='eV' else 1239.8419843320026/x
    y=(strengths[:,None]*np.exp(-.5*((ev[None,:]-energies[:,None])/sigma)**2)/(sigma*math.sqrt(2*math.pi))).sum(axis=0)
    if axis=='nm':y*=1239.8419843320026/x**2
    return x,y

class ScientificPlotDialog(QDialog):
    def __init__(self,parent,title):
        super().__init__(parent);self.setWindowTitle(title);self.resize(900,720);self.box=QVBoxLayout(self)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg,NavigationToolbar2QT
        from matplotlib.figure import Figure
        self.figure=Figure();self.canvas=FigureCanvasQTAgg(self.figure);self.axes=self.figure.add_subplot(111)
        self.box.addWidget(NavigationToolbar2QT(self.canvas,self));self.box.addWidget(self.canvas,1)
        self.table=QTableWidget();self.table.setEditTriggers(QTableWidget.NoEditTriggers);self.table.setSelectionBehavior(QTableWidget.SelectRows);self.box.addWidget(self.table)
        self.note=QLabel();self.note.setWordWrap(True);self.box.addWidget(self.note)

    def rows(self,headers,rows):
        self.table.setColumnCount(len(headers));self.table.setRowCount(len(rows));self.table.setHorizontalHeaderLabels(headers)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        for column,header in enumerate(headers):self.table.horizontalHeaderItem(column).setToolTip(header)
        for i,row in enumerate(rows):
            for j,value in enumerate(row):
                item=QTableWidgetItem(str(value));item.setToolTip(str(value));self.table.setItem(i,j,item)

class SpectrumDialog(ScientificPlotDialog):
    def __init__(self,workspace,result):
        super().__init__(workspace,'垂直吸收谱');self.workspace=workspace;self.result=result;self.states=result['excited_states']['states'];row=QHBoxLayout();self.box.insertLayout(0,row)
        self.axis=QComboBox();self.axis.addItems(['eV','nm']);row.addWidget(QLabel('横轴'));row.addWidget(self.axis)
        self.width=QDoubleSpinBox();self.width.setDecimals(3);self.width.setRange(.001,3);self.width.setValue(.2);row.addWidget(QLabel('高斯展宽 FWHM / eV'));row.addWidget(self.width)
        self.export=QPushButton('导出谱线 CSV');self.export.clicked.connect(self.export_data);row.addWidget(self.export)
        self.nto_button=QPushButton('查看自然跃迁轨道');self.nto_button.setEnabled(bool(result['excited_states'].get('nto')));self.nto_button.clicked.connect(self.show_nto);row.addWidget(self.nto_button)
        self.rows(['态','激发能 / eV','波长 / nm','振子强度','自旋'],[[r['state'],f"{r['energy_ev']:.7f}",f"{r['wavelength_nm']:.3f}",f"{r['oscillator_strength_length']:.8f}",r['spin']] for r in self.states])
        self.note.setText('垂直线性响应结果。高斯展宽按单位面积定义，有限横轴可能截去尾部；波长轴包含变量变换的 Jacobian。展宽用于观察，不代表实验线宽或绝对摩尔消光系数。')
        self.axis.currentTextChanged.connect(self.draw);self.width.valueChanged.connect(self.draw);self.draw()

    def show_nto(self):
        try:
            from .molecular_nto import NTODialog
            self.nto_dialog=NTODialog(self.workspace,self.result);self.nto_dialog.show()
        except (ValueError,OSError,KeyError) as exc:self.workspace.wb.notice(str(exc))

    def draw(self,*_):
        self.x,self.y=absorption_curve(self.states,self.width.value(),self.axis.currentText());self.axes.clear();self.axes.plot(self.x,self.y)
        self.axes.set_xlabel(self.axis.currentText());self.axes.set_ylabel('Oscillator-strength density / '+self.axis.currentText()+'⁻¹');self.figure.tight_layout();self.canvas.draw_idle()

    def export_data(self):
        name,_=QFileDialog.getSaveFileName(self,'导出谱线','','CSV (*.csv)')
        if not name:return
        try:
            with open(name,'x',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(['axis_'+self.axis.currentText(),'oscillator_strength_density','gaussian_FWHM_eV']);writer.writerows((x,y,self.width.value()) for x,y in zip(self.x,self.y))
        except OSError as exc:self.workspace.wb.notice(str(exc))

class ScanResultsDialog(ScientificPlotDialog):
    def __init__(self,workspace,result):
        from .electronic_paths import validate_scan_report
        from .electronic_options import normalize_scan,scan_axes,scan_schedule
        validate_scan_report(result)
        super().__init__(workspace,'约束势能扫描结果')
        self.workspace=workspace;self.result=result;self.points=result['scan']['points']
        normalized=normalize_scan(result['calculation']['scan'],len(result['atoms']))
        self.coordinates=scan_axes(normalized);self.schedule=scan_schedule(normalized)
        self.plotting=False;self.colorbar=None;self.mesh=None
        self.titles=[axis['kind']+' '+'—'.join(str(i+1) for i in axis['atom_indices'])+' / '+('Å' if axis['kind']=='B' else '°') for axis in self.coordinates]
        def values(point):return point.get('axis_values',[point['target']])
        self.rows(['点']+self.titles+['能量 / hartree','相对能量 / kJ·mol⁻¹','收敛'],
                  [[point['point'],*values(point),point.get('energy_hartree'),point.get('relative_energy_kj_mol'),point['converged']] for point in self.points])
        self.table.horizontalHeader().setSectionResizeMode(0,QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(self.table.columnCount()-1,QHeaderView.ResizeToContents)
        controls=QHBoxLayout();self.box.insertLayout(0,controls)
        self.axis_x=QComboBox();self.axis_y=QComboBox()
        for combo in (self.axis_x,self.axis_y):combo.addItems(self.titles);combo.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self.axis_y.setCurrentIndex(min(1,len(self.coordinates)-1))
        controls.addWidget(QLabel('横轴'));controls.addWidget(self.axis_x)
        self.y_label=QLabel('纵轴');controls.addWidget(self.y_label);controls.addWidget(self.axis_y)
        self.slice_index=QSpinBox();self.slice_index.setRange(1,2);self.slice_label=QLabel('切片序号')
        controls.addWidget(self.slice_label);controls.addWidget(self.slice_index)
        self.slice_value=QLabel();controls.addWidget(self.slice_value,1)
        for widget in (self.axis_y,self.y_label):widget.setVisible(len(self.coordinates)>1)
        for widget in (self.slice_index,self.slice_label,self.slice_value):widget.setVisible(len(self.coordinates)>2)
        actions=QHBoxLayout();self.box.addLayout(actions)
        self.adopt_button=QPushButton('载入选中扫描结构');self.adopt_button.clicked.connect(lambda:workspace.adopt_scan_point(result,self.table.currentRow()));actions.addWidget(self.adopt_button)
        self.export_button=QPushButton('导出扫描 CSV');self.export_button.clicked.connect(self.export_data);actions.addWidget(self.export_button)
        self.axis_x.currentIndexChanged.connect(self.refresh_plot);self.axis_y.currentIndexChanged.connect(self.refresh_plot)
        self.slice_index.valueChanged.connect(self.refresh_plot);self.table.itemSelectionChanged.connect(self.refresh_plot)
        self.note.setText('各点是在所列坐标约束下收敛。多维图显示已计算网格，空白表示没有收敛结果；三维网格可更换切片。结果不会自动替换分子，可选点载入或另存；网格不是反应路径、过渡态或自由能认证。')
        self.table.selectRow(0);self.refresh_plot()

    def refresh_plot(self,*_):
        if self.plotting:return
        self.plotting=True
        try:
            if self.colorbar is not None:self.colorbar.remove();self.colorbar=None
            self.axes.clear();self.mesh=None
            selected=self.table.currentRow();valid=[point for point in self.points if point.get('converged')]
            self.adopt_button.setEnabled(0<=selected<len(self.points) and self.points[selected].get('converged',False))
            if len(self.coordinates)==1:
                self.axes.plot([point.get('axis_values',[point['target']])[0] for point in valid],
                               [point['relative_energy_kj_mol'] for point in valid],'o-')
                self.axes.set_xlabel(self.titles[0]);self.axes.set_ylabel('Relative energy / kJ mol⁻¹')
            else:
                import numpy as np
                x=self.axis_x.currentIndex();y=self.axis_y.currentIndex()
                if x==y:
                    y=next(i for i in range(len(self.coordinates)) if i!=x);self.axis_y.setCurrentIndex(y)
                remaining=[i for i in range(len(self.coordinates)) if i not in (x,y)]
                self.remaining_axis=remaining[0] if remaining else None
                if remaining:
                    other=remaining[0];self.slice_index.setRange(1,self.coordinates[other]['points']);slice_index=self.slice_index.value()-1
                    value=next(node['axis_values'][other] for node in self.schedule if node['grid_indices'][other]==slice_index)
                    self.slice_value.setText(self.titles[other]+f' = {value:.8g}')
                values=[]
                for axis in (x,y):
                    values.append([next(node['axis_values'][axis] for node in self.schedule if node['grid_indices'][axis]==i) for i in range(self.coordinates[axis]['points'])])
                grid=np.full((len(values[1]),len(values[0])),np.nan)
                displayed=[]
                for point in valid:
                    if remaining and point['grid_indices'][remaining[0]]!=slice_index:continue
                    grid[point['grid_indices'][y],point['grid_indices'][x]]=point['relative_energy_kj_mol']
                    displayed.append(point)
                maximum=max(point['relative_energy_kj_mol'] for point in valid)
                self.mesh=self.axes.pcolormesh(values[0],values[1],grid,shading='nearest',vmin=0.,vmax=maximum if maximum>0 else 1e-12)
                self.colorbar=self.figure.colorbar(self.mesh,ax=self.axes,label='Relative energy / kJ mol⁻¹')
                self.axes.scatter([point['axis_values'][x] for point in displayed],[point['axis_values'][y] for point in displayed],s=10,c='black',clip_on=False)
                self.axes.set_xlim(values[0][0],values[0][-1]);self.axes.set_ylim(values[1][0],values[1][-1])
                self.axes.set_xlabel(self.titles[x]);self.axes.set_ylabel(self.titles[y])
                if 0<=selected<len(self.points):
                    point=self.points[selected]
                    if point.get('converged') and (not remaining or point['grid_indices'][remaining[0]]==slice_index):
                        self.axes.plot(point['axis_values'][x],point['axis_values'][y],'ro',markerfacecolor='none')
            self.figure.tight_layout();self.canvas.draw_idle()
        finally:self.plotting=False

    def export_data(self):
        from pathlib import Path
        from . import core
        name,_=QFileDialog.getSaveFileName(self,'导出扫描数据','','CSV (*.csv)')
        if not name:return
        try:
            proof=self.result.get('source_proof',{});source=Path(proof.get('snapshot_path',self.result['source']))
            digest=proof.get('sha256',self.result.get('source_sha256'))
            if not digest or core.sha256(source)!=digest:raise ValueError('扫描来源数据已变化')
            path=Path(name);receipt=Path(name+'.source.json')
            if path.exists() or receipt.exists():raise ValueError('目标已存在，请选择新名称')
            with path.open('x',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(['point']+['axis_'+str(i+1)+'_'+('angstrom' if axis['kind']=='B' else 'degree') for i,axis in enumerate(self.coordinates)]+['energy_hartree','relative_energy_kj_mol','converged'])
                writer.writerows([point['point'],*point.get('axis_values',[point['target']]),point.get('energy_hartree'),point.get('relative_energy_kj_mol'),point['converged']] for point in self.points)
            with receipt.open('x') as stream:
                json.dump(dict(source=str(source),source_sha256=digest,csv_sha256=core.sha256(path),
                               definition=self.result['scan']['definition'],calculation=self.result['calculation'],
                               complete=self.result['scan']['complete'],atom_ids=self.result['atom_ids']),stream,ensure_ascii=False,allow_nan=False,indent=2)
        except (OSError,ValueError) as error:self.workspace.wb.notice(str(error))

class NEBResultsDialog(ScientificPlotDialog):
    def __init__(self,workspace,result):
        super().__init__(workspace,'NEB 路径');self.workspace=workspace;self.result=result;report=result['path'];self.frames=report['frames']
        self.rows(['图像','能量 / hartree','相对起点 / kJ·mol⁻¹','完整力 / eV·Å⁻¹','⟨S²⟩'],[[f['image'],f['energy_hartree'],f['relative_energy_kj_mol'],f['physical_max_force_ev_per_angstrom'],f['spin_square']] for f in self.frames])
        self.axes.plot([f['image'] for f in self.frames],[f['relative_energy_kj_mol'] for f in self.frames],'o-');self.axes.set_xlabel('Image');self.axes.set_ylabel('Energy relative to start / kJ mol⁻¹');self.figure.tight_layout();self.canvas.draw_idle()
        button=QPushButton('导出选中图像 XYZ');button.clicked.connect(self.export_image);self.box.addWidget(button)
        self.note.setText(f"投影力收敛：{report['converged']}；端点完整力通过：{report['endpoint_minima_verified']}（仍不代表 Hessian 极小值检查）。最高图像需另做频率和 IRC，才能核对过渡态与两端连接；当前曲线不是活化自由能。导出后须核对成键变化再继续建模。")

    def export_image(self):
        from pathlib import Path
        import json
        i=self.table.currentRow()
        if not 0<=i<len(self.frames):self.workspace.wb.notice('请选择一个路径图像');return
        name,_=QFileDialog.getSaveFileName(self,'导出路径图像','','XYZ (*.xyz)')
        if not name:return
        try:
            frame=self.frames[i];atoms=frame['atoms'];path=Path(name);receipt=Path(name+'.source.json')
            if path.exists() or receipt.exists():raise ValueError('目标已存在，请选择新名称')
            with path.open('x') as stream:stream.write(str(len(atoms))+'\nNEB image '+str(i)+'; angstrom; review connectivity\n'+'\n'.join(a['element']+' '+' '.join(f'{a[k]:.12f}' for k in ('x','y','z')) for a in atoms)+'\n')
            with receipt.open('x') as stream:json.dump(dict(source=self.result['source'],image=i,atom_ids=frame['atom_ids'],energy_hartree=frame['energy_hartree'],neb_converged=self.result['path']['converged'],calculation=self.result['calculation']),stream,ensure_ascii=False,indent=2)
        except (OSError,ValueError) as exc:self.workspace.wb.notice(str(exc))
