"""Native desktop pages for chemistry bookkeeping, analysis, history and editable reports."""
import json
import zipfile
from pathlib import Path
from PySide6.QtCore import Qt, QUrl, QTimer
from PySide6.QtGui import QTextDocument, QTextDocumentWriter
from PySide6.QtWidgets import (QWidget,QDialog,QVBoxLayout,QHBoxLayout,QFormLayout,QLineEdit,QPlainTextEdit,
    QPushButton,QComboBox,QSpinBox,QCheckBox,QFileDialog,QMessageBox,QTreeWidgetItem,QLabel,QTextBrowser,QAbstractItemView,QTableWidget,QTableWidgetItem,QHeaderView,QScrollArea)
from . import research, records, core


def pretty(value): return json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)


def action(layout,label,slot):
    b=QPushButton(label);b.clicked.connect(slot);layout.addWidget(b);return b


def chemistry_text(result):
    if 'equation' in result:
        lines=['配平结果',result['equation'],'元素及显式电荷守恒检查通过。']
        if 'material_balance' in result:
            data=result['material_balance'];lines+=['','限量试剂：'+', '.join(data['limiting_reactants']),'理论产物量']
            lines += [f'{name}: {value:.8g} mol' for name,value in data['theoretical_products_mol'].items()]
            lines += ['反应物剩余量']+[f'{name}: {value:.8g} mol' for name,value in data['remaining_mol'].items()]
        return '\n'.join(lines+['','理论量按完全转化计算，不表示反应一定发生或实验能够达到该产率。'])
    if 'result' in result:
        return f"{result['input']} {result['source_unit']} = {result['result']:.12g} {result['target_unit']}\n\n常数与定义来源：{result['source']}"
    if 'records' in result:
        return '\n\n'.join(f"{v['substance']}  {v['property']}\n{v['value']} {v['unit']}\n温度 {v['temperature_K']} K；压力 {v['pressure_Pa']} Pa\n来源：{v['source']}\n适用范围：{v['validity']}" for v in result['records'])+'\n\n数据来自用户提供文件，未作独立认证或范围外推。'
    return pretty(result)


def analysis_text(result):
    if 'summaries' in result:
        lines=['数据单位与可比性：'+result['units']]
        for v in result['summaries']:
            lines += ['',Path(v['source']).name,f"区间 {v['start']:.8g} 至 {v['end']:.8g}；样本数 {v['n']}",
                      f"均值 {v['mean']:.8g}；样本标准差 {v['sample_sd']:.8g}",
                      f"最小值 {v['min']:.8g}；最大值 {v['max']:.8g}",
                      '分块均值：'+', '.join(f'{n:.8g}' for n in v['block_means'])]
        for v in result['summaries']:
            d=v.get('diagnostics',{})
            if 'half_mean_difference' in d:lines += ['',Path(v['source']).name+'：前后半段均值差 '+format(d['half_mean_difference'],'.8g')]
            if 'statistical_inefficiency_estimate' in d:lines += ['相关性因子估计 '+format(d['statistical_inefficiency_estimate'],'.8g')+'；有效样本数估计 '+format(d['effective_sample_count_estimate'],'.8g')+'（假设平稳，可能低估长相关）']
        if 'independent_replicates' in result:
            v=result['independent_replicates'];lines+=['',f"独立重复数 {v['replicate_count']}；运行均值的平均 {v['mean_of_run_means']:.8g}",f"运行间标准差 {v['between_run_sd']:.8g}；运行均值标准误 {v['sem_of_run_means']:.8g}"]
        if 'independent_replicates' in result:
            ci=result['independent_replicates']['confidence_interval_95'];lines += [f'运行均值 95% t 区间 [{ci[0]:.8g}, {ci[1]:.8g}]（须满足独立、可比和运行均值正态假设）']
        return '\n'.join(lines+['','帧间波动不等于均值误差；独立性由用户确认，本结果不自动证明收敛。'])
    if 'rms_difference' in result:
        return f"相同网格点数：{result['points']}\n去除的常数偏移：{result['removed_offset']:.8g}\n均方根差：{result['rms_difference']:.8g}\n最大绝对差：{result['max_abs_difference']:.8g}\n\n单位：{result['units']}\n这仅是同网格自由能面的差异诊断，不证明采样收敛或重加权正确。"
    return pretty(result)


class ResearchPage(QWidget):
    def __init__(self,wb):
        super().__init__();self.wb=wb;layout=QVBoxLayout(self);form=QFormLayout();layout.addLayout(form)
        label=QLabel('反应配平与物料衡算只检查守恒和理论量，不预测反应可行性、速率或真实产率。');label.setWordWrap(True);layout.addWidget(label)
        self.equation=QLineEdit('Ca(OH)2 + HCl -> CaCl2 + H2O');form.addRow('反应式（物种之间使用空格 + 空格）',self.equation)
        action(layout,'配平并检查守恒',self.calculate)
        self.amount_table=QTableWidget(0,2)
        self.amount_table.setHorizontalHeaderLabels(['反应物','物质的量（mol）'])
        self.amount_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.amount_table.setMaximumHeight(150)
        layout.addWidget(self.amount_table)
        action(layout,'按表中用量计算理论产物',self.calculate_amounts)
        self.balanced_equation=None
        row=QHBoxLayout();self.value=QLineEdit('1');self.source=QComboBox();self.target=QComboBox()
        self.source.addItems(list(research.UNITS));self.target.addItems(list(research.UNITS));self.target.setCurrentText('Å')
        for item in (self.value,self.source,self.target):row.addWidget(item)
        action(row,'单位换算',self.convert);layout.addLayout(row)
        note=QLabel('hartree/entity 表示每个明确实体的能量；换算至每摩尔时需保持同一种实体。不能将不同组成体系总能量直接相减。');note.setWordWrap(True);layout.addWidget(note)
        row=QHBoxLayout();action(row,'导入有来源的物性 JSON',self.properties);action(row,'保存当前结果 JSON',self.save);layout.addLayout(row)
        self.output=QPlainTextEdit();self.output.setReadOnly(True);layout.addWidget(self.output,1);self.result=None

    def execute(self,function):
        try:
            self.result=function();self.output.setPlainText(chemistry_text(self.result))
        except (ValueError,KeyError,TypeError,OSError,OverflowError) as exc:
            self.result=None;self.output.setPlainText('未生成新结果，请核对输入。');self.wb.notice(str(exc))

    def calculate(self):
        def run():
            result=research.balance(self.equation.text())
            self.amount_table.setRowCount(len(result['reactants']))
            for row,name in enumerate(result['reactants']):
                item=QTableWidgetItem(name);item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                self.amount_table.setItem(row,0,item);self.amount_table.setItem(row,1,QTableWidgetItem(''))
            self.balanced_equation=self.equation.text()
            return result
        self.execute(run)

    def calculate_amounts(self):
        def run():
            if self.balanced_equation!=self.equation.text():raise ValueError('请先配平当前反应式，再填写各反应物用量')
            result=research.balance(self.equation.text())
            amounts={self.amount_table.item(i,0).text():float(self.amount_table.item(i,1).text()) for i in range(self.amount_table.rowCount())}
            result['material_balance']=research.material_balance(result,amounts)
            return result
        self.execute(run)

    def convert(self):
        self.execute(lambda:{'input':self.value.text(),'source_unit':self.source.currentText(),'target_unit':self.target.currentText(),
            'result':research.convert(self.value.text(),self.source.currentText(),self.target.currentText()),
            'source':'SI; Hartree: NIST CODATA 2022, https://physics.nist.gov/cuu/pdf/factors_2022.pdf'})

    def properties(self):
        path,_=QFileDialog.getOpenFileName(self,'选择物性数据 JSON','','JSON (*.json)')
        if path:self.execute(lambda:research.load_property_data(path))

    def save(self):
        if self.result is None:return
        path,_=QFileDialog.getSaveFileName(self,'保存计算记录','','JSON (*.json)')
        if path:
            if Path(path).exists():self.wb.notice('目标已存在，请另选名称');return
            core.atomic_json(path,self.result)


class AnalysisPage(QWidget):
    def __init__(self,wb):
        super().__init__();self.wb=wb;self.paths=[];self.result=None;layout=QVBoxLayout(self)
        text=QLabel('支持数值 CSV、XVG、COLVAR 与两列 FES。先声明单位，再选择分析区间；不自动判断采样已收敛。');text.setWordWrap(True);layout.addWidget(text)
        self.files=QPlainTextEdit();self.files.setReadOnly(True);self.files.setMaximumHeight(110);layout.addWidget(self.files)
        action(layout,'选择一个或多个数值文件',self.choose)
        form=QFormLayout();layout.addLayout(form)
        self.x=QSpinBox();self.y=QSpinBox();self.x.setRange(1,100);self.y.setRange(1,100);self.y.setValue(2)
        self.start=QLineEdit();self.end=QLineEdit();self.units=QLineEdit();self.units.setPlaceholderText('例如 x: ns; y: nm，按原文件填写')
        self.blocks=QSpinBox();self.blocks.setRange(2,1000);self.blocks.setValue(5)
        for label,widget in [('横坐标列（从1开始）',self.x),('纵坐标列（从1开始）',self.y),('区间起点（可空）',self.start),('区间终点（可空）',self.end),('数据单位与可比性说明',self.units),('分块数',self.blocks)]:form.addRow(label,widget)
        self.independent=QCheckBox('确认所选文件为方法与单位可比较的独立重复，而非同一轨迹切片');layout.addWidget(self.independent)
        row=QHBoxLayout();action(row,'统计并绘图',self.analyze);action(row,'比较两个一维自由能面',self.surfaces);action(row,'导出统计、数据与可编辑报告',self.export);layout.addLayout(row)
        extra=QHBoxLayout();action(extra,'MD 能量检查',self.md_diagnostics);action(extra,'对接构象比较',self.pose_comparison);action(extra,'一维重加权自由能',self.weighted_fes);layout.addLayout(extra)
        self.output=QPlainTextEdit();self.output.setReadOnly(True);layout.addWidget(self.output,1)

    def md_diagnostics(self):
        from .md_diagnostics_ui import MDDiagnosticsDialog
        if getattr(self,'md_dialog',None):self.md_dialog.close()
        self.md_dialog=MDDiagnosticsDialog(self.wb);self.md_dialog.show()

    def weighted_fes(self):
        from .weighted_fes_ui import WeightedFESDialog
        if getattr(self,'fes_dialog',None):self.fes_dialog.close()
        self.fes_dialog=WeightedFESDialog(self.wb);self.fes_dialog.show()

    def pose_comparison(self):
        from .docking_metrics_ui import PoseComparisonDialog
        if getattr(self,'pose_dialog',None):self.pose_dialog.close()
        self.pose_dialog=PoseComparisonDialog(self.wb);self.pose_dialog.show()

    def choose(self):
        paths,_=QFileDialog.getOpenFileNames(self,'选择数值结果','','数值文件 (*.csv *.xvg *.dat COLVAR* fes*);;所有文件 (*)')
        if paths:self.paths=list(dict.fromkeys(paths));self.files.setPlainText('\n'.join(self.paths))

    def data(self):
        if not self.paths:raise ValueError('请先选择数值文件')
        if not self.units.text().strip():raise ValueError('请明确原文件的单位及可比性')
        return [research.load_series(p) for p in self.paths]

    def analyze(self):
        self.result=None
        try:
            data=self.data();summaries=[];curves=[];x,y=self.x.value()-1,self.y.value()-1
            start=float(self.start.text()) if self.start.text().strip() else None;end=float(self.end.text()) if self.end.text().strip() else None
            for path,(fields,rows) in zip(self.paths,data):
                summary=research.summarize_series(rows,x,y,start,end,self.blocks.value());summary.update(source=str(Path(path).resolve()),source_sha256=core.sha256(path),x_field=fields[x],y_field=fields[y])
                summaries.append(summary);curves.append((path,[(r[x],r[y]) for r in rows if (start is None or r[x]>=start) and (end is None or r[x]<=end)]))
            self.result={'units':self.units.text(),'summaries':summaries,'analysis':{'xcol':x,'ycol':y,'start':start,'end':end,'blocks':self.blocks.value()}}
            if self.independent.isChecked():self.result['independent_replicates']=research.independent_replicates(summaries)
            self.output.setPlainText(analysis_text(self.result));self.plot(curves)
        except (OSError,ValueError,IndexError,OverflowError) as exc:self.wb.notice(str(exc))

    def plot(self,curves):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        dialog=QDialog(self);dialog.setWindowTitle('数值结果比较');dialog.resize(900,650);layout=QVBoxLayout(dialog)
        figure=Figure(tight_layout=True);canvas=FigureCanvasQTAgg(figure);layout.addWidget(canvas);axes=figure.add_subplot(111)
        for path,points in curves:axes.plot([p[0] for p in points],[p[1] for p in points],label=Path(path).name)
        axes.legend();axes.set_xlabel(self.result['summaries'][0]['x_field']);axes.set_ylabel(self.result['summaries'][0]['y_field']);axes.set_title(self.units.text());canvas.draw()
        def save():
            path,_=QFileDialog.getSaveFileName(dialog,'导出图像','','PNG (*.png);;PDF (*.pdf);;SVG (*.svg)')
            if path:figure.savefig(path,dpi=200)
        action(layout,'导出图像',save);dialog.exec()

    def surfaces(self):
        self.result=None
        try:
            data=self.data()
            if len(data)!=2:raise ValueError('请选择两个一维自由能面文件')
            x,y=self.x.value()-1,self.y.value()-1
            if x==y or any(min(x,y)<0 or max(x,y)>=len(rows[0]) for _,rows in data):raise ValueError('请选择有效且不同的网格与自由能列')
            surfaces=[[[r[x],r[y]] for r in rows] for _,rows in data]
            self.result=research.compare_surfaces(*surfaces);self.result['selected_columns']={'grid':x+1,'free_energy':y+1,'fields':[{'grid':fields[x],'free_energy':fields[y]} for fields,_ in data]};self.result.update(units=self.units.text(),sources=[{'path':p,'sha256':core.sha256(p)} for p in self.paths]);self.output.setPlainText(analysis_text(self.result))
            from .scientific_workflow import record_diagnostic
            bound=[]
            for path in self.paths:
                folder=Path(path).resolve().parent;run=folder/'run.json'
                if run.is_file():
                    value=json.loads(run.read_text())
                    if value.get('kind')=='plumed' and value.get('arguments',[])[:1]==['sum_hills']:
                        record_diagnostic(folder,self.result,self.paths);bound.append(str(folder))
            self.result['persisted_diagnostic_runs']=bound
            self.output.setPlainText(analysis_text(self.result))
        except (OSError,ValueError) as exc:self.wb.notice(str(exc))

    def export(self):
        if self.result is None:return
        target=QFileDialog.getExistingDirectory(self,'选择导出父目录')
        if not target:return
        try:
            import csv,uuid
            evidence=self.result.get('summaries',self.result.get('sources',[]))
            for entry in evidence:
                source=entry.get('source',entry.get('path'))
                if not source or core.sha256(source)!=entry.get('source_sha256',entry.get('sha256')):
                    raise ValueError('分析后源文件已变化，请重新计算后导出')
            folder=Path(target)/('analysis_export_'+uuid.uuid4().hex[:12]);folder.mkdir(exist_ok=False)
            core.atomic_json(folder/'summary.json',self.result)
            for i,path in enumerate(self.paths):
                fields,rows=research.load_series(path)
                with (folder/('source_'+str(i+1)+'.csv')).open('w',newline='') as stream:
                    writer=csv.writer(stream);writer.writerow(fields);writer.writerows(rows)
            export_analysis_report(self.result,folder)
            self.wb.status.setText('已导出统计、数据、图像和可编辑报告：'+str(folder))
        except (OSError,ValueError) as exc:self.wb.notice(str(exc))


class NativeReportDialog(QDialog):
    def __init__(self,project,parent=None):
        super().__init__(parent);self.setWindowTitle('可编辑运行事实报告');self.resize(1000,720)
        self.records,_=records.discover(Path(project)/'workbench_runs')
        self.content=records.report_html(self.records)
        layout=QVBoxLayout(self);self.browser=QTextBrowser();self.browser.setHtml(self.content);layout.addWidget(self.browser)
        action(layout,'导出 HTML 或可编辑 ODT',self.export)

    def export(self):
        path,_=QFileDialog.getSaveFileName(self,'导出运行报告','','ODT (*.odt);;HTML (*.html)')
        if path:
            try:export_report(self.records,path)
            except (OSError,ValueError) as exc:QMessageBox.warning(self,'导出失败',str(exc))


def export_report(values,path):
    path=Path(path)
    if path.exists():raise ValueError('目标已存在，请另选名称')
    content=records.report_html(values)
    if path.suffix.lower()=='.html':path.write_text(content,encoding='utf-8')
    elif path.suffix.lower()=='.odt':
        document=QTextDocument();document.setHtml(content)
        writer=QTextDocumentWriter(str(path),b'ODF')
        if not writer.write(document):raise ValueError('ODT 写入失败')
    else:raise ValueError('请选择 .html 或 .odt')


def show_report_export(project,parent=None):
    dialog=NativeReportDialog(project,parent);dialog.show();return dialog


def install(wb):
    wb.chemistry=ResearchPage(wb);wb.statistics=AnalysisPage(wb)
    for key,page in [('chemistry',wb.chemistry),('statistics',wb.statistics)]:
        scroll=QScrollArea();scroll.setWidgetResizable(True);page.setMinimumHeight(600);scroll.setWidget(page);wb.add_page(key,scroll)
    group=QTreeWidgetItem(['研究工具']);group.setFlags(Qt.ItemIsEnabled);wb.navigation.addTopLevelItem(group)
    for label,key in [('反应配平与单位','chemistry'),('统计与重复比较','statistics')]:
        item=QTreeWidgetItem([label]);item.setData(0,Qt.UserRole,key);group.addChild(item);wb.nav_items[key]=item
    group.setExpanded(True)
    tasks=wb.stack.widget(wb.pages['tasks']);layout=tasks.layout()
    wb.history_filter=QLineEdit();wb.history_filter.setPlaceholderText('按任务、类型、状态或路径筛选');layout.insertWidget(1,wb.history_filter)
    wb.task_table.setSelectionMode(QAbstractItemView.ExtendedSelection)
    row=QHBoxLayout();layout.addLayout(row)
    action(row,'刷新当前项目历史',lambda:reload_history(wb))
    action(row,'比较两个选中运行',lambda:compare_selected(wb))
    action(row,'导出所选运行包',lambda:export_selected(wb))
    action(row,'导入运行包',lambda:import_selected(wb))
    action(row,'导出当前项目包',lambda:export_project_selected(wb))
    action(row,'导出运行报告',lambda:report_selected(wb))
    recovery_row=QHBoxLayout();layout.addLayout(recovery_row)
    action(recovery_row,'核对所选进程状态',lambda:reconcile_selected(wb))
    action(recovery_row,'准备检查点恢复包',lambda:prepare_recovery_selected(wb))
    action(recovery_row,'执行所选准备任务',lambda:start_selected(wb))
    review_row=QHBoxLayout();layout.addLayout(review_row)
    action(review_row,'查看重建与审核证据',lambda:workflow_selected(wb,False))
    action(review_row,'记录人工科研审核',lambda:workflow_selected(wb,True))
    action(review_row,'检查项目外部依赖',lambda:dependencies_selected(wb))
    from .capabilities import show_matrix
    action(review_row,'功能与验证矩阵',lambda:show_matrix(wb))
    wb.history_filter.textChanged.connect(wb.refresh_tasks)
    wb.history_timer=QTimer(wb);wb.history_timer.setSingleShot(True);wb.history_timer.setInterval(400)
    wb.history_timer.timeout.connect(lambda:reload_history(wb))
    wb.window.project_path_input.textChanged.connect(lambda:wb.history_timer.start())
    wb.research_language_timer=QTimer(wb)
    def headers():
        english=getattr(getattr(wb.window,'presentation',None),'language','zh_CN')=='en'
        wb.chemistry.amount_table.setHorizontalHeaderLabels(['Reactant','Amount (mol)'] if english else ['反应物','物质的量（mol）'])
    wb.research_language_timer.timeout.connect(headers);wb.research_language_timer.start(400)
    QTimer.singleShot(0,lambda:reload_history(wb))


def selected(wb):
    return [wb.visible_records[i.row()] for i in wb.task_table.selectionModel().selectedRows() if i.row()<len(wb.visible_records)]


def reload_history(wb):
    if wb.controller.busy():return
    project=wb.window.project_path_input.text().strip()
    if not project:return
    found,errors=records.discover(Path(project)/'workbench_runs')
    # History follows the current project; no stale rows from a different project.
    wb.controller.records=found;wb.refresh_tasks()
    if errors:wb.status.setText('历史记录有 '+str(len(errors))+' 项无法读取；原文件未修改。')


def compare_selected(wb):
    items=selected(wb)
    if len(items)!=2:wb.notice('请按 Ctrl 选择两个运行');return
    wb.show_text('运行差异',pretty(records.compare(*items)))


def export_selected(wb):
    items=selected(wb)
    if len(items)!=1:wb.notice('请选择一个运行');return
    path,_=QFileDialog.getSaveFileName(wb.window,'导出运行包','','ZIP (*.zip)')
    if path:
        try:
            large=QMessageBox.question(wb.window,'轨迹等大文件','是否纳入超过 25 MiB 的文件？整个包仍限制为 2 GiB，排除项会列入清单。',QMessageBox.Yes|QMessageBox.No,QMessageBox.No)==QMessageBox.Yes
            manifest=records.portable_package(items[0],path,include_large=large)
            wb.show_text('运行包清单',pretty(manifest))
        except (OSError,ValueError) as exc:wb.notice(str(exc))


def report_selected(wb):
    values=selected(wb) or wb.visible_records
    if not values:wb.notice('当前没有运行记录');return
    path,_=QFileDialog.getSaveFileName(wb.window,'导出运行报告','','ODT (*.odt);;HTML (*.html)')
    if path:
        try:export_report(values,path);wb.status.setText('已导出：'+path)
        except (OSError,ValueError) as exc:wb.notice(str(exc))


def import_selected(wb):
    if wb.controller.busy() or wb.window.runner.is_running():wb.notice('请等待当前计算完成后再导入');return
    path,_=QFileDialog.getOpenFileName(wb.window,'选择运行数据包','','ZIP (*.zip)')
    if not path:return
    try:
        target=records.import_package(path,wb.output_parent())
        reload_history(wb)
        wb.status.setText('已导入用于查看，未执行任何计算：'+str(target))
    except (OSError,ValueError,KeyError,TypeError,zipfile.BadZipFile) as exc:wb.notice(str(exc))


def reconcile_selected(wb):
    from .recovery import reconcile
    items=selected(wb)
    if len(items)!=1:wb.notice('请选择一个运行');return
    wb.show_text('进程身份核对（仅观察）',pretty(reconcile(items[0])))


def prepare_recovery_selected(wb):
    from .recovery import prepare_continuation
    items=selected(wb)
    if len(items)!=1:wb.notice('请选择一个具有检查点记录的运行');return
    try:
        new=prepare_continuation(items[0],wb.output_parent())
        reload_history(wb)
        wb.status.setText('已准备检查点恢复包；检查后选择该包并点击“执行所选准备任务”：'+new['directory'])
    except (OSError,ValueError,KeyError) as exc:wb.notice(str(exc))


def start_selected(wb):
    items=selected(wb)
    if len(items)!=1:wb.notice('请选择一个准备任务');return
    try:
        wb.start(items[0])
    except (OSError,ValueError) as exc:wb.notice(str(exc))


def export_project_selected(wb):
    if wb.controller.busy() or wb.window.runner.is_running():wb.notice('请等待任务停止后再打包项目');return
    project=wb.window.project_path_input.text().strip()
    if not project:wb.notice('请先设置当前项目');return
    path,_=QFileDialog.getSaveFileName(wb.window,'导出当前项目','','ZIP (*.zip)')
    if not path:return
    large=QMessageBox.question(wb.window,'轨迹等大文件','是否纳入超过 25 MiB 的文件？整个包限制为 2 GiB，排除项会列入清单。',QMessageBox.Yes|QMessageBox.No,QMessageBox.No)==QMessageBox.Yes
    try:
        manifest=records.portable_project(project,path,include_large=large)
        wb.show_text('项目包清单',pretty(manifest))
    except (OSError,ValueError) as exc:wb.notice(str(exc))


def export_analysis_report(result,folder):
    """One report service for factual analysis text, images and source hashes."""
    import html
    folder=Path(folder);figure_path=None
    summaries=result.get('summaries',[])
    if summaries:
        from matplotlib.figure import Figure
        figure=Figure(figsize=(9,5),tight_layout=True);axes=figure.add_subplot(111)
        analysis=result['analysis'];x,y=analysis['xcol'],analysis['ycol']
        for summary in summaries:
            source=summary['source']
            if core.sha256(source)!=summary['source_sha256']:raise ValueError('分析源文件已改变，请重新分析')
            _,rows=research.load_series(source)
            points=[v for v in rows if summary['start']<=v[x]<=summary['end']]
            axes.plot([v[x] for v in points],[v[y] for v in points],label=Path(source).name)
        axes.set_xlabel(summaries[0]['x_field']);axes.set_ylabel(summaries[0]['y_field']);axes.legend()
        figure_path=folder/'comparison.png';figure.savefig(figure_path,dpi=160)
    text=html.escape(analysis_text(result)).replace('\n','<br>')
    content='<!doctype html><meta charset="utf-8"><h1>CZY MolCpmpass 科研分析报告</h1><p>'+text+'</p>'
    if figure_path:content+='<h2>所选区间数值曲线</h2><img width="720" src="comparison.png">'
    content+='<h2>输入与分析证据</h2><p>方法、原文件 SHA256、单位、区间、分块及假设见同目录 summary.json；CSV 保留原始数值。</p>'
    content+='<p>本报告描述数值结果及所列假设，不自动认证科研有效性。均值误差和置信区间只在注明的独立性及分布假设下解释。</p>'
    html_path=folder/'analysis_report.html';odt_path=folder/'analysis_report.odt'
    if html_path.exists() or odt_path.exists():raise ValueError('报告已存在，拒绝覆盖')
    html_path.write_text(content,encoding='utf-8')
    document=QTextDocument();document.setBaseUrl(QUrl.fromLocalFile(str(folder)+'/'));document.setHtml(content)
    if not QTextDocumentWriter(str(odt_path),b'ODF').write(document):raise ValueError('分析 ODT 写入失败')
    return {'html':str(html_path),'odt':str(odt_path),'figure':str(figure_path) if figure_path else None}


def workflow_selected(wb,review=False):
    items=selected(wb)
    if len(items)!=1:wb.notice('请选择一个运行');return
    from .scientific_workflow import state,human_review
    directory=items[0]['directory']
    try:
        current=state(directory)
        if not review:wb.show_text('重建、诊断与人工审核',pretty(current));return
        from PySide6.QtWidgets import QFormLayout,QDialogButtonBox
        dialog=QDialog(wb.window);dialog.setWindowTitle('记录人工科研审核');layout=QVBoxLayout(dialog)
        note=QLabel('请核查原始输入、方法、自由能重建和诊断证据，再填写判断。此记录只适用于填写的范围；证据改变后自动失效。审核者身份为本地自行声明。');note.setWordWrap(True);layout.addWidget(note)
        form=QFormLayout();layout.addLayout(form)
        reviewer=QLineEdit();scope=QLineEdit();reason=QPlainTextEdit();decision=QComboBox();decision.addItem('接受本次所述范围','accept');decision.addItem('不接受本次所述范围','reject')
        for label,widget in [('审核者',reviewer),('审核范围',scope),('依据与局限',reason),('判断',decision)]:form.addRow(label,widget)
        confirm=QCheckBox('我已人工核查本次证据，并对上述范围作出判断');layout.addWidget(confirm)
        buttons=QDialogButtonBox(QDialogButtonBox.Save|QDialogButtonBox.Cancel);layout.addWidget(buttons);buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject)
        if dialog.exec()==QDialog.Accepted:
            human_review(directory,reviewer.text(),decision.currentData(),scope.text(),reason.toPlainText(),confirm.isChecked());reload_history(wb)
            wb.show_text('已保存审核记录',pretty(state(directory)))
    except (OSError,ValueError,KeyError) as exc:wb.notice(str(exc))


def dependencies_selected(wb):
    try:
        from .dependencies import current,resolve,refresh_baseline
        project=wb.window.project_path_input.text().strip()
        if not project:raise ValueError('请先选择项目')
        manifest,mappings,result=current(project)
        dialog=QDialog(wb.window);dialog.setWindowTitle('项目依赖与路径核验');dialog.resize(1000,650);layout=QVBoxLayout(dialog)
        view=QPlainTextEdit();view.setReadOnly(True);view.setPlainText(pretty(result));layout.addWidget(view)
        choose=QComboBox()
        for item in manifest['dependencies']:choose.addItem(item['kind']+' · '+item['original_path'],item['id'])
        layout.addWidget(choose)
        def remap():
            path,_=QFileDialog.getOpenFileName(dialog,'为所选依赖指定本地文件')
            if path:
                try:view.setPlainText(pretty(resolve(project,manifest,choose.currentData(),path)))
                except (OSError,ValueError) as exc:wb.notice(str(exc))
        action(layout,'指定所选依赖的本地文件',remap)
        def refresh():
            if QMessageBox.question(dialog,'更新依赖基线','按当前配置和文件建立新的哈希基线？旧基线将保留为修订副本。此操作不证明新文件与原方法等价。',QMessageBox.Yes|QMessageBox.No,QMessageBox.No)!=QMessageBox.Yes:return
            try:refresh_baseline(project);wb.status.setText('已保留旧副本并更新依赖基线，请重新打开核验窗口');dialog.accept()
            except (OSError,ValueError) as exc:wb.notice(str(exc))
        action(layout,'按当前配置重建依赖基线',refresh)
        def export():
            path,_=QFileDialog.getSaveFileName(dialog,'导出依赖清单','','JSON (*.json)')
            if path:
                try:core.atomic_json(path,dict(manifest,check=current(project)[2]))
                except (OSError,ValueError) as exc:wb.notice(str(exc))
        action(layout,'导出依赖清单',export);dialog.exec()
    except (OSError,ValueError,KeyError) as exc:wb.notice(str(exc))
