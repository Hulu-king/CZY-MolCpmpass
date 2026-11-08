"""One reusable report export dialog for AIDD and the original Gromacs View."""
from __future__ import annotations
import importlib.util
import json
import os
from pathlib import Path
import secrets
import subprocess
import sys
from datetime import datetime
# Legacy AIDD loads this authoritative file by path rather than as a package.
import sys
_shared_root=str(Path(__file__).resolve().parents[2])
if _shared_root not in sys.path:sys.path.insert(0,_shared_root)

from PySide6.QtCore import QProcess, QSettings, QTimer, QUrl, Qt
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (QCheckBox,QDialog,QFileDialog,QFormLayout,QHBoxLayout,
    QLabel,QLineEdit,QMessageBox,QPlainTextEdit,QPushButton,QSplitter,QTableWidget,
    QTableWidgetItem,QVBoxLayout,QWidget,QHeaderView,QDialogButtonBox)


def service():return Path(__file__).resolve().parents[1]/'services/result_report.py'


def report_python():
    override=os.environ.get('CZY_REPORT_PYTHON','')
    return override or str(Path(__file__).resolve().parents[2]/'runtime/preparation-env/bin/python')


def initial_root(workspace):
    root=Path(workspace or Path.cwd()).expanduser().resolve()
    for candidate in (root,root.parent):
        if (candidate/'report_spec.json').is_file() or (candidate/'00_Operation_Record/gallery_cards.json').is_file():return candidate
    return root


class ResultReportDialog(QDialog):
    def __init__(self,workspace=None,parent=None):
        from czy_science.interfaces import require_shared
        require_shared()
        super().__init__(parent);self.setWindowTitle('计算结果报告 · 学术版 / 演示版');self.resize(1120,900)
        self.process=None;self.spec=None;self.buffer=b'';self.last_result=None;self.pending=None
        self.file_protection={};self._updating=False
        loader=importlib.util.spec_from_file_location('czy_report_policy',service());self.policy=importlib.util.module_from_spec(loader);loader.loader.exec_module(self.policy)
        layout=QVBoxLayout(self);form=QFormLayout();layout.addLayout(form)
        self.root=QLineEdit(str(initial_root(workspace)));self.destination=QLineEdit()
        self.python=QLineEdit(report_python())
        for label,field,directory in [('结果目录',self.root,True),('报告输出新目录',self.destination,True),('报告运行 Python',self.python,False)]:
            row=QHBoxLayout();row.addWidget(field,1);b=QPushButton('选择…');row.addWidget(b)
            b.clicked.connect(lambda checked=False,f=field,d=directory:self.choose(f,d));form.addRow(label,row)
        self.reset_destination()
        row=QHBoxLayout();self.scan=QPushButton('读取结果 / 刷新');self.scan.clicked.connect(self.discover);row.addWidget(self.scan)
        self.load=QPushButton('读取报告模板…');self.load.clicked.connect(self.load_spec);row.addWidget(self.load)
        self.save=QPushButton('保存报告模板…');self.save.clicked.connect(self.save_spec);row.addWidget(self.save);layout.addLayout(row)
        row=QHBoxLayout();row.addWidget(QLabel('生成版本：'))
        self.academic_edition=QCheckBox('学术版');self.academic_edition.setChecked(True);self.academic_edition.setObjectName('report_edition_academic')
        self.presentation_edition=QCheckBox('演示版');self.presentation_edition.setObjectName('report_edition_presentation')
        row.addWidget(self.academic_edition);row.addWidget(self.presentation_edition);row.addStretch();layout.addLayout(row)
        row=QHBoxLayout();self.use_passwords=QCheckBox('设置密码保护');self.use_passwords.setObjectName('report_use_passwords');row.addWidget(self.use_passwords)
        self.protect_analysis=QCheckBox('保护分析文字（摘要、图注和解释）');self.protect_analysis.setChecked(True);row.addWidget(self.protect_analysis)
        self.attachment_settings=QPushButton('逐个设置数据附件…');self.attachment_settings.clicked.connect(self.edit_attachments);row.addWidget(self.attachment_settings);layout.addLayout(row)
        note=QLabel('可单独生成学术版、演示版或同时生成。不设置密码时全部内容可直接读取；设置密码后，按下表选择图像/视频，并可逐个选择 CSV、XVG、轨迹等附件。');note.setWordWrap(True);layout.addWidget(note)
        self.title=QLineEdit();self.subtitle=QLineEdit();form=QFormLayout();form.addRow('报告标题',self.title);form.addRow('体系与采样范围',self.subtitle);layout.addLayout(form)
        split=QSplitter(Qt.Vertical);layout.addWidget(split,1)
        self.table=QTableWidget(0,8);self.table.setHorizontalHeaderLabels(['纳入','类别','标题','预览文件','图注','附件链接（JSON）','图像/视频保护','附件保护']);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive);self.table.setColumnWidth(0,48);self.table.setColumnWidth(1,100);self.table.setColumnWidth(2,220);self.table.setColumnWidth(3,260);self.table.setColumnWidth(4,300);self.table.setColumnWidth(5,280);split.addWidget(self.table)
        self.table.setColumnWidth(6,125);self.table.setColumnWidth(7,100);self.table.horizontalHeader().moveSection(6,1);self.table.horizontalHeader().moveSection(7,2)
        texts=QWidget();tf=QFormLayout(texts);self.notice=QPlainTextEdit();self.notice.setMaximumHeight(65);self.interpretation=QPlainTextEdit();self.academic=QPlainTextEdit();self.academic.setMaximumHeight(70)
        tf.addRow('计算范围 / 重要限制',self.notice);tf.addRow('图和数值怎么解释\n（演示版：关键提示）',self.interpretation);tf.addRow('仅学术版：操作说明',self.academic);split.addWidget(texts);split.setSizes([300,270])
        form=QFormLayout();self.password=QLineEdit();self.media_password=QLineEdit();self.analysis_password=QLineEdit()
        for key,label,field in [('analysis','分析文字密码（两版）',self.analysis_password),('media','图像 / 视频密码（两版）',self.media_password),('links','受保护附件密码（两版）',self.password)]:
            field.setObjectName('report_password_'+key);field.setEchoMode(QLineEdit.Password);field.setPlaceholderText('至少 10 个字符；三组须不同');form.addRow(label,field)
        row=QHBoxLayout();self.random=QPushButton('自动生成三组密码');self.random.clicked.connect(self.new_password);row.addWidget(self.random);self.show_password=QCheckBox('显示密码')
        self.show_password.toggled.connect(lambda v:[field.setEchoMode(QLineEdit.Normal if v else QLineEdit.Password) for field in (self.password,self.media_password,self.analysis_password)]);row.addWidget(self.show_password);form.addRow(row);layout.addLayout(form)
        self.new_password();self.status=QLabel('读取结果目录后，可编辑标题、图注、解释和纳入项。');self.status.setWordWrap(True);layout.addWidget(self.status)
        row=QHBoxLayout();self.generate=QPushButton('生成所选报告');self.generate.setObjectName('generate_dual_result_reports');self.generate.clicked.connect(self.export);row.addWidget(self.generate)
        self.open_academic=QPushButton('打开学术版');self.open_demo=QPushButton('打开演示版')
        for b,edition in [(self.open_academic,'academic'),(self.open_demo,'presentation')]:b.setEnabled(False);b.clicked.connect(lambda checked=False,x=edition:self.open_edition(x));row.addWidget(b)
        layout.addLayout(row);self.setProperty('czy_result_report',True)
        self.table.itemChanged.connect(self.card_changed)
        for checkbox in (self.academic_edition,self.presentation_edition,self.use_passwords,self.protect_analysis):checkbox.toggled.connect(self.update_options)
        self.update_options()
        QTimer.singleShot(0,self.discover)

    def editions(self):
        return [name for name,checkbox in [('academic',self.academic_edition),('presentation',self.presentation_edition)] if checkbox.isChecked()]

    def update_options(self,*args):
        if self._updating:return
        enabled=self.use_passwords.isChecked();idle=self.process is None
        self.protect_analysis.setEnabled(enabled and idle);self.attachment_settings.setEnabled(enabled and idle and self.spec is not None)
        groups=set()
        if enabled and self.spec is not None:
            try:
                value=self.collect();groups=self.policy.required_password_groups(Path(self.root.text()).resolve(),value,self.editions(),True)
            except (ValueError,OSError,TypeError):groups={'analysis','media','links'}
        for group,field in [('analysis',self.analysis_password),('media',self.media_password),('links',self.password)]:field.setEnabled(idle and group in groups)
        self.random.setEnabled(idle and bool(groups));self.show_password.setEnabled(idle and bool(groups))
        self._updating=True
        for i in range(self.table.rowCount()):
            for j in (6,7):
                item=self.table.item(i,j)
                if item is not None:item.setFlags(Qt.ItemIsUserCheckable|(Qt.ItemIsEnabled if enabled and idle else Qt.NoItemFlags))
        self._updating=False
        for checkbox in (self.academic_edition,self.presentation_edition,self.use_passwords):checkbox.setEnabled(idle)

    def card_changed(self,item):
        if self._updating or item.column() not in (0,3,5,6,7):return
        self._updating=True
        try:
            i=item.row();path=self.table.item(i,3).text()
            if item.column()==7:
                for name in [path,*[name for label,name in json.loads(self.table.item(i,5).text())]]:self.file_protection.pop(name,None)
            if item.column()==6 and item.checkState()==Qt.Checked:self.table.item(i,7).setCheckState(Qt.Checked)
            if self.table.item(i,6).checkState()==Qt.Checked:self.file_protection[path]=True
        except (AttributeError,ValueError,TypeError):pass
        finally:self._updating=False
        self.update_options()

    def edit_attachments(self):
        try:
            choices=self.policy.attachment_choices(self.collect(),self.editions())
            dialog=QDialog(self);dialog.setWindowTitle('逐个设置数据附件密码保护');dialog.resize(850,500);layout=QVBoxLayout(dialog)
            label=QLabel('勾选需要附件密码的文件。受保护图像/视频的原文件保持保护；其他数据可单独选择。');label.setWordWrap(True);layout.addWidget(label)
            table=QTableWidget(len(choices),3);table.setObjectName('report_attachment_choices');table.setHorizontalHeaderLabels(['密码保护','附件 / 数据文件','说明']);table.setColumnWidth(0,90);table.setColumnWidth(1,500);layout.addWidget(table)
            for i,entry in enumerate(choices):
                check=QTableWidgetItem();check.setFlags(Qt.ItemIsUserCheckable|(Qt.NoItemFlags if entry['required'] else Qt.ItemIsEnabled));check.setCheckState(Qt.Checked if entry['protected'] or entry['required'] else Qt.Unchecked);table.setItem(i,0,check)
                for j,value in [(1,entry['path']),(2,'对应预览已保护' if entry['required'] else entry['label'])]:
                    text=QTableWidgetItem(value);text.setFlags(Qt.ItemIsEnabled|Qt.ItemIsSelectable);table.setItem(i,j,text)
            buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject);layout.addWidget(buttons)
            if dialog.exec()==QDialog.Accepted:
                for i,entry in enumerate(choices):self.file_protection[entry['path']]=table.item(i,0).checkState()==Qt.Checked
                self.update_options()
        except Exception as exc:self.status.setText('附件设置无法读取：'+str(exc))

    def choose(self,field,directory):
        title='选择报告输出位置（自动创建新目录）' if field is self.destination else '选择目录'
        path=QFileDialog.getExistingDirectory(self,title,field.text()) if directory else QFileDialog.getOpenFileName(self,'选择 Python',field.text())[0]
        if path:
            field.setText(str(Path(path)/('CZY_reports_'+datetime.now().strftime('%Y%m%d_%H%M%S'))) if field is self.destination else path)
            if field is self.root:self.reset_destination();self.spec=None;self.status.setText('结果目录已变化，请读取结果。')

    def reset_destination(self):self.destination.setText(str(Path(self.root.text())/'report_exports'/datetime.now().strftime('%Y%m%d_%H%M%S')))
    def new_password(self):
        for field in (self.password,self.media_password,self.analysis_password):field.setText(secrets.token_urlsafe(16))

    def start(self,request):
        if self.process is not None:raise ValueError('当前报告操作尚未结束')
        self.buffer=b'';self.pending=request['action'];self.failure=None;self.worker_result=None
        process=QProcess(self);self.process=process
        self.scan.setEnabled(False);self.generate.setEnabled(False);self.load.setEnabled(False);self.save.setEnabled(False)
        self.update_options()
        process.setProgram(self.python.text().strip());process.setArguments(['-I','-B',str(service())]);process.setProcessChannelMode(QProcess.SeparateChannels)
        process.readyReadStandardOutput.connect(self.read_output);process.readyReadStandardError.connect(lambda:self.worker_stderr(process));process.finished.connect(self.worker_finished)
        process.errorOccurred.connect(lambda error:self.process_error(process,error))
        # The password is never an argument or temporary request file.
        payload=(json.dumps(request,ensure_ascii=False)+'\n').encode()
        process.started.connect(lambda:(process.write(payload),process.closeWriteChannel()))
        self.status.setText('正在读取结果…' if request['action']=='discover' else '正在生成报告，请保留窗口…');process.start()

    def worker_stderr(self,process):
        message=bytes(process.readAllStandardError()).decode('utf-8','replace')
        if message.strip():self.failure=message[-1500:]

    def process_error(self,process,error):
        if error==QProcess.FailedToStart:
            self.failure=process.errorString();self.worker_finished(-1,QProcess.CrashExit)

    def read_output(self):
        if self.process is None:return
        self.buffer+=bytes(self.process.readAllStandardOutput())
        while b'\n' in self.buffer:
            line,self.buffer=self.buffer.split(b'\n',1)
            try:value=json.loads(line)
            except (ValueError,UnicodeDecodeError):continue
            if 'progress' in value:self.status.setText(value['progress'])
            if 'error' in value:self.failure=value['error']
            if 'result' in value:self.worker_result=value['result']

    def worker_finished(self,code,status):
        if self.process is None:return
        self.read_output();process=self.process;self.process=None;process.deleteLater()
        for b in (self.scan,self.generate,self.load,self.save):b.setEnabled(True)
        self.update_options()
        if code!=0 or self.worker_result is None:
            self.status.setText('未完成：'+(self.failure or '报告进程未返回结果'));return
        if self.pending=='discover':self.populate(self.worker_result)
        else:
            self.last_result=self.worker_result
            generated={edition['edition'] for edition in self.last_result['editions']}
            self.open_academic.setEnabled('academic' in generated);self.open_demo.setEnabled('presentation' in generated)
            names=' + '.join('学术版' if edition=='academic' else '演示版' for edition in self.editions())
            self.status.setText(names+'已生成：'+self.worker_result['directory']+'。'+('仅选定内容需要对应密码。' if self.last_result.get('encrypted') else '未设置密码，所有内容可直接读取。'))

    def discover(self):
        try:self.start(dict(action='discover',root=self.root.text().strip()))
        except Exception as exc:self.status.setText(str(exc))

    def populate(self,spec):
        self.policy.validate_spec(Path(self.root.text()).resolve(),spec)
        self.policy.export_settings(spec)
        self._updating=True;self.table.blockSignals(True)
        self.spec=spec;self.scanned_root=str(Path(self.root.text()).resolve());self.title.setText(spec.get('title',''));self.subtitle.setText(spec.get('subtitle',''));self.notice.setPlainText(spec.get('notice',''));self.interpretation.setPlainText(spec.get('interpretation',''));self.academic.setPlainText(spec.get('academic_notes',''))
        options=spec.get('export_options',{});editions=options.get('editions',['academic']);self.academic_edition.setChecked('academic' in editions);self.presentation_edition.setChecked('presentation' in editions)
        self.use_passwords.setChecked(options.get('encrypt',spec.get('protection',{}).get('mode')=='selective_v2'));self.protect_analysis.setChecked(spec.get('protection',{}).get('analysis_text',True));self.file_protection=dict(spec.get('protection',{}).get('files',{}))
        self.table.setRowCount(len(spec['cards']))
        for i,c in enumerate(spec['cards']):
            item=QTableWidgetItem();item.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable);item.setCheckState(Qt.Checked);self.table.setItem(i,0,item)
            for j,value in enumerate([c.get('category','结果'),c.get('title',''),c['path'],c.get('caption',''),json.dumps(c.get('links',[]),ensure_ascii=False)],1):self.table.setItem(i,j,QTableWidgetItem(value))
            for j,enabled in zip((6,7),self.policy.security_flags(c)):
                item=QTableWidgetItem();item.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable);item.setCheckState(Qt.Checked if enabled else Qt.Unchecked);self.table.setItem(i,j,item)
        self.table.blockSignals(False);self._updating=False;self.update_options()
        self.status.setText('已读取 %d 项结果。请选择版本和是否设置密码；密码不会写入模板。'%len(spec['cards']))

    def collect(self):
        if self.spec is None:raise ValueError('请先读取结果目录')
        if str(Path(self.root.text()).resolve())!=self.scanned_root:raise ValueError('结果目录已变化，请重新读取')
        if not self.editions():raise ValueError('至少选择学术版或演示版')
        value=dict(self.spec);cards=[]
        for i,original in enumerate(self.spec['cards']):
            if self.table.item(i,0).checkState()!=Qt.Checked:continue
            c=dict(original)
            for j,key in enumerate(('category','title','path','caption'),1):c[key]=self.table.item(i,j).text()
            c['links']=json.loads(self.table.item(i,5).text());c.update(protect_media=self.table.item(i,6).checkState()==Qt.Checked,protect_links=self.table.item(i,7).checkState()==Qt.Checked);cards.append(c)
        if not cards:raise ValueError('至少纳入一项结果')
        value.update(cards=cards,title=self.title.text(),subtitle=self.subtitle.text(),notice=self.notice.toPlainText(),interpretation=self.interpretation.toPlainText(),academic_notes=self.academic.toPlainText(),protection=dict(mode='selective_v2',analysis_text=self.protect_analysis.isChecked()),export_options=dict(editions=self.editions(),encrypt=self.use_passwords.isChecked()))
        referenced={entry['path'] for entry in self.policy.attachment_choices(value)}
        value['protection']['files']={path:flag for path,flag in self.file_protection.items() if path in referenced}
        return value

    def export(self):
        try:
            password=dict(links=self.password.text(),media=self.media_password.text(),analysis=self.analysis_password.text())
            spec=self.collect();groups=self.policy.required_password_groups(Path(self.root.text()).resolve(),spec,self.editions(),self.use_passwords.isChecked())
            password=self.policy.validate_passwords(password,groups)
            self.start(dict(action='generate',root=self.root.text().strip(),destination=self.destination.text().strip(),spec=spec,password=password if groups else None))
        except Exception as exc:self.status.setText('无法生成：'+str(exc))

    def save_spec(self):
        try:
            value=self.collect();path=QFileDialog.getSaveFileName(self,'保存可复用报告模板',str(Path(self.root.text())/'report_spec.json'),'JSON (*.json)')[0]
            if path:Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2),encoding='utf-8');self.status.setText('已保存模板；下次读取该结果目录时自动采用。')
        except Exception as exc:self.status.setText(str(exc))

    def load_spec(self):
        path=QFileDialog.getOpenFileName(self,'读取报告模板',self.root.text(),'JSON (*.json)')[0]
        if not path:return
        try:
            value=json.loads(Path(path).read_text(encoding='utf-8-sig'));self.populate(value)
        except Exception as exc:self.status.setText('模板无法读取：'+str(exc))

    def open_edition(self,edition):
        if self.last_result and edition in {item['edition'] for item in self.last_result['editions']}:QDesktopServices.openUrl(QUrl.fromLocalFile(str(Path(self.last_result['directory'])/edition/'index.html')))

    def closeEvent(self,event):
        if self.process is not None:
            self.status.setText('报告正在生成。完成后再关闭窗口；原始结果始终只读。');event.ignore()
        else:event.accept()


def show_report_export(workspace=None,parent=None):
    if parent:
        for dialog in parent.findChildren(QDialog):
            if dialog.property('czy_result_report'):dialog.show();dialog.raise_();dialog.activateWindow();return dialog
    dialog=ResultReportDialog(workspace,parent);dialog.show();return dialog
