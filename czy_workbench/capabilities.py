"""Per-feature, six-level evidence inventory. Unknown levels stay unknown."""
from pathlib import Path
import csv,json
from .core import sha256,atomic_json,ROOT
from . import __version__
LEVELS=('code','ui','dependencies','real_execution','numerical_benchmark','scientific_applicability')


def load_matrix(path=None):
    value=json.loads(Path(path or ROOT/'docs/workbench'/('FEATURE-MATRIX-'+__version__+'.json')).read_text())
    if value.get('schema_version')!=2:raise ValueError('Unsupported feature matrix schema')
    for row in value['features']:
        if any(k not in row for k in ('id','name','entry','implementation','dependencies','inputs','outputs','validation','limitations','todo')):raise ValueError('Incomplete feature matrix row')
        if set(row['validation'])!=set(LEVELS):raise ValueError('All six independent validation levels are required')
    return value


def export_csv(value,path):
    metadata=['id','name','entry','implementation','declared_dependencies','inputs','outputs','limitations','todo']
    headers=metadata+[level+'_validation' for level in LEVELS]
    with Path(path).open('w',encoding='utf-8-sig',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=headers);writer.writeheader()
        for row in value['features']:
            output={key:row['dependencies' if key=='declared_dependencies' else key] for key in metadata}
            for key in ('implementation','declared_dependencies','inputs','outputs','todo'):output[key]=json.dumps(output[key],ensure_ascii=False)
            for level in LEVELS:output[level+'_validation']=json.dumps(row['validation'][level],ensure_ascii=False)
            writer.writerow(output)


def show_matrix(wb):
    try:
        value=load_matrix()
        from PySide6.QtWidgets import QDialog,QVBoxLayout,QTextBrowser,QPushButton,QFileDialog
        import html
        dialog=QDialog(wb.window);dialog.setWindowTitle('逐功能六层验证矩阵');dialog.resize(1200,760);layout=QVBoxLayout(dialog);view=QTextBrowser();layout.addWidget(view)
        labels={'code':'发现代码','ui':'界面','dependencies':'依赖','real_execution':'真实执行','numerical_benchmark':'数值基准','scientific_applicability':'科研适用性'}
        content='<h2>逐功能六层验证矩阵</h2><p>每列分别判断。教学执行与数学基准不等于生产科研验证。请查看每项证据范围。</p>'
        statuses={'source_discovered':'已定位代码','entry_verified':'入口已核验','verified_for_listed_environment':'本机所列环境已核验','requires_method_specific_check':'需按具体方法核对','executed_in_listed_scope':'所列范围执行通过','not_verified':'尚未核验完整执行','not_performed':'尚未完成独立数值基准','verified_in_listed_scope':'所列基准已核验','requires_project_specific_review':'需按研究项目审核'}
        for row in value['features']:
            content+='<h3>'+html.escape(row['name'])+'</h3><p>入口：'+html.escape(row['entry'])+'</p><table border="1" cellspacing="0" cellpadding="5">'
            for key in LEVELS:
                v=row['validation'][key];content+='<tr><td>'+labels[key]+'</td><td>'+html.escape(statuses.get(v['status'],v['status']))+'</td><td>'+html.escape(v['scope'])+'</td></tr>'
            content+='</table><p>限制：'+html.escape(row['limitations'])+'</p>'
        view.setHtml(content)
        button=QPushButton('导出可编辑 CSV');layout.addWidget(button)
        def save():
            path,_=QFileDialog.getSaveFileName(dialog,'导出功能矩阵','','CSV (*.csv)')
            if path:export_csv(value,path)
        button.clicked.connect(save);dialog.exec()
    except (OSError,ValueError,KeyError) as exc:wb.notice(str(exc))
