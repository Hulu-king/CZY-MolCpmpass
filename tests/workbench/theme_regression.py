"""Reproduce dark-viewports/short-buttons through the real desktop bridge.

No simulations or user configurations are written. Audit rendered backgrounds,
widget foregrounds, both environment buttons, menus and a new modal dialog.
"""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import traceback

ROOT = Path('/opt/czy-gromacs-view')
sys.path.insert(0,str(ROOT))
parser=argparse.ArgumentParser()
parser.add_argument('--baseline',type=Path)
args=parser.parse_args()
from PySide6.QtCore import QPoint, QRect, QTimer, Qt
from PySide6.QtGui import QFont, QPalette
from PySide6.QtTest import QTest
from PySide6.QtWidgets import (QApplication, QAbstractButton, QCheckBox, QComboBox,
    QDialog, QDialogButtonBox, QFormLayout, QGroupBox, QLabel, QLineEdit,
    QPushButton, QScrollArea, QVBoxLayout, QWidget)

if args.baseline:
    import czy_workbench
    exec(compile((args.baseline/'czy_workbench/__init__.py').read_text(),str(args.baseline/'czy_workbench/__init__.py'),'exec'),czy_workbench.__dict__)
    spec=importlib.util.spec_from_file_location('czy_workbench.ui',args.baseline/'czy_workbench/ui.py')
    ui=importlib.util.module_from_spec(spec);sys.modules[spec.name]=ui;spec.loader.exec_module(ui)

out=ROOT/'exports/theme_validation'/('before' if args.baseline else 'after')
out.mkdir(parents=True,exist_ok=True)
spec=importlib.util.spec_from_file_location('theme_test_bridge','/home/rog/.local/opt/czy-aidd-internal-0.33-dev11/app/czy_aidd/services/gromacs_view_bridge.py')
bridge=importlib.util.module_from_spec(spec);spec.loader.exec_module(bridge)
entry=ROOT/'CZY_Gromacs_View_Main_v6_17_i18n_patch10.py'
context=dict(entry=str(entry),entry_sha256=hashlib.sha256(entry.read_bytes()).hexdigest(),
    session_directory=str(out),work_directory='',preferences_path=str(out/'preferences.json'),
    language='zh_CN',source_project='',gromacs=str(ROOT/'runtime/gromacs/bin/gmx'))
app=QApplication(['theme-regression'])
window,module=bridge.create_window(context,app)
window.resize(1500,1050);window.show()
workbench=window.workbench
results={'baseline':bool(args.baseline),'pages':[],'environment_buttons':[],'errors':[]}


def luminance(color):
    channels=[v/255 for v in color]
    channels=[v/12.92 if v<=.04045 else ((v+.055)/1.055)**2.4 for v in channels]
    return .2126*channels[0]+.7152*channels[1]+.0722*channels[2]


def contrast(a,b):
    a,b=sorted([luminance(a),luminance(b)])
    return (b+.05)/(a+.05)


def inspect_surface(surface,tag):
    QTest.qWait(80)
    pixmap=surface.grab();pixmap.save(str(out/(tag+'.png')))
    image=pixmap.toImage();scale=pixmap.devicePixelRatio()
    samples=[]
    for widget in surface.findChildren(QWidget):
        if not isinstance(widget,(QLabel,QAbstractButton,QGroupBox)):continue
        text=widget.title() if isinstance(widget,QGroupBox) else widget.text()
        if not text or not widget.isVisible() or widget.visibleRegion().isEmpty():continue
        origin=widget.mapTo(surface,QPoint(0,0))
        rect=QRect(origin,widget.size()).intersected(surface.rect())
        if rect.isEmpty():continue
        # Most sampled pixels are the actual painted surface behind the glyphs.
        colors=Counter()
        for xi in range(1,9):
            for yi in range(1,5):
                x=int((rect.x()+rect.width()*xi/10)*scale)
                y=int((rect.y()+rect.height()*yi/6)*scale)
                c=image.pixelColor(x,y);colors[(c.red(),c.green(),c.blue())]+=1
        background=colors.most_common(1)[0][0]
        group=QPalette.Active if widget.isEnabled() else QPalette.Disabled
        foreground=widget.palette().color(group,widget.foregroundRole())
        rgb=(foreground.red(),foreground.green(),foreground.blue())
        ratio=contrast(rgb,background)
        samples.append(dict(text=text[:70],type=type(widget).__name__,contrast=round(ratio,2),
            foreground=rgb,background=background,enabled=widget.isEnabled()))
    failed=[s for s in samples if s['contrast']<4.5]
    results['pages'].append(dict(page=tag,checked=len(samples),low_contrast=failed))


def inspect_environment(tag):
    settings=workbench.settings
    scroll=workbench.stack.widget(workbench.pages['settings'])
    for button in [window.refresh_system_info_button,window.show_extensions_info_button]:
        scroll.ensureWidgetVisible(button,20,20)
        QTest.qWait(100)
        text_width=button.fontMetrics().horizontalAdvance(button.text().replace('&',''))
        item=dict(case=tag,text=button.text(),height=button.height(),font_height=button.fontMetrics().height(),
                  width=button.width(),text_width=text_width,visible=not button.visibleRegion().isEmpty())
        item['fits']=item['visible'] and item['height']>=item['font_height']+12 and item['width']>=text_width+18
        results['environment_buttons'].append(item)
    inspect_surface(window,tag+'_settings_bottom')


def run():
    try:
        # Stable rows exercise the full component names and populated table;
        # backend execution is covered separately by the integration smoke test.
        fixture=ROOT/'exports/workbench_validation/backend-probes.json'
        workbench.settings.received(json.loads(fixture.read_text()))
        results['table_data']='stored backend probe fixture, UI rendering only'
        for target in ['overview','legacy:0','legacy:1','legacy:2','legacy:3','legacy:4','legacy:5','structure','qmmm','plumed','tasks','settings']:
            workbench.navigate(target)
            inspect_surface(window,target.replace(':','_'))
        workbench.navigate('legacy:3')
        for attr in ['analysis_complex_rmsd_checkbox','analysis_fel_checkbox']:
            target=getattr(window,attr)
            for area in window.analysis_tab.findChildren(QScrollArea):
                if area.widget().isAncestorOf(target):area.ensureWidgetVisible(target,10,70)
                area.horizontalScrollBar().setValue(0)
            inspect_surface(window,attr)
        workbench.navigate('settings')
        inspect_environment('normal')
        window.refresh_system_info_button.click()
        assert window.detect_gmx_version_label.text().strip()
        results['refresh_button_clicked']=True
        def close_extension_dialog():
            modal=app.activeModalWidget()
            if modal:
                results['extension_button_opened_dialog']=True
                inspect_surface(modal,'extension_status_dialog');modal.accept()
        QTimer.singleShot(200,close_extension_dialog)
        window.show_extensions_info_button.click()
        assert results.get('extension_button_opened_dialog')
        # The app's dialogs are windows outside WorkbenchRoot's scoped stylesheet.
        dialog=QDialog(window);dialog.setWindowTitle('弹窗配色检查')
        layout=QVBoxLayout(dialog)
        layout.addWidget(QLabel('普通说明文字、输入框与按钮都应清晰可见'))
        layout.addWidget(QCheckBox('复选框说明'))
        disabled=QPushButton('不可用按钮仍能辨认文字');disabled.setEnabled(False);layout.addWidget(disabled)
        layout.addWidget(QLineEdit('输入框文字'))
        combo=QComboBox();combo.addItems(['第一项','第二项']);layout.addWidget(combo)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);layout.addWidget(buttons)
        dialog.resize(650,300);dialog.show();inspect_surface(dialog,'dialog')
        combo.showPopup();QTest.qWait(80)
        combo.view().grab().save(str(out/'combo_popup.png'));combo.hidePopup();dialog.close()
        window.presentation.show_help()
        inspect_surface(window.presentation.help_dialog,'usage_help')
        window.presentation.help_dialog.hide()
        menu=window.menuBar().actions()[0].menu()
        menu.popup(window.menuBar().mapToGlobal(QPoint(5,window.menuBar().height())))
        QTest.qWait(80);menu.grab().save(str(out/'menu.png'));menu.hide()
        workbench.navigate('settings');window.resize(1280,800);inspect_environment('compact')
        font=QFont(app.font());font.setPointSize(16);app.setFont(font);window.setFont(font)
        for widget in window.findChildren(QWidget):widget.setFont(font)
        QTest.qWait(100);window.resize(1280,800);inspect_environment('large_font')
        workbench.navigate('legacy:3');inspect_surface(window,'large_font_analysis')
        results['requested_compact_size']=[1280,800]
        results['actual_compact_size']=[window.width(),window.height()]
        results['passed']=all(not p['low_contrast'] for p in results['pages']) and all(b['fits'] for b in results['environment_buttons'])
    except Exception:
        results['errors'].append(traceback.format_exc());results['passed']=False
    (out/'result.json').write_text(json.dumps(results,ensure_ascii=False,indent=2))
    print(json.dumps({'baseline':results['baseline'],'passed':results['passed'],
        'pages':len(results['pages']),'low_contrast':sum(len(p['low_contrast']) for p in results['pages']),
        'environment_buttons':results['environment_buttons'],'errors':results['errors']},ensure_ascii=False),flush=True)
    window.close();app.exit(0 if results['passed'] or args.baseline else 1)


QTimer.singleShot(4000,run)
sys.exit(app.exec())
