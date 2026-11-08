"""Small native presentation adapter for installations without the optional provider."""
import json
from pathlib import Path
from PySide6.QtCore import QTimer, QObject
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QLabel, QAbstractButton, QGroupBox


class NativePresentation:
    def __init__(self, window, module, path):
        self.window, self.module, self.path = window, module, str(path)
        self.catalog = dict(module.UI_TRANSLATIONS_EN)
        self.language = 'zh_CN'
        menu = window.menuBar().addMenu('语言 / Language')
        for key, label in [('zh_CN','简体中文'),('en','English')]:
            action = QAction(label, window)
            action.triggered.connect(lambda checked=False,k=key:self.set_language(k,True))
            menu.addAction(action)
        try: self.language = json.loads(Path(path).read_text()).get('language','zh_CN')
        except (OSError, ValueError): pass
        self.timer = QTimer(window); self.timer.timeout.connect(self.apply); self.timer.start(500)

    def english(self,text):
        return self.catalog.get(text,text)

    def apply(self):
        for item in self.window.findChildren(QObject):
            if not isinstance(item,(QLabel,QAbstractButton,QGroupBox,QAction)): continue
            title = isinstance(item,QGroupBox)
            current = item.title() if title else item.text()
            source, target = getattr(item,'_native_translation',(current,current))
            if current != target: source = current
            target = self.english(source) if self.language == 'en' else source
            item._native_translation=(source,target)
            if title: item.setTitle(target)
            else: item.setText(target)

    def set_language(self, language, persist=False):
        self.language = language if language in ('en','zh_CN') else 'zh_CN'
        if persist:
            from .core import atomic_json
            atomic_json(self.path,{'language':self.language})
        self.apply()
