"""Presentation adapter for the original View; never translates scientific inputs."""
from __future__ import annotations
import html
import json
import os
import re
import tempfile
from pathlib import Path
from PySide6.QtCore import Qt, QTimer, QLibraryInfo, QTranslator
from PySide6.QtGui import QAction, QActionGroup
from PySide6.QtWidgets import (QApplication, QAbstractButton, QComboBox, QDialog,
    QDialogButtonBox, QGroupBox, QLabel, QLineEdit, QListWidget, QMenu, QPlainTextEdit,
    QTabWidget, QTableWidget, QTextBrowser, QTextEdit, QVBoxLayout, QWidget, QWizardPage)

SOURCE_ROLE = int(Qt.UserRole) + 219


def read_preferences(path):
    try:
        value = json.loads(Path(path).read_text(encoding='utf-8'))
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


def save_language(path, language):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    value = read_preferences(path); value['language'] = language
    temporary = None
    try:
        with tempfile.NamedTemporaryFile('w', dir=path.parent, encoding='utf-8', delete=False) as stream:
            temporary = stream.name
            json.dump(value, stream, ensure_ascii=False, indent=2)
            stream.flush(); os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if temporary and os.path.exists(temporary):os.unlink(temporary)


class ScientificComboBox(QComboBox):
    """Display localized choices while native calculations keep original values."""
    def currentText(self):
        source = self.itemData(self.currentIndex(), SOURCE_ROLE)
        return source if source is not None and not self.isEditable() else super().currentText()

    def setCurrentText(self, text):
        for i in range(self.count()):
            if self.itemData(i, SOURCE_ROLE) == text:
                self.setCurrentIndex(i); return
        super().setCurrentText(text)


# Only these explanatory labels are moved. Runtime failures and missing-tool
# messages are deliberately not matched by generic words such as "提示".
HELP_PREFIXES = (
    '说明：项目路径、PDB 文件和 ligand 文件已固定',
    '项目路径、PDB 文件和辅助 ligand 文件已固定',
    '提示：蛋白-配体、蛋白-蛋白、蛋白-肽的高级分析',
    '以下功能需要额外工具支持，软件会为当前项目生成',
    '这是当前软件的默认主流程。',
    '提示：这里修改的是 Docking→MD 主工作流的默认条件。',
    '提示：当前项目路径、复合物 PDB 和辅助 ligand 文件',
    '这里显示当前 index.ndx 里的组名、原子数',
    '你可以在这里直接设置各阶段 .mdp 参数，确认后程序会自动生成',
)

COMPACT = {
    '全局项目输入（固定）': '项目输入',
    'Docking PDB → MD 主工作流': 'Docking→MD',
    '工作流参数面板': '模拟参数',
    '主操作': '运行',
    '外部高级分析模板': '高级分析',
    '候选 HETATM 实体扫描结果（必须只确认一个真正的 ligand）': '配体候选（选择一个）',
    '双视角同步播放 / 适合 apo-holo 或双轨迹比较': '同步播放',
    '同步相机（主视角 → 对比视角）': '同步相机',
    '一键执行 Docking→MD': '运行 Docking→MD',
    '可选：ligand sdf/mol2。未提供时会尝试使用提取出的 ligand_only.pdb 参数化': '配体 SDF / MOL2（可选）',
    '这里显示扫描摘要、警告和阶段进度。': '暂无扫描结果',
    '生成 Docking→MD 命令计划后，这里会显示建议步骤与命令。': '暂无命令计划',
    'gmx energy 的自动输入，每行一个条目，最后一行通常是 0': '能量项（末行 0）',
    '这里提取的是 .edr 里已经存在的能量项；若要真正的组间结合能，请先在 mdp 中设置 energygrps。': '能量项（末行 0）',
    '当前没有运行 Docking→MD 任务': '空闲',
    '失败停靠提示：未开始。': '未开始',
    'Docking 工作流模块：已加载，可用': 'Docking 模块：可用',
}


class Presentation:
    def __init__(self, window, module, context):
        self.window = window; self.module = module; self.context = context
        self.path = context.get('preferences_path') or str(Path(context['session_directory'])/'install_config.json')
        self.language = 'zh_CN'; self._applying = False; self.help_dialog = None
        self.catalog = {key: value for key, value in module.UI_TRANSLATIONS_EN.items()
                        if not re.search(r'[\u4e00-\u9fff]', value)}
        self.catalog.update(json.loads(Path(__file__).with_name('gromacs_view_en.json').read_text(encoding='utf-8')))
        self.help_sections = json.loads(Path(__file__).with_name('gromacs_view_help.json').read_text(encoding='utf-8'))
        self.hidden_notes = []; self.translator = QTranslator(window)
        self.native_menus = window.menuBar().findChildren(QMenu)
        help_menu = next(menu for menu in self.native_menus if menu.title() == '帮助')
        self.help_action = QAction('使用说明', window); self.help_action.setShortcut('F1')
        self.help_action.triggered.connect(self.show_help)
        actions=help_menu.actions()
        if actions:help_menu.insertAction(actions[0], self.help_action)
        else:help_menu.addAction(self.help_action)
        language_menu = window.menuBar().addMenu('语言 / Language')
        group = QActionGroup(window); group.setExclusive(True); self.language_actions = {}
        for key, name in (('zh_CN', '简体中文'), ('en', 'English')):
            action = QAction(name, window); action.setCheckable(True); group.addAction(action)
            language_menu.addAction(action); self.language_actions[key] = action
            action.triggered.connect(lambda checked=False, key=key: self.set_language(key, persist=True))
        self.set_language(read_preferences(self.path).get('language', context.get('language', 'zh_CN')))
        self.timer = QTimer(window); self.timer.setInterval(250); self.timer.timeout.connect(self.refresh); self.timer.start()

    def english(self, text):
        # Exact UI phrases only. Paths, identifiers, commands and file content
        # must never pass through substring-based translation.
        if text in self.catalog:return self.catalog[text]
        match = re.fullmatch(r'扩展工具：(\d+)/(\d+) 就绪',text)
        if match:return 'Extensions: '+match[1]+'/'+match[2]+' ready'
        match = re.fullmatch(r'([○●✓✔✗✘⚠▶■✅❌⏳\s]*\d+\.\s*)(.+)', text)
        if match:return match[1]+self.english(match[2])
        # Known status labels only: capture and preserve paths/device values.
        for source in ('GROMACS 路径','GROMACS 版本','GPU 后端','GPU 型号','扩展工具','高级扩展包'):
            if text.startswith(source+'：'):
                value = text[len(source)+1:]
                value = self.catalog.get(value,value)
                value = value.replace('  |  位置：','  |  Location: ')
                return self.catalog[source]+': '+value
        if text.startswith('NGL 资源：已找到本地离线文件\n'):
            return 'NGL asset: local file\n'+text.split('\n',1)[1]
        return text

    def field(self, obj, key, getter, setter):
        state = getattr(obj, '_view_i18n', None)
        if state is None:state = {}; obj._view_i18n = state
        current = getter(); previous = state.get(key)
        source = previous[0] if previous and current == previous[1] else current
        source = COMPACT.get(source, source)
        if isinstance(obj,QLabel) and obj in (getattr(self.window,'external_extensions_status_label',None),getattr(self.window,'detect_extension_label',None)):
            match=re.match(r'高级扩展包：已检测到（(\d+)/(\d+) 个工具就绪',source)
            if match:source='扩展工具：'+match[1]+'/'+match[2]+' 就绪'
        target = self.english(source) if self.language == 'en' else source
        state[key] = (source, target)
        if isinstance(obj,QLabel) and key=='text' and source in self.catalog and '<' not in source:
            # English field labels can be wider than the original Chinese grid.
            obj.setWordWrap(True)
        if current != target:
            blocked = obj.blockSignals(True)
            try:setter(target)
            finally:obj.blockSignals(blocked)

    def set_language(self, language, persist=False):
        if language not in ('zh_CN', 'en'):return False
        if persist:
            try:save_language(self.path, language)
            except OSError as exc:
                self.window.statusBar().showMessage('Unable to save language preference: '+str(exc))
                for key, action in self.language_actions.items():action.setChecked(key == self.language)
                return False
        self.language = language
        # Native UI translators are bypassed; native value comparisons retain
        # their source strings. This adapter owns reversible presentation only.
        self.window.ui_language = 'zh_CN'
        app = QApplication.instance(); app.removeTranslator(self.translator)
        if language == 'zh_CN' and self.translator.load('qtbase_zh_CN', QLibraryInfo.path(QLibraryInfo.TranslationsPath)):
            app.installTranslator(self.translator)
        for key, action in self.language_actions.items():action.setChecked(key == language)
        self.apply()
        if self.help_dialog:self.render_help()
        return True

    def refresh(self):
        language = read_preferences(self.path).get('language')
        if language in ('zh_CN', 'en') and language != self.language:self.set_language(language)
        self.apply()

    def compact_stage(self):
        window = self.window
        if hasattr(window, 'current_stage_desc'):window.current_stage_desc.hide()
        if hasattr(window, 'stage_note'):
            key = window.current_stage_key()
            # Actual per-stage notes (including failures) remain visible.
            has_result = key in window.docking_stage_notes
            window.stage_note.parentWidget().setVisible(has_result)

    def apply(self):
        if self._applying:return
        self._applying = True
        try:
            window = self.window
            for widget in [window, *window.findChildren(QWidget)]:
                if widget is getattr(self, 'help_browser', None):continue
                if isinstance(widget, QLabel):
                    text = widget.text()
                    if text.startswith(HELP_PREFIXES) or ('请按你的体系需要修改参数。没有把握时，可以先用默认值。' in text):
                        if text not in self.hidden_notes:self.hidden_notes.append(text)
                        widget.hide(); continue
                    if widget is getattr(window, 'plot_link_status_label', None) and text.startswith('提示：当横轴是 Time'):
                        widget.hide(); continue
                    elif widget is getattr(window, 'plot_link_status_label', None):widget.show()
                if widget.isWindow():self.field(widget, 'title', widget.windowTitle, widget.setWindowTitle)
                if isinstance(widget,QWizardPage):
                    self.field(widget,'page_title',widget.title,widget.setTitle)
                    self.field(widget,'subtitle',widget.subTitle,widget.setSubTitle)
                if isinstance(widget, (QLabel, QAbstractButton)):
                    self.field(widget, 'text', widget.text, widget.setText)
                if isinstance(widget, QGroupBox):self.field(widget, 'title', widget.title, widget.setTitle)
                if isinstance(widget, (QLineEdit, QTextEdit, QPlainTextEdit)):
                    self.field(widget, 'placeholder', widget.placeholderText, widget.setPlaceholderText)
                if isinstance(widget, QComboBox):
                    blocked = widget.blockSignals(True)
                    try:
                        for index in range(widget.count()):
                            source = widget.itemData(index, SOURCE_ROLE)
                            if source is None:
                                source = QComboBox.itemText(widget, index); widget.setItemData(index, source, SOURCE_ROLE)
                            target = self.english(source) if self.language == 'en' else source
                            if QComboBox.itemText(widget,index)!=target:widget.setItemText(index,target)
                    finally:widget.blockSignals(blocked)
                if isinstance(widget, QTabWidget):
                    for index in range(widget.count()):
                        self.field(widget, ('tab', index), lambda i=index:widget.tabText(i), lambda t, i=index:widget.setTabText(i,t))
                if isinstance(widget, QTableWidget):
                    for index in range(widget.columnCount()):
                        item = widget.horizontalHeaderItem(index)
                        if item:self.field(widget, ('header', index), item.text, item.setText)
                self.field(widget, 'tooltip', widget.toolTip, widget.setToolTip)
            for action in window.findChildren(QAction):
                if action not in self.language_actions.values():self.field(action,'text',action.text,action.setText)
            # Stage descriptions belong in help/tooltips, with stage keys intact.
            for attr in ('stage_list','docking_stage_list'):
                listing = getattr(window, attr, None)
                if isinstance(listing, QListWidget):
                    for i in range(listing.count()):
                        item = listing.item(i); record = item.data(SOURCE_ROLE)
                        current=item.text()
                        source=record['source'] if isinstance(record,dict) and current==record['target'] else current
                        title, _, description = source.partition('\n')
                        target=self.english(title) if self.language == 'en' else title
                        item.setData(SOURCE_ROLE,{'source':source,'target':target})
                        item.setText(target)
                        item.setToolTip(self.english(description) if self.language == 'en' else description)
            self.compact_stage()
        except RuntimeError:
            pass  # A modal dialog can be destroyed between timer deliveries.
        finally:self._applying = False

    def show_help(self):
        if self.help_dialog:
            self.help_dialog.show(); self.help_dialog.raise_(); return
        self.help_dialog = QDialog(self.window); self.help_dialog.setObjectName('view_usage_help')
        self.help_dialog.resize(850,680); layout = QVBoxLayout(self.help_dialog)
        self.help_browser = QTextBrowser(); layout.addWidget(self.help_browser)
        buttons = QDialogButtonBox(QDialogButtonBox.Close); buttons.rejected.connect(self.help_dialog.hide)
        layout.addWidget(buttons); self.render_help(); self.help_dialog.show()

    def render_help(self):
        self.help_dialog.setWindowTitle('User guide' if self.language == 'en' else '使用说明')
        sections = self.help_sections[self.language]
        body = ''.join('<h2>'+html.escape(section['title'])+'</h2>'+''.join('<p>'+html.escape(p)+'</p>' for p in section['paragraphs']) for section in sections)
        title = 'Workflow stages' if self.language == 'en' else '工作流阶段'
        body += '<h2>'+title+'</h2>'
        for stage in self.module.DOCKING_STAGES:
            heading = self.english(stage.title) if self.language == 'en' else stage.title
            detail = self.english(stage.description) if self.language == 'en' else stage.description
            body += '<p><b>'+html.escape(heading)+'</b><br>'+html.escape(detail)+'</p>'
        self.help_browser.setHtml(body)
