"""One application theme, including legacy scroll pages and modal windows.

The desktop bridge initializes a dark application palette. Styling only the
workbench root leaves scroll viewports and dialogs dark with dark foregrounds.
Install the complete palette before the original window builds any children.
"""
from PySide6.QtGui import QColor, QPalette
from PySide6.QtWidgets import QApplication


STYLESHEET = '''
QWidget { color: #1c2b3d; }
QMainWindow, QDialog, QWizard, QWidget#WorkbenchRoot {
    background-color: #f2f5f9;
}
QLabel { background: transparent; }
QLabel#WorkbenchTitle { font-size: 22px; font-weight: 700; }
QLabel#WorkbenchHeading { font-size: 20px; font-weight: 650; margin: 5px 0 8px 0; }
QGroupBox {
    border: 1px solid #becbd9; border-radius: 7px;
    margin-top: 14px; padding: 12px 8px 8px 8px;
}
QGroupBox::title {
    subcontrol-origin: margin; left: 12px; padding: 0 4px; color: #29496c;
}
QScrollArea { background: #f2f5f9; border: none; }
QLineEdit, QPlainTextEdit, QTextEdit, QAbstractSpinBox, QComboBox {
    background: #ffffff; color: #162d44; border: 1px solid #aebfd1;
    border-radius: 4px; padding: 5px;
    selection-background-color: #315b86; selection-color: #ffffff;
    placeholder-text-color: #586b80;
}
QLineEdit:focus, QPlainTextEdit:focus, QTextEdit:focus,
QAbstractSpinBox:focus, QComboBox:focus { border-color: #2d649d; }
QLineEdit:disabled, QPlainTextEdit:disabled, QTextEdit:disabled,
QAbstractSpinBox:disabled, QComboBox:disabled {
    background: #eef2f6; color: #586776; border-color: #c4ced9;
}
QComboBox { padding-right: 24px; }
QComboBox::drop-down { width: 22px; border: none; }
QComboBox QAbstractItemView {
    background: #ffffff; color: #162d44; border: 1px solid #aebfd1;
    selection-background-color: #315b86; selection-color: #ffffff;
}
QPushButton, QToolButton {
    background: #ffffff; color: #1b3d61; border: 1px solid #aebfd1;
    border-radius: 5px; padding: 6px 10px; min-height: 22px;
}
QPushButton:hover, QToolButton:hover { background: #e5effa; border-color: #587fa7; }
QPushButton:pressed, QToolButton:pressed, QPushButton:checked, QToolButton:checked {
    background: #d5e5f6; color: #173b61; border-color: #315b86;
}
QPushButton:focus, QToolButton:focus { border: 2px solid #315b86; padding: 5px 9px; }
QPushButton:disabled, QToolButton:disabled {
    background: #eef2f6; color: #586776; border-color: #c4ced9;
}
QCheckBox, QRadioButton { color: #1c2b3d; background: transparent; spacing: 7px; }
QLabel:disabled, QCheckBox:disabled, QRadioButton:disabled, QGroupBox:disabled {
    color: #586776;
}
QTableView, QTreeView, QListView {
    background: #ffffff; alternate-background-color: #eef3f9; color: #162d44;
    border: 1px solid #b7c6d7; border-radius: 4px;
    gridline-color: #ccd6e2;
    selection-background-color: #315b86; selection-color: #ffffff;
}
QAbstractItemView::item:selected { background: #315b86; color: #ffffff; }
QHeaderView { background: #e6edf5; }
QHeaderView::section {
    background: #e6edf5; color: #203b59; padding: 6px; border: none;
    border-right: 1px solid #c4d1df; border-bottom: 1px solid #c4d1df;
}
QTableCornerButton::section { background: #e6edf5; border: 1px solid #c4d1df; }
QTreeWidget#WorkbenchNavigation {
    background: #18283c; color: #e8eff8; border: none;
    border-radius: 7px; font-size: 14px; padding: 8px;
}
QTreeWidget#WorkbenchNavigation::item { padding: 7px 4px; }
QTreeWidget#WorkbenchNavigation::item:selected {
    background: #315b86; color: #ffffff; border-radius: 4px;
}
QTreeWidget#WorkbenchNavigation::branch { background: #18283c; color: #e8eff8; }
QTabWidget::pane { background: #f2f5f9; border: 1px solid #c4d1df; }
QTabBar::tab {
    background: #e4ebf4; color: #203b59; border: 1px solid #c4d1df;
    padding: 7px 12px; margin-right: 2px;
}
QTabBar::tab:selected { background: #ffffff; color: #173b61; }
QMenuBar { background: #e6edf5; color: #203b59; }
QMenuBar::item { background: transparent; padding: 5px 9px; }
QMenuBar::item:selected { background: #d5e5f6; }
QMenu { background: #ffffff; color: #162d44; border: 1px solid #aebfd1; }
QMenu::item { padding: 6px 24px; }
QMenu::item:selected { background: #315b86; color: #ffffff; }
QMenu::item:disabled { color: #586776; }
QToolTip { background: #fff8db; color: #172b40; border: 1px solid #ac9b69; padding: 5px; }
QStatusBar { background: #f2f5f9; color: #1c2b3d; }
QProgressBar { background: #e6edf5; color: #162d44; border: 1px solid #aebfd1; text-align: center; }
QProgressBar::chunk { background: #a8c8e9; }
QScrollBar:vertical { background: #e4ebf4; width: 14px; margin: 0; }
QScrollBar:horizontal { background: #e4ebf4; height: 14px; margin: 0; }
QScrollBar::handle:vertical { background: #8399b0; min-height: 24px; border-radius: 4px; }
QScrollBar::handle:horizontal { background: #8399b0; min-width: 24px; border-radius: 4px; }
QScrollBar::add-line, QScrollBar::sub-line { width: 0; height: 0; }
QScrollBar::add-page, QScrollBar::sub-page { background: transparent; }
'''


def install_application_theme():
    app = QApplication.instance()
    if app is None:
        raise RuntimeError('Create QApplication before installing the workbench theme')
    if app.style().objectName().lower() != 'fusion':
        app.setStyle('Fusion')
    palette = app.style().standardPalette()
    colors = {
        'Window':'#f2f5f9', 'WindowText':'#1c2b3d', 'Base':'#ffffff',
        'AlternateBase':'#eef3f9', 'Text':'#162d44', 'Button':'#ffffff',
        'ButtonText':'#1b3d61', 'ToolTipBase':'#fff8db', 'ToolTipText':'#172b40',
        'Highlight':'#315b86', 'HighlightedText':'#ffffff', 'BrightText':'#ffffff',
        'PlaceholderText':'#586b80', 'Link':'#1c5798', 'LinkVisited':'#73458f',
        'Light':'#ffffff', 'Midlight':'#e6edf5', 'Dark':'#8399b0',
        'Mid':'#aebfd1', 'Shadow':'#51677e', 'Accent':'#315b86',
    }
    for group in (QPalette.Active, QPalette.Inactive, QPalette.Disabled):
        for role, value in colors.items():
            enum = getattr(QPalette, role, None)
            if enum is not None:
                palette.setColor(group, enum, QColor(value))
    for role in (QPalette.WindowText, QPalette.Text, QPalette.ButtonText):
        palette.setColor(QPalette.Disabled, role, QColor('#586776'))
    for role in (QPalette.Base, QPalette.Button):
        palette.setColor(QPalette.Disabled, role, QColor('#eef2f6'))
    app.setPalette(palette)
    app.setStyleSheet(STYLESHEET)
