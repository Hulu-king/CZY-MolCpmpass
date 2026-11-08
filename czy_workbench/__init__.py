"""CZY MolCpmpass modular, local scientific workbench."""

__version__ = "0.12.0.dev8"


def install(window_class):
    """Extend the original window without changing its workflow contracts."""
    if getattr(window_class, "_czy_workbench_installed", False):
        return
    original = window_class.__init__

    def initialize(self, *args, **kwargs):
        from .theme import install_application_theme
        install_application_theme()
        from PySide6.QtWidgets import QApplication
        app=QApplication.instance()
        app.setApplicationName('CZY MolCpmpass')
        app.setApplicationDisplayName('CZY MolCpmpass')
        app.setDesktopFileName('czy-molcpmpass')
        original(self, *args, **kwargs)
        from .ui import Workbench
        self.workbench = Workbench(self)
        from .water import install_choices
        install_choices(self)
        from .i18n import install as install_i18n
        install_i18n(self)

    window_class.__init__ = initialize
    window_class._czy_workbench_installed = True
