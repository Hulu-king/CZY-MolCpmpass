"""Local entry point; optional provider is resolved by contract, never a fixed version."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import uuid

ROOT = Path(__file__).resolve().parents[1]


def create_window(app, project='', native_only=False, preferences=None):
    from .integration import provider_root, load_module
    from .core import atomic_json
    from czy_science.interfaces import require_shared
    require_shared()
    if native_only: os.environ['CZY_MOLCPMPASS_NATIVE_ONLY'] = '1'
    os.environ.setdefault('CZY_GROMACS_GMX',str(ROOT/'runtime/gromacs/bin/gmx'))
    os.environ.setdefault('CZY_GROMACS_EXT_ROOT',str(ROOT/'czy_gromacs_extensions'))
    entry = ROOT/'CZY_MolCpmpass.py'
    provider_warning = None
    try:
        provider = provider_root() if (os.environ.get('CZY_MOLCPMPASS_PROVIDER') or os.environ.get('CZY_MOLCPMPASS_USE_PROVIDER')=='1') and not native_only else None
        if (os.environ.get('CZY_MOLCPMPASS_PROVIDER') or os.environ.get('CZY_MOLCPMPASS_USE_PROVIDER')=='1') and not provider and not native_only:provider_warning='未找到已登记兼容接口的可选集成组件'
    except (OSError,ValueError) as exc:
        provider = None; provider_warning = str(exc)
    preferences = Path(preferences or Path.home()/'.config/czy-molcpmpass/preferences.json')
    session = Path(os.environ.get('CZY_MOLCPMPASS_SESSION_ROOT', str(Path.home()/'.local/state/czy-molcpmpass')))/uuid.uuid4().hex
    session.mkdir(parents=True)
    context = {'entry':str(entry),'entry_sha256':hashlib.sha256(entry.read_bytes()).hexdigest(),
               'session_directory':str(session),'work_directory':project,
               'preferences_path':str(preferences),'language':'zh_CN','source_project':'',
               'gromacs':os.environ.get('CZY_GROMACS_GMX',str(ROOT/'runtime/gromacs/bin/gmx'))}
    if provider and project and (Path(project)/'project_config.json').is_file():
        # The frozen optional bridge accepts a fixed dataclass constructor.
        # Keep it frozen and route legacy extension fields to the native migrator.
        import ast
        tree=ast.parse(entry.read_text());node=next(n for n in tree.body if isinstance(n,ast.ClassDef) and n.name=='ProjectConfig')
        accepted={n.target.id for n in node.body if isinstance(n,ast.AnnAssign) and isinstance(n.target,ast.Name)}
        if set(json.loads((Path(project)/'project_config.json').read_text()))-accepted:
            provider=None;provider_warning='旧项目含扩展配置字段，已使用支持无损迁移的内置工作台打开'
    if provider:
        bridge = load_module(provider/'services/gromacs_view_bridge.py','molcpmpass_optional_bridge',('create_window',))
        window, module = bridge.create_window(context, app)
        integration = {'mode':'optional_provider','root':str(provider),'interface':'create_window/1'}
    else:
        module = load_module(entry,'molcpmpass_native_main',('main',))
        module.MainWindow.show_startup_changelog = lambda self: None
        window = module.MainWindow()
        if project:
            saved=Path(project)/'project_config.json'
            if saved.is_file():window.load_project_config_file(saved,project_override=project)
            else:window.project_path_input.setText(project)
        if not project or not (Path(project)/'project_config.json').is_file() or not json.loads((Path(project)/'project_config.json').read_text()).get('gmx_path'):window.gmx_path_input.setText(context['gromacs'])
        # Existing native workbench and scientific engines remain functional.
        from czy_science.services import gromacs_view_trajectory as trajectory_backend
        from czy_science.ui import gromacs_trajectory as trajectory_ui
        window.trajectory_tools = trajectory_ui.install(window, module, trajectory_backend)
        from czy_science.services.gromacs_view_presentation import Presentation
        window.presentation = Presentation(window, module, context)
        integration = {'mode':'native','root':None,'interface':'native/1'}
    if provider_warning:
        integration['provider_warning'] = provider_warning
        message='可选组件配置不可用，已使用内置工作台：'+provider_warning
        from PySide6.QtWidgets import QLabel
        warning=QLabel(message,window);warning.setWordWrap(True);warning.setObjectName('integration_warning');window.centralWidget().layout().insertWidget(1,warning)
        window.workbench.status.setText(message)
    from .desktop import install as install_desktop
    install_desktop(window.workbench, preferences.with_name(preferences.stem+'.desktop.json'))
    from .molecular_ui import install as install_molecular_workspace
    install_molecular_workspace(window.workbench)
    window.molcpmpass_session = session
    window.molcpmpass_integration = integration
    atomic_json(session/'ready.json', {'status':'ready','pid':os.getpid(),
        'entry':str(entry),'integration':integration,'automatic_scientific_execution':False})
    return window, module


def main():
    parser = argparse.ArgumentParser(prog='czy-molcpmpass',description='CZY MolCpmpass desktop workbench')
    from . import __version__
    parser.add_argument('--version',action='version',version='CZY MolCpmpass '+__version__)
    parser.add_argument('--native-only', action='store_true')
    parser.add_argument('--project', default='')
    parser.add_argument('--preferences')
    args = parser.parse_args()
    os.environ.setdefault('CZY_GROMACS_GMX',str(ROOT/'runtime/gromacs/bin/gmx'))
    os.environ.setdefault('CZY_GROMACS_EXT_ROOT',str(ROOT/'czy_gromacs_extensions'))
    os.environ['PATH'] = os.pathsep.join([str(ROOT/'runtime/gromacs/bin'),str(ROOT/'czy_gromacs_extensions/conda_env/bin'),os.environ.get('PATH','')])
    from PySide6.QtWidgets import QApplication
    app = QApplication([sys.argv[0]])
    window, _ = create_window(app, args.project, args.native_only, args.preferences)
    window.show()
    result = app.exec()
    from .core import atomic_json
    atomic_json(window.molcpmpass_session/'closed.json',{'status':'closed','exit_code':result})
    return result


if __name__ == '__main__':
    raise SystemExit(main())
