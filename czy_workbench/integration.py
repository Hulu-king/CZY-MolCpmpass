"""Optional AIDD provider discovery; native functionality never requires AIDD."""
from pathlib import Path
import importlib.util
import json
import os
import sys

ROOT = Path(__file__).resolve().parents[1]


def provider_root():
    """Explicit configuration wins. Discovery checks layout, not research validity."""
    if os.environ.get('CZY_MOLCPMPASS_NATIVE_ONLY') == '1':
        return None
    configured = os.environ.get('CZY_MOLCPMPASS_PROVIDER')
    settings = ROOT/'config/integrations.json'
    if not configured and settings.is_file():
        configured = json.loads(settings.read_text()).get('provider_root')
    if configured:
        root = Path(configured).expanduser().resolve()
        if not (root/'services/gromacs_view_bridge.py').is_file():
            raise ValueError('Optional provider lacks services/gromacs_view_bridge.py: '+str(root))
        from czy_science.interfaces import require_bridge
        require_bridge(root)
        return root
    candidates = []
    # Backward-compatible metadata, without any version string in this module.
    for name in ('result_report_location.json', 'molecular_workbench_location.json'):
        try:
            path = Path(json.loads((ROOT/name).read_text())['ui_module'])
            if path.is_file(): candidates.append(path.parent.parent)
        except (OSError, KeyError, ValueError):
            pass
    installations = Path.home()/'.local/opt'
    for app in sorted(installations.glob('czy-aidd*'), key=lambda p:p.stat().st_mtime, reverse=True):
        candidates.append(app/'app/czy_aidd')
    for root in candidates:
        if (root/'services/gromacs_view_bridge.py').is_file():
            from czy_science.interfaces import require_bridge
            require_bridge(root)
            return root.resolve()
    return None


def load_module(path, name, required=()):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None: raise ValueError('Cannot load optional module: '+str(path))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    for attribute in required:
        if not callable(getattr(module, attribute, None)):
            raise ValueError('Incompatible optional module; missing '+attribute)
    return module


def open_optional(kind, project, parent):
    """Public local service interface, independent of optional AIDD integration."""
    from czy_science.interfaces import require_shared
    require_shared()
    if kind == 'result_report':
        from czy_science.ui.result_report import show_report_export
        return show_report_export(project, parent)
    if kind == 'molecular_workbench':
        from czy_science.ui.molecular_workbench import show_workbench
        return show_workbench(project, parent)
    raise ValueError('Unknown shared service: '+kind)
