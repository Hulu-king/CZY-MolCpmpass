"""Full AMBER/CSV endpoint plots using real native-derived data.

Installed as czy_endpoint_analysis.py for original View. The gmx_MMPBSA native
analyzer remains the reader for native gmx_MMPBSA containers.
"""
from pathlib import Path
import csv
import json
import math


def read_csv(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream))


def decomposition_rows(data):
    if data.get('decomposition_file'):
        with Path(data['decomposition_file']).open() as stream:
            yield from csv.DictReader(stream)
    else:yield from data['decomposition']


def frame_times(data):
    if 'frame_times' not in data:
        source=data['path']/'native_frame_sources.json' if data.get('path') else None
        if source and source.is_file():data['frame_times']={int(row['frame']):row.get('time_ps') for row in json.loads(source.read_text())}
        else:data['frame_times']={int(row['frame']):row.get('time_ps','') for row in decomposition_rows(data)}
    return data['frame_times']


def load_data(run_dir):
    from czy_analysis_support import parse_delta_csv
    path = Path(run_dir)
    energy_file=path if path.is_file() else path/'per_frame_energies.csv'
    if path.is_file():path=path.parent
    status = json.loads((path / 'run_status.json').read_text()) if (path / 'run_status.json').exists() else {}
    if status.get('status') in {'failed', 'running', 'interrupted'}:
        raise ValueError('运行尚未成功完成：' + status['status'])
    if energy_file.read_text().lower().count('delta energy terms')>1:
        raise ValueError('逐帧 CSV 包含多个模型；请使用其原生分析器或分别导出 PB/GB，避免混合统计。')
    rows = parse_delta_csv(energy_file)
    decomp_path=path/'decomposition_delta.csv'
    lazy=decomp_path.is_file() and decomp_path.stat().st_size>32*1024*1024
    decomposition=read_csv(decomp_path) if decomp_path.is_file() and not lazy else []
    summary = read_csv(path / 'decomposition_summary.csv') if (path / 'decomposition_summary.csv').exists() else []
    metadata = json.loads((path / 'decomposition_metadata.json').read_text()) if (path / 'decomposition_metadata.json').exists() else {}
    settings=json.loads((path/'settings.json').read_text()) if (path/'settings.json').exists() else {}
    for key,value in settings.get('input_properties',{}).items():metadata.setdefault(key,value)
    if len(rows)==1 and decomposition:
        selected_frames={int(row['frame']) for row in decomposition}
        if len(selected_frames)==1:rows[0][next(iter(rows[0]))]=next(iter(selected_frames))
    return dict(path=path, energy_file=energy_file,energies=rows, decomposition=decomposition,
                decomposition_file=decomp_path if lazy else None,summary=summary,metadata=metadata)


def energy_figure(data):
    import statistics
    from matplotlib.figure import Figure
    rows = data['energies']
    keys = [key for key in rows[0] if not key.lower().startswith('frame') and 'gas' not in key.lower() and 'solv' not in key.lower()]
    means = [statistics.mean(row[key] for row in rows) for key in keys]
    sd = [statistics.stdev(row[key] for row in rows) for key in keys] if len(rows) > 1 else None
    figure = Figure(figsize=(10.5, 6))
    ax = figure.add_axes([.12, .25, .84, .56])
    bars = ax.bar(range(len(keys)), means, yerr=sd, capsize=4, color=['#527da8'] * (len(keys) - 1) + ['#ac4b72'])
    ax.axhline(0, color='#52606b', linewidth=.7)
    ax.set_xticks(range(len(keys)), keys, rotation=25, ha='right')
    ax.set_ylabel('Energy (kcal/mol)')
    limits = [abs(m) + (sd[i] if sd else 0) for i, m in enumerate(means)]
    span = max(limits + [1.])
    ax.set_ylim(min(0, min(means) - max(sd or [0])) - span * .13, max(0, max(means) + max(sd or [0])) + span * .17)
    for index,(bar, value) in enumerate(zip(bars, means)):
        spread=sd[index] if sd else 0.
        anchor=value+spread if value>=0 else value-spread
        ax.annotate(f'{value:.2f}', (bar.get_x() + bar.get_width() / 2, anchor), xytext=(0, 6 if value >= 0 else -13),
                    textcoords='offset points', ha='center', fontsize=9)
    method=data['metadata'].get('method','PB(GB)')
    figure.text(.5, .94, 'MM/'+method+'SA | Delta energy components', ha='center', fontsize=15)
    figure.text(.5, .885, f'{len(rows)} evaluated snapshots; bars: mean; error bars: sample SD' if sd else 'One evaluated snapshot; no frame-dispersion estimate', ha='center', fontsize=10)
    note='Native ENEOPT=1 PB: EEL includes Coulomb and reaction field; EPB=0 is expected.\n' if method=='PB' and data['metadata'].get('eneopt')==1 else ''
    entropy='Entropy correction: not included.' if data['metadata'].get('entropy') is False else 'Entropy correction: see native calculation summary.'
    figure.text(.12, .055, note+entropy, fontsize=9)
    return figure


def time_figure(data):
    from matplotlib.figure import Figure
    rows = data['energies']
    key = next(k for k in rows[0] if 'TOTAL' in k.upper())
    frame_key = next(iter(rows[0]))
    xs = [row[frame_key] for row in rows]
    xlabel = 'Saved frame'
    if data['decomposition'] or data.get('decomposition_file'):
        times = frame_times(data)
        if all(times.get(int(x), '') not in ('', None, 'None') for x in xs):
            xs = [float(times[int(x)]) for x in xs]
            xlabel = 'Time (ps)'
    ys = [row[key] for row in rows]
    figure = Figure(figsize=(10, 5.5))
    ax = figure.add_subplot(111)
    ax.plot(xs, ys, 'o-', label='Per snapshot')
    ax.plot(xs, [sum(ys[:i + 1]) / (i + 1) for i in range(len(ys))], label='Cumulative mean')
    ax.set(xlabel=xlabel, ylabel='Endpoint energy (kcal/mol)', title='Delta total | evaluated snapshots')
    ax.legend()
    figure.tight_layout(pad=2)
    return figure


def residue_figure(data, token, term='total', top=20, role='all', search='', cmap='coolwarm'):
    import numpy as np
    from matplotlib.figure import Figure
    selected = [row for row in data['summary'] if row['token'] == token and (role == 'all' or row['role'] == role)
                and search.lower() in (row['label'] + ' ' + str(row['complex_residue'])).lower()]
    if not selected:
        raise ValueError('当前过滤条件没有可显示的原生分解数据')
    selected = sorted(selected, key=lambda row: abs(float(row[term + '_mean'])), reverse=True)[:int(top)]
    selected = sorted(selected, key=lambda row: float(row[term + '_mean']))
    frames = sorted(frame_times(data))
    chosen_ids={int(row['complex_residue']) for row in selected}
    values = {(int(row['complex_residue']), int(row['frame'])): float(row[term]) for row in decomposition_rows(data) if row['token'] == token and int(row['complex_residue']) in chosen_ids}
    matrix = np.array([[values.get((int(row['complex_residue']), frame), np.nan) for frame in frames] for row in selected])
    if not np.isfinite(matrix).all():
        raise ValueError('分解帧/残基网格不完整，不能静默填零')
    labels = [row['label'] + ' [' + str(row['complex_residue']) + ']' for row in selected]
    means = [float(row[term + '_mean']) for row in selected]
    sd = [float(row[term + '_sd']) if row[term + '_sd'] != '' else 0 for row in selected]
    figure = Figure(figsize=(12, max(6.5, min(18, len(selected) * .29 + 2.7))))
    grid = figure.add_gridspec(1, 2, left=.27, right=.93, bottom=.17, top=.84, width_ratios=[1, 1.7], wspace=.18)
    bars = figure.add_subplot(grid[0])
    heat = figure.add_subplot(grid[1], sharey=bars)
    y = np.arange(len(selected))
    bars.barh(y, means, xerr=sd if len(frames) > 1 else None, color=['#527da8' if x < 0 else '#c76d70' for x in means], capsize=2)
    bars.axvline(0, color='#52606b', linewidth=.7)
    bars.set_yticks(y, labels, fontsize=8)
    bars.set_xlabel('Mean ± SD (kcal/mol)' if len(frames)>1 else 'Energy (kcal/mol)')
    limit = max(float(np.max(np.abs(matrix))), .001)
    image = heat.imshow(matrix, aspect='auto', origin='lower', cmap=cmap, vmin=-limit, vmax=limit,
                        extent=[-.5, len(frames) - .5, -.5, len(selected) - .5])
    heat.tick_params(axis='y', labelleft=False)
    tick_positions = np.linspace(0, len(frames) - 1, min(6, len(frames)), dtype=int)
    times = frame_times(data)
    has_time = all(times.get(frame, '') not in ('', None, 'None') for frame in frames)
    heat.set_xticks(tick_positions, [f'{float(times[frames[i]]):g}' if has_time else str(frames[i]) for i in tick_positions])
    heat.set_xlabel('Time (ps)' if has_time else 'Saved frame')
    figure.colorbar(image, ax=heat, fraction=.05, pad=.03, label='kcal/mol')
    figure.text(.5, .95, token + ' | Native per-residue Delta | ' + term, ha='center', fontsize=14)
    figure.text(.5, .895, f'{len(frames)} snapshots; showing {len(selected)} residues ranked by |mean|; role: {role}', ha='center', fontsize=9)
    note = 'PBSA nonpolar surface-area term is unassigned to residues; shown separately in Delta components.' if data['metadata'].get('method') == 'PB' else 'Native sidechain/backbone assignments; residue contributions are not mutation free energies.'
    figure.text(.02, .055, note + '\nLabels use the matching reference PDB when available; brackets are AMBER complex residue indices.', fontsize=8)
    return figure


def export_all(run_dir, destination, dpi=300, top=20, copy_data=True):
    path = Path(destination)
    path.mkdir(parents=True, exist_ok=True)
    data = load_data(run_dir)
    figures = [('Delta', energy_figure(data)), ('Delta_Time', time_figure(data))]
    for token in ('TDC', 'SDC', 'BDC'):
        if any(row['token'] == token for row in data['summary']):
            figures.append((token, residue_figure(data, token, top=top)))
    for name, figure in figures:
        for suffix in ('png', 'svg', 'pdf'):
            figure.savefig(path / (name + '.' + suffix), dpi=dpi)
        figure.clear()
    for name in ('per_frame_energies.csv', 'decomposition_delta.csv', 'decomposition_summary.csv', 'residue_map.csv',
                 'decomposition_metadata.json', 'decomposition_closure.json', 'FINAL_RESULTS_MMPBSA.dat'):
        source = data['energy_file'] if name=='per_frame_energies.csv' else data['path'] / name
        if copy_data and source.exists() and source.resolve() != (path / name).resolve():
            (path / name).write_bytes(source.read_bytes())
    (path / 'export_receipt.json').write_text(json.dumps(dict(source_run=str(Path(run_dir).resolve()),
        frames=len(data['energies']), exported_figures=[name for name, figure in figures], dpi=dpi, top_residues=top), indent=2))
    return path


def show_analysis(parent, run_dir):
    from PySide6.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QTabWidget, QWidget, QLabel,
        QComboBox, QSpinBox, QLineEdit, QPushButton, QFileDialog, QMessageBox, QTableWidget, QTableWidgetItem,QAbstractItemView)
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
    try:
        data = load_data(run_dir)
    except Exception as error:
        QMessageBox.warning(parent, '结果无法读取', str(error))
        return
    dialog = QDialog(parent)
    dialog.setWindowTitle('MMPBSA 分析 · 能量分项与残基贡献')
    dialog.resize(1250, 950)
    layout = QVBoxLayout(dialog)
    label = QLabel(f"{run_dir}\n{len(data['energies'])} 帧；单位 kcal/mol。SD 是帧间离散程度。残基贡献不是突变自由能。")
    label.setWordWrap(True)
    layout.addWidget(label)
    if data['metadata'].get('method') == 'PB':
        warning = QLabel('PB 非极性表面积项未按残基分解，保留在 Delta 总能量中。ENEOPT=1 时 Delta 的 EEL 包含库仑与反应场；原生残基输出将两者分列。')
        warning.setWordWrap(True)
        layout.addWidget(warning)
    tabs = QTabWidget()
    layout.addWidget(tabs)
    def chart_tab(title, figure):
        widget = QWidget()
        box = QVBoxLayout(widget)
        canvas = FigureCanvasQTAgg(figure)
        box.addWidget(NavigationToolbar2QT(canvas, widget))
        box.addWidget(canvas)
        tabs.addTab(widget, title)
        return widget, box, canvas
    chart_tab('Delta 能量分项', energy_figure(data))
    chart_tab('逐帧能量', time_figure(data))
    for token in ('TDC', 'SDC', 'BDC'):
        if not any(row['token'] == token for row in data['summary']):
            continue
        widget, box, canvas = chart_tab(token + ' 残基贡献', residue_figure(data, token))
        controls = QHBoxLayout()
        count = QSpinBox();count.setRange(1, 200);count.setValue(20)
        component = QComboBox();component.addItems(['total', 'internal', 'vdw', 'eel', 'polar', 'nonpolar'])
        role = QComboBox();role.addItem('全部', 'all');role.addItem('受体', 'receptor');role.addItem('配体', 'ligand')
        search = QLineEdit();search.setPlaceholderText('链/残基或 AMBER 编号')
        update = QPushButton('更新图形')
        for obj in (QLabel('显示前 N 个'), count, component, role, search, update):controls.addWidget(obj)
        box.insertLayout(0, controls)
        def refresh(_=False, tok=token, n=count, term=component, mol=role, query=search, cv=canvas, container=box, owner=widget):
            try:
                figure = residue_figure(data, tok, term.currentText(), n.value(), mol.currentData(), query.text())
                # Keep the same canvas/toolbar object so toolbar Save uses the new figure.
                cv.figure.clear()
                cv.figure = figure
                figure.set_canvas(cv)
                ratio=cv.device_pixel_ratio
                figure.set_size_inches(cv.width()*ratio/figure.dpi,cv.height()*ratio/figure.dpi,forward=False)
                cv.draw()
                for toolbar in owner.findChildren(NavigationToolbar2QT):toolbar.update()
            except Exception as error:QMessageBox.warning(dialog, '图形无法更新', str(error))
        update.clicked.connect(refresh)
    table = QTableWidget()
    table.setEditTriggers(QAbstractItemView.NoEditTriggers)
    rows = data['summary']
    if rows:
        columns = list(rows[0])
        table.setColumnCount(len(columns));table.setHorizontalHeaderLabels(columns);table.setRowCount(len(rows))
        for i, row in enumerate(rows):
            for j, key in enumerate(columns):table.setItem(i, j, QTableWidgetItem(str(row[key])))
        table.setSortingEnabled(True)
    tabs.addTab(table, '完整残基数据表')
    buttons = QHBoxLayout()
    export = QPushButton('导出全部图和数据…')
    close = QPushButton('关闭')
    buttons.addWidget(export);buttons.addStretch();buttons.addWidget(close)
    layout.addLayout(buttons)
    def save():
        destination = QFileDialog.getExistingDirectory(dialog, '选择图表导出目录', str(run_dir))
        if destination:
            try:
                export_all(run_dir, destination)
                QMessageBox.information(dialog, '已导出', str(destination))
            except Exception as error:QMessageBox.warning(dialog, '导出失败', str(error))
    export.clicked.connect(save);close.clicked.connect(dialog.accept)
    dialog.exec()
