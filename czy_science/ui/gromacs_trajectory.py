"""Native View trajectory tools, loaded by the isolated View bridge."""
from __future__ import annotations

import json
from pathlib import Path
import threading

# Legacy AIDD loads this authoritative file by path rather than as a package.
import sys
_shared_root=str(Path(__file__).resolve().parents[2])
if _shared_root not in sys.path:sys.path.insert(0,_shared_root)

from PySide6.QtCore import QThread, Signal, Qt
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDialog, QFileDialog, QFormLayout,
    QGridLayout, QGroupBox, QHBoxLayout, QLabel, QLineEdit, QListWidget, QListWidgetItem,
    QMenu, QMessageBox, QPlainTextEdit, QProgressBar, QPushButton, QVBoxLayout)


class Worker(QThread):
    output = Signal(str)
    succeeded = Signal(object)
    failed = Signal(str)

    def __init__(self, backend, values, parent):
        super().__init__(parent)
        self.backend, self.values = backend, values
        self.cancel_event = threading.Event()

    def run(self):
        try:
            result = self.backend.execute(**self.values, emit=self.output.emit, cancel=self.cancel_event)
            self.succeeded.emit(result)
        except Exception as exc:
            self.failed.emit(str(exc))


def summary_text(check):
    return (f"原子数：{check['atoms']}；坐标帧：{check['frames']}；"
            f"时间：{check['first_ps']/1000:g}–{check['last_ps']/1000:g} ns；"
            f"帧间隔：{check['timestep_ps']:g} ps；盒子帧：{check['box_frames']}")


class TrajectoryDialog(QDialog):
    def __init__(self, controller):
        super().__init__(controller.window)
        self.controller, self.backend = controller, controller.backend
        self.project = controller.project()
        self.setObjectName('trajectory_preprocessing_dialog')
        self.setWindowTitle('轨迹检查与预处理')
        self.setWindowModality(Qt.WindowModal)
        self.resize(1030, 800)
        self.worker = None
        self.result = None
        self._task_result = None
        layout = QVBoxLayout(self)
        intro = QLabel('检查 TPR/轨迹原子数与时间范围，生成分子完整化、居中的独立轨迹，再选择用于后续分析。原始文件保持原位。')
        intro.setWordWrap(True)
        layout.addWidget(intro)
        form = QFormLayout()
        self.fields = {}
        self.path_buttons = []
        active = controller.selection(quiet=True)
        defaults = dict(tpr=self.project/'md.tpr', trajectory=self.project/'md.xtc',
                        index=controller.window.analysis_index_input.text().strip() or self.project/'index.ndx',
                        output_parent=self.project/'analysis/trajectory_preprocessing')
        if active:
            defaults.update({name: active['files'][name]['path'] for name in ('tpr', 'trajectory', 'index')})
        for key, title in [('tpr', '匹配的 TPR'), ('trajectory', '输入轨迹 XTC/TRR/TNG'),
                           ('index', '分组 index.ndx'), ('output_parent', '新结果保存位置')]:
            row = QHBoxLayout()
            field = QLineEdit(str(defaults[key])); field.setObjectName('trajectory_' + key)
            field.textEdited.connect(lambda *_: self.invalidate_result())
            browse = QPushButton('选择…')
            self.path_buttons.append(browse)
            browse.clicked.connect(lambda checked=False, key=key: self.browse(key))
            row.addWidget(field); row.addWidget(browse)
            form.addRow(title, row)
            self.fields[key] = field
        layout.addLayout(form)
        actions = QHBoxLayout()
        self.inspect_button = QPushButton('检查输入轨迹')
        self.index_button = QPushButton('读取 / 生成分组')
        self.inspect_button.clicked.connect(lambda: self.start('inspect'))
        self.index_button.clicked.connect(self.read_or_generate_index)
        actions.addWidget(self.inspect_button); actions.addWidget(self.index_button); actions.addStretch()
        layout.addLayout(actions)
        settings = QGroupBox('预处理设置')
        grid = QGridLayout(settings)
        self.whole = QCheckBox('分子完整化（whole）'); self.whole.setChecked(True)
        self.center = QCheckBox('蛋白 / 受体居中（mol + center）'); self.center.setChecked(True)
        self.center_group = QComboBox(); self.center_group.setObjectName('trajectory_center_group')
        self.output_group = QComboBox(); self.output_group.setObjectName('trajectory_output_group')
        self.output_group.setToolTip('保留全部原子及原始顺序，使新轨迹继续匹配现有 TPR、index 和 MMPBSA 拓扑。')
        self.center.toggled.connect(self.center_group.setEnabled)
        grid.addWidget(self.whole, 0, 0, 1, 2)
        grid.addWidget(self.center, 1, 0, 1, 2)
        grid.addWidget(QLabel('居中组'), 2, 0); grid.addWidget(self.center_group, 2, 1)
        grid.addWidget(QLabel('输出组（全体系、原始顺序）'), 3, 0); grid.addWidget(self.output_group, 3, 1)
        note = QLabel('保留全部帧和原时间。居中采用 compact 盒子表示；本窗口不旋转拟合、不截取平衡区间。')
        note.setWordWrap(True); grid.addWidget(note, 4, 0, 1, 2)
        layout.addWidget(settings)
        self.settings_group = settings
        self.result_summary = QLabel('尚未检查。TPR 与轨迹应来自同一次模拟；原子数一致只是匹配检查的一部分。')
        self.result_summary.setWordWrap(True); self.result_summary.setTextInteractionFlags(Qt.TextSelectableByMouse)
        layout.addWidget(self.result_summary)
        row = QHBoxLayout()
        self.run_button = QPushButton('运行预处理并复查')
        self.stop_button = QPushButton('停止'); self.stop_button.setEnabled(False)
        self.run_button.clicked.connect(lambda: self.start('prepare'))
        self.stop_button.clicked.connect(self.stop)
        row.addWidget(self.run_button); row.addWidget(self.stop_button); row.addStretch()
        layout.addLayout(row)
        self.progress = QProgressBar(); self.progress.setRange(0, 1); self.progress.setValue(0)
        layout.addWidget(self.progress)
        self.log = QPlainTextEdit(); self.log.setReadOnly(True); self.log.setObjectName('trajectory_log')
        layout.addWidget(self.log, 1)
        self.update_mmpbsa = QCheckBox('采用时同步更新 GROMACS MMPBSA 的 TPR / 轨迹 / index 输入')
        self.update_mmpbsa.setChecked(True)
        layout.addWidget(self.update_mmpbsa)
        buttons = QHBoxLayout()
        self.view_button = QPushButton('在查看器中查看结果'); self.view_button.setEnabled(False)
        self.adopt_button = QPushButton('用于后续分析'); self.adopt_button.setEnabled(False)
        self.restore_button = QPushButton('恢复原始分析输入')
        self.close_button = QPushButton('关闭')
        self.view_button.clicked.connect(self.view)
        self.adopt_button.clicked.connect(self.adopt)
        self.restore_button.clicked.connect(self.restore)
        self.close_button.clicked.connect(self.close)
        for button in (self.view_button, self.adopt_button, self.restore_button, self.close_button):
            buttons.addWidget(button)
        layout.addLayout(buttons)
        self.controls = [self.inspect_button, self.index_button, self.run_button, settings,
                         self.restore_button, self.close_button, self.update_mmpbsa,
                         *self.fields.values(), *self.path_buttons]
        self.whole.toggled.connect(lambda *_: self.invalidate_result())
        self.center.toggled.connect(lambda *_: self.invalidate_result())
        self.center_group.activated.connect(lambda *_: self.invalidate_result())
        self.output_group.activated.connect(lambda *_: self.invalidate_result())
        self.load_groups(quiet=True)

    def browse(self, key):
        if key == 'output_parent':
            path = QFileDialog.getExistingDirectory(self, '选择新结果保存位置', self.fields[key].text())
        else:
            path, _ = QFileDialog.getOpenFileName(self, '选择 ' + key, self.fields[key].text())
        if path:
            self.fields[key].setText(path)
            self.invalidate_result()
            if key == 'index':
                self.load_groups(quiet=True)

    def invalidate_result(self):
        self.result = None
        self.adopt_button.setEnabled(False); self.view_button.setEnabled(False)

    def load_groups(self, quiet=False):
        try:
            groups = self.backend.parse_index(self.fields['index'].text().strip())
            full = max(max(g['atoms']) for g in groups)
            self.center_group.clear(); self.output_group.clear()
            for group in groups:
                title = f"{group['id']} | {group['name']} | {group['atom_count']} atoms"
                self.center_group.addItem(title, group['id'])
                if group['atoms'] == list(range(1, full + 1)):
                    self.output_group.addItem(title, group['id'])
            chosen = next((g['id'] for g in groups if g['name'] == self.controller.window.receptor_group_input.text().strip()),
                          next((g['id'] for g in groups if g['name'] == 'Protein'), 0))
            self.center_group.setCurrentIndex(self.center_group.findData(chosen))
            if not self.output_group.count():
                raise ValueError('此 index 没有按原始顺序包含全体系的组，请读取/生成分组')
            return True
        except (OSError, ValueError) as exc:
            self.center_group.clear(); self.output_group.clear()
            if not quiet:
                self.result_summary.setText(str(exc))
            return False

    def read_or_generate_index(self):
        path = Path(self.fields['index'].text().strip())
        if path.is_file():
            if self.load_groups():
                self.result_summary.setText('已读取分组；输出组限定为全体系原始顺序。')
        else:
            self.start('index')

    def start(self, action):
        if self.controller.busy() or self.controller.window.runner.is_running():
            QMessageBox.information(self, '任务运行中', '请等待当前任务完成。')
            return
        if self.project != self.controller.project():
            QMessageBox.warning(self, '项目已切换', '请关闭此窗口并在当前项目重新打开。')
            return
        try:
            values = {key: field.text().strip() for key, field in self.fields.items()}
            for key in ('tpr', 'trajectory'):
                if not Path(values[key]).is_file():
                    raise ValueError('请选择存在的 ' + key + ' 文件')
            if action == 'prepare':
                # Re-read edited paths, so combo IDs cannot refer to an old index.
                old_center, old_output = self.center_group.currentData(), self.output_group.currentData()
                if not self.load_groups():
                    return
                if self.center_group.findData(old_center) >= 0:
                    self.center_group.setCurrentIndex(self.center_group.findData(old_center))
                if self.output_group.findData(old_output) >= 0:
                    self.output_group.setCurrentIndex(self.output_group.findData(old_output))
                if not (self.whole.isChecked() or self.center.isChecked()):
                    raise ValueError('请至少选择一种预处理操作')
            values.update(project=str(self.project), gmx=self.controller.window.gmx_path_input.text().strip() or 'gmx',
                          action=action, whole=self.whole.isChecked(), center=self.center.isChecked(),
                          center_id=self.center_group.currentData(), output_id=self.output_group.currentData())
            self.invalidate_result(); self._task_result = None
            self.worker = Worker(self.backend, values, self)
            self.worker.output.connect(self.append_log)
            self.worker.succeeded.connect(self.succeeded)
            self.worker.failed.connect(self.failed)
            self.worker.finished.connect(self.on_worker_finished)
            for control in self.controls:
                control.setEnabled(False)
            self.view_button.setEnabled(False); self.adopt_button.setEnabled(False)
            self.stop_button.setEnabled(True); self.progress.setRange(0, 0)
            self.result_summary.setText('正在执行：' + {'inspect': '检查输入轨迹', 'index': '生成分组', 'prepare': '预处理与输出复查'}[action])
            self.controller.set_busy(True)
            self.worker.start()
        except (OSError, ValueError) as exc:
            if self.controller.busy():self.controller.set_busy(False)
            for control in self.controls:control.setEnabled(True)
            QMessageBox.warning(self, '输入检查', str(exc))

    def append_log(self, text):
        self.log.appendPlainText(text.rstrip())
        self.controller.window.append_log(text)

    def succeeded(self, result):
        self._task_result = result
        receipt = result['receipt']
        if receipt['action'] == 'index':
            self.fields['index'].setText(receipt['index']); self.load_groups()
            self.result_summary.setText('分组生成成功。请选择居中组和全体系输出组。')
        elif receipt['action'] == 'inspect':
            self.result_summary.setText('输入检查完成。' + summary_text(receipt['source_check']))
        else:
            self.result = result
            self.result_summary.setText('文件与帧数复查通过。' + summary_text(receipt['output_check']) +
                '\n输出：' + receipt['output_files']['trajectory']['path'] +
                '\n可在查看器核对分子完整性和配体位置，再点击“用于后续分析”。')

    def failed(self, message):
        self.result_summary.setText(message)
        self.append_log('[ERROR] ' + message + '\n')

    def on_worker_finished(self):
        self.controller.set_busy(False)
        for control in self.controls:
            control.setEnabled(True)
        self.center_group.setEnabled(self.center.isChecked())
        self.stop_button.setEnabled(False); self.progress.setRange(0, 1)
        self.progress.setValue(1 if self._task_result else 0)
        self.view_button.setEnabled(bool(self.result)); self.adopt_button.setEnabled(bool(self.result))
        worker = self.worker; self.worker = None
        if worker:
            worker.deleteLater()

    def stop(self):
        if self.worker:
            self.worker.cancel_event.set()
            self.stop_button.setEnabled(False)
            self.result_summary.setText('正在停止；已有输出会保留，未完成结果不能用于分析。')

    def adopt(self):
        if self.result:
            try:
                self.controller.adopt(self.result['receipt_path'], self.update_mmpbsa.isChecked())
                self.result_summary.setText('已用于后续分析。' + summary_text(self.result['receipt']['output_check']) +
                    '\n当前轨迹：' + self.result['receipt']['output_files']['trajectory']['path'])
            except (OSError, ValueError, KeyError) as exc:
                QMessageBox.warning(self, '采用失败', str(exc))

    def restore(self):
        try:
            self.controller.restore(self.update_mmpbsa.isChecked())
            self.result_summary.setText('已恢复原始分析输入；处理结果保留。')
        except (OSError, ValueError, KeyError) as exc:
            QMessageBox.warning(self, '恢复失败', str(exc))

    def view(self):
        if self.result:
            self.controller.view(self.result['receipt']['output_files'])
            self.hide()

    def closeEvent(self, event):
        if self.worker and self.worker.isRunning():
            event.ignore()
        else:
            super().closeEvent(event)

    def reject(self):
        if not (self.worker and self.worker.isRunning()):
            super().reject()


class IndexDialog(QDialog):
    def __init__(self, controller, path):
        super().__init__(controller.window)
        self.controller, self.path = controller, Path(path)
        self.groups = controller.backend.parse_index(path)
        self.setObjectName('trajectory_index_inspector')
        self.setWindowTitle('index 组检查器'); self.resize(1000, 670)
        self.setWindowModality(Qt.WindowModal)
        layout = QVBoxLayout(self)
        self.summary = QLabel(); self.summary.setWordWrap(True)
        self.summary.setTextInteractionFlags(Qt.TextSelectableByMouse)
        layout.addWidget(self.summary)
        grid = QGridLayout()
        grid.addWidget(QLabel('左侧：选择受体（双击可应用）'), 0, 0)
        grid.addWidget(QLabel('右侧：选择配体 / 伙伴（双击可应用）'), 0, 1)
        self.left, self.right = QListWidget(), QListWidget()
        self.left.setObjectName('index_receptor_list'); self.right.setObjectName('index_partner_list')
        grid.addWidget(self.left, 1, 0); grid.addWidget(self.right, 1, 1)
        layout.addLayout(grid, 1)
        for group in self.groups:
            self.add_item(self.left, group)
        row = QHBoxLayout()
        self.receptor_button = QPushButton('左侧所选 → 受体')
        self.partner_button = QPushButton('右侧所选 → 配体/伙伴')
        self.close_button = QPushButton('关闭')
        self.receptor_button.clicked.connect(lambda: self.apply(True))
        self.partner_button.clicked.connect(lambda: self.apply(False))
        self.left.itemDoubleClicked.connect(lambda *_: self.apply(True))
        self.right.itemDoubleClicked.connect(lambda *_: self.apply(False))
        self.close_button.clicked.connect(self.close)
        row.addWidget(self.receptor_button); row.addWidget(self.partner_button); row.addStretch(); row.addWidget(self.close_button)
        layout.addLayout(row)
        self.select(self.left, controller.window.external_mmpbsa_receptor_id_input.text().strip(), 'Protein')
        self.refresh()

    def add_item(self, target, group):
        item = QListWidgetItem(f"{group['id']} | {group['name']} | {group['atom_count']} atoms")
        item.setData(Qt.UserRole, group['id']); target.addItem(item)

    def select(self, target, group_id, default):
        for row in range(target.count()):
            item = target.item(row)
            group = self.groups[item.data(Qt.UserRole)]
            if str(group['id']) == str(group_id) or (not group_id and group['name'] == default):
                target.setCurrentRow(row)
                return
        if target.count():
            target.setCurrentRow(0)

    def refresh(self):
        window = self.controller.window
        receptor_id = window.external_mmpbsa_receptor_id_input.text().strip()
        partner_id = window.external_mmpbsa_partner_id_input.text().strip()
        def label(gid):
            group = next((g for g in self.groups if str(g['id']) == gid), None)
            return f"{gid} | {group['name']} | {group['atom_count']} atoms" if group else '未设置'
        self.summary.setText(f'index：{self.path}\n当前受体：{label(receptor_id)}\n当前配体/伙伴：{label(partner_id)}')
        self.right.clear()
        receptor = next((g for g in self.groups if str(g['id']) == receptor_id), None)
        excluded = {'system', 'protein', 'protein-h', 'backbone', 'c-alpha', 'water', 'sol', 'wat',
                    'water_and_ions', 'non-water', 'non-protein', 'ions', 'ion', 'na', 'na+', 'cl', 'cl-', 'k', 'k+'}
        for group in self.groups:
            if group['name'].lower() in excluded:
                continue
            if receptor and set(group['atoms']) & set(receptor['atoms']):
                continue
            self.add_item(self.right, group)
        self.select(self.right, partner_id, 'LIG')

    def apply(self, receptor):
        window, backend = self.controller.window, self.controller.backend
        item = (self.left if receptor else self.right).currentItem()
        if item is None:
            QMessageBox.information(self, '请选择组', '请先在' + ('左' if receptor else '右') + '侧选择一个组。')
            return
        group = self.groups[item.data(Qt.UserRole)]
        other_id = (window.external_mmpbsa_partner_id_input if receptor else window.external_mmpbsa_receptor_id_input).text().strip()
        other = next((g for g in self.groups if str(g['id']) == other_id), None)
        if other and set(group['atoms']) & set(other['atoms']):
            QMessageBox.warning(self, '分组重叠', '受体与配体/伙伴必须是不重叠的原子组，请选择 Protein 与真实配体等独立分组。')
            return
        field = window.external_mmpbsa_receptor_id_input if receptor else window.external_mmpbsa_partner_id_input
        name_field = window.receptor_group_input if receptor else window.partner_group_input
        old, old_name = field.text(), name_field.text()
        try:
            field.setText(str(group['id'])); name_field.setText(group['name'])
            settings = self.controller.native.endpoint_support.default_settings(window)
            settings['index'] = str(self.path.resolve())
            backend.atomic_json(self.controller.project()/'analysis/mmpbsa_settings.json', settings)
        except (OSError, ValueError) as exc:
            field.setText(old); name_field.setText(old_name)
            QMessageBox.warning(self, '保存分组失败', str(exc))
            return
        window.append_log('[INFO] 已从' + ('左侧' if receptor else '右侧') + '设置' + ('受体：' if receptor else '配体/伙伴：') + item.text() + '\n')
        self.refresh()


class Controller:
    def __init__(self, window, native, backend):
        self.window, self.native, self.backend = window, native, backend
        self.dialog, self.index_dialog = None, None
        self._busy = False
        self._disabled = []
        profile = next(g for g in window.analysis_tab.findChildren(QGroupBox) if g.title() == '分析预设与索引')
        group = QGroupBox('轨迹检查与预处理', profile.parentWidget())
        group.setObjectName('trajectory_preprocessing_panel')
        layout = QVBoxLayout(group)
        self.open_button = QPushButton('打开轨迹检查与预处理…')
        self.open_button.clicked.connect(self.open)
        self.status = QLabel(); self.status.setWordWrap(True); self.status.setTextInteractionFlags(Qt.TextSelectableByMouse)
        layout.addWidget(self.open_button); layout.addWidget(self.status)
        profile.parentWidget().layout().insertWidget(0, group)
        file_menu = next((m for m in window.menuBar().findChildren(QMenu) if m.title() == '文件'), None)
        if file_menu:
            self.menu_action = file_menu.addAction('轨迹检查与预处理…')
            self.menu_action.triggered.connect(self.open)
        window.inspect_index_button.clicked.disconnect()
        window.inspect_index_button.clicked.connect(self.open_index)
        window.show_index_group_inspector = self.open_index
        original_items = window.command_builder.analysis_command_items
        def items():
            return backend.bind_commands(original_items(), self.selection())
        window.command_builder.analysis_command_items = items
        original_run = window.run_analysis_stage
        def run():
            if self.busy():
                QMessageBox.information(window, '任务运行中', '请等待轨迹预处理完成。'); return
            try:
                active = self.selection()
                if active:
                    self._ensure_active_index(active)
                    self.backend.atomic_json(self.project()/'analysis/last_analysis_trajectory.json', active)
                    window.append_log('[INFO] 本轮分析轨迹：' + active['files']['trajectory']['path'] + '\n')
            except (OSError, ValueError, KeyError) as exc:
                QMessageBox.warning(window, '分析输入不可用', str(exc)); return
            return original_run()
        window.run_analysis_button.clicked.disconnect()
        window.run_analysis_stage = run
        window.run_analysis_button.clicked.connect(run)
        # The command builder is shared by expert analysis and the stage workflow.
        original_validate = window._validate_analysis_ready
        def validate():
            try:
                active = self.selection()
                if active:
                    self._ensure_active_index(active)
                    return self.validate_active(active)
            except (OSError, ValueError, KeyError) as exc:
                QMessageBox.warning(window, '分析输入不可用', str(exc)); return None
            return original_validate()
        window._validate_analysis_ready = validate
        original_apply = window.apply_config
        def apply_config(cfg):
            result = original_apply(cfg)
            self.load_saved_groups()
            self.refresh_status()
            return result
        window.apply_config = apply_config
        self.load_saved_groups()
        self.refresh_status()
        window.project_path_input.textChanged.connect(self.refresh_status)

    def project(self):
        text = self.window.project_path_input.text().strip()
        if not text:
            raise ValueError('请先打开已有 GROMACS 项目')
        return Path(text).expanduser().resolve()

    def selection(self, quiet=False):
        try:
            return self.backend.current_selection(self.project())
        except (OSError, ValueError, KeyError):
            if quiet:
                return None
            raise

    def refresh_status(self, *_):
        try:
            selected = self.selection()
            self.status.setText(('当前分析轨迹：' + selected['files']['trajectory']['path']) if selected else '当前分析轨迹：项目 md.xtc（原始输入）')
        except (OSError, ValueError, KeyError) as exc:
            self.status.setText('当前分析轨迹不可用：' + str(exc))

    def load_saved_groups(self):
        try:
            path = self.project()/'analysis/mmpbsa_settings.json'
            if not path.is_file():
                return
            settings = json.loads(path.read_text())
            if settings.get('backend') != 'gromacs':
                return
            selected = self.selection(quiet=True)
            index = selected['files']['index']['path'] if selected else settings.get('index')
            if not index or not Path(index).is_file():
                return
            source = self.backend.parse_index(settings['index'])
            groups = self.backend.parse_index(index)
            for key, id_field, name_field in [
                ('receptor_id', self.window.external_mmpbsa_receptor_id_input, self.window.receptor_group_input),
                ('ligand_id', self.window.external_mmpbsa_partner_id_input, self.window.partner_group_input)]:
                gid = self.backend.remap_group(source, groups, settings.get(key, ''))
                if gid:
                    id_field.setText(gid)
                    name_field.setText(groups[int(gid)]['name'])
            if selected:
                self.window.analysis_index_input.setText(index)
        except (OSError, ValueError, KeyError) as exc:
            self.window.append_log('[WARN] 无法恢复已保存分组：' + str(exc) + '\n')

    def validate_active(self, active):
        window = self.window
        if (window.analysis_energy_checkbox.isChecked() or window.analysis_interaction_energy_checkbox.isChecked()) and not (self.project()/'md.edr').is_file():
            raise ValueError('当前项目缺少能量分析需要的 md.edr')
        index = window._ensure_index_file_for_tools()
        if index is None:
            return None
        names = {g['name'] for g in self.backend.parse_index(index)}
        receptor = window.receptor_group_input.text().strip() or 'Protein'
        partner = window.partner_group_input.text().strip() or 'Ligand'
        complex_group = window.complex_group_input.text().strip() or 'Complex'
        needed = set()
        for prefix, name in [('receptor', receptor), ('partner', partner), ('complex', complex_group)]:
            kinds = ['rmsd', 'gyrate'] + (['rmsf'] if prefix != 'complex' else [])
            if any(getattr(window, f'analysis_{prefix}_{kind}_checkbox').isChecked() for kind in kinds) or getattr(window, f'analysis_sasa_{prefix}_checkbox').isChecked():
                needed.add(name)
        if any(getattr(window, 'analysis_'+suffix+'_checkbox').isChecked() for suffix in ['distance', 'hbond_num', 'hbond_occ']):
            needed.update([receptor, partner])
        if window.analysis_buried_sasa_checkbox.isChecked():
            needed.update([receptor, partner, complex_group])
        if window.analysis_pca_checkbox.isChecked() or window.analysis_fel_checkbox.isChecked():
            needed.add(window.pca_group_input.text().strip() or receptor)
        if window.analysis_bfactor_checkbox.isChecked():
            needed.add(window.bfactor_group_input.text().strip() or receptor)
        if window.analysis_snapshots_checkbox.isChecked():
            needed.add(window.snapshot_group_input.text().strip() or 'System')
            times = self.native.parse_snapshot_times_ns(window.snapshot_times_input.text())
            first, last = active['check']['first_ps'], active['check']['last_ps']
            if any(not first-1e-4 <= value*1000 <= last+1e-4 for _, value in times):
                raise ValueError(f'快照时间超出采用轨迹的实际范围 {first/1000:g}–{last/1000:g} ns')
        if complex_group in needed and complex_group not in names and receptor in names and partner in names:
            index = window._ensure_analysis_groups_index()
            if index is None:
                return None
            names = {g['name'] for g in self.backend.parse_index(index)}
        absent = sorted(needed - names)
        if absent:
            raise ValueError('所选分析缺少分组：' + '、'.join(absent))
        return index

    def busy(self):
        return self._busy

    def set_busy(self, state):
        from czy_workbench.execution import ProjectLock
        if not hasattr(self,'resource_lock'):self.resource_lock=ProjectLock()
        if state and not self.resource_lock.acquire(self.project()):raise ValueError('已有本地计算运行中，请等待完成或停止')
        if not state:self.resource_lock.release()
        self._busy = state
        if state:
            for name in ('run_analysis_button', 'run_pipeline_button', 'run_button', 'docking_oneclick_button',
                         'run_external_mmpbsa_button'):
                control = getattr(self.window, name, None)
                if control:
                    self._disabled.append((control, control.isEnabled())); control.setEnabled(False)
        else:
            for control, enabled in self._disabled:
                control.setEnabled(enabled)
            self._disabled.clear()

    def open(self):
        try:
            if not self.project().is_dir():
                raise ValueError('请先打开已有 GROMACS 项目')
            if self.dialog and self.dialog.isVisible():
                self.dialog.raise_(); return
            if self.dialog and self.dialog.worker:
                self.dialog.show(); self.dialog.raise_(); return
            self.dialog = TrajectoryDialog(self)
            self.dialog.show()
        except (OSError, ValueError, KeyError) as exc:
            QMessageBox.warning(self.window, '轨迹输入', str(exc))

    def open_index(self):
        if self.busy():
            return
        path = self.window._ensure_index_file_for_tools()
        if path:
            try:
                self.index_dialog = IndexDialog(self, path); self.index_dialog.show()
            except (OSError, ValueError) as exc:
                QMessageBox.warning(self.window, 'index 读取失败', str(exc))

    def _ensure_active_index(self, active):
        path = self.window.analysis_index_input.text().strip()
        if not path:
            self.window.analysis_index_input.setText(active['files']['index']['path'])
        elif not Path(path).is_file():
            raise ValueError('当前分析 index 已不存在，请重新选择')
        else:
            groups = self.backend.parse_index(path)
            if max(max(g['atoms']) for g in groups) > active['check']['atoms']:
                raise ValueError('当前分析 index 与采用的轨迹原子数不匹配')

    def _set_input_groups(self, new_index):
        window = self.window
        old_index = window.analysis_index_input.text().strip() or str(self.project()/'index.ndx')
        try:
            old_groups = self.backend.parse_index(old_index)
        except (OSError, ValueError):
            old_groups = []
        new_groups = self.backend.parse_index(new_index)
        for field in (window.external_mmpbsa_receptor_id_input, window.external_mmpbsa_partner_id_input):
            field.setText(self.backend.remap_group(old_groups, new_groups, field.text().strip()))
        window.analysis_index_input.setText(str(new_index))

    def adopt(self, receipt_path, update_mmpbsa):
        active = self.backend.adopt(self.project(), receipt_path)
        self._set_input_groups(active['files']['index']['path'])
        if update_mmpbsa:
            self.sync_mmpbsa(active['files'])
        self.refresh_status()
        self.window.append_log('[INFO] 已采用预处理轨迹：' + active['files']['trajectory']['path'] + '\n')

    def sync_mmpbsa(self, files):
        settings = self.native.endpoint_support.default_settings(self.window)
        if settings.get('backend') != 'gromacs':
            self.window.append_log('[INFO] 当前 MMPBSA 为 AMBER 后端，保留其独立输入。\n'); return
        settings.update({key: files[key]['path'] for key in ('tpr', 'trajectory', 'index')})
        self.backend.atomic_json(self.project()/'analysis/mmpbsa_settings.json', settings)

    def restore(self, update_mmpbsa):
        project = self.project()
        self.backend.restore(project)
        index = project/'index.ndx'
        if index.is_file():
            self._set_input_groups(index)
        if update_mmpbsa:
            files = {name: dict(path=str(project/path)) for name, path in [('tpr', 'md.tpr'), ('trajectory', 'md.xtc'), ('index', 'index.ndx')]}
            if all(Path(record['path']).is_file() for record in files.values()):
                self.sync_mmpbsa(files)
        self.refresh_status()
        self.window.append_log('[INFO] 已恢复原始分析输入；预处理结果保持原位。\n')

    def view(self, files):
        self.window.viewer_primary_struct_input.setText(files['reference']['path'])
        self.window.viewer_primary_traj_input.setText(files['trajectory']['path'])
        self.window.tabs.setCurrentWidget(self.window.viewer_tab)


def install(window, native, backend):
    from czy_science.interfaces import require_shared
    require_shared()
    return Controller(window, native, backend)
