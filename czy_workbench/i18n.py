"""Extend the native presentation adapter without translating scientific values."""
import json
from pathlib import Path
import re
from PySide6.QtCore import Qt,QTimer
from PySide6.QtWidgets import QTreeWidget,QTreeWidgetItemIterator,QTableWidget

ROLE=int(Qt.UserRole)+640


def install(window):
    def attach():
        presentation=getattr(window,'presentation',None)
        if presentation is None:
            QTimer.singleShot(250,attach);return
        if getattr(presentation,'_molcpmpass_i18n',False):return
        presentation._molcpmpass_i18n=True
        catalog=json.loads(Path(__file__).with_name('translations_en.json').read_text(encoding='utf-8'))
        presentation.catalog.update(catalog)
        original_english=presentation.english
        original_apply=presentation.apply
        atom_headers=list(window.workbench.structure.model.headers)
        def english(text):
            if text in catalog:return catalog[text]
            if text.endswith('\n') and text.rstrip('\n') in catalog:
                return catalog[text.rstrip('\n')]+text[len(text.rstrip('\n')):]
            match=re.fullmatch(r'(?:(.*) · )?(\d+) 对原子距离偏离默认构建参考',text)
            if match:
                suffix=(f'{match[2]} atom-pair distance differs'if match[2]=='1'else f'{match[2]} atom-pair distances differ')+' from the default construction reference'
                return english(match[1])+' · '+suffix if match[1]else suffix
            fragment_scope='片段间位置仅用于构建，尚未进行相互作用能量优化'
            for scope in (fragment_scope,'立体标签按当前三维坐标更新；此操作未执行能量优化。',
                          '仅调整原子顺序，坐标和连接保持不变；旧计算保留原始编号。'):
                if text.endswith(' · '+scope):
                    return english(text[:-len(scope)-3])+' · '+catalog[scope]
            failure_prefix='几何优化未完成，未采用结果。\n'
            if text.startswith(failure_prefix):return english(failure_prefix[:-1])+'\n'+english(text[len(failure_prefix):])
            match=re.fullmatch(r'几何整理 · 无量纲偏差 (\S+) → (\S+) · (.*)',text)
            if match:return f'Geometry cleanup · dimensionless deviation {match[1]} → {match[2]} · '+english(match[3])
            match=re.fullmatch(r'三维生成 · 补入 (\d+) 个氢原子 · 约束 (\d+) 项 · (.*)',text)
            if match:
                hydrogen='H atom' if match[1]=='1' else 'H atoms'
                constraint='constraint' if match[2]=='1' else 'constraints'
                return f'3D generation · {match[1]} {hydrogen} added · {match[2]} {constraint} · '+' · '.join('; '.join(english(q) for q in p.split('；')) for p in match[3].split(' · '))
            match=re.fullmatch(r'(\d+) 处指定距离超出几何参考区间',text)
            if match:return (f'{match[1]} specified distance lies' if match[1]=='1' else f'{match[1]} specified distances lie')+' outside the geometric reference intervals'
            translated=original_english(text)
            if translated!=text:
                if text.startswith('GPU 后端：'):
                    translated=translated.replace('（GPU 已启用）',' (GPU enabled)').replace('（当前命令按 CPU 模式运行）',' (CPU mode)')
                return translated
            if text.startswith('选择 ') and text[3:] in catalog:return 'Choose '+catalog[text[3:]]
            for source,target in [('片段 · ','Fragment · '),('配体 · ','Ligand · ')]:
                if text.startswith(source):return target+english(text[len(source):])
            match=re.fullmatch(r'(\d+ · [A-Za-z]+) · 已定义位点',text)
            if match:return match[1]+' · sites defined'
            match=re.fullmatch(r'当前选中 (\d+) 个原子，变换范围包含 (\d+) 个原子。',text)
            if match:return f'Selected {match[1]} atoms; transformation scope contains {match[2]} atoms.'
            match=re.fullmatch(r'(\d+) 维 · 共 (\d+) 点；每点同时满足其他固定内坐标与冻结原子。',text)
            if match:return f'{match[1]} dimensions; {match[2]} grid points. Other fixed coordinates and frozen atoms apply at every point.'
            match=re.fullmatch(r'多端口刚体接入不兼容：位置残差 ([^ ]+) Å，方向偏差 ([^°]+)°；未拉伸片段\s*',text)
            if match:return f'Incompatible rigid port fit: anchor residual {match[1]} Å; direction error {match[2]}°. The fragment was not stretched.'
            if text.startswith('分子模拟工作台 · v'):return text.replace('分子模拟工作台 · v','Molecular Workbench · v',1)
            if text.startswith('CZY MolCpmpass · 分子模拟工作台 v'):return text.replace('分子模拟工作台','Molecular Workbench',1)
            if text.startswith('分子建模与模拟 · v'):return text.replace('分子建模与模拟','Molecular Modeling and Simulation',1)
            if text.startswith('CZY MolCpmpass · 分子建模与模拟 v'):return text.replace('分子建模与模拟','Molecular Modeling and Simulation',1)
            if text.startswith('环境检测：'):
                body=text[len('环境检测：'):]
                for source in ['GROMACS（现有 MD）','分子编辑后端（RDKit）','PyMOL 开源版',
                               'GROMACS–CP2K（QM GPU）','CP2K（GPU）','化学计算环境']:
                    body=body.replace(source,catalog.get(source,source))
                return 'Environment: '+body
            for source,target in [('已导出：','Exported: '),('已另存：','Saved: '),('来源：','Source: '),
                                  ('当前项目：','Current project: '),('已打开：','Opened: ')]:
                if text.startswith(source):return target+text[len(source):]
            match=re.fullmatch(r'(.*) · (\d+) 原子 · QM 选择 (\d+) 原子；索引采用当前文件原子顺序。(.*)',text)
            if match:
                source=catalog.get(match[1],match[1]);return f'{source} · {match[2]} atoms · QM selection: {match[3]} atoms; indices follow the loaded file order.'+match[4].replace('；手性：','; stereochemistry: ')
            match=re.fullmatch(r'(.*) · (\d+) 原子 · QM (\d+)(.*)',text)
            if match:return f'{catalog.get(match[1],match[1])} · {match[2]} atoms · QM {match[3]}'+match[4].replace('已收敛','converged').replace('未收敛','not converged')
            match=re.fullmatch(r'原子 (\d+)：([^ ]+) · (质量 [\d.]+ u|质量未登记)（(.*)）',text)
            if match:
                mass=match[3].replace('质量未登记','unregistered mass').replace('质量 ','mass ')
                convention=match[4].replace('未指定核素，元素表默认','unspecified nuclide; element-table default').replace('核素表','tabulated nuclide')
                return f'Atom {match[1]}: {match[2]} · {mass} ({convention})'
            match=re.fullmatch(r'原子 (.*)：(.*)',text)
            if match:return 'Atoms '+match[1]+': '+match[2].replace('（二面角）',' (torsion)').replace('坐标视图，未解析核素信息','coordinate view; nuclide data unavailable')
            match=re.fullmatch(r'当前分子：(.*) · (\d+) 原子 · 形式电荷 ([-\d]+) · 冻结 (\d+)',text)
            if match:return f'Current molecule: {match[1]} · {match[2]} atoms · formal charge {match[3]} · frozen {match[4]}'
            if text.endswith(' 使用说明'):return text[:-5]+' User Guide'
            return text
        presentation.english=english
        def field(item):
            current=item.text(0) if isinstance(item,object) and isinstance(item,QTreeWidgetItem) else item.text()
            state=item.data(0,ROLE) if isinstance(item,QTreeWidgetItem) else item.data(ROLE)
            source=state['source'] if isinstance(state,dict) and current==state['target'] else current
            target=english(source) if presentation.language=='en' else source
            state={'source':source,'target':target}
            if isinstance(item,QTreeWidgetItem):item.setData(0,ROLE,state);item.setText(0,target)
            else:item.setData(ROLE,state);item.setText(target)
        from PySide6.QtWidgets import QTreeWidgetItem
        def apply():
            original_apply()
            studio=getattr(window.workbench,'molecular_workspace',None)
            dialog=getattr(studio,'fragment_dialog',None) if studio else None
            if dialog and dialog.isVisible():dialog.retranslate(presentation.language)
            catalog=getattr(studio,'fragment_library_dialog',None) if studio else None
            if catalog:catalog.retranslate(presentation.language)
            geometry=getattr(studio,'geometry_dialog',None) if studio else None
            if geometry and geometry.isVisible():geometry.retranslate()
            scan=getattr(studio,'scan_options_dialog',None) if studio else None
            if scan and scan.isVisible():scan.retranslate()
            if studio:studio.refresh_coordinate_controls()
            if studio:
                for name in ['optimize_selection_action','optimize_outside_action','geometry_cleanup_button',
                             'cleanup_all_action','cleanup_selection_action','cleanup_outside_action']:
                    action=getattr(studio,name,None)
                    source=getattr(action,'_molecular_scope_tooltip',None)
                    if source:action.setToolTip(english(source) if presentation.language=='en' else source)
            if studio and studio.canvas.language!=presentation.language:
                studio.canvas.language=presentation.language
                studio.charge.setPrefix('Formal charge ' if presentation.language=='en' else '形式电荷 ')
                studio.selection_changed()
            for tree in [window.workbench.navigation]:
                iterator=QTreeWidgetItemIterator(tree)
                while iterator.value():field(iterator.value());iterator+=1
            for table in [window.workbench.settings.table,window.workbench.task_table]:
                for row in range(table.rowCount()):
                    for col in ([0,1] if table is window.workbench.settings.table else [2]):
                        item=table.item(row,col)
                        if item:field(item)
            model=window.workbench.structure.model
            model.headers=[english(s) for s in atom_headers] if presentation.language=='en' else list(atom_headers)
            model.headerDataChanged.emit(Qt.Horizontal,0,len(model.headers)-1)
            web=window.workbench.structure.web
            if web:
                message='Open a structure to view it; click an atom to locate its table row.' if presentation.language=='en' else '打开结构后显示三维模型；单击原子定位表格。'
                web.page().runJavaScript('if(!window.loaded){let s=document.getElementById("status");if(s)s.textContent='+json.dumps(message)+';}')
        presentation.apply=apply
        apply()
    QTimer.singleShot(0,attach)
