# v0.7.1 界面可读性修复

日期：2026-10-29。

## 修复内容

- 将仅作用于工作台根控件的局部样式，改为在创建原有页面前安装完整的应用调色板与样式。旧分析页面、滚动区域、动态弹窗、菜单及下拉列表统一使用浅色内容背景和深色文字；保留深色侧边导航。
- 为正常、失焦及不可用状态分别设置可读的文字/背景颜色。
- 取消“当前运行环境”的 190 像素高度上限，使其根据标签和按钮内容分配高度；窗口空间不足时由外层滚动显示。
- 为组件列表保留最小高度，并让组件名与状态列根据内容调整宽度。
- 版本号更新为 0.7.1，计算后端和科学计算设置未修改。

## 验证

通过原有桌面 bridge 启动测试窗口，覆盖原来的六个页面、新工作区、分析列表下部、独立弹窗、菜单和下拉列表。21 个截图/状态检查通过；对抽样的可见文字和实际渲染背景进行对比检查，未再发现低对比项。

“刷新环境检测”和“查看扩展状态”两个按钮均实际点击通过。普通字体下，按钮高度由修复前的 19 像素恢复为 36 像素；放大到 16 pt 时按钮自动增高至 45 像素，字高 25 像素，文字没有被上下裁切。另检查 1280×800 窗口布局。

本次仅验证界面，不重新运行 MD/QM/MM。组件表的显示测试使用已有后端探测结果作为界面测试数据；9 项现有文件/执行契约测试仍通过。

可复核文件：

- tests/workbench/theme_regression.py
- exports/theme_validation/before/result.json
- exports/theme_validation/after/result.json
- exports/theme_validation/after/normal_settings_bottom.png
- exports/theme_validation/after/analysis_complex_rmsd_checkbox.png
- exports/theme_validation/release-files.json

修复前源文件备份：backups/20261029_140107_theme_fix。用户的研究数据与运行中的旧窗口没有被修改或关闭；重新打开软件后加载新界面，窗口标题显示 v0.7.1。
