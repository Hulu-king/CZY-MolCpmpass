# CZY MolCpmpass 0.12.0.dev2

新增从空白开始的鼠标建模：放原子、画键、接支链、闭环、环模板、替换和删除，三维接入原子时补氢。无需先输入 SMILES 或选择项目目录。详见 MANUAL-BUILDING-0.12.txt；本轮测试与截图见 exports/manual_builder_20261104/。“专家模式”已改为“进阶模式”，菜单和提示作了简化。

## 0.12.0.dev1 功能记录

0.12.0.dev1 增加了二维/三维模型、片段接枝、冻结原子的力场优化、构象比较、Gaussian/ORCA 输入准备、CP2K 分子实算及几何回读、量化输出读取和 MD 配体交接。分子档案可保留原子身份、约束与输入设置。该版说明见 MOLECULAR-FUSION-0.12.txt；源码研究见 ESTER-DEEP-REVIEW-20261104.txt；该版验证见 exports/molecular_fusion_20261104/。

本开发版已验证核心流程，尚不等同于 Ester 全部模块或 Gaussian 全功能。xTB、复杂反应路径向导、轨道/ESP/NTO、完整振动动画和周期建模仍未补齐。0.11.1 桌面交互补丁及其历史证据保留。

## 0.11.0 基线说明（保留）

0.11.0 版的实际修改与操作见 RELEASE-0.11.0.md。逐条工程验收见 PLAN-ACCEPTANCE-0.11.0.json；逐功能六层状态见 FEATURE-MATRIX-0.11.0.json/CSV。0.10.0 的“全计划最终完成”旧结论已撤回，更正及历史说明保留。

正常启动使用 `/home/rog/.local/bin/czy-molcpmpass`。安装权威位置 `/home/rog/.local/opt/czy-molcpmpass`；旧 `/opt/czy-gromacs-view` 与 `/media/Project/Ubuntu/Python/CZY Gromacs View` 保留兼容链接。当前树不是 Git 仓库，不能推定它是上游开发仓库。

既有 MD、结构、对接构象导入、Vina 搜索、量化/QM/MM、PLUMED、轨迹、端点与报告入口保留；各自真实执行、数值基准和科研适用性不一概判为通过。当前优先桌面端，不开发网站、支付或 GPT API。

任务页新增功能矩阵、科研审核证据和依赖核验。新旧执行器逐步核验产物，同一用户本地模拟互斥。新配置读取兼容旧文件，显式保存产生修订。详细接口与模型示例见 INTERFACES-0.11.0.md，回退见 ROLLBACK.md，验证见 VALIDATION.md。更早 0.8.1 功能使用说明保存在 README-historical-0.10.0.md 中，版本状态以本文件为准。
