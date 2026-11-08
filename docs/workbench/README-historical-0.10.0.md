【2026-10-31 更正】v0.10.0 尚未完成原始完善计划的全部要求。“最终版/29项代表全计划完成”的表述撤回。此前测试通过记录仍有效；缺口见 ORIGINAL-PLAN-AUDIT-0.10.0.json。

当前版本 0.10.0。本次桌面工程完善的逐项验收、操作与限制见 RELEASE-0.10.0.md 和 PLAN-ACCEPTANCE-0.10.0.json。

当前版本 0.9.0。新增功能与使用限制见 RELEASE-0.9.0.md；下方保留0.8.1基础功能说明。

# CZY MolCpmpass v0.8.1 分子模拟工作台

本机升级日期：2026-10-29。应用菜单中启动 **CZY MolCpmpass**，或执行 `~/.local/bin/czy-molcpmpass`。旧窗口需要正常结束任务后重新启动，才能载入新版。

安装位置为 `/home/rog/.local/opt/czy-molcpmpass`。旧 `/opt/czy-gromacs-view` 与 `/media/Project/Ubuntu/Python/CZY Gromacs View` 仅保留兼容链接，供运行库中的固定路径及其他软件调用；不占用第二份运行库空间。

本版完善 OPC/OPC3 水模型、中文/英文切换及新名称。上一版的配色和按钮尺寸修复继续保留。

## CP2K GPU 后端

在“QM/MM 与 CP2K”页面的“计算后端”中选择“GPU（CP2K CUDA；GROMACS CPU）”。此选项同时适用于 CP2K 独立计算和 GROMACS–CP2K 联合计算；选择“CPU（现有后端）”可继续使用原安装。普通 MD 的 CUDA GROMACS 不受此选择影响。重启窗口后载入新控件。

新联合后端保持 GROMACS 双精度并在 CPU 上运行，将 CP2K 支持的量子计算模块交给 GPU。因此 GROMACS 版本信息里的 `GPU support: disabled` 仍会保留；环境检测将另列 `QM GPU` 和水体系验证结果。编译支持、历史测试通过与具体研究任务的科学有效性是不同信息。

此构建针对本机 RTX 5070 Ti Laptop（sm_120），使用隔离的 CUDA 13.0，保留现有驱动及其他 CUDA 安装。GEEP 耦合和部分算法仍由 CPU 执行。按相同输入的实际耗时选择后端，小体系可能使用 CPU 更快。验证记录在 `exports/qmmm_gpu_validation_20261029/`。

## OPC 水模型与语言

在“项目配置”或 Docking→MD 的力场选项中先选择力场，水模型列表随实际 `watermodels.dat` 和 ITP 参数更新。本机 `amber14sb`、`amber19sb` 提供 `opc`、`opc3`；`amber99sb-ildn`、`charmm27` 没有这些参数时不会显示 OPC。不要为了更换水模型而忽略既有蛋白/配体参数的一致性。

OPC 自动生成匹配四位点几何的初始加水坐标，使用所选力场的原生 OPC 参数；OPC3 使用三位点坐标。这是初始堆积结构，仍需正常完成最小化、NVT/NPT 平衡。已完成的轨迹不能通过修改下拉框变成另一种水模型。

通过顶部“语言 / Language”选择 English 或简体中文。侧栏、页面标签、按钮、设置表和本版说明跟随切换并保存偏好；力场名、`opc` 等计算值、命令、原始日志、用户文件和文件路径保持原值。

## 界面入口

左侧按工作阶段导航，替代原来的顶层横向标签。顶部项目输入仍被所有工作区共用，可用右上角开关折叠。

|分组|用途|
|---|---|
|项目|项目总览、原有项目配置|
|结构与建模|结构工作台、原有分子工具|
|计算|原有 Docking→MD、MD 分步参数、QM/MM · CP2K、PLUMED|
|结果|原有分析与报告、三维轨迹、任务与日志|
|设置|后端路径、编译能力、CP2K 数据目录、许可证|

原有 MD、分析、报告、轨迹预处理继续使用原有逻辑。普通 MD 默认使用原来的 CUDA GROMACS。QM/MM 使用单独的双精度 CPU/MPI GROMACS，不替换显卡版本。

## 结构工作台

1. 打开 PDB、GRO、XYZ、SDF、MOL 或标准 MOL2。PDB 读取第一模型和主替代构象；GRO 的 nm 转成界面使用的 Å。
2. 在三维图上旋转、缩放并单击原子，定位左侧原子表。表格可按原子名、元素、链、残基筛选。选择两行测距离，三行测角度；双击坐标编辑。
3. 通过明确的 SMILES（手性用 @/@@）构建小分子。带连接信息的分子可编辑元素、形式电荷、原子坐标和化学键，可补氢并用 MMFF94/UFF 优化。优化会报告方法与返回码，几何优化不能代替反应计算。
4. 勾选 QM 原子或选择表格行加入 QM。导出索引时同时生成 System、QMatoms 及来源映射。索引使用文件中的原子顺序，从 1 开始，不采用 PDB serial。若构建或改动了原子连接关系，须先另存并重新读取坐标，再导出索引。原有拓扑仍需与新坐标一致，编辑器不生成蛋白力场。
5. 选择“用 Avogadro / PyMOL 打开”将当前结构副本交给已安装程序。小分子用 SDF 保留键级与形式电荷，其他结构用 PDB。外部程序仍使用自己的窗口；编辑后的文件可另存后从工作台重新打开。
6. “PyMOL 出图”调用本机开源 PyMOL，输出 PNG；使用的是当前结构副本。PDB/XYZ/SDF 另存会附带来源记录。源文件不被覆盖。

本版实现常用构建、编辑、查看、测量和优化功能，并提供外部程序调用；不宣称与 Avogadro 或 PyMOL 的全部功能等同。

## CP2K 独立计算

1. 选择当前项目，或在设置中指定默认输出位置。
2. 进入“QM/MM · CP2K”，任务类型选“CP2K 独立计算”。
3. 可先点击“载入水分子能量示例（教学）”，再点击“检查并运行”。示例只检查程序是否能计算能量/力，参数没有针对生产精度做收敛研究。
4. 实际项目请打开完整 CP2K 输入，并添加其引用的配套文件/目录。坐标字段只暂存文件，不会自动替换输入中的 COORD_FILE_NAME。相对引用须与配套清单一致；指定目录会保留目录名和内部路径。BASIS_MOLOPT 等内置数据由设置中的 CP2K 数据目录提供。
5. “导出运行包”只准备输入；“检查并运行”才执行。运行中可查看实时日志并停止。打开 CP2K .out 可查看 Total FORCE_EVAL 能量记录。

## GROMACS–CP2K 联合计算

1. 选择“GROMACS–CP2K 联合计算”，提供已准备好的坐标、完整拓扑、基础 MDP 和索引。拓扑引用的 ITP、力场目录等须加入配套清单。界面不会猜测缺失的化学模型。
2. 明确填写 QM 组名、总电荷和自旋多重度。QM 组必须存在、原子编号合法；索引还需有覆盖全体系的 System。坐标与拓扑必须一一对应，原子数检查不能证明化学身份正确。
3. 选择内置 PBE 时，由 GROMACS 生成 CP2K 输入；原始 MDP 被保留，界面设置写入新的 workbench_qmmm.mdp。其他基础 MDP 设置不变，用户仍须核对时间步长、约束、边界和采样参数。
4. 选择 INPUT 时，在下方提供完整 CP2K 联合输入。按 GROMACS 接口要求设置 ENERGY_FORCE、CHARGE、MULTIPLICITY、PDB 坐标入口及 CHARGE_EXTENDED；不支持 @INCLUDE。此模式须自行检查电荷与多重度在两个输入中一致。
5. 可选填 PLUMED 输入，将同一 QM/MM 任务与 PLUMED 变量/偏置联动。
6. 软件依次执行 grompp 与 mdrun，预处理失败便不启动 mdrun。可使用“双水 QM/MM 示例”做接口检查，它只做一次能量/力评估。

对真实酶的 QM 区域、质子化状态、边界、反应坐标及收敛设置，需要单独设计。本次升级没有修改 Ygea 文件，也没有替用户运行酶的 QM/MM。

## PLUMED

|任务|界面输入|执行内容|
|---|---|---|
|轨迹后处理|XYZ/XTC/TRR、PLUMED 输入、坐标单位|plumed driver|
|GROMACS 联动|准备好的 TPR、PLUMED 输入|原有 GROMACS mdrun -plumed|
|自由能重建|HILLS|plumed sum_hills|

距离、角度和二面角按钮可生成 CV 与 PRINT 语句；原子编号从 1 开始。输入编辑器接受已安装 PLUMED 支持的其他动作，相关资源加入配套清单。

XYZ 默认按 Å 读取，可在单位选项里修改；GROMACS 轨迹按 nm。PLUMED 输入中的 UNITS 控制输出/参数单位，与 driver 的输入坐标单位是不同设置。XYZ 第二行须含 driver 所需的盒信息；NOPBC 变量不自动取消 driver 的文件格式要求。

打开 COLVAR、fes.dat 等带 FIELDS 的数值文件，可选择横纵轴并导出 PNG/PDF/SVG。sum_hills 能产生数值重建结果，不自动验证收敛、重加权正确性或误差。

## 任务和文件

计算放在“项目/workbench_runs/时间_类型_唯一标识”中。每次运行独立暂存输入，保留目录引用，记录 SHA-256、生成输入、环境、参数、日志和返回码。对外部执行使用参数数组，不执行用户拼接的 shell 命令。源输入保持原位。

“prepared”表示已准备；“process_succeeded”表示进程返回 0；“output_checks_failed”表示输出检查发现问题。CP2K 还检查能量、结束标志和 SCF 失败。无论状态如何，均不把程序运行成功自动当作科学结论成立。运行记录可从旧的 workbench_runs 目录导入。

工作台任务占用执行器时，请等待或停止后再启动另一项计算。关闭窗口前先正常结束任务。停止不会自动删除已产生的数据。

## 本机组件

- CP2K 2026.2、PLUMED 2.10.2、RDKit 2026.09.1：runtime/workbench-env，独立于界面的 Python 3.14。
- GROMACS–CP2K：GROMACS 2026.1，双精度、CPU、MPI，链接上述 libcp2k，支持 PLUMED。
- 原有 GROMACS CUDA 后端保留。
- Avogadro、开源 PyMOL 使用本机已有程序；可在设置中改路径。

完整依赖清单见 runtime-inventory.json；锁定下载地址见 packaging/workbench/environment-explicit.txt。源码、许可证说明和本机回退方式见同目录 THIRD_PARTY_NOTICES.md、ROLLBACK.md。

## 方法文档

- GROMACS–CP2K：https://manual.gromacs.org/documentation/2026.1/reference-manual/special/qmmm.html
- CP2K：https://manual.cp2k.org/
- PLUMED：https://www.plumed.org/doc-v2.10/user-doc/html/index.html

