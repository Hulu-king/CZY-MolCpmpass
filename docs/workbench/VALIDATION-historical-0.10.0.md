# v0.7.0 本机验证记录

日期：2026-10-29。主程序：/opt/czy-gromacs-view/CZY_Gromacs_View_Main_v6_17_i18n_patch10.py。验证输入均为教学水分子、乙醇、明确手性的小分子或合成数值数据。未使用或修改 Ygea 的研究体系。

## 已通过

|项目|结果与证据|
|---|---|
|后端检测|原 CUDA GROMACS、独立 GROMACS–CP2K、CP2K、PLUMED、RDKit 均通过版本/编译能力检测；Avogadro/PyMOL 路径有效。详见 exports/workbench_validation/backend-probes.json|
|独立 CP2K，经过 GUI|水分子 ENERGY_FORCE 正常结束，SCF 收敛；能量 -17.219392630939353 hartree|
|GROMACS–CP2K＋PLUMED，经过 GUI|双水体系完成 grompp 与 mdrun；CP2K SCF 收敛；GROMACS 日志有 Quantum En.；量子部分能量 -17.22637651624015 hartree；PLUMED 同步输出距离 0.300013 nm。原输入校验值未变|
|原 CUDA GROMACS＋PLUMED|使用 CPU 非键计算完成双水冒烟测试，成功装载新 PLUMED kernel；原 GROMACS 二进制未替换|
|PLUMED driver，经过 GUI|已知距离 1 Å、2 Å 的两帧 XYZ 正确输出 1.0、2.0，覆盖含空格路径与显式输入单位|
|PLUMED sum_hills，经过 GUI|合成 HILLS 完成重建，读取 27 行 FIELDS 数值结果|
|NGL 三维|实际显示并读取乙醇 9 个原子，QM 高亮与表格选择可用；截图保存于 exports/workbench_validation/ui|
|小分子后端|从有明确手性的 SMILES 构建、MMFF94 收敛、序列化后 CIP 保持；乙醇化学图编辑往返通过|
|PyMOL|本机 pymol-open-source 3.0.0 成功进行离屏光线追踪，生成 640×480 PNG|
|Avogadro|本机 Avogadro 1.99.0 启动并保持运行，测试后仅关闭本次创建的进程；未验证其全部可选脚本插件|
|界面与兼容性|通过实际 CZY-AIDD standalone bridge 构建窗口；六个原页面及新导航路线均可访问，原 tab 对象/索引保留|
|任务控制|拒绝工作台/原有执行器的并发启动；运行时关闭保护有效；QProcess 任务停止后记录 cancelled|
|文件/科学契约测试|9 项单元测试通过，覆盖暂存目录、路径冲突、原文件校验、nm/Å、原子顺序、QM 索引合法性、替代构象索引歧义、电荷冲突、SCF 失败和数值输出读取|
|正常桌面启动|通过未修改的 /home/rog/.local/bin/czy-gromacs-view 启动新窗口，原 bridge ready.json 确认 ready|

双水初始 MM 水分子的 SETTLE 约束会微调舍入坐标，所以距离断言使用 0.3 ± 0.0001 nm。没有用修改科学参数的方式掩盖计算失败。

## 验证边界

这些是本机功能和接口验证，不构成酶反应机制、能垒、自由能收敛或催化效果的验证。新 QM/MM 后端是 CPU、MPI、双精度版本；没有声称 CP2K GPU 加速已经启用。外部 Avogadro 和 PyMOL 仍有自己的窗口；内置编辑器覆盖常用功能，不是两者的完整替代品。

未执行原有完整长时间 MD、真实酶 QM/MM、生产增强采样或统计误差研究。已有研究数据与运行参数不在本次升级中改动。

## 可复核材料

- exports/workbench_validation/ui/result.json：实际 GUI 执行链和任务控制的原始结果。
- exports/workbench_validation/contracts.log：9 项单元测试日志。
- exports/workbench_validation/runs/ 与 ui/test project/workbench_runs/：原始教学输入、CP2K/GROMACS/PLUMED 输出与 run.json。
- exports/workbench_validation/pymol/ethanol.png：实际 PyMOL 出图。
- exports/workbench_validation/avogadro/：外部启动测试记录。
- exports/workbench_validation/release-checks.json：备份校验、启动器与工具检测汇总。
- exports/workbench_validation/release-files.json：本次源文件和后端程序校验值。
- packaging/workbench/gromacs-2026.1.tar.gz、gromacs-build/CMakeCache.txt、build-qmmm.sh：构建来源与重现设置。
- packaging/workbench/environment-explicit.txt、docs/workbench/runtime-inventory.json：新独立环境的版本与下载来源。

旧版备份校验已确认，原用户桌面启动器校验值保持不变。回退方式见 ROLLBACK.md。
