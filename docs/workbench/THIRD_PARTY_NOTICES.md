# 第三方组件与许可

本次为本机集成。Avogadro 有开源版本，PyMOL 同时有开源版本与商业产品，不能笼统视为“只能模仿、不能调用”。本版自行编写 CZY 界面与执行适配层，复用既有 NGL，并通过外部进程调用科学工具；未复制商业 PyMOL 的专有功能、商标素材或商业安装包。

|组件|本次使用方式|许可记录/来源|
|---|---|---|
|CP2K 2026.2|现有 conda-forge CPU 二进制；另从官方 v2026.2 源码构建独立 CUDA 版 libcp2k|GPL-2.0-or-later；https://github.com/cp2k/cp2k|
|DBCSR 2.10.0（GPU）|官方源码加本机 sm_120 目标选择补丁；保留 H100 核参数表|GPL-2.0-or-later；https://github.com/cp2k/dbcsr|
|CUDA 13.0 工具链与数学库|本机隔离安装于 runtime/cuda-qmmm；用于 GPU 后端|NVIDIA 各组件随包许可证；副本见 licenses/gpu-backend；CUDA 不属于 GPL 开源组件|
|GROMACS 2026.1|官方源码本机构建独立 CPU/MPI 双精度版本，链接 libcp2k|GROMACS 源码 LGPL-2.1-or-later；联合二进制还受 CP2K 及所链接组件许可约束|
|PLUMED 2.10.2|外部命令及 libplumedKernel 动态调用|LGPL-3.0-only（本机包记录）；https://www.plumed.org/|
|RDKit 2026.09.1|独立进程用于小分子构建、价态、手性与力场优化|BSD-3-Clause；https://github.com/rdkit/rdkit|
|NGL|复用原有离线 JavaScript 查看器|MIT；https://github.com/nglviewer/ngl|
|pymatgen ChemEnv 几何数据|仅使用 20 份配位方向数据，径向归一化；不引入 pymatgen 运行依赖|MIT；固定提交 aa6fda20ee6e81b631f07febf4ffbb662e337572，逐项来源见 czy_workbench/coordination_geometries.json；完整声明见 licenses/pymatgen-ChemEnv-LICENSE|
|Avogadro|调用 /usr/bin/avogadro2，保留独立窗口|本机许可副本及 BSD-3-Clause 上游：https://github.com/OpenChemistry/avogadroapp/blob/master/LICENSE|
|Open-source PyMOL|调用原有扩展环境的开源版|保留版权、许可声明及商标区分条件：https://github.com/schrodinger/pymol-open-source/blob/master/LICENSE|
|PySide6/Qt、Matplotlib 等|沿用原软件环境|沿用各原始组件许可；本次不重新许可原软件或其原有依赖|

完整运行环境包名、版本、构建号、许可标识和下载 SHA-256 保存在 runtime-inventory.json；包内完整许可证从安装缓存复制到 licenses/。本机的 Avogadro/PyMOL 许可说明亦已保留。

“学习后复刻”不能自动免除复制代码时的许可证义务。后续若向他人分发安装包，需要随分发保留完整声明，并按 GPL/LGPL 适用条件提供相应源码/重链接所需材料。特别是 GROMACS 与 CP2K 链接形成的二进制，不能仅按 GROMACS 的 LGPL 单独判断。运行环境还包含多个间接依赖，应依清单处理。当前不是经过完整发行许可审核的商业安装包。

本机构建使用的 GROMACS 源码包保留在 packaging/workbench/gromacs-2026.1.tar.gz，构建目录、CMakeCache、配置/构建日志亦保留。CP2K、PLUMED、RDKit 的二进制来源在锁定清单中可追溯；conda-forge 包的原始 recipe 与许可证保留在专用安装缓存中。本版文档不声称覆盖将来任意分发组合的全部法律义务。
