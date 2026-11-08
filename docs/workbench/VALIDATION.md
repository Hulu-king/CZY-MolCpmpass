# 0.11.0 验证索引

- exports/closure_011/unit-final-105.log：105 项工作台契约/回归；普通临时数据，不启动生产计算。
- exports/closure_011/shared-tests.log：24 项既有共享准备/报告回归。
- exports/closure_011/native_candidate/result.json：独立桌面、9 项后端探测、报告与真实水/双水 CP2K/QM/MM、取消和旧执行器。
- exports/closure_011/desktop_release/result.json：旧项目无损读取、逐步缺失产物阻断、四类入口互斥、准备取消子进程、真实 PLUMED 重建/指定列诊断/显式审核、证据失效与依赖重定位。
- exports/closure_011/analysis_final/result.json：双水真实 MD 与七个分析/准备步骤、41 帧轨迹预处理、原件不变及真实无效输入失败。
- exports/completion_010/recovery_011_first/result.json：本轮新生成的普通双水 20→40 步检查点、重复/变更拒绝和崩溃恢复。
- exports/completion_010/ui_011_final/result.json：本轮实际准备/报告界面、所有生成命令产物契约、中文空格路径、窗口关闭保护、ODT 带图和单位。
- exports/closure_011/provider_candidate/result.json：实际可选桥兼容入口。
- exports/closure_011/integrations_final/result.json：直接旧 AIDD 入口、错误接口执行前降级、持续提示、扩展旧配置无损迁移。
- exports/completion_010/methods_actual/result.json：保留的 CP2K GEO_OPT/短 MD、Student t 对 SciPy 参考与 AR(1)；本轮审计用当前解析器复核真实输出。
- exports/reliability_090/desktop_completion_010/result.json：保留的真实桌面 NGL 与 PLUMED 1 Å/2 Å 解析距离基准。

失败尝试没有删除：closure_011/native_first、desktop_first/second/third、analysis_first 与相应日志。部分失败来自真实门禁衔接，另有测试夹具状态名/变量错误；每次修正均保留原始结果，不改写为通过。unit-fourth 的单个锁测试受到同时运行的自有教学计算占锁，后续隔离测试锁目录后通过，跨入口默认锁另由真实 UI 验收验证。

验收判断标准保存在测试源码中。数值容差不作为失败后的调节手段。零步 QM/MM 的产物要求依据启动前 TPR，三列 FES 明确选择网格/自由能列；均不是隐藏无效数值。

详见 FEATURE-MATRIX-0.11.0.json 的六个独立层级。并非所有功能都完成独立数值基准或具体研究适用性验证。
