# 本地接口与模式示例

本版没有网站 HTTP API。以下是可由 CZY-AIDD 后续调用的本地共享边界，接口检测失败必须让调用方决定降级，不得通过复制整个应用绕开。

```python
from czy_science.interfaces import require_shared
contract = require_shared()  # interface_id=czy.science.local, major=1
from czy_workbench.execution import ExecutionSpec
step = ExecutionSpec(program="/absolute/path/to/gmx", arguments=["rms", "-s", "md.tpr", "-f", "md.xtc", "-o", "rmsd.xvg"], stdin="0\n0\n", cwd="/absolute/project", timeout_seconds=300, expected_outputs=[{"path":"rmsd.xvg","format":"xvg"}])
step.validate()
```

调用 `RunController.start()` 或原生 `SequentialCommandRunner.run_many()` 执行，才能使用 GUI 生命周期和统一资源锁。`run_capture()` 是内部适配器/嵌套探测工具，不是绕过互斥的公开调度入口；同步桌面入口使用 `run_capture_checked()`。未知自定义后端需给出方法专用产物与判断标准。

项目配置示意：

```json
{"schema_version":2,"project_path":"/absolute/project","forcefield":"amber99sb-ildn","workflow_dt_ps":"0.002","workflow_use_gpu":false,"extensions":{"lab_tag":"ordinary teaching"}}
```

其他现有 ProjectConfig 字段仍可保存。读取无版本/v1 时在内存规范化，源文件不改；未来版本、非有限值、错误类型或冲突扩展字段明确拒绝。显式保存才产生带原件/哈希/差异/理由的修订。运行记录 schema 3 和执行 spec schema 2 各自独立，不能把项目模式当运行模式。

PLUMED 证据：`scientific_workflow/*.json` 为追加事件链，依次记录 reconstruction、diagnostic、human_review。人工记录包括 reviewer、decision、scope、rationale、显式确认和 evidence_fingerprint；身份为本地自行声明。`scientific_workflow.state(directory)` 动态核验当前有效证据，旧诊断保留可审计，新诊断使旧审核失效；不改写原始 run.json。

项目包 `manifest.json.dependencies` 使用 schema 1，逐项含 id、kind、original_path、relative_path、required、sha256、origins 和是否随包。`dependencies.check()` 只按路径/哈希核验，`resolve()` 保存用户指定映射；不会运行工具、下载参数或把导入包变成可执行任务。普通项目的基线在 `.molcpmpass/dependencies.json`，显式刷新留修订。

共享代码权威为 `czy_science` 单份。旧 AIDD 相应路径仍是兼容链接。冻结桥仅使用新增的 `gromacs_view_interface.json` 登记实际哈希；桥/控制器源文件未改写。未知旧配置扩展由内置迁移器打开并显示提示。
