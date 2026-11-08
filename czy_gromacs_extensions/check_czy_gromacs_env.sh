#!/usr/bin/env bash
set -Eeuo pipefail

PROJECT_DIR="${1:-$(pwd)}"
cd "$PROJECT_DIR"

echo "=== 基本环境 ==="
echo "PWD: $PWD"
echo "Date: $(date)"
echo "Python: $(command -v python || true)"
python --version || true
echo "Pip: $(command -v pip || true)"
pip --version || true
echo

echo "=== 外部命令检查 ==="
for cmd in gmx gmx_mpi gmx_MMPBSA obabel apbs pdb2pqr pdb2pqr30 pymol plip; do
  if command -v "$cmd" >/dev/null 2>&1; then
    echo "[OK] $cmd -> $(command -v "$cmd")"
  else
    echo "[MISS] $cmd"
  fi
done
echo

echo "=== Python 文件扫描 ==="
find . -maxdepth 2 -type f \( -name "*.py" -o -name "*.pyw" \) | sort
echo

echo "=== 推测的 import 依赖 ==="
python - <<'PY'
import ast
from pathlib import Path

mods = {}
for path in sorted(Path('.').rglob('*.py')):
    if '.venv' in path.parts:
        continue
    try:
        tree = ast.parse(path.read_text(encoding='utf-8'))
    except Exception as e:
        print(f"[PARSE_FAIL] {path}: {e}")
        continue
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                name = alias.name.split('.')[0]
                mods.setdefault(name, set()).add(str(path))
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                name = node.module.split('.')[0]
                mods.setdefault(name, set()).add(str(path))

for name in sorted(mods):
    files = ", ".join(sorted(list(mods[name]))[:3])
    print(f"{name:20s} <- {files}")
PY
echo

echo "=== 常见 Python 模块导入测试 ==="
python - <<'PY'
mods = [
    "tkinter", "numpy", "scipy", "pandas", "matplotlib",
    "seaborn", "Bio", "requests", "openbabel"
]
for mod in mods:
    try:
        __import__(mod)
        print(f"[OK] import {mod}")
    except Exception as e:
        print(f"[FAIL] import {mod} -> {e}")
PY
echo

MAIN=""
for candidate in \
  "CZY_Gromacs_View_v6_advanced_analytics.py" \
  "CZY_Gromacs_View_v6.py" \
  "CZY_Gromacs_View.py" \
  "main.py" \
  "app.py"; do
  if [[ -f "$candidate" ]]; then
    MAIN="$candidate"
    break
  fi
done

if [[ -n "$MAIN" ]]; then
  echo "=== 语法检查: $MAIN ==="
  python -m py_compile "$MAIN" && echo "[OK] py_compile $MAIN"
  echo

  echo "=== 尝试启动主脚本（捕获前 120 行输出） ==="
  set +e
  timeout 20s python "$MAIN" > _czy_run_stdout.log 2> _czy_run_stderr.log
  status=$?
  set -e
  echo "退出码: $status"
  echo "--- STDOUT (前120行) ---"
  sed -n '1,120p' _czy_run_stdout.log || true
  echo "--- STDERR (前120行) ---"
  sed -n '1,120p' _czy_run_stderr.log || true
  echo
  echo "日志文件:"
  echo "  $PWD/_czy_run_stdout.log"
  echo "  $PWD/_czy_run_stderr.log"
else
  echo "=== 未找到常见主脚本文件名 ==="
  echo "请把你的主脚本名作为线索补充，或者直接手动运行："
  echo 'python "你的主脚本.py"'
fi

echo
echo "=== 建议下一步 ==="
echo "1) 先看 [FAIL] import ..."
echo "2) 再看 [MISS] 外部命令"
echo "3) 最后看 _czy_run_stderr.log 的最后报错"
