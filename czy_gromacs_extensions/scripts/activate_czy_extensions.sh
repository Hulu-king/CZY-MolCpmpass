#!/usr/bin/env bash
ROOT="/opt/czy-gromacs-view/czy_gromacs_extensions"
export CZY_GROMACS_EXT_ROOT="$ROOT"
export PATH="$ROOT/bin:$ROOT/wrappers:$ROOT/venv/bin:$ROOT/conda_env/bin:$ROOT/apbs/bin:$ROOT/apbs:$PATH"
echo "已加载 CZY 扩展环境:"
echo "  CZY_GROMACS_EXT_ROOT=$ROOT"
