#!/usr/bin/env bash
set -e
ROOT="/opt/czy-gromacs-view/czy_gromacs_extensions"
python3 -m venv "$ROOT/venv"
"$ROOT/venv/bin/python" -m pip install --upgrade pip wheel setuptools
"$ROOT/venv/bin/python" -m pip install -r "$ROOT/requirements-python-tools.txt"
echo "Python 扩展工具已安装到: $ROOT/venv"
echo "当前可检测: pdb2pqr / plip / pymol (若 pymol-open-source 在你的平台有可用包)"
