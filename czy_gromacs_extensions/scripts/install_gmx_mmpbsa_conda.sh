#!/usr/bin/env bash
set -e
ROOT="/opt/czy-gromacs-view/czy_gromacs_extensions"
YML="$ROOT/gmx_mmpbsa_env.yml"
if command -v micromamba >/dev/null 2>&1; then
  micromamba env create -y -p "$ROOT/conda_env" -f "$YML" || micromamba env update -y -p "$ROOT/conda_env" -f "$YML"
elif command -v mamba >/dev/null 2>&1; then
  mamba env create -y -p "$ROOT/conda_env" -f "$YML" || mamba env update -y -p "$ROOT/conda_env" -f "$YML"
elif command -v conda >/dev/null 2>&1; then
  conda env create -y -p "$ROOT/conda_env" -f "$YML" || conda env update -y -p "$ROOT/conda_env" -f "$YML"
else
  echo "没有检测到 conda / mamba / micromamba。请先安装其中之一。"
  exit 1
fi
echo "gmx_MMPBSA + AmberTools 环境已安装到: $ROOT/conda_env"
