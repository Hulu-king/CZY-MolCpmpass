#!/usr/bin/env bash
set -e
ROOT="/opt/czy-gromacs-view/czy_gromacs_extensions"
ARCHIVE="${1:-}"
if [ -z "$ARCHIVE" ]; then
  echo "用法: ./install_apbs_from_archive.sh /path/to/APBS-Linux-archive.tar.gz"
  exit 1
fi
rm -rf "$ROOT/apbs"
mkdir -p "$ROOT/apbs"
tar -xf "$ARCHIVE" -C "$ROOT/apbs" --strip-components=1
echo "APBS 已解压到: $ROOT/apbs"
echo "如果二进制不在 apbs/bin 下，请手动检查目录结构。"
