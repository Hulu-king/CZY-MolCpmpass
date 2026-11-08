CZY Gromacs View 扩展安装辅助脚本

建议顺序：
1. 先运行 scripts/install_python_tools.sh（安装 PDB2PQR / PLIP / 可能的开源 PyMOL）
2. 再运行 scripts/install_gmx_mmpbsa_conda.sh（安装 gmx_MMPBSA + AmberTools）
3. 最后运行 scripts/install_apbs_from_archive.sh <APBS压缩包>

完成后可以 source scripts/activate_czy_extensions.sh 再测试命令。
