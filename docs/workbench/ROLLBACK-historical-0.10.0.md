# 本机回退

升级前文件已保存到 /opt/czy-gromacs-view/backups/20261029_workbench_integration。该目录有主程序、原启动脚本和配置的副本；manifest.json 记录最初备份校验值。

需要回到旧界面时，先等待计算完成，关闭 CZY Gromacs View，再把备份的 CZY_Gromacs_View_Main_v6_17_i18n_patch10.py 复制回 /opt/czy-gromacs-view/ 对应位置。恢复主程序即可停止加载新工作台；新的独立运行环境可留在原位。运行结果、研究数据和原 CUDA GROMACS 无须删除。

当前桌面启动器 /home/rog/.local/bin/czy-gromacs-view 未改动，仍通过原有 CZY-AIDD bridge 启动此主程序。新代码保留原 QTabWidget 对象、原来的六个页面及索引，使已有导航和轨迹预处理接口继续工作。

run-czy-gromacs-view.sh 中原来未替换的 APP_ROOT_PLACEHOLDER 已修复为脚本所在目录；它也有备份。正常使用继续点击原桌面图标。
