将本地 NGL 前端脚本放到这个目录，可让轨迹查看器优先走离线模式。

期望文件名：
- ngl.js

代码已支持以下离线优先查找顺序：
1. 脚本同目录下的 czy_viewer_assets/ngl.js
2. 脚本同目录下的 ngl.js
3. 脚本同目录下的 assets/ngl.js
4. 当前项目 analysis/viewer_assets/ngl.js

如果以上路径都不存在，程序会回退到线上 CDN。
