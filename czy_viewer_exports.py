"""Export only frames acknowledged by the renderer, with bounded waits and cancellation."""
from pathlib import Path
import json
import tempfile
import time

def wait_frame(window,slot,frame,cancel=None,timeout_s=30):
    from PySide6.QtCore import QEventLoop,QTimer
    view=window._viewer_webview(slot)
    deadline=time.monotonic()+timeout_s
    while time.monotonic()<deadline:
        if cancel and cancel():return False
        loop=QEventLoop(window);response=[]
        def receive(state):response.append(state);loop.quit()
        window._viewer_run_js(view,'window.CZYViewer && window.CZYViewer.getState()',receive)
        QTimer.singleShot(500,loop.quit);loop.exec()
        if response and isinstance(response[0],dict) and response[0].get('renderedFrame')==frame and not response[0].get('busy'):return True
        window._viewer_wait(50)
    raise TimeoutError('等待 3D 帧渲染超时；请确认 NGL 已正确加载')

def export_animation(window):
    import imageio.v2 as imageio
    from PySide6.QtWidgets import QFileDialog,QMessageBox,QProgressDialog,QApplication
    if window.viewer_frame_count_primary<=1:
        QMessageBox.information(window,'导出动画','请先加载带帧缓存的主视角');return
    fmt=window.viewer_export_format_combo.currentText().strip().lower()
    try:
        stride=int(window.viewer_export_stride_input.text().strip())
        if stride<1:raise ValueError()
    except ValueError:QMessageBox.warning(window,'步长无效','导出步长必须为正整数');return
    out_dir=window._current_project_path_or_home()/'analysis/viewer_exports';out_dir.mkdir(parents=True,exist_ok=True)
    output,_=QFileDialog.getSaveFileName(window,'导出轨迹动画',str(out_dir/('viewer_movie.'+fmt)),fmt.upper()+' (*.'+fmt+')')
    if not output:return
    target=Path(output);frames=list(range(0,window.viewer_frame_count_primary,stride));original=window.viewer_current_frame
    progress=QProgressDialog('等待 3D 帧渲染…','取消',0,len(frames),window);progress.setMinimumDuration(0);progress.show()
    # A temporary sibling is replaced only after a complete successful encoding.
    handle=tempfile.NamedTemporaryFile(prefix='czy_movie_',suffix='.'+fmt,dir=target.parent,delete=False);temporary=Path(handle.name);handle.close()
    duration=max(.03,window._viewer_play_interval_ms()/1000.)
    writer=None;completed=False
    try:
        if fmt=='gif':writer=imageio.get_writer(str(temporary),mode='I',format='GIF-PIL',duration=duration)
        elif fmt=='mp4':writer=imageio.get_writer(str(temporary),format='FFMPEG',fps=max(1,round(1/duration)))
        else:raise ValueError('Unsupported animation format')
        for n,frame in enumerate(frames):
            if progress.wasCanceled():break
            window.viewer_frame_slider.setValue(frame);window.viewer_current_frame=frame;window._set_viewer_frame(frame)
            if not wait_frame(window,'primary',frame,progress.wasCanceled):break
            if window.viewer_sync_checkbox.isChecked() and window.viewer_loaded_secondary:
                second=min(frame,window.viewer_frame_count_secondary-1)
                if not wait_frame(window,'secondary',second,progress.wasCanceled):break
            # Stream to the encoder instead of keeping all screenshots in RAM.
            grab=window.viewer_views_container.grab();png=temporary.with_suffix('.png');grab.save(str(png));writer.append_data(imageio.imread(png));png.unlink()
            progress.setValue(n+1);QApplication.processEvents()
        else:completed=True
        writer.close();writer=None
        if completed:
            temporary.replace(target);window.append_log('[INFO] 已导出 '+str(len(frames))+' 帧动画：'+str(target)+'\n');QMessageBox.information(window,'导出完成',str(target))
        else:window.append_log('[INFO] 动画导出已取消，未覆盖目标文件\n')
    except Exception as e:QMessageBox.warning(window,'动画导出失败',str(e));window.append_log('[ERROR] 动画导出：'+str(e)+'\n')
    finally:
        if writer is not None:writer.close()
        temporary.unlink(missing_ok=True);temporary.with_suffix('.png').unlink(missing_ok=True);progress.close();window.viewer_frame_slider.setValue(original);window._set_viewer_frame(original)
