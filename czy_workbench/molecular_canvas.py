"""2D molecule drawing with one gesture per document edit."""
from __future__ import annotations
import math
from PySide6.QtCore import Qt,Signal,QPointF,QRectF
from PySide6.QtGui import QColor,QFont,QPen,QBrush,QPainter,QPolygonF
from PySide6.QtWidgets import QGraphicsView,QGraphicsScene,QGraphicsEllipseItem
from .molecular_stereo import depiction_wedges
from .molecular_bonds import is_covalent_single
from .molecular_geometry import rigid_selection,layout_edit


class MoleculeCanvas(QGraphicsView):
    atomClicked=Signal(int,bool)
    groupSelected=Signal(object)
    portClicked=Signal(str,int)
    gesture=Signal(object)
    cancelled=Signal()
    deleteRequested=Signal()

    def __init__(self,parent=None):
        super().__init__(parent)
        self.setScene(QGraphicsScene(self));self.setBackgroundBrush(QColor('#f8fafc'))
        self.setRenderHint(QPainter.Antialiasing)
        self.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self.setFocusPolicy(Qt.StrongFocus)
        self.positions=[];self.draw_data=None;self.mode=0;self.revision=None
        self.press=None;self.preview=None;self.pan=None;self.show_hydrogens=False
        self.previous_ids=set();self.fitted=False;self.zoomed=False
        self.language='zh_CN'
        self.document_token=None
        self.visible_indices=set()
        self.group_layout=None

    def set_mode(self,mode):
        self.cancel_gesture();self.mode=mode
        self.setCursor(Qt.CrossCursor if mode>=2 else Qt.ArrowCursor)

    def cancel_gesture(self):
        self.press=None
        if self.preview is not None:self.scene().removeItem(self.preview);self.preview=None
        restore=self.group_layout is not None
        self.group_layout=None
        if restore and self.draw_data:self._paint_molecule(*self.draw_data,keep_view=True)

    def show_molecule(self,result,selected=(),frozen=()):
        selected=list(selected);frozen=list(frozen)
        press=self.press
        if press and 'group_ids' in press:
            ids=result.get('atom_ids',[])
            current=[ids[i] for i in selected if 0<=i<len(ids)]
            if (press['revision']!=self.revision or press['document_token']!=self.document_token
                    or press['selected_ids']!=current):
                press=None;self.group_layout=None
        elif press and press.get('document_token')!=self.document_token:
            press=None
        self.press=press
        self.positions=result.get('layout2d',[])
        self.draw_data=(result,selected,frozen)
        self._paint_molecule(result,selected,frozen,layout=self.group_layout,keep_view=self.group_layout is not None)

    def _paint_molecule(self,result,selected=(),frozen=(),*,layout=None,keep_view=False):
        """Paint temporary depiction points without modifying the document."""
        ids=set(result.get('atom_ids',[]))
        retain=self.fitted and (bool(ids & self.previous_ids) or not self.previous_ids)
        transform=self.transform();center=self.mapToScene(self.viewport().rect().center())
        self.preview=None;self.scene().clear()
        layout=result.get('layout2d',[]) if layout is None else layout
        atoms=result.get('atoms',[])
        self.visible_indices=set()
        if not atoms:
            self.scene().setSceneRect(-390,-260,780,520)
            text=self.scene().addText('Choose an element, then click to place an atom or drag to draw a bond.' if self.language=='en' else '选择元素，在空白处单击放置原子；拖动可画键。')
            text.setDefaultTextColor(QColor('#64748b'));text.setPos(-170,-15)
            self.previous_ids=set();self.fitted=False
            self.fitInView(self.scene().sceneRect(),Qt.KeepAspectRatio);self.fitted=True
            return
        if len(layout)!=len(atoms):
            self.scene().addText('Start a new molecule or open SDF / MOL to edit chemical bonds.' if self.language=='en' else '此结构没有化学连接表。可新建分子，或打开 SDF / MOL 文件。');return
        points=[QPointF(float(p[0])*65,-float(p[1])*65) for p in layout]
        isotopes=result.get('isotope_numbers',[0]*len(atoms))
        wedges=depiction_wedges(dict(result,layout2d=layout))
        links={index-1 for b in result.get('bonds',[]) if b.get('kind','covalent') not in {'covalent','aromatic'} for index in (b['a'],b['b'])}
        heavy_attached_h={i for b in result.get('bonds',[]) for i,j in [(b['a']-1,b['b']-1),(b['b']-1,b['a']-1)]
                          if atoms[i]['element']=='H' and atoms[j]['element']!='H'}
        visible={i for i,a in enumerate(atoms) if self.show_hydrogens or a['element']!='H' or i not in heavy_attached_h
                 or isotopes[i] or result.get('formal_charges',[0]*len(atoms))[i] or i in selected or i in frozen or i in links}
        for wedge in wedges.values():
            visible.update([wedge['center'],wedge['neighbor']])
        self.visible_indices=set(visible)
        attached_h=[0]*len(atoms)
        for bond in result.get('bonds',[]):
            a,b=bond['a']-1,bond['b']-1
            if not is_covalent_single(bond):continue
            if atoms[a]['element']=='H' and a not in visible:attached_h[b]+=1
            if atoms[b]['element']=='H' and b not in visible:attached_h[a]+=1
        labels=[]
        hydrogens=result.get('implicit_hydrogens_by_atom',[0]*len(atoms))
        for i,atom in enumerate(atoms):
            count=hydrogens[i]+attached_h[i]
            label=atom['element']+('H'+(str(count) if count>1 else '') if count and atom['element']!='H' else '')
            if isotopes[i]:label=str(isotopes[i])+label
            charge=result.get('formal_charges',[0]*len(atoms))[i]
            labels.append(label+(f'{charge:+d}' if charge else ''))
        radii=[max(14,7*len(label)) for label in labels]
        for bond in result.get('bonds',[]):
            i,j=bond['a']-1,bond['b']-1
            if i not in visible or j not in visible:continue
            wedge=wedges.get(frozenset((i,j)))
            if wedge:
                a,b=points[wedge['center']],points[wedge['neighbor']]
                delta=b-a;length=math.hypot(delta.x(),delta.y())
                if length<1e-8:continue
                normal=QPointF(-delta.y()/length,delta.x()/length)
                items=[]
                if wedge['style']=='wedge':
                    items.append(self.scene().addPolygon(QPolygonF([a,b+normal*6,b-normal*6]),
                                 QPen(QColor('#40566b'),1),QBrush(QColor('#40566b'))))
                else:
                    for fraction in [.15,.27,.39,.51,.63,.75,.87]:
                        center=a+delta*fraction;width=normal*(6*fraction)
                        p,q=center-width,center+width
                        items.append(self.scene().addLine(p.x(),p.y(),q.x(),q.y(),QPen(QColor('#40566b'),2)))
                for item in items:
                    item.setZValue(-1);item.setData(1,[wedge['center']+1,wedge['neighbor']+1])
                    item.setData(2,wedge['style'])
                continue
            a,b=points[i],points[j];dx,dy=b.x()-a.x(),b.y()-a.y();length=math.hypot(dx,dy)
            nx,ny=(-dy/length,dx/length) if length else (0,0)
            kind=bond.get('kind','covalent')
            if kind not in {'covalent','aromatic'}:
                items=[];color=QColor('#287ba4' if kind=='dative' else '#8c7890')
                if kind=='dative' and length>1e-8:
                    axis=QPointF(dx/length,dy/length);normal=QPointF(nx,ny)
                    start=a+axis*(radii[i]+2);tip=b-axis*(radii[j]+3);base=tip-axis*9
                    items.append(self.scene().addLine(start.x(),start.y(),tip.x(),tip.y(),QPen(color,2.5)))
                    items.append(self.scene().addPolygon(QPolygonF([tip,base+normal*5,base-normal*5]),QPen(color,1),QBrush(color)))
                else:
                    items.append(self.scene().addLine(a.x(),a.y(),b.x(),b.y(),QPen(color,2,Qt.DotLine)))
                for item in items:
                    item.setZValue(-1);item.setData(1,[i+1,j+1]);item.setData(2,kind)
                continue
            order=float(bond['order']);offsets=[0] if order in (1,1.5) else [-3,3] if order==2 else [-5,0,5]
            for offset in offsets:
                pen=QPen(QColor('#40566b'),2.5)
                if order==1.5:pen.setStyle(Qt.DashLine)
                item=self.scene().addLine(a.x()+nx*offset,a.y()+ny*offset,b.x()+nx*offset,b.y()+ny*offset,pen)
                item.setZValue(-1);item.setData(1,[i+1,j+1])
        colors={'O':'#ca3b3b','N':'#366bc6','S':'#9d7b16','F':'#2f8d52','Cl':'#2f8d52'}
        for i in sorted(visible):
            atom=atoms[i];point=points[i];chosen=i in selected;fixed=i in frozen
            label=labels[i];radius=radii[i]
            item=QGraphicsEllipseItem(point.x()-radius,point.y()-14,radius*2,28)
            item.setBrush(QBrush(QColor('#fff0c9' if chosen else '#e2edf9' if fixed else '#ffffff')))
            item.setPen(QPen(QColor('#e69519' if chosen else '#3376af' if fixed else '#b6c6d4'),2))
            item.setData(0,i+1);self.scene().addItem(item)
            text=self.scene().addSimpleText(label,QFont('Sans',10,QFont.Bold));text.setBrush(QColor(colors.get(atom['element'],'#263a4f')))
            text.setPos(point.x()-text.boundingRect().width()/2,point.y()-text.boundingRect().height()/2);text.setData(0,i+1)
            number=self.scene().addSimpleText(str(i+1),QFont('Sans',7));number.setPos(point.x()+12,point.y()+11);number.setData(0,i+1)
            for stereo in result.get('stereocenters',[]):
                if stereo['atom']==i+1:
                    label=self.scene().addSimpleText(stereo['CIP'],QFont('Sans',8,QFont.Bold))
                    label.setBrush(QColor('#596579'));label.setPos(point.x()-20,point.y()-25);label.setData(0,i+1)
        for stereo in result.get('double_bond_stereo',[]):
            a,b=points[stereo['a']-1],points[stereo['b']-1]
            label=self.scene().addSimpleText(stereo['CIP'],QFont('Sans',8,QFont.Bold))
            label.setBrush(QColor('#596579'));label.setPos((a.x()+b.x())/2+5,(a.y()+b.y())/2-21)
            label.setData(1,[stereo['a'],stereo['b']])
        # Editing handles, deliberately outside the atom and bond hit channels.
        from .molecular_coordination import port_descriptors
        for port in port_descriptors(result):
            if port['occupant_id'] is not None:continue
            index=result['atom_ids'].index(port['center_id']);start=points[index]
            x,y,z=port['direction'];dx,dy=x-.45*z,-y-.4*z
            length=math.hypot(dx,dy)
            if length<1e-8:dx,dy,length=1.,0.,1.
            end=start+QPointF(dx/length,dy/length)*(45+min(port['length'],4)*12)
            line=self.scene().addLine(start.x(),start.y(),end.x(),end.y(),QPen(QColor('#799ea6'),1.5,Qt.DotLine));line.setZValue(-2)
            handle=self.scene().addEllipse(end.x()-9,end.y()-9,18,18,QPen(QColor('#398491'),2),QBrush(QColor('#e7f6f7')))
            label=self.scene().addSimpleText(str(port['site']+1),QFont('Sans',8,QFont.Bold))
            label.setPos(end.x()-label.boundingRect().width()/2,end.y()-label.boundingRect().height()/2)
            for item in (handle,label):
                item.setData(3,[port['center_id'],port['site']]);item.setZValue(3)
                item.setToolTip('几何空位 '+str(port['site']+1)+' · 编辑标记，非原子；二维位置仅为示意')
        if not keep_view:
            rectangle=self.scene().itemsBoundingRect().adjusted(-65,-65,65,65)
            if self.mode>=2:rectangle=rectangle.united(self.sceneRect())
            self.scene().setSceneRect(rectangle)
            if retain:self.setTransform(transform);self.centerOn(center)
            else:self.fitInView(rectangle,Qt.KeepAspectRatio);self.zoomed=False
        self.previous_ids=ids;self.fitted=True

    def resizeEvent(self,event):
        if self.press and 'group_ids' in self.press:self.cancel_gesture()
        super().resizeEvent(event)
        if not self.zoomed:self.fitInView(self.scene().sceneRect(),Qt.KeepAspectRatio)

    def fit_molecule(self):
        if self.press and 'group_ids' in self.press:self.cancel_gesture()
        rectangle=self.scene().itemsBoundingRect().adjusted(-65,-65,65,65)
        if not rectangle.isEmpty():
            self.scene().setSceneRect(rectangle);self.fitInView(rectangle,Qt.KeepAspectRatio)
            self.zoomed=False

    def wheelEvent(self,event):
        if self.press and 'group_ids' in self.press:self.cancel_gesture()
        delta=event.angleDelta().y()
        if not delta:event.ignore();return
        current=self.transform().m11()
        target=current*(1.2 if delta>0 else 1/1.2)
        # Fit-to-view can start outside the manual range. Always allow the
        # user to move back towards that range without jumping the camera.
        if current>0 and (delta>0 and current<8 or delta<0 and current>.08):
            factor=(min(target,8)if delta>0 else max(target,.08))/current
            # Use this wheel's viewport position. AnchorUnderMouse depends on
            # the last mouse move and can lose the inspected atom in an
            # embedded read-only view or when wheel events arrive first.
            point=event.position().toPoint();before=self.mapToScene(point)
            anchor=self.transformationAnchor();self.setTransformationAnchor(QGraphicsView.NoAnchor)
            self.zoomed=True
            # Leave camera room on both axes. A tightly fitted scene otherwise
            # recenters the axis that still fits, pushing edge atoms away.
            view=self.mapToScene(self.viewport().rect()).boundingRect()
            self.scene().setSceneRect(self.scene().sceneRect().united(
                view.adjusted(-view.width(),-view.height(),view.width(),view.height())))
            self.scale(factor,factor)
            offset=self.mapToScene(self.viewport().rect().center())-self.mapToScene(point)
            self.centerOn(before+offset)
            actual=self.mapFromScene(before)
            self.horizontalScrollBar().setValue(self.horizontalScrollBar().value()+actual.x()-point.x())
            self.verticalScrollBar().setValue(self.verticalScrollBar().value()+actual.y()-point.y())
            self.setTransformationAnchor(anchor)
        event.accept()

    def hit(self,point):
        # Large chemical labels are clickable; links only hit their own lines.
        for item in self.items(point):
            if item.data(0)is not None:
                index=int(item.data(0));ids=(self.draw_data or ({},))[0].get('atom_ids',[])
                return dict(atom=index,atom_id=ids[index-1] if index<=len(ids) else None)
        for item in self.items(point):
            if item.data(1)is not None:
                indices=list(item.data(1));ids=(self.draw_data or ({},))[0].get('atom_ids',[])
                return dict(bond=indices,bond_ids=[ids[i-1] for i in indices] if all(i<=len(ids) for i in indices) else [])
        return {}

    def coordinates(self,point):
        p=self.mapToScene(point);return [p.x()/65,-p.y()/65]

    def mousePressEvent(self,event):
        point=event.position().toPoint()
        if event.button()==Qt.MiddleButton:
            self.cancel_gesture();self.pan=point;event.accept();return
        if event.button()!=Qt.LeftButton:super().mousePressEvent(event);return
        for item in self.items(point):
            port=item.data(3)
            if port is not None:
                self.cancel_gesture();self.portClicked.emit(port[0],port[1]);event.accept();return
        hit=self.hit(point)
        if self.mode in (0,9):
            if 'atom'in hit:self.atomClicked.emit(hit['atom'],bool(event.modifiers()&(Qt.ControlModifier|Qt.MetaModifier)))
            else:
                self.press=dict(pixel=point,position=self.coordinates(point),hit=hit,
                    revision=self.revision,document_token=self.document_token,selecting=True,
                    additive=bool(event.modifiers()&(Qt.ControlModifier|Qt.MetaModifier)))
        else:
            self.press=dict(pixel=point,position=self.coordinates(point),hit=hit,revision=self.revision,document_token=self.document_token)
            if self.mode==10:
                result,selected,_=self.draw_data or ({},[],[])
                ids=result.get('atom_ids',[]);chosen=[ids[i] for i in selected if 0<=i<len(ids)]
                try:
                    group=rigid_selection(ids,result.get('bonds',[]),
                        dict(selected_ids=chosen,include_terminal_hydrogens=True),
                        [a['element'] for a in result.get('atoms',[])])
                except ValueError:group=[]
                self.press.update(selected_ids=chosen,group_ids=[ids[i] for i in group] if hit.get('atom_id') in {ids[i] for i in group} else [],
                    layout=[list(p) for p in self.positions])
        event.accept()

    def mouseMoveEvent(self,event):
        point=event.position().toPoint()
        if self.pan is not None:
            delta=point-self.pan;self.pan=point
            self.horizontalScrollBar().setValue(self.horizontalScrollBar().value()-delta.x())
            self.verticalScrollBar().setValue(self.verticalScrollBar().value()-delta.y());event.accept();return
        if self.press and self.press.get('selecting'):
            rectangle=QRectF(self.mapToScene(self.press['pixel']),self.mapToScene(point)).normalized()
            if self.preview is None:
                self.preview=self.scene().addRect(rectangle,QPen(QColor('#d99022'),1.5,Qt.DashLine),QBrush(QColor(230,149,25,25)))
            else:self.preview.setRect(rectangle)
            event.accept();return
        if self.press and self.mode==10:
            if self.press['group_ids']:
                result,selected,frozen=self.draw_data
                delta=[b-a for a,b in zip(self.press['position'],self.coordinates(point))]
                try:
                    self.group_layout=layout_edit(self.press['layout'],result['atom_ids'],result['bonds'],
                        dict(selected_ids=self.press['group_ids'],translation=delta))
                except ValueError:self.group_layout=None
                self._paint_molecule(result,selected,frozen,layout=self.group_layout,keep_view=True)
            event.accept();return
        if self.press and self.mode in (1,2,3,6,7,8):
            start=self.mapToScene(self.press['pixel']);end=self.mapToScene(point)
            if self.preview is None:self.preview=self.scene().addLine(start.x(),start.y(),end.x(),end.y(),QPen(QColor('#d99022'),2,Qt.DashLine))
            else:self.preview.setLine(start.x(),start.y(),end.x(),end.y())
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self,event):
        if event.button()==Qt.MiddleButton:self.pan=None;event.accept();return
        if event.button()!=Qt.LeftButton or not self.press:super().mouseReleaseEvent(event);return
        start=self.press;end=event.position().toPoint();hit=self.hit(end)
        dragged=(end-start['pixel']).manhattanLength()>=8
        self.cancel_gesture()
        if start.get('selecting'):
            rectangle=QRectF(self.mapToScene(start['pixel']),self.mapToScene(end)).normalized()
            ids=(self.draw_data or ({},))[0].get('atom_ids',[])
            selected=[ids[i] for i in sorted(self.visible_indices) if dragged
                      and rectangle.contains(QPointF(self.positions[i][0]*65,-self.positions[i][1]*65))]
            self.groupSelected.emit(dict(atom_ids=selected,additive=start['additive'],
                stamp=start['revision'],document_token=start['document_token']))
            event.accept();return
        self.gesture.emit(dict(mode=self.mode,start=start['hit'],end=hit,
            start_position=start['position'],end_position=self.coordinates(end),dragged=dragged,stamp=start['revision'],document_token=start['document_token']))
        event.accept()

    def mouseDoubleClickEvent(self,event):
        # A second click is deliberately not an extra atom or bond edit.
        event.accept()

    def focusOutEvent(self,event):
        if self.press and 'group_ids' in self.press:self.cancel_gesture()
        super().focusOutEvent(event)

    def keyPressEvent(self,event):
        if event.key()==Qt.Key_Escape:self.cancel_gesture();self.cancelled.emit();event.accept()
        elif event.key()in (Qt.Key_Delete,Qt.Key_Backspace):self.deleteRequested.emit();event.accept()
        else:super().keyPressEvent(event)
