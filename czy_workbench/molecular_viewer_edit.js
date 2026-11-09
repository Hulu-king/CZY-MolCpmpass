/* Native molecular interaction. Renderer buffers are previews, not documents. */
(() => {
    const canvas = stage.viewer.renderer.domElement;
    const box = document.createElement('div');
    Object.assign(box.style, {position: 'fixed', display: 'none', pointerEvents: 'none',
        border: '2px dashed #d99022', background: 'rgba(230,149,25,.10)', zIndex: 40});
    document.body.appendChild(box);
    window.dragEdit = null;
    window.rectangleEdit = null;
    window.groupDragSelection = null;
    let dragCancelled = false;
    window.cropPreview = null;
    window.stopCropPreview = () => {
        const preview = window.cropPreview;
        window.cropPreview = null;
        if (!preview) return;
        if (preview.component) stage.removeComponent(preview.component);
        if (preview.review) stage.removeComponent(preview.review);
        if (window.modelComponent === preview.source) {
            preview.source.setVisibility(true);
            if (window.molecularLinksComponent) window.molecularLinksComponent.setVisibility(true);
            stage.viewerControls.orient(preview.orientation);
            document.getElementById('status').textContent = preview.status;
            window.setMolecularEditMode(preview.mode);
        }
    };
    window.showCropPreview = async data => {
        window.stopCropPreview();
        if (!window.loaded || !window.modelComponent || window.normalModePreview
                || data.stamp !== window.documentStamp || data.document_token !== window.documentToken) return false;
        const preview = {source: window.modelComponent, component: null, review: null,
            orientation: stage.viewerControls.getOrientation().clone(), mode: window.builderMode,
            status: document.getElementById('status').textContent, data};
        window.cropPreview = preview;
        window.setMolecularEditMode(0);
        let component;
        try {
            component = await stage.loadFile(new Blob([data.candidate.viewer_molblock || data.candidate.molblock], {type: 'text/plain'}), {ext: 'sdf'});
            if (window.cropPreview !== preview || window.modelComponent !== preview.source
                    || data.stamp !== window.documentStamp || data.document_token !== window.documentToken) {
                stage.removeComponent(component);return false;
            }
            if (component.structure.atomCount !== data.candidate.atoms.length) throw Error('Crop candidate atom count mismatch');
            preview.component = component;
            // SDF display coordinates are rounded; use the checked candidate coordinates for every atom.
            component.structure.eachAtom(atom => {
                const point = data.candidate.atoms[atom.index];[atom.x,atom.y,atom.z] = [point.x,point.y,point.z];
            });
            component.addRepresentation('ball+stick', {color: 'element'});
            const caps = data.candidate.atom_ids.map((id,i) => data.cap_ids.includes(id) ? i : -1).filter(i => i >= 0);
            if (caps.length) component.addRepresentation('ball+stick', {name: 'crop-caps', sele: '@'+caps.join(','), color: '#e69519', radiusScale: 1.3});
            const review = new NGL.Shape('crop-review');
            const positions = data.candidate.atoms.map(a => [a.x,a.y,a.z]);
            for (const link of data.candidate.bonds) {
                if (!['dative','zero'].includes(link.kind)) continue;
                const a=positions[link.a-1], b=positions[link.b-1], delta=b.map((v,i) => v-a[i]);
                if (Math.hypot(...delta)<1e-8) continue;
                const start=a.map((v,i) => v+.18*delta[i]), end=b.map((v,i) => v-.22*delta[i]);
                if (link.kind==='dative') review.addArrow(start,end,[.16,.48,.64],.09);
                else for (let i=0;i<6;i++) review.addCylinder(start.map((v,k)=>v+(end[k]-v)*i/6),start.map((v,k)=>v+(end[k]-v)*(i+.5)/6),[.55,.46,.56],.045);
            }
            // Removed nuclei and the exact Cartesian box are separate read-only review geometry.
            preview.source.structure.eachAtom(atom => {
                if (!data.candidate.atom_ids.includes(window.atomIds[atom.index])) review.addSphere([atom.x,atom.y,atom.z],[.76,.25,.25],.13);
            });
            const corners=[];
            for (let n=0;n<8;n++) corners.push([0,1,2].map(k=>(n&(1<<k))?data.maximum[k]:data.minimum[k]));
            for (let n=0;n<8;n++) for (let k=0;k<3;k++) {
                const next=n^(1<<k);if(next<=n)continue;
                if(Math.hypot(...corners[n].map((v,i)=>v-corners[next][i]))>1e-8)review.addCylinder(corners[n],corners[next],[.25,.61,.62],.015);
            }
            preview.review=stage.addComponentFromObject(review);preview.review.addRepresentation('buffer');
            preview.source.setVisibility(false);
            if (window.molecularLinksComponent) window.molecularLinksComponent.setVisibility(false);
            component.autoView(0);stage.handleResize();
            document.getElementById('status').textContent=data.label+' · '+positions.length+' atoms · +H '+caps.length;
            return true;
        } catch (error) {
            if (component && component!==preview.component) stage.removeComponent(component);
            if (window.cropPreview===preview) window.stopCropPreview();
            window.cropPreviewError=String(error);return false;
        }
    };

    window.cancelRectangleSelection = () => {
        window.rectangleEdit = null;
        box.style.display = 'none';
    };
    window.cancelAtomDrag = () => {
        const edit = window.dragEdit;
        window.dragEdit = null;
        if (!edit) return;
        for (const member of edit.members) {
            const atom = edit.component.structure.getAtomProxy(member.index);
            [atom.x, atom.y, atom.z] = member.before;
        }
        edit.component.updateRepresentations({position: true});
        window.updateMolecularLinks();
    };
    window.setGroupDragSelection = data => {
        window.groupDragSelection = data;
        const edit = window.dragEdit;
        if (edit && edit.kind === 'group' && (edit.stamp !== data.stamp
                || edit.document_token !== data.document_token
                || JSON.stringify(edit.selected_atom_ids) !== JSON.stringify(data.atom_ids))) {
            window.cancelAtomDrag();
            dragCancelled = true;
        }
    };

    const dragAtoms = (viewer, dx, dy) => {
        if (dragCancelled || !window.loaded || window.normalModePreview || window.cropPreview) return;
        const picked = viewer.transformAtom, component = viewer.transformComponent;
        if (!picked || component !== window.modelComponent || !window.atomIds[picked.index]) return;
        if (!window.dragEdit) {
            const group = window.builderMode === 10;
            const data = window.groupDragSelection;
            if (group && (!data || data.stamp !== window.documentStamp
                    || data.document_token !== window.documentToken || !data.atom_ids.length)) return;
            const identities = group ? data.atom_ids.slice() : [window.atomIds[picked.index]];
            const indices = identities.map(id => window.atomIds.indexOf(id));
            if (indices.some(i => i < 0 || (window.frozenIndices || []).includes(i + 1))
                    || !indices.includes(picked.index)) return;
            const atom = component.structure.getAtomProxy(picked.index);
            viewer.transformAtom = atom;
            window.dragEdit = {atom, component, index: atom.index + 1,
                before: [atom.x, atom.y, atom.z], id: window.atomIds[atom.index],
                stamp: window.documentStamp, document_token: window.documentToken,
                kind: group ? 'group' : 'atom', selected_atom_ids: identities,
                members: indices.map(index => {
                    const member = component.structure.getAtomProxy(index);
                    return {index, before: [member.x, member.y, member.z]};
                })};
        }
        const edit = window.dragEdit;
        viewer.trackballControls.panAtom(dx, dy);
        const delta = [edit.atom.x, edit.atom.y, edit.atom.z].map((v, i) => v - edit.before[i]);
        if (delta.some(v => !Number.isFinite(v))) {
            window.cancelAtomDrag(); dragCancelled = true; return;
        }
        for (const member of edit.members) {
            const atom = component.structure.getAtomProxy(member.index);
            [atom.x, atom.y, atom.z] = member.before.map((v, i) => v + delta[i]);
        }
        component.updateRepresentations({position: true});
        window.updateMolecularLinks();
    };
    const leftCameraBindings = [
        ['drag-left', NGL.MouseActions.rotateDrag],
        ['drag-ctrl-left', NGL.MouseActions.panDrag],
        ['drag-shift-left', NGL.MouseActions.zoomDrag],
        ['drag-ctrl-shift-left', NGL.MouseActions.rotateComponentDrag]
    ];
    window.setAtomDragMode = enabled => {
        window.cancelAtomDrag();
        window.atomDragEnabled = enabled;
        stage.mouseControls.remove('drag-*-left');
        if (enabled) {
            // Explicit edit modes own all left-drag modifiers. Ctrl-rectangle
            // must never fall through to the default camera-pan binding.
            for (let key = 0; key < 16; key++) {
                const parts = ['drag'];
                for (const [bit, name] of [[1,'alt'],[2,'ctrl'],[4,'meta'],[8,'shift']])
                    if (key & bit) parts.push(name);
                parts.push('left');
                stage.mouseControls.add(parts.join('-'), dragAtoms);
            }
        } else if (window.builderMode !== 9) {
            for (const [trigger, action] of leftCameraBindings) stage.mouseControls.add(trigger, action);
        }
    };
    window.setMolecularEditMode = mode => {
        window.cancelRectangleSelection();
        if (window.normalModePreview || window.cropPreview) mode = 0;
        window.builderMode = mode;
        window.setAtomDragMode(mode === 1 || mode === 10);
    };

    // Normal-mode preview and construction retain their original interfaces.
    window.showNormalMode = data => {
        if (window.cropPreview) return false;
        const component = window.modelComponent;
        if (!window.loaded || !component || window.documentStamp !== data.stamp
                || component.structure.atomCount !== data.base.length) return false;
        if (!window.normalModePreview) {window.normalModePreview = data; window.setMolecularEditMode(0);}
        component.structure.eachAtom(atom => {
            const point = data.base[atom.index], vector = data.vector[atom.index];
            [atom.x, atom.y, atom.z] = point.map((v, i) => v + data.scale * vector[i]);
        });
        component.updateRepresentations({position: true}); window.updateMolecularLinks(); return true;
    };
    window.stopNormalMode = () => {
        const data = window.normalModePreview, component = window.modelComponent;
        window.normalModePreview = null;
        if (data && component && window.documentStamp === data.stamp
                && component.structure.atomCount === data.base.length) {
            component.structure.eachAtom(atom => {[atom.x, atom.y, atom.z] = data.base[atom.index];});
            component.updateRepresentations({position: true}); window.updateMolecularLinks();
        }
    };
    window.pointOnViewPlane = () => {
        const mouse = stage.mouseObserver.canvasPosition, viewer = stage.viewer;
        const x = 2 * mouse.x / viewer.width - 1, y = 2 * mouse.y / viewer.height - 1;
        const near = new NGL.Vector3(x,y,-1).unproject(viewer.camera);
        const far = new NGL.Vector3(x,y,1).unproject(viewer.camera), delta = far.clone().sub(near);
        if (Math.abs(delta.z) < 1e-12) return [0,0,0];
        const point = near.add(delta.multiplyScalar(-near.z / delta.z));
        point.applyMatrix4(new NGL.Matrix4().getInverse(viewer.rotationGroup.matrix));
        point.sub(viewer.translationGroup.position);
        if (window.modelComponent) point.applyMatrix4(new NGL.Matrix4().getInverse(window.modelComponent.matrix));
        return [point.x,point.y,point.z];
    };
    window.builderPick = picking => {
        if (!bridge) return;
        const atom = picking && picking.atom, bond = picking && picking.bond, object = picking && picking.object;
        const match = object && typeof object.name === 'string' && object.name.match(/^molecular-link:([0-9]+):([0-9]+)$/);
        const indices = bond ? [bond.atom1.index,bond.atom2.index] : match ? [Number(match[1])-1,Number(match[2])-1] : [];
        bridge.proposeBuild(JSON.stringify({mode: window.builderMode,
            atom_id: atom && (window.atomIds || [])[atom.index],
            bond_ids: indices.map(i => (window.atomIds || [])[i]),
            position: window.pointOnViewPlane(), stamp: window.documentStamp}));
    };

    const beginAtomDrag = event => {
        if (!window.atomDragEnabled) return;
        dragCancelled = false;
        const pointer = event.touches && event.touches[0] || event, rect = canvas.getBoundingClientRect();
        const x = (pointer.clientX - rect.left) * stage.viewer.width / rect.width;
        const y = (rect.bottom - pointer.clientY) * stage.viewer.height / rect.height;
        const picking = stage.pickingControls.pick(x,y);
        stage.transformAtom = picking && picking.atom;
        stage.transformComponent = picking && picking.component;
    };
    canvas.addEventListener('mousedown', beginAtomDrag);
    canvas.addEventListener('touchstart', beginAtomDrag);
    const finishAtomDrag = () => {
        const edit = window.dragEdit;
        if (!edit) {dragCancelled = false; return;}
        const payload = {before: edit.before, after: [edit.atom.x,edit.atom.y,edit.atom.z],
            atom_id: edit.id, stamp: edit.stamp, document_token: edit.document_token,
            kind: edit.kind, selected_atom_ids: edit.selected_atom_ids};
        // Validation may refuse or outlive the gesture. Restore all buffers
        // first; the document owner renders an accepted candidate afterwards.
        window.cancelAtomDrag(); dragCancelled = false;
        if (bridge) bridge.proposeGeometry(edit.index, JSON.stringify(payload));
    };
    window.addEventListener('mouseup', finishAtomDrag);
    window.addEventListener('touchend', finishAtomDrag);

    const orientation = () => Array.from(stage.viewerControls.getOrientation().elements);
    canvas.addEventListener('mousedown', event => {
        if (window.builderMode !== 9 || event.button !== 0 || !window.loaded
                || !window.modelComponent || window.atomIds.length !== window.modelComponent.structure.atomCount) return;
        window.rectangleEdit = {x: event.clientX, y: event.clientY,
            additive: event.ctrlKey || event.metaKey, stamp: window.documentStamp,
            document_token: window.documentToken, orientation: orientation()};
        Object.assign(box.style, {left: event.clientX+'px', top: event.clientY+'px',
            width: '0px', height: '0px', display: 'block'});
        event.preventDefault();
    });
    window.addEventListener('mousemove', event => {
        const edit = window.rectangleEdit;
        if (!edit) return;
        Object.assign(box.style, {left: Math.min(edit.x,event.clientX)+'px', top: Math.min(edit.y,event.clientY)+'px',
            width: Math.abs(event.clientX-edit.x)+'px', height: Math.abs(event.clientY-edit.y)+'px'});
    });
    window.addEventListener('mouseup', event => {
        const edit = window.rectangleEdit;
        if (!edit || event.button !== 0) return;
        window.cancelRectangleSelection();
        if (edit.stamp !== window.documentStamp || edit.document_token !== window.documentToken
                || orientation().some((v,i) => Math.abs(v-edit.orientation[i]) > 1e-9)) return;
        const rect = canvas.getBoundingClientRect(), identities = [];
        const x0 = Math.min(edit.x,event.clientX), x1 = Math.max(edit.x,event.clientX);
        const y0 = Math.min(edit.y,event.clientY), y1 = Math.max(edit.y,event.clientY);
        if (Math.hypot(event.clientX-edit.x,event.clientY-edit.y) < 4) {
            const picking = stage.pickingControls.pick((event.clientX-rect.left)*stage.viewer.width/rect.width,
                (rect.bottom-event.clientY)*stage.viewer.height/rect.height);
            if (picking && picking.atom && picking.component === window.modelComponent)
                identities.push(window.atomIds[picking.atom.index]);
        } else {
            window.modelComponent.structure.eachAtom(atom => {
                const point = atom.positionToVector3().applyMatrix4(window.modelComponent.matrix)
                    .add(stage.viewer.translationGroup.position).applyMatrix4(stage.viewer.rotationGroup.matrix)
                    .project(stage.viewer.camera);
                if (![point.x,point.y,point.z].every(Number.isFinite) || point.z < -1 || point.z > 1
                        || point.x < -1 || point.x > 1 || point.y < -1 || point.y > 1) return;
                const x = rect.left + (point.x+1)*rect.width/2, y = rect.top + (1-point.y)*rect.height/2;
                if (x >= x0 && x <= x1 && y >= y0 && y <= y1) identities.push(window.atomIds[atom.index]);
            });
        }
        if (bridge) bridge.proposeSelection(JSON.stringify({atom_ids: identities, additive: edit.additive,
            stamp: edit.stamp, document_token: edit.document_token}));
    });
    stage.viewerControls.signals.changed.add(() => window.cancelRectangleSelection());
    window.addEventListener('blur', () => {
        window.cancelRectangleSelection(); window.cancelAtomDrag(); dragCancelled = false;
    });
    document.addEventListener('keydown', event => {
        if (event.key === 'Escape') {
            if (window.rectangleEdit) {window.cancelRectangleSelection(); event.preventDefault();}
            if (window.dragEdit) {window.cancelAtomDrag(); dragCancelled = true; event.preventDefault();}
        }
    });
})();
