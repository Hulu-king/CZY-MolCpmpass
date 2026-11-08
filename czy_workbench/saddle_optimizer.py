"""Local first-order saddle refinement with exact Hessians and partitioned RFO.

Coordinates are Cartesian bohr; gradients and Hessians are Eh/bohr and
Eh/bohr^2. Rigid translations/rotations are removed at every geometry.
This is a deliberately local algorithm requiring one initial negative mode.
"""
import math

def vibrational_basis(coordinates):
    import numpy as np
    xyz=np.asarray(coordinates,dtype=float)
    if xyz.ndim!=2 or xyz.shape[1]!=3 or len(xyz)<2 or not np.isfinite(xyz).all():raise ValueError('鞍点坐标无效')
    centered=xyz-xyz.mean(axis=0);rigid=[]
    for axis in np.eye(3):
        rigid += [np.tile(axis,(len(xyz),1)).ravel(),np.cross(np.tile(axis,(len(xyz),1)),centered).ravel()]
    u,s,_=np.linalg.svd(np.array(rigid).T,full_matrices=True);rank=int(np.sum(s>max(s)*1e-8));basis=u[:,rank:]
    if not basis.shape[1]:raise ValueError('结构没有可优化的内部自由度')
    return basis

def partitioned_step(eigenvalues,gradient,mode,trust):
    """Restricted P-RFO in an orthonormal projected Cartesian eigenbasis."""
    import numpy as np
    h=np.asarray(eigenvalues,dtype=float);g=np.asarray(gradient,dtype=float)
    if h.ndim!=1 or g.shape!=h.shape or not np.isfinite(h).all() or not np.isfinite(g).all() or type(mode)is not int or not 0<=mode<len(h) or not math.isfinite(trust) or trust<=0:raise ValueError('P-RFO 输入无效')
    other=np.array([i for i in range(len(h)) if i!=mode],dtype=int)
    def block(indices,alpha,maximize):
        matrix=np.zeros((len(indices)+1,len(indices)+1));matrix[:-1,:-1]=np.diag(h[indices]/alpha);matrix[-1,:-1]=g[indices]/math.sqrt(alpha);matrix[:-1,-1]=matrix[-1,:-1];_,vectors=np.linalg.eigh(matrix);v=vectors[:,-1 if maximize else 0]
        if abs(v[-1])<1e-14:raise ValueError('P-RFO 模式与局部曲率不相容；请重新选择附近鞍点初猜')
        return v[:-1]/(math.sqrt(alpha)*v[-1])
    def step(alpha):
        value=np.zeros_like(g);value[[mode]]=block(np.array([mode]),alpha,True)
        if len(other):value[other]=block(other,alpha,False)
        return value
    value=step(1.)
    if np.linalg.norm(value)<=trust:return value
    lower=1.;upper=2.
    while np.linalg.norm(step(upper))>trust:
        upper*=2
        if upper>1e16:raise ValueError('P-RFO 步长限制未收敛')
    for _ in range(60):
        middle=(lower+upper)/2;value=step(middle)
        if np.linalg.norm(value)>trust:lower=middle
        else:upper=middle
    return step(upper)

def refine(coordinates,evaluate,*,max_steps=80,trust_bohr=.1,max_trust_bohr=.3,gradient_tolerance=1e-5,callback=None):
    import numpy as np
    xyz=np.asarray(coordinates,dtype=float).copy();vibrational_basis(xyz)
    if type(max_steps)is not int or not 1<=max_steps<=300 or any(isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) for v in [trust_bohr,max_trust_bohr,gradient_tolerance]) or not .001<=trust_bohr<=max_trust_bohr<=.5 or not 1e-7<=gradient_tolerance<=1e-4:raise ValueError('鞍点优化参数无效')
    rows=[];attempts=[];previous_mode=None;trust=trust_bohr;negative_limit=1e-5
    def state(points):
        energy,gradient,hessian=evaluate(points);g=np.asarray(gradient,dtype=float).ravel();h=np.asarray(hessian,dtype=float);size=xyz.size
        if not math.isfinite(energy) or g.shape!=(size,) or h.shape!=(size,size) or not np.isfinite(g).all() or not np.isfinite(h).all() or np.max(abs(h-h.T))>1e-6:raise ValueError('鞍点能量、梯度或对称 Hessian 无效')
        basis=vibrational_basis(points);values,vectors=np.linalg.eigh(basis.T@((h+h.T)/2)@basis);modes=basis@vectors
        return float(energy),g,h,values,modes
    current=state(xyz)
    def report(converged,termination):
        return dict(kind='molcpmpass_saddle_optimization',schema_version=1,converged=converged,termination=termination,coordinates_bohr=xyz.tolist(),energy_hartree=current[0],max_gradient_hartree_bohr=float(np.max(abs(current[1]))),trajectory=rows,attempts=attempts,settings=dict(max_steps=max_steps,initial_trust_bohr=trust_bohr,max_trust_bohr=max_trust_bohr,gradient_tolerance_hartree_bohr=gradient_tolerance,negative_eigenvalue_threshold_hartree_bohr2=negative_limit,minimum_mode_overlap=.5),method='Exact-Hessian projected Cartesian restricted partitioned rational-function optimization; one uphill mode, remaining modes downhill.',scope='Local gas-phase saddle refinement from a near-saddle guess with one negative curvature. No global TS discovery, constraints, periodic system or reaction identity assignment. Final mass-weighted Hessian and two-sided IRC remain separate gates.')
    for iteration in range(max_steps+1):
        energy,g,h,values,modes=current;negative=np.where(values < -negative_limit)[0]
        if len(negative)!=1:
            if iteration==0:raise ValueError('局部鞍点优化需要初猜恰好一个明确负曲率；请先扫描或 NEB 获得附近初猜')
            return report(False,'lost_first_order_curvature')
        chosen=int(negative[0]);mode=modes[:,chosen];overlap=1. if previous_mode is None else abs(float(mode@previous_mode))
        if overlap<.5:return report(False,'mode_tracking_lost')
        row=dict(iteration=iteration,energy_hartree=energy,coordinates_bohr=xyz.tolist(),max_gradient_hartree_bohr=float(np.max(abs(g))),negative_eigenvalues=int(len(negative)),projected_eigenvalues_hartree_bohr2=values.tolist(),mode_overlap=overlap,trust_bohr=trust);rows.append(row)
        if callback:callback(report(False,'running'))
        if np.max(abs(g))<=gradient_tolerance:return report(True,'full_gradient_and_first_order_curvature')
        if iteration==max_steps:return report(False,'step_limit')
        accepted=False
        for attempt in range(16):
            step=modes@partitioned_step(values,modes.T@g,chosen,trust);trial=xyz+step.reshape(xyz.shape);trial_state=state(trial);delta=trial_state[0]-energy;prediction=float(g@step+.5*step@h@step);quality=1-abs(delta-prediction)/max(abs(prediction),1e-9);trial_neg=int(np.sum(trial_state[3]<-negative_limit));trial_mode=trial_state[4][:,int(np.argmin(trial_state[3]))];trial_overlap=abs(float(trial_mode@mode));accept=quality>=0 and trial_neg==1 and trial_overlap>=.5
            attempts.append(dict(iteration=iteration,attempt=attempt,accepted=bool(accept),energy_change_hartree=delta,predicted_change_hartree=prediction,quality=quality,step_norm_bohr=float(np.linalg.norm(step)),trial_negative_eigenvalues=trial_neg,trial_mode_overlap=trial_overlap))
            if accept:
                xyz=trial;current=trial_state;previous_mode=mode;accepted=True
                if quality>=.75:trust=min(max_trust_bohr,trust*math.sqrt(2))
                elif quality<.5:trust*=.5
                break
            trust*=.5
            if trust<1e-6:break
        if not accepted:return report(False,'trust_region_stalled')
    return report(False,'step_limit')
