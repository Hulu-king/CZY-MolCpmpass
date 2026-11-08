"""Finite-step mass-weighted downhill tracking with midpoint correction and backtracking."""
def trace_downhill(saddle,mode,masses,evaluate,*,sign=1,step=.03,initial_displacement=.03,max_steps=300,gradient_tolerance=.00085,callback=None):
    import numpy as np
    r=np.asarray(saddle,dtype=float);direction=np.asarray(mode,dtype=float);mass=np.asarray(masses,dtype=float)
    if r.ndim!=2 or r.shape[-1]!=3 or direction.shape!=r.shape or mass.shape!=(len(r),) or not np.isfinite(r).all() or not np.isfinite(direction).all() or not np.isfinite(mass).all() or (mass<=0).any():raise ValueError('IRC 坐标、模式或质量无效')
    if sign not in {-1,1} or not .0001<=step<=.2 or not .0001<=initial_displacement<=.2 or type(max_steps)is not int or not 1<=max_steps<=2000 or gradient_tolerance<=0:raise ValueError('IRC 跟踪参数无效')
    root=np.sqrt(mass)[:,None];tangent=direction*root;length=float(np.linalg.norm(tangent))
    if length<1e-12:raise ValueError('IRC 起始位移模式为零')
    q0=r*root;energy0,gradient0=evaluate(r);q=q0+sign*initial_displacement*tangent/length
    energy,gradient=evaluate(q/root)
    if energy>=energy0:raise ValueError('沿虚频方向的起始位移没有降低能量；请进一步收敛过渡态并检查步长')
    points=[];arc=initial_displacement;current_step=step
    def record(index):
        row=dict(step=index,arc_sqrt_amu_angstrom=arc,coordinates_angstrom=(q/root).tolist(),energy_hartree=float(energy),
            max_gradient_hartree_per_angstrom=float(np.max(np.abs(gradient))))
        points.append(row)
        if callback:callback(row)
    record(0)
    for iteration in range(1,max_steps+1):
        if float(np.max(np.abs(gradient)))<=gradient_tolerance:
            return dict(converged=True,termination='gradient_threshold',points=points,sign=sign)
        gq=np.asarray(gradient)/root;norm=float(np.linalg.norm(gq))
        if not np.isfinite(gq).all() or norm<1e-16:raise ValueError('IRC 质量加权梯度无效')
        accepted=False;trial_step=current_step
        for attempt in range(20):
            middle=q-.5*trial_step*gq/norm;_,middle_gradient=evaluate(middle/root);mid=np.asarray(middle_gradient)/root;midnorm=float(np.linalg.norm(mid))
            if not np.isfinite(mid).all() or midnorm<1e-16:trial_step*=.5;continue
            trial=q-trial_step*mid/midnorm;trial_energy,trial_gradient=evaluate(trial/root)
            if not np.isfinite(trial_energy) or not np.isfinite(trial_gradient).all():raise ValueError('IRC 能量/梯度非有限')
            if trial_energy<energy:
                previous=q;q=trial;arc+=float(np.linalg.norm(q-previous));energy=float(trial_energy);gradient=np.asarray(trial_gradient);accepted=True;break
            trial_step*=.5
            if trial_step<1e-7:break
        if not accepted:return dict(converged=False,termination='descent_stalled',points=points,sign=sign)
        current_step=min(step,trial_step*1.2);record(iteration)
    return dict(converged=False,termination='step_limit',points=points,sign=sign)
