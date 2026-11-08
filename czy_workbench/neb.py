"""Improved-tangent/climbing-image NEB with a bounded FIRE optimizer.

Caller supplies an energy and Cartesian gradient per image. Coordinates are
angstrom, energies eV, gradients eV/angstrom; FIRE time is an optimizer parameter.
Henkelman/Jonsson 2000, doi:10.1063/1.1323224 and 10.1063/1.1329672.
"""
def band_forces(positions,energies,gradients,spring=.1,climb=False):
    import numpy as np
    x=np.asarray(positions,dtype=float);e=np.asarray(energies,dtype=float);g=np.asarray(gradients,dtype=float)
    if x.ndim!=3 or x.shape[-1]!=3 or len(x)<3 or g.shape!=x.shape or e.shape!=(len(x),) or not np.isfinite(x).all() or not np.isfinite(e).all() or not np.isfinite(g).all():raise ValueError('NEB 图像、能量或梯度无效')
    forces=np.zeros_like(x);highest=1+int(np.argmax(e[1:-1]))
    for i in range(1,len(x)-1):
        forward=x[i+1]-x[i];backward=x[i]-x[i-1]
        if e[i+1]>e[i]>e[i-1]:tangent=forward
        elif e[i+1]<e[i]<e[i-1]:tangent=backward
        else:
            larger=max(abs(e[i+1]-e[i]),abs(e[i-1]-e[i]));smaller=min(abs(e[i+1]-e[i]),abs(e[i-1]-e[i]))
            if larger<1e-14:tangent=forward+backward
            elif e[i+1]>e[i-1]:tangent=forward*larger+backward*smaller
            else:tangent=forward*smaller+backward*larger
        length=float(np.linalg.norm(tangent))
        if length<1e-12:raise ValueError('NEB 相邻图像重合或切线退化')
        tangent=tangent/length;physical=-g[i];parallel=float(np.vdot(physical,tangent))
        if climb and i==highest:forces[i]=physical-2*parallel*tangent
        else:forces[i]=physical-parallel*tangent+spring*(np.linalg.norm(forward)-np.linalg.norm(backward))*tangent
    return forces,highest

def optimize_band(initial,evaluate,*,spring=.1,force_tolerance=.05,max_steps=300,climb=True,climb_start=20,max_step=.1,callback=None):
    import numpy as np
    if not 0<spring<=10 or not 1e-5<=force_tolerance<=1 or type(max_steps)is not int or not 1<=max_steps<=2000:raise ValueError('NEB 优化参数无效')
    x=np.asarray(initial,dtype=float).copy();fixed=x[[0,-1]].copy();velocity=np.zeros_like(x[1:-1]);dt=.1;alpha=.1;positive=0;climbing=False;history=[]
    for iteration in range(max_steps+1):
        records=[evaluate(i,p.copy()) for i,p in enumerate(x)];energies=np.array([r[0] for r in records]);gradients=np.array([r[1] for r in records])
        forces,highest=band_forces(x,energies,gradients,spring,climbing);maximum=float(np.linalg.norm(forces[1:-1],axis=-1).max())
        if climb and not climbing and (iteration>=climb_start or maximum<=force_tolerance):
            climbing=True;velocity[:]=0;positive=0;dt=.1;alpha=.1
            forces,highest=band_forces(x,energies,gradients,spring,True);maximum=float(np.linalg.norm(forces[1:-1],axis=-1).max())
        converged=maximum<=force_tolerance and (climbing or not climb)
        row=dict(iteration=iteration,max_neb_force_ev_per_angstrom=maximum,energies_ev=energies.tolist(),highest_image=highest,climbing=climbing)
        history.append(row)
        if callback:callback(x.copy(),row)
        if converged or iteration==max_steps:
            return dict(converged=converged,iterations=iteration,positions=x.tolist(),energies_ev=energies.tolist(),gradients_ev_per_angstrom=gradients.tolist(),
                max_neb_force_ev_per_angstrom=maximum,highest_image=highest,climbing=climbing,history=history,
                endpoint_max_physical_force_ev_per_angstrom=[float(np.linalg.norm(gradients[i],axis=-1).max()) for i in [0,-1]],
                highest_max_physical_force_ev_per_angstrom=float(np.linalg.norm(gradients[highest],axis=-1).max()),
                scope='NEB projected-force convergence; endpoint minima, one negative Hessian mode and IRC connectivity require independent checks.')
        f=forces[1:-1];power=float(np.vdot(velocity,f))
        if power>0:
            positive+=1
            if positive>5:dt=min(dt*1.1,1.);alpha*=.99
        else:positive=0;dt*=.5;alpha=.1;velocity[:]=0
        norm=float(np.linalg.norm(f));speed=float(np.linalg.norm(velocity))
        if norm:velocity=(1-alpha)*velocity+alpha*f/norm*speed
        velocity+=dt*f
        step=dt*velocity;largest=float(np.linalg.norm(step,axis=-1).max())
        if largest>max_step:step*=max_step/largest
        x[1:-1]+=step;x[[0,-1]]=fixed
