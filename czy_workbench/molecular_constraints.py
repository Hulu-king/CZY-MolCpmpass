"""Equality-constrained molecular force-field optimization, without penalty energy."""
import json,math,sys
try:from .molecular_geometry import normalize_constraints,coordinate_value,angular_difference,constraint_observations
except ImportError:from molecular_geometry import normalize_constraints,coordinate_value,angular_difference,constraint_observations

def _coordinate_residuals(positions, definitions):
    values = []
    for row, indices in definitions:
        value = coordinate_value(positions, row['kind'], indices)
        delta = angular_difference(value, row['target']) if row['kind'] == 'D' else value - row['target']
        values.append(delta if row['kind'] == 'B' else math.radians(delta))
    return values


def _coordinate_jacobian(x, unpack, free, definitions):
    """The optimizer and result reader use the same Cartesian differences."""
    import numpy as np
    matrix = np.zeros((len(definitions), len(free)))
    step_angstrom = 1e-5
    relevant = {3 * i + j for _, indices in definitions for i in indices for j in range(3)}
    for col, entry in enumerate(free):
        if entry not in relevant:
            continue
        forward = x.copy()
        backward = x.copy()
        forward[col] += step_angstrom
        backward[col] -= step_angstrom
        delta = (np.asarray(_coordinate_residuals(unpack(forward).reshape((-1, 3)), definitions))
                 - np.asarray(_coordinate_residuals(unpack(backward).reshape((-1, 3)), definitions)))
        for row, (definition, _) in enumerate(definitions):
            if definition['kind'] == 'D':
                delta[row] = (delta[row] + math.pi) % (2 * math.pi) - math.pi
        matrix[:, col] = delta / (2 * step_angstrom)
    return matrix


def projected_gradient_norm(xyz, ids, rows, frozen_ids, gradient):
    """Recompute the free equality-tangent gradient, in gradient's units.

    Positions are in angstrom. Gradient must use energy/angstrom in the
    same atom order; frozen Cartesian components do not enter the norm.
    """
    import numpy as np
    rows = normalize_constraints(rows, ids)
    full = np.asarray(xyz, dtype=float).ravel()
    values = np.asarray(gradient, dtype=float).ravel()
    if full.size != 3 * len(ids) or values.size != full.size or not np.isfinite(full).all() or not np.isfinite(values).all():
        raise ValueError('投影梯度的坐标、原子身份或梯度维度无效')
    free = np.array([i for i in range(full.size) if ids[i // 3] not in frozen_ids], dtype=int)
    if not len(free):
        raise ValueError('没有可优化的坐标')
    index_map = {identity: i for i, identity in enumerate(ids)}
    definitions = [(row, [index_map[i] for i in row['atom_ids']]) for row in rows
                   if not all(i in frozen_ids for i in row['atom_ids'])]

    def unpack(x):
        positions = full.copy()
        positions[free] = x
        return positions

    matrix = _coordinate_jacobian(full[free], unpack, free, definitions)
    values = values[free]
    projected = values - (matrix.T @ np.linalg.lstsq(matrix.T, values, rcond=1e-10)[0]
                          if len(definitions) else 0)
    if not np.isfinite(projected).all():
        raise ValueError('等式投影梯度非有限')
    return float(np.max(np.abs(projected)))



def minimize_equalities(ff,xyz,ids,rows,frozen_ids,max_steps,*,gradient_tolerance=1e-3,energy_unit='kcal/mol',solver_ftol=1e-9,method='SLSQP'):
    try:
        import numpy as np
        import scipy
        from scipy.optimize import minimize
    except ImportError as exc:raise ValueError('内坐标约束优化需要科学计算环境中的 SciPy；当前环境未配置') from exc
    if method not in {'SLSQP','L-BFGS-B'} or (method=='L-BFGS-B' and energy_unit!='dimensionless'):
        raise ValueError('此求解器选择只用于已声明的无量纲几何整理')
    rows=normalize_constraints(rows,ids);full=np.asarray(xyz,dtype=float).ravel()
    free=np.array([i for i in range(len(full)) if ids[i//3] not in frozen_ids],dtype=int)
    index_map={value:i for i,value in enumerate(ids)}
    definitions=[]
    observations=constraint_observations(xyz,ids,rows)
    for row,observation in zip(rows,observations):
        indices=[index_map[i] for i in row['atom_ids']]
        if all(ids[i] in frozen_ids for i in indices):
            if not observation['satisfied']:raise ValueError('约束目标与全部已冻结的端点冲突')
            continue
        definitions.append((row,indices))
    if definitions and method!='SLSQP':raise ValueError('内坐标等式必须使用原有约束求解器')
    if not len(free):raise ValueError('没有可优化的坐标')
    def unpack(x):
        p=full.copy();p[free]=x
        if not np.isfinite(p).all() or abs(p).max()>10000:raise ValueError('约束优化产生无效坐标')
        return p
    evaluations=0
    def objective(x):
        nonlocal evaluations
        p=unpack(x);value=ff.CalcEnergy(tuple(p));gradient=np.asarray(ff.CalcGrad(tuple(p)))[free]
        if not math.isfinite(value) or not np.isfinite(gradient).all():raise ValueError('力场能量或梯度非有限')
        evaluations+=1
        return value,gradient
    def residual(x):
        return np.asarray(_coordinate_residuals(unpack(x).reshape((-1,3)),definitions))
    def jacobian(x):
        return _coordinate_jacobian(x,unpack,free,definitions)
    x0=full[free].copy()
    initial_j=jacobian(x0)
    if len(definitions) and np.linalg.matrix_rank(initial_j,tol=1e-8)<len(definitions):
        raise ValueError('内坐标约束互相依赖或初始几何退化，请删去重复约束或调整起点')
    count=0
    def progress(x):
        nonlocal count
        count+=1
        if count%10==0:print(json.dumps(dict(progress='constrained_optimization',iterations=count,energy=objective(x)[0],energy_unit=energy_unit)),file=sys.stderr,flush=True)
    options=dict(maxiter=max_steps,ftol=solver_ftol)
    if method=='L-BFGS-B':options['gtol']=gradient_tolerance
    result=minimize(objective,x0,method=method,jac=True,
        constraints=([dict(type='eq',fun=residual,jac=jacobian)] if definitions else []),
        callback=progress,options=options)
    positions=unpack(result.x).reshape((-1,3)).tolist()
    final=constraint_observations(positions,ids,rows)
    energy,gradient=objective(result.x);matrix=jacobian(result.x)
    projected=gradient-(matrix.T@np.linalg.lstsq(matrix.T,gradient,rcond=1e-10)[0] if len(definitions) else 0)
    max_projected=float(np.max(np.abs(projected)))
    satisfied=all(x['satisfied'] for x in final)
    converged=bool(result.success and satisfied and max_projected<=gradient_tolerance)
    return positions,dict(solver='SciPy '+method,scipy_version=scipy.__version__,solver_success=bool(result.success),
        solver_status=int(result.status),solver_message=str(result.message),iterations=int(result.nit),
        function_evaluations=int(result.nfev),gradient_evaluations=int(result.njev),
        objective_pair_evaluations_including_callback_and_final=evaluations,
        constraint_observations=final,constraints_satisfied=satisfied,converged=converged,
        max_projected_gradient=max_projected,projected_gradient_tolerance=gradient_tolerance,
        gradient_unit=energy_unit+'/angstrom',energy_value=energy,energy_unit=energy_unit,penalty_energy_used=False)
