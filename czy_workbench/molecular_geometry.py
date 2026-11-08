"""Internal coordinates and rigid branch edits, with explicit atom identities.

Lengths are angstrom and angles are degrees. No chemistry or Qt state is
inferred here. Result reads require an explicit completed-run digest.
Closed rings cannot be split into a movable rigid branch.
"""
from __future__ import annotations
import math
from itertools import product as _kinematic_product

COUNTS={'B':2,'A':3,'D':4}
TOLERANCES={'B':1e-5,'A':1e-3,'D':1e-3}


def proper_rotation_fit(source, target, *, require_unique_fitted=False):
    """Least-squares proper rotation; optionally require unique fitted vectors.

    A linear template has an unobservable roll, but its fitted vectors can still
    be unique. A nonlinear template collapsed onto a line, or a reflected
    isotropic fit with tied least singular values, has no unique derivative.
    """
    import numpy as np
    source, target = np.asarray(source,dtype=float), np.asarray(target,dtype=float)
    if (source.ndim != 2 or source.shape != target.shape or source.shape[1] != 3
            or not len(source) or not np.isfinite(source).all() or not np.isfinite(target).all()):
        raise ValueError('几何模板拟合需要相同维度的有限三维向量')
    left, singular, right = np.linalg.svd(source.T@target)
    sign = 1. if np.linalg.det(right.T@left.T) >= 0 else -1.
    if require_unique_fitted:
        tolerance = 256*np.finfo(float).eps*max(1.,float(singular[0]))
        required = min(2,int(np.linalg.matrix_rank(source)))
        if (int(np.count_nonzero(singular>tolerance)) < required
                or (required>1 and sign<0 and singular[1]-singular[2]<=tolerance)):
            raise ValueError('几何模板方向拟合退化，无法定义唯一梯度；请先明确位点或调整起始结构')
    return right.T@np.diag([1.,1.,sign])@left.T


class DistanceIntervalObjective:
    """Dimensionless construction cost, with a Cartesian 1/angstrom gradient.

    Rows contain ``(index_i, index_j, lower, upper)`` in the explicit atom order.
    A zero endpoint means no bound on that side. Each violated side contributes
    the squared violation divided by that endpoint squared. This is a geometric
    reference cost; neither its value nor its gradient is a physical energy or
    force. In particular, a stationary value need not satisfy all intervals.
    Explicit shape terms add unit-weight normalized site-fit residuals after
    the best proper rotation; no shape or ideal angle is inferred here.
    """

    MAX_PAYLOAD_BYTES = 8 * 1024 * 1024

    def __init__(self, atom_ids, pairs, *, shape_terms=None):
        import numpy as np
        if (not isinstance(atom_ids, list) or not 1 <= len(atom_ids) <= 500
                or any(not isinstance(i, str) or not i for i in atom_ids)
                or len(set(atom_ids)) != len(atom_ids)):
            raise ValueError('几何参考的原子身份无效')
        if (not isinstance(pairs, list)
                or len(pairs) > len(atom_ids) * (len(atom_ids) - 1) // 2):
            raise ValueError('距离区间须为无重复的原子对列表')
        checked = []
        seen = set()
        for row in pairs:
            if (not isinstance(row, (list, tuple)) or len(row) != 4
                    or type(row[0]) is not int or type(row[1]) is not int
                    or not 0 <= row[0] < row[1] < len(atom_ids)
                    or any(type(v) not in {int, float} or not math.isfinite(v) or v < 0
                           for v in row[2:])):
                raise ValueError('距离区间的原子索引或端点无效')
            a, b, lower, upper = row
            if ((a, b) in seen or lower == upper == 0
                    or (upper > 0 and lower > upper)):
                raise ValueError('距离区间重复、为空或上下界互相矛盾')
            seen.add((a, b))
            checked.append([a, b, float(lower), float(upper)])
        checked.sort(key=lambda row: (row[0], row[1]))
        self.atom_ids = tuple(atom_ids)
        # Keep the validated reference independent of its caller's mutable list.
        self.pairs = tuple(tuple(row) for row in checked)
        self._a = np.array([r[0] for r in checked], dtype=int)
        self._b = np.array([r[1] for r in checked], dtype=int)
        self._lower = np.array([r[2] for r in checked])
        self._upper = np.array([r[3] for r in checked])
        shape_terms = [] if shape_terms is None else shape_terms
        if not isinstance(shape_terms,list) or len(shape_terms)>128:
            raise ValueError('几何模板须为列表，最多128个中心')
        index = {identity:i for i,identity in enumerate(atom_ids)}
        self._shapes = [];self.shape_terms = []
        seen_centers = set()
        for term in shape_terms:
            if not isinstance(term,dict) or set(term)!={'center_atom_id','atom_ids','lengths_angstrom','directions'}:
                raise ValueError('几何模板字段无效')
            center, neighbors = term['center_atom_id'], term['atom_ids']
            lengths, directions = term['lengths_angstrom'], term['directions']
            if (not isinstance(center,str) or center not in index or center in seen_centers
                    or not isinstance(neighbors,list) or not 1<=len(neighbors)<=10
                    or any(not isinstance(i,str) or i not in index or i==center for i in neighbors)
                    or len(set(neighbors))!=len(neighbors)
                    or not isinstance(lengths,list) or len(lengths)!=len(neighbors)
                    or any(type(v) not in {int,float} or not math.isfinite(v) or not .2<=v<=10 for v in lengths)
                    or not isinstance(directions,list) or len(directions)!=len(neighbors)
                    or any(not isinstance(row,list) or len(row)!=3 or any(type(v) not in {int,float}
                           or not math.isfinite(v) for v in row) for row in directions)):
                raise ValueError('几何模板的中心、邻居、长度或方向无效')
            directions = np.asarray(directions,dtype=float)
            if np.max(np.abs(np.linalg.norm(directions,axis=1)-1.))>1e-10:
                raise ValueError('几何模板的参考方向须为单位向量')
            seen_centers.add(center)
            lengths = np.asarray(lengths,dtype=float)
            self._shapes.append((index[center],np.array([index[i] for i in neighbors]),lengths,directions))
            self.shape_terms.append((center,tuple(neighbors),tuple(lengths.tolist()),
                                     tuple(tuple(row) for row in directions.tolist())))
        self.shape_terms = tuple(self.shape_terms)

    def _distances(self, xyz):
        import numpy as np
        positions = np.asarray(xyz)
        if (positions.dtype.kind not in 'fiu' or positions.size != 3 * len(self.atom_ids)
                or positions.shape not in {(len(self.atom_ids), 3), (3 * len(self.atom_ids),)}):
            raise ValueError('几何成本的坐标维度或数值类型无效')
        positions = positions.astype(float, copy=False).reshape((-1, 3))
        if not np.isfinite(positions).all() or np.max(np.abs(positions)) > 10000:
            raise ValueError('几何成本的坐标非有限或超出允许范围')
        delta = positions[self._a] - positions[self._b]
        distances = np.linalg.norm(delta, axis=1)
        # There is no rotation-invariant differentiable repulsive direction at
        # coincidence. Refuse it rather than invent a zero gradient/minimum.
        if np.any((distances <= 1e-12) & (self._lower > 0)):
            raise ValueError('原子重合，距离区间梯度未定义；请先分开重合原子')
        return delta, distances

    def value_gradient(self, xyz):
        import numpy as np
        delta, distances = self._distances(xyz)
        lower = (self._lower > 0) & (distances < self._lower)
        upper = (self._upper > 0) & (distances > self._upper)
        residual = np.zeros(len(self.pairs))
        slope = np.zeros(len(self.pairs))
        for active, endpoint in [(lower, self._lower), (upper, self._upper)]:
            residual[active] = (distances[active] - endpoint[active]) / endpoint[active]
            slope[active] = 2 * residual[active] / endpoint[active]
        gradient = np.zeros((len(self.atom_ids), 3))
        factors = np.divide(slope, distances, out=np.zeros_like(slope), where=distances > 0)
        contribution = factors[:, None] * delta
        np.add.at(gradient, self._a, contribution)
        np.add.at(gradient, self._b, -contribution)
        shape_cost, shape_gradient, _ = self._shape_value_gradient(xyz)
        value = float(residual @ residual)+shape_cost
        gradient += shape_gradient
        if not math.isfinite(value) or not np.isfinite(gradient).all():
            raise ValueError('几何成本或梯度非有限')
        return value, gradient

    def _shape_value_gradient(self, xyz):
        """Envelope derivative of the minimum over proper rotations.

        Each declared site has unit weight in normalized Cartesian coordinates.
        The optimal rotation is stationary, so its derivative does not enter
        this gradient. This removes fourth-order flatness of pair distances at
        planar/linear references without altering the optimizer or its budget.
        """
        import numpy as np
        positions = np.asarray(xyz,dtype=float).reshape((-1,3))
        gradient = np.zeros_like(positions);cost = maximum = 0.
        for center,neighbors,lengths,directions in self._shapes:
            relative = (positions[neighbors]-positions[center])/lengths[:,None]
            rotation = proper_rotation_fit(directions,relative,require_unique_fitted=True)
            residual = relative-directions@rotation.T
            cost += float(np.sum(residual*residual))
            local = 2*residual/lengths[:,None]
            gradient[neighbors] += local;gradient[center] -= local.sum(axis=0)
            maximum = max(maximum,float(np.max(np.linalg.norm(residual,axis=1))))
        return cost,gradient,maximum

    # Compatibility with the existing equality solver's objective protocol.
    # Callers must explicitly pass dimensionless units; these names do not turn
    # a construction cost into force-field energy.
    def CalcEnergy(self, positions):
        return self.value_gradient(positions)[0]

    def CalcGrad(self, positions):
        return tuple(self.value_gradient(positions)[1].ravel())

    def observations(self, xyz, fixed_atom_ids=(), *, relative_tolerance=1e-5):
        """Report interval satisfaction separately from numerical stationarity."""
        import numpy as np
        if (not isinstance(fixed_atom_ids, (list, tuple))
                or any(i not in self.atom_ids for i in fixed_atom_ids)
                or len(set(fixed_atom_ids)) != len(fixed_atom_ids)
                or type(relative_tolerance) not in {int, float}
                or not math.isfinite(relative_tolerance) or relative_tolerance <= 0):
            raise ValueError('几何区间检查的冻结身份或容差无效')
        _, distances = self._distances(xyz)
        lower = np.maximum(self._lower - distances, 0)
        upper = np.where(self._upper > 0, np.maximum(distances - self._upper, 0), 0)
        absolute = np.maximum(lower, upper)
        relative = (np.divide(lower, self._lower, out=np.zeros_like(lower), where=self._lower > 0)
                    + np.divide(upper, self._upper, out=np.zeros_like(upper), where=self._upper > 0))
        fixed = np.array([self.atom_ids[a] in fixed_atom_ids and self.atom_ids[b] in fixed_atom_ids
                          for a, b, _, _ in self.pairs], dtype=bool)
        violated = relative > relative_tolerance
        _, _, shape_residual = self._shape_value_gradient(xyz)
        worst = sorted(np.flatnonzero(violated), key=lambda i: (-relative[i], self.pairs[i]))[:32]
        return dict(pair_count=len(self.pairs), fixed_pair_count=int(fixed.sum()),
                    movable_pair_count=int((~fixed).sum()), violated_pair_count=int(violated.sum()),
                    violated_fixed_pair_count=int((fixed & violated).sum()),
                    targets_satisfied=bool(not violated.any() and shape_residual<=relative_tolerance),
                    shape_count=len(self._shapes),max_shape_relative_residual=shape_residual,
                    target_relative_tolerance=relative_tolerance,
                    max_relative_violation=float(relative.max(initial=0)),
                    max_distance_violation_angstrom=float(absolute.max(initial=0)),
                    largest_violations=[dict(atom_ids=[self.atom_ids[self._a[i]], self.atom_ids[self._b[i]]],
                        lower_angstrom=float(self._lower[i]), upper_angstrom=float(self._upper[i]),
                        distance_angstrom=float(distances[i]), relative_violation=float(relative[i]),
                        both_fixed=bool(fixed[i])) for i in worst])

    def to_payload(self, reference):
        """Keep one exact, portable reference without indenting 125k pair rows.

        Numeric rows are a JSON string so nested archive pretty-printing cannot
        expand the reference past the existing 16 MiB archive limit. The digest
        detects inconsistent payloads, not authenticity; the source/reference
        identity must also be checked by the result owner.
        """
        import copy
        import hashlib
        import json
        if not isinstance(reference, dict):
            raise ValueError('几何参考来源须为对象')
        rows = json.dumps(self.pairs, separators=(',', ':'), allow_nan=False)
        if len(rows.encode('utf-8')) > self.MAX_PAYLOAD_BYTES:
            raise ValueError('几何参考超过可移植档案的读取上限')
        # Reject nonportable reference values at the producer, before a job can
        # publish coordinates whose target could not be saved/reopened.
        json.dumps(reference, allow_nan=False)
        payload = dict(kind='distance_interval_geometry', schema_version=2,
                    atom_ids=list(self.atom_ids), distance_unit='angstrom',
                    cost_unit='dimensionless', physical_potential=False,
                    pair_format='index_i_j_lower_upper', pairs_json=rows,
                    pairs_sha256=hashlib.sha256(rows.encode('utf-8')).hexdigest(),
                    shape_terms=[dict(center_atom_id=center,atom_ids=list(neighbors),lengths_angstrom=list(lengths),
                                     directions=[list(row) for row in directions])
                                 for center,neighbors,lengths,directions in self.shape_terms],
                    reference=copy.deepcopy(reference))
        payload['content_sha256'] = self._content_digest(payload)
        return payload

    @staticmethod
    def _content_digest(payload):
        import hashlib,json
        content = {key:value for key,value in payload.items() if key!='content_sha256'}
        encoded = json.dumps(content,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode('utf-8')
        if len(encoded)>12*1024*1024:raise ValueError('几何参考整体超过可移植档案的读取上限')
        return hashlib.sha256(encoded).hexdigest()

    @classmethod
    def from_payload(cls, payload):
        import hashlib
        import json
        if (not isinstance(payload, dict) or payload.get('kind') != 'distance_interval_geometry'
                or type(payload.get('schema_version')) is not int or payload['schema_version'] not in {1,2}
                or payload.get('distance_unit') != 'angstrom' or payload.get('cost_unit') != 'dimensionless'
                or payload.get('physical_potential') is not False
                or payload.get('pair_format') != 'index_i_j_lower_upper'
                or not isinstance(payload.get('reference'), dict)):
            raise ValueError('距离区间参考的格式或单位无效')
        rows = payload.get('pairs_json')
        if (not isinstance(rows, str) or len(rows.encode('utf-8')) > cls.MAX_PAYLOAD_BYTES
                or hashlib.sha256(rows.encode('utf-8')).hexdigest() != payload.get('pairs_sha256')):
            raise ValueError('距离区间参考内容与摘要不一致或超过读取上限')
        try:
            json.dumps(payload['reference'], allow_nan=False)
            if payload['schema_version']==2:
                if (not isinstance(payload.get('shape_terms'),list)
                        or cls._content_digest(payload)!=payload.get('content_sha256')):
                    raise ValueError('几何参考整体内容与摘要不一致')
            elif 'shape_terms' in payload or 'content_sha256' in payload:
                raise ValueError('旧版距离参考不能隐含新增几何模板')
            return cls(payload.get('atom_ids'), json.loads(rows), shape_terms=payload.get('shape_terms'))
        except (ValueError, TypeError, OverflowError, RecursionError) as exc:
            raise ValueError('距离区间参考内容无效') from exc

def minus(a,b):return [x-y for x,y in zip(a,b)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def unit(a):
    norm=math.sqrt(dot(a,a))
    if norm<1e-9:raise ValueError('重合或共线坐标不能定义此几何操作')
    return [x/norm for x in a]
def angular_difference(a,b):return (a-b+180.)%360.-180.

def coordinate_value(xyz,kind,indices):
    if kind not in COUNTS or len(indices)!=COUNTS[kind] or len(set(indices))!=len(indices):
        raise ValueError('内坐标须按顺序选择 2、3 或 4 个不同原子')
    p=[xyz[i] for i in indices]
    if any(len(v)!=3 or any(not math.isfinite(float(x)) for x in v) for v in p):raise ValueError('几何坐标包含非有限值')
    if kind=='B':return math.dist(p[0],p[1])
    if kind=='A':
        a,b=unit(minus(p[0],p[1])),unit(minus(p[2],p[1]))
        return math.degrees(math.atan2(math.sqrt(dot(cross(a,b),cross(a,b))),dot(a,b)))
    axis=unit(minus(p[2],p[1]));a=minus(p[0],p[1]);b=minus(p[3],p[2])
    v=unit([x-dot(a,axis)*u for x,u in zip(a,axis)])
    w=unit([x-dot(b,axis)*u for x,u in zip(b,axis)])
    return math.degrees(math.atan2(dot(cross(axis,v),w),dot(v,w)))

def target_value(kind,value):
    if kind not in COUNTS or isinstance(value,bool):raise ValueError('未知内坐标或无效目标值')
    try:value=float(value)
    except (TypeError,ValueError) as exc:raise ValueError('目标值须为明确数值') from exc
    if not math.isfinite(value):raise ValueError('目标值须为有限数值')
    if kind=='B' and not .2<=value<=100:raise ValueError('距离目标须为 0.2–100 Å')
    if kind=='A' and not .1<=value<=179.9:raise ValueError('键角目标须为 0.1–179.9°，避免线性奇点')
    if kind=='D':
        if not -180<=value<=180:raise ValueError('二面角目标须为 −180–180°')
        value=angular_difference(value,0.)
    return value

def normalize_constraints(rows,atom_ids):
    if not isinstance(rows,list) or len(rows)>32:raise ValueError('内坐标约束须为列表，最多 32 项')
    result=[];seen=set();known=set(atom_ids)
    for row in rows:
        if not isinstance(row,dict):raise ValueError('内坐标约束格式无效')
        kind=row.get('kind');ids=row.get('atom_ids')
        if kind not in COUNTS or not isinstance(ids,list) or len(ids)!=COUNTS[kind] or any(not isinstance(i,str) or i not in known for i in ids) or len(set(ids))!=len(ids):
            raise ValueError('内坐标约束的原子身份或顺序无效')
        key=(kind,min(tuple(ids),tuple(reversed(ids))))
        if key in seen:raise ValueError('同一内坐标重复约束，请先删除或修改原定义')
        seen.add(key)
        result.append(dict(kind=kind,atom_ids=list(ids),target=target_value(kind,row.get('target'))))
    return result

def constraint_observations(xyz,ids,rows):
    rows=normalize_constraints(rows,ids);mapping={v:i for i,v in enumerate(ids)}
    observed=[]
    for row in rows:
        value=coordinate_value(xyz,row['kind'],[mapping[v] for v in row['atom_ids']])
        residual=angular_difference(value,row['target']) if row['kind']=='D' else value-row['target']
        observed.append(dict(**row,value=value,residual=residual,unit='angstrom' if row['kind']=='B' else 'degree',
            tolerance=TOLERANCES[row['kind']],satisfied=abs(residual)<=TOLERANCES[row['kind']]))
    return observed


_KINEMATIC_EPS = 64 * math.ulp(1.)


CONSTRUCTION_MINIMUM_DISTANCE_ANGSTROM = .15


def _kinematic_down(x):
    return math.nextafter(float(x), -math.inf)


def _kinematic_up(x):
    return math.nextafter(float(x), math.inf)


def _kinematic_add(a, b):
    return _kinematic_down(a[0] + b[0]), _kinematic_up(a[1] + b[1])


def _kinematic_neg(a):
    return -a[1], -a[0]


def _kinematic_mul(a, b):
    values = [x*y for x, y in _kinematic_product(a, b)]
    return _kinematic_down(min(values)), _kinematic_up(max(values))


def _kinematic_square(a):
    lo = 0. if a[0] <= 0. <= a[1] else min(x*x for x in a)
    return max(0., _kinematic_down(lo)), _kinematic_up(max(x*x for x in a))


def _kinematic_root(a):
    if a[1] < 0.:
        raise ValueError('Negative squared-distance domain')
    return max(0., _kinematic_down(math.sqrt(max(0., a[0])))), _kinematic_up(math.sqrt(max(0., a[1])))


def _kinematic_trig(interval, name):
    lo, hi = interval
    function = getattr(math, name)
    values = [function(lo), function(hi)]
    offset = 0. if name == 'cos' else math.pi/2
    for k in range(math.ceil((lo-offset)/math.pi), math.floor((hi-offset)/math.pi)+1):
        values.append(1. if k % 2 == 0 else -1.)
    # A declared binary64/libm guard, independently checked against the
    # 80-digit Cartesian oracle. No physical acceptance tolerance changes.
    return max(-1., _kinematic_down(min(values)-_KINEMATIC_EPS)), min(1., _kinematic_up(max(values)+_KINEMATIC_EPS))


def _kinematic_radians(degrees):
    return _kinematic_mul(_kinematic_mul(degrees, (_kinematic_down(math.pi), _kinematic_up(math.pi))), (_kinematic_down(1/180), _kinematic_up(1/180)))


def _kinematic_angle_domain(target, tolerance):
    return _kinematic_radians((max(0., target-tolerance), min(180., target+tolerance)))


def _kinematic_distance3(r, s, theta):
    """Complete extrema over positive radial intervals and a [0,pi] angle.

    At fixed angle, d_squared is convex in both radii. Maximum is at a
    rectangle vertex. Minimum may also lie on an edge at r=s*cos(theta)
    or s=r*cos(theta); lower/lower alone is wrong for acute unequal arms.
    """
    if min(r[0], s[0]) <= 0. or theta[0] < 0. or theta[1] > _kinematic_up(math.pi):
        raise ValueError('Finite positive arms and a nonreflex angle required')
    def exact(x, y, t):
        # Stable near equal arms and an acute angle.
        return math.hypot(x-y, 2*math.sqrt(x*y)*math.sin(t/2))
    maximum = max(exact(x, y, theta[1]) for x, y in _kinematic_product(r, s))
    candidates = [exact(x, y, theta[0]) for x, y in _kinematic_product(r, s)]
    cosine = math.cos(theta[0])
    for y in s:
        x = y*cosine
        if r[0] <= x <= r[1]:candidates.append(exact(x, y, theta[0]))
    for x in r:
        y = x*cosine
        if s[0] <= y <= s[1]:candidates.append(exact(x, y, theta[0]))
    guard = _KINEMATIC_EPS*max(1., r[1]+s[1])
    return max(0., _kinematic_down(min(candidates)-guard)), _kinematic_up(maximum+guard)


def _kinematic_angle_from_distances(r, s, opposite):
    numerator = _kinematic_add(_kinematic_add(_kinematic_square(r), _kinematic_square(s)), _kinematic_neg(_kinematic_square(opposite)))
    denominator = _kinematic_mul((2., 2.), _kinematic_mul(r, s))
    if denominator[0] <= 0.:raise ValueError('A finite nonzero angle domain is not established')
    inverse = (_kinematic_down(1/denominator[1]), _kinematic_up(1/denominator[0]))
    cosine = _kinematic_mul(numerator, inverse)
    if cosine[1] < -1. or cosine[0] > 1.:
        raise ValueError('Distance context has no triangle')
    return max(0., _kinematic_down(math.acos(min(1., cosine[1])))-_KINEMATIC_EPS), min(math.pi, _kinematic_up(math.acos(max(-1., cosine[0])))+_KINEMATIC_EPS)


def _kinematic_distance4(r, s, t, alpha, beta, phi):
    """Conservative Cartesian 1-4 enclosure, retaining shared-variable scope.

    Natural interval arithmetic may be wider than the exact range. It never
    treats independently attainable interval endpoints as a common witness.
    Signed torsion is still enforced separately by the hard-coordinate check.
    """
    ca, cb, cp = _kinematic_trig(alpha, 'cos'), _kinematic_trig(beta, 'cos'), _kinematic_trig(phi, 'cos')
    sa, sb = _kinematic_trig(alpha, 'sin'), _kinematic_trig(beta, 'sin')
    value = _kinematic_add(_kinematic_add(_kinematic_square(r), _kinematic_square(s)), _kinematic_square(t))
    value = _kinematic_add(value, _kinematic_neg(_kinematic_mul((2., 2.), _kinematic_mul(_kinematic_mul(r, s), ca))))
    value = _kinematic_add(value, _kinematic_neg(_kinematic_mul((2., 2.), _kinematic_mul(_kinematic_mul(s, t), cb))))
    mixed = _kinematic_add(_kinematic_mul(ca, cb), _kinematic_neg(_kinematic_mul(_kinematic_mul(sa, sb), cp)))
    value = _kinematic_add(value, _kinematic_mul((2., 2.), _kinematic_mul(_kinematic_mul(r, t), mixed)))
    return _kinematic_root(value)


def _declared_coordinate_reference(atom_ids, pairs, rows, protected_pairs=(), *, fixed_pairs=(), shape_terms=None):
    """B then dependency-resolved A/D implications over the same source IDs.

    Bonds/declared fixed pairs retain their original domain unless an explicit
    B definition changes it. A/D endpoints receive only their proved distance
    implications. All other reference pairs remain byte-for-byte unchanged.
    Cycles without a bounded anchor remain unresolved, rather than guessed.
    """
    model = DistanceIntervalObjective(atom_ids, pairs, shape_terms=shape_terms)
    rows = normalize_constraints(rows, atom_ids)
    key = lambda values: tuple(sorted(values))
    native = {key([atom_ids[i], atom_ids[j]]):(lo, hi) for i, j, lo, hi in model.pairs}
    if any(lo < 0. or hi <= 0. or not math.isfinite(hi) for lo, hi in native.values()):
        raise ValueError('This candidate requires bounded finite source pairs')
    fixed = {key(p) for p in fixed_pairs}
    protected = {key(p) for p in protected_pairs} | fixed
    if not protected <= set(native):raise ValueError('Protected pair is absent from the source reference')
    canonical = []
    for row in rows:
        values = min(tuple(row['atom_ids']), tuple(reversed(row['atom_ids'])))
        canonical.append(dict(kind=row['kind'], atom_ids=values, target=row['target']))
    canonical.sort(key=lambda row: ('BAD'.index(row['kind']), row['atom_ids']))
    outputs = {key([row['atom_ids'][0], row['atom_ids'][-1]]) for row in canonical}
    explicit_b = {key(row['atom_ids']) for row in canonical if row['kind']=='B'}
    context = {p:bounds for p,bounds in native.items() if p not in outputs or p in protected-explicit_b or p in fixed}
    facts = {};records=[];pending=list(canonical)
    angles = {min(row['atom_ids'], tuple(reversed(row['atom_ids']))):row for row in canonical if row['kind']=='A'}
    def pair(a,b):return context[key([a,b])]
    def angle(a,b,c):
        row=angles.get(min((a,b,c),(c,b,a)))
        return _kinematic_angle_domain(row['target'], TOLERANCES['A']) if row else _kinematic_angle_from_distances(pair(a,b),pair(b,c),pair(a,c))
    while pending:
        advanced=False
        for row in list(pending):
            values=row['atom_ids'];kind=row['kind'];target=row['target'];destination=key([values[0],values[-1]])
            try:
                if kind=='B':bounds=(_kinematic_down(target-TOLERANCES['B']),_kinematic_up(target+TOLERANCES['B']))
                elif kind=='A':
                    a,b,c=values;bounds=_kinematic_distance3(pair(a,b),pair(b,c),_kinematic_angle_domain(target,TOLERANCES['A']))
                else:
                    a,b,c,d=values;bounds=_kinematic_distance4(pair(a,b),pair(b,c),pair(c,d),angle(a,b,c),angle(b,c,d),
                        _kinematic_radians((target-TOLERANCES['D'],target+TOLERANCES['D'])))
            except KeyError:continue
            if bounds[1] < CONSTRUCTION_MINIMUM_DISTANCE_ANGSTROM:
                raise ValueError('Declared endpoint lies below the construction separation floor')
            combined=(max(CONSTRUCTION_MINIMUM_DISTANCE_ANGSTROM,bounds[0]),bounds[1])
            if destination in facts:
                old=facts[destination];combined=(max(old[0],bounds[0]),min(old[1],bounds[1]))
            if destination in fixed or (destination in protected and destination not in explicit_b):
                old=native[destination];combined=(max(old[0],combined[0]),min(old[1],combined[1]))
            if combined[0]>combined[1]:
                raise ValueError('Declared implications conflict with another declared or protected reference')
            facts[destination]=combined;context[destination]=combined
            records.append(dict(kind=kind,atom_ids=list(values),target=target,implied=list(bounds),combined=list(combined)))
            pending.remove(row);advanced=True
        if not advanced:raise ValueError('Declared dependency cycle has no bounded source anchor')
    result=[]
    for i,j,lo,hi in model.pairs:
        bounds=facts.get(key([atom_ids[i],atom_ids[j]]),(lo,hi));result.append([i,j,*bounds])
    return DistanceIntervalObjective(atom_ids,result,shape_terms=shape_terms),records


def _construction_separation(points):
    """The existing explicit-3D minimum-distance gate, independently evaluated."""
    import numpy as np
    positions=np.asarray(points,dtype=float)
    minimum=min((float(np.linalg.norm(positions[i]-positions[j]))
        for i in range(len(positions)) for j in range(i+1,len(positions))),default=None)
    return dict(minimum_pair_distance_angstrom=minimum,
        minimum_pair_tolerance_angstrom=CONSTRUCTION_MINIMUM_DISTANCE_ANGSTROM,
        satisfied=minimum is None or minimum>=CONSTRUCTION_MINIMUM_DISTANCE_ANGSTROM)


def optimization_scope(atom_ids, frozen_ids, movable_atom_ids=None):
    """Separate permanent freezes from one optimization's temporary scope."""
    if (not isinstance(atom_ids, list) or not atom_ids
            or any(not isinstance(i, str) or not i for i in atom_ids)
            or len(set(atom_ids)) != len(atom_ids)):
        raise ValueError('优化原子身份无效')
    if (not isinstance(frozen_ids, list)
            or any(not isinstance(i, str) or i not in atom_ids for i in frozen_ids)
            or len(set(frozen_ids)) != len(frozen_ids)):
        raise ValueError('冻结原子身份无效')
    if movable_atom_ids is not None and (
            not isinstance(movable_atom_ids, list) or not movable_atom_ids
            or any(not isinstance(i, str) or i not in atom_ids for i in movable_atom_ids)
            or len(set(movable_atom_ids)) != len(movable_atom_ids)):
        raise ValueError('整理范围须为非空且无重复的当前原子身份列表')
    requested = atom_ids if movable_atom_ids is None else movable_atom_ids
    movable = [i for i in atom_ids if i in requested and i not in frozen_ids]
    if not movable:
        raise ValueError('整理范围内的原子均已冻结，没有可以优化的坐标')
    temporary = [i for i in atom_ids if i not in requested and i not in frozen_ids]
    return dict(kind='all' if movable_atom_ids is None else 'explicit',
                requested_movable_atom_ids=[i for i in atom_ids if i in requested],
                movable_atom_ids=movable, temporarily_fixed_atom_ids=temporary,
                permanent_frozen_atom_ids=list(frozen_ids),
                fixed_atom_ids=[i for i in atom_ids if i not in movable])


def validate_optimization_scope_result(result, request):
    """Check the actual returned coordinates against the submitted scope."""
    ids = request.get('atom_ids')
    scope = optimization_scope(ids, request.get('frozen_ids', []), request.get('movable_atom_ids'))
    metadata = result.get('optimization')
    if (result.get('atom_ids') != ids or not isinstance(metadata, dict)
            or metadata.get('optimization_scope') != scope
            or metadata.get('interaction_scope') != 'complete_molecule'
            or metadata.get('frozen_atom_ids') != scope['permanent_frozen_atom_ids']
            or result.get('frozen_atom_ids') != scope['permanent_frozen_atom_ids']):
        raise ValueError('优化结果的原子身份、整理范围或永久冻结记录与提交作业不一致')
    atoms, source = result.get('atoms'), request.get('coordinates')
    provenance = result.get('coordinate_provenance')
    if (not isinstance(provenance, dict) or provenance.get('kind') != 'forcefield_optimization'
            or provenance.get('optimization_scope') != scope
            or provenance.get('source_coordinates_angstrom') != source
            or provenance.get('interaction_scope') != 'complete_molecule'
            or provenance.get('method') != metadata.get('method')
            or provenance.get('energy_unit') != metadata.get('energy_unit')
            or any(provenance.get(k) != metadata.get(k) for k in ['energy_before', 'energy_after'])):
        raise ValueError('优化来源记录与提交范围、起始坐标或实际能量不一致')
    if (not isinstance(atoms, list) or not isinstance(source, list)
            or len(atoms) != len(ids) or len(source) != len(ids)):
        raise ValueError('优化结果的坐标与提交作业不一致')
    for i, identity in enumerate(ids):
        before = source[i]
        atom = atoms[i]
        if (not isinstance(before, list) or len(before) != 3 or not isinstance(atom, dict)
                or any(isinstance(atom.get(k), bool) or not isinstance(atom.get(k), (int, float))
                       or not math.isfinite(atom[k]) for k in ('x', 'y', 'z'))):
            raise ValueError('优化结果的坐标与提交作业不一致')
        if identity in scope['fixed_atom_ids'] and [atom[k] for k in ('x', 'y', 'z')] != before:
            raise ValueError('优化结果改变了整理范围外或永久冻结的原子，未采用')
    return scope


def geometry_cleanup_source(graph):
    """Small immutable job snapshot; do not copy old target/provenance blobs."""
    import copy
    keys = ('atom_ids','bonds','graph_fingerprint','formal_charges','isotope_numbers',
            'atom_properties','implicit_hydrogens_by_atom','stereocenters','double_bond_stereo')
    if not isinstance(graph,dict) or any(key not in graph for key in keys):
        raise ValueError('几何整理缺少完整源图记录')
    ids = graph['atom_ids']
    optimization_scope(ids,[])
    if (len(ids)>500 or not isinstance(graph.get('atoms'),list) or len(graph['atoms'])!=len(ids)
            or any(not isinstance(a,dict) or not isinstance(a.get('element'),str) for a in graph['atoms'])
            or any(not isinstance(graph[key],list) or len(graph[key])!=len(ids)
                   for key in ('formal_charges','isotope_numbers','atom_properties','implicit_hydrogens_by_atom'))):
        raise ValueError('几何整理的源原子记录不完整')
    snapshot = copy.deepcopy({key:graph[key] for key in keys})
    snapshot['atoms'] = [dict(element=a['element']) for a in graph['atoms']]
    return snapshot


def _same_geometry_values(actual, expected):
    """Floating summaries tolerate roundoff; identities/flags remain exact."""
    if isinstance(expected,bool):return actual is expected
    if isinstance(expected,int):return type(actual) is int and actual==expected
    if isinstance(expected,float):
        return (type(actual) in {int,float} and math.isfinite(actual)
                and math.isclose(actual,expected,rel_tol=1e-8,abs_tol=1e-10))
    if isinstance(expected,dict):
        return (isinstance(actual,dict) and set(actual)==set(expected)
                and all(_same_geometry_values(actual[k],v) for k,v in expected.items()))
    if isinstance(expected,(list,tuple)):
        return (isinstance(actual,(list,tuple)) and len(actual)==len(expected)
                and all(_same_geometry_values(a,b) for a,b in zip(actual,expected)))
    return actual==expected


def _geometry_stereo_witness(source, before, after):
    """Independently check defined source stereo on the actual coordinates."""
    import numpy as np
    try:from .molecular_stereo import _volume
    except ImportError:from molecular_stereo import _volume
    adjacency = [set() for _ in source['atom_ids']]
    for edge in source['bonds']:
        a,b = edge['a']-1,edge['b']-1
        adjacency[a].add(b);adjacency[b].add(a)
    old,new = np.asarray(before,dtype=float),np.asarray(after,dtype=float)
    for row in source['stereocenters']:
        if row.get('CIP') not in {'R','S','r','s'}:continue
        center = row['atom']-1;neighbors = sorted(adjacency[center])
        if len(neighbors) not in {3,4}:
            raise ValueError('此已定义空间手性的坐标校验尚未支持，未采用结果')
        original = _volume(old[neighbors],old[center]);candidate = _volume(new[neighbors],new[center])
        if abs(original)<1e-10 or abs(candidate)<1e-10 or original*candidate<=0:return False
    for row in source['double_bond_stereo']:
        a,b = row['a']-1,row['b']-1
        left,right = sorted(adjacency[a]-{b}),sorted(adjacency[b]-{a})
        if not left or not right:return False
        indices = [left[0],a,b,right[0]]
        first = math.cos(math.radians(coordinate_value(before,'D',indices)))
        last = math.cos(math.radians(coordinate_value(after,'D',indices)))
        if abs(first)<1e-8 or abs(last)<1e-8 or first*last<=0:return False
    return True


def validate_geometry_cleanup_result(result, request, source_graph):
    """Recompute a candidate's gates without trusting its completion flags.

    This also validates genuine incomplete results, for retained diagnostics.
    A caller may adopt only ``complete and coordinates_changed`` from this
    return value, after its existing current-document/stale-input guard.
    """
    import copy,hashlib
    try:from .molecular_constraints import projected_gradient_norm
    except ImportError:from molecular_constraints import projected_gradient_norm
    try:
        source = geometry_cleanup_source(source_graph)
        ids = request['atom_ids'];before = request['coordinates']
        scope = optimization_scope(ids,request.get('frozen_ids',[]),request.get('movable_atom_ids'))
        if (source['atom_ids']!=ids or result.get('atom_ids')!=ids or request.get('operation')!='model_geometry_clean'
                or result.get('frozen_atom_ids')!=scope['permanent_frozen_atom_ids']):
            raise ValueError('几何整理的原子身份或冻结范围与提交作业不一致')
        atoms = result.get('atoms')
        if not isinstance(atoms,list) or len(atoms)!=len(ids) or len(before)!=len(ids):
            raise ValueError('几何整理的坐标数与源原子不一致')
        after = []
        for original,atom in zip(before,atoms):
            if (not isinstance(original,list) or len(original)!=3 or not isinstance(atom,dict)
                    or any(type(v) not in {int,float} or not math.isfinite(v) or abs(v)>10000 for v in original)
                    or any(type(atom.get(k)) not in {int,float} or not math.isfinite(atom[k]) or abs(atom[k])>10000
                           for k in ('x','y','z'))):
                raise ValueError('几何整理的坐标维度或数值无效')
            after.append([atom[k] for k in ('x','y','z')])
        changed = after!=before
        metadata = result.get('geometry_cleanup')
        if (not isinstance(metadata,dict) or metadata.get('optimization_scope')!=scope
                or metadata.get('interaction_scope')!='complete_molecule'
                or metadata.get('physical_potential') is not False or metadata.get('optimized') is not False
                or metadata.get('cost_unit')!='dimensionless' or metadata.get('gradient_unit')!='1/angstrom'
                or metadata.get('coordinates_changed') is not changed or metadata.get('no_change') is not (not changed)):
            raise ValueError('几何整理的范围、单位或坐标变化记录不一致')
        provenance = result.get('coordinate_provenance')
        payload = provenance.get('geometry_targets') if changed and isinstance(provenance,dict) else result.get('geometry_targets')
        model = DistanceIntervalObjective.from_payload(payload)
        if payload['schema_version']!=2 or list(model.atom_ids)!=ids:
            raise ValueError('当前作业需要明确的第二版几何参考及相同原子顺序')
        reference = payload['reference']
        try:
            from .molecular_backend import (_geometry_reference_policy, _geometry_reference_options,
                _geometry_distance_targets, _molecule, _hydrogen_inference_options,
                GEOMETRY_REFERENCE_NATIVE, GEOMETRY_REFERENCE_COMPLETE_ROLES, GEOMETRY_REFERENCE_DECLARED_INTERNAL)
        except ImportError:
            from molecular_backend import (_geometry_reference_policy, _geometry_reference_options,
                _geometry_distance_targets, _molecule, _hydrogen_inference_options,
                GEOMETRY_REFERENCE_NATIVE, GEOMETRY_REFERENCE_COMPLETE_ROLES, GEOMETRY_REFERENCE_DECLARED_INTERNAL)
        policy = _geometry_reference_policy(request)
        declared_internal=policy==GEOMETRY_REFERENCE_DECLARED_INTERNAL
        options = _geometry_reference_options(request)
        hydrogen_options = _hydrogen_inference_options(request, len(ids))
        if (('no_implicit_hydrogens' in reference) != bool(hydrogen_options)
                or reference.get('no_implicit_hydrogens') != hydrogen_options.get('no_implicit_hydrogens')
                or (hydrogen_options and hydrogen_options['no_implicit_hydrogens'] !=
                    [row['no_implicit'] for row in source['atom_properties']])):
            raise ValueError('几何参考的原子补氢标记与提交源结构不一致')
        if (('geometry_reference_policy' in reference) != bool(options)
                or reference.get('geometry_reference_policy', GEOMETRY_REFERENCE_NATIVE) != policy
                or (policy == GEOMETRY_REFERENCE_NATIVE and 'native_hbond_roles' in reference)
                or (not declared_internal and ('declared_internal_coordinates' in reference
                    or 'default_reference_observations' in metadata or 'construction_separation' in metadata))):
            raise ValueError('几何参考规则与提交作业不一致')
        parameters = dict(set15bounds=True,scaleVDW=False,
                          doTriangleSmoothing=policy == GEOMETRY_REFERENCE_NATIVE,
                          useMacrocycle14config=False,forceTransAmides=False)
        if (reference.get('source_graph_fingerprint')!=source['graph_fingerprint']
                or reference.get('source_molblock_sha256')!=hashlib.sha256(request['molblock'].encode()).hexdigest()
                or reference.get('parameters')!=parameters or reference.get('implicit_hydrogens_added') is not False
                or reference.get('forcefield_constructed') is not False
                or metadata.get('reference_pairs_sha256')!=payload['pairs_sha256']
                or metadata.get('reference_content_sha256')!=payload['content_sha256']):
            raise ValueError('几何参考与提交源图、连接表或实际模型摘要不一致')
        native_objective=None
        if policy in {GEOMETRY_REFERENCE_COMPLETE_ROLES,GEOMETRY_REFERENCE_DECLARED_INTERNAL}:
            # Reconstruct this explicitly versioned provider, not an embedding
            # or an optimization. Legacy jobs keep their stored interpretation.
            if declared_internal:
                expected_payload,native_objective=_geometry_distance_targets(_molecule(request),request,
                    _return_native_objective=True)
            else:expected_payload = _geometry_distance_targets(_molecule(request), request)
            expected_model = DistanceIntervalObjective.from_payload(expected_payload)
            if (not _same_geometry_values(model.pairs, expected_model.pairs)
                    or not _same_geometry_values(payload['shape_terms'], expected_payload['shape_terms'])
                    or not _same_geometry_values(reference, expected_payload['reference'])
                    or (declared_internal and (payload['pairs_sha256']!=expected_payload['pairs_sha256']
                        or payload['content_sha256']!=expected_payload['content_sha256']))):
                raise ValueError('几何参考与声明规则的原生重建不一致')
        constraints = normalize_constraints(request.get('internal_constraints',[]),ids)
        if result.get('internal_constraints')!=constraints:
            raise ValueError('几何整理改变了原有内坐标约束')
        fixed = all(after[i]==before[i] for i,identity in enumerate(ids) if identity in scope['fixed_atom_ids'])
        graph_ok = (result.get('graph_fingerprint')==source['graph_fingerprint']
                    and [a.get('element') for a in atoms]==[a['element'] for a in source['atoms']]
                    and all(_same_geometry_values(result.get(k),source[k]) for k in
                            ('bonds','formal_charges','isotope_numbers','atom_properties','implicit_hydrogens_by_atom')))
        for key,graph in [('source_stereochemistry',source),('result_stereochemistry',result)]:
            value = metadata.get(key)
            labels = {ids[row['atom']-1]:row['CIP'] for row in graph['stereocenters']}
            if (not isinstance(value,dict) or set(value)!={'centers','double_bonds'}
                    or value['centers']!=labels or not isinstance(value['double_bonds'],list)
                    or any(not isinstance(row,(list,tuple)) or len(row)!=3 or type(row[0]) is not int
                           or type(row[1]) is not int or not 0<=row[0]<row[1]<len(ids)
                           or not isinstance(row[2],str) for row in value['double_bonds'])):
                raise ValueError('几何整理的源立体构型记录不完整')
        stereo_ok = (result.get('stereocenters')==source['stereocenters']
                     and result.get('double_bond_stereo')==source['double_bond_stereo']
                     and metadata.get('source_stereochemistry')==metadata.get('result_stereochemistry')
                     and _geometry_stereo_witness(source,before,after))
        if any(metadata.get(k) is not v for k,v in [('fixed_coordinates_preserved',fixed),
                ('graph_preserved',graph_ok),('stereochemistry_preserved',stereo_ok)]):
            raise ValueError('几何整理的源图、手性或固定坐标检查与实际数据不一致')
        source_geometry = dict(source,atoms=[dict(zip(('x','y','z'),p)) for p in before])
        candidate_geometry = dict(source,atoms=[dict(zip(('x','y','z'),p)) for p in after])
        try:from .molecular_coordination import normalize_centers,geometry_center_observations,effective_frame,CATALOG
        except ImportError:from molecular_coordination import normalize_centers,geometry_center_observations,effective_frame,CATALOG
        centers = normalize_centers(request.get('geometry_centers',[]),source_geometry)
        declared = reference.get('declared_geometry')
        initial_centers = [];final_centers = [];center_error = None
        expected_centers = copy.deepcopy(centers)
        if centers:
            expected_shapes = [dict(center_atom_id=c['center_id'],atom_ids=[s['occupant_id'] for s in c['slots']],
                lengths_angstrom=[s['length'] for s in c['slots']],directions=CATALOG[c['geometry']]['directions']) for c in centers]
            if (not isinstance(declared,dict) or declared.get('centers')!=centers
                    or declared.get('catalog_references')!={c['geometry']:CATALOG[c['geometry']] for c in centers}
                    or payload['shape_terms']!=expected_shapes):
                raise ValueError('几何模板与原有位点、长度或方向定义不一致')
            initial_centers = geometry_center_observations(centers,source_geometry)
            if not _same_geometry_values(declared.get('source_center_observations'),initial_centers):
                raise ValueError('几何参考的源位点检查不一致')
            try:
                final_centers = geometry_center_observations(centers,source_geometry,candidate_geometry)
                if changed:
                    for c in expected_centers:c['frame'] = effective_frame(c,candidate_geometry).tolist()
                expected_centers = normalize_centers(expected_centers,candidate_geometry)
            except ValueError as exc:center_error = str(exc)
        elif declared is not None or model.shape_terms:
            raise ValueError('几何整理隐含加入了未声明的模板')
        centers_match = (_same_geometry_values(result.get('geometry_centers',[]),expected_centers) if changed
                         else result.get('geometry_centers',[])==expected_centers)
        if (not centers_match
                or metadata.get('center_integrity_error')!=center_error
                or not _same_geometry_values(metadata.get('center_observations'),final_centers)):
            raise ValueError('几何整理的位点方向、手性或质量检查不一致')
        coverage = reference.get('coverage')
        total = len(ids)*(len(ids)-1)//2
        if (not isinstance(coverage,dict) or type(coverage.get('pair_count')) is not int
                or coverage['pair_count']!=len(model.pairs) or coverage.get('undefined_pairs')!=total-len(model.pairs)
                or coverage.get('complete') is not (len(model.pairs)==total)
                or coverage.get('physical_parameter_or_stereo_validation') is not False
                or metadata.get('reference_coverage')!=coverage):
            raise ValueError('几何参考的覆盖范围与实际原子对不一致')
        initial_cost,_ = model.value_gradient(before);final_cost,gradient = model.value_gradient(after)
        initial = model.observations(before,scope['fixed_atom_ids']);final = model.observations(after,scope['fixed_atom_ids'])
        initial_constraints = constraint_observations(before,ids,constraints)
        final_constraints = constraint_observations(after,ids,constraints)
        constraints_ok = all(row['satisfied'] for row in final_constraints)
        for key,expected in [('cost_before',initial_cost),('cost_after',final_cost),('initial_observations',initial),
                             ('observations',final),('constraint_observations',final_constraints)]:
            if not _same_geometry_values(metadata.get(key),expected):
                raise ValueError('几何整理成本、残差或约束检查无法由保存的参考复算')
        separation=None
        if declared_internal:
            default_observations=dict(before=native_objective.observations(before,scope['fixed_atom_ids']),
                                      after=native_objective.observations(after,scope['fixed_atom_ids']))
            separation=_construction_separation(after)
            if (not _same_geometry_values(metadata.get('default_reference_observations'),default_observations)
                    or not _same_geometry_values(metadata.get('construction_separation'),separation)):
                raise ValueError('默认构建参考偏差或原子间距检查与实际结构不一致')
        if metadata.get('constraints_satisfied') is not constraints_ok:
            raise ValueError('几何整理的约束完成标记不一致')
        steps = request.get('max_steps',500)
        if type(steps) is not int or not 1<=steps<=5000 or metadata.get('iteration_budget')!=steps:
            raise ValueError('几何整理迭代预算与提交作业不一致')
        native = metadata.get('native_result')
        invoked = bool(model.pairs) and (not(initial['targets_satisfied'] and all(c['targets_satisfied'] for c in initial_centers))
                   or any(not r['satisfied'] for r in initial_constraints))
        if metadata.get('solver_invoked') is not invoked or (native is not None)!=invoked:
            raise ValueError('几何整理的实际求解调用记录不一致')
        numeric = None
        if native is not None:
            solver = 'SciPy SLSQP' if constraints else 'SciPy L-BFGS-B'
            if (not isinstance(native,dict) or native.get('solver')!=solver
                    or type(native.get('solver_success')) is not bool or type(native.get('solver_status')) is not int
                    or native['solver_success'] is not (native['solver_status']==0)
                    or type(native.get('iterations')) is not int or not 0<=native['iterations']<=steps
                    or any(type(native.get(k)) is not int or native[k]<1 for k in ('function_evaluations','gradient_evaluations'))
                    or native['function_evaluations']<native['gradient_evaluations']
                    or type(native.get('objective_pair_evaluations_including_callback_and_final')) is not int
                    or not native['function_evaluations']+1<=native['objective_pair_evaluations_including_callback_and_final']
                        <=native['function_evaluations']+native['iterations']//10+1
                    or native.get('energy_unit')!='dimensionless' or native.get('gradient_unit')!='dimensionless/angstrom'
                    or native.get('penalty_energy_used') is not False or native.get('projected_gradient_tolerance')!=1e-6):
                raise ValueError('几何整理的原生求解状态、计数或单位无效')
            norm = projected_gradient_norm(after,ids,constraints,scope['fixed_atom_ids'],gradient)
            numeric = bool(native['solver_success'] and constraints_ok and norm<=1e-6)
            if (not _same_geometry_values(native.get('energy_value'),final_cost)
                    or not _same_geometry_values(native.get('max_projected_gradient'),norm)
                    or native.get('constraints_satisfied') is not constraints_ok
                    or not _same_geometry_values(native.get('constraint_observations'),final_constraints)
                    or native.get('converged') is not numeric):
                raise ValueError('几何整理的原生收敛记录与实际梯度、成本或约束不一致')
        elif changed:
            raise ValueError('几何整理没有调用求解器却改变了坐标')
        if metadata.get('numerically_converged') is not numeric:
            raise ValueError('几何整理的数值收敛标记不一致')
        integrity = (fixed and graph_ok and stereo_ok and center_error is None
                     and (separation is None or separation['satisfied']))
        complete = bool(model.pairs and final['targets_satisfied'] and coverage['complete'] and integrity
                        and constraints_ok and all(c['targets_satisfied'] for c in final_centers)
                        and (numeric is None or numeric))
        status = ('invalid_geometry' if not integrity else 'partial_reference' if not coverage['complete']
                  else 'no_targets' if not model.pairs else 'already_satisfied' if native is None and complete
                  else 'complete' if complete else 'not_converged' if numeric is False else 'partial_targets')
        method = 'distance_intervals_and_declared_shapes' if model.shape_terms else 'distance_intervals'
        if metadata.get('complete') is not complete or metadata.get('status')!=status or metadata.get('method')!=method:
            raise ValueError('几何整理的完成标记与独立复算结果不一致')
        if changed:
            prior = request.get('coordinate_provenance')
            origin = prior.get('geometry_source') if isinstance(prior,dict) and prior.get('kind')=='geometry_cleanup' else prior
            if (provenance.get('kind')!='geometry_cleanup' or provenance.get('physical_potential') is not False
                    or provenance.get('optimized') is not False or provenance.get('method')!=method
                    or provenance.get('optimization_scope')!=scope or provenance.get('source_coordinates_angstrom')!=before
                    or provenance.get('geometry_source')!=origin or provenance.get('cost_unit')!='dimensionless'
                    or not _same_geometry_values(provenance.get('cost_before'),initial_cost)
                    or not _same_geometry_values(provenance.get('cost_after'),final_cost)):
                raise ValueError('几何整理的坐标来源与提交源结构不一致')
            if declared_internal and (not _same_geometry_values(provenance.get('default_reference_observations'),default_observations)
                    or not _same_geometry_values(provenance.get('construction_separation'),separation)):
                raise ValueError('几何整理的默认参考或间距来源记录不一致')
        elif provenance!=request.get('coordinate_provenance'):
            raise ValueError('未改变坐标的整理结果改写了原有来源记录')
        if request.get('layout2d') is not None and result.get('layout2d')!=request['layout2d']:
            raise ValueError('几何整理改写了原有二维布局')
        review=dict(complete=complete,coordinates_changed=changed,status=status,optimization_scope=scope,
                    cost_before=initial_cost,cost_after=final_cost,observations=final,center_observations=final_centers,
                    constraints_satisfied=constraints_ok,numerically_converged=numeric)
        if declared_internal:
            review['default_reference_observations']=default_observations
            review['construction_separation']=separation
        return review
    except (KeyError,TypeError,IndexError,AttributeError,OverflowError,RecursionError) as exc:
        raise ValueError('几何整理结果的格式或来源记录不完整') from exc


def generation_constraint_review(result, request, source_graph):
    """Review an unchanged cleanup stage for explicit3D generation.

    A mandatory distance may intentionally disagree with a construction prior.
    Only that exact, satisfied B pair can explain a prior violation here. All
    other reference, stereo, scope, native and constraint gates still apply.
    This never changes the cleanup stage's completion flag or physical units.
    """
    import numpy as np
    proof=validate_geometry_cleanup_result(result,request,source_graph)
    metadata=result['geometry_cleanup']
    payload=(result['coordinate_provenance']['geometry_targets'] if proof['coordinates_changed']
             else result['geometry_targets'])
    model=DistanceIntervalObjective.from_payload(payload)
    points=np.array([[a[k] for k in ('x','y','z')] for a in result['atoms']])
    _,distances=model._distances(points)
    rows=normalize_constraints(request.get('internal_constraints',[]),result['atom_ids'])
    mandatory={frozenset(row['atom_ids']):row['target'] for row in rows if row['kind']=='B'}
    tolerance=proof['observations']['target_relative_tolerance']
    def violation(distance,lower,upper):
        return ((max(0.,lower-distance)/lower if lower else 0.)
                +(max(0.,distance-upper)/upper if upper else 0.))
    conflicts=[];unresolved=0
    for (i,j,lower,upper),distance in zip(model.pairs,distances):
        if violation(distance,lower,upper)<=tolerance:continue
        ids=[result['atom_ids'][i],result['atom_ids'][j]]
        target=mandatory.get(frozenset(ids))
        if (target is not None and abs(distance-target)<=TOLERANCES['B']
                and violation(target,lower,upper)>tolerance):
            conflicts.append(dict(atom_ids=ids,target_angstrom=target,distance_angstrom=float(distance),
                lower_angstrom=lower,upper_angstrom=upper,
                reference_relative_violation=float(violation(distance,lower,upper))))
        else:unresolved+=1
    conditional=bool(proof['status']=='partial_targets' and conflicts and not unresolved
        and not proof['optimization_scope']['fixed_atom_ids']
        and metadata['reference_coverage']['complete'] and metadata['graph_preserved']
        and metadata['stereochemistry_preserved'] and metadata['fixed_coordinates_preserved']
        and metadata['center_integrity_error'] is None and proof['constraints_satisfied']
        and proof['numerically_converged'] is True
        and proof['observations']['max_shape_relative_residual']<=tolerance
        and all(c['targets_satisfied'] for c in proof['center_observations']))
    review=dict(eligible=bool(proof['complete'] or conditional),cleanup_complete=proof['complete'],
                cleanup_status=proof['status'],explicit_distance_prior_conflicts=conflicts,
                unresolved_pair_violation_count=unresolved)
    if 'declared_internal_coordinates' in payload['reference']:
        # These are distinct from the legacy exact-B conditional exception.
        # Completion still requires a complete actual declared-model witness.
        review['eligible']=proof['complete']
        review['default_reference_observations']=proof['default_reference_observations']['after']
        review['declared_reference_changes']=payload['reference']['declared_internal_coordinates']['changed_pairs']
        review['construction_separation']=proof['construction_separation']
    return review


def read_completed_molecule_result(path, record, *, kind):
    """Read exactly the bytes pinned by the existing completed run record."""
    import hashlib,json,math
    from pathlib import Path
    name={'molecular_geometry_clean':'几何整理','molecular_embed':'三维生成'}.get(kind)
    if name is None:raise ValueError('未知的分子计算结果类型')
    if not isinstance(record,dict) or not isinstance(record.get('directory'),str):
        raise ValueError(name+'缺少已完成作业的固定输出记录')
    path = Path(path);directory = Path(record['directory']).resolve()
    if (record.get('status')!='process_succeeded' or record.get('kind')!=kind
            or record.get('output_validation',{}).get('status')!='passed'
            or path.name!='molecule_result.json' or path.resolve().parent!=directory):
        raise ValueError(name+'缺少已完成作业的固定输出记录')
    artifacts = [a for a in record.get('output_artifacts',[]) if a.get('path')==path.name
                 and Path(a.get('working_directory',directory)).resolve()==directory]
    if not artifacts or path.stat().st_size>32*1024*1024:
        raise ValueError(name+'结果缺少输出摘要或超过读取上限')
    data = path.read_bytes();digest = hashlib.sha256(data).hexdigest()
    if len(data)>32*1024*1024 or any(a.get('sha256')!=digest or a.get('size')!=len(data) for a in artifacts):
        raise ValueError(name+'结果文件在作业完成后发生变化，未采用')
    def invalid_constant(value):raise ValueError(name+'结果含非有限 JSON 数值')
    def finite_number(token):
        value = float(token)
        if not math.isfinite(value):invalid_constant(token)
        return value
    result = json.loads(data,parse_float=finite_number,parse_constant=invalid_constant)
    if not isinstance(result,dict):raise ValueError(name+'结果必须为 JSON 对象')
    return result,dict(result_path=str(path),result_sha256=digest)


def read_geometry_cleanup_result(path, record, request, source_graph):
    result,identity=read_completed_molecule_result(path,record,kind='molecular_geometry_clean')
    validation = validate_geometry_cleanup_result(result,request,source_graph)
    validation.update(identity)
    return result,validation


def branch_edit(xyz,atom_ids,bonds,edit,frozen_ids=()):
    allowed = {'kind','atom_ids','target','moving_side','side_modes','first_ids','last_ids'}
    if not isinstance(edit,dict) or set(edit)-allowed:
        raise ValueError('内坐标编辑包含未知参数')
    if edit.get('moving_side')=='both' or any(key in edit for key in ('side_modes','first_ids','last_ids')):
        return balanced_edit(xyz,atom_ids,bonds,edit,frozen_ids)
    kind=edit.get('kind');selected=edit.get('atom_ids');side=edit.get('moving_side','last')
    row=normalize_constraints([dict(kind=kind,atom_ids=selected,target=edit.get('target'))],atom_ids)[0]
    if side not in {'first','last'}:raise ValueError('请选择移动第一端或最后一端的分支')
    if any(i not in atom_ids for i in frozen_ids):raise ValueError('冻结原子身份无效')
    mapping={v:i for i,v in enumerate(atom_ids)};indices=[mapping[v] for v in selected]
    adjacency=[set() for _ in atom_ids]
    for bond in bonds:
        a,b=bond['a']-1,bond['b']-1;adjacency[a].add(b);adjacency[b].add(a)
    if any(b not in adjacency[a] for a,b in zip(indices,indices[1:])):
        raise ValueError('直接编辑分支须按顺序选择连续成键原子；非键距离请使用优化约束')
    if kind=='B':cut=indices[:2];seed=indices[0] if side=='first' else indices[1]
    elif kind=='A':cut=indices[:2] if side=='first' else indices[1:];seed=indices[0] if side=='first' else indices[2]
    else:cut=indices[1:3];seed=indices[1] if side=='first' else indices[2]
    blocked={frozenset(cut)};moving=set();todo=[seed]
    while todo:
        i=todo.pop()
        if i in moving:continue
        moving.add(i);todo.extend(j for j in adjacency[i] if frozenset((i,j)) not in blocked and j not in moving)
    if all(i in moving for i in cut):raise ValueError('所选键位于闭环，无法刚体移动单侧分支；请改用内坐标约束优化')
    old=coordinate_value(xyz,kind,indices);target=row['target'];candidate=[list(p) for p in xyz]
    if kind=='B':
        axis=unit(minus(xyz[indices[1]],xyz[indices[0]]));delta=(target-old)*(1 if side=='last' else -1)
        for i in moving:candidate[i]=[p+delta*u for p,u in zip(xyz[i],axis)]
    else:
        pivot=xyz[indices[1]]
        axis=unit(cross(minus(xyz[indices[0]],pivot),minus(xyz[indices[2]],pivot))) if kind=='A' else unit(minus(xyz[indices[2]],pivot))
        delta=target-old if kind=='A' else angular_difference(target,old)
        angle=math.radians(delta*(1 if side=='last' else -1));cs,sn=math.cos(angle),math.sin(angle)
        for i in moving:
            v=minus(xyz[i],pivot);c=cross(axis,v);d=dot(axis,v)
            candidate[i]=[p+x*cs+y*sn+u*d*(1-cs) for p,x,y,u in zip(pivot,v,c,axis)]
    # Points on a rotation axis are mathematically unchanged. Keep the source
    # bits rather than publishing a round-off displacement as a real edit.
    for i in range(len(candidate)):
        if math.dist(candidate[i],xyz[i])<1e-12:candidate[i]=list(xyz[i])
    for identity in frozen_ids:
        i=mapping[identity]
        if math.dist(candidate[i],xyz[i])>1e-10:raise ValueError('所选移动分支含冻结原子，请改选移动侧或解除对应冻结')
        candidate[i]=list(xyz[i])
    measured=coordinate_value(candidate,kind,indices)
    error=angular_difference(measured,target) if kind=='D' else measured-target
    if abs(error)>TOLERANCES[kind]:raise ValueError('几何编辑未达到指定目标，未采用结果')
    updates=[dict(atom_id=identity,position=point) for identity,point,old_point in zip(atom_ids,candidate,xyz) if point!=list(old_point)]
    if updates:candidate,_=coordinate_update(xyz,atom_ids,updates,frozen_ids)
    return candidate,dict(**row,before=old,after=measured,moving_side=side,
        moved_atom_ids=[atom_ids[i] for i in sorted(moving) if math.dist(candidate[i],xyz[i])>1e-10])


def balanced_edit(xyz, atom_ids, bonds, edit, frozen_ids=()):
    """Split a B/A/D change geometrically, with explicit side and frozen scope.

    Lengths are angstrom and rotations are degrees. This constructs coordinates;
    it neither relaxes boundary connections nor performs an energy optimization.
    """
    row = normalize_constraints([dict(
        kind=edit.get('kind'), atom_ids=edit.get('atom_ids'), target=edit.get('target'))], atom_ids)[0]
    kind = row['kind']
    side = edit.get('moving_side', 'both')
    if not isinstance(side, str) or side not in {'first', 'last', 'both'}:
        raise ValueError('请选择第一侧、最后一侧或均分两侧')
    if (not isinstance(frozen_ids, (list, tuple))
            or any(not isinstance(i, str) or i not in atom_ids for i in frozen_ids)
            or len(set(frozen_ids)) != len(frozen_ids)):
        raise ValueError('冻结原子身份无效或重复')
    modes = edit.get('side_modes', dict(first='branch', last='branch'))
    valid_modes = {'branch', 'endpoint', 'selection', 'fixed'}
    if (not isinstance(modes, dict) or set(modes) != {'first', 'last'}
            or any(not isinstance(value, str) or value not in valid_modes for value in modes.values())):
        raise ValueError('两侧模式须明确为分支、端点、选区或固定')
    modes = dict(modes)
    opposite = {'first': 'last', 'last': 'first'}
    if side != 'both':
        modes[opposite[side]] = 'fixed'
    mapping = {identity: i for i, identity in enumerate(atom_ids)}
    indices = [mapping[i] for i in row['atom_ids']]
    anchors = set(indices[1:-1])
    adjacency = [set() for _ in atom_ids]
    for bond in bonds:
        a, b = bond['a'] - 1, bond['b'] - 1
        adjacency[a].add(b)
        adjacency[b].add(a)
    if kind == 'B':
        cuts = [indices[:2]]
    elif kind == 'A':
        cuts = [indices[:2], indices[1:]]
    else:
        cuts = [indices[1:3]]
    blocked = {frozenset(pair) for pair in cuts}
    groups = {}
    endpoints = [('first', indices[0], indices[1] if kind == 'D' else indices[0]),
                 ('last', indices[-1], indices[2] if kind == 'D' else indices[-1])]
    for label, endpoint, seed in endpoints:
        supplied = edit.get(label + '_ids')
        mode = modes[label]
        if supplied is not None and mode != 'selection':
            raise ValueError('指定原子只适用于明确的选区模式')
        if mode == 'selection':
            if (not isinstance(supplied, list) or not supplied
                    or any(not isinstance(i, str) or i not in mapping for i in supplied)
                    or len(set(supplied)) != len(supplied)):
                raise ValueError('两侧选区须包含唯一的当前原子身份')
            chosen = {mapping[i] for i in supplied}
        elif mode in {'endpoint', 'fixed'}:
            chosen = {endpoint}
        else:
            if any(b not in adjacency[a] for a, b in zip(indices, indices[1:])):
                raise ValueError('自动拆分支须选择连续成键原子；请明确使用端点或选区模式')
            chosen = set()
            todo = [seed]
            while todo:
                current = todo.pop()
                if current in chosen:
                    continue
                chosen.add(current)
                todo.extend(n for n in adjacency[current]
                            if frozenset((current, n)) not in blocked and n not in chosen)
            chosen -= anchors
        if endpoint not in chosen or chosen & anchors:
            raise ValueError('两侧选区须分别包含对应端原子，且不能包含固定顶点或轴原子')
        groups[label] = chosen
    if (groups['first'] & groups['last']
            or indices[-1] in groups['first'] or indices[0] in groups['last']):
        raise ValueError('闭环、螯合或两侧重叠不能自动拆分；请明确选择端点、互不重叠的两侧选区或约束优化')
    old = coordinate_value(xyz, kind, indices)
    difference = angular_difference(row['target'], old) if kind == 'D' else row['target'] - old
    if kind == 'B':
        axis = unit(minus(xyz[indices[1]], xyz[indices[0]]))
        pivot = None
    else:
        pivot = xyz[indices[1]]
        if kind == 'A':
            axis = unit(cross(minus(xyz[indices[0]], pivot), minus(xyz[indices[2]], pivot)))
        else:
            axis = unit(minus(xyz[indices[2]], pivot))

    def transform(point, fraction):
        if kind == 'B':
            return [v + fraction * difference * u for v, u in zip(point, axis)]
        angle = math.radians(fraction * difference)
        cosine, sine = math.cos(angle), math.sin(angle)
        vector = minus(point, pivot)
        perpendicular = cross(axis, vector)
        projection = dot(axis, vector)
        return [p + x * cosine + y * sine + u * projection * (1 - cosine)
                for p, x, y, u in zip(pivot, vector, perpendicular, axis)]

    fixed = {}
    for label, sign in [('first', -1.), ('last', 1.)]:
        # Frozen points on the rotation axis do not prevent an otherwise valid
        # rotation. Decide from their actual displacement, not group membership.
        fixed[label] = [atom_ids[i] for i in sorted(groups[label])
                        if atom_ids[i] in frozen_ids
                        and math.dist(transform(xyz[i], sign), xyz[i]) > 1e-10]
    unavailable = {label: modes[label] == 'fixed' or bool(fixed[label]) for label in groups}
    fractions = {}
    for label in groups:
        if unavailable[label]:
            fractions[label] = 0.
        else:
            fractions[label] = 1. if unavailable[opposite[label]] else .5
    if abs(difference) > 1e-12 and not any(fractions.values()):
        raise ValueError('两侧均固定或含会移动的冻结原子，不能改变此内坐标')
    candidate = [list(point) for point in xyz]
    for label, sign in [('first', -1.), ('last', 1.)]:
        if not fractions[label]:
            continue
        for i in groups[label]:
            candidate[i] = transform(xyz[i], sign * fractions[label])
    for i, point in enumerate(candidate):
        if math.dist(point, xyz[i]) < 1e-12:
            candidate[i] = list(xyz[i])
    updates = [dict(atom_id=identity, position=point)
               for identity, point, prior in zip(atom_ids, candidate, xyz) if point != list(prior)]
    if updates:
        candidate, _ = coordinate_update(xyz, atom_ids, updates, frozen_ids)
    measured = coordinate_value(candidate, kind, indices)
    error = angular_difference(measured, row['target']) if kind == 'D' else measured - row['target']
    if abs(error) > TOLERANCES[kind]:
        raise ValueError('两侧几何编辑未达到指定目标，未采用结果')
    changed = []
    for bond in bonds:
        a, b = bond['a'] - 1, bond['b'] - 1
        before = math.dist(xyz[a], xyz[b])
        after = math.dist(candidate[a], candidate[b])
        if abs(after - before) > 1e-8:
            changed.append(dict(atom_ids=[atom_ids[a], atom_ids[b]], kind=bond['kind'], order=bond['order'],
                                before_angstrom=before, after_angstrom=after))
    return candidate, dict(
        **row, before=old, after=measured, moving_side=side, balanced=True,
        side_modes=modes,
        side_atom_ids={label: [atom_ids[i] for i in sorted(group)] for label, group in groups.items()},
        anchor_ids=[atom_ids[i] for i in sorted(anchors)], fractions=fractions, frozen_blockers=fixed,
        weighting='equal_geometric_change_not_mass_weighted', boundary_connection_changes=changed,
        moved_atom_ids=[identity for identity, point, prior in zip(atom_ids, candidate, xyz)
                        if math.dist(point, prior) > 1e-10])


def _vector(values, size, message):
    if not isinstance(values, (list, tuple)) or len(values) != size:
        raise ValueError(message)
    try:
        if any(isinstance(value, bool) for value in values):
            raise ValueError(message)
        result = [float(value) for value in values]
    except (TypeError, ValueError):
        raise ValueError(message) from None
    if any(not math.isfinite(value) or abs(value) > 10000 for value in result):
        raise ValueError(message)
    return result


def rigid_selection(atom_ids, bonds, edit, elements=None):
    """Resolve the explicitly chosen scope; terminal H expansion is optional."""
    if not isinstance(edit, dict):
        raise ValueError('选区变换格式无效')
    if (not isinstance(atom_ids, list) or not 1 <= len(atom_ids) <= 500
            or any(not isinstance(i, str) or not i for i in atom_ids) or len(set(atom_ids)) != len(atom_ids)):
        raise ValueError('选区变换需要 1–500 个稳定原子身份')
    selected = edit.get('selected_ids', [])
    if (not isinstance(selected, list) or any(not isinstance(i, str) or i not in atom_ids for i in selected)
            or len(set(selected)) != len(selected)):
        raise ValueError('选区原子身份无效或重复')
    scope = edit.get('scope', 'selection')
    if not isinstance(scope, str) or scope not in {'selection', 'components', 'all'}:
        raise ValueError('请选择当前选区、所在连通片段或整个分子')
    if not selected and scope != 'all':
        raise ValueError('请先选择要变换的原子')
    adjacency = [set() for _ in atom_ids]
    for edge in bonds:
        a, b = edge['a']-1, edge['b']-1
        adjacency[a].add(b);adjacency[b].add(a)
    indices = set(range(len(atom_ids))) if scope == 'all' else {atom_ids.index(i) for i in selected}
    if scope == 'components':
        todo = list(indices)
        while todo:
            for neighbor in adjacency[todo.pop()]:
                if neighbor not in indices:
                    indices.add(neighbor);todo.append(neighbor)
    include_h = edit.get('include_terminal_hydrogens', False)
    if type(include_h) is not bool:
        raise ValueError('包含末端氢选项须为明确布尔值')
    if include_h:
        if not isinstance(elements, list) or len(elements) != len(atom_ids):
            raise ValueError('末端氢扩展需要逐原子的明确元素')
        for edge in bonds:
            if edge.get('kind', 'covalent') != 'covalent' or str(edge.get('order', '1')) != '1':
                continue
            for a, b in [(edge['a']-1, edge['b']-1), (edge['b']-1, edge['a']-1)]:
                if a in indices and elements[a] != 'H' and elements[b] == 'H' and len(adjacency[b]) == 1:
                    indices.add(b)
    return sorted(indices)


def proper_rotation(edit):
    """An active rotation of column vectors; reflection/scale/shear refuse."""
    if 'matrix' in edit:
        if 'axis' in edit or 'degrees' in edit:
            raise ValueError('旋转矩阵与轴角不能同时指定')
        if not isinstance(edit['matrix'], (list, tuple)) or len(edit['matrix']) != 3:
            raise ValueError('旋转矩阵须为 3×3')
        matrix = [_vector(row, 3, '旋转矩阵须为有限的 3×3 数值') for row in edit['matrix']]
    else:
        axis = unit(_vector(edit.get('axis', [0., 0., 1.]), 3, '旋转轴须为非零有限向量'))
        degrees = _vector([edit.get('degrees', 0.)], 1, '旋转角须为有限数值')[0]
        if abs(degrees) > 360:
            raise ValueError('旋转角须为 −360–360°')
        angle = math.radians(degrees);cs, sn = math.cos(angle), math.sin(angle)
        x,y,z = axis
        skew = [[0.,-z,y],[z,0.,-x],[-y,x,0.]]
        matrix = [[(cs if i == j else 0.)+(1-cs)*axis[i]*axis[j]+sn*skew[i][j]
                   for j in range(3)] for i in range(3)]
    error = max(abs(sum(matrix[k][i]*matrix[k][j] for k in range(3))-(1. if i == j else 0.))
                for i in range(3) for j in range(3))
    determinant = dot(matrix[0], cross(matrix[1], matrix[2]))
    if error > 1e-10 or abs(determinant-1.) > 1e-10:
        raise ValueError('此入口只接受保持距离和手性的正交旋转；缩放、剪切、镜像或反演须另行明确操作')
    return matrix


def coordinate_center(xyz, indices, *, masses=None):
    """An explicit Cartesian center; optional registered atomic masses in u.

    Only selected masses are required. Normalize weights before multiplication
    and use compensated sums so source atom ordering does not choose a center.
    """
    if (not isinstance(xyz, (list, tuple)) or not 1 <= len(xyz) <= 500
            or not isinstance(indices, (list, tuple)) or not indices
            or any(type(i) is not int or not 0 <= i < len(xyz) for i in indices)
            or len(set(indices)) != len(indices)):
        raise ValueError('中心计算需要有效且无重复的原子范围')
    points = [_vector(point, 3, '中心计算需要有限的三维原子坐标') for point in xyz]
    if masses is None:
        weights = [1.] * len(indices)
    else:
        if (not isinstance(masses, (list, tuple)) or len(masses) != len(xyz)
                or any(type(masses[i]) not in {int, float} or not math.isfinite(masses[i])
                       or masses[i] <= 0 for i in indices)):
            raise ValueError('质量加权需要变换范围内每个原子的已登记正质量')
        weights = [float(masses[i]) for i in indices]
    try:
        total = math.fsum(weights)
    except OverflowError:
        raise ValueError('原子总质量超出有限范围') from None
    if not math.isfinite(total):
        raise ValueError('原子总质量超出有限范围')
    center = [math.fsum(points[i][axis] * (weight/total)
                        for i, weight in zip(indices, weights)) for axis in range(3)]
    return center


def principal_coordinate_frame(xyz, atom_ids, indices, *, masses=None):
    """Proper principal frame, with an explicit sign/degenerate-space gauge.

    Eigenvalues alone determine eigenspaces. Source-ID ordered atom vectors
    choose directions inside them; an unobservable direction (e.g. a linear
    molecule's roll) uses laboratory axes and is reported as such. This choice
    never makes a degenerate physical principal direction unique.
    """
    import numpy as np
    if (not isinstance(xyz, (list, tuple)) or not isinstance(atom_ids, list) or len(atom_ids) != len(xyz)
            or any(not isinstance(i, str) or not i for i in atom_ids)
            or len(set(atom_ids)) != len(atom_ids)):
        raise ValueError('主轴计算需要逐原子的稳定身份')
    center = coordinate_center(xyz, indices, masses=masses)
    ordered = sorted(indices, key=lambda i: atom_ids[i])
    relative = np.array([minus(xyz[i], center) for i in ordered])
    weights = [1. if masses is None else float(masses[i]) for i in ordered]
    try:
        covariance = np.array([[math.fsum(weight * float(vector[i]) * float(vector[j])
            for weight, vector in zip(weights, relative)) for j in range(3)] for i in range(3)])
    except (OverflowError, ValueError):
        raise ValueError('质量加权二阶矩超出有限范围') from None
    if not np.isfinite(covariance).all():
        raise ValueError('质量加权二阶矩超出有限范围')
    values, vectors = np.linalg.eigh(covariance)
    values, vectors = values[::-1], vectors[:, ::-1]
    scale = max(float(np.max(np.abs(values))), np.finfo(float).tiny)
    tolerance = 256 * np.finfo(float).eps * scale
    if float(values[-1]) < -tolerance:
        raise ValueError('主轴二阶矩出现超出舍入范围的负值')
    groups = [[0]]
    for i in (1, 2):
        if values[i-1] - values[i] <= tolerance:
            groups[-1].append(i)
        else:
            groups.append([i])
    axes = []
    laboratory_gauge = False
    radius = max((float(np.linalg.norm(v)) for v in relative), default=0.)
    vector_tolerance = 256 * np.finfo(float).eps * radius
    for group in groups:
        projector = vectors[:, group] @ vectors[:, group].T
        basis = []
        for _ in group:
            def residual(vector):
                result = projector @ vector
                for prior in basis:
                    result = result - np.dot(prior, result) * prior
                return result
            candidates = [residual(vector) for vector in relative]
            lengths = [float(np.linalg.norm(vector)) for vector in candidates]
            maximum = max(lengths)
            if maximum > vector_tolerance:
                # Stable IDs decide ties within a binary64 projection guard.
                chosen = next(i for i, length in enumerate(lengths)
                              if maximum - length <= vector_tolerance)
            else:
                laboratory_gauge = True
                candidates = [residual(vector) for vector in np.eye(3)]
                lengths = [float(np.linalg.norm(vector)) for vector in candidates]
                maximum = max(lengths)
                chosen = next(i for i, length in enumerate(lengths)
                              if maximum - length <= 256*np.finfo(float).eps)
            direction = candidates[chosen] / lengths[chosen]
            basis.append(direction)
        axes.extend(basis)
    axes[2] = np.cross(axes[0], axes[1])
    axes[2] /= np.linalg.norm(axes[2])
    rotation = np.array(proper_rotation(dict(matrix=np.array(axes).tolist())))
    diagonalized = rotation @ covariance @ rotation.T
    error = float(np.max(np.abs(diagonalized - np.diag(values))))
    if error > 4096*np.finfo(float).eps*scale:
        raise ValueError('主轴坐标系的数值残差超出舍入范围')
    trace = float(np.trace(covariance))
    return dict(center_angstrom=center, rotation=rotation.tolist(),
        selected_atom_ids=[atom_ids[i] for i in indices], mass_weighted=masses is not None,
        total_mass_amu=math.fsum(weights) if masses is not None else None,
        second_moment_tensor=covariance.tolist(),
        inertia_tensor=(trace*np.eye(3)-covariance).tolist(),
        principal_second_moments=values.tolist(),
        principal_inertia_moments=[trace-float(value) for value in values],
        moment_unit='u*angstrom^2' if masses is not None else 'angstrom^2',
        eigenvalue_groups=groups, axes_distinct=all(len(group)==1 for group in groups),
        orientation_gauge='stable_atom_ids_then_laboratory_axes_right_handed',
        laboratory_gauge_used=laboratory_gauge,
        eigenvalue_roundoff_tolerance=tolerance, diagonalization_residual=error)


def improper_matrix(mode, normal=None):
    """Explicit Householder mirror or inversion; never a proper rotation."""
    import numpy as np
    if mode == 'invert':
        if normal is not None:
            raise ValueError('中心反演不使用镜面法向量')
        return -np.eye(3)
    if mode != 'mirror':
        raise ValueError('未知反射坐标操作')
    if (not isinstance(normal, (list, tuple)) or len(normal) != 3
            or any(type(value) not in {int, float} or not math.isfinite(value) for value in normal)):
        raise ValueError('镜面法向量须为非零有限三维向量')
    scale = max(abs(value) for value in normal)
    if scale == 0:
        raise ValueError('镜面法向量须为非零有限三维向量')
    unit = np.array([value/scale for value in normal])
    unit /= math.hypot(*unit)
    return np.eye(3) - 2*np.outer(unit, unit)


def rigid_edit(xyz, atom_ids, bonds, edit, frozen_ids=(), elements=None, *, masses=None):
    selected = rigid_selection(atom_ids, bonds, edit, elements)
    scope_fields = {'selected_ids','scope','include_terminal_hydrogens','mode'}
    mode = edit.get('mode', 'rigid')
    if not isinstance(mode, str) or mode not in {'rigid','center','principal_axes','mirror','invert'}:
        raise ValueError('未知三维坐标变换方式')
    fields = dict(rigid={'matrix','axis','degrees','translation','origin'},
                  center={'mass_weighted','target'}, principal_axes={'mass_weighted','origin'},
                  mirror={'normal','origin'}, invert={'origin'})
    allowed = scope_fields | fields[mode]
    if set(edit)-allowed:
        raise ValueError('三维选区变换包含未知参数；不允许在此入口缩放实际坐标')
    frame = None
    if mode == 'rigid':
        rotation = proper_rotation(edit)
        translation = _vector(edit.get('translation', [0.,0.,0.]), 3, '平移须为三个有限的 Å 数值')
        origin = (_vector(edit['origin'], 3, '旋转原点须为三个有限的 Å 坐标') if 'origin' in edit
                  else [sum(xyz[i][k] for i in selected)/len(selected) for k in range(3)])
    elif mode in {'mirror','invert'}:
        rotation = improper_matrix(mode, edit.get('normal')).tolist()
        translation = [0.,0.,0.]
        origin = (_vector(edit['origin'], 3, '反射原点须为三个有限的 Å 坐标')
                  if 'origin' in edit else coordinate_center(xyz, selected))
    else:
        weighted = edit.get('mass_weighted', False)
        if type(weighted) is not bool:
            raise ValueError('质量加权选项须为明确布尔值')
        if weighted and masses is None:
            raise ValueError('质量加权需要变换范围内每个原子的已登记正质量')
        weights = masses if weighted else None
        center = coordinate_center(xyz, selected, masses=weights)
        if mode == 'center':
            target = _vector(edit.get('target', [0.,0.,0.]), 3, '目标中心须为三个有限的 Å 坐标')
            rotation = [[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]]
            origin, translation = center, minus(target, center)
            frame = dict(center_angstrom=center, target_angstrom=target, mass_weighted=weighted,
                         total_mass_amu=math.fsum(masses[i] for i in selected) if weighted else None)
        else:
            frame = principal_coordinate_frame(xyz, atom_ids, selected, masses=weights)
            rotation, translation = frame['rotation'], [0.,0.,0.]
            origin = (_vector(edit['origin'], 3, '旋转原点须为三个有限的 Å 坐标')
                      if 'origin' in edit else center)
    candidate = [list(point) for point in xyz]
    for i in selected:
        relative = minus(xyz[i], origin)
        point = [origin[k]+dot(rotation[k], relative)+translation[k] for k in range(3)]
        candidate[i] = _vector(point, 3, '变换后的原子坐标超出有限的 ±10000 Å 范围')
        if math.dist(candidate[i], xyz[i]) < 1e-12:
            candidate[i] = list(xyz[i])
    if (not isinstance(frozen_ids, (list, tuple)) or any(not isinstance(i, str) or i not in atom_ids for i in frozen_ids)
            or len(set(frozen_ids)) != len(frozen_ids)):
        raise ValueError('冻结原子身份无效或重复')
    for identity in frozen_ids:
        if identity not in atom_ids:
            raise ValueError('冻结原子身份无效')
        i = atom_ids.index(identity)
        if math.dist(candidate[i], xyz[i]) > 1e-10:
            raise ValueError('选区变换会移动冻结原子，未采用结果')
        candidate[i] = list(xyz[i])
    error = max((abs(math.dist(candidate[i],candidate[j])-math.dist(xyz[i],xyz[j]))
                 for n,i in enumerate(selected) for j in selected[:n]), default=0.)
    if error > 1e-8:
        raise ValueError('选区内部距离未保持，未采用变换')
    selected_set = set(selected)
    crossing_error = 0.
    for edge in bonds:
        a,b = edge['a']-1,edge['b']-1
        if (a in selected_set) != (b in selected_set):
            crossing_error = max(crossing_error, abs(math.dist(candidate[a],candidate[b])-math.dist(xyz[a],xyz[b])))
    if crossing_error > 1e-8:
        raise ValueError('变换会拉伸选区边界的真实连接；请选择整个连通片段，或使用明确的分支内坐标操作')
    changed = {i for i in selected if candidate[i] != list(xyz[i])}
    for i in changed:
        for j in range(len(xyz)):
            if j == i:
                continue
            distance = math.dist(candidate[i],candidate[j])
            if distance < .15 and distance < math.dist(xyz[i],xyz[j])-1e-8:
                raise ValueError('变换会新增或加剧小于 0.15 Å 的严重原子重合，未采用结果')
    details = dict(kind='rigid', selected_atom_ids=[atom_ids[i] for i in selected],
        moved_atom_ids=[atom_ids[i] for i in sorted(changed)], rotation=rotation, origin=origin,
        translation=translation, origin_convention='explicit' if 'origin' in edit else 'selected_geometric_center',
        max_selected_pair_error_angstrom=error, max_crossing_edge_error_angstrom=crossing_error)
    if mode in {'mirror','invert'}:
        details.update(kind='improper', mode=mode, orientation_reversing=True,
                       orthogonal_matrix=details.pop('rotation'), determinant=-1.)
        if mode == 'mirror':
            scale=max(abs(value) for value in edit['normal'])
            normal=[value/scale for value in edit['normal']];length=math.hypot(*normal)
            details['plane_unit_normal']=[value/length for value in normal]
    elif mode != 'rigid':
        details.update(mode=mode, coordinate_frame=frame,
                       origin_convention='explicit' if 'origin' in edit else
                       'selected_mass_center' if weighted else 'selected_geometric_center')
    return candidate, details


def layout_edit(points, atom_ids, bonds, edit, elements=None):
    """Transform a drawing only; these points are never molecular coordinates."""
    if not isinstance(points, list) or len(points) != len(atom_ids):
        raise ValueError('二维布局与原子身份不匹配')
    original = [_vector(point, 2, '二维布局须为有限坐标') for point in points]
    selected = rigid_selection(atom_ids, bonds, edit, elements)
    if set(edit)-{'selected_ids','scope','include_terminal_hydrogens','degrees','translation','scale'}:
        raise ValueError('二维布局变换包含未知参数')
    offset = _vector(edit.get('translation',[0.,0.]), 2, '绘图平移须为两个有限数值')
    scale = _vector([edit.get('scale',1.)], 1, '绘图缩放须为正的有限数值')[0]
    angle = _vector([edit.get('degrees',0.)], 1, '绘图旋转角须为有限数值')[0]
    if not 0 < scale <= 100 or abs(angle) > 360:
        raise ValueError('绘图缩放须为 0–100 之间的正数，旋转角须为 −360–360°')
    origin = [sum(original[i][k] for i in selected)/len(selected) for k in range(2)]
    cs,sn = math.cos(math.radians(angle)),math.sin(math.radians(angle))
    candidate = [list(point) for point in original]
    for i in selected:
        if angle == 0 and scale == 1:
            point = [v+d for v,d in zip(original[i],offset)]
        else:
            x,y = minus(original[i],origin)
            point = [origin[0]+scale*(cs*x-sn*y)+offset[0],origin[1]+scale*(sn*x+cs*y)+offset[1]]
        candidate[i] = _vector(point,2,'变换后的绘图坐标超出有限范围')
        if math.dist(candidate[i],original[i]) < 1e-12:
            candidate[i] = original[i]
    return candidate


def coordinate_update(xyz, atom_ids, updates, frozen_ids=()):
    """Apply explicitly entered absolute coordinates as one atomic proposal."""
    if (not isinstance(updates, list) or not updates or len(updates) > len(atom_ids)
            or len(set(atom_ids)) != len(atom_ids)):
        raise ValueError('坐标修改须引用唯一的当前原子')
    if (not isinstance(frozen_ids, (list, tuple))
            or any(not isinstance(identity, str) or identity not in atom_ids for identity in frozen_ids)
            or len(set(frozen_ids)) != len(frozen_ids)):
        raise ValueError('冻结原子身份无效或重复')
    mapping = {identity: i for i, identity in enumerate(atom_ids)}
    candidate = [list(point) for point in xyz]
    seen, moving = set(), []
    for update in updates:
        if not isinstance(update, dict) or set(update) != {'atom_id', 'position'}:
            raise ValueError('坐标修改须明确原子身份与三个 Å 坐标')
        identity = update['atom_id']
        if not isinstance(identity, str) or identity not in mapping or identity in seen:
            raise ValueError('坐标修改的原子身份无效或重复')
        seen.add(identity); index = mapping[identity]
        point = _vector(update['position'], 3, '坐标须为三个有限的 Å 数值')
        distance = math.dist(point, xyz[index])
        if identity in frozen_ids and distance > 1e-10:
            raise ValueError('坐标修改会移动冻结原子；请先明确解除冻结')
        if distance < 1e-12 or identity in frozen_ids:
            continue
        candidate[index] = point; moving.append(index)
    for index in moving:
        for other, point in enumerate(candidate):
            if other == index:
                continue
            distance = math.dist(candidate[index], point)
            if distance < .15 and distance < math.dist(xyz[index], xyz[other])-1e-8:
                raise ValueError('坐标修改会新增或加剧小于 0.15 Å 的严重原子重合，未采用结果')
    return candidate, dict(kind='coordinate_update', moved_atom_ids=[atom_ids[i] for i in moving],
                           updates=[dict(atom_id=row['atom_id'], position=list(row['position'])) for row in updates])


def displace_atom(xyz, atom_ids, edit, frozen_ids=()):
    """Explicit point editing; constraints/stereo are checked by the facade.

    Unlike a rigid body transform this operation may change incident lengths.
    The viewer supplies a displacement, never its rounded absolute geometry.
    """
    if not isinstance(edit, dict) or set(edit)-{'atom_id','translation'}:
        raise ValueError('原子位移参数无效')
    identity = edit.get('atom_id')
    if not isinstance(identity, str) or identity not in atom_ids:
        raise ValueError('拖动原子的身份无效')
    if (not isinstance(frozen_ids, (list, tuple)) or any(not isinstance(i,str) or i not in atom_ids for i in frozen_ids)
            or len(set(frozen_ids)) != len(frozen_ids)):
        raise ValueError('冻结原子身份无效或重复')
    index = atom_ids.index(identity)
    offset = _vector(edit.get('translation'), 3, '原子位移须为三个有限的 Å 数值')
    candidate = [list(point) for point in xyz]
    candidate[index] = _vector([v+d for v,d in zip(xyz[index],offset)],3,'拖动后的坐标超出有限范围')
    if math.dist(candidate[index],xyz[index]) < 1e-12:
        candidate[index] = list(xyz[index])
    if identity in frozen_ids:
        if math.dist(candidate[index],xyz[index]) > 1e-10:
            raise ValueError('拖动会移动冻结原子，未采用结果')
        candidate[index] = list(xyz[index])
    if candidate[index] != list(xyz[index]):
        for j,point in enumerate(xyz):
            if j != index and math.dist(candidate[index],point) < .15 and math.dist(candidate[index],point) < math.dist(xyz[index],point)-1e-8:
                raise ValueError('拖动会新增或加剧小于 0.15 Å 的严重原子重合，未采用结果')
    return candidate,dict(kind='atom_displacement',atom_id=identity,translation=offset,
        moved_atom_ids=[identity] if candidate[index] != list(xyz[index]) else [])
