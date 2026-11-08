"""Geometric construction: analytic angles, real molecules and rigid ligands."""
import copy
from itertools import combinations, permutations
import json
import math
import random
from decimal import Decimal, localcontext
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from czy_workbench import core
from czy_workbench import molecular_geometry as geometry_math
from czy_workbench.molecular_coordination import CATALOG,port_descriptors,read_connections,normalize_centers
from tests.workbench.test_bond_semantics import cisplatin,independent
from tests.workbench.test_manual_builder import independent_ring_readback
from czy_workbench.molecular_geometry import (DistanceIntervalObjective, optimization_scope, proper_rotation_fit,
    geometry_cleanup_source, validate_geometry_cleanup_result, read_geometry_cleanup_result, constraint_observations)
from czy_workbench.molecular_geometry import generation_constraint_review
from czy_workbench.molecular_constraints import projected_gradient_norm


def request(source=None, operation='model_coordination', **options):
    values={}
    if source:
        values=dict(molblock=source['molblock'],atom_ids=source['atom_ids'],
                    coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],
                    layout2d=source['layout2d'],geometry_centers=source.get('geometry_centers',[]),
                    preparation_state=source.get('preparation_state'),coordinate_provenance=source.get('coordinate_provenance'),
                    internal_constraints=source.get('internal_constraints',[]))
    return core.chemical_request(operation,**dict(values,**options))


def create(element='C', geometry='tetrahedral', bonds=None, charge=0, source=None, position=None):
    bonds=bonds or ['1']*len(CATALOG[geometry]['directions'])
    return request(source,action='create',element=element,charge=charge,geometry=geometry,
                   position=position or [0.,0.,0.],slots=[dict(bond=b,length=1.5,occupant_id=None) for b in bonds])


def attach(source, site, attachment, length, **options):
    return request(source,action='attach',center_id=source['geometry_centers'][-1]['center_id'],
                   site=site,attachment=attachment,length=length,**options)


def xyz(source):return np.array([[a[k] for k in ('x','y','z')] for a in source['atoms']])


_INTERNAL_DECIMAL_PI = Decimal('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628')

def _internal_sincos_decimal(degree):
    x = Decimal.from_float(float(degree)) * _INTERNAL_DECIMAL_PI / Decimal(180)
    sine = term = x
    cosine = cos_term = Decimal(1)
    index = 1
    while abs(term) > Decimal('1e-75') or abs(cos_term) > Decimal('1e-75'):
        term *= -x * x / Decimal(2 * index * (2 * index + 1))
        sine += term
        cos_term *= -x * x / Decimal((2 * index - 1) * (2 * index))
        cosine += cos_term
        index += 1
    return (sine, cosine)

def _internal_cartesian_decimal(lengths, angles, torsion=None):
    with localcontext() as context:
        context.prec = 80
        a, b, *rest = [Decimal.from_float(float(x)) for x in lengths]
        sine, cosine = _internal_sincos_decimal(angles[0])
        first = [a * sine, Decimal(0), a * cosine]
        if torsion is None:
            last = [Decimal(0), Decimal(0), b]
        else:
            c = rest[0]
            sb, cb = _internal_sincos_decimal(angles[1])
            sp, cp = _internal_sincos_decimal(torsion)
            last = [c * sb * cp, c * sb * sp, b - c * cb]
        return sum(((x - y) ** 2 for x, y in zip(first, last))).sqrt()

def _internal_matrix_pairs(points, width=1e-08):
    return [[i, j, max(0.0, math.dist(points[i], points[j]) - width), math.dist(points[i], points[j]) + width] for i in range(len(points)) for j in range(i + 1, len(points))]

def _internal_rank4_domain(model, indices):
    """A fixed 4x4 Gram minor must vanish for five Euclidean 3D points."""
    pairs = {(i, j): (lo, hi) for i, j, lo, hi in model.pairs}
    center, *neighbours = indices
    distance = lambda a, b: pairs[tuple(sorted((a, b)))]
    radial = [geometry_math._kinematic_square(distance(center, a)) for a in neighbours]
    gram = []
    for i, a in enumerate(neighbours):
        row = []
        for j, b in enumerate(neighbours):
            row.append(radial[i] if i == j else geometry_math._kinematic_mul((0.5, 0.5), geometry_math._kinematic_add(geometry_math._kinematic_add(radial[i], radial[j]), geometry_math._kinematic_neg(geometry_math._kinematic_square(distance(a, b))))))
        gram.append(row)
    determinant = (0.0, 0.0)
    for order in permutations(range(4)):
        value = (1.0, 1.0)
        for i, j in enumerate(order):
            value = geometry_math._kinematic_mul(value, gram[i][j])
        inversions = sum((order[i] > order[j] for i in range(4) for j in range(i + 1, 4)))
        determinant = geometry_math._kinematic_add(determinant, geometry_math._kinematic_neg(value) if inversions % 2 else value)
    return determinant

class DeclaredCoordinateReferences(unittest.TestCase):

    def inside(self, enclosure, reference):
        self.assertLessEqual(Decimal.from_float(enclosure[0]), reference)
        self.assertGreaterEqual(Decimal.from_float(enclosure[1]), reference)

    def test_80_digit_cartesian_enclosures_and_acute_interior_extrema(self):
        rng = random.Random(20261107)
        for index in range(400):
            lengths = [rng.uniform(0.2, 10.0) for _ in range(3)]
            domains = [(max(0.01, x - rng.uniform(0.0, 0.05)), x + rng.uniform(0.0, 0.05)) for x in lengths]
            angles = [rng.uniform(0.1, 179.9) for _ in range(2)]
            torsion = rng.uniform(-180.0, 180.0)
            angle_domains = [geometry_math._kinematic_angle_domain(x, 0.001) for x in angles]
            self.inside(geometry_math._kinematic_distance3(*domains[:2], angle_domains[0]), _internal_cartesian_decimal(lengths[:2], angles[:1]))
            self.inside(geometry_math._kinematic_distance4(*domains, *angle_domains, geometry_math._kinematic_radians((torsion - 0.001, torsion + 0.001))), _internal_cartesian_decimal(lengths, angles, torsion))
        enclosure = geometry_math._kinematic_distance3((1.0, 3.0), (2.0, 4.0), geometry_math._kinematic_radians((10.0, 20.0)))
        with localcontext() as context:
            context.prec = 80
            sine, _ = _internal_sincos_decimal(10.0)
            minimum = 2 * sine
        self.inside(enclosure, minimum)
        self.assertLess(enclosure[0], 0.35)

    def test_exact_boundary_enclosures_and_existing_collision_floor(self):
        samples = 0
        for lengths in ((0.2, 0.2, 0.2), (1.0, 1.0, 1.0), (100.0, 100.0, 100.0), (1000.0, 999.0, 1000.0)):
            domains = [(x, x) for x in lengths]
            for angles in ((0.1, 0.1), (90.0, 90.0), (179.9, 179.9), (0.1, 179.9), (179.9, 0.1), (60.0, 60.0)):
                angles_domain = [geometry_math._kinematic_angle_domain(x, 0.0) for x in angles]
                self.inside(geometry_math._kinematic_distance3(*domains[:2], angles_domain[0]), _internal_cartesian_decimal(lengths[:2], angles[:1]))
                samples += 1
                for torsion in (-180.0, -179.999, -0.001, 0.0, 0.001, 179.999, 180.0):
                    self.inside(geometry_math._kinematic_distance4(*domains, *angles_domain, geometry_math._kinematic_radians((torsion, torsion))), _internal_cartesian_decimal(lengths, angles, torsion))
                    samples += 1
        ids = ['a', 'b', 'c', 'd']
        points = [[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 1.0]]
        pairs = _internal_matrix_pairs(points, 0.2)
        rows = [dict(kind='B', atom_ids=ids[i:i + 2], target=1.0) for i in range(3)]
        rows += [dict(kind='A', atom_ids=ids[:3], target=60.0), dict(kind='A', atom_ids=ids[1:], target=60.0), dict(kind='D', atom_ids=ids, target=0.0)]
        with self.assertRaisesRegex(ValueError, 'separation floor'):
            geometry_math._declared_coordinate_reference(ids, pairs, rows, [ids[:2], ids[1:3], ids[2:]])
        with self.assertRaisesRegex(ValueError, 'separation floor'):
            geometry_math._declared_coordinate_reference(ids[:3], [[0, 1, 0.98, 1.0], [0, 2, 1.0, 2.0], [1, 2, 0.98, 1.0]], [dict(kind='A', atom_ids=ids[:3], target=0.1)], [ids[:2], ids[1:3]])

    def test_joint_B_A_D_order_permutation_and_signed_wrap(self):
        ids = ['a', 'b', 'c', 'd']
        source = [[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 1.0]]
        pairs = _internal_matrix_pairs(source, 0.2)
        protected = [ids[:2], ids[1:3], ids[2:]]
        rows = [dict(kind='B', atom_ids=ids[i:i + 2], target=1.5) for i in range(3)]
        rows += [dict(kind='A', atom_ids=ids[:3], target=120.0), dict(kind='A', atom_ids=ids[1:], target=120.0), dict(kind='D', atom_ids=ids, target=179.999)]
        model, records = geometry_math._declared_coordinate_reference(ids, pairs, rows, protected)
        reversed_model, reversed_records = geometry_math._declared_coordinate_reference(ids, pairs, list(reversed(rows)), protected)
        self.assertEqual(model.pairs, reversed_model.pairs)
        self.assertEqual(records, reversed_records)
        order = [2, 0, 3, 1]
        permuted = [ids[i] for i in order]
        lookup = {old: new for new, old in enumerate(order)}
        reordered = [[min(lookup[i], lookup[j]), max(lookup[i], lookup[j]), lo, hi] for i, j, lo, hi in pairs]
        other, other_records = geometry_math._declared_coordinate_reference(permuted, reordered, rows, protected)
        by_id = lambda m: {tuple(sorted((m.atom_ids[i], m.atom_ids[j]))): (lo, hi) for i, j, lo, hi in m.pairs}
        self.assertEqual(by_id(model), by_id(other))
        self.assertEqual(records, other_records)

        def witness(torsion):
            angle = math.radians(120.0)
            phi = math.radians(torsion)
            return [[1.5 * math.sin(angle), 0.0, 1.5 * math.cos(angle)], [0.0, 0.0, 0.0], [0.0, 0.0, 1.5], [1.5 * math.sin(angle) * math.cos(phi), 1.5 * math.sin(angle) * math.sin(phi), 1.5 - 1.5 * math.cos(angle)]]
        points = witness(179.999)
        self.assertTrue(model.observations(points)['targets_satisfied'])
        self.assertTrue(all((r['satisfied'] for r in constraint_observations(points, ids, rows))))
        reversed_sign = copy.deepcopy(rows)
        reversed_sign[-1]['target'] = -179.999
        minus, _ = geometry_math._declared_coordinate_reference(ids, pairs, reversed_sign, protected)
        self.assertEqual(model.pairs, minus.pairs)
        self.assertTrue(minus.observations(witness(-179.999))['targets_satisfied'])
        self.assertTrue(all((r['satisfied'] for r in constraint_observations(witness(-179.999), ids, reversed_sign))))

    def test_ring_shared_centre_and_rank_four_are_not_feasibility_claims(self):
        ids = ['center', 'a', 'b', 'c', 'd']
        ray = 1 / math.sqrt(3)
        points = [[0.0, 0.0, 0.0], [ray, ray, ray], [ray, -ray, -ray], [-ray, ray, -ray], [-ray, -ray, ray]]
        pairs = _internal_matrix_pairs(points, 1e-05)
        protected = [[ids[0], identity] for identity in ids[1:]]
        native = DistanceIntervalObjective(ids, pairs)
        determinant = _internal_rank4_domain(native, list(range(5)))
        self.assertLessEqual(determinant[0], 0.0)
        self.assertGreaterEqual(determinant[1], 0.0)
        model, records = geometry_math._declared_coordinate_reference(ids, pairs, [dict(kind='A', atom_ids=ids[1::-1] + [ids[2]], target=90.0)], protected)
        determinant = _internal_rank4_domain(model, list(range(5)))
        self.assertTrue(determinant[0] > 0.0 or determinant[1] < 0.0, determinant)
        simplex = DistanceIntervalObjective(ids, [[i, j, 0.99999, 1.00001] for i in range(5) for j in range(i + 1, 5)])
        determinant = _internal_rank4_domain(simplex, list(range(5)))
        self.assertGreater(determinant[0], 0.0)
        triangle = ['a', 'b', 'c']
        triangle_pairs = [[0, 1, 0.99999, 1.00001], [0, 2, 0.99999, 1.00001], [1, 2, 0.99999, 1.00001]]
        with self.assertRaisesRegex(ValueError, 'protected reference'):
            geometry_math._declared_coordinate_reference(triangle, triangle_pairs, [dict(kind='A', atom_ids=triangle, target=90.0)], [triangle[:2], triangle[1:], [triangle[0], triangle[2]]])
        with self.assertRaisesRegex(ValueError, 'bounded source anchor'):
            geometry_math._declared_coordinate_reference(triangle, triangle_pairs, [dict(kind='A', atom_ids=[triangle[(i + 1) % 3], triangle[i], triangle[(i + 2) % 3]], target=60.0) for i in range(3)])


class DistanceIntervals(unittest.TestCase):
    def run_native(self, code, data):
        program = core.configuration()['chemical_python']
        run = subprocess.run([program, '-B', '-c', code], input=json.dumps(data),
            text=True, capture_output=True, timeout=60, env=core.environment(program, threads=2), cwd=core.ROOT)
        if run.returncode:raise AssertionError(run.stderr)
        return json.loads(run.stdout)

    def native_minimize(self, model, points, ids, rows, fixed, max_steps, **options):
        # SciPy belongs to the calculation environment, not the Qt environment
        # in which the maintained workbench unit suite is normally collected.
        self.assertEqual(tuple(ids),model.atom_ids)
        return self.run_native('''
import json,sys
from czy_workbench.molecular_geometry import DistanceIntervalObjective
from czy_workbench.molecular_constraints import minimize_equalities
d=json.load(sys.stdin);model=DistanceIntervalObjective.from_payload(d['payload'])
print(json.dumps(minimize_equalities(model,d['points'],list(model.atom_ids),d['rows'],
 d['fixed'],d['max_steps'],**d['options']),allow_nan=False))
''', dict(payload=model.to_payload(dict(provider='explicit-test-model')), points=points, rows=rows, fixed=fixed,
          max_steps=max_steps, options=options))

    def shape_model(self, geometry):
        directions = np.array(CATALOG[geometry]['directions'], dtype=float)
        ids = ['center']+['site-'+str(i) for i in range(len(directions))]
        lengths = [1.5]*len(directions)
        terms = [dict(center_atom_id=ids[0],atom_ids=ids[1:],lengths_angstrom=lengths,
                      directions=directions.tolist())]
        return ids, terms, np.vstack([np.zeros(3),directions*1.5])

    def test_declared_shape_gradient_matches_finite_differences_and_independent_scipy(self):
        for geometry in ['tetrahedral','square_planar','linear']:
            with self.subTest(geometry=geometry):
                ids,terms,points = self.shape_model(geometry)
                points += .035*np.sin(np.arange(points.size).reshape(points.shape)+.4)
                model = DistanceIntervalObjective(ids,[],shape_terms=terms)
                value,gradient = model.value_gradient(points)
                reference = self.run_native('''
import sys,json,numpy as np
from scipy.spatial.transform import Rotation
d=json.load(sys.stdin);p=np.array(d['points']);u=np.array(d['directions'])
v=(p[1:]-p[0])/np.array(d['lengths'])[:,None]
r,rssd=Rotation.align_vectors(v,u)
print(json.dumps(dict(cost=float(rssd**2),fitted=r.apply(u).tolist())))
''',dict(points=points.tolist(),directions=terms[0]['directions'],lengths=terms[0]['lengths_angstrom']))
                self.assertAlmostEqual(value,reference['cost'],places=12)
                for h in [1e-5,1e-6]:
                    numerical = np.zeros_like(points)
                    for index in np.ndindex(points.shape):
                        forward,backward = points.copy(),points.copy()
                        forward[index]+=h;backward[index]-=h
                        numerical[index]=(model.value_gradient(forward)[0]-model.value_gradient(backward)[0])/(2*h)
                    np.testing.assert_allclose(gradient,numerical,rtol=2e-6,atol=2e-9)

    def test_shape_fit_is_rigid_covariant_identity_invariant_and_proper(self):
        ids,terms,points = self.shape_model('tetrahedral')
        model = DistanceIntervalObjective(ids,[],shape_terms=terms)
        self.assertLess(model.value_gradient(points)[0],1e-28)
        points[1] += [.03,-.04,.02]
        value,gradient = model.value_gradient(points)
        rotation,_ = np.linalg.qr(np.array([[1.,3.,2.],[-2.,1.,3.],[4.,-1.,1.]]))
        self.assertGreater(np.linalg.det(rotation),0.)
        transformed = points@rotation.T+[7.,-3.,5.]
        changed,rotated = model.value_gradient(transformed)
        self.assertAlmostEqual(value,changed,places=13)
        np.testing.assert_allclose(rotated,gradient@rotation.T,atol=3e-14)
        np.testing.assert_allclose(gradient.sum(axis=0),0.,atol=1e-15)
        np.testing.assert_allclose(np.cross(points,gradient).sum(axis=0),0.,atol=3e-14)
        permutation = [3,0,4,1,2]
        other = DistanceIntervalObjective([ids[i] for i in permutation],[],shape_terms=terms)
        actual,permuted = other.value_gradient(points[permutation])
        self.assertAlmostEqual(value,actual,places=14)
        np.testing.assert_allclose(permuted,gradient[permutation],atol=1e-14)
        reflected = points.copy();reflected[:,0] *= -1
        fit = proper_rotation_fit(np.array(terms[0]['directions']), (reflected[1:]-reflected[0])/1.5)
        self.assertAlmostEqual(np.linalg.det(fit),1.,places=13)
        self.assertGreater(np.linalg.norm((reflected[1:]-reflected[0])/1.5-np.array(terms[0]['directions'])@fit.T),.5)

    def test_shape_term_removes_quartic_linear_and_planar_distance_flatness(self):
        for geometry,component in [('linear',0),('square_planar',2)]:
            with self.subTest(geometry=geometry):
                ids,terms,points = self.shape_model(geometry)
                pairs = [[i,j,float(np.linalg.norm(points[i]-points[j])),float(np.linalg.norm(points[i]-points[j]))]
                         for i in range(len(ids)) for j in range(i+1,len(ids))]
                distance = DistanceIntervalObjective(ids,pairs)
                shape = DistanceIntervalObjective(ids,[],shape_terms=terms)
                costs = []
                for step in [.01,.02]:
                    perturbed = points.copy();perturbed[1:,component] += step
                    costs.append([distance.value_gradient(perturbed)[0],shape.value_gradient(perturbed)[0]])
                self.assertGreater(costs[1][0]/costs[0][0],15.9)
                self.assertLess(costs[1][0]/costs[0][0],16.1)
                self.assertAlmostEqual(costs[1][1]/costs[0][1],4.,places=10)

    def test_ambiguous_shape_gradient_and_invalid_or_tampered_reference_refuse(self):
        ids,terms,points = self.shape_model('tetrahedral')
        model = DistanceIntervalObjective(ids,[],shape_terms=terms)
        mirror = points.copy();mirror[:,0] *= -1
        with self.assertRaisesRegex(ValueError,'退化'):model.value_gradient(mirror)
        line = points.copy();line[:,1:] = 0.
        with self.assertRaisesRegex(ValueError,'退化'):model.value_gradient(line)
        for change in [dict(center_atom_id='unknown'),dict(atom_ids=[ids[1]]*4),
                       dict(lengths_angstrom=[True]*4),dict(directions=[[2.,0.,0.]]*4),dict(weight=.1)]:
            invalid = copy.deepcopy(terms);invalid[0].update(change)
            with self.subTest(change=change),self.assertRaises(ValueError):
                DistanceIntervalObjective(ids,[],shape_terms=invalid)
        payload = model.to_payload(dict(provider='known'))
        reopened = DistanceIntervalObjective.from_payload(json.loads(json.dumps(payload)))
        self.assertEqual(reopened.shape_terms,model.shape_terms)
        for change in [lambda r:r['shape_terms'][0]['directions'][0].__setitem__(0,.4),
                       lambda r:r['reference'].update(provider='changed')]:
            bad = copy.deepcopy(payload);change(bad)
            with self.assertRaises(ValueError):DistanceIntervalObjective.from_payload(bad)
        legacy = copy.deepcopy(payload)
        legacy['schema_version']=1;legacy.pop('content_sha256');legacy.pop('shape_terms')
        old = DistanceIntervalObjective.from_payload(legacy)
        self.assertFalse(old.shape_terms)
        self.assertEqual(old.value_gradient(points)[0],0.)
        legacy['shape_terms']=terms
        with self.assertRaises(ValueError):DistanceIntervalObjective.from_payload(legacy)

    def test_known_interval_costs_and_cartesian_derivatives(self):
        cases = [(2., 4., 1., .25, -.5), (2., 4., 3., 0., 0.),
                 (2., 4., 6., .25, .25), (0., 4., 6., .25, .25),
                 (2., 0., 1., .25, -.5), (2., 2., 2., 0., 0.)]
        for lower, upper, distance, expected, slope in cases:
            with self.subTest(lower=lower, upper=upper, distance=distance):
                model = DistanceIntervalObjective(['a', 'b'], [[0, 1, lower, upper]])
                value, gradient = model.value_gradient([[0., 0., 0.], [distance, 0., 0.]])
                self.assertEqual(value, expected)
                np.testing.assert_array_equal(gradient, [[-slope, 0., 0.], [slope, 0., 0.]])
        # An absent lower bound does not invent repulsion at coincidence.
        model = DistanceIntervalObjective(['a', 'b'], [[0, 1, 0., 2.]])
        value, gradient = model.value_gradient(np.zeros((2, 3)))
        self.assertEqual(value, 0.)
        np.testing.assert_array_equal(gradient, 0.)

    def test_analytic_gradient_against_independent_cost_at_two_step_sizes(self):
        points = np.array([[.2, -.3, .7], [1.8, .5, -.2], [-.5, 2.1, 1.2], [3., -1., 2.]])
        pairs = [[0, 1, 2.4, 2.8], [0, 2, .8, 1.2], [0, 3, 1., 5.],
                 [1, 2, 0., 2.], [1, 3, 4., 0.], [2, 3, 3., 3.]]
        model = DistanceIntervalObjective(['a', 'b', 'c', 'd'], pairs)

        def independent_cost(values):
            total = 0.
            for a, b, lo, hi in pairs:
                r = math.dist(values[a], values[b])
                if lo and r < lo:total += ((lo-r)/lo)**2
                if hi and r > hi:total += ((r-hi)/hi)**2
            return total

        value, gradient = model.value_gradient(points)
        self.assertAlmostEqual(value, independent_cost(points), places=14)
        for h in [1e-5, 1e-6]:
            numerical = np.zeros_like(points)
            for index in np.ndindex(points.shape):
                plus, minus = points.copy(), points.copy()
                plus[index] += h; minus[index] -= h
                numerical[index] = (independent_cost(plus)-independent_cost(minus))/(2*h)
            np.testing.assert_allclose(gradient, numerical, rtol=1e-7, atol=1e-9)
        # Inactive bounds have a continuous zero first derivative at an endpoint.
        for r in [2., 4.]:
            m = DistanceIntervalObjective(['a', 'b'], [[0, 1, 2., 4.]])
            point = np.array([[0., 0., 0.], [r, 0., 0.]])
            self.assertEqual(m.value_gradient(point)[0], 0.)
            np.testing.assert_array_equal(m.value_gradient(point)[1], 0.)

    def test_translation_rotation_and_stable_identity_permutation(self):
        ids = ['a', 'b', 'c']
        pairs = [[0, 1, 2., 3.], [0, 2, .5, 1.], [1, 2, 2., 2.]]
        points = np.array([[.1, .3, -.4], [.8, -.7, .6], [2., .5, 1.4]])
        model = DistanceIntervalObjective(ids, pairs)
        value, gradient = model.value_gradient(points)
        rotation, _ = np.linalg.qr(np.array([[1., 2., 3.], [4., 1., -2.], [-1., 3., 1.]]))
        transformed = points@rotation.T + [10., -7., 4.]
        actual, changed = model.value_gradient(transformed)
        self.assertAlmostEqual(value, actual, places=13)
        np.testing.assert_allclose(changed, gradient@rotation.T, atol=2e-14)
        np.testing.assert_allclose(gradient.sum(axis=0), 0., atol=1e-15)
        np.testing.assert_allclose(np.cross(points, gradient).sum(axis=0), 0., atol=2e-15)
        permutation = [2, 0, 1]
        inverse = {old: new for new, old in enumerate(permutation)}
        remapped = [[*sorted([inverse[a], inverse[b]]), lo, hi] for a, b, lo, hi in pairs]
        other = DistanceIntervalObjective([ids[i] for i in permutation], remapped)
        permuted_value, permuted_gradient = other.value_gradient(points[permutation])
        self.assertAlmostEqual(value, permuted_value, places=14)
        np.testing.assert_allclose(permuted_gradient, gradient[permutation], atol=1e-15)

    def test_coincident_and_invalid_coordinates_cannot_report_a_minimum(self):
        model = DistanceIntervalObjective(['a', 'b'], [[0, 1, 1., 2.]])
        for point in [np.zeros((2, 3)), [[0., 0., 0.], [1e-14, 0., 0.]]]:
            with self.subTest(point=point), self.assertRaisesRegex(ValueError, '重合'):
                model.value_gradient(point)
        for point in [np.full((2, 3), np.nan), np.zeros((3, 2)), [0., 1.],
                      [[0., 0., 0.], [10001., 0., 0.]], np.ones((2, 3), dtype=bool),
                      [['0', '0', '0'], ['1', '0', '0']]]:
            with self.subTest(point=point), self.assertRaises(ValueError):
                model.value_gradient(point)

    def test_invalid_or_duplicated_intervals_are_refused(self):
        for rows in [[[0, 1, 0., 0.]], [[0, 1, 2., 1.]], [[0, 1, -1., 2.]],
                     [[0, 1, float('nan'), 2.]], [[0, 1, 1., float('inf')]],
                     [[0, 1, True, 2.]], [[False, 1, 1., 2.]], [[0, 0, 1., 2.]],
                     [[1, 0, 1., 2.]], [[0, 2, 1., 2.]], [[0, 1, 1., 2.], [0, 1, 1., 2.]]]:
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                DistanceIntervalObjective(['a', 'b'], rows)
        for ids in [[], ['a', 'a'], ['a', True], 'ab']:
            with self.subTest(ids=ids), self.assertRaises(ValueError):
                DistanceIntervalObjective(ids, [])

    def test_numeric_stationarity_does_not_imply_target_satisfaction(self):
        ids = ['middle', 'left', 'right']
        points = [[0., 0., 0.], [-1., 0., 0.], [1., 0., 0.]]
        model = DistanceIntervalObjective(ids, [[0, 1, 2., 0.], [0, 2, 2., 0.]])
        result, state = self.native_minimize(model, points, ids, [], ids[1:], 100,
            energy_unit='dimensionless', gradient_tolerance=1e-6, solver_ftol=1e-12)
        self.assertTrue(state['solver_success'])
        self.assertEqual(state['max_projected_gradient'], 0.)
        observed = model.observations(result, ids[1:])
        self.assertFalse(observed['targets_satisfied'])
        self.assertEqual(observed['violated_pair_count'], 2)
        self.assertEqual(observed['max_relative_violation'], .5)
        # The existing solver's generic stationarity flag is not a geometry
        # completion flag. The geometry backend must check these observations.
        self.assertTrue(state['converged'])

    def test_selected_free_variables_preserve_exact_permanent_and_temporary_coordinates(self):
        ids = ['frozen', 'selected', 'outside']
        points = [[0., .2, -.3], [3., .2, -.3], [0., 2., -.3]]
        scope = optimization_scope(ids, [ids[0]], [ids[1]])
        model = DistanceIntervalObjective(ids, [[0, 1, 1., 1.5], [1, 2, 1.5, 2.5]])
        final, state = self.native_minimize(model, points, ids, [], scope['fixed_atom_ids'], 100,
            energy_unit='dimensionless', gradient_tolerance=1e-6, solver_ftol=1e-12)
        self.assertTrue(state['converged'])
        self.assertTrue(model.observations(final, scope['fixed_atom_ids'])['targets_satisfied'])
        self.assertEqual(final[0], points[0]);self.assertEqual(final[2], points[2])
        self.assertNotEqual(final[1], points[1])
        np.testing.assert_allclose(projected_gradient_norm(final, ids, [], scope['fixed_atom_ids'],
            model.value_gradient(final)[1]), state['max_projected_gradient'], atol=1e-15)
        self.assertEqual(scope['permanent_frozen_atom_ids'], [ids[0]])
        self.assertEqual(scope['temporarily_fixed_atom_ids'], [ids[2]])

    def test_real_native_one_step_failure_and_fixed_target_violation_remain_distinct(self):
        ids = ['a', 'b', 'c']
        points = [[0., 0., 0.], [4., 1., 0.], [2., -1., 0.]]
        model = DistanceIntervalObjective(ids, [[0, 1, 1., 1.2], [0, 2, 1., 1.1]])
        final, state = self.native_minimize(model, points, ids, [], ['a', 'c'], 1,
            energy_unit='dimensionless', gradient_tolerance=1e-8, solver_ftol=1e-12)
        self.assertFalse(state['solver_success']);self.assertFalse(state['converged'])
        self.assertEqual(state['solver_status'], 9);self.assertEqual(state['iterations'], 1)
        self.assertEqual(final[0], points[0]);self.assertEqual(final[2], points[2])
        observed = model.observations(final, ['a', 'c'])
        self.assertEqual(observed['fixed_pair_count'], 1)
        self.assertEqual(observed['violated_fixed_pair_count'], 1)
        self.assertFalse(observed['targets_satisfied'])

    def test_no_reference_and_already_satisfied_reference_have_no_geometric_change(self):
        for model, points in [(DistanceIntervalObjective(['a'], []), [[1., 2., 3.]]),
                              (DistanceIntervalObjective(['a', 'b'], [[0, 1, 1., 2.]]),
                               [[0., 0., 0.], [1.5, 0., 0.]])]:
            value, gradient = model.value_gradient(points)
            self.assertEqual(value, 0.);np.testing.assert_array_equal(gradient, 0.)
            self.assertTrue(model.observations(points)['targets_satisfied'])
            self.assertEqual(points, np.asarray(points).tolist())

    def test_portable_targets_roundtrip_and_detect_digest_units_and_content_tampering(self):
        rows = [[0, 1, 1., 2.]];reference = dict(provider='known')
        model = DistanceIntervalObjective(['a', 'b'], rows)
        payload = model.to_payload(reference)
        rows[0][2] = 10.;reference['provider'] = 'changed'
        self.assertEqual(payload['reference']['provider'], 'known')
        reopened = DistanceIntervalObjective.from_payload(json.loads(json.dumps(payload)))
        self.assertEqual(model.atom_ids, reopened.atom_ids);self.assertEqual(model.pairs, reopened.pairs)
        for change in [dict(pairs_json='[]'), dict(pairs_sha256='0'*64), dict(distance_unit='bohr'),
                       dict(physical_potential=True), dict(cost_unit='kcal/mol'), dict(schema_version=True),
                       dict(atom_ids=['a', 'a']), dict(reference=None), dict(reference={'value':float('nan')})]:
            bad = dict(payload, **change)
            with self.subTest(change=change), self.assertRaises(ValueError):
                DistanceIntervalObjective.from_payload(bad)
        import hashlib
        bad = dict(payload, pairs_json='[[0,1,NaN,2]]')
        bad['pairs_sha256'] = hashlib.sha256(bad['pairs_json'].encode()).hexdigest()
        bad['content_sha256'] = DistanceIntervalObjective._content_digest(bad)
        with self.assertRaises(ValueError):DistanceIntervalObjective.from_payload(bad)

    def test_five_hundred_atom_targets_fit_the_existing_portable_archive_limit(self):
        ids = ['stable-'+str(i) for i in range(500)]
        pairs = [[i, j, 1.2345678901234567, 8.765432109876543]
                 for i in range(500) for j in range(i+1, 500)]
        model = DistanceIntervalObjective(ids, pairs)
        payload = model.to_payload(dict(provider='explicit-size-control'))
        archive = dict(kind='molcpmpass_molecule', schema_version=1, molecule=dict(
            atom_ids=ids, coordinates=[[float(i), 0., 0.] for i in range(500)],
            coordinate_provenance=dict(kind='geometry_cleanup', geometry_targets=payload)))
        encoded = json.dumps(archive, allow_nan=False, indent=2)
        self.assertLess(len(encoded.encode()), 8*1024*1024)
        reopened = DistanceIntervalObjective.from_payload(json.loads(encoded)['molecule']
            ['coordinate_provenance']['geometry_targets'])
        self.assertEqual(reopened.pairs, model.pairs)
        observed = reopened.observations([[float(i), 0., 0.] for i in range(500)])
        self.assertEqual(observed['pair_count'], 124750)
        self.assertEqual(len(observed['largest_violations']), 32)

    def native_targets(self, cases):
        code = '''
import copy,json,sys
from rdkit import Chem
from rdkit.Chem import rdDistGeom
from czy_workbench.molecular_backend import _molecule,_geometry_distance_targets
from czy_workbench.molecular_geometry import DistanceIntervalObjective
results=[]
for case in json.load(sys.stdin):
 source=case['source'];request=dict(molblock=source['molblock'],atom_ids=source['atom_ids'],
  coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']])
 if source.get('geometry_centers'):request['geometry_centers']=copy.deepcopy(source['geometry_centers'])
 request.update(case.get('options',{}))
 if case.get('permutation'):
  order=case['permutation'];permuted=Chem.RenumberAtoms(_molecule(request),order)
  request.update(molblock=Chem.MolToMolBlock(permuted),atom_ids=[request['atom_ids'][i] for i in order],
   coordinates=[request['coordinates'][i] for i in order])
 mol=_molecule(request);before=mol.ToBinary();snapshot=copy.deepcopy(request)
 if case.get('refuse'):
  def forbidden(*a,**kw):raise AssertionError('unsupported reference reached native query')
  original=rdDistGeom.GetMoleculeBoundsMatrix;rdDistGeom.GetMoleculeBoundsMatrix=forbidden
  try:
   try:_geometry_distance_targets(mol,request)
   except ValueError as exc:results.append(dict(refused=str(exc)))
   else:raise AssertionError('unsupported target accepted')
  finally:rdDistGeom.GetMoleculeBoundsMatrix=original
 else:
  queries=[];original=rdDistGeom.GetMoleculeBoundsMatrix
  def checked_native(probe,**options):
   assert all(str(b.GetBondType()) in {'SINGLE','DOUBLE','TRIPLE','AROMATIC'} for b in probe.GetBonds())
   queries.append([a.GetProp('_MolCpmpassId') for a in probe.GetAtoms()])
   return original(probe,**options)
  rdDistGeom.GetMoleculeBoundsMatrix=checked_native
  try:payload=_geometry_distance_targets(mol,request)
  finally:rdDistGeom.GetMoleculeBoundsMatrix=original
  model=DistanceIntervalObjective.from_payload(payload)
  if not source.get('geometry_centers'):
   independent=rdDistGeom.GetMoleculeBoundsMatrix(Chem.Mol(mol),set15bounds=True,
    scaleVDW=False,doTriangleSmoothing=True,useMacrocycle14config=False,forceTransAmides=False)
   for i,j,lo,hi in model.pairs:
    assert lo==independent[j,i] and hi==independent[i,j]
  results.append(dict(payload=payload,native_query_atom_ids=queries,
   coordinates=[list(p) for p in mol.GetConformer().GetPositions()]))
 assert mol.ToBinary()==before and request==snapshot
print(json.dumps(results,allow_nan=False))
'''
        return self.run_native(code, cases)

    def test_native_topology_ring_isotope_chiral_and_implicit_hydrogen_targets_preserve_source(self):
        sources = [core.chemical_request('from_smiles', smiles=s) for s in
                   ['O', 'C1CC1', '[13cH]1ccccc1', 'C[C@H](O)C(=O)O', 'CC(=O)NC']]
        from tests.workbench.test_manual_builder import draw
        draft = draw(action='stroke', element='C', end_position=[0., 0.])
        draft = draw(draft, action='stroke', element='C', start_id=draft['atom_ids'][0], end_position=[1.5, 0.])
        draft = draw(draft, action='stroke', element='O', start_id=draft['atom_ids'][1], end_position=[3., 1.])
        sources.append(draft)
        snapshot = copy.deepcopy(sources)
        results = self.native_targets([dict(source=s) for s in sources])
        for source, result in zip(sources, results):
            payload = result['payload'];model = DistanceIntervalObjective.from_payload(payload)
            self.assertEqual(payload['atom_ids'], source['atom_ids'])
            self.assertEqual(result['coordinates'], xyz(source).tolist())
            self.assertEqual(len(model.pairs), len(source['atoms'])*(len(source['atoms'])-1)//2)
            self.assertIs(payload['reference']['parameters']['forceTransAmides'], False)
            self.assertIs(payload['reference']['implicit_hydrogens_added'], False)
        self.assertEqual(sources, snapshot)
        # Equilateral C3 at 60 degrees is compatible with ring-aware intervals;
        # the generic isolated sp3 angle (109.47 degrees) is not imposed.
        ring = DistanceIntervalObjective.from_payload(results[1]['payload'])
        heavy = [i for i,a in enumerate(sources[1]['atoms']) if a['element']=='C']
        edges = [r for r in ring.pairs if r[0] in heavy and r[1] in heavy]
        lower = max(r[2] for r in edges);upper = min(r[3] for r in edges)
        self.assertLess(lower, upper)
        self.assertEqual(len(draft['atoms']), 3)
        self.assertGreater(sum(draft['implicit_hydrogens_by_atom']), 0)

    def test_unverified_coordination_and_periodic_reference_refuse_before_native_query(self):
        water = core.chemical_request('from_smiles', smiles='O')
        cases = [dict(source=cisplatin(), refuse=True)]
        for key, value in [('lattice_angstrom', np.eye(3).tolist()), ('pbc', [True]*3),
                           ('bond_images', [[0, 0, 1]]), ('cell_angstrom', np.eye(3).tolist())]:
            cases.append(dict(source=water, options={key: value}, refuse=True))
        results = self.native_targets(cases)
        self.assertIn('配位', results[0]['refused'])
        for result in results[1:]:self.assertIn('周期', result['refused'])

    def clean(self, source, **options):
        return request(source, operation='model_geometry_clean', **options)

    def test_actual_covalent_geometry_cleanup_preserves_graph_hydrogens_isotopes_and_stereo(self):
        sources = [core.chemical_request('from_smiles', smiles=s) for s in
                   ['O', 'C1CC1', '[13cH]1ccccc1', 'C[C@H](O)C(=O)O']]
        from tests.workbench.test_manual_builder import draw
        draft = draw(action='stroke', element='C', end_position=[0., 0.])
        draft = draw(draft, action='stroke', element='C', start_id=draft['atom_ids'][0], end_position=[1.7, 0.])
        draft = draw(draft, action='stroke', element='O', start_id=draft['atom_ids'][1], end_position=[3.4, 1.2])
        sources.append(draft)
        snapshot = copy.deepcopy(sources)
        for source in sources:
            with self.subTest(formula=source['properties']['formula']):
                points = xyz(source)*1.12
                result = self.clean(source, coordinates=points.tolist(), max_steps=500)
                state = result['geometry_cleanup']
                self.assertTrue(state['complete'], state)
                self.assertTrue(state['coordinates_changed'])
                self.assertEqual(state['cost_unit'], 'dimensionless')
                self.assertFalse(state['physical_potential']);self.assertFalse(state['optimized'])
                self.assertEqual(state['native_result']['solver'], 'SciPy L-BFGS-B')
                self.assertLess(state['cost_after'], state['cost_before'])
                for key in ['atom_ids', 'graph_fingerprint', 'bonds', 'isotope_numbers',
                            'formal_charges', 'implicit_hydrogens_by_atom', 'stereocenters']:
                    self.assertEqual(result[key], source[key], key)
                provenance = result['coordinate_provenance']
                self.assertEqual(provenance['source_coordinates_angstrom'], points.tolist())
                model = DistanceIntervalObjective.from_payload(provenance['geometry_targets'])
                value, _ = model.value_gradient(xyz(result))
                self.assertEqual(value, state['cost_after'])
                self.assertEqual(model.observations(xyz(result)), state['observations'])
        self.assertEqual(sources, snapshot)

    def test_actual_selected_and_complement_geometry_cleanup_keep_original_freezes(self):
        source = core.chemical_request('from_smiles', smiles='O');ids = source['atom_ids']
        for movable in [[ids[2]], ids[:2]]:
            with self.subTest(movable=movable):
                points = xyz(source).tolist();points[2][0] += .3;points[2][1] += .1
                result = self.clean(source, coordinates=points, movable_atom_ids=movable, frozen_ids=[ids[0]])
                state = result['geometry_cleanup'];scope = state['optimization_scope']
                if ids[2] in movable:
                    self.assertTrue(state['complete'], state)
                else:
                    # The same displaced H is outside the complementary scope;
                    # its fixed O-H interval is genuinely impossible to repair.
                    self.assertFalse(state['complete'])
                    self.assertEqual(state['status'], 'partial_targets')
                    self.assertEqual(state['observations']['violated_fixed_pair_count'], 1)
                self.assertEqual(result['frozen_atom_ids'], [ids[0]])
                self.assertEqual(scope['permanent_frozen_atom_ids'], [ids[0]])
                for identity in scope['fixed_atom_ids']:
                    self.assertEqual(xyz(result)[ids.index(identity)].tolist(), points[ids.index(identity)])
        points = xyz(source).tolist();points[1][0] += .3;points[1][1] += .1
        result = self.clean(source, coordinates=points, movable_atom_ids=ids[:2], frozen_ids=[ids[0]])
        self.assertTrue(result['geometry_cleanup']['complete'], result['geometry_cleanup'])
        self.assertEqual(xyz(result)[0].tolist(), points[0]);self.assertEqual(xyz(result)[2].tolist(), points[2])

    def test_actual_cross_boundary_bond_and_angle_equalities_use_original_solver(self):
        source = core.chemical_request('from_smiles', smiles='O');ids = source['atom_ids']
        points = [[0., 0., 0.], [.99, 0., 0.], [-.4, .8, .15]]
        rows = [dict(kind='B', atom_ids=[ids[0], ids[2]], target=.99),
                dict(kind='A', atom_ids=[ids[1], ids[0], ids[2]], target=109.47)]
        result = self.clean(source, coordinates=points, frozen_ids=[ids[0]],
            movable_atom_ids=[ids[2]], internal_constraints=rows)
        state = result['geometry_cleanup']
        self.assertTrue(state['complete'], state)
        self.assertEqual(state['native_result']['solver'], 'SciPy SLSQP')
        self.assertFalse(state['native_result']['penalty_energy_used'])
        self.assertEqual(result['internal_constraints'], rows)
        self.assertTrue(state['constraints_satisfied'])
        self.assertEqual(xyz(result)[:2].tolist(), points[:2])
        rows[0]['atom_ids'] = ids[:2];rows[0]['target'] = .8
        with self.assertRaisesRegex(ValueError, '全部已冻结'):
            self.clean(source, coordinates=points, frozen_ids=[ids[0]],
                movable_atom_ids=[ids[2]], internal_constraints=rows)

    def test_actual_wrapped_dihedral_equalities_are_measured_in_the_original_atom_order(self):
        source = core.chemical_request('from_smiles', smiles='CCCC')
        heavy = [identity for identity, atom in zip(source['atom_ids'], source['atoms']) if atom['element']=='C']
        from czy_workbench.molecular_geometry import angular_difference, coordinate_value
        for target in [170., 180., -170.]:
            with self.subTest(target=target):
                result = self.clean(source, internal_constraints=[dict(kind='D', atom_ids=heavy, target=target)])
                state = result['geometry_cleanup']
                self.assertTrue(state['complete'], state)
                measured = coordinate_value(xyz(result), 'D', [result['atom_ids'].index(i) for i in heavy])
                self.assertLessEqual(abs(angular_difference(measured, target)), 1e-3)

    def test_actual_geometry_failure_fixed_conflict_and_coincidence_are_not_complete(self):
        source = core.chemical_request('from_smiles', smiles='O');ids = source['atom_ids']
        result = self.clean(source, coordinates=[[0., 0., 0.], [2., 0., 0.], [0., .5, 0.]],
            movable_atom_ids=[ids[2]], frozen_ids=[ids[0]])
        state = result['geometry_cleanup']
        self.assertFalse(state['complete'])
        self.assertEqual(state['observations']['violated_fixed_pair_count'], 1)
        self.assertFalse(state['physical_potential'])
        points = xyz(source).tolist();points[2][0] += 2.
        result = self.clean(source, coordinates=points, movable_atom_ids=[ids[2]], max_steps=1)
        state = result['geometry_cleanup']
        self.assertFalse(state['complete']);self.assertFalse(state['native_result']['solver_success'])
        self.assertEqual(state['native_result']['iterations'], 1)
        self.assertEqual(state['status'], 'not_converged')
        with self.assertRaisesRegex(ValueError, '重合'):
            self.clean(source, coordinates=[[0., 0., 0.]]*3)

    def test_actual_no_targets_or_no_change_preserve_origin_without_a_fake_optimization(self):
        from tests.workbench.test_manual_builder import draw
        source = draw(action='stroke', element='He', end_position=[0., 0.])
        prior = dict(kind='known_source', optimized=False)
        result = self.clean(source, coordinate_provenance=prior)
        state = result['geometry_cleanup']
        self.assertEqual(state['status'], 'no_targets');self.assertFalse(state['complete'])
        self.assertFalse(state['solver_invoked']);self.assertTrue(state['no_change'])
        self.assertEqual(result['coordinate_provenance'], prior)
        source = core.chemical_request('from_smiles', smiles='[H][H]')
        payload = self.native_targets([dict(source=source)])[0]['payload']
        _, _, lo, hi = DistanceIntervalObjective.from_payload(payload).pairs[0]
        points = [[0., 0., 0.], [(lo+hi)/2, 0., 0.]]
        result = self.clean(source, coordinates=points, coordinate_provenance=prior)
        state = result['geometry_cleanup']
        self.assertEqual(state['status'], 'already_satisfied');self.assertTrue(state['complete'])
        self.assertFalse(state['solver_invoked']);self.assertTrue(state['no_change'])
        self.assertEqual(xyz(result).tolist(), points)
        self.assertEqual(result['coordinate_provenance'], prior)
        self.assertIn('geometry_targets', result)
        source = create()
        for i in range(4):source = attach(source,i,dict(type='atom',element='F',charge=0),1.5)
        # A closed template's stored frame is an editing reference. A cleanup
        # requiring no coordinate change must not rewrite that document state.
        source['geometry_centers'][0]['frame'] = [[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]]
        result = self.clean(source,coordinate_provenance=prior)
        self.assertTrue(result['geometry_cleanup']['no_change'])
        self.assertFalse(result['geometry_cleanup']['solver_invoked'])
        self.assertEqual(result['geometry_centers'],source['geometry_centers'])
        self.assertEqual(result['coordinate_provenance'],prior)

    def test_geometry_solver_option_does_not_enable_an_unvalidated_physical_solver(self):
        model = DistanceIntervalObjective(['a', 'b'], [[0, 1, 1., 2.]])
        with self.assertRaisesRegex(AssertionError, '无量纲'):
            self.native_minimize(model, [[0., 0., 0.], [3., 0., 0.]], ['a', 'b'], [], ['a'], 100,
                method='L-BFGS-B', energy_unit='kcal/mol')

    def declared_cisplatin(self):
        source = cisplatin();ids = source['atom_ids']
        return request(source,action='bind',center_id=ids[0],geometry='square_planar',
            slots=[dict(bond='in',length=2.05 if i in (1,2) else 2.3,occupant_id=ids[i]) for i in (1,3,2,4)])

    def test_all_catalog_improper_API_transforms_keep_typed_graph_and_slot_identity(self):
        records=self.run_native(r'''
import copy,json
import numpy as np
from unittest.mock import patch
from rdkit.Chem import AllChem
from czy_workbench.chemistry import execute as chemical
from czy_workbench.molecular_backend import execute
from czy_workbench.molecular_coordination import CATALOG,port_descriptors
frame=np.array([[.36,-.48,.8],[.8,.6,0],[-.48,.64,.6]]);records=[];partial=None
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('Transform cannot embed')),patch(
        'czy_workbench.molecular_constraints.minimize_equalities',side_effect=AssertionError('Transform cannot optimize')):
 for geometry,spec in CATALOG.items():
  directions=np.array(spec['directions']);ids=['center']+['ligand-'+str(i)for i in range(len(directions))]
  positions=[[0.,0.,0.]]+[(2.3+.03*i)*(frame@d)for i,d in enumerate(directions)]
  atoms=[dict(atom_id=ids[i],element='La'if i==0 else'F',charge=3 if i==0 else-1,
    properties=dict(isotope=139 if i==0 else 0,no_implicit=True),**dict(zip(('x','y','z'),p)))for i,p in enumerate(positions)]
  source=chemical(dict(operation='edit_graph',atoms=atoms,bonds=[dict(a=i+2,b=1,kind='dative',order=None)
    for i in range(len(directions))],add_hydrogens=False))
  source['geometry_centers']=[dict(center_id='center',geometry=geometry,frame=frame.tolist(),slots=[
    dict(bond='in',length=2.3+.03*i,occupant_id=ids[i+1])for i in range(len(directions))])]
  for mode,matrix in [('mirror',np.diag([1.,1.,-1.])),('invert',-np.eye(3))]:
   edit=dict(scope='all',mode=mode)
   if mode=='mirror':edit['normal']=[0.,0.,1.]
   request=dict(operation='model_geometry',molblock=source['molblock'],atom_ids=ids,
    coordinates=[[a[k]for k in ('x','y','z')]for a in source['atoms']],
    no_implicit_hydrogens=[a['no_implicit']for a in source['atom_properties']],
    geometry_centers=source['geometry_centers'],rigid_transform=edit)
   saved=copy.deepcopy(request);result=execute(request);assert request==saved
   assert result['bonds']==source['bonds']and result['atom_properties']==source['atom_properties']
   mapping=result['geometry_edit']['geometry_center_reflections'][0]['old_to_new_slot']
   before=port_descriptors(source);after=port_descriptors(result)
   for old,new in enumerate(mapping):
    assert source['geometry_centers'][0]['slots'][old]==result['geometry_centers'][0]['slots'][new]
    np.testing.assert_allclose(after[new]['direction'],matrix@before[old]['direction'],rtol=0,atol=3e-14)
   assert np.linalg.det(result['geometry_centers'][0]['frame'])>0
   records.append(dict(geometry=geometry,mode=mode,source_preserved=True))
  if geometry=='tetrahedral':
   partial=dict(request,rigid_transform=dict(mode='mirror',selected_ids=['ligand-0'],normal=positions[1].tolist(),origin=[0.,0.,0.]))
 assert partial is not None
 try:execute(partial)
 except ValueError as exc:assert '位点定义'in str(exc)
 else:raise AssertionError('Mixed declared-center reflection silently lost the definition')
print(json.dumps(records))
''',None)
        self.assertEqual(2*len(CATALOG),len(records))
        self.assertTrue(all(row['source_preserved']for row in records))

    def test_improper_edit_distinguishes_2D_stereo_declarations_from_actual_3D(self):
        result=self.run_native(r'''
import json
from unittest.mock import patch
from rdkit import Chem
from rdkit.Chem import AllChem,rdDepictor
from czy_workbench.molecular_backend import execute
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('No hidden3D construction')):
 source=Chem.MolFromSmiles('[C@H](F)(Cl)Br');rdDepictor.Compute2DCoords(source)
 request=dict(operation='model_geometry',molblock=Chem.MolToMolBlock(source),atom_ids=['C','F','Cl','Br'],
  coordinates=source.GetConformer().GetPositions().tolist(),
  no_implicit_hydrogens=[a.GetNoImplicit()for a in source.GetAtoms()],
  rigid_transform=dict(mode='mirror',scope='all',normal=[1.,1.,1.]))
 assert not source.GetConformer().Is3D()
 try:execute(request)
 except ValueError as exc:assert '已知立体构型'in str(exc)
 else:raise AssertionError('2D declared chirality was silently lost')
 source=Chem.MolFromSmiles('CCO');rdDepictor.Compute2DCoords(source)
 request.update(molblock=Chem.MolToMolBlock(source),atom_ids=['a','b','c'],
  coordinates=source.GetConformer().GetPositions().tolist(),
  no_implicit_hydrogens=[a.GetNoImplicit()for a in source.GetAtoms()])
 result=execute(request)
 assert len(result['atoms'])==3 and not result['geometry_edit']['source_conformer_is_3d']
 assert result['atom_ids']==['a','b','c']and Chem.MolFromMolBlock(result['molblock'],removeHs=False).GetConformer().Is3D()
 assert result['coordinate_provenance']['kind']=='improper_transform'and not result['coordinate_provenance']['optimized']
print(json.dumps(dict(declared_2D_refused=True,actual_unlabelled_coordinate_transform=True,no_H_added=True)))
''',None)
        self.assertTrue(all(result.values()))

    def test_all_catalog_shapes_produce_native_declared_references_without_optimization(self):
        results = self.run_native('''
import sys,json,copy
from czy_workbench.molecular_backend import (execute,GEOMETRY_REFERENCE_NATIVE,GEOMETRY_REFERENCE_COMPLETE_ROLES,GEOMETRY_REFERENCE_DECLARED_INTERNAL)
from czy_workbench.molecular_geometry import geometry_cleanup_source,validate_geometry_cleanup_result
from czy_workbench.molecular_coordination import CATALOG
def source_request(s,**options):
 d=dict(molblock=s['molblock'],atom_ids=s['atom_ids'],geometry_centers=s['geometry_centers'],
  no_implicit_hydrogens=[row['no_implicit'] for row in s['atom_properties']],
  coordinates=[[a[k] for k in ('x','y','z')] for a in s['atoms']])
 d.update(options);return d
records=[]
for geometry,spec in CATALOG.items():
 r=execute(dict(operation='model_coordination',action='create',element='La',charge=3,geometry=geometry,
  slots=[dict(bond='in',length=2.3+.03*i,occupant_id=None) for i in range(len(spec['directions']))]))
 for i in range(len(spec['directions'])):
  r=execute(source_request(r,operation='model_coordination',action='attach',center_id=r['atom_ids'][0],
   site=i,length=2.3+.03*i,attachment=dict(type='atom',element='F',charge=-1)))
 for policy in (GEOMETRY_REFERENCE_NATIVE,GEOMETRY_REFERENCE_COMPLETE_ROLES,GEOMETRY_REFERENCE_DECLARED_INTERNAL):
  d=source_request(r,operation='model_geometry_clean',geometry_reference_policy=policy);snapshot=copy.deepcopy(d)
  try:
   result=execute(d);assert d==snapshot
   state=result['geometry_cleanup'];proof=validate_geometry_cleanup_result(result,d,geometry_cleanup_source(r))
   assert result['atom_properties']==r['atom_properties']
   records.append(dict(geometry=geometry,policy=policy,complete=state['complete'] and proof['complete'],solver=state['solver_invoked'],
    unchanged=state['no_change'],observations=state['center_observations'],
    failure_request=d if not state['complete'] else None))
  except ValueError as exc:records.append(dict(geometry=geometry,policy=policy,error=str(exc),failure_request=d))
print(json.dumps(records,allow_nan=False))
''',None)
        self.assertEqual(len(results),3*len(CATALOG))
        failures = [r for r in results if not r.get('complete') or r.get('solver') or not r.get('unchanged')]
        self.assertFalse(failures,json.dumps(failures,ensure_ascii=False,indent=2))

    def test_declared_coordination_queries_only_covalent_projection_and_preserves_directed_identity(self):
        source = self.declared_cisplatin();snapshot = copy.deepcopy(source)
        result = self.native_targets([dict(source=source)])[0]
        payload = result['payload'];reference = payload['reference'];ids = source['atom_ids']
        self.assertEqual(reference['native_excluded_center_ids'],ids[:1])
        self.assertEqual(result['native_query_atom_ids'],[ids[1:]])
        self.assertEqual(reference['coverage']['undefined_pairs'],0)
        self.assertGreater(reference['coverage']['triangle_only_pairs'],0)
        model = DistanceIntervalObjective.from_payload(payload)
        self.assertEqual(len(model.shape_terms),1)
        pairs = {frozenset([ids[a],ids[b]]):(lo,hi) for a,b,lo,hi in model.pairs}
        center = source['geometry_centers'][0];directions = np.array(CATALOG[center['geometry']]['directions'])
        for i,slot in enumerate(center['slots']):
            lo,hi = pairs[frozenset([center['center_id'],slot['occupant_id']])]
            self.assertAlmostEqual(lo,slot['length'],places=12);self.assertAlmostEqual(hi,slot['length'],places=12)
            for j,other in enumerate(center['slots'][:i]):
                expected = math.sqrt(slot['length']**2+other['length']**2
                    -2*slot['length']*other['length']*float(directions[i]@directions[j]))
                lo,hi = pairs[frozenset([slot['occupant_id'],other['occupant_id']])]
                self.assertAlmostEqual(lo,expected,places=12);self.assertAlmostEqual(hi,expected,places=12)
        self.assertEqual(source,snapshot)

    def test_actual_declared_cisplatin_cleanup_meets_original_distance_and_angle_gates(self):
        source = self.declared_cisplatin();points = xyz(source)
        points[1] += [.15,.10,.07]
        result = self.clean(source,coordinates=points.tolist())
        state = result['geometry_cleanup']
        self.assertTrue(state['complete'],state)
        self.assertTrue(state['reference_coverage']['complete'])
        self.assertIsNone(state['center_integrity_error'])
        for key in ['atom_ids','bonds','isotope_numbers','formal_charges','implicit_hydrogens_by_atom','atom_properties']:
            self.assertEqual(result[key],source[key],key)
        self.assertFalse(state['optimized']);self.assertFalse(state['physical_potential'])
        self.assertEqual(state['method'],'distance_intervals_and_declared_shapes')
        for observation in state['center_observations']:
            self.assertLessEqual(observation['max_radial_error_angstrom'],1e-5)
            self.assertLessEqual(observation['max_angle_error_degree'],1e-3)
        frame = np.array(result['geometry_centers'][0]['frame'])
        np.testing.assert_allclose(frame.T@frame,np.eye(3),atol=1e-12)
        self.assertAlmostEqual(np.linalg.det(frame),1.,places=12)
        current = xyz(result);center = result['geometry_centers'][0]
        for slot,direction in zip(center['slots'],CATALOG[center['geometry']]['directions']):
            measured = current[result['atom_ids'].index(slot['occupant_id'])]-current[0]
            np.testing.assert_allclose(measured/np.linalg.norm(measured),frame@direction,atol=2e-5)

    def test_selected_and_complement_coordination_cleanup_preserve_fixed_boundaries(self):
        source = self.clean(self.declared_cisplatin());self.assertTrue(source['geometry_cleanup']['complete'])
        ids = source['atom_ids'];branches = []
        for nitrogen in [1,2]:
            group = [ids[nitrogen]]
            for edge in source['bonds']:
                if nitrogen+1 in [edge['a'],edge['b']]:
                    other = edge['b']-1 if edge['a']==nitrogen+1 else edge['a']-1
                    if source['atoms'][other]['element']=='H':group.append(ids[other])
            branches.append(group)
        scopes = [branches[0],[i for i in ids if i not in branches[0]]]
        for scope,branch in zip(scopes,branches):
            points = xyz(source)
            for identity in branch:points[ids.index(identity)] += [.10,-.06,.08]
            result = self.clean(source,coordinates=points.tolist(),movable_atom_ids=scope,frozen_ids=ids[:1])
            state = result['geometry_cleanup'];self.assertTrue(state['complete'],state)
            self.assertEqual(result['frozen_atom_ids'],ids[:1])
            for identity in state['optimization_scope']['fixed_atom_ids']:
                self.assertEqual(xyz(result)[ids.index(identity)].tolist(),points[ids.index(identity)].tolist())
        points = xyz(source);points[1] += [.3,0.,0.]
        result = self.clean(source,coordinates=points.tolist(),movable_atom_ids=scopes[1],frozen_ids=ids[:1])
        self.assertFalse(result['geometry_cleanup']['complete'])
        self.assertGreater(result['geometry_cleanup']['observations']['violated_fixed_pair_count'],0)

    def test_declared_shape_handedness_and_defined_cip_cannot_be_mirrored(self):
        source = create()
        for i,element in enumerate(['F','Cl','Br','I']):
            source = attach(source,i,dict(type='atom',element=element,charge=0),1.5)
        snapshot = copy.deepcopy(source)
        result = self.clean(source,coordinates=(xyz(source)*1.08).tolist())
        self.assertTrue(result['geometry_cleanup']['complete'],result['geometry_cleanup'])
        self.assertEqual(result['stereocenters'],source['stereocenters'])
        self.assertEqual(result['geometry_cleanup']['center_observations'][0]['protected_triples'],4)
        reflected = xyz(source);reflected[:,0] *= -1
        with self.assertRaisesRegex(ValueError,'手性'):self.clean(source,coordinates=reflected.tolist())
        self.assertEqual(source,snapshot)

    def test_covalent_ring_cannot_be_torn_to_fit_incompatible_declared_tetrahedron(self):
        from itertools import permutations
        source = core.chemical_request('from_smiles',smiles='C1CC1');ids = source['atom_ids'];p = xyz(source)
        neighbors = [edge['b']-1 if edge['a']==1 else edge['a']-1
                     for edge in source['bonds'] if 1 in [edge['a'],edge['b']]]
        template = np.array(CATALOG['tetrahedral']['directions']);chosen = None
        for order in permutations(neighbors):
            vectors = p[list(order)]-p[0]
            if all(np.linalg.det(vectors[list(t)])*np.linalg.det(template[list(t)])>0
                   for t in combinations(range(4),3)):
                chosen = order;break
        self.assertIsNotNone(chosen)
        center = dict(center_id=ids[0],geometry='tetrahedral',frame=np.eye(3).tolist(),
            slots=[dict(bond='1',length=1.5,occupant_id=ids[i]) for i in chosen])
        with self.assertRaisesRegex(ValueError,'闭环'):
            self.clean(source,geometry_centers=[center])

    def test_declared_reference_is_rotation_covariant_and_atom_order_independent(self):
        source = self.declared_cisplatin();rotated = copy.deepcopy(source)
        rotation,_ = np.linalg.qr(np.array([[2.,-1.,3.],[1.,4.,-2.],[3.,2.,1.]]))
        for atom,point in zip(rotated['atoms'],xyz(source)@rotation.T+[5.,-2.,7.]):
            for key,value in zip(('x','y','z'),point):atom[key] = float(value)
        rotated['geometry_centers'][0]['frame'] = (rotation@np.array(source['geometry_centers'][0]['frame'])).tolist()
        order = list(reversed(range(len(source['atom_ids']))))
        results = self.native_targets([dict(source=source),dict(source=rotated),dict(source=source,permutation=order)])
        def pairs(payload):
            model = DistanceIntervalObjective.from_payload(payload)
            return {frozenset([model.atom_ids[a],model.atom_ids[b]]):(lo,hi) for a,b,lo,hi in model.pairs}
        expected = pairs(results[0]['payload'])
        for r in results[1:]:
            actual = pairs(r['payload']);self.assertEqual(set(actual),set(expected))
            for pair in expected:np.testing.assert_allclose(actual[pair],expected[pair],atol=1e-11,rtol=0)
        self.assertEqual(results[2]['payload']['atom_ids'],[source['atom_ids'][i] for i in order])
        original = DistanceIntervalObjective.from_payload(results[0]['payload'])
        changed = DistanceIntervalObjective.from_payload(results[1]['payload'])
        points = xyz(source);points[1] += [.12,.08,.04]
        value,gradient = original.value_gradient(points)
        actual,rotated_gradient = changed.value_gradient(points@rotation.T+[5.,-2.,7.])
        self.assertAlmostEqual(value,actual,places=12)
        np.testing.assert_allclose(rotated_gradient,gradient@rotation.T,atol=2e-12)

    def test_coordination_hard_constraints_and_native_one_step_failure_are_truthful(self):
        source = self.declared_cisplatin();ids = source['atom_ids'];points = xyz(source)
        points[1] += [.15,.10,.07]
        rows = [dict(kind='B',atom_ids=ids[:2],target=2.05),
                dict(kind='A',atom_ids=[ids[1],ids[0],ids[4]],target=90.)]
        result = self.clean(source,coordinates=points.tolist(),internal_constraints=rows)
        state = result['geometry_cleanup']
        self.assertTrue(state['complete'],state)
        self.assertEqual(state['native_result']['solver'],'SciPy SLSQP')
        self.assertEqual(result['internal_constraints'],rows)
        self.assertTrue(state['constraints_satisfied'])
        rows[0]['target'] = 2.06
        result = self.clean(source,coordinates=points.tolist(),internal_constraints=rows)
        state = result['geometry_cleanup']
        self.assertFalse(state['complete']);self.assertTrue(state['constraints_satisfied'])
        self.assertGreater(state['center_observations'][0]['max_radial_error_angstrom'],1e-3)
        result = self.clean(source,coordinates=points.tolist(),max_steps=1,frozen_ids=ids[:1])
        state = result['geometry_cleanup']
        self.assertFalse(state['complete']);self.assertFalse(state['native_result']['solver_success'])
        self.assertEqual(state['native_result']['iterations'],1)
        self.assertEqual(xyz(result)[0].tolist(),points[0].tolist())
        self.assertFalse(state['optimized']);self.assertFalse(result['coordinate_provenance']['optimized'])
        with self.assertRaisesRegex(ValueError,'配位'):
            request(source,operation='model_optimize')

    def cleanup_job(self,source,**options):
        submitted = dict(operation='model_geometry_clean',molblock=source['molblock'],atom_ids=source['atom_ids'],
            coordinates=xyz(source).tolist(),geometry_centers=copy.deepcopy(source.get('geometry_centers',[])),
            coordinate_provenance=copy.deepcopy(source.get('coordinate_provenance')),
            preparation_state=source.get('preparation_state'),layout2d=source.get('layout2d'),
            internal_constraints=copy.deepcopy(source.get('internal_constraints',[])))
        submitted.update(options)
        result = core.chemical_request(**submitted)
        return result,submitted,geometry_cleanup_source(source)

    def test_geometry_reader_recomputes_actual_common_molecules_and_declared_centers(self):
        sources = [core.chemical_request('from_smiles',smiles=s) for s in
                   ['O','C[C@H](O)C(=O)O','F/C=C/Cl','[13cH]1ccccc1']]
        sources.append(self.declared_cisplatin())
        from tests.workbench.test_manual_builder import draw
        draft = draw(action='stroke',element='C',end_position=[0.,0.])
        draft = draw(draft,action='stroke',element='C',start_id=draft['atom_ids'][0],end_position=[1.7,0.])
        draft = draw(draft,action='stroke',element='O',start_id=draft['atom_ids'][1],end_position=[3.4,1.2])
        sources.append(draft)
        for source in sources:
            with self.subTest(formula=source['properties']['formula']):
                result,submitted,snapshot = self.cleanup_job(source,coordinates=(xyz(source)*1.12).tolist())
                checked = validate_geometry_cleanup_result(result,submitted,snapshot)
                self.assertTrue(checked['complete'],result['geometry_cleanup'])
                self.assertTrue(checked['coordinates_changed'])
                self.assertLess(checked['cost_after'],checked['cost_before'])
                self.assertNotIn('coordinate_provenance',snapshot)
                self.assertEqual(set(snapshot['atoms'][0]),{'element'})

    def test_explicit_generation_review_keeps_mandatory_distance_and_native_prior_distinct(self):
        from czy_workbench.molecular_geometry import coordinate_value
        for name,smiles,torsion in [('water','O',None),('butane+179','CCCC',179.),
                ('butane-179','CCCC',-179.),('butane180','CCCC',180.),
                ('isotope_chiral','[13CH3][C@H](O)C(=O)O',None)]:
            with self.subTest(name=name):
                source=core.chemical_request('from_smiles',smiles=smiles)
                ids=source['atom_ids'];points=xyz(source).tolist()
                rows=([dict(kind='D',atom_ids=ids[:4],target=torsion)] if torsion is not None else
                    [dict(kind='B',atom_ids=ids[:2],target=coordinate_value(points,'B',[0,1]))])
                if name=='water':rows.append(dict(kind='A',atom_ids=[ids[1],ids[0],ids[2]],
                    target=coordinate_value(points,'A',[1,0,2])))
                reference=request(source,operation='model_embed',seed=42)
                result,submitted,snapshot=self.cleanup_job(reference,internal_constraints=rows)
                before=copy.deepcopy(result)
                review=generation_constraint_review(result,submitted,snapshot)
                self.assertTrue(review['eligible'],dict(review=review,result=result['geometry_cleanup']))
                self.assertEqual(result,before)
                self.assertEqual(review['unresolved_pair_violation_count'],0)
                if name=='isotope_chiral':
                    self.assertFalse(review['cleanup_complete'])
                    self.assertEqual(review['cleanup_status'],'partial_targets')
                    self.assertEqual(len(review['explicit_distance_prior_conflicts']),1)
                    conflict=review['explicit_distance_prior_conflicts'][0]
                    self.assertEqual(conflict['atom_ids'],ids[:2])
                    self.assertGreater(conflict['target_angstrom'],conflict['upper_angstrom'])
                    forged=copy.deepcopy(result);forged['geometry_cleanup']['complete']=True
                    with self.assertRaises(ValueError):generation_constraint_review(forged,submitted,snapshot)
                else:self.assertTrue(review['cleanup_complete'])

    def test_generation_review_cannot_hide_unrelated_prior_or_native_failures(self):
        source=core.chemical_request('from_smiles',smiles='O');ids=source['atom_ids']
        row=dict(kind='A',atom_ids=[ids[1],ids[0],ids[2]],target=90.)
        result,submitted,snapshot=self.cleanup_job(source,internal_constraints=[row])
        review=generation_constraint_review(result,submitted,snapshot)
        self.assertFalse(review['eligible']);self.assertFalse(review['cleanup_complete'])
        self.assertGreater(review['unresolved_pair_violation_count'],0)
        source=core.chemical_request('from_smiles',smiles='CCCC');ids=source['atom_ids']
        reference=request(source,operation='model_embed',seed=42)
        result,submitted,snapshot=self.cleanup_job(reference,
            internal_constraints=[dict(kind='D',atom_ids=ids[:4],target=179.)],max_steps=1)
        review=generation_constraint_review(result,submitted,snapshot)
        self.assertEqual(result['geometry_cleanup']['native_result']['iterations'],1)
        self.assertFalse(review['eligible']);self.assertFalse(result['geometry_cleanup']['native_result']['converged'])

    def test_geometry_reader_preserves_real_failure_partial_and_noop_semantics(self):
        source = core.chemical_request('from_smiles',smiles='O');ids = source['atom_ids']
        result,submitted,snapshot = self.cleanup_job(source,coordinates=(xyz(source)*1.5).tolist(),max_steps=1)
        checked = validate_geometry_cleanup_result(result,submitted,snapshot)
        self.assertFalse(checked['complete']);self.assertFalse(checked['numerically_converged'])
        self.assertEqual(result['geometry_cleanup']['native_result']['iterations'],1)
        result,submitted,snapshot = self.cleanup_job(source,coordinates=[[0.,0.,0.],[2.,0.,0.],[0.,.5,0.]],
            movable_atom_ids=ids[2:],frozen_ids=ids[:1])
        checked = validate_geometry_cleanup_result(result,submitted,snapshot)
        self.assertFalse(checked['complete'])
        self.assertGreater(checked['observations']['violated_fixed_pair_count'],0)
        clean,_,_ = self.cleanup_job(self.declared_cisplatin())
        clean['geometry_centers'][0]['frame'] = [[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]]
        result,submitted,snapshot = self.cleanup_job(clean)
        checked = validate_geometry_cleanup_result(result,submitted,snapshot)
        self.assertTrue(checked['complete']);self.assertFalse(checked['coordinates_changed'])
        self.assertEqual(result['coordinate_provenance'],submitted['coordinate_provenance'])

    def test_geometry_reader_refuses_scope_model_atomic_state_and_solver_tampering(self):
        source = self.declared_cisplatin();points = xyz(source);points[1] += [.15,.10,.07]
        result,submitted,snapshot = self.cleanup_job(source,coordinates=points.tolist(),frozen_ids=source['atom_ids'][:1])
        validate_geometry_cleanup_result(result,submitted,snapshot)
        changes = [lambda r:r['atoms'][0].__setitem__('x',r['atoms'][0]['x']+1e-12),
            lambda r:r['atoms'][1].update(element='O'),lambda r:r['isotope_numbers'].__setitem__(0,0),
            lambda r:r['formal_charges'].__setitem__(0,0),lambda r:r['atom_properties'][0].update(no_implicit=False),
            lambda r:r['implicit_hydrogens_by_atom'].__setitem__(0,1),
            lambda r:r['bonds'][0].update(kind='covalent'),lambda r:r['atom_ids'].reverse(),
            lambda r:r['geometry_cleanup'].update(physical_potential=True),
            lambda r:r['geometry_cleanup'].update(complete=False),lambda r:r['geometry_cleanup'].update(cost_after=1.),
            lambda r:r['geometry_cleanup']['optimization_scope'].update(fixed_atom_ids=[]),
            lambda r:r['geometry_cleanup']['native_result'].update(iterations=501),
            lambda r:r['geometry_cleanup']['native_result'].update(solver_success=False),
            lambda r:r['geometry_cleanup']['native_result'].update(function_evaluations=0),
            lambda r:r['geometry_cleanup']['native_result'].update(energy_unit='kcal/mol'),
            lambda r:r['geometry_cleanup']['native_result'].update(max_projected_gradient=1.),
            lambda r:r['coordinate_provenance'].update(optimized=True),
            lambda r:r['coordinate_provenance']['source_coordinates_angstrom'][1].__setitem__(0,0.),
            lambda r:r['coordinate_provenance']['geometry_targets'].update(pairs_json='[]'),
            lambda r:r['coordinate_provenance']['geometry_targets']['shape_terms'][0]['lengths_angstrom'].__setitem__(0,2.5),
            lambda r:r['geometry_centers'][0]['frame'][0].__setitem__(0,-1.)]
        for change in changes:
            bad = copy.deepcopy(result);change(bad)
            with self.subTest(change=change),self.assertRaises(ValueError):
                validate_geometry_cleanup_result(bad,submitted,snapshot)

    def test_geometry_reader_checks_actual_defined_handedness_beyond_reported_labels(self):
        source = core.chemical_request('from_smiles',smiles='C[C@H](O)C(=O)O')
        result,submitted,snapshot = self.cleanup_job(source,coordinates=(xyz(source)*1.12).tolist())
        validate_geometry_cleanup_result(result,submitted,snapshot)
        mirror = copy.deepcopy(result)
        for atom in mirror['atoms']:atom['x'] *= -1
        with self.assertRaises(ValueError):validate_geometry_cleanup_result(mirror,submitted,snapshot)

    def test_geometry_reader_uses_existing_finished_record_digest_and_one_byte_snapshot(self):
        source = core.chemical_request('from_smiles',smiles='O')
        result,submitted,snapshot = self.cleanup_job(source,coordinates=(xyz(source)*1.2).tolist())
        with tempfile.TemporaryDirectory() as temporary:
            record = core.new_run(temporary,'molecular_geometry_clean',sys.executable,[],
                generated={'molecule_request.json':json.dumps(submitted)})
            record['expected_outputs']=[dict(path='molecule_result.json',format='json')]
            target = Path(record['directory'])/'molecule_result.json'
            target.write_text(json.dumps(result,allow_nan=False))
            finished = core.finish_record(record,0)
            parsed,checked = read_geometry_cleanup_result(target,finished,submitted,snapshot)
            self.assertTrue(checked['complete']);self.assertEqual(parsed,result)
            original = target.read_bytes();digest = core.sha256(target)
            target.write_text(json.dumps(dict(result,geometry_cleanup={})))
            with self.assertRaisesRegex(ValueError,'发生变化'):
                read_geometry_cleanup_result(target,finished,submitted,snapshot)
            target.write_bytes(original)
            real_read = Path.read_bytes;calls = []
            def replace_after_read(path):
                data = real_read(path)
                if path==target:
                    calls.append(path);path.write_text('{}')
                return data
            with patch.object(Path,'read_bytes',replace_after_read):
                parsed,checked = read_geometry_cleanup_result(target,finished,submitted,snapshot)
            self.assertEqual(calls,[target]);self.assertEqual(parsed,result)
            self.assertEqual(checked['result_sha256'],digest)
            self.assertNotEqual(core.sha256(target),digest)


    def test_versioned_hbond_reference_and_reader_reject_rehashed_model_changes(self):
        record=self.run_native(r'''
import copy,json
from unittest.mock import patch
from ase.data.s22 import create_s22_system
from rdkit import Chem,DistanceGeometry
from rdkit.Chem import AllChem,rdDetermineBonds,rdDistGeom
from czy_workbench.molecular_backend import (execute,_molecule,_geometry_distance_targets,
    GEOMETRY_REFERENCE_NATIVE,GEOMETRY_REFERENCE_COMPLETE_ROLES)
from czy_workbench.molecular_geometry import (DistanceIntervalObjective,geometry_cleanup_source,
    validate_geometry_cleanup_result)
atoms=create_s22_system('Water_dimer')
mol=Chem.MolFromXYZBlock(str(len(atoms))+'\nS22 geometry\n'+'\n'.join(
    element+' '+' '.join(str(v) for v in point)
    for element,point in zip(atoms.get_chemical_symbols(),atoms.get_positions())))
rdDetermineBonds.DetermineBonds(mol,charge=0,allowChargedFragments=True,embedChiral=False)
ids=['public-water-'+str(i) for i in range(mol.GetNumAtoms())]
source=execute(dict(operation='model_info',molblock=Chem.MolToMolBlock(mol),atom_ids=ids,
    coordinates=atoms.get_positions().tolist()))
request=dict(operation='model_geometry_clean',molblock=source['molblock'],atom_ids=ids,
    coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],max_steps=500)
legacy=_geometry_distance_targets(_molecule(request),request)
explicit=dict(request,geometry_reference_policy=GEOMETRY_REFERENCE_NATIVE)
declared=_geometry_distance_targets(_molecule(explicit),explicit)
assert 'geometry_reference_policy' not in legacy['reference']
assert DistanceIntervalObjective.from_payload(legacy).pairs==DistanceIntervalObjective.from_payload(declared).pairs
assert declared['reference']['geometry_reference_policy']==GEOMETRY_REFERENCE_NATIVE
request['geometry_reference_policy']=GEOMETRY_REFERENCE_COMPLETE_ROLES
snapshot=copy.deepcopy(request);result=execute(request)
proof=validate_geometry_cleanup_result(result,request,geometry_cleanup_source(source))
assert request==snapshot and not result['geometry_cleanup']['physical_potential'] and not result['geometry_cleanup']['optimized']
key='geometry_targets';container=result['coordinate_provenance'] if proof['coordinates_changed'] else result
payload=container[key]
assert payload['reference']['parameters']['doTriangleSmoothing'] is False
assert payload['reference']['geometry_reference_policy']==GEOMETRY_REFERENCE_COMPLETE_ROLES
assert payload['reference']['native_hbond_roles']['corrections']
rejected=[]
def changed_pair(value):
    rows=json.loads(value['pairs_json']);rows[0][2]*=.9
    return DistanceIntervalObjective(value['atom_ids'],rows,shape_terms=value['shape_terms']).to_payload(value['reference'])
def changed_provenance(value):
    value['reference']['native_hbond_roles']['corrections'][0]['corrected_lower_angstrom']=1.7
    value['content_sha256']=DistanceIntervalObjective._content_digest(value)
    return value
for name,change in [('different_reference_pairs',changed_pair),('different_native_role_record',changed_provenance)]:
    altered=copy.deepcopy(result);owner=altered['coordinate_provenance'] if proof['coordinates_changed'] else altered
    owner[key]=change(owner[key]);altered['geometry_cleanup']['reference_pairs_sha256']=owner[key]['pairs_sha256']
    altered['geometry_cleanup']['reference_content_sha256']=owner[key]['content_sha256']
    with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('Reader must not embed')):
        try:validate_geometry_cleanup_result(altered,request,geometry_cleanup_source(source))
        except ValueError as exc:
            assert '原生重建不一致' in str(exc),(name,str(exc));rejected.append(name)
        else:raise AssertionError(name+' accepted with recomputed payload/metadata digests')
native=rdDistGeom.GetMoleculeBoundsMatrix
for name in ('unknown_upper','unknown_lower'):
    calls=[]
    def changed(molecule,**kwargs):
        matrix=native(molecule,**kwargs);calls.append(kwargs)
        if len(calls)==2:
            if name=='unknown_upper':matrix[1,4]+=.125
            else:matrix[4,1]=1.7
        return matrix
    with patch.object(rdDistGeom,'GetMoleculeBoundsMatrix',side_effect=changed),patch.object(
            DistanceGeometry,'DoTriangleSmoothing',side_effect=AssertionError('Invalid reference must stop before smoothing')):
        try:_geometry_distance_targets(_molecule(request),request)
        except ValueError as exc:assert '未核验差异' in str(exc);rejected.append(name)
        else:raise AssertionError(name+' was silently repaired')
    assert len(calls)==2
branches=[]
for smiles,original_lower in [('OCCO',1.925),('OCCCO',2.3375),('OCCCCO',2.75)]:
    molecule=Chem.AddHs(Chem.MolFromSmiles(smiles));molecule.AddConformer(Chem.Conformer(molecule.GetNumAtoms()))
    identities=[smiles+'-'+str(i) for i in range(molecule.GetNumAtoms())]
    terminal_oxygen=max(atom.GetIdx() for atom in molecule.GetAtoms() if atom.GetAtomicNum()==8)
    hydrogen=next(atom.GetIdx() for atom in molecule.GetAtomWithIdx(terminal_oxygen).GetNeighbors() if atom.GetAtomicNum()==1)
    submitted=dict(molblock=Chem.MolToMolBlock(molecule),atom_ids=identities,
        geometry_reference_policy=GEOMETRY_REFERENCE_COMPLETE_ROLES)
    parsed=_molecule(submitted);snapshot=parsed.ToBinary();request_snapshot=copy.deepcopy(submitted)
    raw=native(Chem.Mol(parsed),set15bounds=True,scaleVDW=False,doTriangleSmoothing=False,
        useMacrocycle14config=False,forceTransAmides=False)
    assert abs(raw[hydrogen,0]-original_lower)<1e-12
    target=_geometry_distance_targets(parsed,submitted);record=target['reference']['native_hbond_roles']
    corrections=[row for row in record['corrections'] if set(row['atom_ids'])=={identities[0],identities[hydrogen]}]
    if smiles=='OCCO':
        assert not corrections  # The native 1-5 branch precedes H-bond roles.
    else:
        assert len(corrections)==1
        assert abs(corrections[0]['original_lower_angstrom']-original_lower)<1e-12
        assert corrections[0]['corrected_lower_angstrom']==1.8
    assert parsed.ToBinary()==snapshot and submitted==request_snapshot
    branches.append(smiles)
print(json.dumps(dict(rejected=rejected,legacy_pairs_unchanged=True,connected_role_branches=branches,
    new_policy=payload['reference']['geometry_reference_policy'])))
''',None)
        self.assertEqual(len(record['rejected']),4)
        self.assertTrue(record['legacy_pairs_unchanged'])
        self.assertEqual(record['connected_role_branches'],['OCCO','OCCCO','OCCCCO'])

    def test_generation_binds_reference_policy_to_source_stage_and_preflight(self):
        record=self.run_native('''
import copy,json
from unittest.mock import patch
from rdkit import Chem
from rdkit.Chem import AllChem,rdDistGeom
from czy_workbench.molecular_backend import (execute,validate_generation_result,
    GENERATION_POLICY_JOINT,GEOMETRY_REFERENCE_NATIVE,GEOMETRY_REFERENCE_COMPLETE_ROLES)
from czy_workbench.molecular_geometry import geometry_cleanup_source
mol=Chem.MolFromSmiles('O.O');mol.AddConformer(Chem.Conformer(2))
source=execute(dict(operation='model_info',molblock=Chem.MolToMolBlock(mol),atom_ids=['O0','O1'],
    coordinates=[[0.,0.,0.],[3.,0.,0.]]))
request=dict(operation='model_embed',molblock=source['molblock'],atom_ids=source['atom_ids'],
    no_implicit_hydrogens=[row['no_implicit'] for row in source['atom_properties']],
    coordinates=[[a[k] for k in ('x','y','z')] for a in source['atoms']],seed=42,max_steps=500,
    generation_policy=GENERATION_POLICY_JOINT,geometry_reference_policy=GEOMETRY_REFERENCE_COMPLETE_ROLES,
    internal_constraints=[dict(kind='B',atom_ids=source['atom_ids'],target=3.)])
with patch.object(AllChem,'EmbedMolecule',wraps=AllChem.EmbedMolecule) as native:
    result=execute(request)
    assert native.call_count==1
proof=validate_generation_result(result,request,geometry_cleanup_source(source))
assert proof['complete'] and proof['constraints_satisfied']
assert result['coordinate_provenance']['source_molecule']['geometry_reference_policy']==GEOMETRY_REFERENCE_COMPLETE_ROLES
assert result['coordinate_provenance']['source_molecule']['no_implicit_hydrogens']==request['no_implicit_hydrogens']
target=result['coordinate_provenance']['refinement_provenance']['geometry_targets']
assert target['reference']['geometry_reference_policy']==GEOMETRY_REFERENCE_COMPLETE_ROLES
assert target['reference']['no_implicit_hydrogens']==[row['no_implicit'] for row in result['atom_properties']]
assert target['reference']['native_hbond_roles']['corrections']
assert result['geometry_cleanup']['status']=='partial_targets' and not result['geometry_cleanup']['complete']
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('Invalid policy must not embed')) as native,patch.object(
        rdDistGeom,'GetMoleculeBoundsMatrix',side_effect=AssertionError('Invalid policy must not query references')) as bounds:
    for policy in (None,True,{},'unknown'):
        for operation in ('model_embed','model_geometry_clean'):
            try:execute(dict(request,operation=operation,geometry_reference_policy=policy))
            except ValueError as exc:assert '参考规则' in str(exc)
            else:raise AssertionError('invalid policy accepted')
    assert native.call_count==bounds.call_count==0
altered=copy.deepcopy(result);altered['coordinate_provenance']['source_molecule'].pop('geometry_reference_policy')
try:validate_generation_result(altered,request,geometry_cleanup_source(source))
except ValueError:pass
else:raise AssertionError('generation source lost its declared reference policy')
print(json.dumps(dict(complete=proof['complete'],embedding_calls=1,invalid_policy_refusals=8,
    original_cleanup_status=result['geometry_cleanup']['status'],source_policy_retained=True)))
''',None)
        self.assertTrue(record['complete'] and record['source_policy_retained'])
        self.assertEqual(record['invalid_policy_refusals'],8)
        self.assertEqual(record['original_cleanup_status'],'partial_targets')

    def test_no_implicit_hydrogen_state_rejects_malformed_or_unbound_flags(self):
        record=self.run_native('''
import copy,json
from unittest.mock import patch
from rdkit import Chem
from rdkit.Chem import AllChem,rdDistGeom
from czy_workbench.molecular_backend import execute,GEOMETRY_REFERENCE_COMPLETE_ROLES
from czy_workbench.molecular_geometry import (geometry_cleanup_source,validate_geometry_cleanup_result,DistanceIntervalObjective)
mol=Chem.MolFromSmiles('[F-]');mol.GetAtomWithIdx(0).SetNoImplicit(True)
mol.AddConformer(Chem.Conformer(1))
request=dict(operation='model_geometry_clean',molblock=Chem.MolToMolBlock(mol),atom_ids=['fluoride'],
    coordinates=[[0.,0.,0.]],no_implicit_hydrogens=[True],geometry_reference_policy=GEOMETRY_REFERENCE_COMPLETE_ROLES)
source=execute(dict(request,operation='model_info'));result=execute(request)
assert source['atom_properties'][0]['no_implicit'] is True
validate_geometry_cleanup_result(result,request,geometry_cleanup_source(source))
refusals=0
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('invalid flags must not embed')) as embed,patch.object(
        rdDistGeom,'GetMoleculeBoundsMatrix',side_effect=AssertionError('invalid flags must not query native bounds')) as native:
    for flags in (None,{},[],[True,False],[1],['true'],[None]):
        for operation in ('model_info','model_geometry_clean','model_embed'):
            try:execute(dict(request,operation=operation,no_implicit_hydrogens=flags))
            except ValueError as exc:assert '补氢标记' in str(exc);refusals+=1
            else:raise AssertionError('malformed source flags accepted')
    assert embed.call_count==native.call_count==0
for mode in ('missing','different'):
    altered=copy.deepcopy(result);reference=altered['geometry_targets']['reference']
    if mode=='missing':reference.pop('no_implicit_hydrogens')
    else:reference['no_implicit_hydrogens']=[False]
    altered['geometry_targets']['content_sha256']=DistanceIntervalObjective._content_digest(altered['geometry_targets'])
    altered['geometry_cleanup']['reference_content_sha256']=altered['geometry_targets']['content_sha256']
    try:validate_geometry_cleanup_result(altered,request,geometry_cleanup_source(source))
    except ValueError as exc:assert '补氢标记' in str(exc)
    else:raise AssertionError('unbound source flags accepted')
print(json.dumps(dict(malformed_refusals=refusals,unbound_refusals=2,source_state_preserved=True)))
''',None)
        self.assertEqual(record['malformed_refusals'],21)
        self.assertEqual(record['unbound_refusals'],2)
        self.assertTrue(record['source_state_preserved'])


    def test_declared_internal_reference_keeps_default_discrepancies_and_strict_source_rules(self):
        record=self.run_native(r'''
import copy,json,math
from unittest.mock import patch
from rdkit import Chem
from rdkit.Chem import AllChem
from czy_workbench.molecular_backend import execute,GEOMETRY_REFERENCE_DECLARED_INTERNAL,GEOMETRY_REFERENCE_COMPLETE_ROLES
from czy_workbench.molecular_geometry import (geometry_cleanup_source,validate_geometry_cleanup_result,
    DistanceIntervalObjective)
mol=Chem.AddHs(Chem.MolFromSmiles('O'));mol.AddConformer(Chem.Conformer(3));angle=math.radians(109.47)
points=[[0.,0.,0.],[.99,0.,0.],[.99*math.cos(angle),.99*math.sin(angle),0.]]
source=execute(dict(operation='model_info',molblock=Chem.MolToMolBlock(mol),atom_ids=['O','H1','H2'],coordinates=points))
request=dict(operation='model_geometry_clean',molblock=source['molblock'],atom_ids=source['atom_ids'],coordinates=points,
    no_implicit_hydrogens=[row['no_implicit']for row in source['atom_properties']],max_steps=500,
    geometry_reference_policy=GEOMETRY_REFERENCE_DECLARED_INTERNAL,
    internal_constraints=[dict(kind='A',atom_ids=['H1','O','H2'],target=90.)])
snapshot=copy.deepcopy(request)
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('Cleanup must not embed')):
    result=execute(request)
    with patch('czy_workbench.molecular_constraints.minimize_equalities',side_effect=AssertionError('Reader must not optimize')):
        proof=validate_geometry_cleanup_result(result,request,geometry_cleanup_source(source))
assert proof['complete']and proof['constraints_satisfied']and request==snapshot
assert result['geometry_cleanup']['default_reference_observations']['before']['targets_satisfied']
assert result['geometry_cleanup']['default_reference_observations']['after']['violated_pair_count']==1
assert result['geometry_cleanup']['construction_separation']['satisfied']
assert not result['geometry_cleanup']['physical_potential']and not result['geometry_cleanup']['optimized']
container=result['coordinate_provenance']if proof['coordinates_changed']else result
payload=container['geometry_targets'];reference=payload['reference']
assert reference['geometry_reference_policy']==GEOMETRY_REFERENCE_DECLARED_INTERNAL
assert reference['declared_internal_coordinates']['base_reference_policy']==GEOMETRY_REFERENCE_COMPLETE_ROLES
assert reference['declared_internal_coordinates']['actual_coordinate_witness_required']
assert len(reference['declared_internal_coordinates']['changed_pairs'])==1
rejected=[]
for mode in ('rehashed_pair','default_observations','separation','rehashed_implication','old_policy_masquerade'):
    altered=copy.deepcopy(result);owner=altered['coordinate_provenance']if proof['coordinates_changed']else altered
    target=owner['geometry_targets'];submitted=request
    if mode=='rehashed_pair':
        rows=json.loads(target['pairs_json']);rows[0][2]-=1e-12
        target=DistanceIntervalObjective(target['atom_ids'],rows,shape_terms=target['shape_terms']).to_payload(target['reference']);owner['geometry_targets']=target
    elif mode=='default_observations':altered['geometry_cleanup']['default_reference_observations']['after']['violated_pair_count']=0
    elif mode=='separation':altered['geometry_cleanup']['construction_separation']['satisfied']=False
    elif mode=='rehashed_implication':target['reference']['declared_internal_coordinates']['implications'][0]['target']=89.
    else:
        target['reference']['geometry_reference_policy']=GEOMETRY_REFERENCE_COMPLETE_ROLES
        submitted=dict(request,geometry_reference_policy=GEOMETRY_REFERENCE_COMPLETE_ROLES)
    target['content_sha256']=DistanceIntervalObjective._content_digest(target)
    altered['geometry_cleanup'].update(reference_pairs_sha256=target['pairs_sha256'],reference_content_sha256=target['content_sha256'])
    with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('Tamper read must not embed')),patch(
            'czy_workbench.molecular_constraints.minimize_equalities',side_effect=AssertionError('Tamper read must not optimize')):
        try:validate_geometry_cleanup_result(altered,submitted,geometry_cleanup_source(source))
        except ValueError as exc:
            expected='偏差或原子间距'if mode in ('default_observations','separation')else '参考规则'if mode=='old_policy_masquerade'else '原生重建不一致'
            assert expected in str(exc),(mode,str(exc));rejected.append(mode)
        else:raise AssertionError(mode+' was adopted')
with patch('czy_workbench.molecular_constraints.minimize_equalities',side_effect=AssertionError('Collision proof must precede optimization')):
    try:execute(dict(request,internal_constraints=[dict(kind='A',atom_ids=['H1','O','H2'],target=.1)]))
    except ValueError as exc:assert '构建底线'in str(exc)
    else:raise AssertionError('near-coincident angle accepted')
print(json.dumps(dict(complete=True,default_violations=1,rejections=rejected,source_unchanged=True)))
''',None)
        self.assertTrue(record['complete']and record['source_unchanged'])
        self.assertEqual(record['default_violations'],1)
        self.assertEqual(len(record['rejections']),5)

    def test_declared_internal_generation_binds_source_stage_and_default_observations(self):
        record=self.run_native(r'''
import copy,json,math
from unittest.mock import patch
from rdkit import Chem
from rdkit.Chem import AllChem
from czy_workbench.molecular_backend import (execute,validate_generation_result,GENERATION_POLICY_JOINT,
    GEOMETRY_REFERENCE_DECLARED_INTERNAL)
from czy_workbench.molecular_geometry import geometry_cleanup_source
mol=Chem.AddHs(Chem.MolFromSmiles('O'));mol.AddConformer(Chem.Conformer(3))
points=[[0.,0.,0.],[.99,0.,0.],[-.33,.933,0.]]
source=execute(dict(operation='model_info',molblock=Chem.MolToMolBlock(mol),atom_ids=['O','H1','H2'],coordinates=points))
request=dict(operation='model_embed',molblock=source['molblock'],atom_ids=source['atom_ids'],coordinates=points,
    no_implicit_hydrogens=[row['no_implicit']for row in source['atom_properties']],seed=42,max_steps=500,
    generation_policy=GENERATION_POLICY_JOINT,geometry_reference_policy=GEOMETRY_REFERENCE_DECLARED_INTERNAL,
    internal_constraints=[dict(kind='A',atom_ids=['H1','O','H2'],target=90.)])
with patch.object(AllChem,'EmbedMolecule',wraps=AllChem.EmbedMolecule)as native:
    result=execute(request);assert native.call_count==1
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('Generation read must not embed')),patch(
        'czy_workbench.molecular_constraints.minimize_equalities',side_effect=AssertionError('Generation read must not optimize')):
    proof=validate_generation_result(result,request,geometry_cleanup_source(source))
assert proof['complete']and proof['constraints_satisfied']and proof['refinement_review']['cleanup_complete']
assert proof['refinement_review']['default_reference_observations']['violated_pair_count']==1
assert proof['refinement_review']['construction_separation']['satisfied']
assert result['coordinate_provenance']['source_molecule']['geometry_reference_policy']==GEOMETRY_REFERENCE_DECLARED_INTERNAL
assert result['coordinate_provenance']['source_molecule']['no_implicit_hydrogens']==request['no_implicit_hydrogens']
altered=copy.deepcopy(result)
altered['geometry_cleanup']['default_reference_observations']['after']['violated_pair_count']=0
altered['coordinate_provenance']['refinement_metadata']=copy.deepcopy(altered['geometry_cleanup'])
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('Forged read must not embed')),patch(
        'czy_workbench.molecular_constraints.minimize_equalities',side_effect=AssertionError('Forged read must not optimize')):
    try:validate_generation_result(altered,request,geometry_cleanup_source(source))
    except ValueError as exc:assert '偏差或原子间距'in str(exc)
    else:raise AssertionError('erased default discrepancy accepted')
print(json.dumps(dict(complete=True,embedding_calls=1,source_stage_bound=True,default_discrepancy_retained=True)))
''',None)
        self.assertTrue(record['complete']and record['source_stage_bound']and record['default_discrepancy_retained'])
        self.assertEqual(record['embedding_calls'],1)


    def test_declared_internal_cleanup_keeps_exact_separation_gate_beyond_interval_tolerance(self):
        record=self.run_native(r'''
import copy,json,math
from unittest.mock import patch
from rdkit import Chem
from czy_workbench.molecular_backend import execute,GEOMETRY_REFERENCE_DECLARED_INTERNAL
from czy_workbench.molecular_geometry import geometry_cleanup_source,validate_geometry_cleanup_result
distance=.15-1e-6;phi=2*math.asin(distance/math.sqrt(3.));angle=math.pi/3
points=[[math.sin(angle),0.,math.cos(angle)],[0.,0.,0.],[0.,0.,1.],
    [math.sin(angle)*math.cos(phi),math.sin(angle)*math.sin(phi),1.-math.cos(angle)]]
mol=Chem.MolFromSmiles('[He].[He].[He].[He]');mol.AddConformer(Chem.Conformer(4));ids=['a','b','c','d']
source=execute(dict(operation='model_info',molblock=Chem.MolToMolBlock(mol),atom_ids=ids,coordinates=points,
    no_implicit_hydrogens=[True]*4))
rows=[dict(kind='B',atom_ids=ids[i:i+2],target=1.)for i in range(3)]+[
    dict(kind='A',atom_ids=ids[:3],target=60.),dict(kind='A',atom_ids=ids[1:],target=60.),
    dict(kind='D',atom_ids=ids,target=math.degrees(phi))]
request=dict(operation='model_geometry_clean',molblock=source['molblock'],atom_ids=ids,coordinates=points,
    no_implicit_hydrogens=[True]*4,internal_constraints=rows,geometry_reference_policy=GEOMETRY_REFERENCE_DECLARED_INTERNAL)
with patch('czy_workbench.molecular_constraints.minimize_equalities',side_effect=AssertionError('Already satisfied declared intervals must not optimize')):
    result=execute(request)
    proof=validate_geometry_cleanup_result(result,request,geometry_cleanup_source(source))
assert proof['observations']['targets_satisfied']and proof['constraints_satisfied']
assert not proof['complete']and proof['status']=='invalid_geometry'
assert not proof['construction_separation']['satisfied']and proof['construction_separation']['minimum_pair_distance_angstrom']<.15
assert not result['geometry_cleanup']['solver_invoked']
altered=copy.deepcopy(result);altered['geometry_cleanup'].update(complete=True,status='already_satisfied')
altered['geometry_cleanup']['construction_separation'].update(satisfied=True,minimum_pair_distance_angstrom=.15)
try:validate_geometry_cleanup_result(altered,request,geometry_cleanup_source(source))
except ValueError as exc:assert '偏差或原子间距'in str(exc)
else:raise AssertionError('sub-floor coordinates became complete through interval tolerance')
print(json.dumps(dict(declared_intervals_satisfied=True,exact_floor_rejects=True,genuine_incomplete_read=True)))
''',None)
        self.assertTrue(all(record.values()))

    def test_declared_internal_fragment_generation_preserves_H_parents_and_QM_source(self):
        record=self.run_native(r'''
import json
from unittest.mock import patch
from rdkit import Chem
from rdkit.Chem import AllChem
from czy_workbench.molecular_backend import (execute,validate_generation_result,GENERATION_POLICY_JOINT,
    GEOMETRY_REFERENCE_DECLARED_INTERNAL)
from czy_workbench.molecular_geometry import geometry_cleanup_source
mol=Chem.MolFromSmiles('O.O');mol.AddConformer(Chem.Conformer(2));ids=['O0','O1'];points=[[0.,0.,0.],[3.,0.,0.]]
source=execute(dict(operation='model_info',molblock=Chem.MolToMolBlock(mol),atom_ids=ids,coordinates=points))
request=dict(operation='model_embed',molblock=source['molblock'],atom_ids=ids,coordinates=points,
    no_implicit_hydrogens=[row['no_implicit']for row in source['atom_properties']],protected_ids=['O0'],
    internal_constraints=[dict(kind='B',atom_ids=ids,target=3.)],seed=42,max_steps=500,
    generation_policy=GENERATION_POLICY_JOINT,geometry_reference_policy=GEOMETRY_REFERENCE_DECLARED_INTERNAL)
with patch.object(AllChem,'EmbedMolecule',wraps=AllChem.EmbedMolecule)as embedding:
    result=execute(request);assert embedding.call_count==1
with patch.object(AllChem,'EmbedMolecule',side_effect=AssertionError('Reader must not embed')):
    proof=validate_generation_result(result,request,geometry_cleanup_source(source))
assert proof['complete']and proof['constraints_satisfied']and proof['refinement_review']['cleanup_complete']
assert len(proof['added_hydrogen_atom_ids'])==4 and len(proof['added_qm_hydrogen_atom_ids'])==2
assert all(proof['added_hydrogen_parent_ids'][identity]=='O0'for identity in proof['added_qm_hydrogen_atom_ids'])
assert proof['refinement_review']['default_reference_observations']['violated_pair_count']>=1
assert result['coordinate_provenance']['source_molecule']['protected_ids']==['O0']
assert result['coordinate_provenance']['source_molecule']['no_implicit_hydrogens']==request['no_implicit_hydrogens']
target=result['coordinate_provenance']['refinement_provenance']['geometry_targets']
assert target['reference']['no_implicit_hydrogens']==[row['no_implicit']for row in result['atom_properties']]
print(json.dumps(dict(complete=True,parent_QM_preserved=True,expanded_state_preserved=True)))
''',None)
        self.assertTrue(all(record.values()))


class GeometrySites(unittest.TestCase):
    def aromatic(self, smiles='[13cH]1ccccc1', center_index=0):
        source=core.chemical_request('from_smiles',smiles=smiles)
        center=source['atom_ids'][center_index]
        roles=[]
        for edge in source['bonds']:
            if center_index+1 in {edge['a'],edge['b']}:roles.append(edge['order'])
        roles.sort(key=lambda role:role!='1.5')
        slots=read_connections(source,center,[dict(bond=role,length=1.5,occupant_id=None) for role in roles])
        geometry='trigonal_planar' if len(slots)==3 else 'bent'
        return source,request(source,action='bind',center_id=center,geometry=geometry,slots=slots)

    def test_real_aromatic_centers_read_bind_and_roundtrip_without_geometry_changes(self):
        for smiles,index in [('[13cH]1ccccc1',0),('c1cc[nH]c1',3),('n1ccccc1',0),('c1ccc2ccccc2c1',3)]:
            with self.subTest(smiles=smiles):
                source,result=self.aromatic(smiles,index)
                self.assert_preserved(source,result)
                for key in ['bonds','atom_ids','isotope_numbers','formal_charges','atom_properties']:
                    self.assertEqual(source[key],result[key])
                self.assertTrue(all(s['occupant_id'] for s in result['geometry_centers'][0]['slots']))
                reread=request(result,operation='model_info')
                self.assertEqual(result['geometry_centers'],reread['geometry_centers'])
                self.assertEqual(independent(source)['smiles'],independent(reread)['smiles'])
                # Aromatic neighbors match even if the stored endpoints are reversed.
                reversed_graph=copy.deepcopy(result)
                for edge in reversed_graph['bonds']:edge['a'],edge['b']=edge['b'],edge['a']
                self.assertEqual(result['geometry_centers'],normalize_centers(result['geometry_centers'],reversed_graph))

    def test_aromatic_single_site_substitution_and_refill_keep_the_real_ring(self):
        source,bound=self.aromatic();center=bound['geometry_centers'][0]
        hydrogen=center['slots'][2]['occupant_id'];snapshot=copy.deepcopy(bound)
        for protection in [dict(frozen_ids=[hydrogen]),dict(protected_ids=[hydrogen]),
                           dict(internal_constraints=[dict(kind='B',atom_ids=[center['center_id'],hydrogen],target=center['slots'][2]['length'])])]:
            with self.subTest(protection=protection),self.assertRaisesRegex(ValueError,'占用'):
                attach(bound,2,dict(type='fragment',name='methyl'),1.52,**protection)
        labeled=request(bound,operation='model_edit',action='isotope',isotope=2,selected_ids=[hydrogen])
        with self.assertRaisesRegex(ValueError,'占用'):attach(labeled,2,dict(type='fragment',name='methyl'),1.52)
        result=attach(bound,2,dict(type='fragment',name='methyl'),1.52,frozen_ids=bound['atom_ids'][:6])
        self.assert_preserved(bound,result);self.assertNotIn(hydrogen,result['atom_ids'])
        readback=independent_ring_readback(result,'C[13c]1ccccc1')
        self.assertEqual(readback['reference'],readback['actual']);self.assertEqual('C7H8',readback['formula'])
        self.assertEqual(6,sum(edge['kind']=='aromatic' for edge in result['bonds']))
        self.assertEqual(snapshot,bound)
        erased=request(bound,operation='model_draw',action='erase_atom',atom_id=hydrogen)
        self.assertIsNone(erased['geometry_centers'][0]['slots'][2]['occupant_id'])
        filled=request(erased,action='fill_hydrogens',center_id=center['center_id'],length=1.09)
        self.assert_preserved(erased,filled);self.assertEqual('C6H6',filled['properties']['formula'])
        self.assertTrue(all(s['occupant_id'] for s in filled['geometry_centers'][0]['slots']))
        self.assertEqual(6,sum(edge['kind']=='aromatic' for edge in filled['bonds']))

    def test_aromatic_occupancy_never_aliases_single_double_dative_or_zero(self):
        _,source=self.aromatic();snapshot=copy.deepcopy(source)
        center=source['geometry_centers'][0]
        for role in ['1','2','in','out']:
            slots=copy.deepcopy(center['slots']);slots[0]['bond']=role
            with self.subTest(role=role),self.assertRaisesRegex(ValueError,'连接类型或配位方向'):
                request(source,action='bind',center_id=center['center_id'],geometry=center['geometry'],slots=slots)
        self.assertEqual(snapshot,source)
        graph=copy.deepcopy(source)
        edge=next(e for e in graph['bonds'] if e['kind']=='aromatic' and 1 in {e['a'],e['b']})
        for kind,order in [('covalent','1.5'),('zero',None)]:
            edge.update(kind=kind,order=order)
            with self.subTest(kind=kind),self.assertRaisesRegex(ValueError,'连接类型'):
                normalize_centers(source['geometry_centers'],graph)

    def test_open_aromatic_sites_are_only_metadata_and_cannot_make_acyclic_aromatic_bonds(self):
        source=create(geometry='trigonal_planar',bonds=['1.5','1.5','1'])
        filled=request(source,action='fill_hydrogens',center_id=source['atom_ids'][0],length=1.09)
        self.assertEqual(2,len(filled['atoms']));self.assertEqual(1,len(filled['bonds']))
        self.assertEqual(['1.5','1.5'],[s['bond'] for s in filled['geometry_centers'][0]['slots'] if s['occupant_id'] is None])
        self.assertFalse(any(a['aromatic'] for a in filled['atom_properties']))
        self.assertEqual(filled['geometry_centers'],request(filled,operation='model_info')['geometry_centers'])
        for operation in ['model_embed','model_optimize','model_conformers','serialize']:
            with self.subTest(operation=operation),self.assertRaisesRegex(ValueError,'未连接'):
                request(filled,operation=operation)
        snapshot=copy.deepcopy(filled)
        with self.assertRaisesRegex(ValueError,'完整环内'):
            attach(filled,0,dict(type='atom',element='C',charge=0),1.4)
        self.assertEqual(snapshot,filled)

    def test_read_existing_connections_preserves_valid_rows_and_refuses_bad_assignments(self):
        _,source=self.aromatic();center=source['geometry_centers'][0]
        slots=copy.deepcopy(center['slots']);slots[0],slots[1]=slots[1],slots[0]
        slots[2]['occupant_id']=None
        result=read_connections(source,center['center_id'],slots)
        self.assertEqual([s['occupant_id'] for s in slots[:2]],[s['occupant_id'] for s in result[:2]])
        self.assertEqual(center['slots'][2]['occupant_id'],result[2]['occupant_id'])
        for s in result:
            expected=np.linalg.norm(xyz(source)[source['atom_ids'].index(s['occupant_id'])]-xyz(source)[0])
            self.assertLess(abs(s['length']-expected),1e-12)
        snapshot=copy.deepcopy(source)
        malformed=[]
        for change in [('occupant_id','foreign'),('occupant_id',[]),('bond',[]),('bond','2')]:
            rows=copy.deepcopy(center['slots']);rows[0][change[0]]=change[1];malformed.append(rows)
        duplicate=copy.deepcopy(center['slots']);duplicate[1]['occupant_id']=duplicate[0]['occupant_id'];malformed.append(duplicate)
        malformed.append([dict(bond='1',length=1.5,occupant_id=None)]*3)
        for rows in malformed:
            before=copy.deepcopy(rows)
            with self.subTest(rows=rows),self.assertRaises(ValueError):read_connections(source,center['center_id'],rows)
            self.assertEqual(before,rows)
        self.assertEqual(snapshot,source)
        platinum=cisplatin()
        rows=read_connections(platinum,platinum['atom_ids'][0],[dict(bond='in',length=2.,occupant_id=None) for _ in range(4)])
        self.assertTrue(all(row['occupant_id'] for row in rows))
        with self.assertRaisesRegex(ValueError,'连接类型不足'):
            read_connections(platinum,platinum['atom_ids'][0],[dict(bond='out',length=2.,occupant_id=None) for _ in range(4)])

    def test_bound_aromatic_cycle_cannot_be_torn_apart_by_rigid_site_reassignment(self):
        _,source=self.aromatic();center=source['geometry_centers'][0];snapshot=copy.deepcopy(source)
        occupants=[s['occupant_id'] for s in center['slots']];occupants[0],occupants[1]=occupants[1],occupants[0]
        with self.assertRaisesRegex(ValueError,'闭环或螯合'):
            request(source,action='reorient',center_id=center['center_id'],occupants=occupants)
        self.assertEqual(snapshot,source)

    def test_binding_and_clearing_sites_preserve_prior_optimized_geometry_provenance(self):
        source=core.chemical_request('from_smiles',smiles='c1ccccc1')
        source=request(source,operation='model_optimize',method='MMFF94',max_steps=1000)
        self.assertTrue(source['optimization']['converged'])
        source['coordinate_provenance']=dict(kind='forcefield_optimization',method='MMFF94',
            energy_after=source['optimization']['energy_after'],energy_unit='kcal/mol')
        slots=read_connections(source,source['atom_ids'][0],[dict(bond=b,length=1.5,occupant_id=None) for b in ['1.5','1.5','1']])
        bound=request(source,action='bind',center_id=source['atom_ids'][0],geometry='trigonal_planar',slots=slots)
        cleared=request(bound,action='clear',center_id=source['atom_ids'][0])
        for result in [bound,cleared]:
            self.assert_preserved(source,result)
            self.assertEqual(source['preparation_state'],result['preparation_state'])
            self.assertEqual(source['coordinate_provenance'],result['coordinate_provenance'])
            self.assertFalse(result['geometry_edit']['coordinates_changed'])

    def assert_preserved(self, old, new):
        for identity,point in zip(old['atom_ids'],xyz(old)):
            if identity in new['atom_ids']:
                self.assertEqual(point.tolist(),xyz(new)[new['atom_ids'].index(identity)].tolist())
                self.assertEqual(old['layout2d'][old['atom_ids'].index(identity)],new['layout2d'][new['atom_ids'].index(identity)])

    def complex(self):
        source=create('Pt','square_planar',['in']*4,charge=2)
        for site,ligand,length in [(0,'ammonia',2.05),(2,'ammonia',2.05),(1,'chloride',2.3),(3,'chloride',2.3)]:
            previous=source
            source=attach(source,site,dict(type='ligand',name=ligand),length)
            self.assert_preserved(previous,source)
        return source

    def test_catalogue_is_unit_radial_and_common_shapes_have_analytic_angles(self):
        self.assertEqual(21,len(CATALOG))
        for name,item in CATALOG.items():
            with self.subTest(geometry=name):
                vectors=np.array(item['directions'])
                self.assertLess(float(abs(np.linalg.norm(vectors,axis=1)-1).max()),1e-12)
                self.assertTrue(1<=len(vectors)<=10)
                self.assertTrue(all(np.linalg.norm(a-b)>.1 for a,b in combinations(vectors,2)))
        cases={'linear':[-1.], 'trigonal_planar':[-.5]*3,'tetrahedral':[-1/3]*6,
               'square_planar':[-1.]*2+[0.]*4,'octahedral':[-1.]*3+[0.]*12,
               'trigonal_bipyramidal':[-1.]+[-.5]*3+[0.]*6}
        for name,expected in cases.items():
            actual=sorted(float(np.dot(a,b)) for a,b in combinations(CATALOG[name]['directions'],2))
            np.testing.assert_allclose(actual,sorted(expected),rtol=0,atol=1e-12)

    def test_empty_sites_are_not_atoms_and_cannot_enter_scientific_execution(self):
        source=create()
        self.assertEqual(1,len(source['atoms']));self.assertEqual([],source['bonds'])
        self.assertEqual(4,len(port_descriptors(source)))
        self.assertEqual(4,source['geometry_edit']['open_sites'])
        for operation in ['model_embed','model_optimize','model_conformers','serialize']:
            with self.subTest(operation=operation),self.assertRaisesRegex(ValueError,'未连接'):
                request(source,operation=operation)

    def test_tetrahedral_hydrogen_fill_constructs_real_methane_and_optimizes(self):
        source=create()
        for site in range(4):
            old=source;source=attach(source,site,dict(type='atom',element='H',charge=0),1.09)
            self.assert_preserved(old,source)
        self.assertEqual('CH4',source['properties']['formula'])
        self.assertEqual(5,len(source['atoms']));self.assertEqual(0,source['properties']['radical_electrons'])
        self.assertEqual(0,source['properties']['implicit_hydrogens'])
        roots=[source['atom_ids'].index(s['occupant_id']) for s in source['geometry_centers'][0]['slots']]
        vectors=xyz(source)[roots]-xyz(source)[0]
        np.testing.assert_allclose(np.linalg.norm(vectors,axis=1),1.09,rtol=0,atol=1e-8)
        for a,b in combinations(vectors,2):self.assertAlmostEqual(-1/3,float(a@b)/(1.09**2),places=8)
        optimized=request(source,operation='model_optimize',method='MMFF94',max_steps=1000)
        self.assertTrue(optimized['optimization']['converged'])
        self.assertEqual(source['atom_ids'],optimized['atom_ids'])
        self.assertEqual(source['geometry_centers'],optimized['geometry_centers'])

    def test_single_transaction_hydrogen_fill_and_explicit_reorientation_lengths(self):
        source=create()
        center=source['geometry_centers'][0]['center_id']
        filled=request(source,action='fill_hydrogens',center_id=center,length=1.09)
        self.assertEqual('CH4',filled['properties']['formula'])
        self.assertEqual('fill_hydrogens',filled['geometry_edit']['action'])
        self.assertEqual(0,filled['geometry_edit']['open_sites'])
        np.testing.assert_allclose(np.linalg.norm(xyz(filled)[1:]-xyz(filled)[0],axis=1),1.09,rtol=0,atol=1e-8)
        source=self.complex();center=source['geometry_centers'][0]
        lengths=[2.1,2.4,2.1,2.4]
        changed=request(source,action='reorient',center_id=center['center_id'],
            occupants=[slot['occupant_id'] for slot in center['slots']],preserve_lengths=False,lengths=lengths)
        for slot,length in zip(changed['geometry_centers'][0]['slots'],lengths):
            self.assertAlmostEqual(length,math.dist(xyz(changed)[0],xyz(changed)[changed['atom_ids'].index(slot['occupant_id'])]),places=8)
        cleared=request(filled,action='clear',center_id=filled['geometry_centers'][0]['center_id'])
        self.assertEqual([],cleared['geometry_centers']);self.assert_preserved(filled,cleared)

    def test_existing_neighbors_cannot_be_silently_omitted_from_site_definitions(self):
        source=self.complex();center=source['geometry_centers'][0]
        malformed=copy.deepcopy(center['slots']);malformed[0]['occupant_id']=None
        with self.assertRaisesRegex(ValueError,'已有连接'):
            request(source,action='bind',center_id=center['center_id'],geometry=center['geometry'],slots=malformed)

    def test_sp_and_sp2_patterns_make_actual_triple_and_double_bonds(self):
        acetylene=create(geometry='linear',bonds=['3','1'])
        acetylene=attach(acetylene,1,dict(type='atom',element='H',charge=0),1.09)
        acetylene=attach(acetylene,0,dict(type='atom',element='C',charge=0,add_hydrogens=True),1.20)
        self.assertEqual('C2H2',acetylene['properties']['formula'])
        self.assertEqual(1,sum(b['order']=='3' for b in acetylene['bonds']))
        roots=[acetylene['atom_ids'].index(slot['occupant_id']) for slot in acetylene['geometry_centers'][0]['slots']]
        vectors=xyz(acetylene)[roots]-xyz(acetylene)[0]
        self.assertAlmostEqual(-1.,float(vectors[0]@vectors[1])/float(np.prod(np.linalg.norm(vectors,axis=1))),places=8)
        formaldehyde=create(geometry='trigonal_planar',bonds=['2','1','1'])
        for site in (1,2):formaldehyde=attach(formaldehyde,site,dict(type='atom',element='H',charge=0),1.09)
        formaldehyde=attach(formaldehyde,0,dict(type='atom',element='O',charge=0,add_hydrogens=True),1.22)
        self.assertEqual('CH2O',formaldehyde['properties']['formula'])
        self.assertEqual(1,sum(b['order']=='2' for b in formaldehyde['bonds']))
        self.assertEqual(0,formaldehyde['properties']['radical_electrons'])
        self.assertEqual(4,len(formaldehyde['atoms']))
        roots=[formaldehyde['atom_ids'].index(slot['occupant_id']) for slot in formaldehyde['geometry_centers'][0]['slots']]
        vectors=xyz(formaldehyde)[roots]-xyz(formaldehyde)[0];vectors/=np.linalg.norm(vectors,axis=1)[:,None]
        np.testing.assert_allclose(sorted(float(a@b) for a,b in combinations(vectors,2)),[-.5]*3,rtol=0,atol=1e-8)

    def test_cis_trans_reassignment_moves_real_ligands_and_preserves_their_internal_geometry(self):
        source=self.complex();center=source['geometry_centers'][0]
        roots=[source['atom_ids'].index(s['occupant_id']) for s in center['slots']]
        a,b=xyz(source)[roots[0]],xyz(source)[roots[2]]
        self.assertAlmostEqual(0.,float(a@b),places=8)
        occupants=[s['occupant_id'] for s in center['slots']]
        occupants[1],occupants[2]=occupants[2],occupants[1]
        trans=request(source,action='reorient',center_id=center['center_id'],occupants=occupants)
        self.assertEqual(source['atom_ids'],trans['atom_ids']);self.assertEqual(source['bonds'],trans['bonds'])
        root_a,root_b=[trans['atom_ids'].index(identity) for identity in (occupants[0],occupants[1])]
        self.assertAlmostEqual(-1.,float(xyz(trans)[root_a]@xyz(trans)[root_b])/(2.05**2),places=8)
        self.assertNotEqual(independent(source)['smiles'],independent(trans)['smiles'])
        for site in range(4):
            identity=center['slots'][site]['occupant_id'];root=source['atom_ids'].index(identity)
            neighbors=[b['b']-1 for b in source['bonds'] if b['a']-1==root and b['kind']=='covalent']
            group=[root]+neighbors
            for i,j in combinations(group,2):
                self.assertLess(abs(np.linalg.norm(xyz(source)[i]-xyz(source)[j])-np.linalg.norm(xyz(trans)[i]-xyz(trans)[j])),1e-8)
        np.testing.assert_array_equal(xyz(source)[0],xyz(trans)[0])

    def test_octrahedral_and_high_coordinate_sites_are_constructible_without_dummy_atoms(self):
        for geometry in CATALOG:
            with self.subTest(geometry=geometry):
                source=create('Fe',geometry,['in']*len(CATALOG[geometry]['directions']),charge=3)
                self.assertEqual(1,len(source['atoms']))
                self.assertEqual(len(CATALOG[geometry]['directions']),len(port_descriptors(source)))
        source=create('Fe','octahedral',['in']*6,charge=3)
        for site in range(6):source=attach(source,site,dict(type='ligand',name='chloride'),2.2)
        self.assertEqual(7,len(source['atoms']));self.assertEqual(6,len(source['bonds']))
        self.assertTrue(all(b['kind']=='dative' and b['b']==1 for b in source['bonds']))
        self.assertEqual(-3,source['properties']['formal_charge'])
        vectors=xyz(source)[1:]-xyz(source)[0]
        np.testing.assert_allclose(np.linalg.norm(vectors,axis=1),2.2,rtol=0,atol=1e-8)
        vectors/=2.2
        np.testing.assert_allclose(sorted(float(a@b) for a,b in combinations(vectors,2)),[-1.]*3+[0.]*12,rtol=0,atol=1e-8)

    def test_existing_ligand_uses_a_proper_rigid_transform_without_losing_stereo_or_isotopes(self):
        ligand=core.chemical_request('from_smiles',smiles='[15NH2][C@H](F)Cl')
        source=create('Pt','square_planar',['in']*4,charge=2,source=ligand,position=[10.,0.,0.])
        result=attach(source,0,dict(type='selected',atom_id=ligand['atom_ids'][0]),2.05,twist=37.)
        old=xyz(ligand);new=xyz(result)[:len(old)]
        np.testing.assert_allclose(np.linalg.norm(old[:,None]-old[None,:],axis=2),
                                   np.linalg.norm(new[:,None]-new[None,:],axis=2),atol=1e-8,rtol=0)
        self.assertEqual(ligand['stereocenters'],result['stereocenters'])
        self.assertEqual(15,result['isotope_numbers'][0])
        self.assertEqual(ligand['atom_ids'],result['atom_ids'][:len(old)])
        self.assertEqual([10.,0.,0.],xyz(result)[len(old)].tolist())
        with self.assertRaisesRegex(ValueError,'冻结'):
            attach(source,0,dict(type='selected',atom_id=ligand['atom_ids'][0]),2.05,frozen_ids=[ligand['atom_ids'][2]])

    def test_frozen_ligands_and_internal_constraints_cannot_be_discarded_to_change_isomer(self):
        source=self.complex();center=source['geometry_centers'][0];occupants=[s['occupant_id'] for s in center['slots']]
        occupants[1],occupants[2]=occupants[2],occupants[1]
        with self.assertRaisesRegex(ValueError,'冻结'):
            request(source,action='reorient',center_id=center['center_id'],occupants=occupants,frozen_ids=[occupants[1]])
        a,b=source['geometry_centers'][0]['slots'][0]['occupant_id'],source['geometry_centers'][0]['slots'][2]['occupant_id']
        row=dict(kind='B',atom_ids=[a,b],target=math.sqrt(2)*2.05)
        with self.assertRaisesRegex(ValueError,'约束'):
            request(source,action='reorient',center_id=center['center_id'],occupants=occupants,internal_constraints=[row])

    def test_protected_hydrogen_replacement_and_existing_ligand_occupancy_are_explicit(self):
        source=create()
        for site in range(4):source=attach(source,site,dict(type='atom',element='H',charge=0),1.09)
        hydrogen=source['geometry_centers'][0]['slots'][0]['occupant_id']
        for field in ['frozen_ids','protected_ids']:
            with self.subTest(field=field),self.assertRaisesRegex(ValueError,'占用'):
                attach(source,0,dict(type='fragment',name='hydroxyl'),1.43,**{field:[hydrogen]})
        result=attach(source,0,dict(type='fragment',name='hydroxyl'),1.43)
        self.assertEqual('CH4O',result['properties']['formula'])
        self.assertNotIn(hydrogen,result['atom_ids']);self.assert_preserved(source,result)
        with self.assertRaisesRegex(ValueError,'占用'):
            attach(result,0,dict(type='fragment',name='methyl'),1.52)

    def test_definitions_bind_to_real_connections_and_archive_without_coordinate_changes(self):
        source=cisplatin();roots=[source['atom_ids'][i] for i in (1,3,2,4)]
        result=request(source,action='bind',center_id=source['atom_ids'][0],geometry='square_planar',
                       slots=[dict(bond='in',length=2.1,occupant_id=identity) for identity in roots])
        self.assert_preserved(source,result)
        reread=request(result,operation='model_info')
        self.assertEqual(result['geometry_centers'],reread['geometry_centers'])
        self.assertEqual(result['bonds'],reread['bonds'])
        self.assertEqual(result['atom_ids'],reread['atom_ids'])
        malformed=copy.deepcopy(result);malformed['geometry_centers'][0]['frame'][0][0]=-1.
        with self.assertRaises(ValueError):request(malformed,operation='model_info')
        malformed=copy.deepcopy(result);malformed['geometry_centers'][0]['slots'][0]['bond']='out'
        with self.assertRaisesRegex(ValueError,'方向'):
            request(malformed,operation='model_info')

    def test_incompatible_orders_singular_frames_and_occupied_or_unknown_sites_refuse(self):
        source=create();snapshot=copy.deepcopy(source)
        for options in [dict(site=8),dict(site=True),dict(length=float('nan')),dict(twist=300.)]:
            values=dict(site=0,attachment=dict(type='atom',element='H',charge=0),length=1.09);values.update(options)
            with self.subTest(options=options),self.assertRaises(ValueError):
                request(source,action='attach',center_id=source['atom_ids'][0],**values)
            self.assertEqual(snapshot,source)
        reflected=[[-1.,0.,0.],[0.,1.,0.],[0.,0.,1.]]
        with self.assertRaises(ValueError):
            request(source,action='bind',center_id=source['atom_ids'][0],geometry='tetrahedral',frame=reflected,
                    slots=source['geometry_centers'][0]['slots'])


if __name__=='__main__':unittest.main()
