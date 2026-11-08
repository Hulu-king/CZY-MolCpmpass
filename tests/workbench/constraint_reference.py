"""Independent molecular force and numerical curvature references.

These test oracles do not call the production constraint Jacobian or optimizer.
They do not certify minimum character, model accuracy, or Hessian convergence.
"""
import numpy as np


def water_internal_coordinate_derivatives(coordinates_angstrom):
    """Independent analytic values, Jacobian and Hessians for OH1, OH2, HOH.

    Atom order is O,H1,H2; all nine Cartesian components are retained.
    Lengths use angstrom and the angle uses radians. Differentiation is
    with respect to angstrom coordinates. This is geometric curvature,
    without an electronic Hessian, frozen coordinates or mode removal.
    """
    xyz = np.asarray(coordinates_angstrom, dtype=float)
    if xyz.shape != (3, 3) or not np.isfinite(xyz).all():
        raise ValueError('Water derivatives require finite O,H1,H2 coordinates')
    a, b = xyz[1:] - xyz[0]
    ra, rb = np.linalg.norm(a), np.linalg.norm(b)
    if not np.isfinite([ra, rb]).all() or min(ra, rb) <= 0:
        raise ValueError('Water derivatives require nonzero finite OH bonds')
    u, v = a / ra, b / rb
    cosine = float(np.clip(u @ v, -1., 1.))
    sine = np.linalg.norm(np.cross(u, v))
    if sine <= 1e-12:
        raise ValueError('Water angle curvature is undefined at collinear geometry')
    identity, zero = np.eye(3), np.zeros((3, 3))
    cosine_jacobian = np.concatenate(((v-cosine*u)/ra, (u-cosine*v)/rb))
    aa = (-np.outer(v, u)-np.outer(u, v)-cosine*identity
          + 3*cosine*np.outer(u, u))/ra**2
    bb = (-np.outer(u, v)-np.outer(v, u)-cosine*identity
          + 3*cosine*np.outer(v, v))/rb**2
    ab = (identity-np.outer(v, v)-np.outer(u, u)+cosine*np.outer(u, v))/(ra*rb)
    cosine_hessian = np.block([[aa, ab], [ab.T, bb]])
    jacobian = np.array([np.concatenate((u, np.zeros(3))),
                         np.concatenate((np.zeros(3), v)), -cosine_jacobian/sine])
    hessians = np.array([
        np.block([[(identity-np.outer(u, u))/ra, zero], [zero, zero]]),
        np.block([[zero, zero], [zero, (identity-np.outer(v, v))/rb]]),
        -cosine_hessian/sine-cosine*np.outer(cosine_jacobian, cosine_jacobian)/sine**3])
    relative_coordinates = np.block([[-identity, identity, zero], [-identity, zero, identity]])
    return (np.array([ra, rb, np.arccos(cosine)]), jacobian @ relative_coordinates,
            np.einsum('ia,kij,jb->kab', relative_coordinates, hessians, relative_coordinates))


def central_gradient_hessian_reference(evaluate, coordinates_angstrom, free_components,
                                       step_angstrom, *, bohr_angstrom):
    """Sample raw curvature without symmetrizing or removing negative modes.

    ``evaluate`` returns Hartree energy and an array of gradients in
    Hartree/angstrom. Only the listed Cartesian components are displaced.
    Both axes of the returned Hessian follow that explicit component order.
    This numerical reference neither optimizes a geometry nor certifies a
    minimum, a converged Hessian, or the accuracy of an electronic model.
    """
    xyz = np.asarray(coordinates_angstrom, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not xyz.size or not np.isfinite(xyz).all():
        raise ValueError('Curvature reference requires finite N by 3 coordinates')
    free = list(free_components)
    if (not free or any(isinstance(i, bool) or not isinstance(i, (int, np.integer))
                        or not 0 <= i < xyz.size for i in free)
            or len(set(free)) != len(free)):
        raise ValueError('Curvature reference requires unique valid Cartesian components')
    if (isinstance(step_angstrom, bool) or isinstance(bohr_angstrom, bool)
            or not np.isfinite([step_angstrom, bohr_angstrom]).all()
            or min(step_angstrom, bohr_angstrom) <= 0):
        raise ValueError('Curvature reference requires explicit positive finite length units')

    def sample(positions):
        energy, gradient = evaluate(positions.copy())
        gradient = np.asarray(gradient, dtype=float)
        if (not np.isfinite(energy) or gradient.shape != xyz.shape
                or not np.isfinite(gradient).all()):
            raise ValueError('Curvature reference received invalid energy or gradient')
        return float(energy), gradient

    columns, energy_derivatives = [], []
    for component in free:
        plus, minus = xyz.copy(), xyz.copy()
        plus.flat[component] += step_angstrom
        minus.flat[component] -= step_angstrom
        positive, positive_gradient = sample(plus)
        negative, negative_gradient = sample(minus)
        columns.append((positive_gradient.ravel()[free] - negative_gradient.ravel()[free])
                       / (2 * step_angstrom))
        energy_derivatives.append((positive - negative) / (2 * step_angstrom))
    raw_hessian = np.column_stack(columns) * bohr_angstrom**2
    returned_energy, returned_gradient = sample(xyz)
    return dict(
        free_components=[int(i) for i in free], step_angstrom=float(step_angstrom),
        raw_hessian_hartree_per_bohr_squared=raw_hessian.tolist(),
        maximum_raw_antisymmetry_hartree_per_bohr_squared=float(
            np.max(np.abs(raw_hessian - raw_hessian.T))),
        energy_difference_gradient_hartree_per_bohr=(
            np.asarray(energy_derivatives) * bohr_angstrom).tolist(),
        returned_center_energy_hartree=returned_energy,
        returned_center_gradient_hartree_per_angstrom=returned_gradient.tolist())


def water_bond_angle_tangent_gradient(coordinates_angstrom, gradient_hartree_per_bohr):
    """Project raw gradients for O,H1,H2 with O fixed, B(O,H1), A(H1,O,H2).

    The other OH length and molecular orientation remain free. Analytic bond
    and angle derivatives span the two constraint normals on the six free
    Cartesian coordinates. Their row space is unchanged by the common
    angstrom/bohr conversion, so the returned gradient retains Eh/bohr units.
    """
    xyz = np.asarray(coordinates_angstrom, dtype=float)
    gradient = np.asarray(gradient_hartree_per_bohr, dtype=float)
    if xyz.shape != (3, 3) or gradient.shape != (3, 3):
        raise ValueError('Water reference requires two 3 by 3 arrays in O,H1,H2 order')
    if not np.isfinite(xyz).all() or not np.isfinite(gradient).all():
        raise ValueError('Water reference requires finite coordinates and gradients')
    first, second = xyz[1:] - xyz[0]
    first_length, second_length = np.linalg.norm(first), np.linalg.norm(second)
    if (not np.isfinite([first_length, second_length]).all()
            or min(first_length, second_length) <= 0):
        raise ValueError('Water reference requires two nonzero finite OH bonds')
    first, second = first / first_length, second / second_length
    cosine = np.dot(first, second)
    sine = np.linalg.norm(np.cross(first, second))
    if sine <= 1e-12:
        raise ValueError('Water angle derivative is undefined at collinear geometry')
    normals = np.array([
        np.concatenate((first, np.zeros(3))),
        np.concatenate((-(second - cosine * first) / (first_length * sine),
                        -(first - cosine * second) / (second_length * sine))),
    ])
    normal_basis, _ = np.linalg.qr(normals.T, mode='reduced')
    free = gradient[1:].ravel()
    projected = np.zeros((3, 3))
    projected[1:] = (free - normal_basis @ (normal_basis.T @ free)).reshape(2, 3)
    return projected
