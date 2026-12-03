import numpy as np
import pytest

from multiform.orientation import (CUBIC_OPS, ORTHORHOMBIC_SAMPLE_OPS, equivalents, euler_to_matrix,
                                   matrix_to_euler, miller_family_angle, misorientation_to, random_orientations,
                                   to_quaternion)
from multiform.texture import COMPONENTS


def test_group_sizes_and_closure():
    assert CUBIC_OPS.shape == (24, 3, 3)
    for ops in (CUBIC_OPS, ORTHORHOMBIC_SAMPLE_OPS):
        assert np.allclose(np.linalg.det(ops), 1.0)
        prods = np.einsum('aij,bjk->abik', ops, ops).reshape(-1, 9)
        flat = ops.reshape(-1, 9)
        assert all(np.any(np.all(np.isclose(p, flat), axis=1)) for p in prods)


def test_euler_matrix_orthonormal_and_roundtrip():
    rng = np.random.default_rng(1)
    eu = np.column_stack([rng.uniform(0, 360, 200), rng.uniform(1, 179, 200), rng.uniform(0, 360, 200)])
    g = euler_to_matrix(eu)
    assert np.allclose(np.einsum('nij,nkj->nik', g, g), np.eye(3))
    assert np.allclose(np.linalg.det(g), 1.0)
    assert np.allclose(euler_to_matrix(matrix_to_euler(g)), g)


@pytest.mark.parametrize('name', ['Cube', 'Goss', 'Brass', 'S', 'Copper', 'RotatedCube'])
def test_component_euler_angles_match_miller_indices(name):
    """Column 2 of g is the plane normal || ND and column 0 the direction || RD (passive convention)."""
    c = COMPONENTS[name]
    g = euler_to_matrix(c.euler)
    assert miller_family_angle(g[:, 2], c.plane) < 0.1
    assert miller_family_angle(g[:, 0], c.direction) < 0.1


def test_matches_damask_convention():
    damask = pytest.importorskip('damask')
    rng = np.random.default_rng(2)
    eu = np.column_stack([rng.uniform(0, 360, 50), rng.uniform(0, 180, 50), rng.uniform(0, 360, 50)])
    g_damask = damask.Rotation.from_Euler_angles(eu, degrees=True).as_matrix()
    assert np.allclose(g_damask, euler_to_matrix(eu), atol=1e-12)


def test_misorientation_symmetry_and_known_angles():
    cube = euler_to_matrix((0, 0, 0))
    goss = euler_to_matrix((0, 45, 0))
    # every symmetric equivalent of Goss is 45 deg from Cube
    assert np.allclose(misorientation_to(equivalents(goss), cube), 45.0, atol=1e-6)
    # rotation by 10 deg about RD from Cube
    assert np.isclose(misorientation_to(euler_to_matrix((0, 10, 0))[None], cube)[0], 10.0)
    # cubic: maximum disorientation without sample symmetry is 62.8 deg
    g = random_orientations(20000, 3)
    from multiform.orientation import TRICLINIC_SAMPLE_OPS
    ang = misorientation_to(g, cube, TRICLINIC_SAMPLE_OPS)
    assert ang.max() <= 62.81 and ang.max() > 60.0


def test_quaternion_angles_match_matrix_angles():
    """|q_a . q_b| = cos(omega/2) with omega the angle of g_a g_b^T (homomorphism check)."""
    a, b = random_orientations(5000, 8), random_orientations(5000, 9)
    qa, qb = to_quaternion(a), to_quaternion(b)
    omega_q = 2 * np.arccos(np.clip(np.abs(np.sum(qa * qb, axis=1)), 0, 1))
    tr = np.einsum('nij,nij->n', a, b)            # trace(a b^T)
    omega_m = np.arccos(np.clip((tr - 1) / 2, -1, 1))
    assert np.allclose(omega_q, omega_m, atol=1e-6)


def test_random_orientations_are_uniform():
    """Mackenzie: for uniform rotations (no symmetry) P(omega <= w) = (w - sin w) / pi."""
    g = random_orientations(200000, 4)
    q = to_quaternion(g)
    omega = 2 * np.arccos(np.clip(np.abs(q[:, 3]), 0, 1))
    for w in (0.5, 1.0, 2.0, 3.0):
        assert abs(np.mean(omega <= w) - (w - np.sin(w)) / np.pi) < 0.004
