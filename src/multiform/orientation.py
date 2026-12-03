"""Orientation conventions and symmetry for cubic crystals in an orthorhombic (rolled-sheet) sample.

Conventions (fixed for the whole project; tested in tests/test_orientation.py):

* Sample frame: x = RD, y = TD, z = ND.
* Euler angles: Bunge (phi1, Phi, phi2), z-x'-z'', in degrees at the API boundary.
* An orientation is the *passive* matrix g that maps sample-frame components to
  crystal-frame components: v_crystal = g @ v_sample. Hence column 0 of g is the
  crystal direction parallel to RD and column 2 the crystal plane normal parallel to ND.
  This is the same convention as DAMASK's ``Rotation.as_matrix()`` (checked in the tests).
* Symmetrically equivalent orientations: C @ g @ S with C in the 24 proper cubic
  rotations (crystal frame) and S in the 4 orthorhombic sample rotations.
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy.spatial.transform import Rotation as _SciRot


def euler_to_matrix(euler_deg) -> np.ndarray:
    """Bunge Euler angles (..., 3) in degrees -> passive orientation matrices (..., 3, 3)."""
    e = np.radians(np.asarray(euler_deg, dtype=float))
    p1, P, p2 = e[..., 0], e[..., 1], e[..., 2]
    c1, s1, c, s, c2, s2 = np.cos(p1), np.sin(p1), np.cos(P), np.sin(P), np.cos(p2), np.sin(p2)
    g = np.empty(e.shape[:-1] + (3, 3))
    g[..., 0, 0] = c1 * c2 - s1 * s2 * c
    g[..., 0, 1] = s1 * c2 + c1 * s2 * c
    g[..., 0, 2] = s2 * s
    g[..., 1, 0] = -c1 * s2 - s1 * c2 * c
    g[..., 1, 1] = -s1 * s2 + c1 * c2 * c
    g[..., 1, 2] = c2 * s
    g[..., 2, 0] = s1 * s
    g[..., 2, 1] = -c1 * s
    g[..., 2, 2] = c
    return g


def matrix_to_euler(g) -> np.ndarray:
    """Inverse of :func:`euler_to_matrix` (degrees, phi1 and phi2 in [0, 360))."""
    g = np.asarray(g, dtype=float)
    Phi = np.arccos(np.clip(g[..., 2, 2], -1.0, 1.0))
    general = np.abs(np.sin(Phi)) > 1e-8
    phi1 = np.where(general, np.arctan2(g[..., 2, 0], -g[..., 2, 1]), np.arctan2(g[..., 0, 1], g[..., 0, 0]))
    phi2 = np.where(general, np.arctan2(g[..., 0, 2], g[..., 1, 2]), 0.0)
    out = np.stack([np.degrees(phi1) % 360.0, np.degrees(Phi), np.degrees(phi2) % 360.0], axis=-1)
    return out


def _proper_signed_permutations() -> np.ndarray:
    ops = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            m = np.zeros((3, 3))
            for i, j in enumerate(perm):
                m[i, j] = signs[i]
            if np.linalg.det(m) > 0:
                ops.append(m)
    return np.array(ops)


CUBIC_OPS = _proper_signed_permutations()                       # (24, 3, 3)
ORTHORHOMBIC_SAMPLE_OPS = np.array([np.diag(d) for d in
                                    ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))], dtype=float)  # (4, 3, 3)
TRICLINIC_SAMPLE_OPS = np.eye(3)[None]


def equivalents(g, sample_ops=ORTHORHOMBIC_SAMPLE_OPS) -> np.ndarray:
    """All C @ g @ S for one orientation g (3, 3) -> (24 * len(sample_ops), 3, 3)."""
    g = np.asarray(g, dtype=float)
    return np.einsum('cij,jk,skl->csil', CUBIC_OPS, g, sample_ops).reshape(-1, 3, 3)


def to_quaternion(g) -> np.ndarray:
    """Orientation matrices (..., 3, 3) -> unit quaternions (..., 4).

    Only used for angle computations (|q_a . q_b| = cos(omega/2) of g_a g_b^T), for which
    any homomorphic matrix-to-quaternion map is valid.
    """
    g = np.asarray(g, dtype=float)
    shape = g.shape[:-2]
    R = g.reshape(-1, 3, 3)
    # Shepperd's method (scipy's from_matrix re-orthogonalises and is ~100x slower for large batches)
    d = np.stack([R[:, 0, 0] + R[:, 1, 1] + R[:, 2, 2], R[:, 0, 0], R[:, 1, 1], R[:, 2, 2]], axis=1)
    k = np.argmax(d, axis=1)
    q = np.empty((len(R), 4))
    for case in range(4):
        m = k == case
        if not m.any():
            continue
        r = R[m]
        if case == 0:
            s = 2.0 * np.sqrt(1.0 + d[m, 0])
            q[m] = np.stack([0.25 * s, (r[:, 2, 1] - r[:, 1, 2]) / s, (r[:, 0, 2] - r[:, 2, 0]) / s,
                             (r[:, 1, 0] - r[:, 0, 1]) / s], axis=1)
        elif case == 1:
            s = 2.0 * np.sqrt(1.0 + r[:, 0, 0] - r[:, 1, 1] - r[:, 2, 2])
            q[m] = np.stack([(r[:, 2, 1] - r[:, 1, 2]) / s, 0.25 * s, (r[:, 0, 1] + r[:, 1, 0]) / s,
                             (r[:, 0, 2] + r[:, 2, 0]) / s], axis=1)
        elif case == 2:
            s = 2.0 * np.sqrt(1.0 - r[:, 0, 0] + r[:, 1, 1] - r[:, 2, 2])
            q[m] = np.stack([(r[:, 0, 2] - r[:, 2, 0]) / s, (r[:, 0, 1] + r[:, 1, 0]) / s, 0.25 * s,
                             (r[:, 1, 2] + r[:, 2, 1]) / s], axis=1)
        else:
            s = 2.0 * np.sqrt(1.0 - r[:, 0, 0] - r[:, 1, 1] + r[:, 2, 2])
            q[m] = np.stack([(r[:, 1, 0] - r[:, 0, 1]) / s, (r[:, 0, 2] + r[:, 2, 0]) / s,
                             (r[:, 1, 2] + r[:, 2, 1]) / s, 0.25 * s], axis=1)
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    return q.reshape(shape + (4,))


def random_orientations(n: int, rng=None) -> np.ndarray:
    """n orientations uniformly distributed on SO(3) (Haar measure)."""
    rng = np.random.default_rng(rng)
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    return _SciRot.from_quat(q).as_matrix()


def misorientation_to(g_data, g_ref, sample_ops=ORTHORHOMBIC_SAMPLE_OPS) -> np.ndarray:
    """Minimum misorientation angle (deg) of each g_data (N, 3, 3) to g_ref (3, 3), with symmetry."""
    q = to_quaternion(g_data)
    e = to_quaternion(equivalents(g_ref, sample_ops))
    c = np.max(np.abs(q @ e.T), axis=1)
    return np.degrees(2.0 * np.arccos(np.clip(c, -1.0, 1.0)))


def miller_family_angle(v, hkl) -> float:
    """Smallest angle (deg) between vector v and any cubic-symmetric variant of the Miller vector hkl."""
    v = np.asarray(v, float) / np.linalg.norm(v)
    h = np.asarray(hkl, float) / np.linalg.norm(hkl)
    variants = np.einsum('cij,j->ci', CUBIC_OPS, h)
    variants = np.concatenate([variants, -variants])
    return float(np.degrees(np.arccos(np.clip(np.max(variants @ v), -1.0, 1.0))))
