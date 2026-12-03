"""Texture analysis for rolled fcc sheet: ideal components, kernel ODF, beta and Cube-RD fibres.

The ODF is a kernel density estimate on SO(3) with cubic crystal and orthorhombic sample
symmetry, in multiples of a random distribution (m.r.d.):

    f(g) = sum_n w_n sum_k K(omega(g_n, C_k g S_k)) / (N_sym * <K>_random),
    K(omega) = exp(-(omega / psi0)^2),
    <K>_random = int_0^pi K(omega) (1 - cos omega) / pi d omega

(the misorientation-angle density of uniformly random rotations is (1 - cos omega) / pi).
With this normalisation a uniform orientation set gives f = 1 everywhere, which is tested.
psi0 = 7 deg matches the "7 deg Gaussian smoothing" of Liu et al. (2010); literature ODFs
additionally truncate a harmonic series, so absolute peak heights are compared with a
stated tolerance, not exactly.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad

from .orientation import CUBIC_OPS, ORTHORHOMBIC_SAMPLE_OPS, euler_to_matrix, misorientation_to, to_quaternion


@dataclass(frozen=True)
class Component:
    name: str
    euler: tuple[float, float, float]   # Bunge, degrees, in the 0..90 orthorhombic sub-space
    plane: tuple[int, int, int]         # {hkl} parallel to ND
    direction: tuple[int, int, int]     # <uvw> parallel to RD


# Exact Euler angles of the ideal orientations (rounded values often quoted: Cu (90,35,45),
# S (59,37,63), Brass (35,45,0)). Each one is checked against its Miller indices in the tests.
COMPONENTS: dict[str, Component] = {c.name: c for c in (
    Component('Cube',   (0.0, 0.0, 0.0),           (0, 0, 1), (1, 0, 0)),
    Component('Goss',   (0.0, 45.0, 0.0),          (0, 1, 1), (1, 0, 0)),
    Component('Brass',  (35.264, 45.0, 0.0),       (0, 1, 1), (2, 1, -1)),
    Component('S',      (58.98, 36.70, 63.43),     (1, 2, 3), (6, 3, -4)),
    Component('Copper', (90.0, 35.264, 45.0),      (1, 1, 2), (1, 1, -1)),
    Component('RotatedCube', (45.0, 0.0, 0.0),     (0, 0, 1), (1, 1, 0)),
)}
ROLLING_COMPONENTS = ('Cube', 'Goss', 'Brass', 'S', 'Copper')


def kernel_mean_random(psi0_deg: float) -> float:
    """<K>_random for K = exp(-(omega/psi0)^2) and uniformly random rotations."""
    psi0 = np.radians(psi0_deg)
    val, _ = quad(lambda w: np.exp(-(w / psi0) ** 2) * (1.0 - np.cos(w)) / np.pi, 0.0, np.pi, limit=200)
    return val


class KernelODF:
    """Kernel ODF of a weighted set of orientations (matrices (N, 3, 3), weights (N,))."""

    def __init__(self, g, weights=None, psi0_deg: float = 7.0, sample_ops=ORTHORHOMBIC_SAMPLE_OPS):
        g = np.asarray(g, dtype=float)
        self.q = to_quaternion(g)
        w = np.ones(len(g)) if weights is None else np.asarray(weights, float)
        self.w = w / w.sum()
        self.psi0 = np.radians(psi0_deg)
        self.sample_ops = sample_ops
        self.n_sym = 24 * len(sample_ops)
        self.norm = self.n_sym * kernel_mean_random(psi0_deg)
        # Only data within a few kernel widths contribute; cos(omega/2) threshold for 4 psi0.
        self._cmin = np.cos(min(4.0 * self.psi0, np.pi) / 2.0)

    def at_matrix(self, g_eval, max_elements: int = 2 ** 24) -> np.ndarray:
        g_eval = np.asarray(g_eval, dtype=float).reshape(-1, 3, 3)
        M = len(g_eval)
        out = np.empty(M)
        chunk = max(1, max_elements // (len(self.q) * self.n_sym))
        for a in range(0, M, chunk):
            g = g_eval[a:a + chunk]
            eq = np.einsum('cij,mjk,skl->mcsil', CUBIC_OPS, g, self.sample_ops).reshape(-1, 3, 3)
            e = to_quaternion(eq)                                          # (m * n_sym, 4)
            c = np.abs(self.q @ e.T)                                       # (N, m * n_sym)
            k = np.where(c > self._cmin, np.exp(-(2.0 * np.arccos(np.clip(c, -1.0, 1.0)) / self.psi0) ** 2), 0.0)
            out[a:a + len(g)] = (self.w @ k).reshape(len(g), self.n_sym).sum(axis=1) / self.norm
        return out

    def at_euler(self, euler_deg) -> np.ndarray:
        e = np.asarray(euler_deg, float)
        return self.at_matrix(euler_to_matrix(e.reshape(-1, 3))).reshape(e.shape[:-1])


def beta_fibre(odf: KernelODF, phi2=np.arange(45.0, 90.1, 5.0), phi1_range=(25.0, 90.0),
               Phi_range=(20.0, 60.0), step=2.5, refine=0.5):
    """Beta-fibre skeleton line: for each phi2 the maximum of f over (phi1, Phi).

    Returns a dict of arrays phi2, phi1, Phi, f. A coarse grid search is refined once around the
    maximum with a finer grid (step `refine`).
    """
    rows = []
    for p2 in np.atleast_1d(phi2):
        p1 = np.arange(phi1_range[0], phi1_range[1] + 1e-9, step)
        P = np.arange(Phi_range[0], Phi_range[1] + 1e-9, step)
        P1, PP = np.meshgrid(p1, P, indexing='ij')
        eu = np.stack([P1, PP, np.full_like(P1, p2)], axis=-1)
        f = odf.at_euler(eu)
        i, j = np.unravel_index(np.argmax(f), f.shape)
        best = (p1[i], P[j], f[i, j])
        if refine:
            p1f = np.clip(np.arange(p1[i] - step, p1[i] + step + 1e-9, refine), *phi1_range)
            Pf = np.clip(np.arange(P[j] - step, P[j] + step + 1e-9, refine), *Phi_range)
            P1f, PPf = np.meshgrid(p1f, Pf, indexing='ij')
            ff = odf.at_euler(np.stack([P1f, PPf, np.full_like(P1f, p2)], axis=-1))
            k, l = np.unravel_index(np.argmax(ff), ff.shape)
            if ff[k, l] > best[2]:
                best = (p1f[k], Pf[l], ff[k, l])
        rows.append((p2,) + best)
    a = np.array(rows)
    return {'phi2': a[:, 0], 'phi1': a[:, 1], 'Phi': a[:, 2], 'f': a[:, 3]}


def cube_rd_fibre(odf: KernelODF, Phi=np.arange(0.0, 45.1, 5.0)):
    """f(g) along the Cube-RD fibre (phi1 = 0, phi2 = 0, Phi = 0..45 deg; Cube -> Goss)."""
    Phi = np.atleast_1d(np.asarray(Phi, float))
    eu = np.stack([np.zeros_like(Phi), Phi, np.zeros_like(Phi)], axis=-1)
    return {'Phi': Phi, 'f': odf.at_euler(eu)}


def phi2_section(odf: KernelODF, phi2: float, step: float = 5.0):
    """f on a phi2 = const section, phi1 and Phi in 0..90 deg."""
    a = np.arange(0.0, 90.0 + 1e-9, step)
    P1, PP = np.meshgrid(a, a, indexing='ij')
    return a, a, odf.at_euler(np.stack([P1, PP, np.full_like(P1, phi2)], axis=-1))


def component_fractions(g, weights=None, tol_deg: float = 15.0, names=ROLLING_COMPONENTS,
                        sample_ops=ORTHORHOMBIC_SAMPLE_OPS) -> dict[str, float]:
    """Volume fraction of each ideal component within tol_deg.

    Orientations within tol of several components are assigned to the nearest one, so the
    fractions are exclusive and sum to at most 1. 'other' is the remainder.
    """
    g = np.asarray(g, float)
    w = np.ones(len(g)) if weights is None else np.asarray(weights, float)
    w = w / w.sum()
    ang = np.stack([misorientation_to(g, euler_to_matrix(COMPONENTS[n].euler), sample_ops) for n in names])
    nearest = np.argmin(ang, axis=0)
    inside = ang[nearest, np.arange(len(g))] <= tol_deg
    out = {n: float(w[inside & (nearest == i)].sum()) for i, n in enumerate(names)}
    out['other'] = 1.0 - sum(out.values())
    return out
