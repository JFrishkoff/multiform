"""Read DAMASK grid-solver results (HDF5) into plain numpy arrays."""
from __future__ import annotations

import numpy as np


def _result(path):
    import damask
    return damask.Result(str(path))


def increments(path) -> list[int]:
    r = _result(path)
    return [int(i.split('_')[1]) for i in r.increments]


def orientations(path, increment: int) -> np.ndarray:
    """All material-point (and constituent) orientations at one increment as passive matrices (N, 3, 3).

    Every grid point has the same volume (homogeneous macroscopic F on a regular grid), and the
    Taylor cases use equal constituent fractions, so the orientations carry equal weights.
    """
    import damask
    r = _result(path).view(increments=increment)
    q = r.get('O')
    if isinstance(q, dict):  # several phases
        q = np.concatenate([np.asarray(v) for v in q.values()])
    return damask.Rotation(np.asarray(q).reshape(-1, 4)).as_matrix()


def macro_response(path) -> dict:
    """Volume-averaged F and P per written increment, with Cauchy stress and ND log strain.

    sigma = P_bar F_bar^T / det(F_bar) (exact for the macroscopic quantities of a periodic RVE).
    """
    r = _result(path)
    incs, F_bar, P_bar = [], [], []
    for inc in r.increments:
        v = r.view(increments=inc)
        F = v.get('F')
        P = v.get('P')
        if isinstance(F, dict):
            F = np.concatenate(list(F.values()))
            P = np.concatenate(list(P.values()))
        incs.append(int(inc.split('_')[1]))
        F_bar.append(np.asarray(F).reshape(-1, 3, 3).mean(axis=0))
        P_bar.append(np.asarray(P).reshape(-1, 3, 3).mean(axis=0))
    F_bar, P_bar = np.array(F_bar), np.array(P_bar)
    J = np.linalg.det(F_bar)
    sigma = np.einsum('nij,nkj->nik', P_bar, F_bar) / J[:, None, None]
    eps_nd = np.log(F_bar[:, 2, 2])
    s = sigma - np.trace(sigma, axis1=1, axis2=2)[:, None, None] / 3 * np.eye(3)
    sigma_vm = np.sqrt(1.5 * np.einsum('nij,nij->n', s, s))
    return {'increment': np.array(incs), 'F': F_bar, 'P': P_bar, 'sigma': sigma,
            'eps_ND': eps_nd, 'reduction': 1.0 - F_bar[:, 2, 2], 'eps_vM': -2.0 / np.sqrt(3.0) * eps_nd,
            'sigma_vM': sigma_vm}


def compare(path_a, path_b, increment: int) -> dict:
    """Relative differences between two runs at one increment (reproducibility check)."""
    ra = _result(path_a).view(increments=increment)
    rb = _result(path_b).view(increments=increment)
    out = {}
    for label in ('F', 'P', 'O'):
        a, b = np.asarray(ra.get(label)), np.asarray(rb.get(label))
        if label == 'O':  # q and -q are the same rotation
            d = 1.0 - np.abs(np.sum(a * b, axis=-1))
            out['O_max_one_minus_dot'] = float(np.max(d))
        else:
            out[f'{label}_max_rel'] = float(np.max(np.abs(a - b)) / np.max(np.abs(a)))
        out[f'{label}_bitwise_equal'] = bool(np.array_equal(a, b))
    return out
