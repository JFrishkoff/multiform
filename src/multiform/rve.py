"""Build DAMASK grid-solver cases (geometry, material, load case, numerics) for RVE studies."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import yaml

from .orientation import euler_to_matrix, random_orientations

REPO = Path(__file__).resolve().parents[2]
MATERIALS = REPO / 'materials'


# ----------------------------------------------------------------------------- textures
def _scatter(n: int, sigma_deg: float, rng) -> np.ndarray:
    """n random rotations whose rotation vectors are isotropic Gaussian, std sigma per component."""
    from scipy.spatial.transform import Rotation as R
    return R.from_rotvec(rng.normal(0.0, np.radians(sigma_deg), size=(n, 3))).as_matrix()


def texture_random(n: int, rng=None) -> np.ndarray:
    return random_orientations(n, np.random.default_rng(rng))


def texture_cube_rd(n: int, f_cube: float, sigma_cube: float, f_fibre: float, sigma_fibre: float,
                    Phi_max: float = 45.0, rng=None) -> np.ndarray:
    """Recrystallisation-type texture: Cube + Cube-RD fibre (Cube -> Goss) + random background.

    f_cube of the orientations scatter (sigma_cube) about Cube; f_fibre lie on the fibre
    phi1 = phi2 = 0, Phi ~ U(0, Phi_max) with scatter sigma_fibre; the rest is random.
    Assignment to the three populations is by count (exact fractions), then shuffled.
    """
    rng = np.random.default_rng(rng)
    n_c = int(round(f_cube * n))
    n_f = int(round(f_fibre * n))
    n_r = n - n_c - n_f
    g_c = np.einsum('nij,njk->nik', _scatter(n_c, sigma_cube, rng), np.broadcast_to(np.eye(3), (n_c, 3, 3)))
    Phi = rng.uniform(0.0, Phi_max, n_f)
    g_f0 = euler_to_matrix(np.stack([np.zeros(n_f), Phi, np.zeros(n_f)], axis=-1))
    g_f = np.einsum('nij,njk->nik', _scatter(n_f, sigma_fibre, rng), g_f0)
    g = np.concatenate([g_c, g_f, random_orientations(n_r, rng)])
    return g[rng.permutation(n)]


# ----------------------------------------------------------------------------- DAMASK inputs
def load_material_card(name: str) -> dict:
    """Material card from materials/<name>.yaml: {'phase': {...DAMASK phase...}, 'provenance': ...}."""
    with open(MATERIALS / f'{name}.yaml') as fh:
        return yaml.safe_load(fh)


def psc_loadcase(reductions, d_eps: float = 0.01, rate: float = 1.0e-3, f_out: int = 5,
                 solver: str = 'spectral_basic') -> dict:
    """Plane-strain compression (x = RD free, y = TD fixed, z = ND compressed), no shear, no spin.

    One load step per target thickness reduction so that the last increment of each step lands
    exactly on it. Each step's increment count is a multiple of f_out with an ND log-strain
    increment close to d_eps.

    DAMASK_grid advances a prescribed velocity gradient with a forward-Euler update,
    F_{n+1} = (I + L dt) F_n (measured: tests/test_solver_smoke.py). L_zz is therefore set so that
    (1 + L_zz dt)^N = exp(-de) exactly, i.e. the step ends on the target thickness; the nominal
    log-strain rate stays `rate` to within O(d_eps).
    """
    steps, eps_prev = [], 0.0
    for r in reductions:
        eps = -np.log(1.0 - r)
        de = eps - eps_prev
        N = max(f_out, int(f_out * round(de / d_eps / f_out)))
        t = de / rate
        L_zz = -(1.0 - np.exp(-de / N)) * N / t
        steps.append({
            'boundary_conditions': {'mechanical': {
                'L': [['x', 0, 0], [0, 0, 0], [0, 0, float(L_zz)]],
                'P': [[0, 'x', 'x'], ['x', 'x', 'x'], ['x', 'x', 'x']]}},
            'discretization': {'t': float(t), 'N': N},
            'f_out': f_out,
        })
        eps_prev = eps
    return {'solver': {'mechanical': solver}, 'loadstep': steps}


def numerics(N_iter_max: int = 250, N_cutback_max: int = 6) -> dict:
    return {'solver': {'grid': {'N_cutback_max': N_cutback_max,
                                'mechanical': {'N_iter_min': 1, 'N_iter_max': N_iter_max}}}}


def write_case(outdir, *, kind: str, cells=(8, 8, 16), n_grains=1024, seed=0, texture='random',
               texture_params=None, material='al_aa1200_liu2010', reductions=(0.40, 0.63, 0.86, 0.95, 0.98),
               d_eps=0.01, f_out=5, size_per_cell=1.0e-6, solver='spectral_basic') -> Path:
    """Write geom.vti, material.yaml, load.yaml, numerics.yaml and case.json into outdir.

    kind = 'fft'    : periodic Voronoi polycrystal, one grain per seed, single-crystal points
    kind = 'taylor' : 2x2x2 homogeneous grid, every point an isostrain (full-constraints Taylor)
                      aggregate of the same n_grains orientations (so all points are identical)
    """
    import damask  # deferred: unit tests of the pure-numpy parts do not need DAMASK

    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    texture_params = dict(texture_params or {})
    if texture == 'random':
        g = texture_random(n_grains, rng)
    elif texture == 'cube_rd':
        g = texture_cube_rd(n_grains, rng=rng, **texture_params)
    else:
        raise ValueError(texture)
    O = damask.Rotation.from_matrix(g)

    card = load_material_card(material)
    cfg = damask.ConfigMaterial()
    cfg['phase'] = card['phase']
    phase = next(iter(card['phase']))
    if kind == 'fft':
        cells = np.array(cells)
        size = cells * size_per_cell
        seeds = damask.seeds.from_random(size, n_grains, cells, rng_seed=seed)
        grid = damask.GeomGrid.from_Voronoi_tessellation(cells, size, seeds)
        cfg['homogenization'] = {'SX': {'N_constituents': 1, 'mechanical': {'type': 'pass'}}}
        cfg = cfg.material_add(O=O, phase=phase, homogenization='SX')
    elif kind == 'taylor':
        cells = np.array((2, 2, 2))
        grid = damask.GeomGrid(material=np.zeros(cells, dtype=int), size=cells * size_per_cell)
        cfg['homogenization'] = {'Taylor': {'N_constituents': n_grains, 'mechanical': {'type': 'isostrain'}}}
        cfg = cfg.material_add(O=O.as_quaternion()[None], phase=np.array([[phase] * n_grains]),
                               v=np.full((1, n_grains), 1.0 / n_grains), homogenization='Taylor')
    else:
        raise ValueError(kind)

    grid.save(out / 'geom.vti')
    cfg.save(out / 'material.yaml')
    with open(out / 'load.yaml', 'w') as fh:
        yaml.safe_dump(psc_loadcase(reductions, d_eps=d_eps, f_out=f_out, solver=solver), fh, sort_keys=False)
    with open(out / 'numerics.yaml', 'w') as fh:
        yaml.safe_dump(numerics(), fh, sort_keys=False)
    case = dict(kind=kind, cells=[int(c) for c in grid.cells], n_grains=int(n_grains), seed=int(seed),
                texture=texture, texture_params=texture_params, material=material,
                reductions=list(map(float, reductions)), d_eps=d_eps, f_out=f_out, solver=solver)
    with open(out / 'case.json', 'w') as fh:
        json.dump(case, fh, indent=2)
    np.save(out / 'initial_orientations.npy', g)
    return out
