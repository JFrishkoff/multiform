#!/usr/bin/env python
"""Write a DAMASK plane-strain-compression case. See multiform.rve.write_case for the meaning of options.

Example:
    python scripts/make_case.py ~/runs/multiform/phase0/fft8_cuberd_s1 --kind fft --cells 16 16 32 \
        --grains 1024 --seed 1 --texture cube_rd
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from multiform.rve import write_case  # noqa: E402


def cube_rd_default() -> dict:
    """Starting texture fitted to Liu et al. (2010) Fig. 6 (0% curve), see scripts/fit_initial_texture.py."""
    return json.loads((Path(__file__).resolve().parents[1] / 'materials' /
                       'texture_cube_rd_liu2010.json').read_text())['params']


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('outdir')
p.add_argument('--kind', choices=['fft', 'taylor'], default='fft')
p.add_argument('--cells', type=int, nargs=3, default=[8, 8, 16])
p.add_argument('--grains', type=int, default=1024)
p.add_argument('--seed', type=int, default=0)
p.add_argument('--texture', choices=['random', 'cube_rd'], default='cube_rd')
p.add_argument('--material', default='al_aa1200_liu2010')
p.add_argument('--reductions', type=float, nargs='+', default=[0.40, 0.63, 0.86, 0.95, 0.98])
p.add_argument('--d-eps', type=float, default=0.01)
p.add_argument('--f-out', type=int, default=5)
p.add_argument('--solver', choices=['spectral_basic', 'spectral_polarization'], default='spectral_basic')
p.add_argument('--texture-params', help='JSON file with a "params" entry for --texture cube_rd '
                                        '(default materials/texture_cube_rd_liu2010.json)')
a = p.parse_args()
tp = None
if a.texture == 'cube_rd':
    tp = json.loads(Path(a.texture_params).read_text())['params'] if a.texture_params else cube_rd_default()
out = write_case(a.outdir, kind=a.kind, cells=a.cells, n_grains=a.grains, seed=a.seed, texture=a.texture,
                 texture_params=tp, material=a.material,
                 reductions=a.reductions, d_eps=a.d_eps, f_out=a.f_out, solver=a.solver)
print(out)
