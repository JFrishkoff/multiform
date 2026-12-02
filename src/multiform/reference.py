"""Literature reference data shipped with the repo (digitized curves)."""
from __future__ import annotations

from pathlib import Path

import numpy as np

REF = Path(__file__).resolve().parents[2] / 'vv' / 'phase0' / 'reference'


def load_fibres(path=REF / 'liu2010_digitized.csv') -> dict:
    """{(source, fibre, reduction): (angles, f)} from the digitized CSV (two header blocks)."""
    out, angles = {}, None
    for line in Path(path).read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        cols = line.split(',')
        if cols[0] == 'source':
            angles = np.array([float(c[1:]) for c in cols[4:]])
            continue
        out[(cols[0], cols[2], float(cols[3]))] = (angles, np.array([float(c) for c in cols[4:]]))
    return out
