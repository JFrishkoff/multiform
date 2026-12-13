import numpy as np

from multiform.regrid import _cells_for, stage_plan


def test_stage_plan_liu_targets():
    plan = stage_plan([0.40, 0.63, 0.86, 0.95, 0.98], 0.40)
    ends = [s['r_end'] for s in plan]
    assert np.allclose(ends[:-1], [1 - 0.6 ** k for k in range(1, len(ends))])
    assert ends[-1] == 0.98 and len(plan) == 8
    # every global target appears exactly once, as the end of a load step
    seen = [t for s in plan for t, it in zip(s['global_targets'], s['is_target']) if it]
    assert sorted(seen) == [0.40, 0.63, 0.86, 0.95, 0.98]
    # local reductions chain back to the global ones
    for s in plan:
        for g, l in zip(s['global_targets'], s['local_targets']):
            assert abs((1 - s['r_start']) * (1 - l) - (1 - g)) < 1e-12
            assert 0 < l <= 0.4 + 1e-12


def test_cells_keep_count_and_aspect():
    c = _cells_for([13.3, 8.0, 9.6], 1024)
    assert abs(np.prod(c) - 1024) / 1024 < 0.35
    assert c[0] > c[2] > c[1] - 1
