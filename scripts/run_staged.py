#!/usr/bin/env python
"""Run a plane-strain-compression case in stages with regridding in between (see multiform.regrid).

<rundir>/case.json (written by scripts/make_case.py) gives the case and the global target reductions.
Stages go into <rundir>/stage1, stage2, ...; each is an ordinary DAMASK case run through
scripts/run_damask.sh (so each gets its own manifest.json). After every stage the end state is checked
(finite fields, |det F_bar - 1| <= 5e-3) and the run stops on failure instead of carrying garbage on.
Finished stages are skipped, so the script can be re-run after an interruption.
<rundir>/staged.json records the plan and per-stage checks; "status" is running, done or failed.

Usage: python scripts/run_staged.py <rundir> <ranks> [--stage-reduction 0.4]
"""
import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'src'))
from multiform.regrid import check_state, end_state, stage_plan, write_next_stage  # noqa: E402
from multiform.rve import write_case  # noqa: E402


def stage_done(d: Path) -> bool:
    m = d / 'manifest.json'
    return m.exists() and json.loads(m.read_text()).get('exit_code') == 0


def main():
    p = argparse.ArgumentParser()
    p.add_argument('rundir')
    p.add_argument('ranks', type=int)
    p.add_argument('--stage-reduction', type=float, default=0.40)
    a = p.parse_args()
    run = Path(a.rundir).expanduser()
    case = json.loads((run / 'case.json').read_text())
    plan = stage_plan(case['reductions'], a.stage_reduction)
    log = {'stage_reduction': a.stage_reduction, 'plan': plan, 'checks': [], 'status': 'running'}
    save = lambda: (run / 'staged.json').write_text(json.dumps(log, indent=1))  # noqa: E731
    save()
    state = None
    for k, st in enumerate(plan, start=1):
        d = run / f'stage{k}'
        if not stage_done(d):
            if d.exists():
                shutil.rmtree(d)
            if k == 1:
                write_case(d, kind=case['kind'], cells=case['cells'], n_grains=case['n_grains'], seed=case['seed'],
                           texture=case['texture'], texture_params=case['texture_params'],
                           material=case['material'], reductions=st['local_targets'], d_eps=case['d_eps'],
                           f_out=case['f_out'], solver=case['solver'])
            else:
                write_next_stage(state, d, material=case['material'], local_targets=st['local_targets'],
                                 d_eps=case['d_eps'], f_out=case['f_out'], solver=case['solver'],
                                 ranks=a.ranks)
            rc = subprocess.call(['bash', str(REPO / 'scripts' / 'run_damask.sh'), str(d), str(a.ranks)])
            if rc != 0:
                log['checks'].append({'stage': k, 'rc': rc, 'ok': False})
                log['status'] = 'failed'
                save()
                return 1
        state = end_state(next(d.glob('*.hdf5')))
        c = check_state(state)
        c['stage'] = k
        log['checks'] = [x for x in log['checks'] if x.get('stage') != k] + [c]
        save()
        if not c['ok']:
            log['status'] = 'failed'
            save()
            return 1
    log['status'] = 'done'
    save()
    return 0


if __name__ == '__main__':
    sys.exit(main())
