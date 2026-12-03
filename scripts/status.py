#!/usr/bin/env python3
"""One line per DAMASK run: name, increment reached, thickness reduction, % done, ETA.

Reads only the tail of each damask.log, plus load.yaml and manifest.json, so it is cheap and its
output is short enough to check in on long runs without reading solver logs.
The ETA uses the rate between this call and the previous one (samples kept in <root>/.status_samples.json),
so it ignores time the machine was asleep only if a sample was taken since it woke; otherwise it
falls back to the average since the run started.

Usage: scripts/status.py [root ...]   (default ~/runs/multiform/phase0/texture ~/runs/multiform/phase0/timing)
Standard library only.
"""
import json
import re
import sys
import time
from pathlib import Path

INC = re.compile(rb'Increment (\d+)/(\d+)-')
F_AIM = re.compile(rb'deformation gradient aim\s*=\s*\n.*\n.*\n\s*\S+\s+\S+\s+(\S+)')


def tail(path, n=20000):
    with open(path, 'rb') as f:
        f.seek(0, 2)
        size = f.tell()
        f.seek(max(0, size - n))
        return f.read()


def total_increments(rundir):
    text = (rundir / 'load.yaml').read_text()
    return sum(int(n) for n in re.findall(r'^\s*N:\s*(\d+)', text, re.M))


def fmt_dt(s):
    if s is None:
        return '-'
    h, m = divmod(int(s) // 60, 60)
    return f'{h}h{m:02d}m'


def run_line(rundir, samples, now):
    name = rundir.name
    man = rundir / 'manifest.json'
    log = rundir / 'damask.log'
    try:
        total = total_increments(rundir)
    except OSError:
        total = 0
    if not man.exists() or not log.exists():
        return f'{name:24s} queued        {"":>8s}  0.0%  ETA -', None
    m = json.loads(man.read_text())
    if 'exit_code' in m:
        state = 'done' if m['exit_code'] == 0 else f'FAILED rc={m["exit_code"]}'
        return f'{name:24s} {state:13s} {total:>3d}/{total:<3d} 100.0%  wall {fmt_dt(m.get("wall_s"))}', None
    t = tail(log)
    incs = INC.findall(t)
    inc = int(incs[-1][0]) - 1 if incs else 0          # last increment that converged
    f = F_AIM.findall(t)
    red = f'{(1 - float(f[-1])) * 100:5.1f}%' if f else '   - '
    pct = 100 * inc / total if total else 0
    prev = samples.get(str(rundir))
    rate = None
    if prev and now - prev['t'] > 30 and inc > prev['inc']:
        rate = (inc - prev['inc']) / (now - prev['t'])
    if rate is None:
        started = time.mktime(time.strptime(m['started'][:19], '%Y-%m-%dT%H:%M:%S'))
        rate = inc / (now - started) if inc and now > started else None
    eta = (total - inc) / rate if rate else None
    return f'{name:24s} running  red {red} {inc:>3d}/{total:<3d} {pct:5.1f}%  ETA {fmt_dt(eta)}', {'t': now, 'inc': inc}


def main(roots):
    now = time.time()
    for root in roots:
        root = Path(root).expanduser()
        if not root.is_dir():
            continue
        sfile = root / '.status_samples.json'
        samples = json.loads(sfile.read_text()) if sfile.exists() else {}
        new = {}
        print(f'# {root}')
        for d in sorted(p for p in root.iterdir() if (p / 'load.yaml').exists()):
            line, sample = run_line(d, samples, now)
            print(line)
            if sample:
                # keep the older sample if it is recent, so the rate spans at least ~5 minutes
                old = samples.get(str(d))
                new[str(d)] = old if old and now - old['t'] < 300 and old['inc'] < sample['inc'] else sample
        sfile.write_text(json.dumps(new))


if __name__ == '__main__':
    main(sys.argv[1:] or ['~/runs/multiform/phase0/texture', '~/runs/multiform/phase0/timing'])
