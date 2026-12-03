"""Run manifests: one JSON per run that records every input, code version and output by hash.

Usage (from scripts/run_damask.sh):
    python -m multiform.manifest start <rundir> -- <command ...>
    python -m multiform.manifest finish <rundir> <exit_code>
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import platform
import socket
import subprocess
import sys
from pathlib import Path

INPUTS = ('geom.vti', 'material.yaml', 'load.yaml', 'numerics.yaml', 'case.json')


def sha256(path, chunk=1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(chunk), b''):
            h.update(block)
    return h.hexdigest()


def _run(cmd) -> str:
    try:
        return subprocess.run(cmd, capture_output=True, text=True, check=False).stdout.strip()
    except OSError:
        return ''


def _git(repo: Path) -> dict:
    return {'commit': _run(['git', '-C', str(repo), 'rev-parse', 'HEAD']),
            'dirty': bool(_run(['git', '-C', str(repo), 'status', '--porcelain', '--untracked-files=no']))}


def environment() -> dict:
    env = {'host': socket.gethostname(), 'platform': platform.platform(), 'python': sys.version.split()[0],
           'conda_env': os.environ.get('CONDA_DEFAULT_ENV', ''),
           'OMP_NUM_THREADS': os.environ.get('OMP_NUM_THREADS', '')}
    explicit = _run(['conda', 'list', '--explicit', '--md5'])
    env['conda_explicit_sha256'] = hashlib.sha256(explicit.encode()).hexdigest() if explicit else ''
    try:
        import damask
        env['python_damask'] = damask.__version__
    except ImportError:
        pass
    grid = _run(['which', 'DAMASK_grid'])
    env['DAMASK_grid'] = {'path': grid, 'sha256': sha256(grid) if grid else ''}
    cpu = _run(['bash', '-c', "lscpu | sed -n 's/^Model name: *//p'"])
    env['cpu'] = cpu
    return env


def start(rundir: Path, command: list[str]) -> dict:
    repo = Path(__file__).resolve().parents[2]
    m = {'schema': 'multiform.run-manifest/1',
         'rundir': str(rundir.resolve()),
         'command': command,
         'started': _dt.datetime.now().astimezone().isoformat(timespec='seconds'),
         'inputs': {f: sha256(rundir / f) for f in INPUTS if (rundir / f).exists()},
         'multiform': _git(repo),
         'environment': environment()}
    (rundir / 'manifest.json').write_text(json.dumps(m, indent=2))
    return m


def finish(rundir: Path, exit_code: int) -> dict:
    p = rundir / 'manifest.json'
    m = json.loads(p.read_text())
    t1 = _dt.datetime.now().astimezone()
    m['finished'] = t1.isoformat(timespec='seconds')
    m['wall_s'] = round((t1 - _dt.datetime.fromisoformat(m['started'])).total_seconds(), 1)
    m['exit_code'] = int(exit_code)
    m['outputs'] = {f.name: sha256(f) for f in sorted(rundir.glob('*.hdf5'))}
    p.write_text(json.dumps(m, indent=2))
    return m


if __name__ == '__main__':
    action, rundir = sys.argv[1], Path(sys.argv[2])
    if action == 'start':
        start(rundir, sys.argv[sys.argv.index('--') + 1:] if '--' in sys.argv else [])
    elif action == 'finish':
        finish(rundir, int(sys.argv[3]))
    else:
        raise SystemExit(f'unknown action {action}')
