#!/usr/bin/env python
"""Phase 0 texture benchmark: aggregate seeds, compare with Liu et al. (2010), evaluate T-1..T-6 and N-1.

Reads <root>/<group>_s<seed>/analysis.json (scripts/analyze_psc.py) and writes into vv/phase0/results/:
summary.json (all numbers and verdicts), fibres.csv, and figures (beta fibre, Cube-RD fibre,
component fractions, stress-strain).
Usage: python scripts/phase0_compare.py [root]   (default ~/runs/multiform/phase0/texture)
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT_REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT_REPO / 'src'))
from multiform.reference import load_fibres  # noqa: E402

RUNS = Path(sys.argv[1]).expanduser() if len(sys.argv) > 1 else Path.home() / 'runs/multiform/phase0/texture'
OUT = ROOT_REPO / 'vv' / 'phase0' / 'results'
OUT.mkdir(parents=True, exist_ok=True)
REDS = [0.40, 0.63, 0.86, 0.95, 0.98]
HIGH = [0.86, 0.95, 0.98]
ref = load_fibres()

# ------------------------------------------------------------------ load and aggregate
groups = defaultdict(list)
for a in sorted(RUNS.glob('*/analysis.json')):
    j = json.loads(a.read_text())
    groups[j['run'].rsplit('_s', 1)[0]].append(j)


def by_red(run, red):
    for t in run['targets']:
        if abs(t['reduction_target'] - red) < 1e-9:
            return t
    return None


agg = {}
for g, runs in groups.items():
    agg[g] = {'n_seeds': len(runs), 'runs': [r['run'] for r in runs], 'complete': all(r['complete'] for r in runs)}
    for red in [0.0] + REDS:
        ts = [by_red(r, red) for r in runs]
        ts = [t for t in ts if t is not None]
        if not ts:
            continue
        beta = np.array([t['beta']['f'] for t in ts])
        cube = np.array([t['cubeRD']['f'] for t in ts])
        fr = {k: [t['fractions'][k] for t in ts] for k in ts[0]['fractions']}
        agg[g][red] = {
            'n': len(ts),
            'phi2': ts[0]['beta']['phi2'],
            'beta_mean': beta.mean(0), 'beta_std': beta.std(0),
            'beta_phi1_mean': np.mean([t['beta']['phi1'] for t in ts], 0),
            'beta_Phi_mean': np.mean([t['beta']['Phi'] for t in ts], 0),
            'cubeRD_mean': cube.mean(0), 'cubeRD_std': cube.std(0),
            'fractions_mean': {k: float(np.mean(v)) for k, v in fr.items()},
            'fractions_std': {k: float(np.std(v)) for k, v in fr.items()},
            'thickness_err_max': max(abs((1 - t['reduction_actual']) - (1 - red)) for t in ts),
            'detF_err_max': max(abs(t['det_F'] - 1) for t in ts),
            'sigma_vM_MPa': float(np.mean([t['sigma_vM_MPa'] for t in ts])),
        }


def nmad(f, fref):
    return float(np.mean(np.abs(np.asarray(f) - fref)) / np.mean(fref))


def peak_phi2(phi2, f):
    return float(np.asarray(phi2)[int(np.argmax(f))])


# ------------------------------------------------------------------ criteria
checks, metrics = [], defaultdict(dict)


def check(cid, desc, ok, value):
    checks.append({'id': cid, 'check': desc, 'pass': bool(ok), 'value': value})


pairs = [('fft8_cuberd', 'cpfft_8192FP'), ('fft1_cuberd', 'cpfft_1024FP')]
for grp, src in pairs:
    if grp not in agg:
        continue
    for red in REDS:
        if red not in agg[grp]:
            continue
        a = agg[grp][red]
        phi2_ref, fref = ref[(src, 'beta', red)]
        assert np.allclose(phi2_ref, a['phi2'])
        n = nmad(a['beta_mean'], fref)
        dphi = abs(peak_phi2(a['phi2'], a['beta_mean']) - peak_phi2(phi2_ref, fref))
        metrics[grp][f'nmad_beta_vs_{src}_{red}'] = n
        metrics[grp][f'dphi2_peak_vs_{src}_{red}'] = dphi
        tol = 0.25 if red in HIGH else 0.35
        check('T-1', f'{grp} beta vs {src} at {red:.0%}: NMAD <= {tol}' + (', peak phi2 within 10 deg' if red in HIGH else ''),
              n <= tol and (dphi <= 10 if red in HIGH else True), {'nmad': round(n, 3), 'dphi2_peak': dphi})
        Phi_ref, cref = ref[(src, 'cubeRD', red)]
        mad = float(np.mean(np.abs(a['cubeRD_mean'] - cref)))
        metrics[grp][f'mad_cubeRD_vs_{src}_{red}'] = mad
        check('T-2', f'{grp} Cube-RD vs {src} at {red:.0%}: mean |df| <= 1.5', mad <= 1.5, {'mad': round(mad, 2)})

for grp in ('fft8_cuberd', 'taylor_cuberd', 'fft1_cuberd'):
    for red in REDS:
        if grp in agg and red in agg[grp]:
            metrics[grp][f'nmad_beta_vs_experiment_{red}'] = nmad(agg[grp][red]['beta_mean'],
                                                                  ref[('experiment_AA1200', 'beta', red)][1])
if 'fft8_cuberd' in agg:
    for red in HIGH:
        if red in agg['fft8_cuberd']:
            n = metrics['fft8_cuberd'][f'nmad_beta_vs_experiment_{red}']
            check('T-3', f'fft8 beta vs AA1200 experiment at {red:.0%}: NMAD <= 0.30', n <= 0.30, {'nmad': round(n, 3)})

if 'fft8_cuberd' in agg and 'taylor_cuberd' in agg:
    for red in (0.95, 0.98):
        if red not in agg['fft8_cuberd'] or red not in agg['taylor_cuberd']:
            continue
        nf = metrics['fft8_cuberd'][f'nmad_beta_vs_experiment_{red}']
        nt = metrics['taylor_cuberd'][f'nmad_beta_vs_experiment_{red}']
        ft = agg['taylor_cuberd'][red]['beta_mean']
        ff = agg['fft8_cuberd'][red]['beta_mean']
        pt = peak_phi2(agg['taylor_cuberd'][red]['phi2'], ft)
        rt, rf = float(ft[-1] / ft.max()), float(ff[-1] / ff.max())
        check('T-4', f'ranking at {red:.0%}: NMAD fft8 < Taylor; Taylor peak <= 50 deg, f(90)/fmax <= 0.30; fft8 f(90)/fmax >= 0.35',
              nf < nt and pt <= 50 and rt <= 0.30 and rf >= 0.35,
              {'nmad_fft8': round(nf, 3), 'nmad_taylor': round(nt, 3), 'taylor_peak_phi2': pt,
               'taylor_brass_ratio': round(rt, 3), 'fft8_brass_ratio': round(rf, 3)})

if 'fft8_cuberd' in agg and 'fft1_cuberd' in agg:
    for red in HIGH:
        if red in agg['fft8_cuberd'] and red in agg['fft1_cuberd']:
            n = nmad(agg['fft1_cuberd'][red]['beta_mean'], agg['fft8_cuberd'][red]['beta_mean'])
            check('T-5', f'resolution: fft1 vs fft8 beta at {red:.0%}: NMAD <= 0.15', n <= 0.15, {'nmad': round(n, 3)})

if 'fft1_cuberdpolar' in agg and 'fft1_cuberd' in groups:
    s1 = [r for r in groups['fft1_cuberd'] if r['run'].endswith('_s1')]
    for red in HIGH:
        if s1 and red in agg['fft1_cuberdpolar'] and by_red(s1[0], red):
            n = nmad(agg['fft1_cuberdpolar'][red]['beta_mean'], np.array(by_red(s1[0], red)['beta']['f']))
            check('N-2', f'solver/increment: fft1 s1 polar d_eps 0.02 vs basic 0.01 at {red:.0%}: NMAD <= 0.10',
                  n <= 0.10, {'nmad': round(n, 3)})

if 'fft1_random' in agg and 0.95 in agg['fft1_random']:
    fr = agg['fft1_random'][0.95]['fractions_mean']
    beta_sum = fr['Copper'] + fr['S'] + fr['Brass']
    w = np.radians(15.0)
    cube_random = 24 * (w - np.sin(w)) / np.pi
    check('T-6', 'random start at 95%: Cu+S+Brass >= 40%, Cube <= random share',
          beta_sum >= 0.40 and fr['Cube'] <= cube_random,
          {'Cu+S+Brass': round(beta_sum, 3), 'Cube': round(fr['Cube'], 4), 'Cube_random': round(cube_random, 4)})

for g, a in agg.items():
    th = max(a[r]['thickness_err_max'] for r in REDS if r in a)
    dj = max(a[r]['detF_err_max'] for r in REDS if r in a)
    check('N-1', f'{g}: all seeds reach 98%, thickness exact, det F ~ 1', a['complete'] and th <= 1e-6 and dj <= 5e-3,
          {'complete': a['complete'], 'thickness_err_max': th, 'detF_err_max': dj})


# ------------------------------------------------------------------ write
def jsonable(o):
    if isinstance(o, np.ndarray):
        return np.round(o, 3).tolist()
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return round(float(o), 5)
    return o


summary = {'runs_root': str(RUNS), 'checks': checks, 'metrics': metrics, 'aggregate': agg,
           'all_pass': all(c['pass'] for c in checks)}
(OUT / 'summary.json').write_text(json.dumps(jsonable(summary), indent=1))

with open(OUT / 'fibres.csv', 'w') as fh:
    fh.write('group,fibre,reduction,n_seeds,' + ','.join(f'a{a:g}' for a in range(45, 91, 5)) + ',std...\n')
    for g, a in agg.items():
        for red in [0.0] + REDS:
            if red in a:
                fh.write(f"{g},beta,{red},{a[red]['n']}," + ','.join(f'{v:.2f}' for v in a[red]['beta_mean']) + ','
                         + ','.join(f'{v:.2f}' for v in a[red]['beta_std']) + '\n')
    for g, a in agg.items():
        for red in [0.0] + REDS:
            if red in a:
                fh.write(f"{g},cubeRD(Phi0-45),{red},{a[red]['n']}," + ','.join(f'{v:.2f}' for v in a[red]['cubeRD_mean'])
                         + ',' + ','.join(f'{v:.2f}' for v in a[red]['cubeRD_std']) + '\n')

for c in checks:
    print(('PASS ' if c['pass'] else 'FAIL ') + c['id'], c['check'], c['value'])
print('ALL PASS' if summary['all_pass'] else 'SOME CHECKS FAIL')

# ------------------------------------------------------------------ figures
import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

COL = {0.40: '#7aa6c2', 0.63: '#4a7fa8', 0.86: '#2c5d8a', 0.95: '#c0612b', 0.98: '#8a2c1c'}
phi2 = np.arange(45, 91, 5)


def panel(ax, title, curves, ylim):
    for red, (f, s, style) in curves.items():
        ax.plot(phi2, f, style, color=COL[red], label=f'{red:.0%}', ms=4, lw=1.5)
        if s is not None:
            ax.fill_between(phi2, f - s, f + s, color=COL[red], alpha=0.15, lw=0)
    ax.set_title(title, fontsize=10)
    ax.set_xlabel('φ2 (°)')
    ax.set_xticks([45, 60, 75, 90])
    ax.set_ylim(*ylim)
    ax.grid(alpha=0.3)


cols = [('Experiment AA1200\n(Liu 2010 Fig. 4a)', 'ref', 'experiment_AA1200'),
        ('Liu CPFFT 8 pts/grain\n(Fig. 5c)', 'ref', 'cpfft_8192FP'),
        ('This work: DAMASK FFT\n8 pts/grain (mean ± sd)', 'agg', 'fft8_cuberd'),
        ('This work: DAMASK FFT\n1 pt/grain', 'agg', 'fft1_cuberd'),
        ('This work: DAMASK Taylor\n(isostrain)', 'agg', 'taylor_cuberd'),
        ('Liu/Li Taylor\n(Fig. 4b)', 'ref', 'taylor_Li2004')]
fig, axes = plt.subplots(1, len(cols), figsize=(3.0 * len(cols), 3.6), sharey=False)
for ax, (title, kind, key) in zip(axes, cols):
    curves = {}
    for red in REDS:
        if kind == 'ref':
            curves[red] = (ref[(key, 'beta', red)][1], None, 'o-')
        elif key in agg and red in agg[key]:
            curves[red] = (agg[key][red]['beta_mean'], agg[key][red]['beta_std'], 's-')
    panel(ax, title, curves, (0, 36 if 'aylor' in title else 26))
axes[0].set_ylabel('f(g) on β-fibre skeleton (m.r.d.)')
axes[-1].legend(title='reduction', fontsize=8)
fig.tight_layout()
fig.savefig(OUT / 'beta_fibre.png', dpi=150)

fig, axes = plt.subplots(1, 3, figsize=(10, 3.4))
Phi = np.arange(0, 46, 5)
for ax, (title, kind, key) in zip(axes, [('Liu CPFFT 8 pts/grain (Fig. 6c)', 'ref', 'cpfft_8192FP'),
                                         ('This work: FFT 8 pts/grain', 'agg', 'fft8_cuberd'),
                                         ('This work: FFT 1 pt/grain', 'agg', 'fft1_cuberd')]):
    for red in [0.0] + REDS:
        c = COL.get(red, 'k')
        if kind == 'ref':
            ax.plot(Phi, ref[(key, 'cubeRD', red)][1], 'o-', color=c, ms=4, label=f'{red:.0%}')
        elif key in agg and red in agg[key]:
            ax.plot(Phi, agg[key][red]['cubeRD_mean'], 's-', color=c, ms=4, label=f'{red:.0%}')
    ax.set_title(title, fontsize=10)
    ax.set_xlabel('Φ (°), φ1 = φ2 = 0 (Cube → Goss)')
    ax.set_ylim(0, 20)
    ax.grid(alpha=0.3)
axes[0].set_ylabel('f(g) (m.r.d.)')
axes[-1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / 'cube_rd_fibre.png', dpi=150)

fig, axes = plt.subplots(1, 2, figsize=(9, 3.4))
for ax, key in zip(axes, ['fft8_cuberd', 'taylor_cuberd']):
    if key not in agg:
        continue
    reds = [r for r in [0.0] + REDS if r in agg[key]]
    for comp, c in [('Copper', '#8a2c1c'), ('S', '#c0612b'), ('Brass', '#2c5d8a'), ('Goss', '#7a9a3a'), ('Cube', '#555555')]:
        ax.errorbar([100 * r for r in reds], [100 * agg[key][r]['fractions_mean'][comp] for r in reds],
                    yerr=[100 * agg[key][r]['fractions_std'][comp] for r in reds], marker='o', ms=4, color=c, label=comp,
                    capsize=2)
    ax.set_title(f'{key}: component volume fractions (15°)', fontsize=10)
    ax.set_xlabel('thickness reduction (%)')
    ax.set_ylabel('volume fraction (%)')
    ax.grid(alpha=0.3)
axes[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / 'component_fractions.png', dpi=150)

fig, ax = plt.subplots(figsize=(5, 3.4))
for key, c in [('fft8_cuberd', '#2c5d8a'), ('fft1_cuberd', '#7aa6c2'), ('taylor_cuberd', '#8a2c1c'), ('fft1_random', '#7a9a3a')]:
    for i, r in enumerate(groups.get(key, [])):
        ax.plot(r['curve']['eps_vM'], r['curve']['sigma_vM_MPa'], color=c, lw=1, label=key if i == 0 else None)
ax.set_xlabel('von Mises strain')
ax.set_ylabel('von Mises stress (MPa)')
ax.grid(alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / 'stress_strain.png', dpi=150)
print('figures written to', OUT)
