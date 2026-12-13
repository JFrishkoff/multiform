# Phase 0 V&V — toolchain, reproducibility, and a published rolling-texture result

Plan reference: roadmap Phase 0 and gate G0 in "Multiscale Deformation Processing Simulator:
Architecture, Roadmap and V&V Plan".

| Item | Evidence | Verdict |
| --- | --- | --- |
| Solver regression suites (MOOSE, DAMASK) | [regression.md](regression.md) | pass (PRISMS-Plasticity deferred) |
| Repository, CI, tiny DAMASK job, run manifests | `tests/test_solver_smoke.py`, `.github/workflows/ci.yml` | see below |
| Reproduce a published DAMASK-class rolling texture | this file, section "Texture benchmark" | see "Results" |
| Wall time, 16³ and 32³ RVE to 70% on 1/2/4/6 ranks | this file, section "Timing" | see "Results" |

## Texture benchmark: plane-strain compression of AA1200 aluminium

### Reference

B. Liu, D. Raabe, F. Roters, P. Eisenlohr, R.A. Lebensohn, "Comparison of finite element and fast
Fourier transform crystal plasticity solvers for texture prediction", *Modelling Simul. Mater. Sci.
Eng.* 18 (2010) 085005, doi:10.1088/0965-0393/18/8/085005 (read from the MPIE-hosted PDF).

Why this paper: it is a full-field FFT crystal-plasticity (CPFFT) plane-strain-compression study of
commercially pure Al from the DAMASK group, it states its constitutive parameters, and it plots the
β-fibre at 40, 63, 86, 95 and 98% reduction for CPFFT at two resolutions, for the Taylor model, and for
experiment (AA1200, after Li, Van Houtte and Kalidindi, *MSMSE* 12 (2004) 845). That gives three
comparisons from one source: code to code (same model class), model to experiment, and the textbook
ranking of Taylor against full-field models.

Reference curves were digitized by eye from the figures (±0.5 m.r.d.):
[reference/liu2010_digitized.csv](reference/liu2010_digitized.csv). The authors' data files were not
available.

### Model (what we match and what we cannot)

| | Liu et al. (2010) CPFFT | This work (DAMASK 3.1.0 grid solver) |
| --- | --- | --- |
| Grains | 1024 | 1024, periodic Voronoi |
| Resolution | 8×8×16 (1 point/grain) and 16×16×32 (8 points/grain) | same two grids |
| Starting texture | Cube with scatter about RD toward Goss (figure only) | parametric Cube + Cube-RD fibre + random, fitted to their 0% Cube-RD fibre ([fit](../../materials/texture_cube_rd_liu2010.json), rms 0.28 m.r.d.) |
| Grain arrangement | not given | random (Voronoi seeds), 3–5 seeds |
| Constitutive law | rigid-viscoplastic, power law m = 0.1, Brown-type hardening, h0 = 400 MPa, τs = 90 MPa, a = 2.25, q = 1 | elasto-viscoplastic `phenopowerlaw`, same n = 10, h0, ξ∞, a, all latent ratios 1; ξ0 = 30 MPa read off their Fig. 2; Al cubic elasticity |
| Loading | velocity gradient, plane strain, ε̇ along ND | L_zz prescribed, L_yy = 0, σ_xx = 0, no shear or spin, ε̇ = 10⁻³ s⁻¹; Δε ≈ 0.01 per increment (8×8×16, Taylor) or 0.02 (16×16×32) |
| ODF | harmonic series, 7° Gaussian smoothing | kernel estimate, K = exp(−ω²/ψ0²), ψ0 = 7°, orthorhombic sample symmetry |
| β-fibre | skeleton line, φ2 = 45–90° | skeleton line: max of f over φ1 ∈ [25, 90]°, Φ ∈ [20, 60]° per φ2 |

Taylor reference: DAMASK `isostrain` homogenization of the same 1024 starting orientations. Liu's
Taylor curve (their Fig. 4b) comes from Li et al. (2004) with that paper's own settings, so the Taylor
comparison is qualitative only.

Known differences that limit agreement: unknown grain arrangement, approximate starting texture (our
0% β-fibre skeleton reads about 3–4.5 m.r.d. against their 1.9, see the fit file), elasticity in DAMASK,
assumed ξ0, kernel versus truncated-series ODF (series truncation lowers sharp peaks), digitizing error.

### Pass criteria (fixed on 2026-12-02 before any result was looked at)

NMAD (normalized mean absolute deviation) between two β-fibres on φ2 = 45, 50, …, 90°:
NMAD = mean|f − f_ref| / mean f_ref. Criteria apply to the mean over seeds; seed scatter is reported.

| ID | Check | Criterion |
| --- | --- | --- |
| T-1 | Code to code: β-fibre of fft8 vs Liu CPFFT 8192 FP (Fig. 5c) and fft1 vs 1024 FP (Fig. 5b) | NMAD ≤ 0.25 at 86, 95, 98%; NMAD ≤ 0.35 at 40, 63%; φ2 of the fibre maximum within ±10° at 86–98% |
| T-2 | Code to code: Cube-RD fibre vs Liu Figs. 6b/6c | mean \|Δf\| ≤ 1.5 m.r.d. at every reduction |
| T-3 | Model to experiment: fft8 β-fibre vs AA1200 (Fig. 4a) | NMAD ≤ 0.30 at 86, 95, 98% |
| T-4 | Textbook ranking: full field beats Taylor against experiment | at 95 and 98%: NMAD(fft8) < NMAD(Taylor); Taylor maximum at φ2 ≤ 50° (Copper) with f(90°)/f_max ≤ 0.30; fft8 f(90°)/f_max ≥ 0.35 |
| T-5 | Resolution insensitivity (Liu's finding for CPFFT) | NMAD(fft1 vs fft8) ≤ 0.15 at 86–98% |
| T-6 | Textbook rolling texture from a random start (fft1_random, 95%) | Copper + S + Brass within 15° ≥ 40% of volume; Cube ≤ its random-texture share (2.3%) |
| N-1 | Numerics: every run reaches 98%; thickness at each output equals the target; plastic incompressibility | \|h/h0 − (1 − r)\| ≤ 10⁻⁶; \|det F − 1\| ≤ 5×10⁻³ |
| N-2 | Numerics: solver and increment size do not change the texture (fft1 seed 1: polarization solver at Δε = 0.02 vs basic at Δε = 0.01) | NMAD ≤ 0.10 at 86–98% |

Change log for this protocol (all before any texture result was looked at):
- 2026-12-02 01:55: the 16×16×32 runs switched from `spectral_basic` at Δε = 0.01 to `spectral_polarization`
  at Δε = 0.02, because the first runs needed about 100 s per increment (about 11 h per run). N-2 was added
  to measure the effect of that change. The random-start run (T-6) moved from 16×16×32 to 8×8×16 for the
  same reason. Nothing else changed.
- 2026-12-04, **after** the first results had been seen: the first set of full-field runs failed numerically.
  On the fixed reference grid the iterations per increment rose steadily (16×16×32: 33 at increment 5,
  206 at increment 55). The 8×8×16 `spectral_basic` runs aborted at 54–60% reduction. The
  `spectral_polarization` runs diverged at about 65–70% and kept "converging" on NaN fields to the end.
  Those results are void, apart from the Taylor runs, which reached 98% and pass N-1. Change: every
  full-field run is now split into stages that end every 40% of thickness reduction (8 stages to 98%).
  After each stage the deformed RVE is mapped onto a new regular grid (`damask.grid_filters.regrid`) with
  near-cubic voxels and the same number of points. Orientation and slip resistance are carried over per
  point (ξ binned into 16 phases, bin width < 1 MPa). Elastic stresses are not carried over. Each stage
  is checked for finite fields and |det F̄ − 1| ≤ 5×10⁻³ before the next one starts
  (`scripts/run_staged.py`, `src/multiform/regrid.py`). Pass criteria are unchanged.
  Known side effect: nearest-point remapping does not keep every point. In the 8×8×16 test, 74% of the
  old points were sampled at the first regrid, so with one point per grain some grains are lost or
  duplicated at each regrid. That adds sampling noise to fft1, which T-5 will show. Test, 8×8×16,
  seed 1, to 63%: iterations per increment went from 22 at the end of stage 1 back to 13–14 after the
  regrid.

Why these tolerances: the code-to-code band (25%) has to absorb digitizing (about 3–5% at high
reductions), the unknown grain arrangement and starting texture, ODF estimator differences, and the
elastic versus rigid formulation. The experimental band is wider (30%) because the measured ODF also
carries sample and measurement effects. T-4 and T-6 test the qualitative facts every textbook states.

### Results (regridded runs, 2026-12-05)

Runs: `~/runs/multiform/phase0/texture_regrid` (8 stages of 40% reduction each; every stage end passed its
finite-field and |det F̄ − 1| ≤ 5×10⁻³ check). Taylor runs from the first set, unchanged.
Numbers: [results/summary.json](results/summary.json), [results/fibres.csv](results/fibres.csv),
[results/compare.log](results/compare.log). Figures: [β-fibre](results/beta_fibre.png),
[Cube-RD fibre](results/cube_rd_fibre.png), [components](results/component_fractions.png),
[stress-strain](results/stress_strain.png).

![beta fibre](results/beta_fibre.png)

| ID | Verdict | Values |
| --- | --- | --- |
| T-1 code to code, β-fibre | **fail** | fft8 NMAD 0.43 / 0.19 / 0.27 / 0.33 / 0.36 at 40 / 63 / 86 / 95 / 98% (limits 0.35, 0.35, 0.25, 0.25, 0.25); peak φ2 off by 15–30°. fft1: 0.37 / 0.29 / 0.30 / 0.34 / 0.25 |
| T-2 code to code, Cube-RD fibre | pass except fft1 at 86% | fft8 mean \|Δf\| 0.35–0.87; fft1 0.17–1.03, and 1.76 at 86% |
| T-3 model to experiment | **fail** | fft8 NMAD 0.31 / 0.39 / 0.45 at 86 / 95 / 98% (limit 0.30) |
| T-4 full field beats Taylor | **fail** | NMAD vs experiment, fft8 vs Taylor: 0.385 vs 0.392 at 95%, 0.45 vs 0.41 at 98%. Taylor peak at φ2 = 55° at 95% (limit ≤ 50°), Brass ratio 0.37 (limit ≤ 0.30); it passes both at 98% |
| T-5 resolution insensitivity | pass | fft1 vs fft8 NMAD 0.067 / 0.054 / 0.14 at 86 / 95 / 98% |
| T-6 rolling texture from random start | pass | Cu + S + Brass 72%, Cube 0.24% (random share 2.3%) |
| N-1 numerics | pass as intended; **fails as computed** for the regridded runs | All runs reach 98% and thickness is exact (error < 10⁻¹⁴). Per stage, \|det F̄ − 1\| = 0.0015–0.002 (pass). The analysis multiplies the stage determinants, which gives 0.013–0.020. That product also accumulates the elastic volume change of every stage, and the regrid releases that change, so it overstates the error. The criterion is left as written and the reading is recorded here |
| N-2 solver and increment | pass | NMAD 0.036 / 0.023 / 0.069 at 86 / 95 / 98% |

What the comparison shows:
- The full-field texture develops the right components. It matches Liu's at 63% and is insensitive
  to resolution and to the solver, as Liu found. From a random start it gives the textbook β-fibre.
- At 86–98% it is weaker than Liu's CPFFT and the experiment (maximum about 13.6 against about 20 m.r.d.
  at 98%). It also peaks at Copper (φ2 = 45°) and not near S (φ2 ≈ 60–65°), so it is closer in shape
  to a weakened Taylor texture than to Liu's full-field result.
- Our Taylor reference reproduces the Li/Liu Taylor curve qualitatively: Copper peak, low Brass,
  about 35 m.r.d. at 98%.

Candidate causes, not yet tested: the starting texture (our 0% β-skeleton reads 3–4.5 m.r.d. against
Liu's 1.9); regrid sampling (about a quarter of points are not resampled at each of 7 regrids); dropping
elastic stresses at each regrid; the assumed ξ0; the elastic against rigid-viscoplastic formulation; and
kernel against series ODF (affects peak heights).

Verdict for the texture item of G0: **not reproduced within the pre-registered tolerances** at high
reductions. The qualitative checks (T-5, T-6, N-2) pass.

## Timing

Window study (6 increments to 11.3% reduction, `spectral_polarization`, Δε = 0.02, random texture,
32 points per grain, one job at a time). Data: `~/runs/multiform/phase0/timing/timing.json`.

| Grid | 1 rank | 2 ranks | 4 ranks | 6 ranks | speed-up 6 vs 1 |
| --- | --- | --- | --- | --- | --- |
| 16³ | 654 s | 359 s | 224 s | 203 s | 3.2× |
| 32³ | 5239 s | 2956 s | 1689 s | 1510 s | 3.5× |

Time to 70%: the fixed-grid extrapolation is void, because the full run it used diverged after about
65%. Measured with regridding (16×16×32, 3 runs at the same time, 2 ranks each): 40% in 66 min, and all
8 stages to 98% in 3 h 37 min. A staged 16³ run to 70% on 6 ranks, alone on the machine, took
1092 s = 18 min (stages: 614 + 367 + 111 s). For 32³ on 6 ranks, scaling by the window ratio
(1510/203 = 7.4) gives about 2.3 h. This is an estimate, not measured. The first attempt of the
16³ run stopped when the regrid gave 10 z-slabs for 6 ranks; `regrid._cells_for` now rounds cells_z
to a multiple of the rank count.

## Follow-up: do grains lost at regridding explain the weak texture? (2026-12-05)

Requested after the results above. Method: `scripts/regrid_grain_audit.py` replays every regrid of
the 8 Cube-RD runs from the stored results. The rebuilt mapping matches the orientations each next
stage started from to 4×10⁻¹⁶. Grain IDs (Voronoi grains of stage 1) are carried through all 7 regrids.
At each regrid it compares the component mix of the old points, the new points and the dropped points,
and the β-fibre just before and just after the regrid. Both are the same instant of deformation, so any
difference comes from the remapping alone. Data: [results/regrid_audit.csv](results/regrid_audit.csv).

| | 16×16×32 (8 pts/grain) | 8×8×16 (1 pt/grain) |
| --- | --- | --- |
| Grains surviving to 98% (of 1024) | 767–834 | 442–470 |
| Volume held by grains lost at one regrid | 0.2–5.5% (largest at the 5th regrid) | up to 25% (1st regrid) |
| β-fibre change across one regrid (NMAD) | 0.009–0.027 | 0.008–0.058 |
| β-fibre maximum before → after, 98% side | 11.61 → 11.69 | 14.00 → 14.01 |
| Component mix of dropped points vs all points | within about 1.5 percentage points | within about 2 points, apart from the few points dropped late |

Conclusion: **lost grains are not the cause.**
- The loss is unbiased, so it adds noise but does not shift the texture.
- No regrid weakens the β-fibre or moves its peak; the gap to Liu is about 30% weaker and peaked at Copper.
- The coarse grid loses more than half its grains, yet it agrees with the fine grid (T-5).
- The β-fibre already misses at 40% (NMAD 0.43), before the first regrid. The failed fixed-grid runs
  gave the same value there, so the difference starts in stage 1.

What this does not test: whether resetting intragranular heterogeneity and elastic stresses at a
regrid changes how the texture evolves afterwards. That needs a controlled rerun (more sampling, or
more frequent regrids). Next suspect: the starting texture.

## Follow-up: does the starting texture explain the gap? (2026-12-13)

Requested after the results above; the pass criteria are unchanged. The original start was fitted
to Liu's 0% Cube-RD fibre only, and its 0% β-fibre is about 2.5 times too strong (NMAD 1.02).
`scripts/fit_initial_texture_joint.py` refits the same five-parameter model (cube + Cube-RD fibre +
random, now with Φ_max free) to both 0% curves of cpfft_8192FP (Figs. 5c and 6c, digitized by eye).
Result: [materials/texture_cube_rd_liu2010_joint.json](../../materials/texture_cube_rd_liu2010_joint.json).
Stage 1 (0 → 40%, before any regrid) of the three 16×16×32 seeds was rerun with the new start
(`scripts/phase0_start_texture_test.sh`); same seeds, solver and increments. Comparison:
`scripts/compare_start_texture.py`, data in [results/start_texture_test.json](results/start_texture_test.json).

| Mean of 3 seeds | β NMAD 0% | β NMAD 40% | Cube-RD mean abs. diff. 40% | β max 40% (Liu 5.2) | β peak φ2 40% (Liu 90°) |
| --- | --- | --- | --- | --- | --- |
| Original start | 1.02 | 0.43 | 0.35 | 6.9 | 70° |
| Joint refit | 0.45 | 0.24 | 0.93 | 5.3 | 70° |

Conclusion: the start explains about half of the 40% β gap. With the refit, T-1 at 40% passes
(0.24 ≤ 0.35) and T-2 at 40% still passes. The β peak stays at φ2 = 70° instead of 90°, so the
peak position is not a start-texture effect. Whether the refit also closes the gap at 86–98% needs
the full 8-stage run with the new start (about 3.6 h).
