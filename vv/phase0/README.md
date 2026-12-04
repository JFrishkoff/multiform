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

### Results

(filled in from `scripts/phase0_compare.py` once the runs finish)

## Timing

(filled in from `scripts/timing_study.sh`)
