# Exact Price Source Material Additional

Companion code and data for:

**The exact price of local realism in CHSH experiments: a measurement-dependence–detection
trade-off surface, a moiré phase-locking mechanism that saturates it, and an unmeasured
fringe in the fourfold coincidence sum** — Aaron Alai (2026).

Every numerical claim in the paper is reproducible from the scripts below. Requirements:
Python 3 with numpy and scipy (HiGHS via `scipy.optimize.linprog`). Exact verification
steps use only integer arithmetic and Python's `fractions.Fraction` (plus symbolic
Q(sqrt 2) reconstruction); floating point is used solely to propose candidates. The
Section 7 pipeline is deterministic end to end (seedless T = 0 dynamics); independent
re-executions reproduce every table entry bit-for-bit. Total wall time for the full
Section 7 pipeline is under two hours on a 56-core workstation; the remaining scripts
run in seconds to minutes on commodity hardware.

## Map: paper section → script → claim

### Section 3 — The price surface
- `exact_frontier_lp.py` — the S = 2·sqrt(2) section over the complete 81-strategy
  space (Fig. 1): exact LP values vs. the closed form and the falsified additive
  hypothesis.
- `price_surface_lp_v2.py` — the full surface M(S, eta_eff) on the 32-point grid
  (S in [2.1, 3.4], eta_eff in [0.85, 1]); verifies Eq. (1) to machine precision.
  This is the script named in the paper from v9. It is the same computation as
  `price_surface_lp.py` (the name used through v8, kept here unchanged), but writes
  `price_surface.npz` to the current directory; the older script ends by saving to a
  path that exists only on the machine it was written on.
- `check_issue1_proof_v4.py` — check of the proof of the price-surface theorem
  (paper v9; Conjecture 1 in v1–v8). The proof is due to Viktor Levin, who posted it
  as issue #1 of this repository. Part A: the two facts on the 81 strategies, and that
  the strategies with sum_i t_i = 0 are exactly the seventeen of the paper's classes
  C_1..C_4, D and N. Part B: the three constructions in exact `Fraction` arithmetic at
  5,246 points of 0 <= S <= 4, 0 < eta_eff <= 1, against every constraint of the linear
  program, with each correlator also required to equal sigma_i S/4; includes the six
  points of Corollary 1. Part C: the linear program itself, with the correlators free
  and pinned, at 72 points with eta_eff from 0.30 to 1 and S from 0 to 4 (max
  difference from Eq. (1): 3.6e-16). Part D: unequal efficiencies eta_A, eta_B (extension
  (b) in Sec. 3 of the paper): the bound 6M >= eta_A eta_B (S+2) - 2(eta_A + eta_B) is attained by the
  adjusted construction, exactly, at 686 points where it is positive, and the linear
  program equals max{0, bound/6} at 75 points, zero region included. Part E: correlators
  pinned individually (extension (a) in Sec. 3): the construction is exact at 600 points
  where Eq. (1) is positive, and the linear program with pinned correlators equals
  max{0, Eq. (1) at the largest CHSH combination} at 115 points (40 positive, 15 where
  another sign pattern is the largest, 60 in the zero region). Runs in about 25 seconds;
  `check_issue1_proof_v4_output.txt` is the reference output.
- `md_floor_lp.py` — Hall's floor at eta_eff = 1 for the deterministic sign model
  (the M = (S − 2)/6 edge).

### Section 4 — Exact certification
- `certify_frontier.py` — Theorem 1. Float LP proposes the optimal support; every
  nonzero primal weight and dual multiplier is reconstructed in Q(sqrt 2) and verified
  symbolically. Certifies M(2·sqrt(2), 9/10) = (27·sqrt(2) − 33)/100 with matching
  primal and dual objectives.
- `certify_ladder.py` — Corollary 1. The same pipeline in plain `Fraction` arithmetic
  at the six rational (S, eta_eff) points: 1/60, 1/12, 209/4800, 69/2000, 2489/24000,
  1003/12000.

The certificates are reconstructed and verified in exact arithmetic at runtime: running
these two scripts *is* the certificate check.

### Section 5 — The exact detection sector
- `solve_h_spectral.py` — solves the master equation Cf = cos·Cg in arc form
  (Chebyshev series for h, Gauss–Jacobi(1/2, 1/2) quadrature); residual 1.5e−12,
  correlation match to −cos 2Δ at 4e−11, h(0)/h(1) = 1.17450854538894. Since v4 it
  also emits the exact-profile harmonics of the fourfold sum, R4/mean =
  1 + Σ a_k cos 4kΔ (a_1 = 0.0577, a_2 = 0.0098, a_3 = 0.0031; a_1/a_2 = 5.87;
  12.4% peak-to-peak; R4(0°)/R4(45°) = 1.130; cross-ratio 1.278; R4(22.5°) = 0.991
  of the mean), saved as `fringe_harmonics.npy`. Run `sqrt_law_test.py` first: the
  solver warm-starts from its `sqrt_law_h.npz`.
- `detection_profile_solve.py` — the direct solve for the smooth profile
  D(m) = sqrt(m)·h(m) with independent Monte Carlo verification.
- `sqrt_law_test.py` — numerical verification of the sqrt(m) edge law (Lemma 1).

### Section 6 — Squares, spheres, impossibility
- `tsirelson_pinning.py` — the adversarial check: 300 random positive harmonic
  mixtures with CHSH angles optimized against the bound; max never exceeds
  2·sqrt(2). Also demonstrates the positive-definite ⇒ Gram-function route.
- `pearle_band_solve.py` — the hard edge-band model reaching S = 4 with 48%
  coincidence-rate modulation (super-quantum postselection is purchased with
  angle-dependent rates).

### Section 7 — Moiré phase locking (the mechanism)
- `breed_t0.py` — greedy selection of the interaction weights (23 active beat terms)
  under the faithfulness objective. Emits `greedy_results.json`.
- `flight_time.py` — the uniform-register price table. `NANG=41` and the tolerance
  sweep `EPS` (env vars) reproduce the table
  (eps = 0.10 / 0.05 / 0.02 / 0.01 → 1.000 / 1.015 / 1.235 / 1.375). With the
  constraint grid set to [2°, 178°] it is the second, independently coded solver
  cross-validating 1.375 at eps = 0.01.
- `extract_pattern.py` — re-solves at eps = 0.01 and emits the residual-pattern
  fingerprint of Fig. 3 (`pattern.json`).
- `orchestra.py` — the detection-composition scan D_alpha = (1 − alpha) + alpha·D*:
  register price at alpha = 0 (independently recovering the eps = 0.02 price,
  M = 0.17048), M = 0 at eta_eff = 0.797 at alpha = 1.
- `flight_time_dt.py`, `extract_pattern_dt.py` — timestep-robustness variants
  (`DT` env var): DT = 0.004 → 1.375, DT = 0.002 → 1.345, first-order
  extrapolation ≈ 1.32, as quoted in the paper.
- `slice_check.py` — the adversarial covariance test: evaluates the eps = 0.01
  solution (from `pattern.json`) on the unconstrained a = 45° slice; residuals up
  to 0.065, as stated in Sec. 7.
- `greedy_results.json` — output of `breed_t0.py`, consumed downstream.
- `pattern.json` — reference copy of the Fig. 3 fingerprint emitted by
  `extract_pattern.py`.

### Section 8 — The guilt trade-off
- `guilt_tradeoff.py` — minimal measurement dependence vs. fourfold-sum anisotropy
  along the interpolating detection family (Fig. 4); the delta_f < 2% / 1% / 0.5%
  → 45% / 68% / 80%-of-floor bounds.

### Section 10 — The factorization-vetoed protocol
- `protocol_sim.py` — the settings-torus mock experiment (Fig. 5): factorizable
  apparatus ripple confined to the log-Fourier axes, physical signal on the
  anti-diagonal pixels, null recovery (0.001 ± 0.015)% with Poisson noise at
  1e6 counts per point.
- `../settings_torus_brief_and_code/protocol_sensitivity_v2_2.py` — the v4 protocol
  script named in the paper: outcome-dependent channel efficiencies, Poisson singles,
  the uncalibrated and singles-calibrated (2,−2) estimators, the two-setting
  cross-ratio (Design A), the imbalance nulls including the equal-phase case, and the
  coincidence-marginal check. See the README in that directory.

## data/ — reference outputs

Saved outputs from the author's runs, so results can be diffed without re-running:
- `exact_frontier.npz`, `price_surface.npz` — Sec. 3 LP values.
- `detection_profile.npz`, `h_spectral.npz`, `sqrt_law_h.npz`, `fringe_harmonics.npy` — Sec. 5 solutions and the exact-profile harmonics.
- `pearle_band_solution.npz` — Sec. 6 edge-band model.

## Note on provenance

The detection structure investigated here was originally suggested by a beat-pattern
(moiré) heuristic; none of the results depend on it. See Sec. 11 of the paper.


## 9/16/2026  Malus Check
malus_check.py — Malus's law as an independent bound on the static detection sector (added Sept 16, 2026). The detection profile of Sec. 5 was solved against the singlet correlation only. This script asks whether the same profile reproduces Malus's law (transmission cos²θ) for one photon through two sequential polarizers, in the static-hidden-phase class of Sec. 5 (λ fixed per event; analyzer routes by sgn cos 2(λ−a); click probability D(m), m = |cos 2(λ−a)|). The paper does not define a compound station, so both natural completions are run: D applied once at the final detector with lossless polarizers (variant 1), and D applied at each polarizer (variant 2). Result: the solved profile D = √m h(m) deviates from cos²θ by up to 5.3% (variant 1, near 67.5°) and 7.4% (variant 2, near 31°), while reproducing the singlet exactly (E(22.5°) = −0.7071, S = 2√2) with the 12.4% fourfold-sum modulation. Conversely, D(m) = m reproduces Malus exactly in variant 1 — an analytic identity, ∫ cos 2(λ−θ) dλ over the overlap of the two pass-bands equals cos²θ — but yields a super-quantum singlet (E(22.5°) = −0.88, S ≈ 3.52) with 36% rate modulation. The incompatibility is an edge-exponent conflict: Lemma 1 forces D ~ √m at m → 0 for the singlet, while Malus's quadratic zero at 90° forces D ~ m in variant 1. Since Malus's law is measured far below the percent level, no static profile in this class is a faithful single-photon account; the α = 1 corner of the detection–measurement-dependence dial in Sec. 7 is closed by polarimetry independently of the fourfold-sum protocol. (As of v4 the paper no longer claims that flatness forces measurement dependence — flat-rate local detection models outside the Sec. 5 class exist, Larsson 1999 — so this closes the solved profile's corner, not the detection route in general.) This does not touch Hall's floor, Proposition 1, or the observable itself, and it says nothing about the dynamical mechanism of Sec. 7, in which λ is re-quenched at a lock; the sequential-polarizer prediction of that mechanism is the natural next computation. Reproduced bit-for-bit on two machines (single-instance derivation, cold-run on the 56-core workstation the same evening). Requires data/h_spectral.npz.
