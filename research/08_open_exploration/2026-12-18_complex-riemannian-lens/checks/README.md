# Scripts of the complex-riemannian-lens campaign

Every script in `checks/` (the seats' computations) and `verify/` (the independent verifiers) is listed below with the claims it checks. Claim ids are those of `../README.md` and the seat files.

**How to run.** From the repository root, CPU only:

```
PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch CUDA_VISIBLE_DEVICES= \
  /home/callard/shannon/.venv/bin/python -B -W error research/08_open_exploration/2026-12-18_complex-riemannian-lens/<folder>/<script>.py
```

- Scripts find their own data relative to their location, so they can be run from any directory. Some read data from sibling campaigns (`../2026-12-18_m3-low-branch-search/checks/c1_exact_check.py`, `../2026-12-18_s-profiles/checks/profiles.json`, `../../07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE4/W4_C1N3.md`); those must be present.
- Output column: **stdout** means the script prints its log, which is kept as `<script>.out.txt` by redirecting (`> <script>.out.txt`); **+ json** means it also writes `<script>.json` next to itself; **self** means it writes its own `.out.txt` (and `.json` if listed).
- Running a script overwrites its outputs in place. Files ending in `lib.py` are helper modules; they are imported, not run.
- Known run times: the temporal seat's scripts take under 15 minutes in total; each temporal verifier script under 4 minutes; the six complex verifier scripts about 6 minutes together. The others were not timed.

## `checks/` — the seats' scripts

**Temporal seat** (`../seats/temporal.md`). Run in this order; later scripts read earlier JSON.

| Script | What it checks | Output |
| :--- | :--- | :--- |
| `temporal_lib.py` | helper: W, KKT points, runs, K_T, C1 from the W4_C1N3 definition | — |
| `temporal_paths_sympy.py` | TMP-1, 2, 3, 4, 5, 21: path and cycle determinants, Möbius pivots, orders N^{k+1} = −I, the golden window (23 exact SymPy checks) | stdout |
| `temporal_runs.py` | TMP-8, 9: the run-length lemma on every recorded minimiser; the 63-state saddle and the descent to S57g | stdout + json |
| `temporal_shapes2d.py` | TMP-18, 19, 20: thresholds of all shapes with at most 6 cells, slices of recorded points, block Riccati (reads `temporal_runs.json` if present) | stdout + json |
| `temporal_kinks.py` | TMP-13, 14: events of the lowest n = 1 and n = 2 branches (reads `temporal_shapes2d.json` if present) | stdout + json |
| `temporal_kinks_n3.py` | TMP-15, 17: p*'s n = 3 branch followed up and down from 3/5, with its C1 track (reads `temporal_shapes2d.json` and the s-profiles data) | stdout + json |
| `temporal_golden_exact.py` | TMP-10, 11: S57g at 34/55 and at 1/φ, exactly (reads `temporal_runs.json`) | stdout + json |
| `temporal_pinwheel.py` | TMP-11, 12: the n = 2 pinwheel and the pinwheel blocks of p* (reads `temporal_golden_exact.json`) | stdout |
| `temporal_junctions_exact.py` | TMP-16, 25: exact junctions at 1/φ, α and 1/√2, and the zero-sum null vectors of the 2D chains (reads `temporal_kinks_n3.json`) | stdout + json |

**Geometry seat** (`../seats/geometry.md`).

| Script | What it checks | Output |
| :--- | :--- | :--- |
| `geometry_signature.py` | G-1, 2, 3: inertia of I + sA for C₇ and C₅ (exact), tensor-power counts | stdout + json |
| `geometry_onr.py` | G-4, 5, 6: orthonormal representations, handle values, the convex-hull SDP (CLARABEL and SCS), α(C₇²) = 10 | stdout + json |
| `geometry_spacelike.py` | G-7, 9, 11, 12, 14–19: space-like supports, pins, C₉ and C₁₁, p*, the saddle and the 57-state minimum at 34/55, the basin's boundary pin, S20 | stdout + json |
| `geometry_fisher_rao.py` | G-13, 20, 21, 22, 23: Fisher–Rao Hessian, response and second variation, Segre points, multiplicativity | stdout + json |
| `geometry_transfer.py` | G-25, 26: transfer matrices, the ladder, the {p,3} and (2,3,7) tests | stdout + json |
| `geometry_polyplet_pins.py` | G-28: exact zero-sum test for two 2D shapes in ℚ(r) | stdout + json |

**Complex seat** (`../seats/complex.md`). Run `complex_branches_n3.py`, `complex_n2_transitions.py` and `complex_n3_golden57.py` before `complex_coincidences.py` and `complex_singularities.py`.

| Script | What it checks | Output |
| :--- | :--- | :--- |
| `complex_exactlib.py` | helper: multi-modular det, N, weight and slack numerators of a support | — |
| `complex_galois.py` | CX-1, 2, 3, 11: singular points, Galois orbits, the conjugates of ϑ, split primes mod 35, path determinants | stdout + json |
| `complex_branches_n1.py` | CX-4, 6: the exact n = 1 envelope and the bordered identity on all 441 (S, x) pairs | stdout + json |
| `complex_branches_n2.py` | CX-4, 7: S21 and S20 as integer polynomials, the bordered identity at n = 2, the switch point s* | stdout + json |
| `complex_branches_n3.py` | CX-8, 9: S87 as a rational function, its inertia ladder, the Danskin analysis at 1/φ | stdout + json + `complex_branches_n3_polys.json` |
| `complex_n2_transitions.py` | CX-7: the n = 2 event table on [u₁, 1) | stdout + json |
| `complex_n3_golden57.py` | CX-9, 10, 16: S57u, C1 at 34/55, the 63-state saddle, comparison with the subproduct basin | stdout + json |
| `complex_coincidences.py` | CX-7 (§2.3): coincidence loci of neighbouring branch functions (reads the three JSON files above) | stdout + json |
| `complex_leeyang.py` | CX-12, 13: the polymer-gas identity for det W_SS and the zeros of det W_SS | stdout + json |
| `complex_singularities.py` | CX-15: complex zeros and poles of the branch functions, stabilisers (reads `complex_n2_transitions.json`, `complex_n3_golden57.json`) | stdout + json |

## `verify/` — the independent checks

**Temporal verifier** (`temporal_verdicts.md`; shares no code with `checks/temporal_*`).

| Script | What it checks | Output |
| :--- | :--- | :--- |
| `temporal_adv_lib.py` | helper: polynomials over ℚ, number fields with rigorous signs, exact elimination and inertia | — |
| `temporal_adv_paths.py` | TMP-1, 2, 4, 5, 21, 24 | self |
| `temporal_adv_lemma.py` | TMP-6, 7, 8 (n = 1), 22 | self |
| `temporal_adv_points.py` | TMP-8, 9, 10, 11, 16 (at 1/φ), 19, 25 (reads the original supports and, for comparison only, the seat's JSON) | self + json |
| `temporal_adv_n2.py` | TMP-12, 13 | self + json |
| `temporal_adv_n3branch.py` | TMP-15, 16 (at α and 1/√2), 17 | self + json |
| `temporal_adv_shapes.py` | TMP-18, 20 | self + json |

**Geometry verifier** (`geometry_verdicts.md`; shares no code with `checks/geometry_*`).

| Script | What it checks | Output |
| :--- | :--- | :--- |
| `geometry_adv_lib.py` | helper: Fractions, ℚ(√5), ℚ[x]/(f), exact inertia, Bareiss, C1 from its definition | — |
| `geometry_adv_spectral.py` | G-1, 2, 3, 4, 5, 25, 26 | stdout + json |
| `geometry_adv_convex.py` | G-6, 23 | stdout + json |
| `geometry_adv_kkt.py` | G-7, 9, 10, 20, 21, 22 | stdout + json |
| `geometry_adv_n1.py` | G-11, 12, 13 | stdout + json |
| `geometry_adv_n2.py` | G-19, 28 and the census of 2D shapes for G-10 | stdout + json |
| `geometry_adv_n3.py <part>` | G-14 to G-18; run once for each part in {14, 15, 16, 17, 18} and redirect to `geometry_adv_n3_part<part>.out.txt` | stdout + `geometry_adv_n3_part<part>.json` |
| `geometry_adv_counterexamples.py` | the G-22 counterexample, the G-10 diamond, the G-28 attribution | stdout + json |
| `geometry_verify_independent.py` | the geometry seat's own independent check, V1–V6 (numpy, scipy and a hand-written ℚ(√5)) | stdout |

**Complex verifier** (`complex_verdicts.md`; shares no code with `checks/complex_*` or with the seat's own `verify_complex_*.py`).

| Script | What it checks | Output |
| :--- | :--- | :--- |
| `complex_vlib.py` | helper: exponents of W, exact integer determinants and interpolation, ℚ(√5) | — |
| `complex_v_galois.py` | CX-1, 2, 3, 11 | self + json |
| `complex_v_n1.py` | CX-4, 5, 6, 14 | self + json |
| `complex_v_n2.py` | CX-7, 15 (n = 2), 16 | self + json |
| `complex_v_n3.py` | CX-8, 9, 10, 16 (n = 3) | self + json |
| `complex_v_leeyang.py` | CX-12, 13 | self + json |
| `complex_v_zero_n3.py` | CX-13 (the n = 3 zero inside \|s\| < 1/2) and CX-15 (n = 3); run after `complex_v_leeyang.py`, whose JSON it reads | self + json |
| `verify_complex_n1_galois.py` | the complex seat's own independent check of the n = 1 and Galois claims (G1–G3, N1–N3) | stdout |
| `verify_complex_n2_events.py` | the complex seat's own independent check of the n = 2 events (N2a–N2d) | stdout |
| `verify_complex_n3_golden.py` | the complex seat's own independent check at 1/φ and 34/55 (V3a–V3d) | stdout |

**Integrator checks.** The integrator's checks (INT-1 to INT-5 and the re-checks in `../README.md`) were run in memory with `python -B -W error`; they wrote no files.
