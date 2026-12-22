# Phase 37 / W4 — coset-simplex P9 search beyond uniform crystals

**Worker:** `c7-pod-s/c7-s-w4` (task-180, tree-6be26c8968d658d3)
**Write scope:** `runs/phase37/pod_s_spectral/w4_other_P9/` only.

## 0. Bottom line

- Implemented coset-simplex P9 evaluator for fixed n9 hitting K:
  `p(x)=q(Kx)/|K⊥|`, q∈Δ(F7³) (343 cosets); any q gives a feasible P9 point
  (Fourier support⊂K⊂A9, Wp=θ^-9 1). Evaluator builds row kernel over
  `D9∩K⊥` syndromes and computes R2/Rphi/RJ/Rfull exactly for sparse q.
  Baseline q=δ0 reproduces n9 best `.006290758767102833` / Rphi
  `.516431574789006` exactly.
- Searched **5,730 coset-simplex points** (no drop/negative):
  - K0=n9bestR2: 3078 single-coset mixtures `(1−ε)δ0+εδ_c` for all342
    c and9 ε∈[1e-5,.5] — all increased R2/Rphi; best R2 `.006311023178`
    at c=154,ε=1e-5 (baseline `.006290758767` unchanged);
  - 300 random sparse q supports2–6 / Dirichlet weights + perturbations of
    δ0 for K0 — no improvement; best remains baseline.
  - K1=n9bestRphi: 300 random sparse q +2052 single-coset mixtures — no
    improvement; best remains baseline R2 `.261451487651`, Rphi
    `.429682791149`.
- **No R2 below `.006290758767`, no Rphi below `.429682791149`, no R2≤0 or
  Rphi≤0.** Coset translates/mixtures within the same K are covered by q.
- Not covered: mixtures of crystals with **different** K (support union
  235k rows, exact evaluation costly); left as obstruction/coverage gap.
  No finite-only Θ(C7) claim.

## 1. Coset-simplex structure

K 3×9 hitting, H=K⊥ (dim6), quotient F7^9/H≅F7³ via `Kx`; coset c has size
|H|=117649. `p(x)=q(Kx)/|H|` has Fourier support⊂K, hence `p∈P9` for any
q∈Δ343. Row conditional for X coset a:
`P(d) ∝ q_{a+Kd} u1^{a(d)}`, d∈D9 (dense19,683; precompute syndrome groups
`s↦{d∈D9:Kd=s}`), normalization constant same all a; sequential prefix
recursion over d gives C_i/Elog/Ephi; average over cosets a with weight q_a.
Baseline q=δ0 = uniform K⊥.

Per-coset `q=δ_c` is a translate of the crystal; general sparse q= mixtures
of coset translates (overlapping supports), stronger than pure two-crystal
mixtures within same K.

## 2. Results

| family | points tested | best R2 | best R_phi | notes |
|---|---:|---:|---:|---|
| K0 single-coset grid | 3078 | .006311023178 | .516487096770 | all > baseline |
| K0 random sparse q | 300 | .006290758767 | .516431574789 | baseline |
| K1 random sparse q | 300 | .261451487651 | .429682791149 | baseline |
| K1 single-coset grid | 2052 | .261451487651 | .429682791149 | baseline |
| **K0 baseline** | — | **.006290758767** | .516431574789 | D39,E2.801243956,RJ−.020822570 |
| **K1 baseline** | — | .261451487651 | **.429682791149** | n9 Rphi min |

K0 single-coset grid best R2 `.00631102318` at `(c=154, ε=1e-5)` > baseline;
best Rphi `.51648709677` at `(c=193, ε=1e-5)` > baseline. Linear response
near δ0 is positive for all342 cosets tested; q=δ0 is a strict local min along
all coset directions for both R2/Rphi at K0, and same at K1.

## 3. Coverage / obstruction

- Coset-simplex covers all `p` constant on K⊥ cosets (any q) for K0/K1,
  including dense/convex translations; our search sparse + single-coset
  directions; dense q not exhaustively optimized (343-dim).
- Different-K crystal mixtures `(1−t)pK0+t pK1` are feasible P9 but their
  union support has ~235k states and per-row conditional lists ~100 d's;
  exact evaluation was not completed here (coverage gap). Gradient directions
  from K0 to K1 might escape local min; no data.
- No R2≤0/Rphi≤0 found; baseline remains best known n9 crystals/coset
  translates; no finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_coset_eval.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_s_spectral/w4_other_P9/scripts/01_coset_eval.py>)
- [scripts/02_single_coset_scan.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_s_spectral/w4_other_P9/scripts/02_single_coset_scan.py>)
- [scripts/03_random_q_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_s_spectral/w4_other_P9/scripts/03_random_q_search.py>)
- [outputs/02_single_coset_scan.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_s_spectral/w4_other_P9/outputs/02_single_coset_scan.json>)
- [outputs/03_random_q.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_s_spectral/w4_other_P9/outputs/03_random_q.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_s_spectral/w4_other_P9/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
