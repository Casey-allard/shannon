# Phase 5 / W4 — H3 constant lower bounds and exact certificates

**Worker:** `c7-pod-s/c7-s-w4` (task-74, tree-6be26c8968d658d3)
**Date:** 2026-12-21
**Write scope:** `runs/phase5/pod_s_spectral/w4_h3_cert/` only.

## 0. Bottom line

1. **Q² 21-set independently verified.** Reconstructed Q from scratch; the
   Phase-3 `q2_21set.json` points encode to exactly the recorded 21 indices; all
   **210 pairs** are non-adjacent in `Q⊠Q`; **0 conflicts**. Hence
   `alpha(Q²)≥21`.
2. **H3 constant lower bound.** With the recorded Phase-4 w1 rounded-dual upper
   bound `rho2(Q) ≤ 4.006566105809835` (and `rho2(Q)≥alpha(Q)=4` exact):
   - `C ≥ 21/rho2(Q)² ≥ 21/4.006566105809835²`
     `= 280000000000000000000000000000 / 214034292802989145985882436363`
     `= 1.3082015799109814...` (≥1.3082);
   - using the rounded `4.00657` gives `C ≥ 1.3081990369...`;
   - if `rho2(Q)=4` exactly (numeric evidence) then `C ≥ 21/16 = 1.3125`.
   This already exceeds `theta(Q)/4 = 1.304188688185...`, so H3 with `C≤5/4`
   (or any earlier θ-separation window `C<1.3041887`) is **ruled out**. H3 itself
   remains open; no all-n Theta bound is claimed.
3. **Q³ is weaker:** `alpha(Q³)≥84` gives `C² ≥ 84/rho2(Q)³ ≥ 1.30605765`, hence
   `C ≥ 1.14282879` (or 1.1456439 if rho2(Q)=4).
4. **Candidate graphs:** exact `alpha(G²)` computed for C5, C7, C7bar, C9, C11,
   Petersen, Grötzsch, Grötzsch complement, Paley9=rook3, KG(6,2); Paley13 timed
   out at 45s (not claimed). Only C5 gives a non-Q lower above 1.25:
   `C≥5/4=1.25`; C7 gives 10/9. Counterexamples with `alpha(G²)>alpha(G)²`:
   C5 (5>4), C7 (10>9), C9 (18>16), C11 (27>25), Grötzsch complement (5>4);
   none exceeds the Q² bound even under the optimistic `rho2=alpha` assumption
   (Grötzsch complement would give 5/4=1.25 only, and our theta upper gives
   0.868).
5. **Pair search:** 45 pairs among C5,C7,C7bar,C9,C11,Petersen,Grötzsch,
   Grötzsch complement, Paley9, with exact `alpha(G⊠H)` by MILP. Maximum
   `alpha(G⊠H)/(rho2_upper(G)rho2_upper(H))` is **1.25 at (C5,C5)**; next
   C5×C7=1.1667, C7×C7=1.1111, C7×C7bar=1.1059. **No pair gives >1.3125 or
   >1.3082.** (All other pairs ≤1.0418.)
6. **Unbounded family:** no Phase-5 w2/w1 claimed unbounded H3 lower-bound family
   was present at wrap time. w3 proved only the **upper shape**
   `rho2(G⊠H) ≤ min(|G|/rho2(G), |H|/rho2(H)) rho2(G)rho2(H)` (linear in size,
   not a constant); w1's exhaustive n≤6 census has max square ratio 1.25 and
   pair ratio 1.25. No unbounded lower-bound family is certified here.

## 1. Q² 21-set certificate

Input (read-only):
`runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json`.

- `points` = 21 pairs of Q-vertices; encoded `u*49+v` matches `indices_Q2`
  exactly.
- Rebuilt Q adjacency independently from `S_H=π({-1,0,1}³\{0})`.
- Strong-product adjacency: `(u,v)~(u',v')` iff `(u=u' or u~u')` and
  `(v=v' or v~v')`, distinct.
- Checked all `21·20/2=210` pairs: **0 conflicts**; entries unique. Hence
  `alpha(Q²) ≥ 21`.

Output: [01_q21_and_C_bounds.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/outputs/01_q21_and_C_bounds.json>).

## 2. H3 lower bounds from Q

H3: `rho2(G⊠H) ≤ C rho2(G)rho2(H)` for all G,H. By induction and
`rho2(Q²)≥alpha(Q²)≥21`:

```
21 ≤ rho2(Q²) ≤ C rho2(Q)²      ⇒      C ≥ 21 / rho2(Q)².
```

Recorded Phase-4 w1 data (read-only [summary.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w1_spectral_relaxations/outputs/summary.json>)):
`4 = alpha(Q) ≤ rho2(Q) ≤ 4.006566105809835` (rounded dual blocks: objective
4.00001 + sum-abs-stationarity residual 0.00655610581; min eig 8.24e-6;
numerical Fourier coefficients, **not** an exact rational certificate).
Using it:

| assumption on rho2(Q) | C lower bound |
|---|---:|
| ≤4.006566105809835 (w1 D=1e6 bound) | `280000000000000000000000000000/214034292802989145985882436363` = **1.3082015799109814** |
| ≤4.00657 (rounded) | `210000000000/160526031649` = **1.3081990368962577** |
| =4 exactly (conditional/numeric) | **21/16 = 1.3125** |

`theta(Q)/4 = 5.216754752740535/4 = 1.3041886881851337`. Since
`1.30820158 > 1.30418869`, any H3 constant must satisfy `C≥1.30820` (so
`C≤5/4=1.25` is impossible). No all-n Θ bound follows: H3 is open and only a
lower bound on its possible constant is certified.

**Q³:** `alpha(Q³)≥84` (recorded Phase 3). `84 ≤ rho2(Q³) ≤ C² rho2(Q)³`, so
`C ≥ sqrt(84/rho2(Q)³)`. With `rho2(Q)≤4.0065661`: `C²≥1.3060576517`,
`C≥1.1428287937`; with rho2(Q)=4: `C≥sqrt(21/16)=1.1456439237`. Weaker.

## 3. Candidate alpha(G²) table

All alpha values below are exact HiGHS MILP optima (time limit 30s for G, 45s
for G²; only status-0 optima reported). theta is CLARABEL SDP (numeric upper
bound on rho2 since `rho2≤theta`). `rho2` upper used: exact known for C5,C7;
`alpha` when `theta=alpha` to 1e-5 (sandwich `alpha≤rho2≤theta`); otherwise
`theta` upper only. Thus `C_lower=alpha(G²)/rho2_upper²` is rigorous only
relative to the listed upper bound; entries labelled `theta_upper_only` are
weaker than the optimistic `rho2=alpha` value.

| G | n | α(G) | θ(G) | α(G²) | rho2 upper used (label) | C lower |
|---|---:|---:|---:|---:|---|---:|
| C5 | 5 | 2 | 2.23606798 | **5** | 2 (exact prior) | **1.25** |
| C7 | 7 | 3 | 3.31766721 | **10** | 3 (exact prior) | **1.111111** |
| C7bar | 7 | 2 | 2.10991627 | 4 | θ=2.109916 (theta only) | 0.898524 |
| C9 | 9 | 4 | 4.36008957 | **18** | θ=4.360090 (theta only) | 0.946851 |
| C11 | 11 | 5 | 5.38630291 | **27** | θ=5.386303 (theta only) | 0.930641 |
| Petersen | 10 | 4 | 4.00000001 | 16 | α=4 (theta=alpha) | 1.0 |
| Grötzsch (Mycielski C5) | 11 | 5 | 5.00000002 | 25 | α=5 (theta=alpha) | 1.0 |
| Grötzsch complement | 11 | 2 | 2.39970846 | **5** | θ=2.399708 (theta only) | 0.868266 |
| Paley9 ≅ 3×3 rook | 9 | 3 | 3.00000001 | 9 | α=3 (theta=alpha) | 1.0 |
| Paley13 | 13 | 3 | 3.60555130 | timed out | θ=3.605551 (theta only) | — |
| KG(6,2) | 15 | 5 | 5.00000004 | 25 | α=5 (theta=alpha) | 1.0 |

Notes:
- `alpha(G²)>alpha(G)²` holds for C5 (5/4), C7 (10/9), C9 (18/16), C11 (27/25),
  Grötzsch complement (5/4). Under optimistic `rho2=alpha`, these give C
  lower bounds 1.25, 1.1111, 1.125, 1.08, 1.25 respectively—all below Q's
  1.3082/1.3125.
- C9/C11/Grötzsch complement are non-perfect (theta>alpha); proving rho2=alpha
  would be needed to use their optimistic values; without that only θ upper
  bounds apply. None would beat Q even optimistically.
- Paley13 MILP did not finish within 45s; not claimed. Prior w2 notes
  `alpha(Paley17)=3`, `rho2≈3`, `alpha(Paley29)=4`, `rho2≈4` but no exact
  alpha(G²) here (heavy, not run per wrap-up instruction).
- Calibration anchors: C5 `α=2, rho2=2, α(C5²)=5 ⇒C≥5/4`; G27 `α=6, rho2≈6,
  θ=9` (not used for C because α(G27²) unknown/heavy).

Output: [02_candidate_alpha_squares.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/outputs/02_candidate_alpha_squares.json>).

## 4. Pair search R(G,H)

`R_lower = alpha(G⊠H)/(rho2_upper(G) rho2_upper(H))`, with exact MILP
`alpha(G⊠H)` (25s limit) and the same rho2 labels as above. 45 unordered pairs
among C5, C7, C7bar, C9, C11, Petersen, Grötzsch, Grötzsch complement, Paley9,
C11 with product size ≤121.

Top results:

| pair | α(G⊠H) | R lower |
|---|---:|---:|
| C5×C5 | 5 | **1.25** |
| C5×C7 | 7 | 1.1666667 |
| C7×C7 | 10 | 1.1111111 |
| C7×C7bar | 7 | 1.1058891 |
| C5×Grötzsch_comp | 5 | 1.0417932 |
| C5×C9 | 9 | 1.0320889 |
| C5×C11 | 11 | 1.0211086 |
| all remaining pairs | — | ≤1.0 |

No pair exceeds 1.3125 or 1.3082. Output:
[03_pair_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/outputs/03_pair_search.json>).

## 5. Unbounded family check

- Phase-5 w3 proved only an upper shape:
  `rho2(G⊠H) ≤ min(|G|/rho2(G), |H|/rho2(H)) rho2(G)rho2(H)`, i.e.
  `C(G,H) ≤ min(|G|,|H|)` uniformly; this is not a constant C, and no lower
  unbounded family is proved.
- Phase-5 w1 exhaustive square census n≤6: max `alpha(G²)/alpha(G)² = 1.25`
  (graphs with n=5/6, α=2, α(G²)=5); pair search n≤5 max 1.25; no ratio >1.3125.
- No w2/w1 claimed unbounded lower-bound family was present at wrap time. We
  therefore certify no unbounded family. We note the necessary condition:
  finite-constant H3 implies `sup_G Θ(G)/rho2(G) < ∞` (w3), which remains open.

## 6. Files and reproduction

Scripts:
[01_q21_and_C_bounds.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/scripts/01_q21_and_C_bounds.py>),
[02_candidate_alpha_squares.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/scripts/02_candidate_alpha_squares.py>),
[03_pair_search.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/scripts/03_pair_search.py>),
[04_h3_summary.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/scripts/04_h3_summary.py>).

Outputs:
[01_q21_and_C_bounds.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/outputs/01_q21_and_C_bounds.json>),
[02_candidate_alpha_squares.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/outputs/02_candidate_alpha_squares.json>),
[03_pair_search.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/outputs/03_pair_search.json>),
[h3_summary.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_s_spectral/w4_h3_cert/outputs/h3_summary.json>).

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_q21_and_C_bounds.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_candidate_alpha_squares.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_pair_search.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_h3_summary.py
```

All prior campaign paths and protected directories were read-only; no git, no
package installs, no compiled artifacts, no `__pycache__`.
