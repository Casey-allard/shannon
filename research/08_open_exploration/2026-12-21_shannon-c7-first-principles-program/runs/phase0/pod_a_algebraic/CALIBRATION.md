# CALIBRATION.md — Pod A exact / numerical calibration

All numbers below were produced under
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
(numpy 2.5.4, scipy 1.18.1, cvxpy 1.9.4 + CLARABEL / HiGHS). Receipts are the
JSON files in `agents/*/outputs/`. "Prior" means quoted from the read-only record
and not independently re-proved here. No finite-level number is a Θ bound.

## 1. Lead object L1 — box-secant rank `r_+`, `Φ_box=1+r_+`, `Θ_box`

### 1.1 Exact rank calibration on C5 and C7

Regular `n`-gon Gram `G_ij = cos(2π(i−j)/n)`:

| graph | rank | max non-edge dot | all non-edge <0 | `r_+` | `Φ_box` |
|---|---:|---:|---|---:|---:|
| C5 | 2 | −0.809016994374947 | yes | 2 | 3 |
| C7 | 2 | −0.222520933956314 | yes | 2 | 3 |

`r_+ ≥ 2` because a rank-1 PSD sign fitting would assign signs `±1` with
`X_ij<0` on every non-edge, making the non-edge graph bipartite; the non-edge
graph of C5 is C5 and that of C7 contains the triangle `0-2-4`. Receipt:
`agents/lead/outputs/lead_calibration.json` (`signrank_polygon`) and
`agents/lead/outputs/lead_boxsecant.json` (`n1_exact`).

### 1.2 C7² rank-10 witness re-verification (computer-assisted, exact pattern)

Source (read-only Track H): `research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/checks/witness_c7sq_signrank_r10_verified.json`
(sha256 recorded in `agents/lead/outputs/lead_boxsecant.json`). Recomputed Gram
`G=VV^T` on all 49 vertices of C7² (49·48/2 = 1176 pairs; 637 non-edges):

| quantity | value |
|---|---:|
| ambient dimension / rank (tol 1e-8) | 10 / 10 |
| diag min / max | 0.9999999999999998 / 1.0000000000000004 |
| `λ_min(G)` | −2.66e-15 |
| max non-edge dot | −0.0163485789986066 |
| min non-edge dot | −0.741543181958705 |
| all 637 non-edge entries strictly negative | yes |

By L1.1 (`α≤1+r_+`) and `α(C7²)=10` (exact MILP below), `r_+(C7²) ≥ 9`.
The witness gives `r_+(C7²) ≤ 10`. Hence `Φ_box(C7²) ∈ [10,11]` and
`Φ_box(C7²)^{1/2} ∈ [√10, √11] = [3.1622776602, 3.3166247904]`.
Numerically `r_+(C7²)=10` is the supported value; `r=9` was not found by the
prior search. **The upper root is strictly below `θ(C7)`:**

`θ(C7) = 3.3176672073940954`, `√11 = 3.3166247903554000`, gap `= 0.0010424170386960`.

This is a **finite-level** beat only. At `n=3`, `α(C7³)=33` (independently proved exact in this pod by w5:
explicit size-33 witness, slice trap, five_adj odd-walk obstruction for M=35,
and exhaustive 4-profile transfer for M=34; the lead MILP only reached
incumbent 33 at its time limit) gives `r_+ ≥ 32`, and the prior Track H
rank-41 block witness gives `1+r_+ ≤ 42`, so
`Φ_box(C7³)^{1/3} ∈ [33^{1/3}, 42^{1/3}] = [3.2075, 3.4760]`; the upper root is
already above `θ`. No all-n conclusion follows.

### 1.3 The all-n invariants (statements, not numbers)

- `α(G) ≤ 1+r_+(G)` (proved, L1.1).
- `(1+r_+)` is **not** submultiplicative: `r_+(C7)=2` but `r_+(C7²)≥9`
  (L1.3).
- `Θ_box(G)=liminf_n (1+r_+(G^{⊠n}))^{1/n}` satisfies `Θ_box(G) ≥ Θ(G)`
  (proved, L1.4). Finite terms for C7: `n=1: 3`, `n=2: ≤3.3166247904`,
  `n=3: ≤3.4760`. The `liminf` itself is **open**. The target
  `Θ_box(C7) ≤ √11 < θ` requires `r_+(C7^{⊠2k}) ≤ 11^k − 1` along a subsequence.

### 1.4 C5² / G27

- `C5²`: `α=5` (MILP exact), so `r_+≥4`; w1's rank-6 witness (max non-edge dot
  −0.118388) with the prior Stage-18 exact lower pin gives `r_+(C5²)=6`;
  `Φ_box^{1/2} ∈ [√5,√7]=[2.2361,2.6458]` — above `Θ(C5)=√5`.
- `G27`: `α=6` (MILP exact here; witness `{5,11,15,19,22,24}`), `θ=9`, Haemers
  rank `rank(I−A)=7` over Q and over F₂. `r_+(G27)` was not computed; the
  definition is well-defined for G27.

## 2. Calibration quartet anchors (independent of prior text)

`agents/lead/outputs/lead_calibration.json`:

| graph | α certified | method | θ (CLARABEL) | exact θ |
|---|---:|---|---:|---:|
| C5 | 2 | MILP optimal | 2.236067977518 | √5 = 2.23606797749979 |
| C5² | 5 | MILP optimal | — | 5 |
| C7 | 3 | MILP optimal | 3.317667207425 | 3.31766720739410 |
| C7² | 10 | MILP optimal | — | `θ(C7)²=11.0069156990` |
| C7³ | 33 | w5 independent exact proof (slice trap + five_adj no odd walk at M=35 + 4-profile transfer 0 hits at M=34); lead MILP only incumbent 33 | — | `θ(C7)³=36.5172832692` |
| G27 | 6 | MILP optimal | 9.000000000924 | 9 |

G27 is built from the 27 lines; the script self-checks the SRG(27,10,1,5)
parameters (degree 10, adjacent common neighbours 1, non-adjacent 5).
`rank(I−A)=7` gives Haemers `Θ(G27) ≤ 7 < 9 = θ(G27)`, the positive control.

## 3. Sign-restricted theta (collapse)

Standard SDP `θ(G)=max{⟨J,X⟩ : X⪰0, Tr X=1, X_ij=0 ∀ ij∈E}` plus entrywise
`X_ij ≥ 0` on all non-edges (Schrijver-type pattern), CLARABEL:

| graph | θ | θ with `X_ij≥0` on non-edges | θ with `X_ij≤0` on non-edges |
|---|---:|---:|---:|
| C5 | 2.236067977518 | 2.236067977527 | 1.000000000268 |
| C7 | 3.317667207424 | 3.317667208059 | 1.000000000011 |
| G27 | 9.000000000924 | 9.000000000166 | 1.000000000006 |

The nonnegativity constraint does not separate C5/C7/G27; the nonpositivity
constraint collapses to 1 and is not a valid upper bound. (CLARABEL tolerances
`1e-10`; differences `≤ 1e-9`.)

## 4. PSD min-rank `R_PSD` calibration

`agents/lead/outputs/lead_psd_minrank.json`, least-squares orthogonal
representations of the complement (40 random starts per rank):

| graph | rank 2 residual | rank 3 | rank 4 | rank 5 | numerical `R_PSD` |
|---|---:|---:|---:|---:|---:|
| C5 | 0.3090 | 6.9e-10 | 5.6e-11 | 5.0e-10 | 3 |
| C7 | 0.6235 | 0.2525 | 1.5e-8 | 8.0e-10 | 4 |

`R_PSD` is integer-valued, satisfies `α≤R_PSD` and is submultiplicative (proof
in OBJECT.md §2). The least-squares residuals are local-search evidence, not
infeasibility certificates; the rigorous bounds are `α(C5)=2≤R_PSD(C5)≤3`,
`α(C7)=3≤R_PSD(C7)≤4`. Both exceed `θ`, consistent with Lemma A.

## 5. Worker calibration summary

Every member's calibration was re-run in its own directory under the pinned
interpreter; the independent verifier `c7-a-w5` re-derived the pod anchors from
scratch and re-read the sibling receipts (all PASS; `agents/c7-a-w5/outputs/sibling_rechecks.json`).

### 5.1 Shared anchors — independently re-derived by w5

`agents/c7-a-w5/outputs/part_b_verification.json` (standalone
`scripts/part_b_verifier.py`, self-contained, ~85 s):

| anchor | value | method / witness |
|---|---:|---|
| `α(C5)` | 2 | 2^5 subset enumeration + MILP; witness `[(0,),(3,)]` |
| `α(C5²)` | 5 | row-transfer independence counts `{0:1,1:25,2:200,3:600,4:575,5:10}` + MILP; witness `[(0,2),(1,0),(2,3),(3,1),(4,4)]` |
| `α(C7)` | 3 | 2^7 enumeration + MILP; witness `[(0,),(3,),(5,)]` |
| `α(C7²)` | 10 | row-transfer counts `{...,9:81095,10:980}`, max 10 + MILP; **explicit witness** `[(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)]` |
| `α(C7³)` | **33** | explicit size-33 zero-conflict witness **plus exact upper bound ≤33**: slice trap forces all slices ∈{4,5,6}; M=35 eliminated because the 60,760-vertex `five_adj` graph has no closed odd walk of length 3/5/7; the 28 sum-34 profiles reduce by dihedral symmetry to 4 patterns, exhaustive constrained transfer gives 0 hits (P1..P4 = 0/0/0/0). Runtime ~71 s. |
| `θ(C5)` | 2.23606797749997 | CLARABEL SDP; diff to √5 `1.84e-13` |
| `θ(C7)` | 3.31766720739440 | CLARABEL SDP; diff to closed form `3.02e-13` |
| `θ(G27)` | 9.00000000000923 | CLARABEL SDP; diff `9.23e-12` |
| `minrank(G27)` | 7 | SVD rank 7, exact rational rank 7, rank mod p = 7 for p∈{2,3,5,7,11}, explicit exact rational factorization `M=BX` of `M=I−A(G27)`, verified entrywise |

So the lead's time-limited `α(C7³)` MILP (incumbent 33 only) is superseded by
w5's exact independent proof; all anchors agree.

### 5.2 Per-worker calibration receipts (headline values)

| member | headline calibrated values | receipt |
|---|---|---|
| `c7-a-w1` | `r_+(C5)=r_+(C7)=2`; `Φ_box(C5²)=7` (own rank-6 witness max non-edge dot −0.118388, prior exact pin); `10≤Φ_box(C7²)≤11`; `G27` numeric `r_+=8` (saved witness max non-edge dot −0.023199, `Φ_box≤9`), `r≤7` positive; C7² contraction SDP optimum `m*=−0.0495155660` with dual certificate (`S⪰0` to 5.6e-12), C5² `m*=0.25`; spectral box-θ variants equal θ on C5,C7,G27; `Φ_op(C7)≥10/3`, `Φ_op(C5)≥7/3` | `agents/c7-a-w1/outputs/01..06_*.json`, `contraction_dual_certificate_*.npz` |
| `c7-a-w2` | `LP_disc(1)=θ(C7)=3.3176672073940954`, `LP_disc(2)=θ²=11.00691569901813`; Aut-averaged wreath LP = θ^n for n=1..8, max abs diff 2.4e-10; F₂ minrank C5=3 (45/1024 minimizers), C7=4 (49/16384); `H_f(C5)≤5/2`, `H_f(C7)≤7/2` via explicit 2×2-block rank-q odd-cycle witness; `rank_Q(I−A(G27))=7`; `K_1=3=α`, `K_2=10` (M=11,12 infeasible in float HiGHS MILP), `Λ_n=floor(θ^n)=3,11,36,121,401,1333` for n≤6; full-support lemma checked on 29 n=1 independent sets, 0 violations | `agents/c7-a-w2/outputs/*.json` |
| `c7-a-w3` | `τ_d=(q−2)^d`: C7 d=1 histogram `{5:1,6:6,7:42}`, d=2=25, d=3=125; C5 d=1 `{3:1,4:4,5:20}`, d=2=9; rational-weight initial-form minima all ≥ floor; `θ_f`: C5 2.5, C7 3.5, C5² 6.25, C7² 12.25, G27 9; `κ(C5)=2`, `κ(C7)=3`, `κ(C7²)≥10`; Gowers U² = θ^d (C5 2.2360679775, C7 3.3176672074, C7² 11.0069156990); tropical rank 3 (C5), 5 (C7); analytic rank of natural closed-clique fitting tensor C7 ≈6.287±0.011 (Monte Carlo, numerical only); `verify_summary.py` ALL ASSERTIONS PASS | `agents/c7-a-w3/outputs/*.json`, `verify_summary.log` |
| `c7-a-w4` | `F_p(C7)` upper bounds 5.57–6.16 for p∈[0.1,0.75]; explicit odd-cycle d=2 fractional representation gives `G_p(C7)≤3.5489` (p=.02), 3.7512 (.1), 4.0204 (.2), 4.9497 (.5), 5.8863 (.75) (all >θ); `H_p(C7)` 5.88–6.40; exact p→0 limits `minrank_C(C7)=4`, `H_f(C7)=3.5`; stable-rank counterexample `srank=1+2e-11<3`; G27 p→0 limit 7<9; 10-graph domination test no counterexample to `F_p≥minrank` | `agents/c7-a-w4/outputs/*.json`, `*.npy` |
| `c7-a-w5` | anchors above; `θ_f=2.5,3.5,9`; `χ_f=2.5,7/3,9/2`; Körner `H_K(G,U)=log(n/α)`; Marton `max λ=log θ`; hard-core `C5²` λ² coefficient 200>35; sibling rechecks all PASS | `agents/c7-a-w5/outputs/{calibrate_fractional,entropy_calibration,part_b_verification,sibling_rechecks}.json` |

### 5.3 Cross-checks

- `c7-a-w1` and `c7-a-w5` independently re-verified the C7² rank-10 PSD witness
  (max non-edge dot −0.016348579, rank 10, λ_min −2.66e-15) and the α anchors.
- `c7-a-w2`, `c7-a-w3`, `c7-a-w5` all find the Delsarte/θ LP values matching
  `θ(C7)^n`; `c7-a-w5` verified `θ` SDP values to ≤1e-11 against closed forms.
- `c7-a-w5` re-read `c7-a-w1..w4` receipts read-only: all PASS.

## 6. Reproduce

```
cd <repo root>
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
for s in agents/lead/scripts/*.py; do $PY -B -W error "$s"; done
# per-worker scripts:
# see agents/c7-a-w*/README.md
```
