# c7-a-w1 — Phase 5: G_p(C7) for small p, rank≥8 d=2, and induced subgraphs

**Agent:** `c7-pod-a/c7-a-w1` (Pod A direct worker). **Tree/task:** tree-6be26c8968d658d3, Phase-5 task-75.
**Scope:** `G_p(C7)` for `p<0.6162986961` only (Q_H not considered).
**Write scope:** this directory only.

## 0. Current state inherited

- Block-identity Schatten lemma (Phase 4, w4): `Σσ_i(M)^p ≥ d n^p` for any
  matrix with `d×d` diagonal blocks `I_d`, all `0<p≤1`; hence
  `G_p(C7) ≥ 7^p`, closing `p ≥ log_7 θ = 0.6162986961`.
- Lead pinching-partition DP (message state) uses
  `G_p(G⊔H)=G_p(G)+G_p(H)`, block identity `|S|^p`, `α`, exact K2/independent
  values and `k^{p-1}` pinching; it gives `G_p(C7)≥θ` for `p≳0.123818`
  (rigorous if pinching theorem accepted). Only `p<0.1238` remains open.

## 1. Summary of this report

- **No proof of the rank≥8 d=2 lower bound was completed and no counterexample
  was found.** Phase-2 rank-7 classification remains the only exact stratum
  theorem: every rank-7 d=2 representation is block-diagonal similar to `N7`,
  with value `3.5·2^p`. A fresh general complex d=2 multistart L-BFGS search at
  `p=0.005,0.05,0.08,0.12` had global best exactly the N7 value at every p
  (`3.512151, 3.623427, 3.699563, 3.803572`), with medians `6.50, 6.51, 6.49,
  6.89`; no sub-θ or sub-N7 candidate was found. Rank-r samples from Phase 2
  (rank 8 best p-small value `4.0107`, spectrum `2^6,1^2,0^6`; rank 10/12/14
  values `5.007/6.005/6.988`) are all above N7.
- **Small-p path analysis:** numerical optimizations over d=1,2
  representations of P3..P6 at p=.02..12 reproduce the clique-partition values
  `⌊k/2⌋2^p + (k mod 2)` as the best found upper values. These are numerical
  upper bounds, not proofs of exact G_p. The rigorous lower bounds from
  α/block-identity/pinching are still the `α(P_k)` values at these p.
- **Pinching DP with conjectural exact path values:** replacing the path base
  values by the clique-partition values in our replay DP produced **zero
  improvement** in the full C7 bound at p=.02..0.2 (`gain=0.0` throughout),
  because the full bound is dominated by other partitions/subsets. Thus
  proving exact `G_p(P_k)` alone would not move this DP threshold in this
  implementation; the missing ingredient remains a stronger general
  rank≥8/d≥3 or partition estimate.

All finite-level statements below are for G_p; none is a bound on Θ(C7).

## 2. (a) Rank≥8 d=2 lower bound / classification attempt

### What is proved (inherited Phase 2, restated)

For a d=2 representation `M∈C^{14×14}` (diag blocks `I2`, zero nonedge blocks),
`rank M≥7` (fractional Haemers `H_f(C7)=7/2`).  If `rank M=7`, the equality
case of the Bukh–Cox odd-cycle rank proof gives lines
`L_i=X_i∩X_{i+1}` forming a basis, `A_i=P_iC_i`, `B_i=P_iD_i` with
`D_i=C_i^{-T}`, hence `M²=2M`, spectrum `{2^7,0^7}`, and
`Σσ_i^p/2 ≥ (7/2)2^p`.  This is the complete rank-7 stratum.

### Rank≥8: status

- We did **not** prove `Σσ_i^p/2 ≥ (7/2)2^p` (nor `≥θ`) for arbitrary
  rank≥8 d=2 representations.  The rank-7 line-basis argument has no
  equality-case rigidity at rank≥8: for n=8, `dim(X_i∩X_{i+1}) ≥ (k+1)d-n =
  8-8=0` (no positive lower bound), so the basis/line decomposition does not
  apply.
- A hypothetical counterexample would need a rank≥8 d=2 matrix with
  small-p value below `θ≈3.3177`.  Numerically none was found.  General
  complex multistart L-BFGS at small p (`03_general_d2_smallp.py`) returned N7
  as global best at every p in `[0.005,0.12]`.
- Rank-8+ samples from Phase 2: alternating-projection rank-8 feasible
  samples had best small-p value `4.010721` (spectrum `2^6,1^2,0^6`, giving
  `3·2^p+1 > (7/2)2^p` for `p<1`), rank-10 best `5.007401`, rank-12
  `6.004510`, rank-14 `6.987745`; all are above N7 and θ.
- Rational/integer exact search: no exact rank-8..14 minimizer was certified.
  The `p<0.1238` open interval remains open for rank≥8.

**Single missing lemma for (a):** for every d=2 representation `M` of C7 with
`rank M≥8` and every `p∈(0,0.1238)`, prove
`(1/2)Σσ_i(M)^p ≥ θ` (or at least `≥(7/2)2^p`); or exhibit an explicit
counterexample matrix.  The same is open at d≥3.

## 3. (b) Explicit d=2/d=3 small-p search

`03_general_d2_smallp.py` (copied from Phase-2 script, analytic SVD gradient,
L-BFGS-B, 12 starts: N7, perturbed N7, random complex at scales and sparse):

| p | global best value (d=2) | median | N7 `3.5·2^p` |
|---:|---:|---:|---:|
| 0.005 | 3.5121511198 | 6.49945 | 3.5121511198 |
| 0.05 | 3.6234272334 | 6.50652 | 3.6234272334 |
| 0.08 | 3.6995631418 | 6.49040 | 3.6995631418 |
| 0.12 | 3.8035720188 | 6.88696 | 3.8035720188 |

All global best values equal the N7 clique witness; no candidate below N7 or
below θ was found.  Phase-2 block-circulant d=2/d=3 searches and structured
families (matching/cycle/signed/phase) gave the same negative result; d=3
best values were `6.8790, 6.5185, 6.0048` at p=.02,.1,.5, far above N7.
No rational/integer matrix with `Σσ_i^p/d<θ` was found; no exact interval
certificate for a sub-θ value exists.

## 4. (c) Induced subgraphs P3,P4,P5,P6

### Numeric upper values (`02_paths_numeric_gp.py`)

Representations were optimized for d=1 (scalar edge blocks) and d=2 (scalar
and general 2×2 edge blocks) at p=.02,.05,.08,.1,.12.  Reliable scalar runs
best match the clique-partition upper bound:
```
G_p(P_k) <= floor(k/2)*2^p + (k mod 2),    k=3,4,5,6
```
values:
| p | P3 | P4 | P5 | P6 |
|---|---:|---:|---:|---:|
| .02 | 2.013959 | 2.027919 | 3.027919 | 3.041878 |
| .05 | 2.035265 | 2.070530 | 3.070530 | 3.105795 |
| .08 | 2.057018 | 2.114036 | 3.114036 | 3.171054 |
| .10 | 2.071773 | 2.143547 | 3.143547 | 3.215320 |
| .12 | 2.086735 | 2.173470 | 3.173470 | 3.260205 |

Some general-d2 random starts returned larger local values (not improvements).
These are **numerical upper bounds**; they support but do not prove that the
clique-partition formula is exact.

### Rigorous lower bounds

Proved bounds for paths at these p:
- `G_p(P_k) ≥ α(P_k) = ceil(k/2)` (independent-set bound, all p,d):
  `2,2,3,3` for P3,P4,P5,P6.
- `G_p(P_k) ≥ k^p` (block-identity Schatten lemma).
- `G_p(P_k) ≥ k_1^{p-1} Σ_i G_p(P_{part_i})` for every partition into
  `k_1≥2` induced subgraphs (pinching); e.g. P3 partition K2+K1 gives
  `2^{p-1}(2^p+1)`, P6 partition three K2 gives `3^{p-1}·3·2^p=6^p`.
  At p≤.12 these partition values are below α(P_k), so the rigorous DP base
  values for P3..P6 in our replay remain α: `2,2,3,3`.
- Exact known: K1=1, K2=`2^p` (clique J2 meets block-identity lower),
  independent E_m=m (diagonal).

`04_dp_with_path_values.py` replays the pinching DP for C7 with all subsets
and compares the rigorous base with replacing path values by the conjectural
clique-partition formula.  Result: at `p=.02,.05,.08,.1,.12,.13,.14,.15,.2`
the full C7 bound is identical (`gain 0.0`), e.g. `3.048956` at p=.02,
`3.253783` at p=.1, `3.307333` at p=.12, `3.334474` at p=.13 in this replay.
Thus **exact path G_p values are not the binding bottleneck of this DP
implementation**; proving them alone does not lower the p-threshold here.

## 5. Artifacts / reproduce

Scripts:
- `01_paths_partial_isometry.py` — attempted partial-isometry search for
  paths (negative: alternating projection residual 0.7–1.7, not feasible).
- `02_paths_numeric_gp.py` — numeric d=1,2 G_p optimization for P3..P6.
- `03_general_d2_smallp.py` — general complex d=2 multistart L-BFGS at small p.
- `04_dp_with_path_values.py` — pinching-DP replay comparing rigorous vs
  conjectural path base values.

Outputs:
- `01_paths_partial_isometry.json/.log`
- `02_paths_numeric_gp.json/.log`
- `03_general_d2_smallp.json/.log`
- `04_dp_with_path_values.json/.log`

Run under this directory with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

**Honest verdict:** no new certified improvement below θ for G_p(C7) in the
open p-range; rank≥8 d=2 lower bound remains open; no sub-θ explicit
representation found; P3..P6 exact values remain conjectural (clique formula
matches numerics), and feeding them into the pinching DP gives no gain in our
replay.  No finite-level result is claimed as a Θ(C7) bound.
