# c7-l-w1 — Phase 1: small-width versioned-block-product search (m=2)

**Direction (task-56).** Search block systems `A=(A_1..A_s)` at width `m=2`:
pairwise disjoint independent block codes in `C7^2`; conflict graph `H_A`
(looped, `a~b` iff `not A_a ⊥ A_b`), weights `w_a=|A_a|`. Compute exact
lower bounds on `R_2(A)` at `N=1,2,3` (maximum-weight independent sets in
`H_A^{⊠N}`, weights products) and the weighted-theta upper bound
`theta_w(H_A)^{1/2}`. All finite-level data, no Theta claim.

## 1. Exact model and calibration

`C7^2` has 49 vertices, 196 distinct conflict edges (8-regular). Exact MILP
(`scipy.optimize.milp`/HiGHS, `mip_rel_gap=0`) gives `alpha(C7^2)=10`
(independent set verified by hand). `H_A` has `s` vertices, every nonempty
version looped, edges `a~b` iff some `x in A_a`, `y in A_b` are related.

**Weighted theta used (standard normalized/multiplicative form).**
`theta_w(G)=max{ sum_{ij} sqrt(w_i w_j) X_ij : X>=0 (PSD), Tr X=1,
X_ij=0 for distinct edges }`. This is homogeneous of degree 1 in `w`,
satisfies `theta_w >= alpha_w`, and is multiplicative under strong products
with product weights. (A literal unnormalized `diag(M)=x` theta-body formula
is unbounded on edgeless graphs; we use the standard trace-normalized form.)
Calibration (`outputs/calibration.txt`): `theta_w(C7,1)=3.3176672104`
(err `3e-9` vs `theta=3.317667207394096`); `theta_w(C7^2,1)=11.0069157247`
(err `2.6e-8` vs `theta^2=11.006915699018139`); `K3` with weights
`[10,10,10]` -> 10; edgeless weights `[3,4,5]` -> 12; single vertex weight
10 -> 10. SDP solver CLARABEL; all SDP values are **numerical** (tolerance
`1e-7`/`1e-8`); MILP values are exact integer optima (floating noise <1e-9
rounded; examples `52.00000000000043` = 52).

**Sanity of lower bounds.** For `m=2`, `N=1`: `alpha_w<=10`, so
`R_2(A)>=10^{1/2}=3.162277660` for the singleton system (exact `alpha_2=10`).
`N=2` corresponds to width 4; known record `alpha_4=108`, root
`108^{1/4}=3.223709795`. Width-6 record `1120` gives `1120^{1/6}=3.222574779`.
No finite `N=1,2,3` lower bound can reach `theta=3.317667`.

## 2. Results (evidence in `outputs/`)

### A. Random partial colourings (66 systems, `3 <= s <= 23`)
`outputs/random_search.json/.txt`. `theta_w^{1/2}` ranges
`2.44949 .. 3.01693`, **all `< theta`**; 60/66 are SDP-tight
(`theta_w = alpha_w`), for which `R_2(A)=theta_w^{1/2}` exactly. The 6
non-tight systems have `theta_w` 7.11..9.10 (`theta_w^{1/2}` 2.67..3.02).
These are strongly screened: no near-theta candidate in this size range.

### B. Small systems with exact N=1,2,3 (`outputs/small_systems.json/.txt`)
10 random systems, `s=4..8`, all satisfy `theta_w=alpha_w` (hence
`R_2(A)=alpha_w^{1/2}` exactly); `N=1` = `alpha_w`, `N=2` = `alpha_w^2`,
`N=3` = `alpha_w^3` (N=3 computed for `s<=6`; `s=7,8` not completed).
Values: `s=4,5: alpha_w=9 -> R_2=3.0`; `s=6: alpha_w in {8,9} ->
R_2 in {2.828427,3.0}`; `s=7,8: alpha_w in {7,8} -> R_2 in
{2.645751,2.828427}`. All exact lower bounds `<=3.0<theta`.

### C. 10-code contractions (`outputs/code_partitions.txt/.json`,
`outputs/alt_codes_theta.txt/.json`; 8 distinct 10-codes in
`outputs/found_10codes.json`)
Take a max 10-code `C`, merge a subset into one version (or partition `C`
into parts), keep the other 39 vertices as singletons. Then `alpha_w=10`
in all listed cases (`R_2 >= 10^{1/2}=3.162278`). Weighted theta:

| construction | `s` | `theta_w` | `theta_w^{1/2}` | `theta_w-theta^2` |
|---|---:|---:|---:|---:|
| all singletons | 49 | 11.006915725 | 3.317667211 | +2.6e-8 (numeric) |
| merge `k=1` of C | 49 | 11.006915725 | 3.317667211 | +2.6e-8 |
| merge `k=2` of C | 48 | 11.006915920 | 3.317667241 | +2.2e-7 |
| merge `k=4` of C | 46 | 11.006715252 | 3.317636998 | -2.0e-4 |
| merge `k=6` of C | 44 | 10.999757381 | 3.316588214 | -7.2e-3 |
| merge `k=7` of C | 43 | 10.998043619 | 3.316329842 | -8.9e-3 |
| merge `k=8` of C | 42 | 10.991586482 | 3.315356162 | -1.5e-2 |
| merge `k=9` of C | 41 | 10.959796389 | 3.310558320 | -4.7e-2 |
| merge whole `k=10` C | 40 | 10.869763197 | 3.296932392 | -1.37e-1 |

Partitions of `C` (plus 39 singletons): all `< theta`; `theta_w^{1/2}` in
`[3.29693, 3.31361]` (e.g. `[2,2,2,2,2]` s=44 root 3.313045406; `[5,5]`
root 3.299406324; `[3,7]` root 3.298658453; `[6,4]` root 3.300022945).
Across 4 different 10-codes (2+ invariant classes): whole-C merge root
`3.29693..3.29903`; five-pair partition root `3.31126..3.31512`; merge of
the first 4 points root `3.31741..3.31764` for 3 codes, but for code 0 it is
`3.31766721` (= `theta` within `1.7e-8`) — the tiny-drop plateau is
code/subset dependent, so no strict `k` threshold is claimed.

### D. Induced singletons (`outputs/induced_probe.txt`)
Random `U subset Z7^2` of size `r`, all singleton versions. `r=44:
theta_w=10.955856629, root 3.309963237 < theta`; `r=40: 10.704121018`
(root 3.271715302); `r=36: 10.212876529`; `r=32: 10.239257228`; `r=28:
10.168243481`; `r<=24` values `<=9.0`. All sampled `r<=44` are `< theta`.
Only `r=49` (and nearby `r=48`, measured earlier) sit at `theta^2` within
SDP noise.

### E. Orbits / cosets (`outputs/structured_orbits.txt/.json`)
* 24 independent line directions; 4 line-coset partitions tested: all 7
  versions size 7, `theta_w=7.0`, root `2.645751311`, `alpha_w=7`,
  `N=2:49` (exact).
* 24 random translation-orbit systems (`r=2,3,4` point seeds, `s=6..12`):
  max `theta_w^{1/2}=3.000000066`; 23/24 SDP-tight (`theta_w=alpha_w`);
  `N=2=alpha_w^2` exactly in tested cases.

### F. Non-tight systems and `N=2` growth (`outputs/nontight_eval.txt/.json`)
For the 6 random non-tight systems, exact `N=2` MWIS (MILP, time limit
120s): `s=17`: `theta_w=7.240559, alpha_w=7, N2=52`, root
`52^{1/4}=2.68535` vs `theta_w^{1/2}=2.690829` (near-tight: relative gap
0.2%); `s=18`: `theta_w=7.107148, alpha_w=7, N2=49`, root 2.645751;
`s=19`: `theta_w=8.125796, alpha_w=8, N2=65`, root 2.839412 vs
`theta_w^{1/2}=2.850578`; `s=22` (`alpha_w=8`) and remaining cases hit the
120s MILP time limit without a proved `N=2` value. All below theta.

### G. Fractional/real weights (`outputs/real_weight_test.txt/.json`)
Keeping a fixed conflict graph `H_A` but replacing integer weights by
random positive Dirichlet weights with the **same total** `W=sum w_a`
(realizable systems have `W<=49`) can increase `theta_w` far above
`theta^2`: sampled maxima `theta_w` 23.63 (s=17,W=49; root 4.86), 27.91
(s=22,W=49; root 5.29), 26.88 (s=22,W=40), 24.96 (tight s=8,W=49).
So arbitrary fractional weights are **not constrained by `theta^m`** and
cannot by themselves give a screen; the ceiling `theta_w<=theta^m` observed
for actual block-size weights relies on realizability (disjoint independent
blocks / integer weights). No real-weight screen is claimed.

## 3. Observations / blockers

* Every tested realizable `m=2` block system has `theta_w^{1/2} <= theta`
  (within SDP error, max excess `+2.2e-7` at a 2-merge). This suggests the
  **weighted-theta homomorphism monotonicity** `theta_w(H_A) <=
  theta(C7^{⊠2})=theta^2` for fiber-size weights; a quick random-graph test
  (12 partitions of small graphs) also satisfied `theta_w(G)>=theta_w(H)`.
  If proved for all disjoint-block systems this is a strong screening
  bound: weighted theta can never reject a realizable `m=2` system, and
  equality `theta_w=theta^2` characterizes the untested theta-tight set.
  Not proved here — missing lemma.
* No theta-tight (`R_2=theta`) system found. All exact rates computed are
  `<=3.0` or `<=sqrt(10)=3.162278`; the largest near-tight-upper-bound
  systems are small contractions of the singleton system
  (`theta_w^{1/2}=3.3174..3.31767`) and 10-code-plus-singletons
  (`3.29693..3.31512`). Their `N=1,2,3` lower bounds are `<=3.22371`
  (global known records), so a proof would need a new asymptotic lower or
  a stricter upper than theta.
* `N=3` exact MILP for `s>=7` (and even `C7^{⊠3}\), 343 vertices, 4,459
  edges) hit 120s time limit; `N=2` for `s=22` (484 vertices, 40,086 edges)
  hit 120s. `N=2,3` values absent for large-s systems are **pending**, not
  zero. `alpha(C7^2)=10` was re-verified exact; `alpha_4=108`, `alpha_6>=1120`
  are external known records.

## 4. Files
* Core: `scripts/vbp_core.py`; calibration `scripts/calibration.py` ->
  `outputs/calibration.txt`; summary `scripts/summarize.py` ->
  `outputs/summary.txt`.
* Search: `scripts/search_random.py`, `scripts/small_systems.py`,
  `scripts/probe_code_partitions.py`, `scripts/alt_codes_theta.py`,
  `scripts/probe_induced.py`, `scripts/structured_orbits.py`,
  `scripts/find_10codes.py`, `scripts/nontight_eval.py`,
  `scripts/real_weight_test.py`; diagnostics `probe_theta.py`,
  `probe_c7square.py`, `probe_contraction.py`, `probe_merges.py`.
* All scripts run with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
* Status: Phase 1 computation complete on the above families; no solution
  of Theta and no positive result. See `submission.json` for claim ledger.
