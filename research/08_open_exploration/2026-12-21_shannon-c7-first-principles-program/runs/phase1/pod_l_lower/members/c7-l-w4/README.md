# c7-l-w4 — Phase 1: exact block-system engine, m=2 catalog, weighted-theta certification

**Worker:** `c7-l-w4` (Pod L; task `task-56`). **Phase 1 direction:** exact
calibration/certification engine for block systems. All exact fields are
integer/Fraction arithmetic; MILP and SDP values are numerical and labelled.

## Files

- `scripts/bs_engine.py` — exact verifier/canonicalizer, MILP (highspy),
  weighted-theta SDP in both equivalent formulations (cvxpy+CLARABEL),
  exact rational dual certificates (Fraction LDL^T PSD test).
- `scripts/01_engine_selftest_examples.py` — engine self-tests + exact R_m
  lower bounds at N=1,2,3 for m=1,2,3 block systems.
- `scripts/02_m2_catalog.py` — maximal-code catalog, 10-code orbits, disjoint
  family counts/orbits, max-code families, small/dense alphabetical screens.
- `scripts/03_weighted_theta_compression.py` — exhaustive m=1 theta table and
  m=2 merge compression checks (`Z=W X W^T`).
- `scripts/04_cross_worker_verification.py` — read-only verification of
  w1/w2/w3/w5 phase-1 outputs.
- `outputs/*.json`, `outputs/*.txt`, `outputs/0*_run.log`, `outputs/SHA256SUMS.txt`.

## 1. Exact engine

`verify_block_system` checks each version with the **per-point** test
`F ∩ N({x}) = {x}` (this was corrected after a first buggy bitmask shortcut:
`F ∩ N(F)=F` is trivially true and was rejected by tests), disjointness,
exact separation `A⊥B ⇔ A∩N(B)=∅`, looped conflict graph `H_A`, and weights.
Canonicalization is under `Aut(C7^m)=D14 wr S_m`: group orders 14 (m=1), 392
(m=2), 16464 (m=3), modulo version relabelling.

Exact lower weights at N=1,2,3 were obtained by highspy MILP and every
incumbent was re-verified exactly. Main table (weight, rate root labelled in
JSON):

| block system | m,s,weights | N=1 | N=2 | N=3 | theta_w (SDP) |
|---|---|---:|---:|---:|---:|
| C7 singletons | 1,7,[1]*7 | 3 (opt) | 10 (opt) | 31 (time limit; separate exact 33-witness verified) | 3.317667201 |
| C5 control (looped C5) | 1,5,[1]*5 | 2 (opt) | 5 (opt) | 10 (opt) | 2.236067981 |
| separated triple | 1,3,[1]*3 | 3 | 9 | 27 | 3.000000001 |
| weighted split `{0,2},{4},{1}` | 1,3,[2,1,1] | 3 | 9 | 27 | 3.000000002 |
| 10-code C0 singletons | 2,10,[1]*10 | 10 | 100 | 1000 | 10.000000004 |
| C0 + one external point | 2,11,[1]*11 | 10 | 100 | 1000 | 9.999999997 |
| C0 split 5+5 + point | 2,3,[5,5,1] | 10 | 100 | 1000 | 10.000000011 |
| 33-code split 11+11+11 | 3,3,[11,11,11] | 33 | 1089 | 35937 | 33.000000026 |
| 33-code two parts + point | 3,3,[16,17,1] | 33 | 1089 | 35937 | 33.000000763 |
| two disjoint 33-codes | 3,2,[33,33] | 33 | 1089 | 35937 | 33.000000231 |

All non-time-limited entries above were reported `kOptimal` with gap 0.
Rational dual certificates (exact Fraction LDL^T, `S⪰0`) were obtained for
all small systems (s≤12); their rational upper bounds are in
`outputs/engine_examples.json` and `outputs/m2_catalog.json`.
For C7 N=3 the time-limited MILP found only 31; the explicit 33-word external
witness was separately exact-verified as weight 33 (rate `33^(1/3)`).

## 2. Weighted-theta formulations (independent equivalence check)

Implemented both:
- TH form: `max Σ w_a x_a` s.t. `Z⪰0, Z_00=1, Z_aa=Z_0a, Z_ab=0` on edges.
- Lead's spectral form: `max Σ sqrt(w_a w_b) X_ab` s.t. `X⪰0, Tr X=1,
  X_ab=0` on edges.

Across all 72 m=1 types the maximum absolute difference is `1.002e-7`
(CLARABEL tolerance), and on all m=2 merge checks it is ≤`2.1e-7`.

## 3. Exhaustive m=1 table (`scripts/03`)

- Independent enumeration: **1317** nonempty disjoint-independent-subset
  families; **72** graph-isomorphism types of `(G_A,w)`.
- Maximum `theta_w = θ = 3.317667201...` is attained **uniquely** by the
  7-singleton universal system (`G_A=C7, w=1^7`).
- Second largest: `3.236068037...`, type `s=6, weights=[1,1,1,1,1,2]`
  (agrees with `1+sqrt(5)=3.236067978` to `6e-8`).
- All other types are ≤3.2361. This reproduces `c7-l-w3`'s reported
  1317 families / 72 types / max θ / second `3.23608`.

## 4. m=2 maximal-code catalog (`scripts/02`)

- All maximal codes in C7² (Bron–Kerbosch): **83,181**, size histogram
  `{7: 28, 8: 9016, 9: 73157, 10: 980}`.
- The **980 maximum 10-codes form 3 orbits** under `Aut(C7²)` (order 392),
  with orbit sizes `392, 392, 196` (canonical word lists in JSON).
- Disjoint families of maximum 10-codes: totals by size
  `2: 85,946`, `3: 974,316`, `4: 1,537,718`;
  Burnside orbit counts under Aut(C7²): `2: 244`, `3: 2498`, `4: 3993`;
  maximal family size 4.
- Every family of disjoint maximal codes has `H_A` complete looped, hence
  exact `R_2 = 10^(1/2)` (N weights `10,100,1000`) and `theta_w=10`; rational
  dual upper certificates verified PSD exactly for family sizes 1–4.

**Small singleton alphabets** (three 10-code orbits, with 0/1/2 extra points;
s=10–12): all valid block systems; MILP at N=1,2,3 returned **kOptimal**
with exact weights `10,100,1000` in every case; `theta_w≈10` and exact
rational dual upper bounds (PSD) are recorded.

**Dense nested singleton alphabets** (C0 plus deterministic extra points;
SDP only, numerical): sizes `15,20,25,30,35,40,45,49` give
`theta_w ≈ 9.99999994, 9.99999990, 10.03713388, 10.04142323, 10.68803301,
10.90765621, 10.97384479, 11.00691584`. Since exact `theta²>11.00646976`
(from `theta>3.3176`, p(3.3176)<0<p(3.3177)), every proper nested system
shown is screened strictly below `theta²`; only the full 49-singleton system
reaches `theta²≈11.006915699` (within CLARABEL residual). Records include
primal/dual values, min eigenvalues, edge/trace residuals.

## 5. Weighted-theta compression checks (`scripts/03`)

θ exact bracket (D=40) has `theta² ≈ 11.006915699...`. For each merge system
the spectral optimal `X` was pushed to `Z=W X W^T` (`W_{v,a}=1_{v∈A_a}/√w_a`):

| system | s, weights | theta_w | Z check |
|---|---|---:|---|
| baseline 49 singletons | 49,[1]*49 | 11.00691584 | trace−1=0, max ambient edge 3e-21, min eig ≈−1e-10 |
| merge separated pair diff 2 | 48,[2,1,...] | 11.00691573 | max edge 6.9e-14 |
| merge separated pair diff 3 | 48,[2,1,...] | 11.00691574 | max edge 1.7e-11 |
| merge separated pair diff 4 | 48,[2,1,...] | 11.00691574 | max edge 1.3e-11 |
| merge 10-code C0 | 40,[10,1,...] | **10.88361983** | max edge 7e-15 |
| merge 10-code C1 | 40,[10,1,...] | 10.86976286 | exact code valid |
| merge 10-code C2 | 40,[10,1,...] | 10.86133961 | exact code valid |
| merge line 7-code `{(t,2t)}` | 43,[7,1,...] | **11.00505821** | max edge 9e-16 |

Thus the lead's values are confirmed: single separated-pair merge stays at
`≈theta²`, merging a 10-code gives `10.88362` (orbit C0; the other two
10-code orbits give `10.86976`, `10.86134`), and a line 7-code gives
`11.00506`. `Z` has trace 1, obeys ambient conflict zeros to ≤2e-11, and
`sum Z = spectral theta_w` in every case; excess over the exact θ² upper
endpoint is ≤2.3e-7 (SDP tolerance only, no discrepancy).

## 6. Cross-worker verification (`scripts/04`)

- **w1:** all 10 `small_systems` are valid block systems; max `theta_w` diff to
  their report `1.8e-7`, max `theta_w` 9.0 (<θ²). All 66 `random_search`
  systems valid; max theta diff `6.1e-7`, max `theta_w=9.10186`,
  max root `3.016928 < θ`.
- **w2:** exact integer scan of all `{-1,0,1}^L` vectors confirms
  `m4_L6_n10` and `m5_L7_n12` have **zero** bad vectors (linear box-avoiding
  witnesses); `m5_L8_n13` is correctly left as residual/rejected (bad vectors
  found).
- **w3:** reported 1317 families / 72 types / max θ / second 3.23608
  independently reproduced; C5-unit, C7-unit, edgeless2 and K2 weighted
  examples agree within reported intervals.
- **w5:** all **8** reported m=3 coset `theta_tight_candidates` (e.g.
  `B=[[1,3,2]]`, pivots `[0]`) were reconstructed as the 49 cosets of a
  size-7 independent subgroup. Each is a valid block system with versions
  size 7; our `theta_w = 36.51728344` matches reported
  `36.51728327 ≈ theta³` to `1.7e-7`. Exact N=1 MILP weight is **28**
  (rate root `3.036589 < θ`): these are weighted-theta-tight finite systems,
  not capacity-tight; N=2,3 MWIS were not run.

## 7. Blockers / honest limits

- CLARABEL values are numerical (~1e-7 tolerance); exact rational dual
  upper bounds were computed only for small graphs (s≤12). Large dense
  alphabets and the w5 coset candidate are numerical SDP only.
- No new capacity bound or θ-tight R_m system is claimed. `R_m` is a sup over
  all N; the reported N=1,2,3 weights are finite lower bounds.
- m1 C7 N=3 MILP was time-limited (incumbent 31); the exact value 33 is from
  the separately verified explicit witness.
