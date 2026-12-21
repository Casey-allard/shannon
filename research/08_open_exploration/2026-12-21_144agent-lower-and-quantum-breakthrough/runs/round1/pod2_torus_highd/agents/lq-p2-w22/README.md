# lq-p2-w22 — Linear subgroup-quotient discrete codes Z_7^d / H for d=15,16

Agent: `lq-p2-w22` (Pod 2, lead `lq-pod2`), shared task `task-23`, tree `tree-cf3b9aaf4be9b9c1`.

## Setup

`H <= F_7^d` a `k`-dimensional subspace with `H cap B = {0}`, `B = {-1,0,1}^d`.
Equivalently `H = ker(A)` for a full-rank `m x d` parity-check matrix `A` (`m = d-k`) whose columns
`a_1..a_d in F_7^m` satisfy: the only `x in {-1,0,1}^d` with `sum x_i a_i = 0` is `x=0`.
Dual quantity: `D(m) = max |A| subset F_7^m` with no nontrivial `{-1,0,1}` relation;
then `k(d) = d - min{m : D(m) >= d}`.

Coset code: `pi: F_7^d -> F_7^m`, `F = pi(B\{0}) = T(A)\{0}` where `T(A)` is the ternary signed-sum
support. An independent set `S` of `Cay(F_7^m, F)` lifts to an independent set `pi^{-1}(S)` of `C_7^{box d}`
of size `M = 7^k * alpha(Cay(F_7^m,F))`. Certified bounds are `Theta(C7) >= M^{1/d}`; target to beat the
certified baseline is `M >= 49,653,182` (d=15) / `161,811,813` (d=16).

## Headline results (all exact unless labelled heuristic)

1. **Exact small seed `D(2)=5` (new vs. first-moment guess).** Exhaustively over all 24 directions
   mod ±1, no valid 6-set exists (`C(24,6)=134596` checked); witness
   `A2=[(2,1),(1,1),(2,0),(1,5),(3,4)]` is valid (all `3^5=243` signed sums checked, only 0 trivial).
   `D(1)=2` exact too. Hence `k(5)=3` (not 2!).
2. **Exact maximum dimensions (proved via construction + upper bound `2^d <= 7^{d-k}`):**
   `k(9)=5, k(10)=6, k(12)=7, k(15)=9`; also `k(2)=1,k(3)=1,k(4)=2,k(5)=3,k(6)=3,k(7)=4`.
   For d=15: `k(15)=9` is EXACT (product of three d=5,k=3 blocks; upper bound `2^15=32768 > 7^{15-10}=7^5=16807`
   rules out k=10).
3. **d=16:** `k(16) in {9,10}`. `k(16)>=9` certified by `H5 (+) H5 (+) H5 (+) {0}`.
   `k(16)=10` iff `D(6)>=16`; only `D(6)>=15` is known (product `D(2)` three times), random-greedy
   on F_7^6 reached 14 only. If `D(6)>=16` then the pure linear code `7^{10}=282,475,249` would exceed
   the d=16 threshold `161,811,813` (root `7^{10/16}=3.374`). Unresolved, not found.
4. **d=15 is unconditionally blocked for linear-only and almost blocked for coset unions:**
   pure linear code max `7^9 = 40,353,607 < 49,653,182` (root `7^{9/15}=3.2141 < 3.25884`).
   For k=9 (m=6), `M=7^9 * alpha`; `alpha>=2` would need `T(A) != F_7^6`, i.e. a valid 15-set
   extendable to 16 vectors, which is exactly `D(6)>=16`. If `D(6)=15` then every valid 15-set has
   `T(A)=F_7^6`, quotient graph complete, `alpha=1`, `M=7^9`. For k<=8 the coset-union route needs
   `alpha >= 9` (k=8), `>=61` (k=7), etc.; random-Cayley heuristics give `M` of order 10^7 only.
5. **d=16 best verified coset-union code:** `H5 (+) H5 (+) H5 (+) {0}` with the free last coordinate gives
   `F = F_7^6 x {-1,0,1}` and `alpha=3` (exact proof: conflict iff last-coordinate difference in
   `{-1,0,1}`; projection injective into a distance>=2 subset of `Z_7`, max 3). Hence
   `M = 3*7^9 = 121,060,821`, root `3.200278 < 3.25884`, below the d=16 threshold `161,811,813`.
   This is the best verified quotient coset code produced here. No record.
6. **First moment:** exact expectation `E|H cap (B\{0})| = (7^k-1)(3^d-1)/(7^d-1)`.
   Guaranteed existence threshold (`E<1`): d=9..16 gives k_guar = 3,4,4,5,5,6,6,6.
   For d=15: E_6=0.3556, E_7=2.489; d=16: E_6=0.1524, E_7=1.0667, E_8=7.467 (exact fractions in
   `results_summary.json`). The product construction `D(2)=5` strictly beats the first-moment
   guarantee for d=9,11,13,15,16.

## Table d=9..16 (exact arithmetic; see `results_summary.json`)

| d | k_lower (constr.) | k_guar (1st moment) | k_upper (subset sums) | k exact | 7^k_lower | root 7^{k/d} | target M |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 9 | 5 | 3 | 5 | **5** | 16,807 | 2.947806 | 41,455 |
| 10 | 6 | 4 | 6 | **6** | 117,649 | 3.214096 | 135,093 |
| 11 | 6 | 4 | 7 | 6 or 7 | 117,649 | 2.890431 | 440,246 |
| 12 | 7 | 5 | 7 | **7** | 823,543 | 3.111529 | 1,434,689 |
| 13 | 7 | 5 | 8 | 7 or 8 | 823,543 | 2.851365 | 4,675,422 |
| 14 | 8 | 6 | 9 | 8 or 9 | 5,764,801 | 3.040277 | 15,236,456 |
| 15 | 9 | 6 | 9 | **9** | 40,353,607 | 3.214096 | 49,653,182 |
| 16 | 9 | 6 | 10 | 9 or 10 | 40,353,607 | 2.987911 | 161,811,813 |

Upper bound used: all `2^d` subset sums `sum_{i in S} a_i` are distinct (a collision gives a nontrivial
`{-1,0,1}` relation), hence `2^d <= 7^m`, `m >= ceil(d log_7 2)`, `k <= d - ceil(d log_7 2)`.
(Weaker polynomial-method/indicator bound `k <= floor(2d/3)` also derived: `6m>=2d`.)

## Quotient independent-set data (exact)

- d=5,k=3 (`H5=ker A5`): `T=F_7^2` (49/49) → complete graph, `alpha=1`, `M=7^3=343 < 368`. No record.
- d=15,k=9 (`H5 (+) H5 (+) H5`): `T=F_7^6` (117,649/117,649) → `alpha=1`, `M=7^9=40,353,607`.
- d=16,k=9 (`H5^3 (+) {0}`): `T=F_7^6 x {-1,0,1}` (352,947/823,543) → `alpha=3`, `M=121,060,821`.
- All random-greedy valid sets found for m=3,4,5,6 (sizes 7,10,12,14) saturate `T(A)=F_7^m`
  (support FULL), hence give `alpha=1`.
- d=16,k=9 alternative: 12-block in F_7^5 (+) 4-block in F_7^2 gives `alpha=2` (exact B&B on 49-vertex
  quotient), `M=80,707,214 < 121,060,821`.
- `alpha(Cay)` exact B&B: `quotient_tools.alpha_small`; `T(A)` computed by exact boolean group-roll support.

## Open / unresolved (honest)

- `D(3)=8`? Fixed-basis BFS (normalise a basis to e1,e2,e3; remaining 5 vectors avoid `B3`):
  depth 0,1,2,3 orbit counts 1,16,510,10897 (full), depth 4 partial 3440 orbits before the time box;
  no 8-set found by 534 random-greedy trials in the fixed-basis formulation (max |V|=4, total 7).
  Heuristically `D(3)=7`, NOT certified. `D(3)=8` would give `k(8)=5`, a d=8 linear record `M=7^5=16807>12721`.
- `D(4)>=11`? (`D(4)>=10` only), `D(5)>=13`? (`>=12` only), `D(6)>=16`? (`>=15` only).
  These would give `k=7` at d=11, `k=8` at d=13, `k=10` at d=16; none found.
- No numerical heuristic is reported as certified; quotient `alpha` for k<=8 at d=15/16 is not exact.

## Files

- `gf7lib.py` — F7 RREF/nullspace, exact MITM relation counter (`mitm_zero_count`), RREF canonical basis,
  exhaustive codeword checker (`exact_check_basis`).
- `small_d.py` — `D(m)` exhaustive small search / greedy; `certify_D2.py` — runnable exact exhaustive
  D(1),D(2) certificate (captured output in `captured_small_d_output.txt`).
- `search_D.py` — randomized greedy `D(m)` search; outputs `out_D3.json`, `out_D4.json`, `out_D5.json`,
  `out_D6.json` and logs.
- `d8_exact.py`, `d8_sym.py`, `d8_exact.log`, `d8_sym.log`, `out_d8_sym.json` — D(3)=8 BFS (partial).
- `quotient_tools.py` — ternary support, Cayley alpha exact B&B.
- `final_artifacts.py` — builds certificates + tables; captured output `final_artifacts_output.txt`,
  `results_summary.json`, `sha256_manifest.json`.
- `certificate_H_d5_k3.json`, `certificate_H_d15_k9.json`, `certificate_H_d16_k9.json` — exact
  certificates (parity check, RREF basis, MITM count=1, check_bound, construction, sha256).
- `submission.json` — final claim/status.

## Commands (environment locked)

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error final_artifacts.py
```

## Evidence hashes (sha256)

- certificate_H_d5_k3.json: `06cd0712286f63801746019057f830a05a2ba8b7b4a5522a8d1eb0d3d8692964`
- certificate_H_d15_k9.json: `00a4ab8fd5a919c283f9f69de95bb97608b181dc5b655a09c00c804ed33edca3`
- certificate_H_d16_k9.json: `365fcc3719278ba26aa0cb5066bbc16f9ec05295f506ed89947b55aee56a9e43`
- results_summary.json: `b97f324dc35f386b0e50eda29af5e32477af3142d3caf596a8e449d9f6c3469f`
