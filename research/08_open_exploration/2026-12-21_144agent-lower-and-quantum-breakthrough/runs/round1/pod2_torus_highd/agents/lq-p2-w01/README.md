# lq-p2-w01 — d=5 continuous-torus LATTICE packings (Round 1)

**Tree** tree-cf3b9aaf4be9b9c1 · **Pod** pod2_torus_highd · **Shared task** task-23 · **Agent** lq-p2-w01

## Outcome (honest)

- **No integer 5x5 lattice basis B with M=|det B| in [368,525] and exact cyclic L_inf min separation >= 1 was found.**
- Best exact lattice score found in d=5: **M=382, t=108, rmin7 = 7t/M = 378/191 = 1.97905759 < 2**
  (condition is rmin7 = 7*t/M >= 2, i.e. 7t >= 2M). It misses by exactly 2 in t (t=110 needed).
  Found independently by exhaustive banded Toeplitz 3I+S, circulant and negacyclic (Bragg) scans
  (same lattice: circulant first row (3,1,-1,-1,0), det 382) and by geometric cyclic vectors
  c=(1,7,49,343,109) mod 382. In (R/(7/2)Z) x-units its cyclic L_inf min sep is 7t/(2M) = 189/191 = 0.98953 < 1, so it is NOT a valid unit-separation witness.
- **Best exact FEASIBLE d=5 lattice packing found: M=310**, direct product of the exhaustive d=3
  optimal lattice (M=31) and the exhaustive d=2 optimal lattice (M=10):
  B = blockdiag([[1,0,28],[0,1,22],[0,0,31]], [[1,7],[0,10]]), t=90, rmin7 = 63/31 = 2.032258 >= 2,
  cyclic L_inf min sep = 63/62 = 1.016129 > 1. M=310 -> 310^(1/5) = 3.14972 (valid packing, not a record).
  Witness: `witness_torus_d5_lattice_M310.json`, sha256 a20db519e864c74df865dfebd68dc2933a11a61282b7b34d1774371a2ba4016b.
  Verified by `tools/pod2_exact.py` (`verify_torus`: ok, n=310, min_sep="63/62"; `check_bound`: beats baseline False),
  by `finalize.py` independent Fraction pairwise check, and by campaign-root
  `checks/verify_lower_and_quantum.py --witness ...` (status verified, ok true, accepted_as_certificate 1,
  pairs_checked 47895, fails 0).
- Reference: B=3I_5 gives M=243, t=81, rmin7=7/3, valid.
- Sanity: seeds/d5_M367.txt mapped by x -> x/2 gives 367 points in (R/(7/2)Z)^5 with exact min sep = 1
  (`sanity_seed_result.json`, verify_torus ok, min_sep "1"). So the non-lattice discrete record maps to a
  valid torus packing of 367, consistent with lattice packings being weaker.

## Exact formulation / verifier logic

For integer B (5x5), M=|det B|, C=adj(B) with B C = M I (sign-adjusted). R = { C z mod M : z in Z^5 } =
ker(B mod M) is a subgroup of (Z/MZ)^5 of order M. Points x(r) = 7r/(2M) in (R/(7/2)Z)^5.
Zero-conflict iff for every nonzero r in R: 7 * max_i min(r_i, M-r_i) >= 2M.
Equivalently lattice Lambda = B^{-1} Z^5 contains Z^5 and every v in Lambda minus Z^5 has
max_i dist(v_i, Z) >= 2/7. We define t = min_{0 != r in R} max_i cyc_M(r_i) and rmin7 = 7t/M;
valid iff rmin7 >= 2. All checks use Python integers/Fractions only (`lattice_torus.py`);
search evaluators `fast_lattice2.py` (unrolled adjugate + numpy subgroup closure, cross-checked on
random matrices against reference eval_B) and `hnf_fast.py` (upper-triangular HNF closed-form R,
cross-checked against eval_B). Final witness uses only `fractions.Fraction`.

## Exhaustive lattice results in low dimension (HNF over all superlattices of Z^d)

Row-HNF parametrises every lattice Lambda >= Z^d of index M: B upper triangular, diag positive,
0 <= B_ij < B_jj, det M. `hnf_search.py` enumerates all such bases; `lattice_torus.eval_B` scores them.

- d=2, M=1..18 exhaustive (`hnf_d2_result.json`, `hnf_d2.log`): feasible M = {1,2,3,4,5,6,7,9,10};
  M=8,11,12,... infeasible. Max feasible M=10 (B=[[1,7],[0,10]], t=3, rmin7=21/10=2.1).
- d=3, M=1..43 exhaustive (`hnf_d3_result.json`, `hnf_d3.log`): feasible M = {1..21, 26,27,28,30,31};
  infeasible for M in {22,23,24,25,29,32,...,43}. Max feasible M=31
  (B=[[1,0,28],[0,1,22],[0,0,31]], t=9, rmin7=63/31=2.032258). Volume bound (7/2)^3=42.875.
  (Consistent with pod-mate w05: d=3 lattice max M=31, none M>=32.)
- d=4: random HNF sampling M=100..150, 300 each (`random_hnf_search.py`, `random_hnf_d4_1.json`):
  no feasible found, best rmin7=1.75; exhaustive not run (275M HNFs total, time-boxed out).
- d=5: HNF enumeration impossible in the time box (~1.5e13 HNFs for M=368..525). Searches run:
  * exhaustive banded Toeplitz 3I+S, 4 sub + 4 super coefficients in {-1,0,1}: 6543 nonsingular
    det>=360 evaluated, 0 feasible (`scan_toeplitz3_111.json`); best 378/191 at M=382.
  * circulant and negacyclic (Bragg, S^5=-I) first rows with off-diagonal coefficients in {-2..2},
    diag 3: 573 each (`scan_circ3_222.json`, `scan_nega3_222.json`); best 378/191 at M=382.
  * geometric cyclic vectors c=(1,q,q^2,q^3,q^4) mod M, all q for all M in [368,525]
    (`geo_full_result.json`, `geo_full.py`): best M=382, q=7, f=108 (rmin7=378/191); none feasible.
  * dense random 3I+S off-diagonals in {-1,0,1}, 20000 samples (`explore_3I_S.json`): 599 in det range,
    best rmin7=1.8519 (M=378).
  * cyclic SA for M=382, 40000 steps from c=(1,7,49,343,109): no improvement over f=108
    (`sa_cyclic_M382_s11.json`). (SA run interrupted by wrap-up; no further searches launched.)
  * broader Bragg scans (`scan_bragg_wide.py`) written but NOT run (hard stop).
- Product construction: d3 M=31 x d2 M=10 -> M=310 gives the best exact feasible d=5 lattice packing found.
  (3I_5 gives M=243.) No feasible lattice with M in [368,525] was found.

## Files

- `lattice_torus.py` — exact reference utilities (det, adjugate, R=ker(B mod M), witness points).
- `fast_lattice2.py` — fast exact evaluator (int-only), cross-checked against reference.
- `hnf_fast.py`, `hnf_search.py` — HNF parametrisation / exhaustive low-d search.
- `random_hnf_search.py`, `explore1.py`, `cyclic_search.py`, `sa_cyclic.py` — samplers / searches.
- `scan_families.py`, `scan_bragg_wide.py` — structured family scans.
- `geo_test.py`, `geo_full.py` — geometric cyclic-vector scans.
- `sanity_seed.py`, `finalize.py` — sanity check and final exact evaluation/witness emission.
- `final_summary.json` — machine-readable summary (M, t, rmin7 exact, witness hash/verify, bounds).
- `witness_torus_d5_lattice_M310.json` — exact rational torus packing, M=310 (valid, non-record).
- logs/results: `hnf_d2.log`, `hnf_d3.log`, `hnf_d2_result.json`, `hnf_d3_result.json`,
  `random_hnf_d4_1.json`, `explore_3I_S.json`, `scan_toeplitz3_111.json`, `scan_circ3_222.json`,
  `scan_nega3_222.json`, `geo_full_result.json`, `geo_M368_400.json`, `geo_test_result.json`,
  `sa_cyclic_M382_s11.json`, `sanity_seed_result.json`, `cyclic_sample_result.json`.
- `submission.json` — final submission.

## Commands (all with CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 and /opt/homebrew/opt/python@3.15/bin/python3 -B -W error)

```
python3 sanity_seed.py
python3 hnf_search.py d2
python3 hnf_search.py d3
python3 scan_families.py toeplitz
python3 scan_families.py circ
python3 random_hnf_search.py d4 100,108,110,115,118,120,122,123,125,128,130,135,140,144,150 300 1
python3 geo_full.py
python3 finalize.py
python3 ../../../../../checks/verify_lower_and_quantum.py --witness witness_torus_d5_lattice_M310.json
```

## Verdict / blockers

- No certified record improvement from d=5 lattice packings. The task's target (M >= 368 lattice
  packing in d=5) was not achieved; best lattice rmin7 found is 378/191 = 1.97906 < 2 at M=382,
  and the best feasible d=5 lattice packing found is M=310 (rmin7 = 63/31, min sep 63/62 > 1).
- d=5 non-lattice continuous-torus packings were not searched (stayed centred on lattice per
  assignment); lead's half-grid rounding lemma implies M_torus(d) = alpha(C7^boxtimes d) exactly,
  so lattice packings are a strict-looking subset; d=3 exhaustive M=31 vs discrete Z7^3 alpha=33?
  (d=3 lattice max 31 < discrete record), consistent.
- Closed-bucket check: constructive lower-bound witness work only; no upper-bound bucket used.
