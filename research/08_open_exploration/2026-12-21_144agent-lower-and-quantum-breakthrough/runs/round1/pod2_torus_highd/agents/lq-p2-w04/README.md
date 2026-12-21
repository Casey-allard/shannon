# lq-p2-w04 — continuous-torus LATTICE packings in d = 8 (Pod 2, task-23)

Agent: `lq-p2-w04` (direct worker of Pod 2 lead `lq-pod2`)
Tree: `tree-cf3b9aaf4be9b9c1`, pod: `pod2_torus_highd`, shared task: `task-23`.
Write scope: only this directory. No agents spawned. No git operations.

## Assignment and exact formulation

Search integer 8×8 matrices `B` with `M = |det B|` in `[12721, 22518]` (certified
baseline threshold at d=8 is **12721**; the Lovász upper bound gives
`M <= floor(vartheta(C7)^8) = 14677`, and the volume bound is `(7/2)^8 = 22518.76`),
`C = adj(B)`, and rational torus points `x(z) = (7/2) * (C z mod M) / M` for the M
cosets `z mod B Z^8`. With `R = C Z^8 mod M` (a subgroup of `(Z/MZ)^8` of order M;
equivalently `R = {r : B r ≡ 0 mod M}`), the packing is zero-conflict iff

    for every nonzero r in R:   7 * max_i min(r_i, M - r_i) >= 2 M.

All scoring below is exact integer arithmetic (`int`/numpy int64, no floats in the
certificate).  Floats are used only for a fast adjugate guess which is verified by
the exact integer identity `B C = M I`; otherwise it falls back to exact Bareiss
cofactors.

## Key algorithmic pieces (all in this directory)

| file | purpose |
|---|---|
| `lattice_lib.py` | exact integer Bareiss determinant, adjugate, BFS subgroup enumeration, `verify_R_condition_exact` (pure Python recheck), `verify_torus`-compatible Fraction points |
| `search_tools.py` | fast exact evaluator: column-HNF `H` of `C`, mixed-radix enumeration `R = {H k mod M : 0 <= k_j < M/H_jj}` (product of orders = M), exact `min_cyc` |
| `cyclic_search.py` | cyclic-subgroup ansatz `R = <g>` of order M with g=(1,a2,...,a8): greedy set-cover + local search (“uncovered” bad k) |
| `cyclic_batch.py` | parallel greedy/local-search batch over M values (writes `cyclic_batch_results.json`, `cyclic_batch_log.txt`) |
| `small_d_search.py` | random canonical column-HNF lower-triangular lattice scan for small d (used for d=4, M in [100,121]) |
| `d4_exhaust.py` | bounded exhaustive d=4 canonical-HNF enumerator (written, **not run** — hard stop arrived) |
| `make_best_lattice.py` | builds and exactly verifies the best d=8 lattice found (4×2D block product) → `best_lattice_result.json` |
| `best_lattice_result.json` | captured exact certificate of the best d=8 lattice packing (M=10000) |

Environment used for every run:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

## Results (exact, verified)

### Best exact d=8 lattice packing found: **M = 10000**, `min_cyc = 3000`

Matrix `B8 = blockdiag(B2, B2, B2, B2)` with `B2 = [[10, 0], [3, 1]]`
(`det B2 = 10`, `det B8 = 10^4 = 10000`).  Exact evaluation over all M = 10000
subgroup elements gives

* `min_cyc = 3000`,  `7 * min_cyc = 21000 >= 2 * M = 20000`  → **valid zero-conflict packing**
* `min_i cyc/M = 3/10 = 0.3000` (required `>= 2/7 = 0.285714...`)
* root `M^(1/8) = 10000^(1/8) = 10^(1/2) = 3.1622776601683795`
* independently rechecked by pure-Python `verify_R_condition_exact` on the
  tuple-BFS subgroup (`len(R)=10000`, returns `(True, "ok")`).

Command: `CUDA_VISIBLE_DEVICES="" ... python3 -B -W error make_best_lattice.py`.
Captured exact output: `best_lattice_result.json`.

This is a valid rational lattice packing but **does not beat** the certified
baseline (needs M ≥ 12721; root 3.16228 < 3.25884075).  No witness JSON was
created because the packing is not a record candidate; its exact integer
certificate is `best_lattice_result.json`.

Baseline sanity lattice: `B = 3 I_8` gives M = 3^8 = 6561, `min_cyc = 2187`,
ratio 7/3, root 3.0 (also valid, weaker).

### Negative search results (honest, bounded)

* **Cyclic-subgroup greedy/local search** (`cyclic_search.py`, `cyclic_batch.py`):
  for M ∈ {12721, 12757, 13007, 13121, 13337, 13513, 13999, 14009} the greedy
  7-multiplier cover always stopped with **4 uncovered** bad residues (sample:
  M=12721 uncovered `{81, 162, 12559, 12640}` = ±81, ±162; M=13007 uncovered
  `{729, 1458, 11549, 12278}` = ±729, ±1458); single-position local search
  could not remove them.  Earlier M=14000 run left 6 uncovered
  `{567,1134,1701,12299,12866,13433}` (all multiples of 7, a degenerate
  subproblem mod 2000).  Captured: `cyclic_batch_results.json`,
  `cyclic_batch_log.txt`.  Not a proof of impossibility for cyclic lattices,
  only a bounded negative numeric result.
* **d=4 canonical-HNF random scan**, M in [100,121], 30 random below-diagonal
  shear matrices for each of 768 diagonal tuples (23,040 exact evaluations):
  **no valid packing found**.  Captured: `d4a_best.json` (valid list empty).
  Therefore no 4+4 block product reaching [12721,14677] was produced in this
  session (a 4+4 product needs an exact d=4 packing with M4 ≥ 113).
* `d4_exhaust.py` (exhaustive enumeration of the 1,623,394 canonical d=4
  matrices with product M in [100,121]) was written but **not launched**, per
  the lead's hard stop.

## Status and blockers

* Status: `computer-assisted (exact arithmetic)` — exact verified lattice
  packing M=10000 at d=8, plus bounded negative searches for M ≥ 12721.
* **Target M ≥ 12721 was not reached by any lattice in this session.**
* Structural blocker from the lead's independently verified half-grid lemma
  (w13): the rounding `R(2x) = floor(2x + 1/2) mod 7` maps every valid
  continuous-torus packing in `(R/(7/2)Z)^d` to a zero-conflict `Z_7^d` code of
  the same M, so `M_torus(d) = alpha(C7^{⊠d})` exactly and continuous-torus
  packings cannot exceed the same-d discrete record.  For d=8 the discrete
  record is 12143 < 12721, so **no continuous-torus lattice (or non-lattice)
  packing with M ≥ 12721 can exist** (given that lemma); this is consistent
  with everything found here.
* No exact torus witness beating the record exists in this directory; no
  `checks/verify_lower_and_quantum.py` witness check was run (no candidate
  witness).
