# lq-p2-w03 — d=7 continuous-torus lattice packings (cyclic covering + general-B local search)

## Result (honest)

**No valid d=7 torus lattice packing with M >= 3904 was found.**

Best exact lattice found (NOT valid):

| field | value |
|---|---|
| `M = |det B|` | **4037** |
| `mincyc = min_{0!=r in R} max_i min(r_i, M-r_i)` | **1089** |
| required `t = ceil(2M/7)` | 1154 |
| `r_min7 = 7*mincyc/M` | **1.888283378746594** (need >= 2) |
| exact verification | `tools/pod2_exact.py verify_torus` on the 4037 Fraction points: `{"ok": false, "reason": "conflict at pair 0,3"}` (expected; r_min7 < 2) |
| B sha256 (canonical JSON) | `bdd1fe2438b048767f0c6a07cd65665ccb51472e639b517bc9112ab502b3a7d1` |

`B` (upper-Hessenberg-style, from local search on the prior best Toeplitz matrix):

```
[[ 3,-1, 0,-1,-1,-1,-2],
 [ 1, 3,-1, 0,-1, 0,-1],
 [ 0, 1, 3,-1, 0,-1,-1],
 [ 0, 0, 1, 3,-1, 0,-1],
 [ 0, 0, 0, 1, 3,-1, 0],
 [ 0, 0, 0, 0, 1, 3,-1],
 [ 0, 0, 0, 0, 0, 1, 3]]
```

Two exact anchors:
- Reproduced prior best banded-Toeplitz: `B` det 4029 -> `mincyc=1086`, `r_min7=1.8868205510052123` (matches prior `bragg7_toeplitz_scan.py` exactly).
- General single-entry hill climb improved this to `M=4037, mincyc=1089, r_min7=1.888283378746594` (still below 2), then stuck at a 1-coordinate local optimum.

Cyclic-subgroup covering search over prime `M=3907` reached **4 uncovered residues** (`k in {1..M-1}` with `max_i cyc(k g_i, M) < 1117`) but never 0; exact 1-coordinate descent, randomized greedy (400 trials), 2-coordinate exact bitmask replacement, and simulated annealing (246,001 moves, 5,333 accepted) all stalled at 4 uncovered. Because uncovered holes are deep (`min_cyc=378`-`405`, far below `t`), "4 uncovered" is not a near-packing.

**Structural blocker (lead/w13, independently checked by lead):** the half-grid rounding `R(2x)=floor(2x+1/2) mod 7` maps every valid continuous-torus packing in `(R/(7/2)Z)^d` to a zero-conflict `Z_7^d` code of the same `M`; with the `x/2` embedding, `M_torus(d) = alpha(C7^{boxtimes d})`. Hence continuous torus cannot exceed the same-d discrete record (d=7 record 3686); a torus lattice with `M >= 3904` would imply a new d=7 discrete record and none was found here. This target is therefore structurally blocked unless a discrete d=7 code > 3686 exists.

## Exact formulation used

Integer `B` (7x7), `M=|det B|`, `C=adj(B)`, `R = image(C mod M) <= (Z/MZ)^7`, `|R|=M`.
Points `x = (7/2) * r / M` (exact `Fraction(7*r_i, 2*M)`), cyclic torus `R/(7/2)Z`.
Validity iff for every nonzero `r in R`: `7 * max_i min(r_i, M-r_i) >= 2M`, i.e. `max_i cyc(r_i,M) >= t := ceil(2M/7)`.
Equivalently the lattice `L = B^{-1} Z^7 mod Z^7` (index M) has minimum cyclic sup-norm >= `2/7`.

## Methods / scripts (all in this directory)

- `cyc.py` — cyclic evaluator: `min_cyc(g,M)` and `eval_all(g,M)` for `R=<g> <= (Z/M)^7`.
- `greedy_cover.py` — greedy multiplicative covering for prime M: pick `g_1=1`, then each `g_i` maximizing newly covered `k` in `E={r: cyc(r,M)>=t}`. M=3907, 3911: uncovered 4 after 7 coords.
- `local_cover.py` — exact 1-coordinate descent on coverage (`cov[k,g]` Boolean matrix); deterministic greedy [1,2,1302,434,145,48,5] stalls at uncovered 4 for M=3907,3911,3917,3919,3923.
- `rand_greedy.py` — randomized greedy (slack/top-k tie-breaking); 400 trials M=3907 -> best uncovered 4 (74 s wall / 6.6 s CPU under load).
- `pair_cover.py` — exact 2-coordinate replacement using uint64 bitmasks over the uncovered set; no pair covers the 4 holes (S size ~40, two dilates of E cannot cover it).
- `sa_cover.py` — simulated annealing over `g_2..g_7` (`g_1=1`) with `cov`-matrix O(M) move evaluation; 246,001 iterations, 5,333 accepted, M=3907 stalled at uncovered 4 (`sa_M3907_s1.json`).
- `genB.py` — exact general-B evaluator: integer adjugate via `rint(det * inv)` checked with `B@C == det*I`, column-HNF via row-HNF on reversed transpose (`col_hnf_lower_simple`), enumerate `R` from HNF diagonal reps. Reproduces prior det4029 result.
- `local_B.py` — 1-entry +/-1 hill climb on B maximizing `r_min7`, keeping `M>=3904`.
- `finalize.py` — re-evaluates `hill_B_result.json`, writes `best_lattice.json` and runs `tools/pod2_exact.py verify_torus` on the generated Fraction points (`final_verify_best.json`).

Environment for every run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ...` from this directory.

## Captured outputs

- `hill_B_result.json` — best lattice `M=4037, mincyc=1089, rmin7=1.888283378746594`.
- `best_lattice.json` — B, det, M, mincyc, t_required=1154, rmin7, ok=false, worst_r, B_sha256, `check_bound(4037,7)`.
- `final_verify_best.json` — exact `verify_torus` result: fail with `conflict at pair 0,3` (as expected since rmin7<2).
- `sa_M3907_s1.json` — SA result: M=3907, t=1117, uncovered=4, min_cyc=378, order=3907.
- `log_cover.txt` — captured greedy+local-search+exact eval run for M=3907.

## Status

`killed` (computational negative + structural blocker; no valid witness with M>=3904).
No torus witness was written because none passed the exact `>=2` separation test.
