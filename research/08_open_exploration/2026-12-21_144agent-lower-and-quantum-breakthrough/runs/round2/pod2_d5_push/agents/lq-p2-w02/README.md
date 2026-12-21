# lq-p2-w02 — Round-2 exhaustive k=2 linear-quotient coset search, part B (d=5)

Agent `lq-p2-w02`, pod `pod2_d5_push`, task `task-30`, tree `tree-cf3b9aaf4be9b9c1`.
Writes only under this directory (`runs/round2/pod2_d5_push/agents/lq-p2-w02/`).

## Assignment

Exhaustively scan **all 2-dim F7-subspaces** `H <= F7^5` whose RREF pivot pair is
OTHER than `(0,1)` — pairs `(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)`
= **22,401 subspaces**. For each `H`:
1. test `H ∩ B = {0}`, where `B = {-1,0,1}^5 mod 7` is the conflict box
   (all-coordinate cyclic distance <= 1);
2. if pass, build `F = pi(B) \ {0}` on `G = F7^5/H ~= F7^3` (343 cosets);
3. run multi-order greedy MIS on the Cayley graph `Cay(G,F)` seeking `|I| >= 8`
   (which would give `M = 49*8 = 392`, above the d=5 certified-baseline threshold 368);
4. run exact alpha (MILP/bitset B&B) on any H where greedy reaches 7 or |F| is
   unusually small; report best |I| / |F| stats.

## Method (exact reduction)

Two points x,y in Z7^5 conflict in C7^{boxtimes 5} iff `x-y in B = {-1,0,1}^5`.
For a subspace H and coset set J <= F7^5/H, the union `U = union_{c in J}(c+H)`
is independent iff (i) `H ∩ B = {0}` and (ii) no difference of two distinct
cosets lies in `pi(B)\{0}`, where `pi(x)_k = x_k - x_p*r1_k - x_q*r2_k`
(k over the 3 non-pivot columns; RREF rows r1,r2 with pivots p<q, kernel H).
So J must be an independent set in the Cayley graph on G=F7^3 with forbidden
difference set F; `|U| = 49*|J|`. All arithmetic is exact mod-7 integer
arithmetic; `sel` independence is re-checked via `DIFF_TABLE`.

## Commands (all under the locked env)

```bash
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error pilot_small.py          # small pivot-pair pilot (pass=0 for 5 pairs; (1,3): 112 pass, best 3)
$PY -B -W error sample_pairs.py         # 200-H samples of (0,2),(0,3),(1,2)
$PY -B -W error full_scan.py --nord 12 --nproc 8 --chunks 48 --seed 777 --out full_scan_results.json
```

Environment used for every run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Captured output of the exhaustive scan (`full_scan_results.json`; compact copy `outputs/final_summary.json`)

```
total H=22401 tasks=344 nord=12
  ...
  done 344/344 elapsed 33.2s valid8=0 promising=90 smallF=875
PAIR (0, 2) {'nH': 16807, 'npass': 10840, 'minF': 122, 'maxF': 226, 'meanF': 183.27527675276752, 'hist_greedy': {'3': 776, '4': 2165, '5': 2363, '6': 5454, '7': 82}, 'best_greedy': 7}
PAIR (0, 3) {'nH': 2401, 'npass': 1120, 'minF': 146, 'maxF': 188, 'meanF': 167.0, 'hist_greedy': {'3': 224, '4': 896}, 'best_greedy': 4}
PAIR (0, 4) {'nH': 343, 'npass': 0, 'minF': None, 'maxF': None, 'meanF': None, 'hist_greedy': {}, 'best_greedy': 0}
PAIR (1, 2) {'nH': 2401, 'npass': 1000, 'minF': 122, 'maxF': 146, 'meanF': 140.24, 'hist_greedy': {'3': 552, '6': 440, '7': 8}, 'best_greedy': 7}
PAIR (1, 3) {'nH': 343, 'npass': 112, 'minF': 146, 'maxF': 146, 'meanF': 146.0, 'hist_greedy': {'3': 112}, 'best_greedy': 3}
PAIR (1, 4) {'nH': 49, 'npass': 0, ...}
PAIR (2, 3) {'nH': 49, 'npass': 0, ...}
PAIR (2, 4) {'nH': 7, 'npass': 0, ...}
PAIR (3, 4) {'nH': 1, 'npass': 0, ...}
DONE elapsed 34.3s valid8=0 promising(best>=7)=90 smallF=875
```

- **Exhaustive coverage:** all 22,401 H across the 9 pivot pairs processed
  (16,807 + 2,401 + 343 + 2,401 + 343 + 49 + 49 + 7 + 1 = 22,401).
- **H ∩ B = {0} passes:** 13,072 total = 10,840 (0,2) + 1,120 (0,3) + 1,000 (1,2) + 112 (1,3); zero for other 5 pairs.
- **Greedy MIS (12 random orders per passing H):** max |I| = **7**
  (82 H in (0,2), 8 H in (1,2)); **no H reached |I| >= 8** (`valid8=0`).
  Hence no `M = 49*8 = 392` witness and no witness JSON is emitted.
- **|F| statistics:** min |F| = 122 (96 H in each of (0,2) and (1,2)); max |F| = 226 (0,2).
- **Promising list:** 90 H with greedy best 7 (`promising` in `full_scan_results.json`).
- **Unusually small |F| list:** 875 H with |F| <= 140 and greedy best < 7
  (`smallF` in `full_scan_results.json`; F values 122/128/134/140, 175/125/192/383 H).

## Exact alpha (MILP) example

`scipy.optimize.milp` (HiGHS) on the (0,2) H with `vals=[0,1,5,3,4]`, |F|=122:
`status=0 Optimal`, **alpha = 7**, `mip_gap=0.0`, 20,923 edge constraints, 21.3 s
(selected vertices re-checked independent). A second MILP on an F=140 H hit the
120 s limit; a bitset exact MIS prototype was stopped at the Round-2 hard stop
and is not claimed as a result. Therefore: exact optimum confirmed for one
promising H is 7; for the rest the negative `|I|>=8` claim is the exhaustive
greedy-scan result (numerical), not an exact optimality proof.

## Honest status

- **No zero-conflict M >= 368 witness found.** Best greedy |I| = 7 gives at most
  M = 49*7 = **343** points, below the d=5 seed 367 and below threshold 368.
  `valid8 = 0`, so no `discrete_z7` witness file; `tools/pod2_exact.py` and
  `checks/verify_lower_and_quantum.py --witness` are not applicable.
- The exhaustive part is the enumeration of all 22,401 H, the exact H∩B tests,
  exact F construction and exact greedy independence checks; non-existence of an
  |I|>=8 independent set for every H is established by 12-order greedy only
  (numerical evidence, not a proof). Exact MILP optimum 7 on one promising H.
- Structural observation: for (1,3) all passing H have |F|=146 and F∪{0} is a
  union of 3 cosets of a 2-dim subspace, giving alpha=3 (consistent with greedy).
- Lead relay: structural closure of the torus/lattice/Bragg route (half-grid
  rounding lemma M_torus(d)=alpha(C7^{boxtimes d})); this Round-2 work is direct
  discrete d=5 only.

## Files

- `quotient_lib.py` — exact RREF/quotient/F/greedy/independence/coset utilities.
- `pilot_small.py` — small pivot-pair pilot (`pilot_small_results.json`).
- `sample_pairs.py` — 200-H samples of large pairs (`sample_pairs_results.json`).
- `full_scan.py` — **exhaustive 22,401-H scan** (`full_scan_results.json`: summary,
  F histograms, 90 promising H, 875 smallF H, valid8 list empty).
- `exact_mis.py` — bitset exact MIS prototype (stopped; not used as result).
- `test_promising.py` — MILP test harness (exact alpha example).
- `outputs/final_summary.json` — compact final summary.
- `submission.json` — final machine-readable submission.
