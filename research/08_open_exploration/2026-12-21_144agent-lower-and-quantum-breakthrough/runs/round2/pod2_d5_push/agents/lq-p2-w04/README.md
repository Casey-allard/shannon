# lq-p2-w04 — Round 2: k=1 coset-quotient deep MIS in Z_7^5 (Pod 2, task-30)

Agent `lq-p2-w04` (Pod 2 lead `lq-pod2`); tree `tree-cf3b9aaf4be9b9c1`; shared task `task-30`.
All Round-2 writes are confined to
`runs/round2/pod2_d5_push/agents/lq-p2-w04/`. No agents spawned, no git ops,
no protected/old paths touched. Round-1 outputs are read-only history.

## Assignment

Direct discrete `Z_7^5` search, target `M >= 368`. My slice: **k=1 coset-quotient
deep MIS**. Enumerate all 2,801 projective order-7 lines `H=<v>` in `F_7^5`;
keep valid lines (`H ∩ B = {0}`, `B = {-1,0,1}^5 = {0,1,6}^5`, 243 vectors);
on `G = F_7^5/H ≅ (Z_7)^4` (`N = 2401`) form `D = π(B)` and
`F = D \ {0}`. A union of cosets `π^{-1}(I)` is zero-conflict in `Z_7^5` iff
`I` is independent in the Cayley graph `Cay(G,F)` (difference set avoids `F`),
and then `M = 7 |I|`. Target: `|I| >= 53` ⟺ `M >= 371` (beats baseline and the
old d5 record 367; `floor(vartheta^5/7) = 57`). Any `|I| <= 52` gives `M <= 364`.

## Environment (every run)

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
```

## Scripts (in this directory)

| file | purpose |
|---|---|
| `coset_lines.py` | exact enumeration of 2801 lines, validity, `|F|`, 4D-FFT adjacency eigenvalues, Hoffman bound → `line_stats.json` |
| `mis_tools.py` | bitset graph construction (`N=2401`), randomized greedy, (1,2)-swap/plateau local search |
| `mis_sa.py` | fixed-size simulated annealing on subsets of size k (energy = # internal conflict edges) |
| `milp_alpha.py` | HiGHS (`scipy.optimize.milp`) maximum-independent-set MILP (2401 binary vars, edge constraints) |
| `results_summary.json` | captured exact census numbers and all heuristic/MILP outputs |
| `line_stats.json` | per-line census: all 2801 reps, validity, `|F|`, `lam_min`, Hoffman bound, `F` for valid lines |

## Captured exact results

### Line census (`coset_lines.py`, 19.5 s)

* canonical projective lines: **2801**; valid (`H∩B={0}`): **2680**; invalid: 121.
* degree `|F|` distribution over valid lines:
  `188:40, 206:120, 218:160, 224:120, 226:80, 230:240, 234:160, 236:160, 238:160, 240:80, 242:1360`.
* Top Hoffman (ratio) bound example: `v=[1,1,1,1,2]`, deg 226, `lam_min=-40.648`,
  Hoffman `366.01` — weak (independent set ≤ 57 is known from theta), so the
  spectral ratio bound is not useful for ranking; ranking used small degree first.
* Output: `line_stats.json`.

### Heuristics (bounded, numerical; NOT certificates, no witness)

Greedy randomized + (1,2)-swap/plateau local search, 100 runs per line:

| line v | deg | best independent set | time |
|---|---:|---:|---:|
| `[0,0,0,1,2]` | 188 | 30 | 4.5 s |
| `[0,0,0,1,3]` | 188 | 30 | 5.2 s |
| `[1,6,1,0,3]` | 236 | 39 | 4.2 s |

Fixed-size simulated annealing (energy = # conflicting pairs inside the k-set;
0 would be a certificate-producing independent set):

| line v | deg | k | steps | best energy | time |
|---|---:|---:|---:|---:|---:|
| `[0,0,0,1,2]` | 188 | 53 | 200,000 | 22 | 8.8 s |
| `[1,6,4,5,0]` | 242 | 53 | 200,000 | 14 | 7.3 s |
| `[1,6,4,5,0]` | 242 | 40 | 120,000 | 1 | 4.0 s |
| `[1,6,4,5,0]` | 242 | 45 | 120,000 | 7 | 4.2 s |
| `[1,6,4,5,0]` | 242 | 48 | 120,000 | 9 | 4.0 s |
| `[1,6,4,5,0]` | 242 | 50 | 120,000 | 10 | 5.8 s |
| `[1,6,4,5,0]` | 242 | 52 | 120,000 | 15 | 3.8 s |
| `[1,6,4,5,0]` | 242 | 53 | 120,000 | 14 | 2.9 s |
| `[1,6,4,5,0]` | 242 | 53 | 800,000 | 10 | 26.2 s |

No run reached energy 0 at any k; the best independent set actually built was
**39** (line `[1,6,1,0,3]`, deg 236). All runs are numerical heuristics only.

### Exact MILP attempt

`milp_alpha.py -1 45.0` on line `v=[1,6,4,5,0]` (deg 242, 290,521 edges,
2401 binary variables, constraints `x_u+x_v<=1`):
HiGHS returned `status=1`, `"Time limit reached. (HiGHS Status 13:
model_status is Time limit reached; primal_status is None)"` after 228.84 s wall
(build + solve), **no primal incumbent and no bound**.  (The process was moved
to background at the 200 s tool timeout and finished before the hard stop; it
was not restarted.)

## Honest conclusion / status

* **Target `|I| >= 53` (M = 371) NOT reached; no zero-conflict witness exists
  in this directory.** Best constructed independent set = 39; SA at k=53
  stalled at 10–22 internal conflicts; the one MILP attempt hit its time limit
  without an incumbent.  This is a bounded negative/numerical result for the
  k=1 coset-quotient family, not an optimality proof for any line.
* Because `|I| <= 52` for every line would only give `M <= 364 < 368`, the k=1
  quotient route did not produce a baseline-beating code in the time available;
  deep tabu/ILS on the top ~50 lines and bitset B&B were cut by the Round-2
  hard stop.
* Status recorded in `submission.json`: `numerical` (census is exact; MIS
  search results are heuristic; no certificate/witness to submit to
  `tools/pod2_exact.py` or `checks/verify_lower_and_quantum.py --witness`).
* No binaries/ELF/temp files; Python was always run with `-B` and
  `PYTHONDONTWRITEBYTECODE=1` (no `__pycache__`/`.pyc`).
