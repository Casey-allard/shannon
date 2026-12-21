# lq-p1-w12 — Round-2 d=6 cover-set probes and LNS from M=1120

Agent: `lq-p1-w12`, pod `pod1_d6_push` (Round 2, task-29, tree-cf3b9aaf4be9b9c1).
Input (read-only): `runs/round2/pod1_d6_push/START_d6_M1120.json`
(exact d=6 M=1120, SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).
Assigned: d6 void/cover-set probes and LNS from M=1120, target M=1121..1198.

## Headline result (exact, honest)

| item | value |
| :--- | :--- |
| best verified M in this directory | **1120** (the START baseline; NOT a new record) |
| new witness strictly larger than 1120 | **none found** |
| `witness_d6_M*.json` written | none (no verified improvement existed to save) |
| M=1121 intermediate milestone | not reached |
| M=1198 certified-baseline threshold | not reached |
| status | `numerical` (exact two-method check of baseline; exact exhaustive negative for the enumerated release family; no improvement) |

No claim above M=1120 is made. The START witness was re-verified from scratch
by two independent exact methods and by the shared Pod-6 verifier on a
byte-exact baseline copy:

- `verify_d6.py` → `verify_d6_output.txt/json`: `two_method_exact_ok=True`
  (method A big-integer bitmask dilation: dilated popcount 117649, intersection
  popcount 1120; method B direct cyclic-coordinate Chebyshev pair scan: 0
  conflicts; distinct=True). Conclusion: no witness >1120 in this directory.
- `checks/verify_lower_and_quantum.py --witness baseline_d6_M1120.json` →
  `shared_verifier_baseline_output.json` / `shared_verifier_baseline_stdout.txt`:
  `status=verified`, `ok=true`, `failed=0`; baseline copy SHA-256
  `1a78e17b4749ff34747688acdc86ee7b51bbbc26d886c1782f69517f36070e23`
  (`.sha256` sidecar `baseline_d6_M1120.json.sha256`). This certifies the
  0-conflict baseline of size 1120 only; it is not an improvement.

## Exact structure of the M=1120 START witness

From `analyze_d6.py` (`analyze_d6_output.*`) and `explore_d6.py`
(`explore_d6_output.txt`):

- **Maximality / cover profile.** `sum cover = 1120·729 = 816,480`,
  `min cover = 1`, `max cover = 19`, `#(cover==0) = 0` → maximal (no free
  vertex). Cover distribution:
  `1:1358, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910, 8:16855,
  9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58,
  17:32, 18:9, 19:2`.
- **Private vertices.** 1358 vertices of cover 1; private vertices per code
  point: 1:886, 2:230, 3:4 (min 1, max 3, mean 1.21). Hence no 1-for-2 move
  exists using only private vertices.
- **Distance profile.** No pair at cyclic Chebyshev distance 1; ordered pair
  counts dist-2: 169,988 (mean 151.775 per point), dist-3: 1,083,292
  (mean 967.225). Every pair has distance 2 or 3.
- **Marginals / pair structure.** Axis 0 is strongly nonuniform:
  `[197,145,208,84,213,122,151]`; axes 1–5 are nearly uniform (±5). All 15
  coordinate pairs have all 49 cells occupied; the only strong pair
  correlation is `(0,4)` (chi² = 516.5, max cell 50), then `(0,5)` 118.5,
  `(0,1)` 116.4, `(0,3)` 114.0, `(0,2)` 113.2; all pairs among axes 1–5 have
  chi² ≤ 20.3. No clean modular/affine concentration: for every pair the
  best affine relation `x_b − c·x_a mod 7` has chi² ≤ 37.9 (only `(0,4)`
  c=6 has chi² 37.9, all others ≤ 1.4). The seed is not a clean fiber product
  along any coordinate pair, so cell-fiber probes were not the primary tool.

## Exact negative evidence: single-vertex cover-set releases, |R| ≤ 6

Method (`release6.py`): for every vertex `v` with `cover[v] ≤ T`, compute its
covering set `R_v = { code points in box(v) }`, group vertices by `R_v`
(distinct covering sets `R`). The freed region after removing `R` is exactly
`F(R) = union_{∅≠S⊆R} {v : R_v = S}` (subset-index lookup; no state mutation).
For every `R`, compute the **exact maximum independent set** of the conflict
graph on `F(R)` (Tomita-style greedy-colour branch and bound, exact integer).
If that maximum exceeded `|R|`, a strictly larger 0-conflict set would exist;
the script would verify it by two methods and save `witness_d6_M*.json`.

- **T=4 exact** (`release6.py 4 80 8 1 probe` → `release6_T4_probe_output.txt`,
  `release6_T4_output.json`, `release6_T4_improvements.json` = `[]`):
  16,102 distinct covering sets (m=1:1120, m=2:1364, m=3:4176, m=4:9442),
  all 16,102 solved exactly (freed max 16). Every case:
  `max independent set of F(R) == |R|`. `better=0, equal=16102, worse=0`.
- **T=6 exact** (`release6.py 6 80 8 1 probe` → `release6_T6_probe_output.txt`,
  `release6_T6_output.json`, `release6_T6_improvements.json` = `[]`):
  48,976 distinct covering sets (m=1:1120, m=2:1364, m=3:4176, m=4:9442,
  m=5:14531, m=6:18343), all 48,976 solved exactly. Freed-region sizes:
  m=1: 1–3; m=2: 3–7; m=3: 4–12; m=4: 5–16; m=5: 6–24; m=6: 7–29.
  `max_exact_added = m` for every m; `best_gain=0` for every m;
  `better=0, equal=48976, worse=0`.
- **T=2 randomized check** (`probe_voids6.py 2 8` →
  `probe_voids6_T2_output.txt/json`, `probe_voids6_T2_improvements.json`=`[]`):
  2,484 distinct sets (1120 size-1, 1364 size-2), 8 randomized greedy
  repackings each: `better=0, equal=2484, worse=0, best_gain=0`.
- `release6.py 4 ... count` (`release6_T4_count_*`): counting-only run used
  to size the freed regions before the exact sweep.

**What this proves (exact):** starting from START_d6_M1120, no improvement can
be obtained by deleting the covering set `R` of any single vertex with
`|R| ≤ 6` and adding an independent set from the freed region — the best
possible repacking has size exactly `|R|` in every one of the 48,976 distinct
cases examined. It also shows every such release has an equal-size repacking
(plateau moves exist), but no strict gain.

**Limitations / what is NOT claimed.** The exact negative is only for this
single-vertex cover-set release family (|R| ≤ 6). It is not a proof that
α(C7^⊠6) = 1120 or that M=1121 is impossible. Not run before the Round-2
wrap-up: `plateau6.py` (iterated plateau/sink/tabu LNS with vertex, joint
two-vertex, and 4/5-coordinate window moves — written and syntax-checked only,
no execution output), multi-vertex/joint releases, covering-set releases of
size ≥7, exact MIS on larger freed regions, and from-scratch constructions.
The `T=8` count run was killed (too slow under machine load) and its empty
output file removed; `probe_exact6.py` and `count_release6.py` were superseded
by the faster subset-index `release6.py` and are kept only as alternates.

## Files

Scripts (all runnable with the pinned interpreter; `compile()` syntax-checked):
- `d6lib.py` — loader, two-method exact verifier (bitmask dilation + cyclic
  Chebyshev pairs), SHA-256, witness writer.
- `lns6.py` — exact occupancy/cover engine over Z7^6, free-vertex queries,
  randomized greedy packing.
- `analyze_d6.py` — START verification, cover profile, marginals, pair chi²,
  distance profile, private-vertex ownership.
- `explore_d6.py` — pair-cell occupancy and affine-concentration scan.
- `probe_voids6.py` — earlier state-mutating void probe (T² run used).
- `release6.py` — fast subset-index cover-set release analysis with exact
  maximum independent set on freed regions; produced the T=4 / T=6 evidence.
- `verify_d6.py` — standalone exact baseline/witness verifier.
- `probe_exact6.py`, `count_release6.py` — earlier alternates, superseded.
- `plateau6.py` — deeper sink/tabu LNS implementation, written and syntax
  checked; NOT executed before wrap-up.

Outputs (captured exact runs):
- `analyze_d6_output.txt`, `analyze_d6_output.json`
- `explore_d6_output.txt`
- `probe_voids6_T2_output.txt`, `probe_voids6_T2_output.json`,
  `probe_voids6_T2_improvements.json`
- `release6_T4_count_output.txt`, `release6_T4_count_output.json`,
  `release6_T4_count_improvements.json`
- `release6_T4_probe_output.txt`, `release6_T4_output.json`,
  `release6_T4_improvements.json`
- `release6_T6_probe_output.txt`, `release6_T6_output.json`,
  `release6_T6_improvements.json`
- `verify_d6_output.txt`, `verify_d6_output.json`
- `shared_verifier_baseline_output.json`, `shared_verifier_baseline_stdout.txt`
- `baseline_d6_M1120.json`, `baseline_d6_M1120.json.sha256`

Reproduce (from this directory):

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_d6.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error release6.py 6 80 8 1 probe
```

## Closed-bucket check

Constructive discrete lower-bound search on Z7^6 independent sets, starting
from the provided exact d=6 M=1120 start witness. No upper-bound proposal, no
asymptotic/spectral claim, no Bucket 1–37 engine revived, no POD1C /
T4-SHEARER line. All writes are inside this agent directory.
