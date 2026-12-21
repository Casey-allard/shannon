# lq-p1-w04 — Round 2 (R2-1, task-29): d6 M=1120 exact multi-slice/pool MILP push

Worker `lq-p1-w04`, pod `pod1_d6_push`, tree `tree-cf3b9aaf4be9b9c1`.
Scope of this directory: `runs/round2/pod1_d6_push/agents/lq-p1-w04/`.

## Bottom line (honest, final)

- **Best exact-verified M remains 1120** (the read-only start artifact
  `runs/round2/pod1_d6_push/START_d6_M1120.json`, SHA-256
  `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).
  It is our own two-method verification too and it passes the shared Pod-6
  verifier (below).
- **No d6 M>1120 witness was found; no `witness_d6_M*.json` was created.**
  Hence no new intermediate record and nothing beats the certified baseline
  (needs M>=1198; M=1121..1197 would be an intermediate integer record only).
- Exact negative evidence obtained by allowed-pool MILPs around M=1120:
  every signature-seeded LNS neighbourhood `F = sig(v)` with `|F| <= 2`
  (all 234 distinct size-1 signatures and all 1364 distinct size-2 signatures
  of outside vertices) was solved to HiGHS `Optimal`, gap 0, and gave
  **no improvement** (`selected_M == |F|`). Of these, 4 size-1 pools and 530
  size-2 pools were non-trivial and actually solved; the remaining 230 + 1068
  pools were skipped because they contain only the freed points plus <=1
  outside vertex (cannot exceed |F|, see below). Max pool size was 7.
  Full per-pool records are in `outputs/scan_sig_c1.jsonl` and
  `outputs/scan_sig_c2.jsonl`.
- This is a local negative result only (single-signature neighbourhoods of
  size <=2). It is **not** an upper bound for alpha(C7^⊠6) and no claim is made
  that M=1121 is impossible. Broader random/ball/1D-or-2D-slice MILP moves were
  not run before the Round-2 wrap-up stop signal.

## What was computed

1. `scripts/analyze_start.py` -> `outputs/start_analysis.json`
   - Parsed START (`M=1120`, `d=6`), verified own two-method exact check:
     bitmask pass (0 undirected conflicts) and direct pairwise pass (626,640
     pairs, 0 conflicts). Start file SHA-256 matches the supplied sidecar.
   - Structurally: the set is **maximal** (`addable_vertices_not_in_set = 0`,
     `cover0_count = 0`; every vertex of Z_7^6 is within cyclic L_inf distance
     <=1 of at least one set point). Cover histogram max = 19;
     `cover1_count = 1358`, of which 238 are outside the set.
   - Pool sizes for prospective moves: random freed F of size k have allowed
     pools about 1-2.2x k for k=1..128; spatial balls about 1.3-2.6x k;
     1-D fixed-coordinate slices (F mean 160, VARYING 5 coords) pool mean 777
     (max 2004); 2-coordinate-fixed slices (F mean 23.6, VARYING 4 coords)
     pool mean 51.6 (max 256). These guided the tractable-subproblem design.
2. `scripts/signatures.py` -> `outputs/signature_stats.json`
   - For each of the 116,529 outside vertices v, built its conflict signature
     `sig(v) = {i in I : v conflicts with I_i}`. Histogram of |sig(v)|:
     [0,238,1513,4625,10158,15156,19122,19910,16855,12353,7992,4506,2301,1052,
     461,186,58,32,9,2] for sizes 0..19. Distinct signatures: 112,018.
   - Size-1 signatures: 234 distinct groups; per-point cover-1 outside counts
     have max 2 (hist: 886 points with 0, 230 with 1, 4 with 2). No
     non-conflicting pair exists inside any size-1 group
     (`cover1_improvement_pairs = []`).
   - Size-2 signature groups with multiplicity >=2: 145; brute-force independent
     number within each such group never exceeded 2 (`sig2_any_excess = []`).
3. `scripts/pool_milp.py` + `scripts/scan_signatures.py`
   - Exact allowed-pool MILP: for freed subset `F subset I`, fix `P = I \ F`;
     allowed pool `A = {v in Z_7^6 : v conflicts with no point of P}`.
     Variables x_v in {0,1} for v in A; objective max sum x_v; constraints are
     all active maximum-clique rows `t+{0,1}^6` (intersected with A, only rows
     with >=2 pool vertices) plus valid fiber-alpha cuts on the pool
     (`j`-dimensional coordinate fibers: alpha_1=3, alpha_2=10, alpha_3=33,
     alpha_4=121, alpha_5=401), solved by `scipy.optimize.milp` (HiGHS 1.12.0
     in SciPy 1.18.1, Python 3.15.0, macOS arm64). Any independent solution
     of size > |F| would replace F and improve |I|.
   - For every distinct signature `sig(v)` with |sig(v)| <= 2, set
     `F = sig(v)` (so v is guaranteed allowed) and solve the pool MILP.
     Exact statuses: all solved pools returned HiGHS status 0 (`Optimal`),
     `mip_gap = 0.0`, `selected_M == |F|`, `improvement = 0`.
     - c1: 234 signatures; 4 tested (pool max 3), 230 skipped (<=1 outside
       vertex), all 4 Optimal/no improvement, elapsed 6.36 s.
     - c2: 234 size-1 + 1364 size-2 signatures; 530 tested (pool max 7), 1068
       skipped (<=1 outside vertex), all 530 Optimal/no improvement, elapsed
       30.37 s.
   - Rationale for the skip: pool `A = F union {outside vertices with
     sig(v) subset F}`. If only one outside vertex w is present and
     sig(w) subseteq F has size s >= 1 (maximality gives s>=1), using w drops
     all s blocked points, so the best set containing w has size
     |F| - s + 1 <= |F|; the same holds for F alone. So no improvement is
     possible. (The code skips `len(pool) - len(F) <= 1`.)
4. Shared Pod-6 verifier run on START (read-only):
   `checks/verify_lower_and_quantum.py --witness START_d6_M1120.json` exited 0
   with `ok: true`, `accepted: true`, `status: "verified"`, file SHA-256
   `ed86c4fe...`; report in `outputs/shared_verifier_start.json`.

## Exact MILP evidence summary

| run | neighbourhoods | solved pools | max pool | HiGHS statuses | best selected M | improvement |
|---|---:|---:|---:|---|---:|---:|
| `scan_sig_c1` | 234 size-1 signatures | 4 | 3 | 4 x Optimal (status 0), gap 0 | = |F| = 1 | 0 |
| `scan_sig_c2` | 234 size-1 + 1364 size-2 signatures | 530 | 7 | 530 x Optimal (status 0), gap 0 | = |F| (2 for size-2) | 0 |

`inputs/seeds/START` was only read. No files outside this agent directory were
modified.

## Files in this directory

Scripts (runnable with pinned Python):
- `scripts/d6common.py` — encoding, neighborhood indices, two independent exact
  zero-conflict verifiers (big-int bitmask + direct pairwise), witness writer.
- `scripts/analyze_start.py` — start verification + maximality/cover/pool stats.
- `scripts/signatures.py` — conflict-signature statistics of M1120.
- `scripts/pool_milp.py` — exact allowed-pool independent-set MILP builder and
  SciPy/HiGHS solver (clique rows + fiber-alpha cuts).
- `scripts/scan_signatures.py` — exhaustive size-<=k signature-seeded scan.

Outputs (captured exact results):
- `outputs/start_analysis.json`
- `outputs/signature_stats.json`
- `outputs/scan_sig_c1.jsonl`, `outputs/scan_sig_c1.jsonl.summary.json`
- `outputs/scan_sig_c2.jsonl`, `outputs/scan_sig_c2.jsonl.summary.json`
- `outputs/shared_verifier_start.json`
- `outputs/SHA256SUMS.txt` — hashes of README, submission, scripts, outputs,
  logs (excludes itself).

Logs:
- `logs/analyze_start.log`, `logs/signatures.log`, `logs/scan_sig_c1.log`,
  `logs/scan_sig_c2.log`, `logs/shared_verifier_start.log`.

Manifest: `submission.json`. No witness file was created because no M>1120
candidate was found. Temporary directory `tmp/` is empty; no `__pycache__`,
`.pyc`, or binaries exist.

## Reproduce

Let `A` be this directory and `R2` the Round-2 pod directory
(`.../runs/round2/pod1_d6_push`). Every Python invocation uses:
`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TMPDIR="$A/tmp" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

```bash
$PY "$A/scripts/analyze_start.py" --start "$R2/START_d6_M1120.json" --out "$A/outputs/start_analysis.json"
$PY "$A/scripts/signatures.py"   --start "$R2/START_d6_M1120.json" --out "$A/outputs/signature_stats.json"
$PY "$A/scripts/scan_signatures.py" --start "$R2/START_d6_M1120.json" \
    --out "$A/outputs/scan_sig_c1.jsonl" --max-c 1 --time-per-pool 5
$PY "$A/scripts/scan_signatures.py" --start "$R2/START_d6_M1120.json" \
    --out "$A/outputs/scan_sig_c2.jsonl" --max-c 2 --time-per-pool 5
$PY "$V/verify_lower_and_quantum.py" --witness "$R2/START_d6_M1120.json" \
    --json-out "$A/outputs/shared_verifier_start.json"
```

## Claim status, falsifier, blockers

- **Status: `numerical`** (exact local MILP negative evidence; no new record).
- **Best verified M = 1120** (START, d=6; rate 1120^(1/6) = 3.2216...; below
  certified baseline; needs M>=1198 to beat baseline, M>=1121 for a new
  intermediate record).
- **Falsifier**: a `witness_d6_M*.json` with M>1120 that fails
  `scripts/d6common.py` two-method check or the shared verifier would refute
  any record claim (none is made); the negative signature-pool claim is
  falsified by any solved pool record with `selected_M > F_size` (none exists:
  all 534 saved records show status 0/gap 0/improvement 0), or by an error in
  the pool MILP encoding. The claim is explicitly limited to |sig(v)|<=2
  signature-seeded pools and does not assert global optimality or
  non-existence of M>1120.
- **Blockers**: Round-2 wrap-up stop arrived before broader LNS moves
  (random/ball/spatial 1D/2D slice moves with larger pools) could be run;
  no improvement was found in the exact subproblems completed. The start set
  is maximal and locally optimal in all tested signature neighbourhoods.
- **Closed-bucket check**: constructive finite-d lower-bound search only; no
  upper-bound/spectral/entropy/PPT proposal and no all-d asymptotic claim.
