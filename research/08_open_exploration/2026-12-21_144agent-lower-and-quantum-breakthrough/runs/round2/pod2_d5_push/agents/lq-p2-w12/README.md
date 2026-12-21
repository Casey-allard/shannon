# lq-p2-w12 — Round 2: exact small-exchange traversal of Z7^5 M=367 codes

Agent `lq-p2-w12`, Pod 2 Round 2 (`runs/round2/pod2_d5_push/agents/lq-p2-w12`), tree `tree-cf3b9aaf4be9b9c1`, shared task `task-30`.

## Result (final, honest)

- **No M=368 witness found.** Status: `numerical` (exact negative single-exchange enumeration + exact seed verification).
- **Exhaustive single-exchange result from the seed:** for every removal set `R` of size `r=1,2,3` reachable by one exchange
  (pool `P_R = {v outside seed : C(v) ⊆ R}`), the exact maximum independent set satisfies
  `MIS(P_R) ≤ |R|`. Hence **no M=368 code is reachable from the seed by a single r≤3 exchange.**
  - r=1: 7 pools (the 7 singleton-conflict vertices), MIS = 1 each, 0 improving, 7 alternative 367 pools.
  - r=2: 2738 candidate R, 55 pools with ≥2 vertices (hist MIS: 30×1, 25×2), max MIS=2, 0 improving, 25 alternative 367 pools
    (including the Round-1 K=2 pool `R=(240,287)` replacing seed rows 240,287 by vertices 11442 and 12031).
  - r=3: 83,628 candidate R, 413 pools with ≥3 vertices (hist MIS: 121×1, 254×2, 38×3), max MIS=3, 0 improving, 38 alternative 367 pools.
- **Alternative-code library:** 7+25+38 = 70 optimum exchange pools (95 when singleton triples are counted with multiplicity)
  produce distinct M=367 codes. `traverse.py` (BFS over this library: for each new 367-code it checks addable
  vertices `|C(v)|=0`, 1-swap/r≤2 improvements, and expands alternative codes) is written and on disk but was
  **not run before the Round-2 hard stop**. Therefore multi-step reachability to M=368 remains open.
- **Seed exact check:** `seeds/d5_M367.txt` (sha256 `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`):
  `verify_discrete` ok by both `kdtree` and `bitset`; `check_bound(367,5)` = not beating certified baseline
  (root 3.257865966783516, threshold M=368). No new witness file is produced because no M≥368 exists.

## Method

1. Encode Z7^5 vertices as `sum c_k 7^k`; all 16,807 vertices, 242 conflict offsets `{-1,0,1}^5\{0}`.
2. For the 367-point seed, accumulate conflict incidences to obtain every outside vertex's conflict set `C(v)`:
   7 vertices with `|C|=1`, 231 with `|C|=2`, 1504 with `|C|=3`, 3122 with `|C|=4` (0 addable).
3. For each removal pool `R` (|R|≤3), `P_R = {v outside : C(v)⊆R}`; exact bitmask branch-and-bound MIS on
   the induced conflict graph of the tiny pool (pool sizes ≤ ~13). `MIS > |R|` would give ≥368;
   `MIS = |R|` gives alternative 367-codes.
4. Candidate R coverage: r=1 all singleton keys; r=2 all size-2 keys plus `{s,t}` for singleton key s;
   r=3 all size-3 keys, all pair-key plus third seed, and triples of singleton keys.

## Files

| file | content |
|---|---|
| `exchange.py` | conflict-set analysis (`analyze`), general `PoolEngine`, exact bitmask MIS (`mis_enumerate`) |
| `traverse.py` | BFS driver over alternative 367-codes with addable/1-swap/r≤2 improvement checks (not run before stop) |
| `outputs_summary.json` | captured exact results incl. all alt-R lists, seed verification, check_bound |

All runs used `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No packages installed, no `__pycache__`/`.pyc`/binaries, no writes outside this directory, no git operations.
