# lq-p1-w21 — Round 2: explicit algebraic / coset / quotient / product constructions for d=6

Agent `lq-p1-w21`, pod `pod1_d6_push`, Round-2 task R2-1 (task-29).
Written only under `runs/round2/pod1_d6_push/agents/lq-p1-w21/`.
All Python runs used the pinned prefix (`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3
-B -W error <script>.py`). `tmp/` removed; no `__pycache__`/`.pyc`/binaries.

## Honest verdict

**No construction found here beats the Round-2 START witness M=1120.**
Consequently **no `witness_d6_M*.json` is written** (`witnesses-none.txt`).
Best two-method exact-verified M in d=6 from this Round-2 work:
- **M = 1,101** — product `seed_d5 (367) × A1 (3)` (R1 product, re-verified here
  in d=6; below START 1120 and below certified threshold 1198).
- **M = 882** — new order-49-subgroup coset-union lift (quotient codim r=4,
  α=18) in `F7^6`, exact two-method verified, below 1120.
All heuristic quotient searches (r=4, r=5) also stayed below 1120.
`M ≥ 1198` is required to beat certified baseline `3.2588407547461085`; not reached.

## START witness check
`runs/round2/pod1_d6_push/START_d6_M1120.json` parsed, sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`,
M=1120 points, verified 0-conflict by both independent exact methods
(`w21_common.verify`: split-half big-int bitmask + direct cyclic-coordinate
integer pairwise test). No baseline-beat claim (needs ≥1198).

## Exact constructions verified in `04_finalize_r2.py`
Output `construction_tables.json` / `construction_tables.output.txt`.

| construction | family | size | two-method 0-conflict | >1120? |
|---|---|---:|---|---|
| order-49 coset union, r=4 quotient, α=18 (`search_d6_r4_best_a.json`) | coset/quotient | **882** | yes | no |
| product d5_seed × A1 = 367×3 | product lift | **1,101** | yes | no |

Coset-union mechanics: for `M: F7^6 → F7^r` with H=ker M, D=M({-1,0,1}^6),
a union of cosets `M^{-1}(S)` is independent iff H∩B^6={0} and
`(S−S)∩(D\{0})=∅`; size `|S|·7^{6-r}`.  For r=4 (H dim 2, |H|=49) each unit
of α gives 49 points, so beating 1120 would need α≥23 (23·49=1127).  Best
found α=18 (882).  For r=3 (|H|=343) the vartheta bound caps α≤3 (≤1029);
r=2 (|H|=2401) cannot exist validly (2401>vartheta^6≈1333).

## Saved search outputs and exact evidence

Exact two-method verification (`w21_common.verify`):
- seed/START M=1120: pass (in `construction_tables.json["start_witness"]`).
- r=4 coset lift M=882: pass.
- product M=1101: pass.

Heuristic search outputs (not optimality proofs, negative evidence only):
- `probe_d6_r4.json` — 4 random r=4 maps, bitset ILS: α ∈ {13,16,18,None};
  best M=882.
- `search_d6_r4_log_a.json` / `search_d6_r4_best_a.json` — 20 random r=4 maps
  (16 trivial-zero), bitset ILS (100k iters, 8 restarts each): α max 18
  (M=882), median 17; best matrix `|D|=636`, α=18 saved with S_vertices.
- `probe_fast_r4.json` — 300 random r=4 maps, adjacency-free fast greedy
  (4 restarts each): 260 trivial-zero, greedy α min 12 / median 15 / max 17
  (M≤833); no α≥23.
- `probe_fast_r5.json` — 40 random r=5 maps (H dim 1, order-7 subgroup,
  factor 7), fast greedy 3 restarts: all 40 trivial-zero, α min 95 / median
  102 / max 109 (M≤763; beating 1120 needs α≥161).
- Other explored: block-diagonal r=4 maps `(2×3)+(2×3)` and minimal-|D|
  quotient (`|D|=440`) were worse in quick inline tests (α≤17; α=10 for the
  `F7^2×B^2` product map); not saved as evidence files.
- Covering-radius check: the d5 seed M=367 covers all of `F7^5` by radius-1
  Chebyshev balls (100%), so naively adding an adjacent slice to three full
  copies is impossible (consistent with product 1101 < 1120).

## Status
- **Status: `computer-assisted (exact arithmetic)`** for the verified
  construction sizes (882, 1101) and START re-verification; the "no
  construction beats 1120 / no α≥23" statements are **search-bounded
  negative evidence**, not exhaustive optimality proofs.
- **Blockers:** Round-2 stop order arrived before r=4 matrix optimization and
  r=5 ILS could be run; no witness candidate reached 1120.  The gap to the
  certified threshold (1198) remains large for these algebraic families.

## Files
Scripts:
- `w21_common.py`, `w21_coset.py`, `w21_search.py`, `w21_fast.py` — exact
  verification, quotient/coset construction, bitset ILS, fast adjacency-free
  greedy utilities (copied from/adapting R1).
- `01_probe_d6_r4.py` — initial r=4 order-49 quotient probe.
- `02_search_d6_r4.py` — random r=4 quotient + bitset ILS search (incremental
  best save).
- `03_probe_fast.py` — large fast-greedy survey for r=4 / r=5.
- `04_finalize_r2.py` — verifies START and explicit lifts; writes
  `construction_tables.json`.

Outputs:
- `construction_tables.json`, `construction_tables.output.txt`
- `probe_d6_r4.json`, `search_d6_r4_log_a.json`, `search_d6_r4_best_a.json`
- `probe_fast_r4.json`, `probe_fast_r5.json`
- `witnesses-none.txt`, `README.md`, `submission.json`

Key SHA-256:
- `construction_tables.json`: `a70f353b759f520c2b9afab887b90590fb14cdc8b24209663bf215807be0bb33`
- `search_d6_r4_best_a.json`: `9c20f71f86aced6592f3909a538ce1047d11c85ee560cbf3cb8e3c2ab6ae9a52`
- `construction_tables.output.txt`: `dab524489f518fb477f5c18f93a8f0b8a6d876dcbac1ebb4bd6b45a488c7d05b`

## Falsifier
Rerun `04_finalize_r2.py`: any listed construction failing either exact method
or exceeding its stated M refutes the exact table.  The search-bounded negative
claim is falsified by an explicit order-49 coset-union construction with α≥23
(M≥1127) for d=6, or an order-7 coset union with α≥161 (M≥1127).

## Closed-bucket check
Constructive lower-bound witnesses only (explicit integer sets in Z_7^6);
no classical upper-bound engine/closed Bucket 1–37 is proposed or revived.
