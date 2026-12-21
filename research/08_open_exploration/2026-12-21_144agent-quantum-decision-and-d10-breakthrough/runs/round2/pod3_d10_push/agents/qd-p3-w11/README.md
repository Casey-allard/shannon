# qd-p3-w11 — Round 2: exact d10 checker, randomized/LNS search around M=134753 & M=134705, sibling-witness audit ledger

- **Agent:** `qd-p3-w11`, Pod 3 (`pod3_d10_push`), seat **d10**, Round 2.
- **Write scope:** this directory only. Round-1 dir is read-only; no git, no installs, no new agents.
- **Environment:** `CUDA_VISIBLE_DEVICES=""`, pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- **Status (final, honest):** no improved d10 witness produced or verified in this seat; no round-2 sibling witness with M > 134753 appeared in the completed audit (43 scans of 18 kind-tagged files, 12 unique canonical witnesses, all pinned accepted/verified, 0 rejected, 0 urgent). Best verified d10 remains **M=134753** (canonical-PS Gao product, w02), 340 short of the baseline threshold **135093**. The audit watcher and all exact pair/triple MILP runs completed.

## 1. Exact checker infrastructure (ported to Round 2, round-1 dir read-only)

- `fast_checker.py` — exact separable int32 cyclic box sums over Z7^10; `f(q)=|N(q)∩P|`, independent iff `f(p)==1 ∀p`.
- `coset_bitset_checker.py` — exact 16807-bit coset-bitset checker (5+5 split), ~7–12 s on M≈134k.
- `maximality_audit.py` — exact single-point-addability over all cosets via bitsets.
- `build_f_cache.py` — builds and caches exact int16 `f_base` for the w02 M=134753 witness (`cache/w02_M134753_int16.npy`, `cache/w02_M134753_keys.npy`, meta):
  `independent=true`, `M=134753`, `max f=121`, **`f==0` count = 0** (maximal), `f==1` count = 139937, histogram f=0..5 `[0,139937,144958,999611,2132478,2550360]`. This also independently confirms the corrected maximality of the canonical-PS witness.
- Seed M=134705 exact factorization cache rebuilt with `build_cache.py` (`_cache/f_base_int16.npy`, `_cache/seed_keys.npy`; 0 addable).
- Round-2 new scripts: `ils_search2.py` (state-generalized sparse drop-and-refill ILS), `allowed_scan.py`, `exact_small_allowed.py`, `giant_cavity_ils.py` (5D allowed-set MIS ILS), `coset_lns.py` (whole-coset / fibre-subset / multi-coset trades), `audit_round2.py` (pinned + own-checker audit ledger).

## 2. Search around w02 M=134753 (canonical-PS)

### 2a. Sparse drop-and-refill ILS (`ils_search2.py`)
Exact integer neighborhood-count maintenance; starts from the cached 134753 state; plateau random-walk acceptance + optional worse acceptance; no full-grid scans.

| chain | params | iters | accepted | changed | new pts | start | best | cur | seconds |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | k1..8, excl .15, worse .02 | 400 | 225 | 24 | 19 | 134753 | **134753** | 134746 | 21.6 |
| 2 | k2..20, bias .5 small-fibre≤30, excl .3, worse .02 | 400 | 111 | 96 | 442 | 134753 | **134753** | 134742 | 62.1 |
| 3 | k1..30, excl .5, worse .03 | 400 | 24 | 17 | 11 | 134753 | **134753** | 134637 | 72.6 |
| 4 | k1..4, excl 0, worse 0 | 400 | 400 | 18 | 19 | 134753 | **134753** | 134753 | 12.3 |
| 5 | k1..8, bias .8 small-fibre≤30, excl .6, worse .03 | 500 | 222 | 198 | 569 | 134753 | **134753** | 134734 | 83.5 |
| 6 | k5..50, excl .15, worse .02 | 300 | 19 | 7 | 6 | 134753 | **134753** | 134752 | 257.1 |

Total 2400 w02 iterations; **no state exceeded 134753** (`improved_events=[]` all chains; no `IMPROVEMENT_FOUND_w02.json`).

### 2b. Search around seed M=134705 in Round 2 (`ils_search2.py`)
| chain | params | iters | best | cur | changed | new pts | seconds |
|---|---|---:|---:|---:|---:|---:|---:|
| seed 1 | k1..20, bias .7 small-fibre≤10, excl .5, worse .03 | 400 | **134705** | 134693 | 208 | 1434 | 116.3 |
| seed 2 | k2..12, bias .8 small-fibre≤10, excl .7, worse .04 | 400 | **134705** | 134690 | 224 | 1241 | 93.2 |

Round-2 seed ILS: 800 more iterations, no improvement over 134705.

### 2c. Cosets, fibres, and "giant cavities" (`allowed_scan.py`, `exact_small_allowed.py`, `giant_cavity_ils.py`)

For coset x with fibre Y_x (first-layer x∈Z7^5, second-layer y∈Z7^5), after dropping the whole fibre the addable points in coset x form the exact 5D allowed set
`A_x = { y : f_base(x,y) - |N5(y) ∩ Y_x| = 0 }`.
Allowed scan (`allowed_scan_w02.json`, `allowed_scan_seed.json`):

| witness | fibre size classes: cosets -> allowed sizes |
|---|---|
| w02 M=134753 | 8:335 cosets -> 8/16; 19:3 -> 28; 26:5 -> 43; 341:5 -> 11619; 348:3 -> 12531; 359:327 -> 14123/14414/14636/14981; 367:32 -> 16807 |
| seed M=134705 | 4:367 -> 4/8; 9:4 -> 13; 358:4 -> 14566; 363:363 -> 15401/15867 |

Exact MIS (`exact_small_allowed_results.json`) for **all small-fibre cosets**:
- w02: fibre8 allowed16 -> α=8 (net 0, 290 cosets); allowed8 -> α=8 (26+19=45 cosets); fibre19 allowed28 -> α=19 (3); fibre26 allowed43 -> α=26 (5). **All 343 small-fibre cosets exactly net 0.**
- seed: fibre4 allowed8 -> α=4 (349 cosets); allowed4 -> α=4 (18); fibre9 allowed13 -> α=9 (4). **All 371 small-fibre cosets exactly net 0.**
- `coset_lns.py --mode single --small-max 30/10`: 343 w02 trials + 371 seed trials, all heuristic best net 0 (consistent).

Large-fibre allowed sets: **7 distinct exact allowed-set classes for w02, 3 for seed** (`allowed_classes_large.json`). For each class one representative was searched with `giant_cavity_ils.py`, starting from the original fibre (an independent set of the allowed set):
- 5000 iterations for all 7 w02 classes and all 3 seed classes: best = fibre size in every class, net 0 (`giantcav_*.json`).
- Longer mixed plateau/force-add runs: w02 c45 (fibre359, allowed14981) 20000 iters tmax3 + 20000 iters tmax3 with random-drop prob 0.4; w02 c260 (fibre359, allowed14636) 15000 iters; seed c53 (fibre363, allowed15867) 20000 iters tmax3 + 20000 iters random-drop 0.4: **best remained exactly the fibre size (net 0) in all** (`giantcav2_*.json`, `giantcav3_*.json`). This is a heuristic non-improvement result; exact α(A_x) for large allowed sets is not certified.

### 2d. Multi-coset trades and fibre-subset drops (`coset_lns.py`)
- Small-fibre pairs (fibre≤30 w02 / ≤10 seed), 600 sampled each, and triples 300 sampled each (exact MIS via MILP for candidate m≤80; seed pairs exact branch-and-bound):
  - seed pairs: 600/600 net 0 (exact).
  - seed triples: 300/300 net 0 (exact MILP, `coset_lns_seed_triples_exact.json`).
  - w02 pairs: exact MILP all 600/600 net 0 (`coset_lns_w02_pairs_exact.json`, methods all milp_exact_small).
  - w02 triples: exact MILP all 300/300 net 0 (`coset_lns_w02_triples_exact.json`, methods all milp_exact_small).
  - seed triples: exact MILP all 300/300 net 0 (`coset_lns_seed_triples_exact.json`).
  Candidate addable sets were small (max 70–75 w02, 24–32 seed). Note: for candidate graphs, the removed points themselves form an independent subset, so true net is always ≥0; negative values in heuristic-only runs are under-fills by the heuristic, not real losses. All exact pair/triple results are net 0.
- Fibre-subset drops (`--mode fibre-subset`, 80 random trials on w02, drop 10/25/50% of a random used fibre): best net 0; 52/80 exact small-MILP and 28 heuristic, 53/80 returned net 0 and the rest were heuristic under-fills (no positive net found) (`coset_lns_w02_fibresubset.json`).

## 3. Round-2 sibling witness audit ledger (`audit_round2.py`)

`audit_round2.py` scans all `runs/round2/pod3_d10_push/agents/*` dirs, dedupes by canonical point set, and for every new `discrete_z7` witness runs:
1. our own exact `coset_bitset_checker.py` (for d=10), and
2. the pinned campaign verifier `checks/verify_lower_and_quantum.py` (fresh report under `sibling_reports/audit_<canon>.json`).

Ledger: `audit_ledger.json` (atomic updates), log `audit_round2_log.txt`, reports `sibling_reports/audit_*.json`. The watcher completed 43 scans (last 11:58:34) and exited cleanly after the stop file; the ledger is final for the files present at wrap-up.

**At time of writing: 12 unique canonical witnesses verified, all accepted/verified by the pinned verifier, 0 rejected:**

| canon | d | M | source agents | pinned | own d10 checker |
|---|---:|---:|---|---|---|
| 318c7094d13d | 5 | 367 | w12, w14 | verified | — (d=5) |
| ee0aefe4ec941f98 | 5 | 367 | w13 (alternate t15) | verified | — (d=5) |
| 51bf98d370e6 | 10 | 134753 | w03 | verified | independent=true, bad_fibers=0 |
| 6d3baddeacdd | 6 | 1120 | w17, w22 | verified | — (d=6) |
| 9ba689a4b233 | 10 | 134753 | w10, w16, w17, w18, w19 | verified | independent=true, bad_fibers=0 |
| f31a3f2a3f8b | 10 | 134705 | w17 | verified | independent=true, bad_fibers=0 |
| 1198442946d9 | 10 | 121430 | w20 | verified | independent=true, bad_fibers=0 |
| 33961658f9f7 | 10 | 121638 | w20 | verified | independent=true, bad_fibers=0 |
| 725425e4bbd5 | 10 | 121106 | w20 | verified | independent=true, bad_fibers=0 |
| 77c0f2f6cb39 | 10 | 118956 | w20 | verified | independent=true, bad_fibers=0 |
| 3df67478fabb | 10 | 116680 | w20 | verified | independent=true, bad_fibers=0 |
| cd326a279e5a | 10 | 117744 | w20 | verified | independent=true, bad_fibers=0 |

- **`URGENT_NEW_RECORD.json` absent: no round-2 sibling witness with accepted M > 134753 appeared.**
- No invalid/rejected round-2 sibling witness appeared in the ledger as of writing.
- Note: two distinct canonical d10 M=134753 point sets were verified (w03 input variant and the w10/w16/w17/w18/w19 variant; w02 round-1 witness is equivalent to the latter). Both are below threshold 135093.

## 4. Honest conclusion / bounds

- **Best verified d10 remains M=134753** (canonical-PS Gao product, sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`). Target 135093 = +340; not reached.
- No improved full Z7^10 witness was produced by our ILS / LNS / giant-cavity MIS search, and no round-2 sibling candidate >134753 has been seen in the audit ledger.
- Exact local-optimality established: all 343+371 small-fibre single-coset replacements have exact net 0; all sampled pair/triple small-coset trades that finished exact MIS have net 0; w02/singles/heuristic and giant-cavity heuristic runs found net 0. **Not established:** global upper bound, exact α for large allowed sets (heuristic best only), or impossibility of multi-coset/global rearrangements.

## 5. Exact commands

```bash
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
CAMP=/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough
AG=$CAMP/runs/round2/pod3_d10_push/agents/qd-p3-w11
cd "$AG"
W02=$CAMP/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json

# caches (regenerate if deleted)
$PY -B -W error build_f_cache.py --witness "$W02" --name w02_M134753
$PY -B -W error build_cache.py

# exact checks / scan
$PY -B -W error coset_bitset_checker.py --witness "$W02" --json-out sibling_reports/coset_bitset_w02_r2.json
$PY -B -W error maximality_audit.py --witness "$W02" --tag w02_M134753 --json-out maximality_audit_w02.json
$PY -B -W error allowed_scan.py --f-file cache/f_w02_M134753_int16.npy --keys-file cache/w02_M134753_keys.npy --tag w02 --out allowed_scan_w02.json
$PY -B -W error exact_small_allowed.py

# ILS chains from w02 and seed (params in section 2 tables)
$PY -B -W error ils_search2.py --f-file cache/f_w02_M134753_int16.npy --keys-file cache/w02_M134753_keys.npy --start-M 134753 --tag w02 --chain 5 --iterations 500 --seed 5505 --kmin 1 --kmax 8 --bias 0.8 --bias-fiber-max 30 --exclude-removed-prob 0.6 --accept-worse-prob 0.03 --checkpoint-every 25
$PY -B -W error ils_search2.py --f-file _cache/f_base_int16.npy --keys-file _cache/seed_keys.npy --start-M 134705 --tag seed --chain 1 --iterations 400 --seed 8801 --kmin 1 --kmax 20 --bias 0.7 --bias-fiber-max 10 --exclude-removed-prob 0.5 --accept-worse-prob 0.03 --checkpoint-every 20

# coset / giant-cavity LNS
$PY -B -W error coset_lns.py --f-file cache/f_w02_M134753_int16.npy --keys-file cache/w02_M134753_keys.npy --tag w02 --mode single --small-max 30 --passes 40 --plateau-iters 20 --out coset_lns_w02_small.json
$PY -B -W error giant_cavity_ils.py --f-file cache/f_w02_M134753_int16.npy --keys-file cache/w02_M134753_keys.npy --coset 45 --tag w02 --iterations 20000 --tmax 3 --accept-worse-prob 0.05 --random-drop-prob 0.4 --seed 1777 --out giantcav3_w02_c45.json
$PY -B -W error coset_lns.py --f-file cache/f_w02_M134753_int16.npy --keys-file cache/w02_M134753_keys.npy --tag w02 --mode pairs --sample-pairs 600 --small-max 30 --out coset_lns_w02_pairs_exact.json

# audit ledger (one pass or background watcher)
$PY -B -W error audit_round2.py
$PY -B -W error audit_round2.py --loop --poll 20
```

## 6. Artifacts (selection)

- Checkers/models: `fast_checker.py`, `coset_bitset_checker.py`, `maximality_audit.py`, `block_model.py`, `build_cache.py`, `build_f_cache.py`.
- Search: `ils_search2.py`, `allowed_scan.py`, `exact_small_allowed.py`, `giant_cavity_ils.py`, `coset_lns.py`.
- Audit: `audit_round2.py`, `audit_ledger.json`, `audit_round2_log.txt`, `sibling_reports/audit_*.json`.
- Captured outputs: `cache/w02_M134753_meta.json`, `allowed_scan_w02.json`, `allowed_scan_seed.json`, `allowed_classes_large.json`, `exact_small_allowed_results.json`, `giantcav_*.json`, `giantcav2_*.json`, `giantcav3_*.json`, `ils2_*_summary.json`, `coset_lns_*.json`, `*_stdout.txt`/`*_stderr.txt`.
- No new witness materialized (searches found no improvement; `candidates/` empty).

Hygiene: the large regenerable caches (`cache/` = w02 f/keys ~565 MB, `_cache/` = seed f/keys ~565 MB) were deleted at wrap-up; regenerate with the two `build_*cache.py` commands in section 5. No `__pycache__`/`.pyc`/compiled binaries remain. SHA-256 manifest: `MANIFEST.sha256`.
