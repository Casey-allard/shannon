# qd-p3-w02 — Round 2: alternate d=5 codes, generalized Gao profiles and auxiliary-X search at d=10

**Agent:** `qd-p3-w02` (Pod 3, seat `d10`). **Write scope:** this Round-2 directory only
(round 1 is read-only). Environment for every run:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No agents spawned, no git, no installs, no protected paths modified.

## Honest bottom line

- **No new d=10 witness and no baseline beat in Round 2.** The best materialized
  d=10 witness remains the Round-1 canonical-PS Gao product **M = 134,753**
  (witness `runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`,
  sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`, pinned-verified).
  Nothing in Round 2 exceeds 134,753; the d=10 threshold 135,093 is not reached.
- **134,789 = 367² + 10² is only an arithmetic ceiling** for a t=10 gadget with an
  auxiliary X of size s=367. No such X was found. The best actual auxiliary found
  for a t=10 orientation is s=363 → actual profile product
  a12 = (367-10)² + 2·10·363 = **134,709** (< 134,753).
- Best actual profile product across all valid gadgets found this round:
  **134,737** = (367-9)(367-8) + 9·367 + 364·8, i.e. t=9,s=364 gadget paired
  with the canonical t=8,s=367 gadget (equivalently t=10,s=363 paired with
  canonical also gives 134,737). This is **profile arithmetic only** —
  no new witness was materialized or verified this round.
- **New exact structural result:** the alternate d=5 code with hash
  `09358577…` (round-1 `prior_codes_census.json`, index 1) admits valid
  complementary-transversal gadgets with **t = 10** (32 of its orientations) and
  **t = 9** (320 orientations), exceeding the canonical code's t=8. This is the
  first alternate d5 code with a valid Gao-gadget orientation above t=8 in the
  21-code family.

## Exact commands / captured outputs

Run from this directory (`R2=.../runs/round2/pod3_d10_push/agents/qd-p3-w02`):

```bash
PY=/opt/homebrew/opt/python@3.15/bin/python3
CUDA_VISIBLE_DEVICES="" $PY -B -W error r2_s01_alt_gadgets.py   2>&1 | tee out/r2_s01_stdout.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error r2_s02_aux_search.py    2>&1 | tee out/r2_s02_stdout.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error r2_s03_aux_ils.py 90 1  2>&1 | tee out/r2_s03_orient1_stdout.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error r2_s04_bigint_ils.py 45 1 1 2>&1 | tee out/r2_s04_orient1_seed1_stdout.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error r2_s05_screen_t9.py     2>&1 | tee out/r2_s05_stdout.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error r2_s06_ils_general.py 60 107 1 2>&1 | tee out/r2_s06_ori107_seed1_stdout.txt
CUDA_VISIBLE_DEVICES="" $PY -B -W error r2_s07_sa.py 60 107 1 0.35 2>&1 | tee out/r2_s07_ori107_seed1_stdout.txt
```

Inputs copied read-only: `prior_codes_census.json` (21 distinct valid d5 367-codes,
from round-1 w09), `input_w09_base_data.json` (canonical PS/BPZ gadget + X5),
`gaolib.py` (exact gadget helpers).

## 1. Alternate d=5 code family: orientation census (`r2_s01`)

All 21 distinct valid 367-codes in the round-1 census were exactly re-verified
(independence via closed-neighbourhood intersection = 1 at every codeword) and
their private-neighbour censuses recomputed. Private neighbours grouped by centre
(endpoint-disjoint selection allows at most one per centre), then **all** partial
selections × orientations exhaustively enumerated with exact independence tests
of `P^H` and `P^V`.

| code idx | hash prefix | private neighbours | centres | max valid t | #valid orientations | |Z| example |
|---:|---|---:|---:|---:|---:|---:|
| 0 | `26172bdd` | 12 | 10 | 8 | 7,922 | 917 |
| **1** | **`09358577`** | **10** | **10** | **10** | **16,806** | 1,268 |
| 2 | `35974b09` | 10 | 10 | 8 | 7,244 | 1,011 |
| 3 | `3fb6d49d` | 8 | 8 | 7 | 2,456 | 897 |
| 4 | `9b8fbefb` | 8 | 8 | 8 | 3,086 | 1,082 |
| 5 | `dab0c61c` | 8 | 8 | 7 | 2,456 | 953 |
| 6 | `efdb0aa9` (canonical PS) | 8 | 8 | 8 | 3,086 | 978 |
| 7–15 | various | 7 | 7 | 7 | 1,322 each | 842–1,002 |
| 16–19 | various | 6 | 6 | 6 | 566 each | 790–852 |
| 20 | `144e54b0` | 5 | 5 | 5 | 242 | 658 |

Code 1 valid-orientation counts by t:
`{1:20, 2:170, 3:800, 4:2280, 5:4064, 6:4560, 7:3200, 8:1360, 9:320, 10:32}`.
So t=10 is real for code 1 (32 orientations), while the canonical PS code maxes
out at t=8. Caveat: code 0 has 12 private neighbours but only 10 distinct centres
(two centres have two private neighbours each, which share the centre endpoint),
so its endpoint-disjoint maximum is 10 and its max valid orientation is 8.

## 2. t=10 auxiliary-X search (`r2_s02`, `r2_s03`, `r2_s04`)

For each of the 32 valid t=10 orientations of code 1, computed
`Z = N(P^H) ∩ N(P^V)` and searched auxiliary independent sets X disjoint from Z:

- **Translations of the 22 known 367-sets** (all 21 codes + canonical BPZ X + w07 X,
  all 16,807 translations each, exact FFT min-overlap, argmin verified by exact
  set counting): **best overlap = 6** (on 10 orientations with |Z|=1240, using
  canonical I at shift 0) → best s = 367−6 = **361**.
  Actual a12 = (367−10)² + 2·10·361 = **134,669**.
  Other candidates overlap 7 (s=360), 8 (359), 10 (357); no translation reaches
  overlap ≤5 (s≥362).
- **Bucketed plateau local search** (exact conflict counts, growth + 1-swaps) on
  orientation 1 (|Z|=1240) from canonical I\Z (s=361): reached **s=363**
  (a12 = 127449 + 20·363 = **134,709**), verified independent and allowed.
- **Big-int ILS** (1-swap, true 2-for-3 exchanges, kicks; `r2_s04`) on the same
  orientation: again **s=363** (134,709), saved with exact independence check.
- No orientation of code 1 produced s≥366/367 for t=10, so the arithmetic
  ceiling 367²+10²=134,789 was **not** attained.

## 3. t=9 / t=10 screening of code 1 (`r2_s05`)

All valid orientations with t≥8 of code 1: `{8:1360, 9:320, 10:32}`.
Screen of the 320 t=9 and 32 t=10 orientations (same 22 translation candidates):

| t | n | |Z| min/median/max | best translation overlap | best s |
|---:|---:|---|---:|---:|
| 9 | 320 | 1098 / 1118 / 1128 | **4** (canonical shift 0; 8 orientations at 1098) | 363 |
| 10 | 32 | 1240 / 1256 / 1268 | **6** | 361 |

The t=9 orientations have smaller Z (1098–1128) and start from s=363.

## 4. Auxiliary maximization on t=9 orientation 107 (`r2_s06`, `r2_s07`)

- Orientation 107 (t=9, |Z|=1098), starting from canonical I\Z (s=363):
  greedy growth closure immediately reaches **s=364**, verified exact independent
  and disjoint from Z. Saved as `out/r2_s06_ils_ori107_seed1.json`.
- Bucketed / big-int local search and simulated annealing with ruin-and-recreate
  (`r2_s07`, run from the saved s=364) did not improve beyond **s=364**.
- Actual profile sizes for orientation 107, t=9, s=364:
  symmetric pair (t=9,s=364)×(t=9,s=364): a12 = 358² + 2·9·364 = **134,716**;
  paired with canonical (t=8,s=367): a12 = 358·359 + 9·367 + 364·8 = **134,737**.
- Both are below 134,753, so no new record is claimed and no new witness was
  materialized. **Best actual profile product found in Round 2 = 134,737**
  (arithmetic only); best actual symmetric t=10 = 134,709; no candidate reached
  the required s≥366 (t=10) or s=367 (t=9).

## 5. Target arithmetic (exact)

For two verified gadgets with parameters `(t1,s1)`, `(t2,s2)` and `a=367`:
`a12 = (367−t1)(367−t2) + t1 s2 + s1 t2 = 134689 + t1 t2 − t1 d2 − t2 d1`
where `d_i = 367 − s_i`. To exceed 134,753:

- t=10 with canonical t=8,s=367: need `10·8 − 8 d1 > 64` → `d1 ≤ 1` → **s1 ≥ 366**
  (s=366 gives 134,761; s=367 gives 134,769). Found s=363 → 134,737 at best.
- t=10 with t=10: need `d1+d2 ≤ 3` (both s=367 → 134,789; 367+364 → 134,759).
  Found max s=363 → 134,709.
- t=9 with t=9: need `d1+d2 ≤ 1` (both s=367 → 134,770). Found s=364 → 134,716.
- t=9 with canonical t=8,s=367: need both d=0 (134,761) — not reached.
- A t≥11 gadget (needed for t1·t2 ≥ 404 at s=367) was **not found** in any of the
  21 codes; max valid t is 10.

## Files / hashes

- `r2_s01_alt_gadgets.py` (`6798d953…`) → `out/r2_s01_alt_gadgets.json` (`514fa643…`)
- `r2_s02_aux_search.py` (`83bb52d5…`) → `out/r2_s02_aux_search.json` (`cdf4fe43…`)
- `r2_s03_aux_ils.py` (`1fc2971e…`) → `out/r2_s03_ils_orient1.json` (`b324925f…`, s=363)
- `r2_s04_bigint_ils.py` (`1ad31bf6…`) → `out/r2_s04_bigint_orient1_seed1.json`
  (`fd1248d3…`, s=363)
- `r2_s05_screen_t9.py` (`426f8feb…`) → `out/r2_s05_screen_t9.json` (`5e3badb5…`)
- `r2_s06_ils_general.py` (`8152e715…`) → `out/r2_s06_ils_ori107_seed1.json`
  (`91696e0c…`, s=364, t=9, exact_independent=true)
- `r2_s07_sa.py` (`7921110f…`) → `out/r2_s07_sa_ori107_seed1.json`
  (`437dc66f…`, s=364)
- Captured stdout logs: `out/r2_s0*_stdout.txt`.
- No `__pycache__`, no binaries. All scripts write only inside this directory.

## Limitations

- No materialized Round-2 witness; all a12 values above 134,709 (including
  134,737 and every ceiling) are profile arithmetic, not verified points.
  134,753 (Round 1) remains the best materialized d=10 witness.
- Auxiliary-X search is bounded heuristic local search, not an optimality proof;
  it does not certify that s≥366 is impossible, only that it was not found.
- Maximality / s values are exact for the configurations saved; the code-1
  orientation enumeration is exhaustive over the 10-centre private-pair group
  selections tested (all partial selections × both orientations).
- No baseline-beating witness; d=10 threshold 135,093 remains open.
