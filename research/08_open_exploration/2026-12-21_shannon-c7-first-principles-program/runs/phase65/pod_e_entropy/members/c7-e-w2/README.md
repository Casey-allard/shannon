# c7-e-w2 — Phase 65: independent exact n15 evaluator and order/local stochastic search

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, parent `c7-pod-e`) |
| Status | **FINAL SNAPSHOT — NO NEW BEST**; baseline `K15_0` independently verified; finalized on parent request |
| Best R_phi | **.7115789432432673** at baseline `K15_0` (matches Phase63 record `.7115789432432664–.7115789432432695` to ≤1.1e-15) |
| New best? | **None**; no candidate below `.711578943243`, none ≤0 |
| Search budget | >15,000 exact/vectorized evaluations: **14,582 unique coordinate orders** (12 restarts SA + exhaustive polish), **450 raw single-entry edits**, **72 triangular 12+3 single-entry shears**, **9 direct-sum seeds**; ~65 s local/order search, stopped at parent `FINALIZE NOW` |

## 1. Independent exact evaluator and baseline verification

Newly implemented from scratch in this member directory (no prior phase code imported): exact `phi(C)` two-valued extremizer, RREF/rank over F7, MITM 7+8 signed-kernel extraction of `D(K)`, exact prefix-trie sequential statistics, and precomputed projective bit masks for fast exact hitting checks (used only for search screening; final candidates use full 16,806-codeword check).

Baseline `K15_0` = newest n12 D153 rows padded with three zeros, plus fifth row `(0^12 | 1,2,3)`:

```
[[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],
 [0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```

| Quantity | Independently computed |
| :--- | ---: |
| rank / pivots | 5 / `[0,1,2,3,12]` |
| hitting bad | **0 / 16806** nonzero codewords |
| D size | **459** |
| Z | 4.349988393135242 |
| E_a | 4.793284846562089 |
| target | 2.8225862049045243 |
| C_full | 0.06332768170534317 |
| R2 | **.41531757806761904** |
| R_phi | **.7115789432432673** |
| R_J | .3330457785412726 |
| R_full | −.06315346920155074 |
| H−L | 1.4701731768522621 |

Independent full signed-cube check: streaming all `3^15 = 14,348,907` vectors through the kernel condition reproduced exactly the same 459 MITM offsets (PASS). Details: `outputs/01_verify_baseline.json`.

## 2. Completed searches (all returned baseline/no improvement)

- **Coordinate-order search:** vectorized exact prefix-trie `R_phi`; 12 simulated-annealing restarts with swap/insertion/reversal moves, reheating, plus exhaustive 105-swap and 210-insertion polish. **14,582 unique orders**, 55.15 s; best = identity order at baseline; 0 improving moves.
- **All raw single-entry edits:** all `5×15×6 = 450` alternate entries; 0 rank failures, 180 hitting failures, 270 hitting-feasible, 0 improving; best numerically tied baseline (`.7115789432432758`, within 1e-14; equivalent column sign/scale) — 6.32 s.
- **All triangular 12+3 single-entry shears:** 72/72 hitting rank5 by construction, 0 improving — 1.30 s.
- **Direct-sum seed comparison:** `12+3` baseline best; `9+6` .7265301954905, `6+6+3` .7461854716364, `9+3+3` .7346641170564, `6+3+3+3` .7543193932023; all hitting rank5.
- **Partial short-component enumeration** (stopped on FINALIZE NOW, not used for improvement): rank-1 hitting lines n3=8 (min R_phi .1524906629536505), n4=128, n5=1360; n6 count 12160 seen but R_phi not evaluated.

Counts, exact values, and caveats: `outputs/02_search_snapshot.json`.

## 3. Files / reproduction

| File | Content |
| :--- | :--- |
| `scripts/entropy_eval.py` | independent exact n≤15 evaluator (phi, rank/RREF, hitting, MITM D, prefix trie) |
| `scripts/fast_eval.py` | vectorized prefix-trie order evaluator (used for order SA) |
| `scripts/fast_hit.py` | projective bitmask hitting checker (validated against full check) |
| `scripts/01_verify_baseline.py` | baseline verification (`--fullcube` runs the 3^15 D check) |
| `scripts/03_components.py` | partial short-component enumeration script (not completed) |
| `outputs/01_verify_baseline.json` | exact baseline metrics/levels |
| `outputs/02_search_snapshot.json` | search counts, seeds, partial component counts |

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase65/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_baseline.py --fullcube
```

## 4. Honest limits

Stochastic/local search only; no global proof or exact rational certificate. Search was cut short by parent `FINALIZE NOW`; no claim of coverage beyond the counts above. No new best, no `R_phi ≤ 0`, corridor unchanged, no unconditional Theta claim.
