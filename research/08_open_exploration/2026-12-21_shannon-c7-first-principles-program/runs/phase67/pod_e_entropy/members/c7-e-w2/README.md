# c7-e-w2 -- Phase 67: deep multi-start n18 rank-6 search; new n18 R_phi record .8399756190046381 via lifted w1 n15 record

**Member:** `c7-pod-e/p67-w2` (Pod E). **Write scope:** only this member directory. **Status:** FINAL snapshot (deep 8-worker run was stopped early on parent instruction `STOP SEARCH NOW`; partial checkpoints saved).

## Headline

- **New n18 R_phi record (observed, independently validated):** `R_phi = 0.8399756190046381` (70-digit Decimal `0.839975619004636643425494162141596622596040592326133229646757603641293`), **D = 1689**, rank **6**, pivots **[0,1,2,5,9,15]**, hitting **bad 0 / 117648** nonzero codewords (independent brute lib66).
- Beats the pinned Phase66 n18 record `.854436835857356` (D1617) by **.0144612168527179** (~1.69%).
- Improvement source: **lifting peer w1's new n15 rank-5 record** (`R_phi = 0.6874849560509868`, D=563, order `[0,1,3,2,4,7,10,6,11,14,8,12,9,13,5]`, from `../c7-e-w1/outputs/02_checkpoint.json`) via `K18 = block_diag(K15[:,order], (1,2,3))`. Our order hillclimb on n18 found no further gain (`order_gain=0`); direct n18 workers did **not** find anything below the lifted record before the stop.
- Exact n18 RREF rows (also in `outputs/best_known.json`):
`[1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0, 0, 0, 0]`
`[0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3, 0, 0, 0]`
`[0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0, 0, 0, 0]`
`[0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0, 0, 0, 0]`
`[0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3, 0, 0, 0]`
`[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3]`
- Other metrics: R2 `0.5062866591520687`, R_J `0.3892150526634497`, R_full `-0.19372376396909718`, Z `5.836946568352741`, E_a `5.992889329447282`, target `3.528988426579691`, C_full `0.035605161609234846`.

## Baseline verification (`outputs/01_baseline.json`)

Pinned n18 baseline = K15new rows + `[0^15 | 1,2,3]`: rank 6, pivots [0,1,2,4,5,15], hitting bad **0/117648**, D **1617**, R_phi fast `.8544368358573338`, independent Phase66 lib66 `.8544368358573489` (diff -1.5e-14), R2 `.5104226738473856`, R_J `.3994639053409945`, R_full `-.10642867614778861`, E_a 5.79095590796649, target 3.4100773858161406, Z 5.83694656835274. D set and weights exactly equal to independent lib66 signed MITM. Vectorized phi7 equals scalar phi_exact on 807-point grid (max diff 0.0); baseline min per-node C 0.38524 (>1/3).

## Evaluator (`scripts/n18_lib.py`, `scripts/n15_fast.py`)

- Exact `D(K) = {d in {-1,0,1}^18 : d K^T = 0 mod 7}` by vectorized 9+9 signed MITM (3^9 each side), then vectorized exact prefix-trie stats (sorted full-key runs) with exact two-valued `phi` (supports m<=7; fast m<=3 path only for C>=1/3, full loop for C<1/3).
- Hitting by staged brute expansion over all 7^6-1=117648 nonzero coefficient rows (float32 BLAS, exact integers); baseline timing ~14.8 ms per full candidate (hitting 5.5ms, D 6.6ms, stats 2.7ms in benchmark); n15_fast eval ~4.5ms, n15 hitting ~0.6ms.
- `n15_fast.py` implements the 7+8 signed MITM n15 evaluator (reuse of the Phase65 w1 approach, vectorized); any n15 factor better than .687484956 is lifted to n18 and recorded by worker role 5.

## Search (`scripts/03_search_n18.py`)

8 parallel workers (spawn, thread env pinned to 1), checkpointing `outputs/w<r>_state.json` and logs `outputs/w<r>.log`:
0 anneal low-T around best; 1 anneal mid/high-T; 2 multi-seed anneal (baseline, n18old D153+K6, n9+n9, n12+L+L, K6^3, archive); 3 archive/crossover evolution; 4 fibration SA over all hitting extensions `[U0|A;0|L]` (A-space, hitting structural, skips hitting check); 5 independent n15 rank-5 factor SA with every new factor best lifted to n18; 6 random-subspace penalty annealing on bad-count + hitting SA; 7 lifter/polish worker monitoring w1 outputs, lifting new n15 bests, order hillclimb and deterministic single/shear/swap polish.

Moves: single/double/triple/multi entry edits, column shears, multi-shears, column swaps/permutations, sparse row adds, row replacements, row crossover + re-RREF, mutation; hitting repair by annealed single-entry bad-count hillclimb; archive diversity cap 3 per (D, round R_phi,10); peer state import every other chain.

**Actual run counts:** the deep run was started with a 110 s budget and stopped early per parent instruction; partial checkpoint totals: {"proposals": 1713, "valid_evals": 753, "valid_unique": 753, "repairs_attempted": 165, "repairs_ok": 4, "chains": 2, "improvements": 1, "random_trials": 2, "random_hits": null}. Role 4 fibration confirmed the lift as its zero-A seed (`0.839975619005`, D1689); role 5 lifted w1 best at init; no worker improved below `0.8399756190046381`.
Ad-hoc deterministic probes (terminal output, not persisted as a separate JSON): on the old baseline, all 648 single-entry edits gave 382 hitting-feasible, 0 below baseline; on the lifted record, all 648 single-entry edits (346 feasible), all 153 swaps, and all 1836 single-column shears (1128 hitting-feasible) gave 0 below the record; single-A perturbations of the lifted record gave 0 below.

## Independent validation (`outputs/04_validation.json`, `scripts/04_validate_best.py`)

- RREF canonical: yes; rank 6; pivots [0,1,2,5,9,15].
- Independent lib66 brute hitting over all 117648 nonzero codewords: **bad 0**.
- Independent lib66 signed MITM D (split 9+9) vs our vectorized D: sets exactly equal, sizes 1689 = 1689, weights equal.
- Independent lib66 scalar sequential trie: R_phi `.8399756190046497` (diff vs fast -1.15e-14), R2 matches fast exactly, R_J diff +4.5e-14.
- 70-digit Decimal trie: R_phi `0.839975619004636643425494162141596622596040592326133229646757603641293`; Decimal minus fast = -1.44e-15.
- Lift audit: `rref(block_diag(K15[:,order],(1,2,3)))` equals our `best_known` rows exactly. Factor audit: K15 ordered rows rank 5, hitting bad 0/16806, D=563 (brute), factor R_phi .6874849560509877 (w1 stores .6874849560509868); factor is a genuine improvement below .7019461729036909.
- Peer w1 exact factor rows copied for audit (RREF key at w1 checkpoint, order applied):
`[1, 0, 3, 0, 4, 0, 1, 0, 2, 1, 0, 0, 0, 0, 0]`
`[0, 1, 2, 0, 0, 0, 3, 0, 0, 1, 0, 0, 0, 0, 6]`
`[0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 2, 0, 5, 3, 0]`
`[0, 0, 0, 0, 0, 1, 0, 0, 0, 4, 0, 0, 0, 0, 5]`
`[0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 5, 3, 0, 0]`
- order: `[0, 1, 3, 2, 4, 7, 10, 6, 11, 14, 8, 12, 9, 13, 5]`.

## Honest limits

Stochastic/partial n18 search (workers stopped early); no global optimality claim for R_phi or rank. The new n18 best is a lift of peer w1's n15 record, not found independently by our n18 workers. R_phi remains positive (no <=0 candidate). No all-n proof / no unconditional Theta(C7) claim; corridor unchanged. No files written outside this member directory.

## Reproduce

```
cd <this dir>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_baseline.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_lift_peers.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_search_n18.py --seconds 110
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_validate_best.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_finalize.py
```
