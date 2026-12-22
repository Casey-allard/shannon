# c7-e-w2 — Phase 69: deep n18 rank-6 search, new record `R_phi = 0.8201487036600299`

**Member:** `c7-pod-e/p69-w2` (Pod E). **Status:** FINAL snapshot, stopped/finalized on parent order; no further chains. **Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline

- **New n18 `R_phi` record:** `0.8201487036600299` (state-reported `0.820148703660029`), **D = 2069**, rank **6**, pivots **[0,1,2,3,5,9]**, hitting **bad = 0 / 117648** nonzero codewords, canonical RREF.
- Strictly below the pinned Phase67 final n18 baseline `.8399756190046381` by **`.01982691534460823`** (**2.3604156%**).
- `R_phi` remains **positive** (`> 0`); **no `R_phi <= 0` candidate** was found.
- 70-digit Decimal `R_phi`: `0.820148703660028165857767889573380878146407734779547047446448609530295`.
- Exact best RREF rows (`outputs/best_known.json`):
```
[1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0]
[0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0]
[0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0]
[0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5]
[0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0]
```
- Other exact metrics (fast evaluator): `R2 = 0.5210083565049737`, `R_J = 0.3715502260715797`, `R_full = -0.3661345472349429`, `Z = 5.836946568352741`, `E_a = 6.359843424194515`, `target = 3.7450739710074648`, `C_full = 0.03408358381113028`.
- `R2` remains positive but is larger than the old baseline `.5062866591520687`; `R_J` is lower than baseline `.3892150526634497`; `R_full` is more negative than baseline `-.1937237639690972`. `R_phi` was the optimized objective.

## Baseline confirmation (`outputs/01_baseline.json`, `outputs/01_baseline.log`)

The pinned n18 D1689 record was confirmed with two evaluators before search:

| check | fast `n18_lib` | independent `lib66` |
|---|---:|---:|
| rank | 6 | 6 |
| pivots | `[0,1,2,5,9,15]` | `[0,1,2,5,9,15]` |
| hitting | bad 0 / 117648 | bad 0 / 117648 |
| `D` | 1689 | 1689 (set and weights exactly equal) |
| `R_phi` | `0.8399756190046381` | `0.8399756190046497` |
| `R2` | `0.5062866591520687` | matches |

`fast - lib66 R_phi = -1.1546319456101628e-14`; RREF canonical rows and D multiset/weights agree exactly.

## Search design

- **Direct multi-start SA/evolution (`03_search_n18.py`, roles 0–3):**
  - w0 low-temperature anneal around best; w1 mid/high-temperature wide anneal; w2 mixed-seed anneal; w3 archive/evolution anneal.
  - Moves: single/double/triple/multi RREF entry edits, row sparse adds, row replacement, crossover + re-RREF, single/multi column shears, column swaps and permutations; hitting repair by annealed single-entry bad-count hillclimb.
  - Seeds: pinned n18 record plus diverse valid older/product seeds; archive diversity capped; peer-state imports every other chain; checkpoints every 12 s and on improvements.
- **Dedicated coordinate-order SA (`04_order_sa.py`, role 8):**
  - Builds exact signed kernel `D` once per base subspace; column permutations leave D multiset/rank/hitting invariant and change only order.
  - Uses a fast exact `R_phi`-only prefix-trie evaluator (self-test max abs diff vs full trie: `8.88e-16`).
  - Moves: swaps, double swaps, 3–6 shuffles, insertions, reversals, block moves, 6–12 scrambles, full permutations; 500–1600 iterations per chain, multi-start temperatures, archive bases, peer improvements, convergence tracking.
- **Peer n15 factor lifter (`05_lift_peer_n15.py`, role 9):**
  - Read-only monitor of `../c7-e-w1/outputs`; lifts any new rank-5 n15 factor via `block_diag(K15[:,order], line(1,2,3))` and exact-evaluates n18.
  - 623 unique peer candidates were lifted and all 623 lifts passed hitting; none improved on the final record (no `LIFT IMPROVED` line).
- **Deterministic polish (`02_deterministic_polish.py`):** prepared (exhaustive 648 single-entry edits, 1836 single-column shears, 153 swaps, 306 insertions, 153 reversals) but **not run** after the parent's STOP/FINALIZE order.

### Final exact counts (aggregated from worker states)

- **Wall:** direct workers completed 360 s budgets (w0 359.57 s, w1 359.65 s, w2 359.37 s, w3 359.44 s); w8 order 359.51 s checkpoint; w9 lifter 328.87 s checkpoint; total **2126.41 worker-seconds**.
- **Direct roles:** proposals **41112**, exact valid evaluations **12664**, valid unique **12664**, chains **107** (25+25+26+31), improvements found directly **3** (w0 1, w3 2), repairs attempted **2324**, repairs succeeded **94**, repair steps **21162**, rank failures **129**, hitting failures **28050**.
  - Feasible evaluated moves: single 3541, double 1423, triple 499, multi 410, shear 3197, multi-shear 488, row-sparse-add 727, crossover 361.
- **Order SA:** exact order/trie evaluations **26498**, chains **30**, accepted moves **6509** (chain accepted 6296), improvements **5**.
- **Lifter:** polls **198**, peer candidates seen **623**, lifts attempted **623**, valid lifts **623**, improvements **0**.
- **Total recorded improvements vs baseline:** **8** (3 direct + 5 order).

### Improvement milestones (from logs; wall times are worker-local)

| wall s | worker | source | `R_phi` | D |
|---:|---|---|---:|---:|
| 0 | baseline | pinned Phase67 n18 | `0.8399756190046381` | 1689 |
| 44.3 | w8 order | chain 6 | `0.835256882426` | 2099 |
| 53.7 | w8 order | chain 7 | `0.832375946687` | 2099 |
| 54.9 | w0 direct | chain 4, single edit | `0.8267750061929218` | 2101 |
| 90.6 | w8 order | chain 9 | `0.8264314925980574` | 2101 |
| 129.2 | w3 direct | chain 11, single edit | `0.823466395243` | 2069 |
| 154.2 | w3 direct | chain 13, crossover | `0.822680755808` | 2091 |
| 156.0 | w8 order | chain 14, reordering D2069 | `0.820161275867` | 2069 |
| 239.2 | w8 order | chain 21, final reordering | **`0.8201487036600299`** | **2069** |

The D2069 subspace that produced the final record was first found by w3 direct search; the final value is its best coordinate ordering found by w8 order SA. The parent's message cites the earlier w9 checkpoint `.8201612758671692`; the persisted later w8 chain-21 state and `best_known.json` supersede it by `.000012572207` at the same D2069. No lifter improvement occurred.

## Independent validation (`outputs/06_validation.json`, log)

All checks passed (`VALIDATION OK`):

- **Rank:** 6 in fast evaluator and independent `lib66`; RREF equals canonical rows in both.
- **Hitting:** bad **0 / 117648** independently in (i) `lib66.hitting_bad_brute` vectorized base-7 enumeration and (ii) a third pure-Python scalar enumeration over all nonzero coefficient rows.
- **D:** fast vectorized signed MITM vs independent `lib66` split 9+9 signed MITM: sizes `2069 = 2069`, **sets and weights exactly equal**.
- **Stats:** fast vs independent scalar sequential trie:
  - `R_phi`: `0.8201487036600299` vs `0.8201487036600299` (diff `0.0`)
  - `R2`: `0.5210083565049737` vs `0.5210083565049746` (diff `-8.88e-16`)
  - `R_J` diff `2.21e-13`, `R_full` diff `4.44e-16`, `E_a`/`target`/`Z` exact equal.
- **70-digit Decimal sequential trie:** `R_phi = 0.820148703660028165857767889573380878146407734779547047446448609530295`; Decimal minus fast = `-1.776e-15`.
- Validation timings: independent pass 0.701 s; Decimal70 6.978 s.

## Artifacts

- `submission.json` — concise machine-readable final submission.
- `outputs/01_baseline.json`, `outputs/01_baseline.log` — pinned baseline confirmation.
- `outputs/best_known.json` — final best record (K rows + exact metrics).
- `outputs/final_summary.json` — aggregated final summary, role counts, improvement log lines, validation summary.
- `outputs/06_validation.json`, `outputs/06_validation.log` — full independent validation.
- `outputs/w0_state.json`…`w3_state.json`, `w8_state.json`, `w9_state.json` and logs — checkpoints/archives/activity.
- `scripts/n18_lib.py`, `scripts/n15_fast.py` — reused verified evaluators (copied from Phase67 w2).
- `scripts/01_verify_baseline.py`, `scripts/03_search_n18.py`, `scripts/04_order_sa.py`, `scripts/05_lift_peer_n15.py`, `scripts/06_validate_candidate.py`, `scripts/07_finalize.py`; `scripts/02_deterministic_polish.py` prepared but unrun.

## Reproduce

From this member directory with the pinned Python:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_verify_baseline.py
# Direct search (roles 0-3) and order SA (role 8) were run in parallel for 360/365 s;
# the run was then stopped/finalized on parent order.
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_search_n18.py --seconds 360 --roles 0,1,2,3 --tag phase69_deep
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_order_sa.py --seconds 365 --seed 2026126988
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_lift_peer_n15.py --seconds 365
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/07_finalize.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/06_validate_candidate.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/07_finalize.py
```

## Honest limits

This is a stochastic finite-n18 search plus local coordinate-order optimization; there is no global optimality proof for n18, no proof of `R_phi <= 0`, and no all-n asymptotic claim. Both direct and order search were stopped/finalized at the parent's order; the best persisted state was validated exactly. The corridor is unchanged and no unconditional Theta(C7) claim is made. No files were written outside this member directory.
