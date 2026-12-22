# c7-e-w2 — Phase 60: independent stochastic/evolutionary general n12 search — no improvement over D141 `.569253308209`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-239`) |
| Target | substantial stochastic/evolutionary global search over general rank4 hitting `K≤F7^12` (RREF/SA/tabu/column mutations/order swaps/crossover); exact Rphi evaluator, hitting/D validation; seek below `.569253308209` or ≤0 |
| Status | **search complete, no improvement** — **2,206 unique valid hitting subspaces evaluated**, 4,647 attempts, 2,203 hitting-feasible candidates (incl cached), **38 restarts**, 99.03 s. Best Rphi remains **`.5692533082091193`** at D141 seed (D141, R2 `.3415892356811647`, R_J `.2683432305131297`, R_full `−.04730184933927273`). No Rphi≤0; no below record; best R2 remains known D171 witness `−.091654324888` (not new). |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_evo_search.py`, `outputs/01_evo_search.json`, `outputs/progress.log` |

---

## 0. Evaluator / search setup

- Exact n12 rank4 D-trie evaluator: cube12 `3^12=531,441` filter, exact
  D weights, prefix DP for R2/Rphi/RJ/Rfull; vectorized hitting over all
  2,400 nonzero codewords of K; RREF canonicalization.
- Seeds: D141 best-order record (Rphi `.5692533082091193`, R2 `.341589235681`),
  D149 witness B (`.658238108061`, R2 `−.012314902275`), D171 witness A
  (`.631184166760`, R2 `−.091654324888`).
- Search moves:
  - coordinate swaps (hitting invariant; order changes Rphi);
  - single free-entry RREF edits ±1/±2/±3 (hitting tested);
  - multi-entry free edits 2–4;
  - generator row replacement;
  - coordinate column shear `c_i←c_i+λc_j` then RREF;
  - stochastic SA acceptance, 38 restarts, 120 steps/restart;
  - evolutionary crossover (free-entry/row mixes + mutation), 15 generations.
- Budget: 2,200 unique eval target; SA reached 2,200; crossover added 6
  more valid unique; total **2,206 unique evaluations**, **4,647 attempts**,
  **2,203 hitting-feasible** (attempt/hit cache counts), **99.03 s**.

## 1. Results

- **Best Rphi unchanged:** `.5692533082091193` at D141 seed, D=141,
  R2 `.3415892356811647`, R_J `.2683432305131297`, R_full
  `−.04730184933927273`; canonical RREF rows:
  ```
  [1,0,0,3,1,0,0,1,3,0,5,3]
  [0,1,0,5,4,0,0,6,1,1,6,0]
  [0,0,1,1,5,0,2,4,1,3,4,6]
  [0,0,0,0,0,1,0,0,3,0,0,2]
  ```
  (same subspace/order as D141 record; D=141).
- **No value below `.5692533082091198`; no Rphi≤0**; below_record false,
  any_Rphi_le_0 false.
- **Best R2 among evaluated remains `.−09165432488816005`** at D171
  witness A (Rphi `.631184166760447`), already-known negative-R2 state,
  not a new point. R2 positivity was already refuted n12; no new lower R2.
- Top-20 archive (rows, Rphi, R2, D) stored in `outputs/01_evo_search.json`;
  all values non-improving; no new best rows needed.
- Progress milestones: eval100/4.05s, 500/22.83s, 1000/44.08s,
  1500/62.13s, 2000/90.98s, 2200/98.64s, final2206/99.03s; visible log
  `outputs/progress.log`.

## 2. Coverage / limits

- 2,206 unique n12 rank4 hitting subspaces/orders evaluated across SA,
  restarts and crossover; 4,647 move attempts; not exhaustive over the
  enormous Grassmannian; stochastic search cannot prove global minimality.
- Hitting validated vectorized over all2,400 nonzero codewords for every
  evaluated candidate; D exact from cube12; seed D141/D149/D171 values
  match prior records.
- No improvement below `.569253308209`; no Rphi≤0; no exact algebraic
  certificate; no all-n proof; no unconditional Theta claim; EOH out of
  scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase60/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_evo_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_evo_search.py` | exact n12 evaluator/validator; seeds; SA/restarts/evolutionary crossover; 2,206 unique evaluations; archive/best rows |
| `outputs/01_evo_search.json` | budget/counts/timing; best Rphi/R2 rows; top20 archive; below_record/any_Rphi_le_0 flags |
| `outputs/progress.log` | visible milestone/count log through completion |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- **No new Rphi best:** best `.5692533082091193` at D141 seed (D141,R2
  `.341589235681`); 2,206 unique valid evaluations/4,647 attempts/38
  restarts/99.03s; no below-record, no Rphi≤0, no new lower R2 (D171
  `−.091654` remains best R2, known).
- Search stochastic and nonexhaustive; no exact certificate; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.
