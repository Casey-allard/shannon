# c7-e-w2 — Phase 62: longer multi-start SA/evolution/order search from D153 `.559088280290` — no improvement

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-245`) |
| Target | independent longer stochastic/evolutionary/order search from newest D153 record `.559088280290`; exact evaluator; broad neighborhoods+order multi-start; seek lower/≤0; report budget/best |
| Status | **completed, no improvement** — baseline verified exactly `Rphi=.5590882802896164`, R2 `.3340663669789663`, D153. All66 swaps no improvement; all288 edits:123 feasible/165 hitfail, best `.5590882802896151` equal baseline within1.3e−15; order SA8×140 no improvement; general SA/evolution 30 restarts/generations, **1,364 unique spaces +1,074 orders**, 3,150 attempts, 1,240 hitting-feasible, 46.85 s — no lower. `below_baseline=false`; no Rphi≤0. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_long_search.py`, `outputs/01_long_search.json`, `outputs/progress.log` |

---

## 0. Baseline verification (newest D153 record)

Rows `[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]`:
rank4, hitting bad0/2400, **D=153**, **R2 `.3340663669789663`**,
**R_phi `.5590882802896164`**, R_J `.2517945674526336`, R_full
`−.1444046802902026` — matches Phase61 synthesis record.

## 1. Exact neighborhoods

- **All66 coordinate swaps:** best Rphi equals baseline `.5590882802896164`
  (swap[2,6]); no improvement. (D153 invariant; full table in JSON.)
- **All288 single-entry edits:** rankfail0, hitfail **165**, hitting
  feasible **123**, unique **123**; best Rphi `.5590882802896151` at one
  edit, equal baseline within 1.3e−15 (float/row-equivalent subspace); no
  genuine lower value. Best edit R2? see JSON; no negative R2.
- **Order SA (8 runs×140 swap/insertion steps):** best Rphi remains
  `.5590882802896164`; no alternate order improves the record order.
- **General SA/evolution:** 30 restarts / 30 generations; moves single
  and multi free-entry edits, row replacement, column shear, coordinate
  swaps, free-entry/row crossover + mutation; exact D-trie on feasible
  candidates only.
  - Unique subspaces/order-states in cache: **1,364**; unique permutation
    orders separately: **1,074**.
  - Attempts **3,150**, hitting-feasible **1,240**, elapsed general search
    ~39.2 s; total run **46.85 s**.
  - Milestones: eval300/13.5s,500/19.8s,600/23.5s,800/29.4s,900/32.0s,
    1000/35.2s,1100/38.2s,1200/42.1s,1300/44.9s, final1364/46.85s.
  - **No new best found; best Rphi remains `.5590882802896151`**
    (D153, R2 `.334066366978965`, equal to baseline within float noise).
  - `below_baseline=false`, `any_Rphi_le_0=false`; top-20 archive in
    `outputs/01_long_search.json`.
- Full exact budget/results/rows in `outputs/01_long_search.json`; visible
  milestones in `outputs/progress.log`.

## 2. Coverage / limits

- Exact evaluator (cube12 D filter + full prefix DP, φ exact) on 1,364
  unique rank4 hitting spaces plus 123 edit/66 swap/order evaluations;
  hitting checked vectorized over all2,400 nonzero codewords for every
  new candidate; D exact.
- Search stochastic/evolutionary and nonexhaustive; no global n12
  optimality proof; no exact algebraic/rational interval certificate; no
  all-n proof; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
- This run's baseline equals Phase61 record `.5590882802896`; no candidate
  below `.559088280290`, no Rphi≤0, no below-n9.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase62/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_long_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_long_search.py` | exact D153 baseline; all66 swaps/all288 edits; order SA8×140; general SA/evolution 30 restarts/crossover; archive/best; milestone log prints |
| `outputs/01_long_search.json` | budget/counts/timing; neighborhoods; order SA; general search; best and top20 rows |
| `outputs/progress.log` | visible milestone/count log through completion |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- **No improvement from D153 `.5590882802896`:** exact baseline verified;
  all66 swaps none; all288 edits 123 feasible/none lower; order SA none;
  general SA/evolution 1364 unique spaces+1074 orders/3150 attempts/1240
  hit-feasible/30 generations,46.85s, no lower; `below_baseline=false`,
  no Rphi≤0.
- Best remains `.5590882802896151` (baseline/equal within1.3e−15; D153,
  R2 `.334066366978965`).
- Stochastic search nonexhaustive; no global optimality proof; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
