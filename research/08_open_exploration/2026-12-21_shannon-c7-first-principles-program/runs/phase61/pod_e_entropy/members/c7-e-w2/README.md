# c7-e-w2 — Phase 61: **NEW n12 R_phi record `.5642481330892415`** from D153 permutation SA; all66 swaps/288 edits exact

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-242`) |
| Target | independent evaluator; verify D153 baseline; all66 swaps/all288 single-entry edits exact; permutation hillclimb/SA multi-restarts; seek below `.565016543052`/≤0 |
| Status | **NEW RECORD FOUND & independently verified** — SA order `[0,1,2,4,5,8,6,9,7,10,11,3]` of D153 gives **R_phi `.5642481330892415`**, R2 `.3392741907888168`, R_J `.2557037819542396`, R_full `-.14757344989641386`, D153; rank4, hitting bad0/2400. Beats previous D153 record `.5650165430524434` by **`.000768409963`**. Still positive, above n9 `.429682791149`; no Rphi≤0. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_d153_search.py`, `scripts/02_verify_new.py`, `outputs/01_d153_search.json`, `outputs/02_verify_new.json` |

---

## 0. Baseline verification / evaluator

D153 baseline rows (RREF):
```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```
Independent exact evaluator (cube12 filter D, prefix DP exact φ):
rank4, hitting all2400 bad0, **D153**, **R2 `.3432971489908172`**,
**R_phi `.5650165430524434`**, R_J `.2573691867856094`,
R_full `−.1475734498964143` — matches verified baseline.
(Intermediate shadowed-variable/double-weight bug was caught and fixed;
only corrected output retained.)

## 1. All 66 coordinate swaps

All66 evaluated exactly via permuted D153 offsets; D153 invariant.
- **No swap improves Rphi**: minimum Rphi equals baseline
  `.5650165430524434` (e.g. swap[3,6], order `[0,1,2,6,4,5,3,7,8,9,10,11]`).
- Best R2 among swaps `.21949567452847907` at swap[3,10] (positive; no
  negative R2); R2 is not the optimized target here.
- Distribution/best in `outputs/01_d153_search.json all66_swaps`.

## 2. All 288 single-entry edits

288 raw attempts (4×12×6 alternatives):
- rank failures: **0**
- hitting failures: **183**
- hitting feasible: **105**; dedup unique subspaces: **105**
- **No edit improves Rphi:** best Rphi `.565016543052443` (equal baseline)
  at edit [1,1,6].
- Best R2 among edits `.3335406836516279` at edit [1,3,6] (D123,
  Rphi `.570915584357` positive, no negative).
- Full 105 feasible rows with D/R2/Rphi/RJ/Rfull/K in JSON.

## 3. Permutation hillclimb / SA / polish

- **Baseline swap hillclimb** (best-improvement over all66 swaps):
  **0 steps** — identity D153 order is a local Rphi optimum under swaps
  (Rphi `.5650165430524434`).
- **12 random-restart hillclimbs** (random subsets of swaps, best
  improvement): best `.5650441179814791`, all above baseline; none below
  record.
- **10 SA runs×180 steps** (swap/insertion moves, geometric cooling,
  T=.02; identity start for run0 + random restarts): **best Rphi
  `.5642481330892415`**, order `[0,1,2,4,5,8,6,9,7,10,11,3]`.
- **Polish hillclimb** from SA best: **0 improving swap steps** — new order
  is a local optimum under all66 swaps.
- Total unique permutation orders evaluated: **2804**; D153 subspaces:
  105; elapsed **11.94 s**.

## 4. NEW BEST candidate (independently verified)

Apply order `[0,1,2,4,5,8,6,9,7,10,11,3]` to D153 baseline columns, RREF:
```
[[1,0,0,4,0,0,5,0,2,0,1,6],
 [0,1,0,2,0,0,0,2,1,0,4,5],
 [0,0,1,0,2,0,0,0,2,3,0,0],
 [0,0,0,0,0,1,4,0,0,0,0,5]]
```
Direct independent verification (`scripts/02_verify_new.py`, own cube12
D filter and direct hitting all2400):
- rank4; hitting bad **0**; **D=153**; weight hist
  `{0:1,3:2,4:4,5:8,6:8,7:18,8:34,9:34,10:26,11:16,12:2}`
- **R2 `.3392741907888168`**
- **R_phi `.5642481330892415`**
- R_J `.2557037819542396`
- R_full `−.14757344989641386`
- Beats prior D153 record `.5650165430524434` by **`.000768409963`**;
  still **positive** and above n9 `.429682791149`; no Rphi≤0.
- Note R2 `.339274` is also below baseline `.343297`, positive (no new
  negative R2; D171 `−.091654` remains known best R2).

## 5. Coverage / limits

- Independent exact evaluator; all66 swaps; all288 edits raw/105 unique
  feasible; baseline+restart permutation hillclimbs; 10 SA runs×180;
  polish; 2804 unique orders; total 11.94 s. New record directly verified
  by separate script (`02_verify_new.json`).
- Stochastic permutation search is nonexhaustive over S12; no proof this
  is global n12 minimum; no exhaustive subspace search beyond D153 edits;
  no exact algebraic/rational interval certificate; no all-n proof; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.

## 6. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase61/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_d153_search.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_verify_new.py
```

| file | content |
| :--- | :--- |
| `scripts/01_d153_search.py` → `outputs/01_d153_search.json` | baseline verify; all66 swaps; all288 edits; hillclimb/restarts/SA/polish; best rows/order/coverage |
| `scripts/02_verify_new.py` → `outputs/02_verify_new.json` | independent direct D153/rank/hitting/D-trie verification of new record |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 7. Handoff

- **New verified n12 Rphi record `.5642481330892415`** (previous D153
  `.5650165430524434` beaten by `.000768409963`), order
  `[0,1,2,4,5,8,6,9,7,10,11,3]`, D153, rank4, hitting bad0, R2
  `.3392741907888168`, R_J `.2557037819542396`, R_full
  `−.14757344989641386`.
- All66 swaps and all288 edits (105 feasible) do not improve Rphi;
  baseline is swap-local optimum; random-restart hillclimbs no lower;
  SA found new record; polish 0 steps.
- Still positive and above n9 `.429682791149`; no Rphi≤0; no new negative
  R2. Search nonexhaustive; no global optimality/exact certificate; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.
