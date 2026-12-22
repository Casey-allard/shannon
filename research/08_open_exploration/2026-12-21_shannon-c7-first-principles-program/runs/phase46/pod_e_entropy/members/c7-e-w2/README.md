# c7-e-w2 — Phase 46: **R2 NEGATIVE counterexample at n12** (D171 swap[6,11]); R_phi remains positive

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-206`) |
| Target | local order/edit search around D171 n12 witness; seek below n9 R2 `.006290758767` or Rphi `.429682791149`, or ≤0 |
| Status | **COUNTEREXAMPLE FOUND: R2≤0 at valid n12 hitting crystal** — coordinate swap [6,11] of D171 witness gives **R2 = `−.091654324888`** (`R_phi=+.631184166760`, D171, rank4, hitting all2400 bad0). Independently verified twice. **R2 positivity is refuted** at n12 uniform-K⊥ face; R_phi remains positive. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_local_search.py`, `scripts/02_verify_neg.py`, `outputs/01_local_search.json`, `outputs/02_verify_neg.json` |

---

## 0. Witness verification

Loaded Phase45 D171 witness rows
`[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`.
Verified rank4, hitting all 2400 nonzero codewords, **D=171**,
`R2=.013283064285296`, `R_phi=.638258822395`, `R_J=−.059821711058`,
`R_full=−.200704186987` (matches Phase45). True gap H−L `1.176138541482`.

## 1. ALL 66 coordinate swaps — negative R2 found

Best **R2** is **`−.09165432488816005`** at swap **[6,11]**, order
`[0,1,2,3,4,5,11,7,8,9,10,6]`.

Swapped candidate K (RREF):
```
[1,0,1,4,2,1,0,0,2,1,0,2]
[0,1,2,2,3,5,0,0,6,5,0,6]
[0,0,0,0,0,0,1,0,0,5,3,4]
[0,0,0,0,0,0,0,1,5,1,0,4]
```
Verified independently in `scripts/02_verify_neg.py`:
- rank4; direct enumeration all2400 nonzero codewords hitting, **bad0**;
- direct 3^12 filter `D=171`, weight hist `{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}`;
- `E[a]=4.128111492897`, target=`2.430890490582`, `C_full=.107508399069`;
- **`R2=−.091654324888` < 0**;
- `R_phi=+.631184166760` (positive);
- `R_J=−.154220326134`, `R_full=−.200704186987`.
Second check via order-permuted base D-trie gives identical values.
This is a genuine admissible uniform-`K⊥` n12 face crystal (`K` dim4 hitting
`{3,4}`), so **R2 positivity is refuted**; R_phi remains positive here.

Other swap results: best R_phi `.595788038085` at swap [4,6] (R2 .082276316423);
all swaps D171; no negative R_phi; no below-n9 R_phi.

## 2. Single-entry edits (288 candidates)

From witness: 288 entry edits attempted; **85** rank4+hitting feasible;
203 fail. Best edit for both objectives: row0,col1 0→6 (`edit [0,1,6]`):
D=173, **R2=.013078310698**, R_phi=.633425783267, R_J=−.061736725479,
R_full=−.207960792480 (slightly improves witness R2).
No edit alone reached negative R2; no edit negative R_phi.

## 3. Hillclimb / SA / combined search

- Edit hillclimb R2: 1 step to edit [0,1,6], R2 `.013078310698`.
- Edit hillclimb R_phi: 4 steps to R_phi `.612831678693` (R2 positive).
- SA combined edits+swaps (80 steps each): **SA R2 best `+.001893861361`**
  (below n9 `.006290758767` but positive; D171, R_phi `.624889392`,
  R_J=−.076605536284, rows in JSON `tabu`); SA R_phi best `.587187059`.
- Total unique D-trie-evaluated subspaces 439 plus 66 swap orders; elapsed
  ~12.7 s. Coverage: all66 swaps, all288 single edits, edit hillclimbs
  (4 steps each), SA 80 steps×2 objectives; not exhaustive over S12×edits.
- **No negative R_phi** found; best R_phi `.587187059` still above n9
  `.429682791149`.
- No exact algebraic certificate; no all-n proof; no unconditional Theta
  claim; EOH out of scope; corridor unchanged.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase46/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_local_search.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_verify_neg.py
```

| file | content |
| :--- | :--- |
| `scripts/01_local_search.py` → `outputs/01_local_search.json` | witness verify; 66 swaps; 288 edits; edit hillclimbs; SA; best candidates |
| `scripts/02_verify_neg.py` → `outputs/02_verify_neg.json` | independent direct verification of swap[6,11] negative-R2 candidate (hitting/rank/D/values) |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 5. Handoff — CRITICAL

- **R2≤0 counterexample at n12**: D171 witness swap [6,11] gives
  **R2=−.091654324888**, rank4, hitting bad0, D171, R_phi=+.631184166760,
  R_J=−.154220326134, R_full=−.200704186987. Verified independently.
- R2 positivity on n12 face is **REFUTED**; R_phi remains positive
  (best `.587187059` > n9 `.429682791149`); no R_phi≤0.
- SA also found positive R2 `.001893861361 < n9 .006290758767` (D171).
- No all-n proof; no exact certificate; no unconditional Theta claim; EOH
  out of scope; corridor unchanged.
