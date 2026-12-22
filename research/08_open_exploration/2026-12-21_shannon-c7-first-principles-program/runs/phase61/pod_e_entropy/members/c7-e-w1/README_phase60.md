# c7-e-w1 — Phase 60: global evolutionary search general rank4 hitting K≤F7^12 (completed snapshot at gen71)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 60 (`task-239`) |
| Target | Global evolutionary search over general rank4 hitting K≤F7^12 (not restricted to shears): population/RREF/crossover/mutation/order moves, exact Rphi, hitting bad0, archive best rows/D/hitting proof; substantial generations/restarts; seek below D141 `.569253308209` or ≤0 |
| Status | **COMPLETED SNAPSHOT (FINALIZE_NOW): 71 generations, 1,108 unique exact D-trie evaluations, 4,970 attempts, 1,792 repair attempts (91 successes), 209,787 bad-count calls, elapsed81.75s.** **No new best:** best remains D141 record **Rphi `.5692533082091185`**, R2 `.341589235681164`, RJ `.2683432305131235`, Rfull `−.047301849339272`, D141; independently `trie_eval(check_hit=True)` true rank4/bad0 and all top15 verified bad0/2400. Top15 archive are 15 distinct RREF rowspaces all at same record value; no below-record candidate, no Rphi≤0. Stochastic search did not exhaust budget (max9000 eval/150 gen); snapshot terminated per FINALIZE_NOW; no global minimality proof; no unconditional Theta claim** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase59.md](README_phase59.md), [README_phase51.md](README_phase51.md).
Natural logs.

---

## 0. Search budget, counts, best

- **Seeds:** D141 record (Phase51 optimized order/RREF), D149 negative-R2
  witness, D171 negative-R2 witness, K12base D141 old order; plus initial
  order/single-entry neighbors and 12 attempted random repaired restarts.
- **Moves:** coordinate swaps/random coordinate permutations (hitting
  invariant); single/multi-entry edits of RREF rows; column replacement;
  row replacement; row crossover (rows from two parents); column crossover
  (first6/last6 columns from parents); random fresh 4×12 rank4 matrices
  with noisy single-entry/column hitting repair. Every accepted candidate
  is RREF rank4, checked hitting all `7^4−1=2400` nonzero coefficient
  words bad0, then exact `trie21.trie_eval` for D,R2,Rphi,RJ,Rfull.
- **Actual completed budget (checkpoint gen71):**
  - generations_run **71**
  - unique exact D-trie evaluations **1,108**
  - attempts / offspring proposals **4,970**
  - hitting-repair attempts **1,792**, repair successes **91**
  - bad_count calls **209,787**
  - initial random restarts attempted **12**
  - elapsed **81.75 s** (background process; log `outputs/evolution_run.log`)
  - planned maxima max_exact9000, max_gen150, popsize70, offspring/gen70
    — **not exhausted**, stopped at FINALIZE_NOW checkpoint.
- **Best archive candidate (RREF 4×12):**
  ```
  [[1,0,0,3,1,0,0,1,3,0,5,3],
   [0,1,0,5,4,0,0,6,1,1,6,0],
   [0,0,1,1,5,0,2,4,1,3,4,6],
   [0,0,0,0,0,1,0,0,3,0,0,2]]
  ```
  - rank4, hitting all2400 nonzero codewords **bad0**, verified
    `trie_eval(...,check_hit=True)` true.
  - **D141**, **R2 `.341589235681164`**, **Rphi `.5692533082091185`**,
    RJ `.2683432305131235`, Rfull `−.047301849339272284`,
    H−L (from trie) `1.176138541482`.
  - Equals the D141 record `.569253308209` (rowspace/order equivalent
    optimum); **no improvement found**.
- **Top15 archive:** 15 distinct RREF rowspaces, all had bad_count0/2400,
  all at D141,R2 `.341589235681164`, Rphi `.5692533082091185` (same record
  value; no candidate below). Full top15 K rows/values in
  `outputs/n12_evolution.json`.
- **No new best candidate; no Rphi below `.569253308209`; no Rphi≤0.**
  Search improved nothing over the D141 record; other regions evaluated
  include repaired random subspaces and crossovers (all worse).

---

## 1. Archive / checkpoint contents

`outputs/n12_evolution.json`:
- `status: completed_snapshot`, termination note FINALIZE_NOW at
  generation71 elapsed81.75s; budget/counts above;
- `best` full record (K,D,R2,Rphi,RJ,Rfull,HminusL,Ea,target,Cfull);
- `best_verified` independent check rank4/bad0/trie_eval check_hit true;
- `top15` with K rows,D,R2,Rphi,RJ,Rfull;
- `history` every5 generations (gen1..71) with exact cumulative counts;
- population_final note: checkpoint persisted top15 only (full70-member
  population list not separately dumped before snapshot);
- run log `outputs/evolution_run.log`.
- Source `scripts/n12_evolution.py`; copied `trie21.py`,
  `phi_collision.py`, `entropy_lib.py`.
- No compiled binaries/pycache/network/installs/git; writes only member
  directory.

**Limits:** stochastic evolutionary search on finite budget; not
exhaustive over Grassmannian Gr(4,12); no proof of global minimality; no
below-record or nonpositive candidate. Stopped at FINALIZE_NOW before max
budget; no unconditional Theta claim; EOH out of scope.

---

## 2. Handoff to lead

- Completed snapshot at **gen71 / 1,108 unique exact R-trie evaluations /
  4,970 attempts / 1,792 repairs (91 successes) /209,787 bad checks /
  81.75s**, 12 attempted random restarts.
- Best remains **D141 record Rphi `.5692533082091185`**, R2
  `.341589235681164`, D141, Rfull `−.047301849339272`; best RREF rows above;
  trie_eval check_hit true, bad0/2400; top15 all distinct tie at same
  record, all verified bad0. No new best/below-record/Rphi≤0 found.
- Search stopped by FINALIZE_NOW per instruction; checkpoint
  `outputs/n12_evolution.json` status completed_snapshot. No proof; no
  unconditional Theta claim.
