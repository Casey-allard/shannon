# Pod E — Phase 40 brief (goal round 39): local Grassmannian/hitting-preserving optimization of verified general n21 G=[I7|C14]

**Phase 40 · task-188 · timeline tree-6be26c8968d658d3.** Roster unchanged 6. Corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase40/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Start point — verified general n21 hitting G

Pod S w1 general non-block systematic **G=[I7|C14]** (7x21, rank7, hitting all823542 nonzero coefficients). File: `runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json` (read-only; inspect keys for C14/G rows). Pod V independent values: K⊥ D-trie D `9533`; E[a]=8.334282936; C_full=.018688330383; target=4.907747567; **R2=1.082317860029, Rphi=1.594580738673, R_J=.786685063193, R_full=−.927891573025** (R_full negative allowed; H−L=2.058242447593). Far above n21 direct minima R2 .050201623218/Rphi1.011856245252 and n9 .006290758767/.429682791149.

## Mission / moves

Starting from G and/or variants, perform **local Grassmannian/hitting-preserving moves**:
column edits in C14 (one/multi entry mod7), column swaps/permutations, GL row ops/basis change (no K change), coordinate shears/triangular ambient transforms (hitting test), generator row replacement/free-entry RREF edits, randomized local/hillclimb/SA; every candidate must be rank7 and hit all823542 nonzero F7^7 words (or equivalent bitset). Evaluate R2,Rphi via n21 MITM10+11 D-trie (Phase36/39 `trie21.py` ready; or exploit systematic WLOG U0=78124, bad-vector count). Seek **drop toward/below n9** `.006290758767/.429682791149` or ≤0; also try to beat n21 direct minima if possible. Report bases/C14, D size, R2/Rphi/RJ/Rfull, hitting residual, coverage/timing. No approximate claimed minima; no unconditional Theta claim. Deliver PHASE40_RESULTS/blocker/ledger.

## Phase-40 tasks

1. **w1:** load G/C14 from file, verify rank/hitting/D-trie and Pod V values; implement fast hitting test for local edits (systematic U0=78124 / bitsets); arbitrary-K MITM D-trie; local search column edits/swaps/permutations/hillclimb/SA from G optimizing R2 and Rphi; report best/coverage.
2. **w2:** broaden local Grassmannian search: shears/triangular transforms/generator replacements/RREF moves/column permutations/random restarts around G; evaluate candidates; seek drop/≤0; report best values/bases/coverage.
3. **w3:** theory: systematic G=[I7|C14] and hitting bad-vector universe; effect of column edits/shears/order on D/trie/target; why general G has high R2 (D9533 vs direct4719); possible lowering mechanisms/local geometry; no overclaim.
4. **w4:** independent aggressive local/random search from G (multi-entry edits/SA/tabu/permutations/shears); MITM evaluation; seek drop/n21 minima; report minima/coverage.
5. **w5:** PTC audit: independent verify G hitting/rank/D-trie/Pod V values; audit best candidates/w1–w4 claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE40_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
