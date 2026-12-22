# Pod E — Phase 45 brief (goal round 44): coordinate-permutation order optimization of n12 non-product witness R2 .040428933614828,D149; seek further drop toward n9 .006290758767/.429682791149 or ≤0

**Phase 45 · task-203 · timeline tree-6be26c8968d658d3.** Roster unchanged 6. Corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase45/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Start witness

Phase44 Pod S w1 found n12 rank4 K (all 2400 nonzero codewords hit) non-product shear with **D=149**, E[a]=3.843092806, C_full=.1110230223, **R2=.040428933614828**, Rphi=.661998980405, R_J=−.003234735524, R_full=−.065035952278. Locate rows in `runs/phase44/pod_s_spectral/w1_n12_nonsemigroup/outputs/02_verify_witness.json` (and `01_n12_shear_scan.json`, summary.json); read-only inspect keys for K generator rows (4x12 over F7) / original order. Verify rank4/hitting/D149/values before optimizing. Also prior n12 best literal/other was 2a=.04391086445; new witness .0404289336 is lower but far above n9 b=.006290758767 and Rphi>.42968.

## Task

Given K generator rows, a **coordinate permutation** π∈S12 acts on columns; K_π has same K⊥ offset multiset permuted, hence same hitting/D=149 but **R2/Rphi/RJ/Rfull sequential order-dependent**. Evaluate candidates by existing n12 entropy evaluator (MITM D-trie / conditional collision prefix sums; D149 small, per-eval cheap; verify original gives witness values). Search:
- **all single coordinate swaps** C(12,2)=66 from witness; report min R2/min Rphi/best swap/permutation.
- **greedy hillclimb** iterative best swap (first/best improvement), multiple restarts/tie-breaks; tabu/2-swap/simulated annealing/random permutations; evaluate R2 and Rphi separately.
- record best permutations (as column order arrays), R2/Rphi/RJ/Rfull/D/rank/hitting; seek **further drop toward n9 .006290758767/.429682791149 or ≤0**; no below claim unless verified.

## Tasks

1. **w1:** load/verify witness; evaluator/vectorize; all66 single swaps + greedy hillclimb for R2 and Rphi; report best/permutations/coverage/timing.
2. **w2:** independent SA/tabu/2-swap/random-restart order optimization; evaluate; seek further drop/counterexample; report best/permutations.
3. **w3:** theory permutation action/D invariance/order-dependence; rearrangement/optimal order arguments/lower bounds or averaging; relation to n12 non-product witness/semigroup; no overclaim.
4. **w4:** independent aggressive order search (all swaps, multi-start SA/hillclimb); evaluate; seek drop toward n9/≤0; report minima/coverage.
5. **w5:** PTC audit: independent witness verification, permutation action, best candidates values; PASS/FAIL.

## Deliverables

Root: `PHASE45_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
