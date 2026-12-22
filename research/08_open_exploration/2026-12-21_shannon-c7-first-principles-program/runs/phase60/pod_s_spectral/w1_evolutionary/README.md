# Phase 60 / Pod S / worker `c7-s-w1` — evolutionary/global n12 hitting-subspace R_phi search

**Write scope:** only `runs/phase60/pod_s_spectral/w1_evolutionary/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Built an efficient n12 hitting-subspace evaluator + RREF canonicalization + evolutionary/local/global search over rank4 K12 subspaces, and ran **60,000 iterations / 60,075 proposals / 29,986 valid evaluations / 13,385 unique valid RREF states in 69.89 s**. Validation by direct full D enumeration and exact order DP confirms: **best found is the known D141 record R_phi=.5692533082091198** (R2=.3415892356811647, R_J=.268343230513123, R_full=−.0473018493392723); **no new lower than `.5692533082091198` and no R_phi≤0 found.** Top50 archive all D141 symmetry/order variants with identical Rphi; search did not escape the D141 basin to a lower subspace.

## 1. Evaluator / canonicalization

- Hitting check: all2400 nonzero coefficient vectors c∈F7^4\{0}; `bad = # c with no coordinate in{3,4}`; valid iff bad0. Vectorized, ~0.00016 s/check.
- RREF overF7 gives canonical 4×12 rowspace representative (rank4 check; row GL4/row additions/scales identical subspace). Cache key=RREF bytes (13,385 unique valid RREF states evaluated).
- D builder via 6+6 split: D=K⊥∩{0,±1}^12; syndrome lists of3^6=729 left/right offsets matched; fast exact D enumeration ~0.0013 s. Stats via vectorized `fast_stats_m3.py` (φ m≤3 exact on C≥1/3; validated vs Phase36 phi7; D≤~200 typical) ~0.001–0.003 s for n12.
- Rphi/R2/R_J/R_full/Ea/target computed; D direct full 3^12 enumeration used for final validation.
- Seeds: D141 best ordered rows (record), D141 original order, D171 K0, D149 edit, D149 nonsemigroup, n9bestRphi⊗L3 D123, n6min² D121; all validated hitting/values.

## 2. Search design (`scripts/01_evolution.py`, 69.89 s)

- Population24, elite archive top80, top-12 parent selection mostly + random; 8% uphill acceptance to avoid stagnation.
- Mutations: single-entry edit (42%), column swap (20%), random column permutation (16%), crossover mixing rows of two parents (14%), two-entry edit (5%), row replacement from another parent (3%); row RREF canonicalization removes GL4 duplicates; invalid hitting/rank rejected.
- Periodic diversity/restart every500 iters: two mutated copies of top10 archive injected; checkpoints every2000 iters to `outputs/01_evolution_state.json`; trajectory in `evolution.log`.
- Initialization: 7 seeds + random valid mutations to pop24.
- **Trajectory:** best hit .5692533082091233 at initialization and remained constant through all checkpoints (iter2000/4000/12000/46000/52000/60000); no NEWBEST below record. Final state complete.
- Coverage: proposals60,075; valid evaluated29,986 (~50%); unique valid RREF13,385; archive top50 all D=141 and same Rphi (1 distinct value), indicating search concentrated around D141 symmetry/order variants; no other basin produced lower.

## 3. Best validated candidate (`02_validate_best.json`, 1.26 s)

Best evolved RREF K12 rows (order identity [0..11]):
```
[1,0,0,4,1,0,0,1,0,6,5,1]
[0,1,0,2,4,1,0,6,0,2,6,4]
[0,0,1,6,5,3,0,4,2,2,4,3]
[0,0,0,0,0,0,1,0,0,5,0,3]
```
- rank mod7 = **4**; hitting all2400 nonzero coefficients **bad=0**.
- Direct full D12=3^12 enumeration: **D=141**.
- Direction chosen: identity order; exact subset DP over all12! coordinate permutations on this D set gives **min R_phi=.5692533082091198 at order [0,1,2,3,4,5,6,7,8,9,10,11]** (identity), confirming order optimality; R2=.3415892356811647, R_J=.268343230513123, R_full=−.047301849339272284.
- E[a]=3.812281431596304, target=2.2449099777066657, C_full=.111068502501680, EC in JSON.
- This rowspace is equivalent to the known Phase50/51 D141 ordered record; matches record to <1e−11.

## 4. Limits / assessment

- No new Rphi<.5692533082091198 and no Rphi≤0 found; record remains D141 best. Search ran full planned60k-iteration run; coverage 13,385 unique RREFs is a small fraction of all rank4 hitting subspaces; top50 all D141 suggests local basin dominance; no global proof/minimum-over-all-subspaces claim. No finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py` (validated m≤3 vectorized stats), `01_evolution.py` (search;69.89s), `02_validate_best.py` (independent validation+exact DP;1.26s).
- `outputs/01_evolution_state.json` (final state/archive/top50), `02_validate_best.json`, `summary.json`, `evolution.log` (checkpoints/trajectory).
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
