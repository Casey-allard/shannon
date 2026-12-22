# Phase 60 submission — `c7-s-w1`: evolutionary n12 hitting-subspace Rphi search

**Scope:** Phase 60, Pod S, task-240. Write scope only this directory.
**Verdict:** Efficient split D-builder+vectorized m≤3 stats+RREF canonicalization+evolutionary search ran60,000 iterations/60,075 proposals/29,986 valid evaluations/13,385 unique valid RREFs in69.89s. Best remains known D141 record Rphi=.5692533082091198,R2=.3415892356811647,Rfull−.047301849339272284; direct D12 enumeration D141,rank4,hitting2400 bad0; exact order DP confirms identity order min. No below record, no Rphi≤0; top50 archive all D141 variants. No finite-only Θ claim.

## 1. Search/validation

7 seeds (D141 best/orig,D171,D149 edit/nonsemi,n9×L3 D123,n6² D121). Mutations single/two entry edits,column swaps/permutations,crossover,row replacement; population24; checkpoints every2000 iters. Best .5692533082091233 initial→final; trajectory constant. Validation best RREF K rows in README; rank4,bad0,D141 direct; exact DP min Rphi .5692533082091198 identity; Ea3.812281431596304,target2.2449099777066657; values in JSON.

## 2. Limits/files

No new lower/≤0; coverage13,385 unique RREFs small fraction; archive all D141 suggests local basin. `scripts/fast_stats_m3.py`,`01_evolution.py`,`02_validate_best.py`; outputs `01_evolution_state.json`,`02_validate_best.json`,`summary.json`,`evolution.log`; README/submission. No files outside scope; no __pycache__; no finite-only `Theta(C7)` claim.
