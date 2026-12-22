# c7-e-w5 — Phase 39: arbitrary hitting/MITM D-trie evaluator ready; no general 7D K delivered; covering-theory correction

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-185`. **Harness PASS 2/2** (`outputs/ptc_phase39_report.json/.txt`).

## Independent evaluator (verified on baseline)
- Hitting test: enumerate all `7^dim−1` nonzero codewords of K and check some coordinate in `{3,4}` (chunked numpy). n9best: **342/342 hit**.
- MITM D enumeration: split at `min(10,n)`; left/right box offsets, syndromes `K·d∈F7^dim`, match `sL+sR=0`; weights `u1^wt`. n9best gives **D=39**, `Z=2.415977352616`; D-trie yields **R2=.006290758767**, **R_phi=.516431574789**, **R_J=−.020822570100**, `m=Z/7^{n−rank}=θ^−n` error `2.4e−20`.
- General arbitrary-K MITM10+11 and trie code ready for any delivered n21 K; no general candidate was delivered to evaluate.

## Phase-39 member audit
- **w3 `01_covering_theory.json`:** verified nonzero vectors **823542**, PG points **137257**, double hyperplanes **42**, hyperplane size **117649**, incidences **4941258**, avg multiplicity **6.00000729**; `q_cover=2/7`, `q_uncovered=5/7`; **expected uncovered = 823542·(5/7)^21 = 703.067468927**; fixed-vector cover probability **.999146288266**; independent-vector Poisson heuristic `log10 P(U=0)=−305.3383`; E<1 requires `m*=ln823542/ln(7/5)=40.4829` columns ≈2×21. **Flag arithmetic in brief/lead:** expected uncovered is **703.07**, not 233 (`(5/7)^21=.0008537117·823542`); fixed-vector cover probability is **.9991463**, not .9997. w3 notes greedy/repair/block structure but constructs no K; no values claimed; no overclaim.
- **w4 `general7d_cover.json` + log:** final status **“greedy/random repair cover construction did not converge before deadline; no general 7D cover K was evaluated”**; random 21 columns + stochastic single-column repair on uncovered mask; first repair returned None after20 sweeps, stochastic run killed at deadline; `general_covers=[]`, `negative_claims=[]`; only records Phase36 n21 baselines `.050201623218/1.011856245252` and n9 baseline `.006290758767/.429682791149`; earlier log had AttributeError NoneType.T; no w4 K/values/drop accepted.
- **w2:** output dir empty at audit run; no general K/values delivered.
- **w1:** no new phase39 general 7D K JSON output; old phase files only; no w1 general K claims accepted.
- **No general n21 K value/minimum/counterexample** available to audit; no drop below n9 `.006290758767`/`.429682791149` and no R2/Rφ≤0 from general constructions because none delivered; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase39_harness.py`.
