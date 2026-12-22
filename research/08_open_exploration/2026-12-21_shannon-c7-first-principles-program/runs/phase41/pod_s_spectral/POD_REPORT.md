# Pod S — POD_REPORT (Phase 41)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-192` |
| Phase | 41 — P6 face LP vertices/local mixtures |
| Write scope | `runs/phase41/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-41 complete; LP vertex sampling blocked by HiGHS time; local scans partial |

## Verdict
**NO drop below n6 minima and NO counterexample found; NO random-objective P6 vertex was actually returned within LP time limits.** P6 matrix verified: A=Wsel^{⊗6} shape **15625×117649**, nnz **11,390,625**, rank **15625**, RHS θ^-6 1; known crystals feasible (support2401, sum1, residual7.6e−19). **True n6 minima remain separate:** R2 **.021955432225414** at orbit5 R2-min (Rphi there .327422050195015); Rphi **.296847404341358** at different orbit1 (R2 there .171954789950). Lead baseline `.030747107975/.296847404346` pairs K* R2 with different-orbit Rphi-min, not one crystal (w3,w4,w5 flag). K* R2 .030747107975,Rphi .328194578473,RJ−.020398119960,Rfull.048171111079,D11; leadK R2 .190253473026,Rphi .328820050559,D13.

## LP attempts (0 vertices)
- **w2** independent build same A (0.46s); one Gaussian objective, HiGHS time_limit25: **status1 Time limit reached** (HiGHS status13), nit2284, 27.77s, no primal vertex. **0 vertices evaluated.** Docs present.
- **w1** `02_lp_vertices.py` Gaussian/sparse1000 objectives time_limit90 still running >2min at wrap; no output JSON/vertex; `01_face_setup.json/log` valid setup/baselines. No LP vertex metrics claimed.
Full LP feasible but expensive/degenerate (15625 equalities,117649 vars,11.4M nnz). Need tensor/product decomposition/warm start/longer HiGHS runtime to sample actual vertices.

## w4 local/coset P6 mixtures
`01_n6_coset.json`: arbitrary-P6 evaluator validated on baselines. **Single-coset scans336 tests each** for orbit5_R2min,Rphi_min orbit1,K*: all best at delta0 baseline; no R2/Rphi improvement. **Random q56 each** for orbit5/Rphi_min: baseline best. No R2/Rphi≤0; no lower. `02_mix_diffK.py` distinct-K mixtures still running/no output at wrap; no values claimed. README fallback.

## w3 P6 theory (complete)
P6 rank5^6=15625,N117649,kernel102024,sum implied; generic nondegenerate vertex support≤15625; crystals support2401 degenerate. **All n6 uniform K⊥ crystals are vertices of full P6** (Fourier injectivity proof; K+P6=F7^6 checked all7 orbit reps, cosets2401/2401,hitting0). Random generic objective a.s. returns support15625 vertex not crystal; crystal optimal normal cone cut by115248 inequalities narrow; mixtures/KKT can dip in principle (Phase37/38 n9 humps only); adjacent-vertex ratio test; no all-n proof.

## Audit/open
w5 early audit pass:false predates outputs; flagged lead pairing; re-audit requested; no confirmed final pass at wrap. No LP vertex to audit; w1 setup/w2/w3 docs present; w4 fallback; w1/w4 long runs pending. Open: LP vertex sampling computationally blocked; distinct-K mixtures pending; local scans only same-K coset/random q; no drop below n6 R2 .021955432225/Rphi .296847404346 and no≤0; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged.

Files: PHASE41_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_LP_setup/, w2_vertex_sampling/,
w3_P6_theory/, w4_local_mixtures/, w5_phase41_audit/.
