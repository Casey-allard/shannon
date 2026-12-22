# Pod S — Phase 41 LEDGER (task-192, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| AZ1 | P6 matrix/setup | VERIFIED (w1,w2,w3,w5) | A=Wsel^⊗6 shape15625×117649,nnz11,390,625,rank15625,build.43–.46s,RHS θ^-6 1; crystals feasible residual7.6e−19,sum1,support2401. |
| AZ2 | Known baselines | VERIFIED | n6 R2min orbit5 .021955432225414/.327422050195015,RJ−.011568915343397,Rfull.048171111078503,D11; n6 Rphimin orbit1 .171954789950/.296847404341358,RJ.145891019450,D11; K* .030747107975/.328194578473,RJ−.020398119960,Rfull.048171111079,D11; leadK .190253473026/.328820050559,RJ.105648766899,Rfull−.065347000818,D13. Lead .030747/.296847 pairing flagged mixed crystals. |
| AZ3 | w1 LP vertices | PENDING | 02_lp_vertices.py Gaussian/sparse1000 time_limit90 still running >2min at wrap; no output JSON/vertex; setup output valid. |
| AZ4 | w2 LP vertices | BLOCKED | Independent build same A; Gaussian objective time_limit25 status1 Time limit reached,HiGHS status13,nit2284,27.77s,no primal vertex; 0 vertices evaluated; README/submission/02_summary present. |
| AZ5 | w4 local/coset mixtures | NUMERIC PARTIAL | 01_n6_coset.json: single-coset336 tests each orbit5_R2min,Rphi_min,K* all best delta0 baseline; randomq56 each orbit5/Rphi_min baseline best; no improvement. 02_mix_diffK distinct-K still running/no output at wrap; README/submission fallback. |
| AZ6 | w3 P6 theory | VERIFIED | rank15625,N117649,kernel102024,sum implied; generic vertex support≤15625; all n6 crystals vertices of full P6 (Fourier injectivity+K+P6=F7^6 all7 orbits); random Gaussian returns15625-support vertex not crystal; normal cone115248 inequalities; mixtures may dip in principle; no all-n. Docs present. |
| AZ7 | w5 audit | PENDING/early false | early pass false predates outputs; re-audit requested; no confirmed final pass at wrap; no LP vertices to audit; local scans baseline; w1/w4 pending. |
| AZ8 | Open/all-n | OPEN | No drop below n6 minima/no≤0; LP vertex sampling blocked by HiGHS cost; local mixtures incomplete; numeric float64 only; no exact/interval cert; no all-n proof; no finite-only Θ; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954. |

## One-line outcome
P6 matrix verified15625×117649/rank15625; known crystals vertices+baselines (R2min .021955432225 orbit5, Rphimin .296847404341 different orbit). 0 LP vertices returned (w2 HiGHS time limit27.77s; w1 pending >2min). w4 local single-coset/random-q scans336×3+56×2 all baseline best; distinct-K pending. No drop/counterexample; w5 final pending; no finite-only Θ.
