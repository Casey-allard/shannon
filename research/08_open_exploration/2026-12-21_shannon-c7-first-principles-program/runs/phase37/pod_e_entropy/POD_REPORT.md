# POD E REPORT — Phase 37 (goal round 36): convex mixtures of n9 crystals; partial search only, no drop/≤0 found; full simplex/SLSQP incomplete

**Phase 37 · task-179 · timeline tree-6be26c8968d658d3.** Roster unchanged 6. Corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`. No unconditional Theta bound; EOH out of scope.

**Partial search, no drop/negative found.** Only **2/66 crystal pairs** scanned; no multi-weight simplex/SLSQP/projected optimization; w4 endpoints only. Results are partial, not negative evidence.

**w2 pair scans (12 crystals; 2 pairs dense t grid 0→1 step.1):**
- n9best–n9Rphi-min (97 cosets): interiors strongly above endpoints. Best R2 t=0 n9best `.006290758767`; best Rphi t=1 n9Rphi-min `.429682791149`. R2/Rphi: t=.1 `.304424/.774439`; t=.2 `.549099/.960169`; t=.25 `.650018827861/1.035452667144`; t=.5 `.939978155608/1.256519525908`; t=.75 `.850674145693/1.107898941649`; t=.9 `.577470/.793072`; t=0 `.006291/.516432`; t=1 `.261451/.429683`.
- n9best–n9scan_greedy_1 (685 cosets; R2 .424640/Rphi .680415): interiors above; best R2 and Rphi both t=0 n9best. Samples t=.1 `.303102/.776831`; t=.5 `.988372/1.299495`; t=.9 `.688088/1.002556`; t=1 `.424640/.680415`.
- `any_pair_R2_le_0=False`, `any_pair_Rphi_le_0=False`, `any_below_n9_R2=False`, `any_below_n9_Rphi=False`.

**w4 endpoints only:** 4 crystals verified: n9best `.006290758767/.516431574789`; n9 Rphi-min `.261451487651/.429682791149`; Phase35 local Rphi `.444148282` (R2 `.266929029979`); Phase35 R2-improved `.118952243392`/Rphi `.529604242087`. Exact mixture evaluator/search NOT completed; zero mixture evals; no minima claims.

**w3 mixture theory:** convex p=Σλ_j p_j∈P9; all face points Wp=θ^-9 1 ⇒ m=θ^-9 constant, p_i^TWp_j=θ^-9, Z0=Nθ^-9=2.415977352616. Row law μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0 probability on box offsets for every x; mixture row K_x(x+d)=Σλ_kμ_{k,x}(d); p_x=Σλ_k1_{x∈H_k}/N. K1/K2 share line row: rank5, intersection dim4 size2401. H−L≥`.882103906111` entropy concavity. **No general convexity/concavity theorem** for R2/Rphi along distinct-crystal mixtures; R_J Jensen-before-log/R_full can be negative endpoints; mixing could in principle reduce Jensen gaps or shift target; no monotonicity proof either way. Phase31 same-H coset interiors above vertices not proof distinct H_j.

**w5 PTC PASS 2/2 docs present:** independent exact coset-reduced evaluator audited K1/K2 ranks5, intersection dim4 size2401, H_i/L size49, union97 cosets, cweight1/49, Z0=2.415977352616; t.25/t.5/t.75 values match far above endpoints; audited w2 pair scan/w3 ranks/w4 endpoints; no drop/≤0.

**Missing:** only2/66 pairs scanned; other10 crystals incl local Rphi improvements not pair-scanned; no multi-weight simplex/SLSQP/projected optimization; w1 exact evaluator/2-way scans missing (no README/submission/output); w4 endpoints only; w2 README/submission docs present; no proof mixtures cannot beat vertices; no all-n proof; no R2/Rphi counterexample. No invalid support-E L; R_J/R_full already refuted; H−L positive; no H−L/TRMI refutation. If uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global cert unchanged K1 n=2 `.092765173` gap `.000491897` (.52746%); p*/n2 s<1/n4 global OPEN. Corridor unchanged; EOH out of scope.
