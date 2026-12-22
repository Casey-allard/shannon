# LEDGER (Phase 37) — Pod E, task-179

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-37 results | Status |
| :--- | :--- | :--- | :--- |
| P1 | **pair scans w2** | 12 n9 crystals assembled; 2/66 pairs dense t-grid. n9best–n9Rphimin: interiors strongly above endpoints; best R2 t=0 n9best .006290758767; best Rphi t=1 n9Rphimin .429682791149; samples t.1 .304424/.774439,t.2 .549099/.960169,t.5 .939978/1.256520,t.9 .577470/.793072; endpoints t0 .006291/.516432,t1 .261451/.429683. n9best–n9scan_greedy_1: interiors above; best R2 & Rphi t=0; samples t.1 .303102/.776831,t.5 .988372/1.299495,t.9 .688088/1.002556,t1 .424640/.680415. any_pair R2/Rphi≤0 false, any_below_n9 false. Output/docs present | **partial; no drop/≤0** |
| E1 | **w4 endpoints only** | 4 crystals endpoints verified: n9best .006290758767/.516431574789; n9Rphimin .261451487651/.429682791149; Phase35 local Rphi .444148282 (R2 .266929029979); Phase35 R2-improved .118952243392/.529604242087. Exact mixture evaluator/search NOT completed; zero mixture evals; no minima claims. docs present | **partial endpoints only** |
| T1 | **w3 mixture theory/row law** | p=Σλp_j∈P9; Wp=θ^-9 1 all face ⇒ m=θ^-9,p_i^TWp_j=θ^-9,Z0=Nθ^-9=2.415977352616. Row law μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0 probability for every x; mixture row Σλμ;p_x=Σλ1/N. K1,K2 share line row rank5 intersection dim4 size2401. H−L≥.882103906111. No general convexity/concavity theorem; R_J/Rfull can negative endpoints; mixing could in principle reduce gaps/shift target; no monotonicity proof either way; Phase31 same-H coset interiors above vertices not proof distinct H_j. docs present | **proved formulas; no monotonicity** |
| M1 | **Missing** | only2/66 pairs scanned; other10 crystals not pair-scanned; no multi-weight simplex/SLSQP/projected optimization; w1 complete docs present: 3 crystals all pairs rank5/mult2401/97 classes, grids21/11/11 minima at endpoints, primary R2 range .006290759–.954053671/Rphi .429682791–1.256931243; w5 PASS2/2 docs present audited w2/w3/w4 coset-reduced evaluator; no proof mixtures cannot beat vertices; no all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound | **open/incomplete** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ | **conditional** |

## Verdict

- **Partial search only: 2 pair scans (n9best–n9Rphimin, n9best–n9scan_greedy_1)
  interiors strongly ABOVE endpoints; best R2 .006290758767 at n9best vertex,
  best Rphi .429682791149 at n9Rphimin vertex; no drop/≤0 found. w4 endpoints
  only, no mixture evals; w1 exact evaluator and w5 audit not delivered;
  full multi-weight/SLSQP optimization NOT completed.**
- **No proof mixtures cannot beat vertices; mixing could in principle help;
  results are partial, not negative evidence. No all-n proof; no R2/Rphi
  counterexample; no invalid support-E L; no unconditional Theta bound;
  corridor unchanged; EOH out of scope.**
