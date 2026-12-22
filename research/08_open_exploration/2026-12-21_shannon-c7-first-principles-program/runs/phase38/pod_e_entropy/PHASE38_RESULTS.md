# PHASE 38 RESULTS — Pod E: M≥3 n9 crystal convex-hull optimization; partial exact triple simplex grid mins at endpoints, no drop/≤0; full multi-weight search incomplete

**Program:** Shannon C7 first-principles program · **Phase:** 38 (goal round 37)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-182`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline — partial M≥3 search; no drop/≤0 in completed exact triple grid

1. **No R2≤0/Rphi≤0 and no value below n9 R2 `.006290758767` or Rphi
   `.429682791149` found in completed M≥3 evaluations.** But full requested
   M≥3 Dirichlet/SLSQP/projected/hillclimb optimization was **not** completed:
   one exact triple simplex grid (w5) plus w2 7 weights on a second 7057-coset triple were evaluated; w1 now delivered exact M=3 triple endpoints/pair slices/uniform; w4 inventoried endpoints only (zero M≥3 weight evals).
   Results partial, not negative evidence.
2. **w5 PTC PASS 3/3 docs present; independent exact M=3 triple:**
   K1=n9best, K2=n9Rphimin, K3 rows
   `[(1,0,6,2,3,2,0,6,3),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]`
   (a new hitting crystal inside span(K1+K2), 342/342 hit). K sum rank5,
   L=H1∩H2∩H3 dim4 size2401, quotient size49, **139 union cosets**,
   Z0=Nθ^-9=2.415977352616. Endpoints: K1 R2 `.006290758767`/Rphi
   `.516431574789`; K2 `.261451487651`/`.429682791149`; K3
   `.383500767848`/`.660584614714`. Pair slices reproduce Phase37 exactly:
   (.75,.25,0) `.650018827861/1.035452667144`; (.5,.5,0)
   `.939978155608/1.256519525908`; (.25,.75,0) `.850674145693/1.107898941649`.
   **Uniform3 1.333360593110/1.636345882000. 15-point simplex grid weights
   multiples .25: minima at endpoints `.006290758767`/`.429682791149`; no
   R2/Rphi≤0/no drop.** Continuous optimization not done; one triple only.
3. **w3 hull geometry (12 Phase37 w2 crystals):** pairs66: 58 rank6
   intersection343, 8 rank5 intersection2401. Triples220: rS=rank(sumK)
   hist `{7:9,8:91,9:120}`; dim L=2,1,0; L sizes49,7,1. Quotient union
   coset classes = Σ_{∅≠T⊆S}(−1)^{|T|+1}7^{rS−rank(K_T)}; triple class hist
   `{7057:4,7099:3,7141:1,7183:1,49981:61,50275:30,351919:120}`; **min7057 at
   n9best+n9Rphimin+n9scan_greedy_100** (rS7,dimL2,L49,all pair ranks5);
   max351919 generic rS9. Quadruples495: rS `{8:4,9:491}`; classes
   65197–468595; min at n9best+n9Rphimin+n9scan_greedy_100+
   p35_n9Rphimin_R2_R2; max generic four rS9. Exact cost reduction: evaluate
   over L-coset classes not M*N.
4. **w3 theory:** p_x=Σλ1/N; μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0 probability every
   x/crystal; Z0=Nθ^-9=2.4159773526; K_x(x+d)=W_d/Z0 Σλ1_{x+d∈H_k}; m=θ^-9
   constant; all p_i^TWp_j=θ^-9; P9 face; H−L≥`.882103906111` concave
   (actual H−L min at vertices, but R2/Rphi are lower bounds not gap).
   **Carathéodory does not force a vertex minimum for non-quasiconcave
   objective; no general convexity/concavity/quasiconcavity theorem for
   R2/Rphi on M≥3 hull. If quasiconcave, iterated inequality would force
   vertex min; Phase37 pair interiors-above-endpoints not proof for M≥3.
   No theoretical obstruction to interior M≥3 drop.**
5. **w4 partial:** inventoried all12 Phase37 w2 crystals and confirmed
   endpoints (n9best `.006290758767/.516431575`; n9Rphimin
   `.261451487651/.429682791149`; scan crystals R2 `.409–.441`/Rphi
   `.672–.738`). Exact M≥3 mixture evaluator and any Dirichlet/grid/SLSQP/
   projected/coordinate-descent weight search NOT completed; zero M≥3
   weights evaluated; no minima/drop/negative claim.

## 1. Audit / missing

w3 geometry/theory docs present; w4 endpoints-only docs present; w5 PTC
**PASS 3/3** docs present (independent triple exact values/grid/audits w3
counts/w4 partial); **w1 NOW delivered docs/output:** exact M=3 coset evaluator triple(n9best,n9Rphimin,n9localRphi), R=7,L dim2 size49, 7^7=823543 cosets,7057 support classes,coef1/2401,build1.82s. Endpoints exact `.0062907587671055/.516431574789`, `.261451487651482/.429682791149131`, `.136762120177657/.464076115061358`; pair slices mid01 `.939978155607974/1.25651952590769`(target), quarter01 `.650018827861/1.035452667144`, mid02 `.892412264793/1.228821174304`, mid12 `1.006450260102/1.273856526771`; uniform triple exact full eval39.17s R2 `1.380745966`/Rphi `1.6946899`; best remaining endpoints n9best R2 `.0062907587671055`,n9Rphimin Rphi `.429682791149131`; no interior lower/negative observed; full Dirichlet/SLSQP loop stopped after39s/eval uniform; honest partial; no proof. **w2 delivered docs/output:** exact partial M=3 subset[n9best,n9Rphimin,n9scan_greedy_100] (w3 min7057 classes; Ksum rank7,L dim2 size49,union7057 cosets; 7 weights ~13–16s each; pair slice t=.5 R2 .939978155608/Rphi1.256519525908 matches). Weights R2/Rphi: (1/3,1/3,1/3)1.414497618540/1.730881967120; (.5,.25,.25)1.265078873638/1.603820137007; (.25,.5,.25)1.361074768029/1.665752952528; (.25,.25,.5)1.383892139783/1.696147971561; **(.6,.2,.2)1.105033601774/1.464866039325 (min both)**; (.2,.6,.2)1.256318640038/1.552498641600; (.2,.2,.6)1.299006931705/1.609497397440. All far above n9 endpoints; no ≤0/drop; coverage one triple×7; no continuous sweep/SLSQP. Missing: multi-weight
Dirichlet/SLSQP/projected/hillclimb on M≥3 beyond one 15-point triple grid;
remaining 10 w2 crystals outside w5 triple not M≥3 evaluated; w2 triple
n9best+n9Rphimin+n9scan_greedy_100 min7057 coset classes identified but not
evaluated; no quasiconcavity proof/mixture cannot beat vertices; no all-n
proof; no R2/Rphi counterexample. No invalid support-E L; R_J/R_full already
refuted; H−L positive; no H−L/TRMI refutation. If uniform R2≥c n or Rphi≥c n
proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global
certification unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%);
p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
