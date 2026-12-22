# BLOCKER (Phase 38) — M≥3 convex-hull optimization PARTIAL: one exact triple 15-point simplex grid mins at endpoints; no drop/≤0; full multi-weight search incomplete

**Task:** `task-182` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Completed M≥3 result — one exact triple grid

**w5 PTC PASS 3/3 docs present; independent exact M=3 triple:**
K1=n9best, K2=n9Rphimin, K3 rows
`[(1,0,6,2,3,2,0,6,3),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]`
(new hitting crystal inside span(K1+K2), rank3,342/342 hit). K sum rank5,
L=H1∩H2∩H3 dim4 size2401, quotient size49, **139 union cosets**,
Z0=Nθ^-9=2.415977352616. Endpoints: K1 R2 `.006290758767`/Rphi
`.516431574789`; K2 `.261451487651`/`.429682791149`; K3 `.383500767848`/
`.660584614714`. Pair slices reproduce Phase37 exactly:
(.75,.25,0) `.650018827861/1.035452667144`; (.5,.5,0)
`.939978155608/1.256519525908`; (.25,.75,0) `.850674145693/1.107898941649`.
**Uniform3 1.333360593110/1.636345882000. 15-point simplex grid weights
multiples .25: minima at endpoints `.006290758767`/`.429682791149`; interiors
high; no R2/Rphi≤0/no drop.** Continuous Dirichlet/SLSQP/projected/hillclimb
not done; one triple only.

## 2. Geometry/theory w3 (12-crystal set)

Pairs66:58 rank6 intersection343,8 rank5 intersection2401. Triples220:
rS=rank(sumK) hist `{7:9,8:91,9:120}`; dimL=2,1,0; L sizes49,7,1. Quotient
union coset classes =Σ_{∅≠T⊆S}(−1)^{|T|+1}7^{rS−rank(K_T)}; triple class
hist `{7057:4,7099:3,7141:1,7183:1,49981:61,50275:30,351919:120}`; **min7057
at n9best+n9Rphimin+n9scan_greedy_100** (rS7,dimL2,L49,all pair ranks5);
max351919 generic rS9. Quadruples495: rS `{8:4,9:491}`; classes65197–468595;
min at n9best+n9Rphimin+n9scan_greedy_100+p35_n9Rphimin_R2_R2. Exact cost
reduction: evaluate over L-coset classes not M*N.

Row law: p_x=Σλ1/N; μ_{k,x}(d)=W_d1_{x+d∈H_k}/Z0 probability every x/crystal;
Z0=Nθ^-9=2.4159773526; K_x(x+d)=W_d/Z0 Σλ1_{x+d∈H_k}; m=θ^-9 constant; all
p_i^TWp_j=θ^-9; P9 face; H−L≥`.882103906111` concave (actual H−L min at
vertices, but R2/Rphi are lower bounds not gap). **Carathéodory does not
force a vertex minimum for non-quasiconcave objective; no general convexity/
concavity/quasiconcavity theorem for R2/Rphi on M≥3 hull. If quasiconcave,
iterated inequality would force vertex min; Phase37 pair interiors-above-
endpoints not proof for M≥3. No theoretical obstruction to interior M≥3
drop.**

## 3. Coverage / missing / audit

w4 partial: inventoried all12 Phase37 w2 crystals and endpoints (n9best
`.006290758767/.516431575`; n9Rphimin `.261451487651/.429682791149`; scan
crystals R2 `.409–.441`/Rphi `.672–.738`); exact M≥3 evaluator/search NOT
completed; zero M≥3 weights; no minima claims. **w1 NOW delivered docs/output:** exact M=3 coset evaluator triple(n9best,n9Rphimin,n9localRphi),R=7,L dim2 size49,823543 cosets,7057 support classes,coef1/2401,build1.82s; endpoints `.0062907587671055/.516431574789`, `.261451487651482/.429682791149131`, `.136762120177657/.464076115061358`; pair slices mid01 `.939978155607974/1.25651952590769`(target),quarter01 `.650018827861/1.035452667144`,mid02 `.892412264793/1.228821174304`,mid12 `1.006450260102/1.273856526771`; uniform triple exact full eval39.17s R2 `1.380745966`/Rphi `1.6946899`; best remaining endpoints; full Dirichlet/SLSQP loop stopped after39s/eval uniform; no interior lower/negative; honest partial. **w2 delivered docs/output:** exact partial M=3 subset[n9best,n9Rphimin,n9scan_greedy_100] (w3 min7057 classes; Ksum rank7,L dim2 size49,7057 cosets;7 weights~13–16s each; pair slice t=.5 .939978155608/1.256519525908 match). Weights R2/Rphi: (1/3,1/3,1/3)1.414497618540/1.730881967120; (.5,.25,.25)1.265078873638/1.603820137007; (.25,.5,.25)1.361074768029/1.665752952528; (.25,.25,.5)1.383892139783/1.696147971561; **(.6,.2,.2)1.105033601774/1.464866039325(min both)**; (.2,.6,.2)1.256318640038/1.552498641600; (.2,.2,.6)1.299006931705/1.609497397440. All far above n9 endpoints; no≤0/drop; coverage one triple×7; no continuous sweep/SLSQP. Missing multi-weight Dirichlet/SLSQP/projected/hillclimb on M≥3 beyond
one 15-point triple grid; remaining10 w2 crystals outside w5 triple not
evaluated; w2 min7057-coset triple evaluated at7 weights only, no continuous optimization; no quasiconcavity/vertex-min proof; no all-n
proof; no R2/Rphi counterexample. Results partial, not negative evidence.
No invalid support-E L; R_J/R_full already refuted; H−L positive; no
H−L/TRMI refutation. If uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒
TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification unchanged:
K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; EOH out of scope.
