# LEDGER (Phase 38) — Pod E, task-182

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-38 results | Status |
| :--- | :--- | :--- | :--- |
| M1 | **exact M=3 triple w5** | K1=n9best,K2=n9Rphimin,K3 rows[(1,0,6,2,3,2,0,6,3),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)] inside span(K1+K2),342/342 hit; rank sum5,L=H1∩H2∩H3 dim4 size2401,qsize49,139 union cosets,Z0=2.415977352616. Endpoints K1 .006290758767/.516431574789,K2 .261451487651/.429682791149,K3 .383500767848/.660584614714. Pair slices match Phase37 (.75,.25,0).650018827861/1.035452667144,(.5,.5,0).939978155608/1.256519525908,(.25,.75,0).850674145693/1.107898941649. Uniform3 1.333360593110/1.636345882000. 15-point simplex grid weights multiples.25 minima at endpoints .006290758767/.429682791149; interiors high; no R2/Rphi≤0/no drop. Continuous optimization not done; one triple only | **exact partial; no drop** |
| G1 | **w3 geometry/theory** | 12 crystals pairs66:58rank6/inter343,8rank5/inter2401. Triples220 rS{7:9,8:91,9:120},dimL2/1/0,L49/7/1,coset classes hist{7057:4,7099:3,7141:1,7183:1,49981:61,50275:30,351919:120}; min7057 at n9best+n9Rphimin+n9scan_greedy_100(rS7,dimL2,L49,all pairs rank5); max351919. Quadruples495 rS{8:4,9:491},classes65197–468595;min at n9best+n9Rphimin+n9scan_greedy_100+p35_n9Rphimin_R2_R2. Row law Z0=2.4159773526,m=θ^-9,p_i^TWp_j=θ^-9;H−L≥.882103906111 concave. Carathéodory no vertex force non-quasiconcave; no general convexity/quasiconcavity theorem; Phase37 pair interiors-above not proof M≥3; no theoretical obstruction. docs present | **proved geometry; no monotonicity** |
| W4 | **w4 partial endpoints** | inventoried12 Phase37 w2 crystals endpoints n9best .006290758767/.516431575,n9Rphimin .261451487651/.429682791149,scan R2 .409–.441/Rphi .672–.738; exact M≥3 evaluator/search NOT completed; zero M≥3 weights; no minima claims; docs present | **partial inventory only** |
| A1 | **w5 PTC audit** | PASS3/3 docs present: independent exact triple values/grid; audited w3 hull counts/coset classes; w4 endpoints-only; w2 no output; w1 no new M≥3 output. No M≥3 drop/≤0; coverage limited; no global proof; no unconditional Theta | **audit PASS3/3** |
| M2 | **Missing** | multi-weight Dirichlet/SLSQP/projected/hillclimb M≥3 beyond one15-point triple grid; remaining10 w2 crystals outside w5 triple not M≥3 evaluated; w2 delivered exact partial M=3 subset[n9best,n9Rphimin,n9scan_greedy_100](7057 cosets,L dim2 size49,Ksum rank7) at7 weights~13–16s each: R2/Rphi (.333,.333,.333)1.4144976/1.7308820,(.5,.25,.25)1.2650789/1.6038201,(.25,.5,.25)1.3610748/1.6657530,(.25,.25,.5)1.3838921/1.6961480,(.6,.2,.2)1.1050336/1.4648660(min both),(.2,.6,.2)1.2563186/1.5524986,(.2,.2,.6)1.2990069/1.6094974; pair slice matches; all far above n9 endpoints; no continuous sweep; w1 NOW complete docs present: M=3 triple(n9best,n9Rphimin,n9localRphi),R7,L dim2 size49,823543 cosets,7057 classes,coef1/2401,build1.82s; endpoints exact; pair slices mid01 .939978155608/1.256519525908,quarter01 .650018827861/1.035452667144,mid02 .892412264793/1.228821174304,mid12 1.006450260102/1.273856526771; uniform3 exact full eval39.17s R2 1.380745966/Rphi1.6946899; best remaining endpoints; full interior loop stopped39s/eval uniform; no lower/negative;  w4 endpoint-only; w2 delivered7 weights no SLSQP; w1 delivered M=3 triple/slices/uniform; all w1–w5 docs present; no quasiconcavity/vertex-min proof; no all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound | **open/incomplete** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ | **conditional** |

## Verdict

- **Partial M≥3 search: w5 exact triple endpoints/pair slices/15-point
  simplex grid all minima at endpoints R2 `.006290758767`/Rphi
  `.429682791149`; interiors high; no drop/≤0. w3 geometry/theory; w4
  endpoints only; w1/w2 missing. Full continuous multi-weight optimization
  NOT completed; results not negative evidence; no proof mixtures cannot
  beat vertices; no R2/Rphi counterexample; no invalid support-E L; no
  unconditional Theta bound; corridor unchanged; EOH out of scope.**
