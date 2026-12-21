# Pod S — Phase 12 BLOCKER (task-105, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: independently verify the m=4 theta-tight quotient graphs
Q_H=C7^{⊠4}/H (343 vertices, θ=θ^4/7=17.307456172184565) and equality
implication; analyze structure, α/θ-tightness.

## PROVED/VERIFIED in Phase 12

1. Lines/orbits: 400 projective lines; 360 with H∩D4={0}, D4={0,±1}^4; 8
   signed-permutation orbits (sizes 24,48,48,32,32,32,48,96) reps
   (0012),(0112),(0113),(0123),(1112),(1113),(1122),(1123). π not injective
   generally; simple quotient Cayley Q_H on343 cosets with S=π(D4\{0})
   distinct; degrees 62,68,74,80,72,78,76,80; all simple/symmetric/connected;
   edges counts 10633,11662,12691,13720,12348,13377,13034,13720.
2. Spectrum λ_k=Σ_{s∈S}ω^{k·s} over distinct S, k∈H^⊥ (343 chars), matches
   eigvalsh ≤2e-13. Inertia all eight pairwise distinct:
   (29,314,0),(115,228,0),(125,218,0),(117,226,0),(123,220,0),(129,214,0),
   (119,224,0),(113,230,0) ⇒ no two reps isomorphic (incl 0123 vs1123 both
   degree80). Full rank n0=0.
3. **SIX θ-tight reps:** (0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),
   (1,1,2,3), all θ=17.3074561721845 (=θ^4/7). **FIVE θ′-tight:** same
   excluding (0,1,1,2) (θ′=17.180196128). Non-tight θ and θ′: (0,0,1,2)
   θ=11.006915699 (=θ²), (0,1,1,3) θ=16.576864043, θ′=15.367024989.
   Delsarte/θ′ LP HiGHS optimal; primal X/dual cross-checks; numerical to
   ~1e-13, not exact algebraic certificates.
4. Equality implication: α^H(C7^{4n})=7^n α(Q_H^n) for H∩D4={0} even without
   injectivity; hence Θ(C7)^4≥7Θ(Q_H) and Θ(Q_H)≤Θ(C7)^4/7≤θ^4/7=θ(Q_H) for
   six θ-tight H. If ANY ONE of six has Θ(Q_H)=θ(Q_H), then Θ(C7)=θ(C7).
   Contrapositive Θ(C7)<θ ⇒ all six Θ(Q_H)<θ(Q_H). Sufficient not necessary.
   Non-tight reps cannot force equality.
5. α(Q_H): explicit verified witnesses F0112≥14, A0123≥14, B1112≥15,
   C1113≥15, D1122≥14, E1123≥15; θ upper gives α≤17. Exact α∈[14,17] for
   0112,0123,1122 and [15,17] for1112,1113,1123. MILP A/B time-limit
   incumbents14/15, dual19; no optimal-status cert; no independent set≥16.
6. α(Q_H²): θ(Q_H²)=θ(Q_H)²=299.548039152 ⇒ α≤299; product baseline 196
   (or225); no new Q² construction; no independent set computed. ≥260 would
   beat certified C7 lower via quotient; ≥290 sqrt≥17.0294; ≥300 contradicts θ.
7. m=3 comparison: Q_H 49v degree26, θ=θ^3/7=5.21675475274, α=4; m=4 loses
   injective π/product formula.
8. w5 audit: computation pass True; overall pass FALSE flagged against memo
   claim "five theta-tight" (correct six θ-tight; five θ′-tight); lead initial
   LP values 17.180196128/15.367024989 are θ′ values not θ; earlier degree80
   assumption false; B4 family gives128 lines/2 orbits only.

## REMAINING BLOCKERS

### B1. Theta-tightness Θ(Q_H)=θ(Q_H) for one of six
OPEN. Would imply Θ(C7)=θ(C7) by equality implication. No lower bound near
θ^4/7 known; α(Q_H)∈[14,17] extremely below θ=17.307; products baseline only
196. Need Θ/α(Q_H²) etc. No obstruction found; exact θ-tightness of Q_H open.

### B2. Exact α(Q_H)
OPEN: only [14,17] (A,F,D lower14; B,C,E lower15; upper17). MILP time-limited
(incumbents14/15, dual19). Need exact MILP/branch-and-bound/symmetry or
sharper SDP. Clique/chromatic/fractional clique cover exact open.

### B3. α(Q_H²)
OPEN and huge (117649 vertices). θ upper299; products 196/225; no new
constructions. Any ≥260 beats certified C7 checkpoint via quotient; ≥290
close to θ; ≥300 impossible. Need quotient-symmetric code search/lift.

### B4. Structure
Association scheme rank, exact Aut beyond translations, clique number,
independence complement, exact rational/algebraic θ certificate not computed.
π collisions mean no covering map/local bijection; coset lift still holds.

### B5. Memo/lead corrections
Memo "five theta-tight" is θ′ count; actual θ-tight six; lead earlier theta
values for 0112/0113 wrong (theta vs theta′ mix; asymmetric LP missing sin);
degree80-for-all false. w5 pass False until memo corrected.

### B6. No Θ(C7) claim
Corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954; equality
implication conditional only.

## Single most important blocker to carry forward

> **Six θ-tight m=4 quotient graphs exist (not five; five is θ′-tight). The
> equality implication is valid: Θ(Q_H)=θ(Q_H) for any one of six ⇒
> Θ(C7)=θ(C7). Determining theta-tightness of any of the six is OPEN; α is
> only [14,17]/[15,17], far below θ=17.307; α(Q_H²)≤299 with no construction
> beyond products. Need new all-n lower/code mechanism or exact θ structure.**
