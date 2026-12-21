# Pod S — Phase 13 BLOCKER (task-110, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Screen m=5 independent-line quotients C7^5/H (2401v) and 2D
quotients for theta-tightness; verify lift equality implication; identify
candidates α/θ close1; certified α bounds where feasible. No finite-only Θ.

## VERIFIED in Phase 13

1. m=5 lines: 2801 projective lines F7^5; 2680 H∩D5={0} (D5={0,±1}^5); 14
   signed-perm orbits (group3840): R00(00012)40, R01(00123)80,
   R02(11112)80,R03(11113)80,R04(00112)120,R05(00113)120,R06(01112)160,
   R07(01113)160,R08(11122)160,R09(11133)160,R10(01122)240,R11(11123)320,
   R12(01123)480,R13(11223)480. Q_H=Cay(F7^5/H,S=π(D5\{0}) distinct),
   2401v simple/symmetric/connected; degrees188,242,226,240,206,224,218,
   236,234,238,230,242,242,242; edges225694,290521,271313,288120,247303,
   268912,261709,283318,280917,285719,276115,290521,290521,290521.
   Inertia: R00(185,2216,0),R01(819,1582,0),R02(787,1614,0),R03(845,1556,0),
   R04(827,1574,0),R05(833,1472,96),R06(925,1476,0),R07(867,1534,0),
   R08(899,1502,0),R09(865,1392,144),R10(803,1598,0),R11(831,1570,0),
   R12(827,1574,0),R13(837,1564,0). R05/R09 not full rank.
2. Theta: target θ^5/7=57.42037978586719 (θ^5=401.94265850107035). **12
   θ-tight reps:** all except R00,R05. Non-tight: R00 θ=36.51728326918375
   (=θ³), R05 θ=54.99651823704445. Delsarte θ LP1201 vars/edge constraints,
   HiGHS optimal all14, primal/dual gaps≤7.92e-10; numerical only (tight rep
   max deviation1.5e-9). θ′ for m=5 NOT obtained; θ′ tight count open.
   θ(Q_H²)=θ(Q_H)² by multiplicativity; no Q² LP.
3. α: explicit verified ILS witnesses R00..R13 =28,37,37,36,38,36,37,36,38,
   36,36,37,37,37; upper α≤floorθ: R00≤36,R05≤54, others≤57 (theta floors
   .982–.993 of θ). No exact α/MILP; no lift α(C7^5)/7 upper applied (no
   authoritative C7^5 finite upper used). Certified α/θ lower ratios
   .627–.767, best R00 .7668 (non-tight θ36.517); next R04/R08 .6618, R05
   .6546; tight reps .627–.662. No candidate certified near1.
4. Lift equality (general dim d, H∩D_m={0}): α^H(C7^{mn})=|H|^nα(Q_H^n);
   Θ(C7)^m≥|H|Θ(Q_H). If θ(Q_H)=θ^m/|H| and Θ(Q_H)=θ(Q_H) then Θ(C7)=θ.
   Contrapositive Θ(C7)<θ ⇒ all target quotients strict. Necessary target
   θ(Q_H)=θ^m/|H|; non-tight quotients cannot trigger equality. m5 d1 target
   θ^5/7; m6 d2 target θ^6/49=27.214530150(θ(Q3)²).
5. 2D structured (F7^6, dim2, |H|=49): H3⊕H3 basis(1,2,3,0,0,0),(0,0,0,
   1,2,3): H∩D6=0, 2401v, |S|=729, degree728, Q=Q3⊠Q3, θ=27.214530150=target,
   α=α(Q3²)=21 exact, α/θ=.7716. H2⊕H4: Q=K7⊠Q4, |S|=567, deg566, θ=17.307<
   target, α≥14, not target. H4dim2⊕0² (basis(1,0,0,2),(1,1,2,0)): Q=K49⊠C7²,
   |S|=441, deg440, θ=11.0069<target, α=10, α/θ=.9085 close1 but theta not
   target. H4dim2 alone quotient K49; m2 line K7.
6. Screening: no m5 candidate with certified α/θ near1; only H3⊕H3 target
   among structured2D with α/θ .77; K49⊠C7² high ratio but theta not target.
   Theta-tightness OPEN for all 12 m5 tight reps and H3⊕H3.

## REMAINING BLOCKERS

### B1. Theta-tightness / Θ(Q_H)=θ(Q_H)
OPEN for 12 m5 θ-tight quotients and H3⊕H3. α far below θ (m5 lower .63-.77;
H3⊕H3 .77); no α(Q²) constructions. No lower bound near θ; no obstruction
beyond low alpha/known products. Equality implication conditional.

### B2. Exact/better α for m5
Only ILS lower28–38 and floorθ upper36/54/57; no exact α/MILP; no lift
α(C7^5)/7 upper (would need authoritative α(C7^5) finite bound); gaps8–21.
Potential high-ratio R00 (non-tight); tight reps all lower≤.662.

### B3. θ′ for m5 / exact θ
θ′ dense/cut LPs too heavy; not obtained. θ values numerical LP (not exact
algebraic), tolerance1e-8; 2 non-tight theta lower than target.

### B4. 2D quotient screening
Only structured families checked (direct sums/embedded products); exhaustive
2D H≤F7^6 dim2 orbit enumeration not done; other non-product 2D quotients
could exist. H3⊕H3 only target theta found; α=21 ratio.77. K49⊠C7² ratio.9085
but theta not target. No promising candidate found yet.

### B5. No Θ(C7) claim
Corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; equality
implication conditional; no finite-only claim.

## Single most important blocker to carry forward

> **m=5 screen: 12/14 line quotient orbits are θ-tight (target57.42038), but
> certified α is only28–38 (α/θ≤.767), far below θ; no candidate near1. 2D
> structured H3⊕H3 hits theta target with exact α=21 (.7716); close-ratio
> K49⊠C7² (.9085) fails theta target. Need substantially larger independent
> sets/codes or a theta-tightness proof; exhaustive 2D quotient orbits remain
> unexplored.**
