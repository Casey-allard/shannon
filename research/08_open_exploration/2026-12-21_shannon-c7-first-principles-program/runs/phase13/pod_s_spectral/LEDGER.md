# Pod S — Phase 13 LEDGER (task-110, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, OPEN. All writes under
`runs/phase13/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AA1 | m=5 lines/orbits | VERIFIED (lead,w2,w3,w5) | F7^5 projective lines2801; D5={0,±1}^5; admissible H∩D5={0}=2680; signed-perm orbits14 sizes40,80,80,80,120,120,160,160,160,160,240,320,480,480; reps R00..R13 as table. |
| AA2 | m=5 quotient graphs | VERIFIED (w2,w3,w5 partial) | Q_H=Cay(F7^5/H,S=π(D5\{0}) distinct),2401v simple/symmetric/connected; degrees188,242,226,240,206,224,218,236,234,238,230,242,242,242; edges225694,290521,271313,288120,247303,268912,261709,283318,280917,285719,276115,290521,290521,290521. Inertia R00(185,2216,0),R01(819,1582,0),R02(787,1614,0),R03(845,1556,0),R04(827,1574,0),R05(833,1472,96),R06(925,1476,0),R07(867,1534,0),R08(899,1502,0),R09(865,1392,144),R10(803,1598,0),R11(831,1570,0),R12(827,1574,0),R13(837,1564,0). Spectrum λ_k=Σ_{s∈S}ω^{k·s} matches adjacency; R05/R09 zero eigs. |
| AA3 | **m=5 theta: 12 tight, 2 non-tight** | NUMERICAL LP (w2; w5 partial match) | target θ^5/7=57.42037978586719 (θ^5=401.94265850107035). Delsarte θ LP1201 vars/edge cosine constraints, HiGHS optimal all14, primal/dual gaps≤7.92e-10; numerical only (tight rep max deviation1.5e-9). 12 θ-tight all except R00,R05. R00 θ=36.51728326918375 (=θ³); R05 θ=54.99651823704445. θ′ m5 NOT obtained; θ′ tight count open. θ(Q²)=θ² by multiplicativity. |
| AA4 | m=5 alpha bounds | VERIFIED lower witnesses; upper θ floor | ILS independent sets R00..R13 sizes28,37,37,36,38,36,37,36,38,36,36,37,37,37 all independent_check true, saved npy. Upper floorθ: R00 36,R05 54,others57. α/θ lower ratios .627–.767; best R00 .7668; R04/R08 .6618; R05 .6546; tight reps .627–.662. No exact α/MILP; no lift α(C7^5)/7 upper applied. No candidate certified near1. |
| AA5 | **General lift equality implication** | **PROVED (w4,w1,w2,w5)** | For H≤F7^m dim d, |H|=7^d, H∩D_m={0}: α^H(C7^{mn})=|H|^nα(Q_H^n) even if π not injective; Θ(C7)^m≥|H|Θ(Q_H). If θ(Q_H)=θ^m/|H| and Θ(Q_H)=θ(Q_H) then Θ(C7)=θ. Necessary theta target; contrapositive Θ(C7)<θ ⇒ all target quotients strict. m5 d1 targetθ^5/7; m6 d2 targetθ^6/49=27.214530150. |
| AA6 | 2D structured quotients | VERIFIED (w4) | F7^6 dim2 |H|=49: H3⊕H3 basis(1,2,3,0,0,0),(0,0,0,1,2,3): H∩D6=0,2401v,|S|729,deg728,Q=Q3⊠Q3,θ=27.214530150=target, α=α(Q3²)=21 exact, α/θ=.7716. H2⊕H4: Q=K7⊠Q4,|S|567,deg566,θ=17.307<target,α≥14, not target. H4dim2⊕0² basis(1,0,0,2),(1,1,2,0): Q=K49⊠C7²,|S|441,deg440,θ=11.0069<target,α=10,α/θ=.9085 close1 but theta not target. H4dim2 quotient K49; m2 line K7. Only H3⊕H3 target among structured. |
| AA7 | Screening conclusion | VERIFIED negative | No m5 candidate certified α/θ near1; only H3⊕H3 target2D with α/θ.77; K49⊠C7² .9085 but theta not target. Theta-tightness OPEN for 12 m5 + H3⊕H3. |
| AA8 | θ′ m5 | OPEN | Dense/cut LPs too heavy; no values/count claimed; Phase12 showed θ′ can be strictly below θ even at θ-tight reps. |
| AA9 | exhaustive 2D orbit enumeration | NOT DONE | Only structured H3⊕H3,H2⊕H4,H4dim2⊕0² checked; other non-product dim2 H≤F7^6 unexplored. |
| AA10 | w5 audit | PARTIAL/PENDING | Independent checks partial (log confirms R00/R04/R05/R01 theta matching w2, lines/orbits/degrees; audit output pending at wrap). Lead notes partial coverage. |
| AA11 | No Θ(C7) claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; equality implication conditional; no finite-only claim. |

## One-line Phase-13 outcome
m=5 lines: 2680 admissible/14 orbits; 2401v quotients; 12 θ-tight
(θ=57.4203797859), non-tight R00=36.517283=θ³, R05=54.996518; α lower28–38
(upper floor36/54/57), α/θ≤.767; 2D structured H3⊕H3 θ target α=21 (.7716);
K49⊠C7² .9085 but theta not target. Lift equality proved general; theta-tightness
and high α/θ candidates remain open. Corridor unchanged.
