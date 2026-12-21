# Pod S — Phase 8 LEDGER (task-89, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, OPEN. All writes under
`runs/phase8/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| V1 | **Fourier face reformulation/dims** | PROVED/VERIFIED | P_n=ker R_n∩Δ={p≥0,Σp=1,\hat p(ξ)=0∀ξ∈B^n\{0}}, B={0,±1,±2}; rank5^n−1, kernel dim7^n−5^n+1, affine dim7^n−5^n (n=1: rank4? kernel3, affine2; n=2: rank24,kernel25,affine24; n=3: rank124,kernel219,affine218). w5 certified; w1-w4 use. |
| V2 | p_x≤θ^{-n}, H≥nlnθ | PROVED/VERIFIED | W^{⊗n}p=θ^{-n}1, W^{⊗n}_{xx}=1, entries nonnegative ⇒ p_x≤θ^{-n}∀x; H≥nlnθ=1.19926n. H≥H2≥L. (w4/w5). |
| V3 | Vertex characterization | PROVED (w3) | p∈P_n vertex iff support S, |S|≤5^n, characters of B^n restricted to S linearly independent (rank |S|), p_S>0 unique solution A_S p_S=b. Entropy concave ⇒ min at vertex. n=1 all7 vertices; n=2 >1500 vertices; n=3 supports up to125. |
| V4 | n=1 all vertices enumerated | VERIFIED (w1,w3,w4,w5) | min H=1.5276377848 > floor1.2972734327; max ||p||²=.2308510081 <7^{-2/3}=.2732758833; support5 for extrema. |
| V5 | n=2 sample minima/collision | NUMERICAL (not global cert) | 4000+ random LP vertices + adaptive LP: min H=2.8465342631 (support21, lead/w3/w4), floor2.5945468654; max ||p||²=.06317315631 <7^{-4/3}=.07467970837. w1 300 random H≥2.9134; w2 min H2.9022. All pass floor/collision; samples only. |
| V6 | n=3 samples/hyperplane equality | VERIFIED/numeric | random vertices H≥4.43 (w2), w3 min4.48258, w4/w2 ~4.43-4.56; floor3.89182030=2ln7. Hyperplane p_H H=2ln7, ||p||²=1/49=7^{-2} equality both; structured coset mixtures H≥ln49, products H=4.374/4.583; uniform H=5.838. No point below floor. |
| V7 | **Rényi-2 sufficient target** | PROVED implication; target OPEN | ||p||²≤7^{-2n/3} ⇒ H≥H2=−log||p||²≥(2/3)nln7 ⇒ Δ≥(2/3)ln7−lnθ=.0980115451, R≥[(2/3)ln7−lnθ]/lnθ=.0817265571>1/16 on u1 face. Equality n=3 p_H ||p||²=1/49. Holds n≤3 samples; no proof. |
| V8 | Linear relaxations too weak | VERIFIED (w4; w3) | Max-atom LP max p0=θ^{-n} n=1,2,3 (.3014166,.0908520,.0273843) > collision target .273276,.074680,.020408. Even autocorrelation LP (r≥0,Σr=1,Fourier supp Z, r̂≥0, r even) max r0=θ^{-n}. Majorization top1/top2 at n2 gives ||p||²≤.090795>.074680. Max-atom entropy only nlnθ=1.199n. |
| V9 | Linear-code case | PROVED (Phase7) | p uniform H=K^⊥ with K hit {3,4}: Alon–Füredi k/n≤1/3 ⇒ H=(n−k)ln7≥(2/3)nln7; direct sums attain equality (n=3k); p_H R=.093411091947. Does not exhaust P_n (nonlinear vertices). |
| V10 | Marginals/products/uncertainty obstructions | VERIFIED/OBSTRUCTIONS | every subset marginal in P_|S|; products of P1 in P_n additive entropy; entropy subadditive ⇒ no sum floor. Support uncertainty H≥nln7−ln|Z|≈0. Rényi2 spectral uncertainty compatible with p_H but H2(π) can exceed (1/3)nln7 (n1 vertex Fourier supp {0,±3}, Hπ=ln3=1.099) ⇒ insufficient alone. |
| V11 | **Entropy floor H≥(2/3)nln7 for all P_n** | **OPEN** | no proof; no counterexample n≤3; nonlinear extreme points exist; needed new quadratic/entropy/polynomial argument. |
| V12 | n=2 global min H / max ||p||² certificate | OPEN | sampling only; no exhaustive vertex enumeration/global certificate; linear relaxations too weak. |
| V13 | s>u1 global minimizers | OPEN/not attempted | only conditional reduction; s>u1 requires entropy gap H≥(17/16)L, not the u1-face H≥(2/3)nln7 floor. |
| V14 | w5 audit | PASS | face ranks/dims/equivalence, p_x≤θ^{-n}, n1/n2 samples, n3 hyperplane equality, lead n2 candidate H=2.90135/residuals; discrepancies empty. |
| V15 | No Θ claim | VERIFIED | corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only claim. |

## One-line Phase-8 outcome
u1-face entropy floor H≥(2/3)nln7 remains OPEN; no counterexample n≤3; clean
sufficient Rényi-2 target ||p||²≤7^{-2n/3} (equality n=3 hyperplane) proved
implication to TRMI(1/16); linear relaxations too weak; s>u1 extension not done.
Corridor unchanged.
