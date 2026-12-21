# Pod S — Phase 9 BLOCKER (task-93, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Target: prove collision bound `||p||²≤7^{-2n/3}` for all
p∈P_n=ker R_n∩Δ at u1 (⇒ H≥H2≥(2/3)nln7), or certified nonlinear
counterexample; exact vertex characterization/Fourier positivity/entropy
minimization; extend s>u1 if possible.

## PROVED/VERIFIED in Phase 9

1. Setup/Fourier face/vertex criterion re-used and audited: P_n={p≥0,Σp=1,
   \hat p(ξ)=0∀ξ∈B^n\{0}}, B={0,±1,±2}; rank5^n−1, face dim7^n−5^n; vertex
   criterion support/rank/A_S p_S=b (Phase8 w3; w5 audit).
2. n=3 hyperplane exact equality: p_H support49 uniform, ||p_H||²=1/49=7^{-2},
   H=ln49=2ln7; vertex rank49; Fourier/W³ residuals ~1e-17; coset mixtures
   collision Σλ_i²/49≤1/49, H≥ln49 (w5 100 mixtures max.011823 minH4.805).
3. No counterexample n≤4: n1 exact all vertices; n2 4000+ samples minH
   2.846534, max ||p||²=.063173156<.074679708; n3 random H≥4.43, collision
   ascent best p_H equality; lead sparse-objective LP support125 H≥4.452426,
   collision≤.014151; n4 structured products pass (target 7^{-8/3}=.00557706).
4. Stronger n=2 relaxations still too weak: level-1 moment SDP
   .0908520328; PD autocorrelation LP .0908519723; pair majorization
   .0907952843; all >target .0746797084. No global n2 certificate.
5. Conditional relations: collision⇒H≥(2/3)nln7⇒Δ≥.0980115451,
   R≥.0817265571>1/16 on u1 face. At n3 floor ln49=3.89182 while
   (17/16)·3lnθ=3.8226; H∈(3.8226,ln49) would refute stronger collision/
   entropy conjecture but not TRMI(1/16) via entropy-gap bound; H<3.8226
   would threaten that route. None found.

## REMAINING BLOCKERS

### B1. Collision bound / entropy floor for all P_n (main)
Prove or refute `||p||²≤7^{-2n/3}` for all p∈P_n; implies H≥(2/3)nln7.
Linear max-atom/autocorrelation/SDP relaxations too weak; nonlinear extreme
points exist; need higher-order SOS/Lasserre, exact branch-and-bound/support
enumeration, quadratic factorizability r=p*p̃, or new entropy/polynomial
argument. w1/w4 no proof/counterexample; w4 proves n=1 bound analytically and shows naive degree-2 PSD-multiplier/SOS certificates impossible (ker(A) dim 7^n−5^n=2,24,218 gives negative quadratic −||v||² on kernel; SCS infeasible n=1,2) — need copositive/higher-degree/entropy argument.

### B2. n=2 exact global max ||p||²/min H
Samples only (≥1500 distinct vertices support21–25; minH2.846534, maxcollision
.063173156). Exhaustive vertex enumeration (Qhull 24D/49 facets) incomplete.
No exact algebraic value for best vertex. Need certify max<target or find
vertex >target.

### B3. n=3 sparse/nonuniform vertices and support classification
Random LP vertices all support125; hyperplane special support49 equality.
Supports<49 or nonuniform49-face vertices not found; whether any exists is
open. Any p∈P_3 with support<49 or nonuniform support49 would refute entropy
floor H≥ln49 (H≤ln support<ln49 or strict concavity). Random subset search
(w2) found none; no proof none exist.

### B4. Higher-order SOS / branch-and-bound / proof of bound
Level-1 SDP and autocorrelation LP too weak; need level-2+ moment/SOS or
exact vertex enumeration. No dual certificate for ||p||²≤7^{-2n/3} found.

### B5. s>u1 extension
Not attempted; u1-face floor specific. s>u1 global minimizers need entropy
gap H≥(17/16)L, L=−log m≤nlnθ; global optimality beyond KKT open.

### B6. No Θ claim
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.
Collision bound would prove TRMI(1/16) on u1 face only; no finite-only bound.

## Single most important blocker to carry forward

> **Prove or refute `||p||²≤7^{-2n/3}` for all p∈ker R_n∩Δ. All n≤4 sampled
> evidence passes (n=3 hyperplane equality 1/49); linear/moment-SDP/
> autocorrelation relaxations are strictly too weak (θ^{-n}). Need a
> genuinely nonlinear argument or exhaustive vertex enumeration/higher-order
> SOS; n=2 global optimum and n=3 sparse supports are the concrete certifiable
> targets.**
