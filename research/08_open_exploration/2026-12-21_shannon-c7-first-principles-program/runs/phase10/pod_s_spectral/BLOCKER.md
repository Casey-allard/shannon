# Pod S — Phase 10 BLOCKER (task-97, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Proof sprint: strong collision `||p||²≤7^{-2n/3}` for
P_n=ker R_n∩Δ at u1, or weak entropy gap `H≥(17/16)L_n`; vertex/character
structure, copositivity/SOS, Fourier positivity; proof or counterexample.

## PROVED/VERIFIED in Phase 10

1. Targets: L_n=nlnθ (u1); weak entropy gap H≥(17/16)nlnθ=1.27421576n;
   weak collision sufficient ||p||²≤θ^{-17n/16} (n1 .2796502,n2 .07820423,
   n3 .0218698); strong collision n2 .0746797084,n3 1/49,n4 7^{-8/3}=.00557705884.
   All known points pass weak targets; p_H n=3 saturates strong collision
   1/49 and H=2ln7, smallest known entropy-gap margin +.069173.
2. **Allowed Fourier subgroups n=3:** exactly 8 projective lines
   (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4), 0 planes
   ⇒ uniform subgroup-code minimizers are 56 affine hyperplane cosets
   (support49, H=ln49, collision=1/49 equality); mixtures collision≤1/49,
   H≥ln49; span at most 55 of 218 face dimensions. P_n much larger than
   linear-code sector.
3. **p_H isolated under single swaps:** all 49×294=14,406 supports
   (H\{x})∪{y} tested, 0 feasible nonnegative solutions; rank A_H=49 full.
4. **Max-atom LP n=3:** max p0=θ^{-3}=.0273843 attained support125 vertex
   H=4.5090215 collision .01282238<1/49. Thus p_x≤1/49 is FALSE at n=3;
   only p_x≤θ^{-n} holds. This vertex still passes both bounds.
   **n=2:** max p0=θ^{-2}=.09085197 at support-24 vertex H=2.9744604
   collision .0571025<.0746797. Max-atom entropy fill bound n=2
   H≥2.40164894>L2=2.39852378 by .003125 but <(17/16)L2=2.54843151.
   Max-atom alone cannot prove +6.25% gap (θ^n atoms at θ^{-n}+tiny tail has
   H→nlnθ).
5. Vertex/support: entropy min at vertex, support≤5^n, known minimal supports
   n1=5,n2=21,n3=49; nonlinear vertices exist; Alon–Füredi not exhaustive.
6. No counterexample n≤4 (n2 samples minH2.846534 maxcoll.063173;
   n3 random H≥4.43, ascent best .01432-.01562<p_H equality; n4 structured
   products pass).
7. Degree-2 copositive S+N SDP (n=2) corrected (w1,w5): minimize
   c=−b^TMb subject to S+N=−I−A^TMA, S⪰0,N≥0. Minimal feasible c:
   SCS .0908519722814, CLARABEL .0908519729058, matching θ^{-2}=
   .0908519722822; infeasible at target .0746797. Too weak, recovers only
   max-atom θ^{-n}. Literal maximization of c is trivial/unbounded
   (M=−λbb^T,S=0,N=−I+λ11^T gives c=λ), which caused earlier "unbounded"
   reports. Naive degree-2 PSD-multiplier SOS impossible on ker A
   (dim7^n−5^n=2,24,218, quadratic −||v||²<0). Phase9 n2 relaxations
   (level1 SDP .0908520, autocorr LP .09085197, majorization .09079528,
   max atom .09085197) all >target .0746797.

## REMAINING BLOCKERS

### B1. Strong collision/entropy floor for all P_n (main)
Prove/refute ||p||²≤7^{-2n/3} for all p∈P_n. All n≤4 sampled evidence
passes; n3 p_H equality. Lower bounds from linear/moment/autocorrelation/
max-atom relaxations stop at θ^{-n}=.09085 n2 >target .07468. Need genuinely
nonlinear/copositive (correctly normalized)/higher-degree SOS/entropy/support
argument. No proof/counterexample.

### B2. Weak entropy gap H≥(17/16)L_n or weak collision ||p||²≤θ^{-17n/16}
Weaker target; all known points pass with margins (p_H H−17/16L=+.069173).
Max-atom fill bound n2 2.40165<2.54843; no proof. Could be easier route to
TRMI(1/16) on u1 face (H≥17/16 L ⇒ R≥1/16? From R≥H/L−1 ≥1/16 yes since
I_q≤L; so weak entropy gap suffices for R≥1/16).

### B3. n=2 global certification
Max ||p||² (sampled .063173<.074680) and min H (2.846534) not certified;
Qhull/vertex enumeration incomplete; all relaxations too weak.

### B4. n=3 support classification / sparse vertices
Any p∈P_3 with support<49 or nonuniform support49 refutes entropy floor;
p_H isolated under single swaps; supports<49 not found; existence/nonexistence
open. Max-atom vertex support125 H4.509.

### B5. Higher-degree copositive/SOS
Degree-2 S+N SDP minimum c=θ^{-2}=.0908519723 (n2) above target .0746797;
degree-2 PSD impossible; degree≥4 SOS/copositive and multi-multiplier
hierarchies untested. No certificate.

### B6. s>u1 and Θ claim
s>u1 extension not attempted; u1 face floor specific; s>u1 needs H≥(17/16)L
with L=−log m≤nlnθ. Corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only Θ claim.

## Single most important blocker to carry forward

> **Prove or refute weak `||p||²≤θ^{-17n/16}` (⇒ H≥(17/16)L_n ⇒ R≥1/16 on
> u1 face) or strong `||p||²≤7^{-2n/3}` for all p∈ker R_n∩Δ. Max-atom/
> moment/autocorrelation relaxations are too weak; p_H n=3 saturates strong
> target/equality and is isolated under single swaps; nonlinear vertices
> exist. Need a correctly normalized copositive/higher-degree SOS or a new
> entropy/support/character argument.**
