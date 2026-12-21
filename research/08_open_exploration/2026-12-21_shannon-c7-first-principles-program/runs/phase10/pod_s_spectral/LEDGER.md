# Pod S — Phase 10 LEDGER (task-97, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, FALSIFIED, OPEN, UNBOUNDED. All writes
under `runs/phase10/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| X1 | Target thresholds | VERIFIED | L_n=nlnθ (u1); weak H≥(17/16)L_n=1.27421576n; weak collision ||p||²≤θ^{-17n/16}: n1 .2796502,n2 .07820423,n3 .0218698; strong collision 7^{-2n/3}: n1 .2732759,n2 .07467971,n3 .02040816=1/49,n4 .00557706. All known points pass weak targets; p_H n3 saturates strong collision/H floor; smallest known entropy-gap margin +.069173. |
| X2 | **Allowed Fourier subgroups n=3** | VERIFIED (w2) | exactly 8 projective lines: (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4); 0 allowed planes ⇒ uniform subgroup-code minimizers =56 affine hyperplane cosets support49 H=ln49 collision=1/49 equality; mixtures collision≤1/49 H≥ln49; span ≤55 of 218 face dims. |
| X3 | p_H isolation under single swaps | VERIFIED negative (w2) | all 49×294=14,406 supports S=(H\{x})∪{y}, solve A_S p=b: 0 feasible nonnegative; rank A_H=49 full; removing points from H alone infeasible. p_H isolated among size49 supports by single swaps. |
| X4 | Max-atom LP n=3 | VERIFIED (w2) | max p0=θ^{-3}=.02738429342 attained support125 vertex H=4.5090215 collision .01282238<1/49. p_x≤1/49 FALSE at n3; only p_x≤θ^{-n} true. Vertex passes collision/entropy. |
| X5 | Max-atom LP n=2 and fill entropy bound | VERIFIED (w2,w3) | max p0=θ^{-2}=.0908519723 at support24 vertex H=2.9744604 collision .05710253<.0746797. Fill k=11 at max +remainder gives H≥2.40164894>L2=2.39852378 by .003125 but <(17/16)L2=2.54843151. Max-atom alone cannot give +6.25% gap (θ^n atoms at θ^{-n}+tiny tail H→nlnθ). |
| X6 | Vertex/support structure | VERIFIED (w4; Phase8 w3) | entropy min at vertex; support≤5^n; known minimal supports n1=5,n2=21,n3=49; nonlinear vertices exist; Alon–Füredi only linear codes; no support lower bound beyond known. |
| X7 | n≤4 counterexample search | NEGATIVE (w2 + Phase8/9) | n2 4000+ samples minH2.846534 maxcollision .06317316<.0746797; n3 random H≥4.43, ascent 13 starts best .01432-.01562 H4.3485-4.4138, best p_H equality; n4 structured products pass (p1^4 .002840, p2c^2 .003762, p2e^2 .003675 <target .005577). No counterexample. |
| X8 | Weak collision sufficient target | VERIFIED implication (w4) | ||p||²≤θ^{-17n/16} ⇒ H≥H2≥(17/16)nlnθ ⇒ (u1 face I_q≤L) R≥H/L−1≥1/16. Known points margins: n1 .230851<.279650; n2 .063173<.078204; n3 p_H .020408<.021870. Open proof. |
| X9 | Copositive S+N SDP n=2 (lead/w1/w5) | **TOO WEAK: c_min=θ^{-2}** | Correct optimization minimizes c=-b^TMb s.t. S+N=-I-A^TMA, S⪰0,N≥0. SCS c_min .0908519722814, CLARABEL .0908519729058 = θ^{-2}=.0908519722822 (~6e-10); infeasible at target .0746797084. Recovers only max-atom θ^{-n}; not collision proof. Literal max c is trivial/unbounded: M=-λbb^T,S=0,N=-I+λ11^T gives c=λ (λ≥1) — explains earlier w1 "unbounded" JSON (objective-direction bug). Lead "infeasible at target" correct for fixed c=target. |
| X10 | Naive degree-2 PSD SOS | FALSIFIED (Phase9 w4) | C0−||p||²=p^T(−I+A^THA)p+const with −I+A^THA⪰0 impossible: ker A dim7^n−5^n=2,24,218; nonzero v∈ker A gives −||v||²<0; SCS infeasible n1,2. |
| X11 | Phase9 n2 relaxations | VERIFIED too weak | level1 moment SDP .0908520328; PD autocorrelation LP .0908519723; pair majorization .0907952843; max atom .0908519723; all > target .0746797084. Need higher degree/nonlinear. |
| X12 | **Strong collision ||p||²≤7^{-2n/3} all P_n** | **OPEN** | no proof; no counterexample; main missing theorem. |
| X13 | **Weak entropy gap H≥(17/16)L_n / weak collision** | **OPEN** | no proof; all known pass; n2 max-atom fill bound short 2.40165<2.54843; would imply R≥1/16 on u1 face. |
| X14 | n=2 global certification | OPEN | samples only; Qhull incomplete; relaxations too weak. |
| X15 | n=3 sparse supports <49/nonuniform49 | OPEN | not found; p_H isolated under single swaps; any would refute entropy floor. |
| X16 | s>u1 extension | OPEN/not attempted | face-specific; s>u1 needs H≥(17/16)L with L≤nlnθ. |
| X17 | w5 audit | PASS (two caveats) | verify_phase10_audit.json pass true; copositive SDP min c=θ^{-2} above target (target infeasible), w2 max atom/isolation/allowed hyperplanes, n3 p_H exact equality, n2/n3 counterexample checks; caveats: CLARABEL solver-error at low c in lead setup, literal max c unbounded/trivial. Discrepancies flagged and recorded. |
| X18 | No Θ claim | VERIFIED | corridor unchanged 3.2588407547461085≤Θ(C7)≤3.3176672073940954; weak/strong targets would imply R≥1/16 on u1 face only. |

## One-line Phase-10 outcome
Strong collision and weak entropy-gap targets remain OPEN; no proof, no
counterexample n≤4. New: 8 allowed lines/0 planes/56 coset minimizers, p_H
isolated under single swaps, n3 max atom .027384>1/49 at support125 vertex
H4.509, n2 max atom H2.97446, fill entropy bound 2.40165<2.54843. Copositive
S+N formulation unbounded (not a certificate); need corrected higher-degree/
nonlinear argument. Corridor unchanged.
