# Phase 10 lead notes — u1-face collision bound proof sprint

Pod `c7-pod-s`, task-97, tree-6be26c8968d658d3. Targets: strong collision
||p||²≤7^{-2n/3} for p∈P_n=ker R_n∩Δ at u1; weak entropy gap
H≥(17/16)L_n, L_n=nlnθ; sufficient weak collision ||p||²≤θ^{-17n/16}
(known margins n1 .230851<.279650, n2 .063173<.078204, n3 p_H .020408<.021870).
p_H n3 saturates strong collision 1/49 and H=2ln7; H−17/16L=+.069173.

## Outcome
No proof and no counterexample; all known n≤4 samples pass weak/strong targets.
Corridor unchanged.

## New structural/cert findings
- w2: allowed Fourier subgroups n3 exactly 8 projective lines
  (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4), 0
  planes ⇒ 56 affine hyperplane cosets support49 H=ln49 collision1/49
  equality; mixtures collision≤1/49 H≥ln49; span≤55 of 218 dims.
- w2: p_H isolated under single swaps: 14406 supports (H\{x})∪{y}, 0
  feasible nonnegative; rank A_H=49.
- w2: max-atom LP n3 =θ^{-3}=.02738429342 at support125 vertex H4.5090215
  collision .01282238<1/49 ⇒ p_x≤1/49 FALSE at n3; only θ^{-n}. n2
  max-atom θ^{-2}=.0908519723 at support24 vertex H2.9744604 collision
  .05710253.
- w3: max-atom fill entropy bound n2: k=11, r=.0006283049 ⇒
  H≥2.40164894>L2=2.39852378 by .003125 but <17/16L2=2.54843151. No proof
  weak gap; max-atom alone cannot (+6.25% needs tail/second moment).
- w4: weak target ||p||²≤θ^{-17n/16} suffices; max-atom obstruction;
  vertices support≤5^n, known minimal supports 5,21,49; nonlinear vertices
  exist; no support lower bound; equation ||p||²=θ^{-n}−offdiag no simple
  bound.
- Samples: n2 minH2.846534 maxcoll .06317316; n3 random H≥4.43, ascent best
  .01432-.01562, best p_H; n4 products pass target .00557706.

## Copositive SDP corrected (w1,w5)
Degree-2 S+N single-multiplier n2: minimize c=-b^TMb s.t.
S+N=-I-A^TMA, S⪰0,N≥0. SCS c_min .0908519722814; CLARABEL
.0908519729058; equals θ^{-2}=.0908519722822 (~6e-10); infeasible at target
.0746797084. Too weak, recovers max-atom. Literal max c trivial/unbounded:
M=-λbb^T,S=0,N=-I+λ11^T gives c=λ≥1. Earlier "unbounded" report was
objective-direction bug; earlier "infeasible at target" is correct fixed-c
statement, corrected relaxation minimum c=θ^{-2}. No higher-degree SOS/
copositive certificate; degree2 PSD multiplier impossible on ker A
(dim2,24,218, quadratic -||v||²).

## Open
Strong collision/entropy floor; weak H≥17/16 L_n; n2 global cert; n3
supports<49/nonuniform49; higher-degree normalized copositive/SOS; s>u1;
no Θ claim.
