# Pod S — PHASE 10 RESULTS (task-97, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase10/pod_s_spectral/`. **Status:** Phase-10 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..9 inputs read-only.

**Task:** proof sprint on u1-face collision `||p||²≤7^{-2n/3}` for
`P_n=ker R_n∩Δ`, or weaker entropy gap `H≥(17/16)L_n`; use vertex/character
structure, copositivity/SOS, Fourier positivity; proof or counterexample.

**Result:** **no proof and no counterexample** for either target; vertex/
character structure gives new obstructions and isolation results; naive
copositive S+N SDP did not yield a valid certificate. Both bounds remain OPEN.

---

## 1. Setup and targets

u1=1/(2cos(π/7))=.5549581320873712; θ=7/(1+2u1)=3.3176672073940954;
W_u1 zero modes freqs {3,4}; P_n=ker R_n∩Δ={p≥0,Σp=1,\hat p(ξ)=0
∀ξ∈B^n\{0}}, B={0,±1,±2}; rank5^n−1, face dim7^n−5^n. p_x≤θ^{-n};
H≥nlnθ=L_n (at u1). Targets:
- strong collision `||p||²≤7^{-2n/3}` ⇒ H≥H2≥(2/3)nln7 (entropy floor);
- weak entropy gap `H≥(17/16)L_n=(17/16)nlnθ=1.27421576n`;
- **weak collision sufficient target** (w4): `||p||²≤θ^{-17n/16}`
  (n1 .2796502, n2 .0782042, n3 .0218698) ⇒ H≥(17/16)L_n.
Known points pass weak targets with margins; p_H n=3 saturates strong
collision `1/49=7^{-2}`, H=2ln7=3.89182030; smallest known entropy-gap margin
`H−(17/16)L=+.069173` at p_H. n=4 strong target corrected
`7^{-8/3}=.00557705884`.

## 2. New structural/certification findings (w2, w3, w4)

- **Allowed Fourier subgroups at n=3 (w2):** exactly **8 allowed projective
  lines** `(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`
  and **0 allowed planes**. Hence uniform subgroup-code minimizers are exactly
  the **56 affine hyperplane cosets** (support49), all with H=ln49,
  collision=1/49 equality. Mixtures have collision≤1/49 (convexity), H≥ln49
  (concavity); they span at most a **55-dimensional subpolytope of the
  218-dimensional face** — P_n is much larger than the linear-code sector.
- **p_H isolation under single swaps (w2):** tested all `49×294=14,406`
  supports `S=(H\{x})∪{y}`; solved A_S p=b; **0 feasible nonnegative
  solutions**. Removing points from H alone is infeasible since rank A_H=49
  full. p_H is isolated among size-49 supports under single-point exchange.
- **Max-atom LP n=3 (w2):** max p_0=θ^{-3}=.02738429342 attained at a
  support-125 vertex with H=4.5090215, collision .01282238<1/49. So the
  pointwise bound p_x≤1/49 is **false** at n=3 (only p_x≤θ^{-n}=1/27.38 is
  true); this max-atom vertex still passes collision/entropy.
- **Max-atom LP n=2 (w2,w3):** max p_0=θ^{-2}=.0908519723 at support-24
  vertex with H=2.9744604, collision .05710253<target .0746797. Max-atom
  entropy bound (w3): fill k=11 atoms at max + remainder gives lower
  H≥2.40164894 > L_2=2.39852378 by .003125 (refines H≥L_n) but
  **< (17/16)L_2=2.54843151**; max-atom alone cannot prove the weak gap
  (w4: distributions with θ^n atoms at θ^{-n} plus infinitesimal tail have
  H→nlnθ; need second-moment/tail constraint).
- **Vertex/support structure (w4):** entropy min at a vertex; support≤5^n;
  known minimal supports n1=5, n2=21, n3=49; nonlinear vertices exist (n2
  support21 nonuniform); linear Alon–Füredi not exhaustive. No lower bound on
  support beyond these known constructions.
- **n=2/n=3/n=4 searches:** no counterexample. n2 4000+ samples minH2.846534
  maxcollision .063173156<.0746797; n3 random H≥4.43, collision ascent from
  13 starts best .01432–.01562 H4.3485–4.4138, best remains p_H; n4 structured
  products pass (p1^4 .002840<.005577, p2c^2 .003762, p2e^2 .003675).
- **Weak collision n=2 threshold θ^{-17·2/16}=θ^{-17/8}=.07820423** vs sampled
  max .06317316; n1 .230851<.279650; n3 p_H .020408<.021870. All known points
  satisfy weak targets.

## 3. Copositive/SOS attempts — no valid certificate

- **Degree-2 copositive S+N SDP (n=2) — corrected result (w1,w5):** real
  character matrix A (25×49, rank25), `Ap=b=e0`; `C=S+N` (S PSD, N entrywise
  nonnegative) with single quadratic multiplier, identity `S+N=-I-A^TMA`,
  `b^T M b=-c`. `c=-b^TMb` is an **upper** bound, so the SDP must **minimize
  c** (`Minimize(-b^TMb)`). **Minimal feasible c:** SCS
  `0.0908519722814`, CLARABEL `0.0908519729058`, matching `θ^{-2}=
  0.0908519722822` (~6e-10); SCS/CLARABEL infeasible at c≤target
  `.0746797084` (CLARABEL solver-error at low c in lead setup). Thus the
  degree-2 S+N copositive relaxation is **too weak** at n=2 and recovers only
  the max-atom bound `θ^{-n}` (`θ^{-2}>target`); no collision proof. The
  earlier "unbounded" JSON was an objective-direction bug: literally
  maximizing c with `M=−λbb^T,S=0,N=−I+λ11^T` gives c=λ unbounded/trivial
  (w5). The earlier lead note "infeasible at target" is correct for fixed
  c=target, but the relaxation's minimum c is θ^{-2}, above target.
- **Naive degree-2 PSD-multiplier SOS impossible (Phase9 w4, re-used):**
  `C0−||p||²=p^T(−I+A^THA)p+const` with `−I+A^THA⪰0` fails on nonzero
  `v∈ker A` (dim7^n−5^n=2,24,218): quadratic form `−||v||²<0`. SCS infeasible
  n=1,2.
- **Previous n=2 relaxations all too weak (Phase9):** level-1 moment SDP
  .0908520328; PD autocorrelation LP .0908519723; pair majorization
  .0907952843; max atom .0908519723; all > .0746797084. No higher-degree
  SOS/copositive certificate found (w1,w4).
- **Equation `W^{⊗n}p=θ^{-n}1`:** gives
  `||p||²=θ^{-n}−offdiag_energy`; no simple spectral/Cauchy lower bound on
  offdiag energy found (W kills zero modes). Unknown.

## 4. Verdict and open problems

- **VERIFIED:** target thresholds; n1 collision bound (Phase9) and weak-target
  margins; n3 hyperplane exact equality and isolation under single swaps;
  exactly 8 allowed lines/0 planes/56 cosets; max-atom LP n2/n3 values and
  their entropy/collision; w2 single-swap no go; w1 copy of copositive SDP is
  unbounded (no valid certificate); all known n≤4 samples pass both targets;
  no counterexample.
- **OPEN:** prove strong collision `||p||²≤7^{-2n/3}`, weak collision
  `||p||²≤θ^{-17n/16}`, or weak entropy gap `H≥(17/16)L_n`;
  n=2 global cert; n=3 supports<49/nonuniform49 classification; higher-degree
  copositive/SOS; nonlinear entropy/support inequality; s>u1.
- **No proof and no counterexample.** Corridor unchanged; no finite-only Θ
  claim.

## 5. Files

`PHASE10_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/` (copositive probe scripts/outputs),
`w1_copos_cert/`, `w2_counterexample_search/`, `w3_n2_cert/`,
`w4_proof_structure/`, `w5_phase10_audit/`. Each worker dir has README,
submission, scripts, outputs.
