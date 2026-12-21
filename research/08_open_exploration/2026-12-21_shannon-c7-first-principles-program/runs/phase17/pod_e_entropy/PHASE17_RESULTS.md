# PHASE 17 RESULTS — Pod E: new valid Jensen bound R_J positive all tested; no uniform inductive proof

**Program:** Shannon C7 first-principles program · **Phase:** 17 (goal round 16)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-120`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; lab/exact where
marked.

## 0. Bottom line

1. **No uniform inductive/coordinate-chain proof of `R_phi>=c n`, `R2>=c n`,
   or `R_J>=c n` obtained; no certified counterexample.** Positive margins
   persist at all tested points. Invalid support-`E L(a)` from Phase 15 was not
   used.
2. **New valid intermediate bound `R_J`: by Jensen at each level,
   `E[−ln C_i]>=-ln(E C_i)`, hence `R_J:=Σ_i−ln(E C_i)−nΛln(1/s)<=R2` is a
   valid lower bound** (uses only mean conditional collisions `E C_i`).
   Verified `R_J<=R2` all rows (w1 32 rows, w2 53 points, w4 22, w5 19).
   **`R_J` is positive at every tested point; minimum `+.0812512111` at
   H n3 u1** (E C=[.587847,1,1], R_J/n=.02708374); no `R_J<=0` found.
   `R_J` is **not ordered** against `R_rep`: p2 `R_J=.23469653<R_rep=
   .25355816`; p* `R_J=.25273391>R_rep=.22822529`; H/uniform/p1 equal;
   both are valid lower bounds of R2.
3. **Pilot R_J values (all positive):** p1 n1 `.20499990` (E C=[.709737]);
   p2 n2 `.23469653` ([.739722,.850667]); p1² `.40999981`; p1³ `.61499971`;
   p1⊗p2 `.43969643`; H u1 **`.08125121`** (min); H s=.6 `.16662106`;
   Hdef `.16662106`; uniform n1/2/3 `.70359941/1.40719882/2.11079823`;
   S62 s=.6 `.21074461` ([.770136,.874110,.929762]); S65 `.23244166`
   ([.759284,.856054,.932274]); p* `.25273391` ([.831871,.859100,.890986]);
   n2 S20 s=.6 `.19338871` ([.803039,.880569]); BranchA s=.6 `.20850467`.
   Products: p1⁴ `.81999961`; p2² `.46939306`; p1²⊗p2 `.64469634`;
   S20² `.38677742`; H×H `.16250242=2H`; H³ `.24375363`; H⁴ `.32500484`;
   p1⁵ `1.02499952`; p1⁶ `1.22999942`; p2³ `.70408959`; H⊗p1 `.28625111`;
   H⊗p2 `.31594774`.
4. **Min R_J per (n,s):** n1 u1 p1 `.20499990`; n2 u1 p2 `.23469653` (u1
   LP min? p2); n2 s=.6 S20 `.19338871`; n3 u1 H `.08125121`; n3 s=.6 Hdef
   `.16662106`. Min no-negative search w2 53 points any_R_J_le_0=False,
   any_R2/Rphi/R_rep_le_0=False, hierarchy all true; w4 22 rows min H;
   w1 23 direct +9 products all positive. S65-search R_J `.22620079`.
5. **Tensor/product additivity R_J additive** (verified ≤1e−12):
   H^⊗m `m*.08125121`, p1^k `k*.20499990`, uniform `n*.70359941`; positive
   linear all m. R_J≤R2; R_rep≤R2≤Rphi≤H−L.

## 1. Per-coordinate margins and failed pointwise proof

Energy-weighted target share `target_i=E[a_i]ln(1/s)`, margin
`delta_i=−ln(E C_i)−target_i`, `Σdelta_i=R_J` (w3/w4):
- H u1: `delta=[+.381276,−.150012,−.150012]`, sum `.081251` (levels i=2,3
  deterministic C_i=1, entropy 0 but carry energy share; cost paid at i=1).
- Hdef s=.6: `[+.47483,−.15410,−.15410]`, sum `.166621`.
- S62: `[+.17993,+.03920,−.00838]`, sum `.210745` (last row negative).
- S65: `[+.18942,+.05580,−.01279]`, sum `.232442` (last negative).
- p*: `[+.11786,+.08566,+.04921]`, sum `.252734` (all positive).
- p2: `[+.18722,+.04748]`, sum `.234697`; p1 `+.205000`.
- S20: `[+.14278,+.05061]`, sum `.193389`.
**Per-coordinate positivity fails** (6 rows have individual negative drift;
H is extreme). Equal-share margins also negative on late deterministic rows.
However **all prefix sums of delta remain positive** in w4 (prefix nonpositive
list empty; e.g. p2 minprefix `.187221`, H minprefix `.081251`, S62 minprefix
`.179926`, S20 `.142777`). This suggests a global/prefix potential, but **no
potential/induction inequality was proved**; w4 notes even grouping H levels
2+3 gives grouped drift `−.300024` negative, so no termwise/grouped positive
theorem either.

## 2. Candidate “full-row collision” bound R_full (empirical only, NOT proved valid)

`C_full:=E_q[Σ_y K_x(y)²]=m^{-2}Σp_x p_y²W²` (the Phase-16 candidate formula;
`E Z≠C_full`). Consider `R_full:=−ln C_full−target`. Values all positive:
p1 `.20499990`; p2 `.26091468`; p1⊗p2 `.46591458`; p2² `.52182935`; H
`.08125121`; uniform `.70359941/1.40719882/2.11079823`; S62 `.24157123`;
S65 `.25948500`; p* `.23834819`; S20 `.21028498`; p1⁴ `.81999961`;
H² `.16250242`; p1⁵ `1.02499952`; p2³ `.78274403`. w1: aggregate
`R_full<=R2` holds all 32 rows (within rounding), **but per-x inequality
`Σ_i E[−ln C_i|X=x]>=−ln R_x` FAILS at p2 for 11/21 x** (e.g. x=4 .9101<.9889;
x=17 .9986<1.0234; x=44 .7876<.8483; x=48 1.4846<1.5259). No proof of
aggregate validity; **treat as unproved candidate only, not a valid lower
bound**; if it failed would kill only itself. It is not ordered vs R_J/R_rep
(p2 R_full .260915>R_rep .253558>R_J .234697; p* .238348>R_rep but <R_J).
**w3 explicit arbitrary-joint counterexample to R_full≤R2:** q1=(.9,.05,.05), c2=(.9,.5,.5), C1=.815 gives E lnZ−ln C_full=−.056048 (fails). For structured q from p on V2 it held on all candidates plus 3000 random p (worst margin ≥5.4e−12), but no theorem. Not used for any proof/claim.

## 3. Proof-attempt outcome / obstruction

- Tried: inductive slicing on n, coordinate-chain decomposition
  `H(Y|X)=Σ_i E H(q_i)`, per-coordinate/prefix margins, potential/drift along
  q_i, KKT/global minimality residuals (`W^{⊗n}p>=m1` verified on/off support
  ~1e−16), tensor additivity. **No valid uniform lower bound or induction
  potential obtained.**
- Obstructions: no pointwise per-coordinate lower bound (H levels 2,3
  deterministic with negative equal/share margins); KKT alone gives no lower
  bound on conditional collisions `E C_i`; ordinary convexity/Hessian at H
  fails (Phase 16); tensor additivity only helps on product points, while
  nonlinear vertices S62/S65/p2 exist; R_J vs R_rep not ordered so no single
  Jensen collapse dominates. Aggregate/prefix positivity at known points is
  empirical.
- **Missing lemma:** prove uniformly on window global minimizers either
  (i) `R_J=Σ_i−ln(E C_i)−nΛln(1/s)>=c n>0` (valid intermediate, cleanest
  target), or (ii) `R2>=c n` or `R_phi>=c n` directly, via a global
  cross-coordinate/prefix/potential/KKT/induction argument; or find a
  certified-global counterexample. Any c>0 gives `H−L>=c n`, `TRMI(c/lnθ)>0`
  and conditional `Θ<θ` via Phase-7 (H R_J c=.02708374 gives β≈.02258). All
  conditional/unproved; no unconditional Theta bound.
- w5 PTC harness **PASS 5/5** (per-level Jensen R_J≤R2 verified; hierarchy;
  pilot R_J; tensor additive; audit w1–w3). w2 53 points no negative; w4 22
  rows min H .081251, prefix positive, 6 individual negative drifts.
  Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
  (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
