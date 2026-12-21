# BLOCKER (Phase 17) — new valid R_J positive all tested; no uniform inductive/coordinate proof

**Task:** `task-120` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. New valid intermediate bound R_J (Jensen per level)

`C_i=Σ q_i²` sequential conditional collisions (support≤3); by Jensen
`E[−ln C_i]>=-ln(E C_i)`, so
**`R_J:=Σ_i−ln(E C_i)−nΛln(1/s) <= R2 =Σ_i E[−lnC_i]−target`** is a **valid**
lower bound using only the mean collisions `E C_i`. Verified `R_J<=R2` all
rows (w1 32 rows, w2 53 points, w4 22, w5 19). Hierarchy
`R_rep<=R2<=R_phi<=H−L` and `R_J<=R2`; `R_J` is **not ordered** vs `R_rep`
(p2 `R_J=.23469653<R_rep=.25355816`; p* `R_J=.25273391>R_rep=.22822529`;
H/uniform/p1 equal).

**R_J positive at every tested point; no R_J<=0; minimum `+.0812512111` at
H n3 u1** (`E C=[.587847,1,1]`, R_J/n=.02708374). Pilot values: p1 n1
`.20499990`; p2 n2 `.23469653` (`E C=[.739722,.850667]`); p1² `.40999981`;
p1³ `.61499971`; p1⊗p2 `.43969643`; H s=.6 `.16662106`; uniform n1/2/3
`.70359941/1.40719882/2.11079823`; S62 s=.6 `.21074461` (`[.770136,.874110,
.929762]`); S65 `.23244166` (`[.759284,.856054,.932274]`); p*
`.25273391` (`[.831871,.859100,.890986]`); n2 S20 s=.6 `.19338871`
(`[.803039,.880569]`); BranchA s=.6 `.20850467`. Products: p1⁴ `.81999961`;
p2² `.46939306`; p1²⊗p2 `.64469634`; S20² `.38677742`; H×H `.16250242=2H`;
H³ `.24375363`; H⁴ `.32500484`; p1⁵ `1.02499952`; p1⁶ `1.22999942`; p2³
`.70408959`; H⊗p1 `.28625111`; H⊗p2 `.31594774`. Min per (n,s): n1 u1 p1
`.20499990`; n2 u1 p2 `.23469653`; n2 s=.6 S20 `.19338871`; n3 u1 H
`.08125121`; n3 s=.6 Hdef `.16662106`. w2 53 points any_R_J/R2/Rphi/Rrep≤0
all False, hierarchy all true; w1 23 direct+9 products positive; w4 22 rows
positive; no negative anywhere.

**Tensor additivity R_J additive** (verified ≤1e−12): H^{⊗m}=`m*.08125121`,
p1^k=`k*.20499990`, uniform=`n*.70359941`; positive linear all products.

## 2. Per-coordinate margins fail; prefix positive empirically only

Energy-weighted target_i=`E[a_i]ln(1/s)`; `delta_i=−ln(E C_i)−target_i`,
`Σdelta_i=R_J`: H u1 `[+.381276,−.150012,−.150012]` (sum .081251; levels 2,3
deterministic C=1 with entropy0 but energy share; cost paid at i=1); Hdef
`[+.47483,−.15410,−.15410]`; S62 `[+.17993,+.03920,−.00838]`; S65
`[+.18942,+.05580,−.01279]`; p* `[+.11786,+.08566,+.04921]` all positive;
p2 `[+.18722,+.04748]`; p1 `+.205`; S20 `[+.14278,+.05061]`. **Per-coordinate
positivity false** (6 rows have individual negative drift; equal-share margins
also negative late). **All prefix sums positive** in w4 (prefix nonpositive
list empty; p2 minprefix .187221,H .081251,S62 .179926,S20 .142777), but no
potential/KKT proof; even grouping H levels2+3 gives grouped drift `−.300024`
negative, so no termwise/grouped positive theorem.

## 3. Candidate R_full — unproved, NOT valid

`C_full:=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W²` (Phase-16 candidate; `E Z≠C_full`);
`R_full:=−ln C_full−target`. Values positive: p1 `.20499990`; p2 `.26091468`;
p1⊗p2 `.46591458`; p2² `.52182935`; H `.08125121`; uniform `.70359941/
1.40719882/2.11079823`; S62 `.24157123`; S65 `.25948500`; p* `.23834819`;
S20 `.21028498`; p1⁴ `.81999961`; H² `.16250242`; p1⁵ `1.02499952`; p2³
`.78274403`. w1: aggregate `R_full<=R2` all 32 rows within rounding, **but
per-x inequality fails at p2 11/21 x** (x=4 .9101<.9889; x=17 .9986<1.0234;
x=44 .7876<.8483; x=48 1.4846<1.5259); S20 6/20 x fail (aggregate diff
.0617962). **w3 explicit arbitrary-joint counterexample:** q1=(.9,.05,.05),
c2=(.9,.5,.5), C1=.815 gives E lnZ−ln C_full=−.056048 (R_full>R2). For
structured q from p on V2 it held on all candidates +3000 random p (worst
margin ≥5.4e−12), but no theorem. **Unproved candidate only, not valid; not
used for any proof/claim.** Not ordered vs R_J/R_rep (p2 .260915>.253558>
.234697; p* .238348>.228225 but <.252734).

## 4. Proof attempt outcome / missing lemma / audit

Tried: inductive slicing on n, coordinate-chain `H(Y|X)=Σ_i E H(q_i)`,
per-coordinate/prefix margins, potential/drift along q_i, KKT/global
minimality residuals (`W^{⊗n}p>=m1` verified on/off support ~1e−16), tensor
additivity. **No valid uniform lower bound, induction potential or
counterexample obtained.** Obstructions: no pointwise per-coordinate lower
bound (H levels2,3 deterministic negative margin); KKT alone gives no lower
bound on `E C_i`; ordinary Hessian/convexity at H fails (Phase 16); tensor
additivity only helps product points while nonlinear vertices p2,S62,S65
exist; R_J vs R_rep not ordered; H grouped deterministic drift negative;
aggregate/prefix positivity empirical only. Invalid support-`E L(a)` from
Phase 15 was not used.

**Missing lemma:** prove uniformly on window global minimizers
`R_J=Σ_i−ln(E C_i)−nΛln(1/s)>=c n>0` (valid intermediate, cleanest target),
or `R2>=c n` or `R_phi>=c n` directly, via a global cross-coordinate/prefix/
potential/KKT/induction argument; or find certified-global counterexample.
Any c>0 gives `H−L>=c n`, `TRMI(c/lnθ)>0` and conditional `Θ<θ` via Phase-7
(H R_J c=.02708374 gives β≈.02258). w5 PTC harness **PASS 5/5** (per-level
Jensen R_J≤R2; hierarchy; pilot R_J; tensor additive; audit w1–w3). Global
certification unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*,
n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional Theta claim;
EOH out of scope.
