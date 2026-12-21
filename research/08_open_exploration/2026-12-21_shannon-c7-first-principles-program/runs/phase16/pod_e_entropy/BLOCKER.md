# BLOCKER (Phase 16) — E Z identity FALSE at p2; R_rep positive all tested; uniform proof missing

**Task:** `task-117` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. Proposed identity is FALSE; actual E Z must be sequential enumeration

`Z=∏_i C_i` with `C_i=Σ q_i²` sequential conditional collisions (random over
`x,Y_<i`). Proposed `E_q[Z]=m^{-2}Σ_x p_xp_y²W_xy²` is **FALSE in general**:
p2 n2 actual `E_q[Z]=.617499500040` vs candidate `.612973524595` (diff
`.004525975445`, ~.74%). w2 fails **43/51** rows (holds 8/51: p1,p1²,p1³,
uniform n1–3,H u1,Hdef s=.6); w4 fails **11/22** rows. Other failures: p1⊗p2
actual `.4382624176` vs cand `.4350501641`; p2² `.3813056326` vs `.3757365419`;
S62 `.6121031635` vs `.6069009151`; S65 `.5945196897` vs `.5897995414`; p*
`.6525513127` vs `.6459789194`; n2 S20 `.6998449034` vs `.6952839361`;
p1²⊗p2 `.3110511776` vs `.3087713215`; K⊥ n4 actual−cand `+.00971960`.
Candidate equals **full-row collision** `E_q[Σ_yK_x(y)²]`
`=m^{-2}Σp_xp_y²W²=E_q[∏_i q_i(Y_i)]`, not the product of sums of squares.
At all observed failures actual > candidate, so `−ln(candidate)−target`
**overestimates** true `R_rep` and is not a valid substitute. w3 n=2 exact
difference `E[Z]−C_full=C1E[c2]−E[q1c2]=−Cov_{q1}(c2,q1)` per x; equality iff
covariance zero (special symmetric/product/deterministic C_i cases). Correct
general computation is prefix-tree enumeration/DP, no simple two-replica formula.

## 2. Actual Jensen collapse R_rep is positive at all tested points

`R_rep:=−ln E_q[Z]−nΛln(1/s) ≤ R2` by Jensen (`E[−lnZ]>=−ln EZ`); verified all
rows. **Minimum R_rep `+.0812512111` at H n3 u1** (EZ=.5878471828,
R2=.08125121, gap0; `c=R_rep/n=.02708374`); next H×H n6 `.16250242` (=2H),
Hdef s=.6 `.16662106` (=R2), n2 S20 s=.6 `.20374654`, p1 n1 `.20499990`,
BranchA s=.6 `.20850467`, p* `.22822529`, S62 `.23303594`, S65-search
`.24186839`, S65-original `.25151389`, p2 `.25355816`, p1² `.40999981`,
p1⊗p2 `.45855807`, p2² `.50711632`, p1³ `.61499971`, uniform n1/2/3
`.70359941/1.40719882/2.11079823`. w2 51 points any_R_rep_le_0=False;
w4 22 points all R_rep>0; w1 29 rows all positive. **No R_rep≤0 found.**
Min per n: n1 p1 `.20499990`; n2 n2 S20 s=.6 `.20374654` (u1 n2 LP_17
`.25314334`); n3 H u1 `.08125121` (s=.6 Hdef `.16662106`).

Jensen gap `R2−R_rep`: zero iff Z deterministic/constant (H,Hdef,uniform,
H×H); p1 `.05896312`; p2 `.05791058`; p1² `.11792625`; p1³ `.17688937`;
p1⊗p2 `.11687371`; p2² `.11582117`; p* `.11557578`; S62 `.05486544`; S65
`.06413093`; S20 `.05835098`; p1⁴ `.23585249` (max observed); p1²⊗p2
`.17583683`. Hierarchy `R_rep<=R2<=Rphi<=H−L`.

**Tensor/product scaling verified:** `q_{p⊗r}=q_p⊗q_r`; sequential collision
sequence concatenates; `Z_{p⊗r}=Z_pZ_r` independent ⇒ `E Z` multiplicative;
`R_rep`, R2, Rphi, Jensen gap additive. H×H `.16250242=2*.08125121`; H³
`.24375363`; H⁴ `.32500484`; p1⁴ `.81999961`; p1⁵ `1.02499952`; p1⁶
`1.22999942`; p2² `.50711632`; p2³ `.76067449`; p1²⊗p2 `.66355797`;
p1²⊗p2² `.91711613`; H⊗p1 `.28625111`; H⊗p2 `.33480937`; S20² `.40749308`;
uniform linear.

## 3. Obstruction / missing lemma / audit

- `R_rep<=R2`; Jensen gives only a lower bound on R2 via R_rep (i.e. R2≥R_rep),
  while proving `R_rep>=c n` needs an **UPPER bound** `E[Z]≤e^{−target−cn}`.
  No connection from q_x/PZ/KKT/support/global minimality to `E Z` found.
  `C_i∈[1/3,1]` gives only `Z≥3^{-n}` (lower bound ⇒ upper bound on R_rep, not
  useful); C_full diagonal lower bound `Σp_x³/m²` not sufficient; `E Z≠C_full`
  so candidate cannot be substituted. w3 exact prefix recursion:
  `G_i=C_i(prefix)·Σ_a[P_{i+1}(prefix,a)/P_i(prefix)]G_{i+1}`.
- **Missing lemma:** prove `R_rep=−ln E_q[∏C_i]−nΛln(1/s)>=c n>0` uniformly for
  window global minimizers (or R2/Rphi), via upper bound on E Z/prefix
  structure/PZ/KKT; or find certified-global candidate with R_rep≤0 (none
  tested). If uniform R_rep≥c n: R2≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0
  (H c gives β≈.02258) ⇒ conditional Θ<θ via Phase-7. If negative R_rep ever
  found only this stronger relaxation dies; R2/Rphi may survive.
- w5 PTC harness **PASS 5/5** (core.constants; pilot.Rrep_and_identity;
  candidate_table.minima; audit.phase16_member_claims; audit.phase16_inventory):
  independently enumerated E_q[∏C_i], confirmed identity failure p2, pilot
  R_rep values, R_rep≤R2, all positive, tensor scaling, member audit.
- No uniform proof, no negative R_rep, no certified-global counterexample.
  Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
  (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; no unconditional
  Theta claim; EOH out of scope.
