# PHASE 16 RESULTS — Pod E: Jensen collapse R_rep positive at all tested; proposed E Z identity FALSE at p2

**Program:** Shannon C7 first-principles program · **Phase:** 16 (goal round 15)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-117`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs; exact/certified
where marked else lab/numeric.

## 0. Bottom line

1. **Proposed identity `E_q[Z]=m^{-2}Σ_x p_xp_y²W_xy²` is FALSE in general**
   (`Z=∏_i C_i`, `C_i=Σ q_i²` sequential conditional collisions). Verified
   counterexample at **p2 n2**: actual `E_q[Z]=.617499500040`, candidate
   `.612973524595` (diff `.004525975445`, ~.74%). w2: identity fails at
   **43/51** tested points (holds 8/51: p1,p1²,p1³,uniform n1–3,H u1,Hdef
   s=.6); w4: fails at 11/22 rows. Candidate equals **full-row collision**
   `E_q[Σ_yK_x(y)²]` (also `E_q[∏_i q_i(Y_i)]`), not the product of sequential
   collisions. At all observed failures **actual > candidate** (w1), so
   `−ln(candidate)−target` overestimates `R_rep` and is not a valid substitute.
2. **Actual Jensen collapse `R_rep:=−ln E_q[Z]−nΛln(1/s) ≤ R2` is positive at
   every tested point** (w2 51, w4 22, w1/w5/pilot). **No R_rep≤0 found.**
   **Minimum R_rep `+.0812512111` at H n3 u1** (E Z=.5878471828, R2=.08125121,
   Jensen gap 0; c=R_rep/n=.02708374); next H×H n6 `.16250242`, Hdef s=.6
   `.16662106`, n2 S20 s=.6 `.20374654`, p1 `.20499990`, p2 `.25355816`,
   S62 `.23303594`, S65 `.25151389`, p* `.22822529`, uniform n1–3
   `.70359941/1.40719882/2.11079823`.
3. **No uniform proof of `R_rep>=c n` (or R2/Rphi) obtained; no certified
   counterexample.** R_rep positivity at tested points is empirical only.
   If uniform `R_rep>=c n>0` were proved, then `R2>=c n` and `H−L>=c n` ⇒
   `TRMI(c/lnθ)>0` ⇒ conditional `Θ<θ` via Phase-7 (H c gives β≈.02258).
   If a negative R_rep point existed, it would kill only this stronger Jensen
   relaxation; R2/Rphi might survive (not a refutation of TRMI).
4. **Tensor/product scaling exact:** q_{p⊗r}=q_p⊗q_r; sequential collision
   sequence concatenates; `Z_{p⊗r}=Z_pZ_r` independent ⇒ `E Z` multiplicative,
   `R_rep`, R2, Rphi and Jensen gap additive. Verified H×H `R_rep=.16250242=2H`;
   H³ `.24375363`; H⁴ `.32500484`; p1⁴ `.81999961`; p1⁵ `1.02499952`; p1⁶
   `1.22999942`; p2² `.50711632`; p2³ `.76067449`; p1²⊗p2 `.66355797`;
   p1²⊗p2² `.91711613`; H⊗p1 `.28625111`; H⊗p2 `.33480937`; S20² `.40749308`;
   uniform linear.

## 1. Pilot / actual R_rep table

| point | actual E Z | R_rep | R2 | Jensen gap R2−R_rep | candidate identity? |
| :--- | :--- | :--- | :--- | :--- | :--- |
| p1 n1 | .7097372833 | **+.20499990** | .26396303 | .05896312 | holds |
| p2 n2 | .6174995000 | **+.25355816** | .31146875 | .05791058 | **FAILS** (cand .6129735246) |
| p1² | .5037270113 | +.40999981 | .52792605 | .11792625 | holds |
| p1³ | .3575138405 | +.61499971 | .79188908 | .17688937 | holds |
| p1⊗p2 | .4382624176 | +.45855807 | .57543177 | .11687371 | FAILS (cand .4350501641) |
| p2² | .3813056326 | +.50711632 | — | .11582117 | FAILS (cand .3757365419) |
| H u1 | .5878471828 | **+.08125121** (min) | .08125121 | 0 | holds |
| H s=.6 | .5331606379 | +.16662106 | .16662106 | 0 | holds |
| H×H n6 | .34556431 | +.16250242 | .16250242 | 0 | holds (product) |
| uniform n1/2/3 | .36299394/.13176460/.04782975 | +.70359941/+1.40719882/+2.11079823 | same | 0 | holds |
| S62 s=.6 | .6121031635 | +.23303594 | .28790137 | .05486544 | FAILS (cand .6069009151) |
| S65-orig s=.6 | .5945196897 | +.25151389 | .31564481 | .06413093 | FAILS (cand .5897995414) |
| p* s=.6 | .6525513127 | +.22822529 | .34380106 | .11557578 | FAILS (cand .6459789194) |
| n2 S20 s=.6 | .6998449034 | +.20374654 | .26209752 | .05835098 | FAILS (cand .6952839361) |
| p1⁴ | .2537409019 | +.81999961 | — | .23585249 (max gap) | holds |
| K⊥ n4 | — | positive | — | — | FAILS (actual−cand +.00971960) |

Min R_rep per n: n1 p1 `.20499990`; n2 n2 S20 s=.6 `.20374654` (u1 n2
min LP_17 `.25314334`); n3 H u1 `.08125121` (s=.6 Hdef `.16662106`). Other
positive values: BranchA s=.6 `.20850467`; p1²⊗p2 `.66355797`; S20² `.40749308`.

## 2. Identity / theory details (w3 + lead + w5)

- Candidate `m^{-2}Σp_xp_y²W² =Σ_xp_xΣ_yK_x(y)²` is the expected **full-row
  collision** `E_q[Σ_yK_x(y)²]` (equivalently `E_q[∏_i q_i(Y_i)]`, product of
  conditional probabilities along the true path). Actual `Z=∏_i C_i` is the
  product of **sums of squares** `C_i=Σ q_i²`; these differ for n≥2 unless
  `C_i` are deterministic/constant or q product-symmetric. w3 n=2:
  `E[Z]=C_1E[c_2(X_1)]`, full-row collision `=E[q_1(X_1)c_2(X_1)]`, difference
  `=−Cov_{q_1}(c_2,q_1)`.
- Equality cases: n=1; p1 powers (product q); H u1/Hdef (C2=C3=1,C1 constant);
  uniform stationary (C_i=.362994 constant); H×H.
- Failures all have actual E Z > candidate, so candidate-based
  `−ln(candidate)−target` is larger than true R_rep (not a valid lower bound).
- Jensen `E[−ln Z]>=−ln E Z` ⇒ `R_rep<=R2`; verified all rows. Hierarchy
  `R_rep<=R2<=Rphi<=H−L`. Jensen gap zero iff Z deterministic/constant; max
  observed gap `.23585249` at p1⁴; p2 `.05791058`, p1 `.05896312`, p*
  `.11557578`, p2² `.11582117`, p1²⊗p2 `.17583683`.
- Tensor additivity: `Z_{p⊗r}=Z_pZ_r` independent, E Z multiplicative; R_rep,
  R2, Rphi, Jensen gap additive; verified to ≤2.6e−14.

## 3. Status / missing lemma / audit

**No uniform proof of `R_rep>=c n>0` (or R2/Rphi) obtained; no negative R_rep;
no certified-global counterexample.** The proposed closed-form identity for
E Z is false; actual E Z must be computed by sequential enumeration/DP, not by
the two-replica full-row expression. Candidate-based R_rep overestimates and
cannot be used. R_rep is a stronger (smaller) relaxation than R2; proving it
uniformly would prove R2 and entropy-gap positivity, but it may simply be
harder than R2. w5 PTC harness **PASS 5/5 checks** (core.constants;
pilot.Rrep_and_identity; candidate_table.minima; audit.phase16_member_claims;
audit.phase16_inventory): independently verified identity failure at p2,
pilot R_rep values, R_rep≤R2, all positive, tensor scaling, member audit.
w2 51 points any_R_rep_le_0=False; w4 22 points all positive; w1 29 rows all
positive.

**Missing lemma:** prove `R_rep=−ln E_q[∏C_i]−nΛln(1/s)>=c n>0` uniformly for
window global minimizers (or R2/Rphi), via bounds on `E_q[∏C_i]`/Jensen gap/
PZ/KKT; or find certified-global candidate with R_rep≤0 (none tested). If
R_rep uniform positive ⇒ R2≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional
Θ<θ. All conditional/unproved; no unconditional Theta bound. Global
certification unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*,
n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
