# c7-e-w4 — Phase 22: collision moments, covariances, truncated −ln series and B2

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 22; same roster) |
| Target | moments `E C_i, E C_i², Var(C_i), Cov(C_i,C_j)`, `E[(1−C_i)^k]`; truncated `−ln` lower bounds for R_J and R2; B2=Σ_i[z_i+z_i²/2]−target, z_i=1−E C_i; find failures/tight rows; check n6/H×H, s=.6 candidates; search negative R_J |
| Status | **No negative R_J or below-H point; min R_J=.0812512111 at H (H×H .16250242).** Truncated series: linear bound R1 fails at H and H×H (negative −.037884/−.075768); quadratic **B2>0 at all 16 tested points, min H `.04705074`**, next H×H `.09410149`, Hdef `.11349740`, p1 `.19452844`, S20 `.18977042`, S62 `.20498235`, p2 `.22611467`, p* `.24940462`, uniform 1.590374. **Correction:** `B2+½ΣVar(C_i)` is a lower bound for **R2**, not R_J; it exceeds R_J at S62/p*/p2/S20/p1 (e.g. p2 .265648>R_J .234697), so the claimed `B2+½Var≤R_J` is false. EOH out of scope; corridor unchanged. |

## 1. Method / candidate moments

For each candidate p, sequential prefix tree gives random `C_i=Σq_i²`; we
accumulate `E C_i`, `E C_i²`, variance, cross `E[C_i C_j]` and covariance over
prefix probabilities, and `E[(1−C_i)^k]` k=1..10. R_J is from mean collisions;
R2 from all moments. Candidates: p1 n1, p2 n2, p1³, p1⊗p2, H u1, uniform n3,
S62/S65-orig/p*/Hdef/S20 at s=.6, n4 p2², S20², p1⁴, and analytic n6 H×H and
p1⁶. `scripts/01_collision_moments.py`, full data `outputs/collision_moments.json`.

| candidate | E C_i | Var(C_i) | nonzero Cov(i,j) | R_J | R2 |
|---|---|---|---:|---:|---:|
| **H u1** | [.587847,1,1] | [0,0,0] | none | **.08125121** | .08124267* |
| **H×H n6** | [.587847,1,1]×2 | all0 | none | **.16250242** | .16250242 |
| Hdef s=.6 | [.533161,1,1] | 0 | none | .16662106 | .16658445* |
| S20 s=.6 | [.803039,.880569] | [.04440,.03182] | (0,1)=−.007287 | .19338871 | .26197966 |
| S62 s=.6 | [.770136,.874110,.929762] | [.03236,.03544,.02352] | (0,1)=−.005692,(0,2)=−.008812,(1,2)=+.000500 | .21074461 | .28782797 |
| p1 n1 | [.709737] | [.05138] | none | .20499990 | .26364015 |
| p1³ | [.709737]×3 | [.05138]×3 | none | .61499971 | .79092046 |
| p2 n2 | [.739722,.850667] | [.04214,.03692] | (0,1)=−.011758 | .23469653 | .31130615 |
| S65-orig s=.6 | [.759280,.856050,.932270] | [.03230,.04137,.02213] | (0,1)=−.00917,(0,2)=−.004059,(1,2)=+.002018 | .23244166 | .31553115 |
| p* s=.6 | [.831871,.859100,.890986] | [.04150,.03243,.03047] | (0,1)=+.009747,(0,2)=+.001275,(1,2)=+.007896 | .25273391 | .34365542 |
| p1⊗p2 | [.709737,.739722,.850667] | [.05138,.04214,.03692] | (1,2)=−.011758 | .43969643 | .57494630 |
| S20² | [.803039,.880569]×2 | [.04440,.03182]×2 | (0,1)=(2,3)=−.007287 | .38677742 | .52395932 |
| p2² | [.739722,.850667]×2 | [.04214,.03692]×2 | (0,1)=(2,3)=−.011758 | .46939306 | .62261229 |
| uniform n3 | [.362994]×3 | 0 | none | 2.11079823 | 2.10614936* |
| p1⁴ | [.709737]×4 | [.05138]×4 | none | .81999961 | 1.05456062 |
| p1⁶ | [.709737]×6 | [.05138]×6 | none | 1.22999942 | 1.22999942 |

\*R2 column is the finite K=10 missing-tail lower approximation; exact R2 may
be slightly larger (small tail), and at H/Hdef/uniform C deterministic so
R_J=R2 exactly (e.g. H .081251211; K10 truncation gives .08124267). Covariances
are zero across independent p1 factors and blocks; nonzero only within nonlinear
p2/S62/S65/p* blocks (values shown). p1^m and uniform have zero covariance.

## 2. Truncated −ln lower bounds

Let y=1−C∈[0,2/3], z_i=1−E C_i.
* **R_J mean series:** `R_J=Σ_i−ln(E C_i)−target = Σ_iΣ_{k≥1} z_i^k/k −target`.
  Lower truncation `R1=Σz_i−target` fails at H/H×H only (H −.037884, H×H
  −.075768); `B2=Σ_i[z_i+z_i²/2]−target` is positive at **all 16 candidates**:
  H **.047050743**, H×H .094101485, Hdef .113497399, S20 .189770421,
  p1 .194528442, S62 .204982353, p1³ .5835849, p2 .226114669,
  p* .249404615, S65 .225526, p1⊗p2 .420643, p1⁴ .778114, uniform 1.590374,
  p1⁶ 1.167171. Minimum **B2=.0470507426 at H**; next H×H .094101. K=3..10
  rises monotonically to R_J. Thus K=2 suffices for positivity over tested set;
  K=1 fails at H/H×H. Minimum K for B2>0 is 2 for H/H×H and 1 for all others.
* **R2 moment series:** `R2=Σ_i E[−ln C_i]−target =Σ_iΣ_{k≥1}E[y_i^k]/k−target`.
  Its K=2 lower bound is `B2+½ΣVar(C_i)` (uses `E[y²]=Var+z²`). It is positive
  at all tested points, and equals R_J where Var=0. But it is **not** ≤R_J in
  general. Explicit violations of the lead's `B2+½ΣVar≤R_J` claim:
  p2 B2+½Var=.26564849 > R_J=.23469653; S62 .25064383 > .21074461;
  p* .30160893 > .25273391; S20 .22788256 > .19338871; p1 .22021687 >
  .20499990. Correct statement: `B2≤R_J≤R2`, and
  `B2+½ΣVar≤R2` (not R_J). Variance/second moments strengthen R2, not R_J.
* No candidate has B2≤0, R_J≤0, or R2≤0. B2 tightest at H; linear tightest
  failure also H/H×H. Higher terms are carried by `z_i^k`; at H z=[.412153,0,0]
  and B2=.04705, exact R_J=.08125; tail is positive .03420.

## 3. KKT / search status

KKT `Wp≥m1` (equality on support) was verified for the same candidate set in
Phase 17 (on-residual ≤3e−16, off-slack ≥0; H boundary equality). No new
KKT-derived inequality on `C_i` beyond the above was proved. Carried searches
(Phase 18 n2/n3 LP/mixtures, Phase 20 corrected n6 mixture, Phase 17 products)
found no R_J≤0 or below-H point; Phase 22 adds exact moment/covariance data and
B2 tests, no new counterexample. n6 H×H analytic moments above; non-product n6
mixture R_J/moments not directly computed (support4753/depth6); its corrected
R_full=.403201620267 from Phase 20 remains positive. No uniform proof of B2>0
or R_J≥cn; no unconditional Θ claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_collision_moments.py` → `outputs/collision_moments.json`, `.log`
Read-only inputs: phase-0 n2/n3 outputs, phase-5 supports, phase-6 product arrays,
W6_C1 S65 support, prior briefs. Only this member dir written; no pycache; no git.
