# Phase 19 submission — `c7-s-w1`: cubic tangent polynomial `Q_{C0}` from `R_full`

**Scope:** Phase 19, Pod S, task-127. Write scope only this directory.
**Verdict:** corrected cubic `Q_C0` implemented/validated; **no fixed C0 works on all known Pn** (H requires C0≥.4029088; n6 uniform has C0=.00228768 and gives Q(C_H)/m²=−.33122; p_outer gives −.35716). P3 search found no Q<0 for tested C0; H minimum. No finite-only Θ claim.

## 1. Corrected Q_C0

From `R_full ≥1−lnC0−C_full/C0−target`, `C_full=m^{-2}Σp_xp_y²W_xy²`, `target=(1/m)Σp_xp_yW_xy a ln(1/u1)`:
```
Q_C0(p)=m²(1−lnC0) − (1/C0)Σp_xp_y²W_xy² − m ln(1/u1)Σp_xp_yW_xy a
       =m²(1−lnC0−C_full/C0−target).
```
At C0=C_full(p), Q=m²R_full(p) exactly. (The prompt formula's `(m²/C0)Σ` and missing `m` on the target term are inconsistent with this identity; corrected factors used here.)

## 2. Evaluations (`outputs/01_eval_Q.json`)

n3 `Q/m²`:
| point | C_full | target | R_full | @C_H=.58784718 | @Cstar=.65424924 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| H | .587847183 | .450037047 | **.0812512111** | **.0812512** | .0757234 |
| p1³ (correct) | .357513840 | .413581493 | .615000 | .509532 | .464236 |
| p1⊗p2 | .435050164 | .366379356 | .465915 | .424835 | .392927 |
| uniform n3 | .047829752 | .929309179 | 2.110798 | .520615 | .421851 |

`Q_C0(H)≥0` iff C0∈**[0.402908845676,0.905589637962]**; intersection over known n3 points same interval.

n6:
| point | C_full | target | R_full | @C_H | @Cstar |
| :--- | ---: | ---: | ---: | ---: | ---: |
| H×H | 0.345564 | .900074094 | .162502422 | +.043367 | −.003992 |
| p1³×H | 0.210164 | 1.06361854 | 1.124531 | +.310156 | +.239420 |
| uniform n6 | .002287685 | 1.858618357 | 4.221596465 | **−.331222** | **−.437848** |
| p_outer | .0175382888 | 1.858618357 | 2.184750498 | **−.357165** | **−.461158** |

`p_outer`: N=16807, D6∩H6 δ-count105, S2=2.78595294, Sa=39.78043475, C_full=.0175382888, R_full=2.184750498; at its own C0=C_full Q/m²=R_full>0.

**Obstruction:** H requires C0≥.4029088; n6 uniform's Q is negative at C_H/Cstar and its own optimum is at C0=C_full=.00228768; p_outer likewise negative at C_H. A single C0 cannot make Q_C0≥0 on all known P_n. The constant-C0 tangent-polynomial approach is therefore blocked at n=6, independent of P3 behavior.

## 3. P3 minimization/search (`outputs/02_min_Q.json`)

- 30 random LP vertices at C0=C_H: min Q/m²=.319363, all positive.
- SLSQP from uniform: uniform stationary: Q/m²=.520615 (C_H), .421851 (Cstar).
- SLSQP from .99H+.01uniform: returns H; min .0812512111 at C_H, .07572337 at Cstar.
No Q<0 P3 point found for tested C0; H is sampled minimum. (A P3 negative would refute that C0 on P3; global failure already shown at n6.)

## 4. Files

- `scripts/jfull_lib.py`, `scripts/q_lib.py`, `scripts/01_eval_Q.py`, `scripts/02_min_Q.py`.
- `outputs/01_eval_Q.json`, `outputs/02_min_Q.json`, `outputs/summary.json`, `README.md`, `submission.md`.

No files outside scope; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.


## Correction note (Phase 19 lead review)

- `02_min_Q.json` known `p1^3` earlier mistakenly equaled uniform value because it was built as `kron(uniform7,uniform7,uniform7)`. Patched to correct p1³: `Q/m²` at C_H **.5095319693**, at Cstar **.4642364090**; `01_eval_Q.json` already correct.
- `Cstar=0.6542492418192016` = arbitrary midpoint of H's Q≥0 interval [.402908845676,.905589637962]; **not** w4 maximin `C0*=.4048817487` and not optimized. w4 common-known C0 interval [.4029088,.4058244]. Optimization/search conclusions remain for C_H and this arbitrary Cstar; no claim about optimal C0.
