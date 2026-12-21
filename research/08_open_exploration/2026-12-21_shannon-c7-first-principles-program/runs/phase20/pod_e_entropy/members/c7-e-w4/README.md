# c7-e-w4 — Phase 20: Bellman harmonic roots, nonconstant V, corrected mixture target (cH only)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 20; same roster) |
| Target | finite-DAG Bellman LP/min-root and nonconstant V for A (C-collisions/R_rep) and B (path probabilities/R_full); roots at cH=.02708374; compare root≤1 to R_full/R_rep margins; search lower cap |
| Status | **c=cH=.02708374 only.** Corrected n6 mixture `0.8 H×H+0.2 H2×H2`: `C_full=.199885639488`, target `1.206808258269`, `R_full=.403201620267`, `R_full/6=.06720027 > cH`, harmonic rootB=**.786078**. H/H×H saturate at cH; H remains tightest per-coordinate R_full (c=.027083737). No root>1 at cH except H/H×H equality (rounding 1+2e−8); no lower-cap point found. Arbitrary-V Bellman LP is circular/equivalent to the root bound; nonconstant harmonic V ranges computed. EOH out of scope; corridor unchanged. |

## 1. Target and mixture evaluation (cH only)

Target is **cH=.02708374**. The n6 mixture `p6=0.8 H×H+0.2 H2×H2`
(H=ker(1,2,3), H2=ker(1,2,4)) was evaluated with the correct formula
`C_full=m^{-2}Σp_xp_y²W_xy²`: `C_full=.199885639488`, target `1.206808258269`,
**`R_full=.403201620267`**, `R_full/n=.06720027 > cH`. Its harmonic rootB at cH
is `exp(n cH−R_full)=exp(.16250244−.403201620267)=.786078<1`. H remains the
minimum per-coordinate R_full over tested points: `.081251211/3=.0270837370`,
equal within rounding to cH; H×H `.16250242/6=.0270837372`; next Hdef .05554,
p1 .20500, p2 .13046, S62 .08052, S65 .08650, p* .07945, S20 .10514, etc.
No point has R_full/n<cH in the tested set.

Search over λ∈[0,1] for `(1−λ)H×H+λH2×H2` with the correct tensor formula
gives R_full: λ=0/1 .16250242; .1/.9 .26063433; .2/.8 .40320162; .3/.7
.56579822; .4/.6 .70302832; .5 .75822127 — endpoints are minimum, interior
increases; no lower per-coordinate point than H.
`R_rep` of the n6 mixture was not computed (support 4753, depth 6); not needed
for the R_full target. H/H×H attain the minimum R_full/n.

## 2. Finite-DAG harmonic roots at cH (A and B)

For a finite acyclic tree with terminal V=1, backward recursion
`V(u)=ρ^{-3} T V(u)` is harmonic `TV=ρ³V`; its root is
`V_B(root)=exp(ncH−R_full)` (B/path-prob) and `V_A(root)=exp(ncH−R_rep)`
(A/C-collision). Thus root≤1 ⇔ R_full≥ncH / R_rep≥ncH; arbitrary-V LP is
equivalent to the averaged bound, not an independent shortcut. `scripts/01_bellman_roots.py`.
| candidate | n | R_full | R_rep | rootB(cH) | rootA(cH) |
|---|---:|---:|---:|---:|---:|
| **H** | 3 | .08125121 | .08125121 | **1.000000009*** | **1.000000009*** |
| **H×H** | 6 | .16250242 | .16250242 | **1.000000018*** | **1.000000018*** |
| Hdef s=.6 | 3 | .16662106 | .16662106 | .91817265 | .91817265 |
| uniform n3 | 3 | 2.11079823 | 2.11079823 | .13139503 | .13139503 |
| p1 | 1 | .20499990 | .20499990 | .83701259 | .83701259 |
| p2 | 2 | .26091468 | .25355816 | .81322521 | .81922977 |
| p1² | 2 | .40999981 | .40999981 | .70059008 | .70059008 |
| p1³ | 3 | .61499971 | .61499971 | .58640272 | .58640272 |
| p1⊗p2 | 3 | .46591458 | .45855807 | .68067974 | .68570563 |
| S62 s=.6 | 3 | .24157123 | .23303594 | .85187114 | .85917322 |
| S65-orig s=.6 | 3 | .25948500 | .25151389 | .83674678 | .84344324 |
| p* s=.6 | 3 | .23834819 | .22822529 | .85462118 | .86331636 |
| S20 s=.6 | 2 | .21028498 | .20374654 | .85545867 | .86107036 |
| p2² | 4 | .52182935 | .50711632 | .66133524 | .67113742 |
| p1²⊗p2 | 4 | .67091448 | .66355797 | .56973752 | .57394425 |
| S20² s=.6 | 4 | .42056996 | .40749308 | .73180953 | .74144216 |
| p1⁴ | 4 | .81999961 | .81999961 | .49082646 | .49082646 |
| nonproduct mix n6 | 6 | .40320162 | not computed | .786078 | — |

*H and H×H are exact equality at cH (the 1+9e−9/1.8e−8 is only the six-digit
truncation of cH=.02708374 vs exact .081251211/3); no genuine root>1 at cH.
All other roots ≤1.

## 3. Nonconstant harmonic V on n3 prefixes (A from M0, B from C_x)

`V_A(x)=M0(x)/ρ³=E[C1C2C3|x]/ρ³`, `V_B(x)=C_x/ρ³` (x at level0, terminal
V=1); TV=ρ³V holds identically (residual zero by construction; terminal
V=1 at level3). They are nonconstant across root states x:
| candidate | V_A range (weighted mean=rootA) | V_B range (weighted mean=rootB) |
|---|---|---|
| H u1 | [1.00000,1.00000] (.1.0) | [1.00000,1.00000] (1.0) |
| Hdef s=.6 | [.91817,.91817] (.91817) | [.91817,.91817] |
| p1³ | [.07954,1.64022] (.58640) | [.07954,1.64022] (.58640) |
| p1⊗p2 | [.13215,1.35870] (.68571) | [.12406,1.35545] (.68068) |
| S62 s=.6 | [.31998,1.40364] (.85917) | [.27252,1.40364] (.85187) |
| S65-orig s=.6 | [.26852,1.41870] (.84344) | [.24466,1.41870] (.83675) |
| p* s=.6 | [.16255,1.32299] (.86332) | [.14732,1.32299] (.85462) |
| uniform n3 | [.13140,.13140] (.13140) | [.13140,.13140] |

Individual root-state potentials can exceed 1 (e.g. p1³ 1.64022, S62 1.40364,
S65 1.41870, p*1.32299) even though the **probability-weighted** root mean
is ≤1; weights p_x are essential. Nonconstant V is therefore not a uniform
pointwise contraction but the harmonic root remains ≤1 wherever R_full≥ncH.
For n6 H×H periodic blocks all M_i saturate ratio1 at cH; harmonic V constant
on blocks; for the mixture V_B has root .786078<1. No strict contraction potential (max TV/(ρ³V)<1)
exists at H/H×H because they saturate; at other points the harmonic potential
has pointwise ratios >1 at some prefixes (equality TV=ρ³V overall root; our
Phase-19 V=1 test max ratio1.640 shows a constant V cannot work).

## 4. Status / missing lemma

Bellman LP with arbitrary V on the finite prefix tree is circular: the harmonic
root equals exp(nc−R_full/R_rep), so proving root≤1 is exactly the averaged
bound. At cH H/H×H saturate; V=1 fails pointwise (max ratio1.640); nonconstant
harmonic V has range exceeding1 on some root states though weighted root≤1.
No lower-R_full/n point than H was found after the mixture correction (H c
.027083737); no lower point below H exists in tested data. No positive-probability
cycle counterexample found; R_full remains a valid lower bound. Uniform proof
of R_full/R_rep≥cH n remains open; no unconditional Θ claim; EOH out of scope.

## 5. Artifacts

* `scripts/01_bellman_roots.py` → `outputs/bellman_roots.json`, `.log`
Read-only inputs: Phase-19 w2 Bellman JSON/support definitions, Phase-19 w4
prefix multipliers, Phase-0/5/6 arrays, prior briefs. Only this member dir
written; no pycache; no git.
