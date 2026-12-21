# c7-e-w4 — Phase 16: actual E_q[Z], R_rep vs R2, Jensen collapse and identity check

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 16; same roster) |
| Target | actual `E_q[Z]`, `Z=∏_i C_i`, `R_rep=−ln E Z−nΛ ln(1/s)`, `R2=E[−ln Z]−target`, Jensen gap; candidate identity `m^{-2}Σ p_x p_y²W²`; search R_rep≤0 |
| Status | **No R_rep≤0 among 22 tested candidates; lead pilot reproduced exactly.** Minimum `R_rep=+.081251211` at H n3 u1 (same as R2); all products/global candidates positive. Candidate identity **FAILS** at 11/22 rows including p2: actual `E Z=.6174995000` vs candidate `.6129735246` (diff `.0045259754`, ~.73%). R_rep≤R2 everywhere, Jensen gap up to `.23585` (p1⁴). EOH out of scope; corridor unchanged. |

## 1. Method

`K_x(y)=p_yW_xy/m`, `q(x,y)=p_xK_x(y)`. For each `x` in support and each
prefix `y_<i`, normalize the conditional row `K_x(y_<i,·)` to get `q_i(·)`,
`C_i=Σ q_i²`, and multiply `Z=∏_i C_i` along every full path `y`; path
probabilities are `p_x∏_i q_i(y_i)` (nested sequential enumeration/dynamic
programming). `m`, `E=μ` computed directly. `target=μ ln(1/s)`;
`R2=E[−ln Z]−target`; `R_rep=−ln E[Z]−target`; candidate
`EZ_cand=m^{-2}Σ_{x,y}p_xp_y²W_xy²` (=Σ_x p_xΣ_yK_x(y)², the full-row collision
expectation). Tensor products factor: `E[Z]` multiplicative, `R_rep` additive.
`scripts/01_rrep.py`, all 22 rows in `outputs/rrep_table.json`.

## 2. Pilot verification and results

Lead pilot matched:
| point | E Z actual | EZ candidate | diff (actual−cand) | R_rep | R2 | Jensen gap |
|---|---:|---:|---:|---:|---:|---:|
| p1 n1 u1 | .7097372833 | .7097372833 | ~0 | **+.20499990** | .26396303 | .058963 |
| **p2 n2 u1** | **.6174995000** | **.6129735246** | **+.0045259754** | **+.25355816** | .31146875 | .057911 |
| H n3 u1 | .5878471828 | .5878471828 | ~0 | **+.08125121** | .08125121 | 0 |
| H n3 s=.6 (Hdef) | .5331606379 | .5331606379 | ~0 | **+.16662106** | .16662106 | 0 |
| H×H n6 u1 | .34556431 | (product) | — | **+.16250242** | .16250242 | 0 |
| uniform n1 | .36299394 | .36299394 | ~0 | +.70359941 | .70359941 | 0 |
| uniform n2 | .13176460 | .13176460 | ~0 | +1.40719882 | 1.40719882 | 0 |
| uniform n3 | .04782975 | .04782975 | ~0 | +2.11079823 | 2.11079823 | 0 |

All 22 tested rows:
| point | n,s | E Z | R_rep | R2 | R2−R_rep | identity |
|---|---:|---:|---:|---:|---:|---|
| **H** | 3,u1 | .587847 | **.08125121** | .08125121 | 0 | holds |
| H×H | 6,u1 | .345564 | .16250242 | .16250242 | 0 | holds (product) |
| Hdef | 3,.6 | .533161 | .16662106 | .16662106 | 0 | holds |
| S20 | 2,.6 | .699845 | .20374654 | .26209752 | .058351 | **fails** (diff −.00456097) |
| p1 | 1,u1 | .709737 | .20499990 | .26396303 | .058963 | holds |
| BranchA | 1,.6 | .721824 | .20850467 | .26166951 | .053165 | holds |
| p* | 3,.6 | .652551 | .22822529 | .34380106 | .115576 | **fails** (diff −.00657239) |
| S62 | 3,.6 | .612103 | .23303594 | .28790137 | .054865 | **fails** (diff −.00520225) |
| S65-search | 3,.6 | .600770 | .24186839 | .30984742 | .067979 | **fails** |
| S65-original | 3,.6 | .594520 | .25151389 | .31564481 | .064131 | **fails** (diff −.00472015) |
| p2 | 2,u1 | .617500 | .25355816 | .31146875 | .057911 | **fails** (diff −.00452598) |
| p1² | 2,u1 | .503727 | .40999981 | .52792605 | .117926 | holds |
| p1³ | 3,u1 | .357514 | .61499971 | .79188908 | .176889 | holds |
| p1⁴ | 4,u1 | .253741 | .81999961 | 1.05585210 | .235852 | holds |
| p1⊗p2 | 3,u1 | .438262 | .45855807 | .57543177 | .116874 | **fails** (diff −.00321225) |
| p2² | 4,u1 | .381306 | .50711632 | .62293749 | .115821 | **fails** (diff −.00556909) |
| p1²⊗p2 | 4,u1 | .311051 | .66355797 | .83939480 | .175837 | **fails** (diff −.00227986) |
| S20² | 4,.6 | .489783 | .40749308 | .52419504 | .116702 | **fails** (diff −.00636314) |
| K^⊥ n4 | 4,u1 | .162819 | .76116985 | .80699703 | .045827 | **fails** (diff +.00971960) |

* **Minimum R_rep: H n3 u1 `+.081251211`**; all 22 rows positive, no
  `R_rep≤0`. All R2 positive; `R_rep≤R2` everywhere (Jensen gap=0 exactly at
  H/Hdef/H×H/uniform/pure p1^m; positive at p2, p1⊗p2, S62,S65,p*,S20,K^⊥).
* **Identity fails at 11/22 rows**: p2, p1⊗p2, p1²⊗p2, p2², S62, S65-search,
  S65-original, p*, S20, S20², K^⊥ n4. It holds at n=1 points, H (u1 and
  s=.6), uniform, and pure p1^m products (p1²,p1³,p1⁴). Reason: candidate is
  `E_q[Σ_yK_x(y)²]` (full-row collision), not `E_q[∏_i C_i]`; equality only
  when the sequential conditional collision product equals the full row
  collision (n=1, or deterministic/constant later C_i as at H, or the
  special p1^m product). p2 discrepancy `.0045259754` confirms lead.
* **Tensor scaling:** `E[Z_{p⊗r}]=E[Z_p]E[Z_r]`, `R_rep` additive:
  p1²=2R_rep(p1)=.40999981; p1³=3×=.61499971; p1⁴=4×=.81999961;
  p2²=2×.25355816=.50711632; p1⊗p2=.20499990+.25355816=.45855807;
  p1²⊗p2=2×p1+p2=.66355797; S20²=2×.20374654=.40749308;
  H×H=2×.08125121=.16250242. All positive; extrapolated H⊗m has m*.08125121>0.
* **No R_rep≤0 counterexample found.** No exact rational negative case to
  certify. R_rep is a valid Jensen collapse of R2; proving `R_rep≥c n` would
  imply R2≥c n ⇒ H−L≥c n ⇒ positive weak TRMI; unproved.

## 3. Status / missing lemma

Need prove `R_rep=−ln E_q[∏ C_i]−nΛ ln(1/s)≥c n` uniformly (or R2); no proof
obtained. Jensen gap R2−R_rep can be large (up to .236 at p1⁴) and identity
for EZ as full-row collision is false generally (correct expression requires
sequential prefix-conditioned C_i product). R_rep positive at all 22 tested
points; min `.08125121` at H; no negativity. No unconditional Θ claim; EOH out
of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_rrep.py` → `outputs/rrep_table.json`, `outputs/rrep_table.log`
Read-only inputs: phase-0 n1/n2/n3 outputs, phase-5 exact KKT supports, phase-6
u1 product arrays, W6_C1 S65 support, prior briefs. Only this member dir
written; no pycache; no git.
