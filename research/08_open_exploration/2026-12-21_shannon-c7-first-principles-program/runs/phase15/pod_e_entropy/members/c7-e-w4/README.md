# c7-e-w4 — Phase 15: support-size bound Sgap and Lambda table

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 15; same roster) |
| Target | `L(a)=log C(n,a)+a ln2`, `μ=E_q[a]=nΛ`, `Sgap=E[L(a)]−μ ln(1/s)`; test `Sgap≥κμ`, equality, min Sgap/min Λ, negative or tiny-Λ counterexample |
| Status | **All 23 tested candidates have Sgap>0 and Sgap≥κμ; no negative; no tiny/negative Λ.** Minimum **Sgap=.0244143935 at p1 n1 u1** (=κμ, equality); next n1 BranchA s=.6 `.04192639`, uniform n1 u1 `.05485864`, H u1 `.07969927`, Hdef s=.6 `.16500610`, n2 S20 `.18884449`, p2 `.19382736`, S62 `.34361177`, S65-original `.35872441`, p* `.38322823`. Minimum Λ=.129620369 at p* n3 s=.6. Lead root values verified: H +.07969927, p* +.38322823, S62 +.34361177, S65-original +.35872441, p1 +.02441439 (lead .02442). No uniform proof of Λ lower bound/Sgap≥cn. EOH out of scope; corridor unchanged. |

## 1. Definitions / formulas

`q(x,y)=p_xp_yW_xy/m`, `a=a(x,y)`, `μ=E_q[a]`, `Λ=μ/n`.
Conditional on `X=x,a`, `Y` lies in `C(n,a)2^a` states (choose a adjacent
coordinates and ± direction), so `H(Y|X)≥E[log C(n,a)+a ln2]=E L(a)`.
With `Sgap=E L(a)−μ ln(1/s)`, `H(p)−L_n≥Sgap`.
Since `log C(n,a)≥0`, `Sgap≥μ[ln2−ln(1/s)]≥μ[ln2−ln(1/u1)]=κμ`,
`κ=ln(2u1)=.10428457479826563`; equality requires `s=u1` and
`log C(n,a)=0` for all a with q_a>0, i.e. `a∈{0,n}` a.s. (or n=1 where both
a=0,1 are endpoints). `scripts/01_sgap.py` computes exact a-distributions
from dense q for n≤4 and convolution for tensor products; H/H×H/linear
subgroup from subgroup counts. All rows in `outputs/sgap_table.json`.

## 2. Sgap/μ/Λ table (selected; all 23 rows in JSON)

| candidate | n,s | a-distribution | μ | Λ | E L | μ ln(1/s) | Sgap | c=Sgap/n | Sgap=κμ? |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| **p1** | 1,u1 | {0:.765887,1:.234113} | .234113 | .234113 | .162275 | .137861 | **.02441439** | .024414 | **yes (equality)** |
| BranchA | 1,.6 | {0:.770042,1:.229958} | .229958 | .229958 | .159395 | .117469 | .04192639 | .041926 | no (s>.u1) |
| uniform n1 | 1,u1 | {0:.473952,1:.526048} | .526048 | .526048 | .364628 | .309770 | .05485864 | .054859 | **yes** |
| **H** | 3,u1 | {0:.745251,3:.254749} | .764248 | .254749 | .529736 | .450037 | **.07969927** | .026566 | **yes (a∈{0,3})** |
| p2 | 2,u1 | {0:.695342,1:.221249,2:.083410} | .388068 | .194034 | .422346 | .228519 | .19382736 | .096914 | no |
| Hdef (pH) | 3,.6 | {0:.698324,3:.301676} | .905028 | .301676 | .627318 | .462311 | .16500610 | .055002 | no (s>.u1) |
| n2 S20 | 2,.6 | — | .299809 | .149904 | .341994 | .153150 | .18884449 | .094422 | no |
| p1² | 2,u1 | convolution | .468226 | .234113 | .573118 | .275721 | .29739719 | .148699 | no |
| p1³ | 3,u1 | convolution | .702340 | .234113 | 1.077782 | .413581 | .66420057 | .221400 | no |
| p1⊗p2 | 3,u1 | convolution | .622181 | .207394 | .923353 | .366379 | .55697400 | .185658 | no |
| S62 | 3,.6 | {0:.701091,1:.163008,2:.066001,3:.069900} | .504709 | .168236 | .601430 | .257819 | **.34361177** | .114537 | no |
| **S65 original** | 3,.6 | — | .525595 | .175198 | .627212 | .268488 | **.35872441** | .119575 | no |
| S65-search | 3,.6 | — | .524004 | .174668 | .620504 | .267675 | .35282904 | .117610 | no |
| **p\*** | 3,.6 | {0:.705607,1:.210024,2:.074272,3:.010098} | .388861 | **.129620** | .581868 | .198640 | **.38322823** | .127743 | no |
| p1⁴ | 4,u1 | convolution | .936453 | .234113 | 1.632449 | .551442 | 1.08100667 | .270252 | no |
| p1⁵ | 5,u1 | convolution | 1.170566 | .234113 | 2.218399 | .689302 | 1.52909653 | .305819 | no |
| p1²⊗p2 | 4,u1 | convolution | .856295 | .214074 | 1.475521 | .504240 | .97128086 | .242820 | no |
| p2² | 4,u1 | convolution | .776136 | .194034 | 1.311234 | .457038 | .85419592 | .213549 | no |
| uniform n2 | 2,u1 | E[a]=1.052095 | 1.052095 | .526048 | 1.074890 | .619539 | .45535031 | .227675 | no |
| uniform n3 | 3,u1 | E[a]=1.578143 | 1.578143 | .526048 | 1.915608 | .929309 | .98629901 | .328766 | no |
| H×H | 6,u1 | convolution | 1.528496 | .254749 | 2.196965 | .900074 | 1.29689070 | .216148 | no |
| K^⊥ n4 | 4,u1 | linear subgroup | 1.789801 | .447450 | 2.132558 | 1.053947 | 1.07861113 | .269653 | no |
| n4 S20² | 4,.6 | convolution | .599618 | .149904 | 1.058972 | .306300 | .75267228 | .188168 | no |

**Range checks:** all 23 rows satisfy `Sgap≥κμ` (`all kappa hold True`);
`Sgap−κμ≥0`; equality exactly at u1 points with `a∈{0,n}` a.s.: p1 n1,
uniform n1 (a=0,1 in n=1), H n3 u1 (`a∈{0,3}`). H×H has interior a=3,6 in
n=6 so `log C(6,3)>0` → strict. All `Sgap>0`; no negative. Minimum Sgap
`.0244143935` at p1 n1 u1; minimum Λ `.129620369` at p* n3 s=.6 (next
n4 S20²/S20 `.149904`, S62 `.168236`, S65 `.175198`, p2/n1 `.194/.234`).
No candidate with tiny/zero Λ in the tested window set.

**Gap vs Rphi/R2:** Sgap is a cruder lower bound than R_phi and R2. Example H
u1: Sgap=.079699 < R2=.081251 < R_phi=.152491; p1: Sgap=.024414 ≪ R_phi=.327957
(because `L(a)` only counts the `C(n,a)2^a` support size and loses the actual
nonuniform distribution inside the fiber). Thus Sgap minimum is p1, not H.

## 3. Status / missing lemma

Uniform proof not obtained. Since `Sgap≥κμ`, it suffices to prove a uniform
**lower bound `Λ_n=E_q[a]/n≥Λ0>0`** for global minimizers on the window; no
such bound is known (KKT/SOSC/global structure; outside-window crystals have
Λ=0 and fail). Equivalently one may prove `Sgap≥c n` directly by quantifying
the interior-a extras `E log C(n,a)` beyond `μ ln2`; no proof of either was
found. Positive Sgap at all 23 known window candidates, min `.024414` at p1;
no counterexample (negative Sgap or vanishing Λ). No uniform Λ0, no
unconditional Θ claim; EOH out of scope.

## 4. Artifacts

* `scripts/01_sgap.py` → `outputs/sgap_table.json`, `outputs/sgap_table.log`
Read-only inputs: phase-0 n1/n2/n3 outputs, phase-5 exact KKT supports, phase-6
u1 known-product arrays, phase-7 subgroup counts, W6_C1 S65 support, prior
briefs. Only this member dir written; no pycache; no git.
