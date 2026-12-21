# c7-e-w4 — Phase 14: sequential collision bound R_phi, per-level C_i; all positive

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 14; same roster) |
| Target | Compute sequential conditional rows `q_i`, collisions `C_i`, scalar bound `φ(C_i)`, `R_phi=Σ Eφ(C_i)−nΛ_n ln(1/s)` for u1 products, s=.6 candidates S62/S65/p*/S20/Hdef, K^perp; search negativity; verify product scaling |
| Status | **No negativity found; lead pilot independently reproduced.** Minimum `R_phi=+.152490663` at H n3 u1 (c=R_phi/n=.0508302); next H×H n6 `+.304981326` (=2 R_phi(H)), Hdef s=.6 `+.197298457`, n2 S20 `.359222727`, S62 `.407480631`, S65 `.429441035`, p* `.483097496`. All 21 tested points have `R_phi>0`; no `R_phi≤0`. EOH out of scope; corridor unchanged. |

## 1. Definitions / implementation

At s, `K_x(y)=p_yW_xy/m`, `q(x,y)=p_xK_x(y)`. For coordinate i,
`q_i(y_i|x,y_{<i}) = [Σ_{y_{>i}}K_x(y)] / [Σ_{y_{≥i}}K_x(y)]` (prefix mass
normalized). We compute for every `(x, y_{<i})` with positive prefix mass:
`C_i=Σ_{y_i} q_i(y_i)²`, `H(q_i)`, and `φ(C_i)` where
`φ(C)=min{H(r): r∈Δ_7, Σr_j²=C}` by enumerating all two-level minimizers
`(m,k)` with `k` atoms at `b>a`, `m−k` at `a` (plus uniform cases),
`b=1/m+sqrt(V(m−k)/(km))`, `a=1/m−sqrt(Vk/((m−k)m))`, `V=C−1/m`, `a≥0`,
`m=1..7`. Expectation weights `p_x×prefix mass`; reported `E_C_i=E[C_i]`,
range `[C_min,C_max]` across all prefixes, `E H=ΣE H(q_i)` (should equal
`H(p)−L_n+E_q[a]ln(1/s)`), `Eφ=ΣEφ(C_i)`, `target=nΛ_n ln(1/s)`,
`R_phi=Eφ−target`, `loss=EH−Eφ`. `scripts/01_sequential_phi.py`.

## 2. Results (21 points; full per-level data in `outputs/sequential_phi.json`)

Verified against lead pilot to all printed digits: p1 n1 Eφ=.46581743
target=.13786050 R_phi=.32795693 EH=.46623639 loss=.00041897; p2 n2
Eφ=.66020421 target=.22851886 R_phi=.43168535; p1² Eφ=.93163486 R_phi=.65591386;
p1³ Eφ=1.39745229 R_phi=.98387080; p1⊗p2 Eφ=1.12602164 R_phi=.75964228;
H n3 u1 Eφ=.60252771 target=.45003705 R_phi=**+.15249066** EH=.74407168
loss=.14154397; H n3 s=.6 Eφ=.65960992 target=.46231146 R_phi=.19729846;
uniform n1 Eφ=1.04970262 R_phi=.73993289; n2 2.09940523/1.47986578;
n3 3.14910785/2.21979867. All match.

Selected / all-point summary:
| point | n,s | EH | Eφ | target | R_phi | c=R_phi/n | E C_i per level |
|---|---:|---:|---:|---:|---:|---:|---|
| **H** | 3,u1 | .74407168 | .60252771 | .45003705 | **+.15249066** | .05083022 | [.587847,1,1] |
| H×H | 6,u1 | 1.48814336 | 1.20505542 | .90007409 | +.30498133 | .05083022 | [.587847,1,1,.587847,1,1] |
| Hdef | 3,.6 | .82138353 | .65960992 | .46231146 | +.19729846 | .06576615 | [.533161,1,1] |
| p1 | 1,u1 | .46623639 | .46581743 | .13786050 | +.32795693 | .32795693 | [.709737] |
| p2 | 2,u1 | .67652935 | .66020421 | .22851886 | +.43168535 | .21584268 | [.739722,.850667] |
| p1² | 2,u1 | .93247279 | .93163486 | .27572100 | +.65591386 | .32795693 | [.709737,.709737] |
| p1³ | 3,u1 | 1.39870918 | 1.39745229 | .41358149 | +.98387080 | .32795693 | [.709737×3] |
| p1⊗p2 | 3,u1 | 1.14276574 | 1.12602164 | .36637936 | +.75964228 | .25321409 | [.709737,.739722,.850667] |
| p1⁴ | 4,u1 | 1.86494558 | 1.86326972 | .55144199 | +1.31182773 | .32795693 | [.709737×4] |
| p1²⊗p2 | 4,u1 | 1.60900214 | 1.59183907 | .50423985 | +1.08759922 | .27189981 | [.709737×2,.739722,.850667] |
| p2² | 4,u1 | 1.35305869 | 1.32040842 | .45703772 | +.86337070 | .21584268 | [.739722,.850667]×2 |
| uniform n1/2/3 | 1/2/3,u1 | 1.05642/2.11284/3.16925 | 1.04970/2.09941/3.14911 | .30977/.61954/.92931 | +.73993/+1.47987/+2.21980 | .73993/.73993/.73993 | E C_i=.362994 all levels |
| n2 S20 | 2,.6 | .51622035 | .51237272 | .15314999 | +.35922273 | .17961136 | [.803039,.880569] |
| n4 S20² | 4,.6 | 1.03244070 | 1.02474544 | .30629999 | +.71844545 | .17961136 | [.803039,.880569]×2 |
| S62 | 3,.6 | .67685482 | .66529914 | .25781851 | +.40748063 | .13582688 | [.770136,.87411,.929762] |
| S65 | 3,.6 | .71163395 | .69711558 | .26767454 | +.42944103 | .14314701 | [.76458,.856295,.932108] |
| p* | 3,.6 | .68701083 | .68173771 | .19864022 | +.48309750 | .16103250 | [.831871,.8591,.890986] |
| n1 branchA | 1,.6 | .44799949 | .44659588 | .11746868 | +.32912720 | .32912720 | [.721824] |
| K^perp n4 | 4,u1 | 2.09462958 | 1.99899250 | 1.05394669 | +.94504581 | .23626145 | [.417903,.751056,.568526,1] |

* **Minimum R_phi over all 21 tested points: H n3 u1 `+.152490663`**
  (c=.05083022). Minimum over s=.6 candidates: Hdef `+.197298457` (c=.06576615);
  then S20 .3592, S62 .4075, S65 .4294, p* .4831. No `R_phi≤0`.
* **Range of C_i** across prefixes: e.g. p1/p2/p1³ etc [0.364666,1]; H
  [0.587847,1]; Hdef [0.533161,1]; S62 [0.359681,1]; S65 [.345408,1];
  p* [.355372,1]; S20 [.375323,1]; K^perp n4 [.417903,1]; uniform constant
  .362994. C=1 corresponds deterministic conditional rows (φ=0); C near1/7
  would be uniform (max entropy); φ(C_i) values are small at C=1.
* **Product scaling verified:** R_phi(p1²)=2 R_phi(p1)=.65591386; p1³=3×;
  p1⁴=4×; p2²=2 R_phi(p2)=.86337070; p1²⊗p2=2R_phi(p1)+R_phi(p2)=1.08759922;
  S20²=2×.35922273=.71844545; H×H=2×.15249066=**.30498133**. Thus H^{⊗m}
  R_phi scales linearly (per-coordinate conditional rows repeat), and φ(C)
  losses add (H loss .14154 per 3-block vs H×H loss .28309). No negativity at
  any product or higher m; extrapolating H⊗t has R_phi=t*.15249>0.

## 3. Status / proof gap

`R_phi>0` on all 21 tested points, minimum `.15249` (c=.050830; note this is
below the c=.07495 needed for TRMI(1/16) if only R_phi≥c n were proved, but any
c>0 suffices for some positive beta via Phase-7). No analytic proof that
`R_phi≥c n>0` uniformly was obtained. The scalar φ(C) bound loses most at H/
uniform (loss .1415/.0067 etc) yet remains above target. No counterexample
(`R_phi≤0`) exists in the tested set; no exact rational non-negativity issue
arises. True entropy-gap/weak-TRMI remains open; no unconditional Θ claim;
EOH out of scope.

## 4. Artifacts

* `scripts/01_sequential_phi.py` → `outputs/sequential_phi.json`, `.log`
Read-only inputs: phase-0 n2/n3/n1 outputs, phase-5 exact KKT supports,
phase-6 u1 known-product arrays, prior briefs. Only this member dir written;
no pycache; no git.
