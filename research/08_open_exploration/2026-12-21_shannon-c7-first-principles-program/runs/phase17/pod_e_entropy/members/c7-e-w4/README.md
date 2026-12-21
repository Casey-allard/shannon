# c7-e-w4 — Phase 17: R_J=Σ−ln(E C_i)−target, per-coordinate drifts, prefix potential, KKT

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 17; same roster) |
| Target | compute `R_J=Σ_i −ln(E C_i)−nΛ ln(1/s)` for all candidates/products; verify pilot; compare R_J/R_rep/R2/Rphi; per-coordinate drift vs energy share; prefix potential/martingale and KKT tests; search R_J≤0 |
| Status | **No R_J≤0 among 22 tested candidates; lead pilot matched.** Minimum `R_J=+.081251211` at H n3 u1 (also min R2/R_rep); all rows satisfy `R_J≤R2`. Per-coordinate drifts are negative at some levels (H levels2,3 −.150012 each; S62 third −.008378; etc), but **all prefix cumulative drifts are positive** for every tested point. KKT `Wp≥m1` valid at all 22 rows (on-residual ≤3e−16, off-slack ≥0). No analytic proof. EOH out of scope; corridor unchanged. |

## 1. Method

`C_i=Σ q_i²` sequential conditional collision; `E C_i` expectation over
prefixes; `target=nΛ ln(1/s)=E_q[a]ln(1/s)`. Jensen per level gives
`E[−ln C_i]≥−ln(E C_i)`, so `R_J:=Σ−ln(E C_i)−target≤R2`. Per-coordinate
target share is `E_q[1_{x_i~y_i}] ln(1/s)` (sums to target), drift
`drift_i=−ln(E C_i)−E_q[1_{x_i~y_i}]ln(1/s)`; `prefix_drift` is its cumulative
sum; `min_prefix_drift` is the minimum prefix. KKT test:
`W^{⊗n}p=m1` on support and `≥m1` off support (residual/slack). All 22 rows
in `outputs/rj_analysis.json`, script `01_rj_analysis.py`.

## 2. R_J table and pilot verification

Lead pilot values matched: p1 `.20499990`, p2 `.23469653`, H `.081251211`,
S62 `.21074461`, p* `.25273391`, S20 `.19338871`, S65 original `.23244166`.
| point | n,s | E C_i per level | target | R_J | R_rep | R2 | Rphi | min prefix drift |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| **H** | 3,u1 | [.587847,1,1] | .450037 | **.08125121** | .08125121 | .08125121 | .15249066 | .08125121 |
| H×H | 6,u1 | [.587847,1,1]×2 | .900074 | .16250242 | .16250242 | .16250242 | .30498133 | .08125121 |
| Hdef | 3,.6 | [.533161,1,1] | .462311 | .16662106 | .16662106 | .16662106 | .19729846 | .16662106 |
| S20 | 2,.6 | [.803039,.880569] | .153150 | .19338871 | .20374654 | .26209752 | .35922273 | .14277716 |
| p1 | 1,u1 | [.709737] | .137861 | .20499990 | .20499990 | .26396303 | .32795693 | .20499990 |
| BranchA | 1,.6 | [.721824] | .117469 | .20850467 | .20850467 | .26166951 | .32912720 | .20850467 |
| S62 | 3,.6 | [.770136,.874110,.929762] | .257819 | .21074461 | .23303594 | .28790137 | .40748063 | .17992580 |
| S65-original | 3,.6 | [.759280,.856050,.932270] | .268488 | .23244166 | .25151389 | .31564481 | .43965000 | .18942344 |
| p2 | 2,u1 | [.739722,.850667] | .228519 | .23469653 | .25355816 | .31146875 | .43168535 | .18722102 |
| S65-search | 3,.6 | [.764580,.856290,.932110] | .267675 | .22620079 | .24186839 | .30984742 | .42944103 | .184492 |
| p* | 3,.6 | [.831871,.859100,.890986] | .198640 | .25273391 | .22822529 | .34380106 | .48309750 | .11786453 |
| p1² | 2,u1 | [.709737,.709737] | .275721 | .40999981 | .40999981 | .52792605 | .65591386 | .20499990 |
| p1³ | 3,u1 | [.709737]×3 | .413581 | .61499971 | .61499971 | .79188908 | .98387080 | .20499990 |
| p1⁴ | 4,u1 | [.709737]×4 | .551442 | .81999961 | .81999961 | 1.05585210 | 1.31182773 | .20499990 |
| p1⁵ | 5,u1 | [.709737]×5 | .689302 | 1.02499952 | 1.02499952 | 1.31981513 | 1.63978466 | .20499990 |
| p1⊗p2 | 3,u1 | [.709737,.739722,.850667] | .366379 | .43969643 | .45855807 | .57543177 | .75964228 | .20499990 |
| p1²⊗p2 | 4,u1 | [.709737×2,.739722,.850667] | .504240 | .64469634 | .66355797 | .83939480 | 1.08759922 | .20499990 |
| p2² | 4,u1 | [.739722,.850667]×2 | .457038 | .46939306 | .50711632 | .62293749 | .86337070 | .18722102 |
| S20² | 4,.6 | [.803039,.880569]×2 | .306300 | .38677742 | .40749308 | .52419504 | .71844545 | .14277716 |
| uniform n1/2/3,u1 | | E C=[.362994]×n | .309770/.619539/.929309 | .70359941/1.40719882/2.11079823 | same | same | .73993289/1.47986578/2.21979867 | .70359941 |

**Checks:** all 22 rows `R_J>0`; no `R_J≤0`. Minimum `R_J=.081251211` at H,
next H×H `.16250242`, Hdef `.16662106`, S20 `.193389`, p1 `.205000`; min R2
also H `.081251211`. All rows satisfy `R_J≤R2` (Jensen per level; equality
where C_i deterministic/constant: H/Hdef/H×H/uniform/pure p1^m). R_J is **not**
ordered with R_rep: p2 R_J `.234697 < R_rep .253558`; p* R_J `.252734 >
R_rep .228225`; both ≤R2. Rphi≥R2≥R_J; e.g. H Rphi .152491, p2 .431685,
p* .483098, S62 .407481.

## 3. Per-coordinate drifts / potential / KKT

Individual drifts `drift_i=−ln(E C_i)−E[a_i]ln(1/s)` are **negative in 6/22
rows** (H, H×H, Hdef, S62, S65-search, S65-original), so no termwise positive
drift theorem holds. Examples:
* H u1: E C=[.587847,1,1]; drift=[**+.381276, −.150012, −.150012**];
  prefix=[+.381276,+.231264,**+.081251**]; min prefix=.081251=final.
* Hdef s=.6: drift=[+.474829,−.154104,−.154104]; prefix=[.474829,.320725,.166621].
* S62 s=.6: drift=[+.179926,+.039197,**−.008378**]; prefix=[.179926,.219123,.210745].
* S65-original: drift=[.189423,.055804,−.012786]; prefix=[.189423,.245227,.232442].
* p* s=.6: drift=[.117865,.085656,.049213] all positive; prefix min .117865.
* S20 s=.6: drift=[.142777,.050612] all positive; prefix min .142777.
* p2 u1: drift=[.187221,.047476] all positive.
* uniform all levels equal positive .703599.
**All 22 rows have every prefix cumulative drift positive** (`min_prefix_drift`
>0; none in `rows_prefix_nonpositive`). The weakest prefix is H's final
`.08125121`; HxH repeats H's prefix cycle and stays positive. Thus a candidate
potential `Φ_k=Σ_{i≤k}drift_i` is positive on tested points, though from
negative individual rows: any proof must be **cumulative/cross-coordinate**
(not coordinatewise, and grouping deterministic rows alone does not make each
group drift positive: H levels2+3 grouped drift =−.300024). This is a promising
empirical pattern only; no analytic proof that prefix drifts stay positive.

**KKT test:** for all 22 rows `W^{⊗n}p=m1` on support with max on-residual
≤3e−16, and off-support min slack ≥0 (H u1 slack 0; S62 3.54e−5; S65-original
6.14e−5; p* 9.40e−4; S20 6.69e−3; Hdef 2.12e−3; uniform full support slack∞).
KKT/global-minimality inequalities hold on all candidates tested.

## 4. Status / missing proof

No `R_J≤0`, `R2≤0`, `R_rep≤0`, `R_phi≤0`, or KKT failure among 22 tested
points. R_J is a valid Jensen lower bound on R2 (`R_J≤R2`). Obtaining a
uniform `R_J≥c n` would imply `R2≥c n` and `H−L≥c n`, hence positive weak-TRMI
and conditional Θ<θ; no proof exists. The coordinatewise inequality is false
(negative drifts at deterministic trailing levels); only cumulative/prefix
drifts are empirically positive. No unconditional Θ claim; EOH out of scope;
corridor unchanged.

## 5. Artifacts

* `scripts/01_rj_analysis.py` → `outputs/rj_analysis.json`, `outputs/rj_analysis.log`
Read-only inputs: phase-0 n1/n2/n3 outputs, phase-5 exact KKT supports, phase-6
u1 known products, W6_C1 S65 support, phase-16 `rrep_table.json` not needed
(R_rep values in table from phase 16). Only this member dir written; no
pycache; no git.
