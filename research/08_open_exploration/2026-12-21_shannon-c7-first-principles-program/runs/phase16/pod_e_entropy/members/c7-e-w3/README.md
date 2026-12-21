# c7-e-w3 — Phase 16: replica-collision collapse `R_rep`, identity refutation, and tensor scaling

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-117`) |
| Phase-16 target | `E[Z]`, `Z=∏_i C_i(x,Y_{<i})`, `R_rep=−ln E[Z]−nΛln(1/s)`; check formula `m^{-2}Σ p_xp_y²W_xy²`; derive correct expression/bounds; uniform proof attempt; tensor scaling |
| Status | `partial` — **candidate formula is NOT `E[Z]`** in general; it equals `E_q[C_full(X)]=E_q[Σ_yK_x(y)²]`. Actual `E[Z]` computed by exact prefix DP; identity holds for n=1, uniform stationary, H, tensor products of these, but fails at p2/p1⊗p2/S62/S65/p*/S20 by `+.0032..+.0066`. `R_rep` is positive on all checked candidates; min `+.08125121` at H n3 (same per-coordinate `c_rep=.02708374` for H×H direct sums); Jensen gap `R2−R_rep` up to `.115576` at p*. `E[Z]` multiplicative and `R_rep` additive under tensor products. No all-n proof; Jensen/candidate/formula obstructions recorded. |
| Corridor | unchanged; no Θ(C7) claim. EOH out of scope. |

---

## 1. Definitions and exact computation

`K_x(y)=p_yW_xy/m`, `q(x,y)=p_xK_x(y)`. Sequential conditional `q_i(y_i|x,y_{<i})`; `C_i(x,prefix)=Σ_{y_i}q_i(y_i)²`; `Z(x,y)=∏_{i=1}^n C_i(x,y_{<i})`.
`R2=E_q[−ln Z]−nΛln(1/s)`, `R_rep=−ln E_q[Z]−nΛln(1/s)`; by Jensen `R_rep≤R2`, `J=R2−R_rep=E_q[−ln Z]+ln E_q[Z]≥0`.

Exact prefix-tree computation (`01_replica_collision.py` → `outputs/01_replica_collision.json`): for fixed `x`, let `P_i(prefix)=Σ_{suffix}K_x(prefix,suffix)` be prefix masses, `C_i(prefix)=Σ_a [P_{i+1}(prefix,a)/P_i(prefix)]²`. With terminal `G_n(prefix)=1`, recurse
```
G_i(prefix)= C_i(prefix) · Σ_a [P_{i+1}(prefix,a)/P_i(prefix)] G_{i+1}(prefix,a),
E_q[Z]=Σ_x p_x G_0(∅).
```
The candidate formula is
```
m^{-2}Σ_{x,y}p_xp_y²W_xy² = Σ_x p_x Σ_y K_x(y)² = E_q[C_full(X)],
C_full(x)=Σ_y K_x(y)²  (full row collision).
```
`C_full(x)` is not `∏_i C_i(x,Y_{<i})` pathwise. The exact difference is generally nonzero: for n=2, writing `q1(y1)=Σ_{y2}K_x(y1,y2)`, `c2(y1)=Σ_{y2}[K_x(y1,y2)/q1(y1)]²`,
```
E_{K_x}[Z]=C1·E_{q1}[c2],       C_full(x)=E_{q1}[q1·c2],       E[Z]-C_full=C1 E[c2]-E[q1 c2] = -Cov_{q1}(c2,q1)
```
(using `C1=E q1`). Equality holds iff `Cov_{q1}(c2,q1)=0` for each x (e.g. n=1, product `K_x`, c2 constant, or q1 degenerate); it is **not** an identity in general. This is the exact source of the p2 failure.

---

## 2. Identity check and R_rep values

`EZ` actual vs candidate `C_full` and R_rep/R2 (all natural logs, target `nΛln(1/s)`):

| point | n | E[Z] actual | candidate `m^{-2}Σp_xp_y²W²` | diff | R_rep | R2 | Jensen gap | c_rep=R_rep/n |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p1 n1 |1|.7097372833|.7097372833|0|+.20499990|+.26396303|.05896312|.20499990|
| p2 n2 |2|**.6174995000**|**.6129735246**|**+.004525975**|+.25355816|+.31146875|.05791058|.12677908|
| p1² n2 |2|.503727011|.503727011|0|+.40999981|+.52792605|.11792625|.20499990|
| p1³ n3 |3|.357513840|.357513840|0|+.61499971|+.79188908|.17688937|.20499990|
| p1⊗p2 n3 |3|.438262418|.435050164|+.00321225|+.45855807|+.57543177|.11687371|.15285269|
| H n3 u1 |3|.587847183|.587847183|0|**+.08125121**|+.08125121|0|**+.02708374**|
| H n3 .6 |3|.533160638|.533160638|0|+.16662106|+.16662106|0|+.05554035|
| uniform n1 |1|.362993941|.362993941|0|+.70359941|+.70359941|0|+.70359941|
| uniform n2 |2|.131764601|.131764601|0|+1.40719882|+1.40719882|0|+.70359941|
| uniform n3 |3|.047829752|.047829752|0|+2.11079823|+2.11079823|0|+.70359941|
| S62 n3 .6 |3|.612103164|.606900915|+.00520225|+.23303594|+.28790137|.05486544|+.07767865|
| S65 n3 .6 |3|.594519690|.589799541|+.00472015|+.25151389|+.31564481|.06413093|+.08383796|
| p* n3 .6 |3|.652551313|.645978919|+.00657239|+.22822529|+.34380106|.11557578|+.07607510|
| S20 n2 .6 |2|.699844903|.695283936|+.00456097|+.20374654|+.26209752|.05835098|+.10187327|
| H×H n6 u1 |6|`.345564?` = H_EZ²|same =H_c²|0|**+.16250242**|+.16250242|0|**+.02708374**|

(For H×H: `E[Z]=E[Z_H]^2`, `R_rep=2·.08125121=.16250242`, `R2=.16250242`; exact.) Lead values independently confirmed: p2 actual `.617499500040`, candidate `.612973524595`, diff `.004525975445`; p1 R_rep `.20499990`; H `.08125121`; H `.6 .16662106`.

**Min R_rep:** `.08125121` at H n3 (and H×H/direct sums with the same per-coordinate `c_rep=.02708374`); all other checked points have larger per-coordinate `R_rep/n` (p2 `.126779`, S62 `.077679`, S65 `.083838`, p* `.076075`, S20 `.101873`, p1 `.205`). No negative R_rep.

**Identity failure pattern:** all failures (`p2`, `p1⊗p2`, S62, S65, p*, S20) have `E[Z]>candidate` (diff positive `.0032–.0066`); equality at n=1, uniform stationary, H/H×H, p1^k. The candidate is `E_q[C_full(X)]`; using it would replace the true R_rep by a different (slightly larger) quantity, so the proposed formula cannot be used to prove R_rep bounds without a separate inequality `E[Z]≥/≤C_full` (for tested points `E[Z]≥C_full`; no general proof; arbitrary distributions can have either sign because it is a covariance).

---

## 3. Tensor scaling

For product `p⊗r`, `q_{p⊗r}=q_p⊗q_r`; prefix conditionals for the p-block are those of p, then r-block. `Z_{p⊗r}=Z_p·Z_r`, and `Z_p,Z_r` are independent under the product q. Hence
```
E_q[Z_{p⊗r}]=E_q[Z_p]·E_q[Z_r]   (multiplicative),
R_rep(p⊗r)=R_rep(p)+R_rep(r),   R2(p⊗r)=R2(p)+R2(r),
J(p⊗r)=J(p)+J(r).
```
Verified: p1² `R_rep=2·.20499990=.40999981`; p1³ `3·.20499990=.61499971`; p1⊗p2 `.20499990+.25355816=.45855806`; H×H `2·.08125121=.16250242`; uniform n `n·.70359941`; Jensen gaps additive (`p1² .117926`, `p1⊗p2 .116874`, H×H 0). Thus R_rep is tensor-additive and does not degrade; the min per-coordinate cap stays `.02708374`.

---

## 4. Bounds / proof attempt for R_rep and obstructions

- Jensen: `R_rep≤R2`; equality when Z is deterministic (H, H×H, uniform) or `C_i` constant. For p1 n1, p2, p1⊗p2, S62, S65, p*, S20 the gap is `.055–.116`; in particular Jensen loses `.05791` at p2 and `.11558` at p*. It is large, not negligible.
- Since R2 itself is unproved, R_rep is a strictly weaker target (R_rep≥c n ⇒R2≥c n ⇒H−L≥c n). Attempts to prove R_rep from Jensen/R2 fail because `−ln E[Z]` requires an **upper bound on E[Z]**, not a lower bound; Jensen only gives upper bound on R_rep from R2. To prove R_rep≥c n one needs `E[Z]≤e^{-target-cn}` directly.
- Pathwise `Z=∏C_i`, each `C_i∈[1/3,1]` (conditional support ≤3), so `Z≥3^{-n}`, hence `E[Z]≥3^{-n}` and `R_rep≤n ln3−target` (an upper bound, not useful). Trivial `Z≤1` gives `R_rep≥−target<0`, useless. No lower bound on E[Z] from q_x, PZ, KKT, or support found.
- Candidate/formula route: `C_full(x)=Σ_yK_x(y)²`; `E_q[C_full]≥Σ_x p_x(p_x/m)²=Σp_x³/m²` (diagonal lower bound), but no bound sufficient for exp(−target−cn). Also `E[Z]` is not `E[C_full]`; even a proof for C_full does not give E[Z] without an inequality direction. The n=2 covariance formula shows `E[Z]−C_full=−Cov(c2,q1)`, sign not universal for arbitrary distributions (our random tests found positive for tested p, but no theorem).
- If one could prove `E[Z]≥C_full` universally and lower-bound `C_full`, R_rep would be **smaller** than the C_full bound; need an upper bound on E[Z] for R_rep, so this direction does not help.
- KKT/coverage/global minimality not yet connected to `E[Z]`; PZ controls only q_x/collision, not the product of sequential collisions. No uniform proof of R_rep≥c n; no negative R_rep candidate.

**Exact missing lemma:** prove `E_q[∏C_i]≤e^{-nΛln(1/s)-c n}` for some `c>0` (equivalently R_rep≥c n) for all window global minimizers, or derive the true `E_q[∏C_i]` from prefix/KKT/global structure (not the false full-row formula), or prove a stronger lower bound directly on R2/Rφ. No proof; no counterexample. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts and reproduction

Under `runs/phase16/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_replica_collision.py` → `outputs/01_replica_collision.json`, `outputs/01_run.log` | exact prefix DP for actual E[Z], candidate formula, R_rep/R2/Jensen gaps, identity failures, tensor checks, all candidate values |
| `README.md`, `submission.json` | this report and machine-readable submission |

Pinned interpreter: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Read-only inputs: phase-0 w1 `n2_minimizers.json`, `scripts/entropy_lib.py`; exact `c1_exact_check.py`. No pycache, no network, no writes outside this member directory. No Θ(C7) claim; EOH out of scope.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Candidate formula is NOT E[Z] in general; equals `E_q[C_full(X)]=E_q[Σ_yK_x(y)²]`; exact prefix DP for E[Z] | exact/refutation | §1–2; `01_replica_collision.json` |
| Identity holds at n=1, uniform stationary, H/H×H, p1^k; fails p2 actual .6174995000 vs candidate .6129735246 (diff +.004525975), p1⊗p2 +.003212, S62 +.005202, S65 +.004720, p* +.006572, S20 +.004561 | numeric verification | `01_replica_collision.json` |
| n=2 exact difference `E[Z]−C_full=−Cov_{q1}(c2,q1)`; equality iff covariance zero; p2 failure source | exact identity | §1 |
| R_rep values positive; min `.08125121` at H n3, c_rep=.02708374; H×H R_rep=.16250242; Jensen gaps p2 .05791058, p1 .05896312, p* .11557578, S62 .054865, S65 .064131 | numeric | `01_replica_collision.json` |
| Tensor scaling: E[Z] multiplicative, R_rep/R2/J additive; verified p1², p1³, p1⊗p2, H×H, uniform | proof + numeric | §3; `01_replica_collision.json` |
| Uniform proof R_rep≥c n or E[Z] upper bound | **OPEN** | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
