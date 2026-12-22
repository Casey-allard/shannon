# c7-e-w3 — Phase 58: `R_phi(q)` derivative/row-law theory; `C→1` nonsmoothness; boundary KKT vs negative curvature

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-233`) |
| Phase-58 target | theory Rphi(q) derivatives/row law/C→1 nonsmooth; simplex boundary/KKT; nonconvexity vs local min; sparse mixture behavior; what negative curvature means; no overclaim |
| Status | `partial` — **theory + φ asymptotics only**; no all342-ray / Hessian-vector numeric evaluation in this member (w1/w2/w4). Exact row law `K_x(x+d)=q_{s+Kd}W_d/Z0`, `Z0=|H|θ^{-9}=2.4159773526`, is linear in q; for each syndrome `r`, weighted box sum `Σ_{d:Kd=r}W_d=Z0`, so derivative row weights sum to1 across r; `p_x=q_s/|H|` linear; `E[a]`, target are quadratic in q. Prefix weights polynomial; `C_i(q)` ratios quadratic-over-linear; `Rphi(q)=ΣEφ(C_i(q))−target(q)` is smooth rational/φ-composed **inside** the simplex where all `C_i<1` and away from φ branch kinks vs `1/m`; Hessian indefinite in general, no convexity. **`C→1` nonsmooth:** `φ(1−δ)=.5δ ln(2e/δ)(1+O(1/ln))`; numeric ratios→1; `φ'(C)~−.5 ln(2e/δ)→−∞`; leakage O(t) at a deterministic state gives `φ~t ln(1/t)` with +infinite one-sided slope and second derivative `~−const/t`; symmetric FD of `t ln(1/t)` gives `−2ln2/h→−∞` (table) — boundary singular curvature, not an interior dip. Simplex boundary KKT at `q=δ0`: Phase48 all342 ray slopes positive (min8.96) ⇒ strict first-order local min; negative `D²` along a ray does not refute local min. At interior q>0, degeneracy needs second-order condition on critical cone (gradient-zero tangent), not along arbitrary directions. Sparse mixtures: new cosets enter linearly; cross-Hessian interactions; negative curvature may be genuine smooth or `C→1` singular—distinguish via h-refinement/Richardson and exact profile. No new lower value/negative claim; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Row law and derivative structure (`scripts/01_derivative_theory.py` → `outputs/01_derivative_theory.json`)

`p_q(x)=q_{Kx}/|H|`, `q∈Δ343`, `s=Kx`, `Z0=|H|θ^{-9}=2.4159773526`, `K_x(x+d)=q_{s+Kd}W_d/Z0`.

- For every syndrome `r`, `Σ_{d∈box:Kd=r}W_d=Z0`; hence row weights sum to `Σ_r q_r=1` on the simplex. Derivative `∂K_x(x+d)/∂q_r=W_d/Z0·1_{s+Kd=r}` sums to1 across r; along sum-zero tangent directions row-sum derivative0. `p_x=q_s/|H|` linear.
- `E[a]=Σ_x p_xΣ_d K_x(x+d)wt(d)` is **quadratic** in q; `target=E[a]ln1/u` quadratic. Row/conditional prefix probabilities are polynomials (linear/quadratic) in q; `C_i(q)` is ratio of quadratic-over-linear forms.
- `Rphi(q)=Σ_i E_{X~p_q}φ(C_i(q))−target(q)` is a sum of rational/φ-composed functions. On the **interior** of the simplex with `C_i<1` bounded away from1 and not at φ branch kinks `C=1/m`, it is `C¹/C²`; `dRphi` includes direct derivatives of prefix weights/C_i and target; `D²` involves `φ''(dC)²+φ'(d²C)` plus q-dependent expectation terms. No general convexity/concavity; Hessian can be indefinite and differ across directions/crystals. At branch kinks φ is continuous but derivative jumps (piecewise `C¹`); q-support transitions (`q_s=0`) also create nonsmoothness.

---

## 2. `C→1` singular behavior and finite-difference artifacts

For `C=1−δ`, the minimizing distribution is binary with `p≈δ/2`; numerical values confirm
`φ(1−δ)=.5 δ ln(2e/δ)·(1+O(1/ln(1/δ)))`:
ratios `φ/[.5δln(2e/δ)] = 1.003845,1.000413,1.000043,1.0000044,1.00000045,1.000000045,1.0000000041` for `δ=1e−2..1e−8`.
Thus `dφ/dC≈−.5 ln(2e/δ)→−∞` (vertical tangent). If at `q=δ0` a conditional state is deterministic (`C_i=1`) and a feasible perturbation introduces `O(t)` leakage (`δ≈ct`), its contribution behaves as
`φ(C_i(t))≈.5ct ln(2e/(ct))` → positive value for t>0, **one-sided slope +∞** and `d²/dt²≈−const/t→−∞`. The symmetric second difference at step `h` of `f(t)=t ln(1/t)` is
`[f(2h)−2f(h)+0]/h²=−2ln2/h→−∞` (numeric: `h=1e−2→−138.63`, `1e−3→−1386.29`, … `1e−6→−1.386e6`). This is a **boundary/nonsmooth curvature divergence**, not by itself an interior dip; h-refinement discriminates it from smooth negative curvature. (w1/w2/w4 should report h-values and check whether C states hit1/kinks.)

---

## 3. Simplex boundary KKT vs negative curvature/local minima

- At vertex `q=δ0`, feasible first directions are `v` with `v_s≥0` (`s≠0`), `v_0=−Σ_{s≠0}v_s` (simplex sum); independent rays `e_g−δ0`. One-sided `D Rphi[δ0;v]=Σ_{g≠0}v_g A_g`, `A_g=∂_gRphi−∂_0Rphi`. Phase48: all342 single-coset rays from `δ0` strictly increase Rphi (min C1 slope≈8.96) ⇒ all `A_g>0`; since the linear positive term dominates `O(t²)`/`t ln(1/t)` positive singularities, **δ0 is a strict first-order local minimum**. A negative second directional derivative `D²<0` along a ray does not undo this: `Rphi(t)=R0+A t+.5Bt²+…`, `A>0,B<0` rises initially; a dip below `R0` requires finite-t turnover/nonlocal crossing, not local curvature alone.
- At an **interior** `q>0` KKT point: `∂_sRphi=λ` for all s. Second-order local-min condition needs `D²Rphi[v,v]≥0` on the critical cone `{v:Σv=0, ∇Rphi·v=0}`; negative curvature along a direction with nonzero first derivative is compatible with local min/does not by itself give a descent direction. Negative curvature on the critical cone is a saddle/local-max direction and may enable descent.
- Negative curvature meaning: nonconvexity/local concavity along a feasible line; it supports an interior dip only if first-order slope is negative or a line search reaches a lower basin. At δ0 positive first slope dominates locally; at mixtures curvature may be genuine or singular. No general convexity/KKT sufficiency; multiple local minima possible. Negative curvature is not a certificate of lower Rphi nor a contradiction to δ0 local minimum.

---

## 4. Sparse mixtures and possible lowering

`q(t)=(1−Σ_g t_g)δ0+Σ_g t_g e_g`, `t_g≥0`, `Σt_g≤1`: row weights linear in `t`; new offset cosets with syndrome `g` enter with coefficient `t_g W_d/Z0`; `p_x` linear. First variation is linear in `t_g` (the same positive `A_g`, plus possible positive `t ln(1/t)` terms from deterministic tails acquiring leakage). Second variation has cross terms from shared prefixes/cosets; Hessian in `t` need not be diagonal, so Hessian-vector/random directions at interior mixtures are needed to capture interactions. Uniform q has Rphi6.659396 (Phase48 synthesis corrected value) far above baseline; Phase48 sparse/SLSQP candidates were all ≥ vertex. Negative curvature may appear from `φ''`/C nonlinearity or from `C→1` singular tails; whether any feasible direction/line profile dips below `.429682791149` or zero is **not decided by theory**; w1/w2/w4 must compute exact line profiles and verify any candidate exactly (no approximate minima as claims). No new lower value/negative/Theta claim in this theory member; no invalid support-`E L`; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase58/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_derivative_theory.py` → `outputs/01_derivative_theory.json`, `outputs/01_run.log` | φ near1 asymptotic table, `t ln(1/t)` FD divergence table, row-law derivative structure, boundary/interior KKT/nonconvexity/sparse-mixture theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase48 synthesis/evaluator conventions, phase58 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Row law linear q; weighted box syndrome sums Z0; row derivative sums1; p_x linear; E[a]/target quadratic; prefix weights polynomial; C_i quadratic-over-linear; Rphi smooth away from C=1/kinks, Hessian indefinite | derivation+numeric identity | §1; JSON |
| φ(1−δ)≈.5δln(2e/δ); φ'→−∞; leakage gives t ln(1/t) and symmetric FD −2ln2/h→−∞; boundary singular curvature vs smooth interior | numeric asymptotics | §2; JSON |
| δ0 strict first-order local min (all342 ray slopes positive Phase48); negative D² along ray doesn't refute; interior local min needs curvature on critical cone; negative curvature meaning | theory+Phase48 slopes | §3 |
| Sparse mixtures linear first variation + cross Hessian; uniform q Rphi6.6594; lowering/interior dips undecided by theory, no new value | theory/open | §4; blocker |
| All342 ray/Hessian-vector numeric evaluation and any lower Rphi | **OPEN**, w1/w2/w4 | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
