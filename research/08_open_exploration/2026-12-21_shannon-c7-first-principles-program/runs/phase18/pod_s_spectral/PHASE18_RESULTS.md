# Pod S — PHASE 18 RESULTS (task-124, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase18/pod_s_spectral/`. **Status:** Phase-18 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..17 inputs read-only.

**Task:** optimize R_J/R_full over P_n at u1 and n6 face; seek below-H point or
R≤0; sample limits only.

**Verdict:** **NO point with R_J below H=.081251211089, R_full below H
=.081251211089, or R_J/R_full≤0 found.** H n3 remains best (R_J=R_full=R2
=.081251211089); H×H n6 doubles (.162502422177). All tested P3/n2 points,
n6 products/ray/mixtures are positive and at/above H/H×H. Explicit
nonproduct p_outer (support16807) gives R_J=2.239112263965,
R_full=2.184750497754 (R2=2.301911489432; R_full<R_J<R2 here) and p_t ray
increases monotonically with positive slopes; no dip. Theory: R_J/R_full
have finite positive first slopes at H (no φ-type +∞ barrier), R_full can be
below R_J/R2 along mixtures (more dangerous scalar target) but still rises
from H. **No global proof; sample limits only; no counterexample.** w5 audit
pass true, discrepancies empty. No finite-only Θ claim.

---

## 1. Definitions / base values (verified w1,w3,w4,w5)

u1=1/(2cos(π/7))=.5549581320873712, θ=7/(1+2u1)=3.3176672073940954;
P_n={p∈Δ: W^{⊗n}p=θ^{-n}1}; m=θ^{-n}; q_i(y_i)=Pr_q(Y_i=y_i|X=x,Y_<i=prefix);
C_i=Σq_i²; E C_i expectation; target=nΛ_n ln(1/u1).

- **R_J = Σ_i −ln(E C_i) − target** (valid ≤R2 by per-level Jensen).
- **C_full = Σ_x p_x C_x**, C_x=Σ_y K_x(y)², K_x(y)=p_y W_xy/m;
  **R_full = −ln(C_full) − target** (valid ≤H−L; equals
  m^{-2}Σ_{x,y} p_x p_y² W_xy²). R_full vs R2/R_J not ordered in general.

Base values:
- **H n3:** R_J=R_full=R2=**.081251211088655**; E C=[.587847182779,1,1];
  C_full=.587847183; target=.450037047006; H−L=.294034635.
- **H×H n6:** R_J=.162502422177277, R_full=.162502422177383,
  R2=.162502422177325, target=.900074094011408; C_full=.345564310301350;
  E C=[.587847,1,1,.587847,1,1] (=2×H additive).
- p1 n1 .204999903400 both; p2 n2 R_J=.234696531457, R_full=.260914675613
  (R_full>R_J), R2=.311468746; p1³ .614999710200 both; p1⊗p2 R_J=.439696434857,
  R_full=.465914579012; uniform n3 2.110798232355 both equal R2.
- p1^⊗6 (support15625): R_J=1.229999420400, R_full=1.229999420400 =6×n1
  p1 values; additive verified.
- Hierarchy R_J≤R2≤Rφ and R_full≤H−L checked; all positive; R_full>R_J at
  p2/p1⊗p2, R_full<R_J along H→uniform mixture/p_outer (not ordered).

## 2. n=3 face optimization/search (w1,w3,w4,w5)

- w1 exact evaluators with analytic gradients; gradient checks at uniform vs
  FD ~2e-10 (R_J),~1e-10 (R_full). Face dim218.
- **SLSQP from interior starts:** R_J from .99H+.01uniform nit2 → R_J
  .081251211036 (p_min −2.0e-13 negative; w5 flags this ~5e-11 below H as
  optimizer tolerance around H, not genuine); from .999H+.001uniform nit6 →
  .081251211107. R_full from .99H+.01uniform nit2 → .08125121108865; from
  .999H+.001uniform nonconverged status4 value .082438649 >H. All genuine
  converged feasible points return H up to solver tolerance.
- **Random P3 LP vertices:** w1 12 vertices min R_J=.484900591,
  min R_full=.412435036; w3 12 vertices R_J range .509210571–.608126853,
  R_full range .474282726–.560821784 (different sample; all far above H).
- **Random convex mixtures:** w3 60 mixtures min R_J=.575799583,
  min R_full=.498980157; all positive >H.
- **Coset lines:** w3 7 H-coset lines min equals H (.081251211 both); no
  below-H dip. n2 local: 10 random n2 vertices/lines from p2 all above p2.
- **Local rays at H (w1,w4):** H→uniform initial slopes R_J≈+2.191171,
  R_full≈+1.186316; H→12 random vertices FD slopes all positive, min R_J
  +1.640668, min R_full +1.044715. w4 H→uniform table:
  t=.001 R_J=.083442717,R_full=.082438649; .01 .103199994/.093238000;
  .1 .304254584/.212640057; 1 2.110798232 both; slopes at0 R_J=2.19117,
  R_full=1.18632 — **finite positive** (no φ-type +∞ barrier). At H×H
  product ray slopes double: R_J=4.38234, R_full=2.37263.
- R_full stays below R_J/R2 along H→uniform ray (more dangerous scalar
  target) but still rises from H; no negative slope/descent found.

## 3. n=6 face / p_outer ray / mixtures (w2,w3,w4)

- w2 extended exact sparse n6 evaluator (E C_i, C_full, R_J, R_full, R2);
  chunk-vectorized: H×H **0.93 s**, p_outer support16807 **7.4 s**.
- **p_outer=uniform on H6=ker(1,2,3,1,2,3)**, support16807, ∈P6:
  **R_J=2.2391122639650147**, **R_full=2.184750497753595**,
  R2=2.3019114894320998, target=1.8586183573165378; R_full<R_J<R2.
  w4 independently R_full=2.1847504978; w2/w1 agree.
- **p_t=(1−t)H×H+t p_outer** (w2; w3 R_J matches):
  | t | R_J | R_full | R2 |
  |---:|---:|---:|---:|
  | .001 | .164654229105 | .162946222290 | .165283111919 |
  | .01 | .184075811498 | .167109211164 | .190331379579 |
  | .1 | .383778032867 | .225844022783 | .442205463152 |
  | .5 | 1.364235944651 | .911102471482 | 1.511383334563 |
  | 1 | 2.239112263965 | 2.184750497754 | 2.301911489432 |
  All t>0 strictly above H×H in R_J and R_full; R_full above H×H baseline
  .162502422 even at t=.001 (.162946222). Secant slopes at .001/.01/.1:
  dR_J/dt=2.1518,2.1573,2.2128; dR_full/dt=.4438,.4607,.6334 — positive,
  no dip/negative. R_J≤R2 confirmed.
- w3 from saved Phase17 rows: n6 t=.5 nonproduct mixes R_J=.944454,.944454,
  .748136; all above H×H; p_t R_J matches w2; R_full for nonproduct n6
  not computed by w3 (saved evaluator lacked C_full).
- No other n6 mixture sweep for R_J/R_full beyond p_t/H×H/products/mixes;
  all positive, none below H×H or ≤0.

## 4. w5 audit

Pass true, discrepancies empty. Independent definitions/evaluator:
H n3 R_J=R_full=.081251211089; H×H .162502422 both; p1 .204999903 both;
p2 .234696531/.260914676; p1³ .614999710 both; p1⊗p2 .439696435/.465914579;
uniform2.110798232 both. Hierarchy and ordering checked (R_full>R_J at
p2/p1⊗p2; equal at H/p1/p1³/uniform/H×H; ray shows R_full<R_J). No genuine
point below H or ≤0; SLSQP R_J .081251211036 flagged optimizer tolerance
(p_min negative), not counterexample. Heavy p_outer R_full not independently
recomputed by w5; w2/w4 agree 2.1847504978. No finite-only Θ claim.

## 5. Status / gaps

**Best known:** H n3 R_J=R_full=.081251211089; H×H n6
R_J=R_full=.162502422177 (per-coordinate c=.02708373703). All sampled
P3/n2/n6 points positive and at/above H/H×H; no R_J≤0 or R_full≤0.
**Not proved:** global positivity/minimality of H over P3 or H×H over P6;
no uniform lower bound R_J≥c n or R_full≥c n; sample limits only (n6 only
p_t ray/products/mixes; no full P6 optimization dim102024; no exhaustive
max-set/mixture optimization). R_J/R_full finite positive slopes at H (no φ
barrier); R_full can be below R_J/R2 along mixtures but rises; needs global
inequality or rigorous branch. No finite-only Θ claim; corridor unchanged.

## 6. Files

`PHASE18_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n3_rj_rfull/`,
`w2_n6_rj_rfull/`, `w3_scan_rj_rfull/`, `w4_rj_rfull_theory/`,
`w5_phase18_audit/`.
