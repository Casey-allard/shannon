# PHASE10_RESULTS.md — Pod A Round 10: independent entropy-gap / weak-TRMI attack

**Pod:** `pod_a_algebraic` (`c7-pod-a`); same 6 roster.
**Timeline / task:** tree-6be26c8968d658d3 · shared `task-98` (`solve-p10-a`).
**Scope:** independently attack the entropy-gap / weak-TRMI problem with
algebraic/optimization/nonconic methods (not G_p/Q_H).
**Directories:** `runs/phase10/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/`.

## 0. Verdict

- **No proof of any positive uniform beta / c>0 and NO certified
  counterexample.** No global minimizer with `H<(17/16)L_n`, `c=(H−L_n)/n≤0`,
  collision `‖p‖²>m_n^{17/16}` or `q_x>m_n^{1/16}` was found; all tested
  window candidates have positive `c` and `gap17`. Corridor unchanged
  `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954`; no finite-level Θ claim.
- **New nonlinear information-theoretic identity + lower bound (w3):** for a
  global minimizer `p` at `s`, with Gibbs coupling `q_{xy}=p_xp_yM_{xy}/m_n`
  (`M=W_s^{⊗n}`): KKT gives `q` marginals `=p`; `M_xx=1` gives conditional
  atom `t_x=p_x/m_n`, so
  ```
  H(p)−L_n = H(Y|X)−nΛ_n ln(1/s) ≥ Σ_x p_x h(p_x/m_n) − nΛ_n ln(1/s).
  ```
  At the tightest known candidate (u1 hyperplane n=3) the new RHS is
  **+0.11745586 >0** (actual gap .29403464; c=.0980115451). Uniform
  positivity of this RHS (or `H≥L_n+c n`) remains OPEN.
- **n=1 exact global minimizer (w2):** unique support `{0,1,2,3,5}`,
  `m_1(s)=(1+s−s²)/(5−s−s²)`, `D=1+s−s²`,
  `p=[m/D, m(1−s)/D, m(1−s)/D, m/D, m]` on S; e.g.
  `m_1(.6)=31/101`, `m_1(.58)=3109/10209`, `m_1(.56)=779/2579`,
  `m_1(u1)=.3014166092`. `c=H−L_1` ranges `.32838–.33053`; `gap17>0`
  everywhere (e.g. u1 +.253422; .6 +.256710).
- **n=2 non-product minimizers; m_n=m_1^n FAILS for s>u1 (w2):** exact
  rational KKT candidates: s=.56 `m=.091162998 < m1²=.09123726`, c=.215676,
  gap17=.281657; s=.58 `m=.092265388<.09274170`, c=.197340, gap17=.245738;
  s=.60 `m=.093257070<.09420645`, c=.181535, gap17=.214796. (u1:
  m=.090851972 tied product; c=.224005, gap17=.298103.) Global optimality
  for n≥2 not certified; DNN copositive SDP lower bounds ~.09085 (gap
  ~3e−4 at .56–.60).
- **u1 face P_n:** no proof/counterexample for `‖p‖²≤7^{−2n/3}`
  (equiv `H≥H₂≥(2/3)nln7`) or entropy floor. Box-line enumeration: F7² has
  8 lines, none avoids `B²\{0}`; F7³ has 57 lines, exactly 8 avoid
  `B³\{0}`; their orthogonal hyperplanes (size49) give uniform p with
  `‖p‖²=1/49`, H=ln49=2ln7, attaining both floors exactly. Tensor Delsarte
  LP bounds n1–3 only reach the cap `.3014/.090852/.0273843` (insufficient).
  Nonlinear vertex p₂ (n=2, support21): `‖p‖²=.063173≤floor .074680`,
  H=2.846534≥floor2.594547≥(17/16)L2=2.548432; Frank-Wolfe/SLSQP norm
  ascent and sparse reweighted-L1 searches no violation.
- **Counterexample searches (w4, lead):** no violation for n=1..5,
  s∈[u1,.6]; all c>0, gap17>0; minimum window c remains .0980115451 (u1
  hyperplane n3); max qx ratio .9332. Correlated/non-product measures beat
  product in energy/entropy for s>u1; at n=1–2 the w2 exact values are the
  reliable global candidates; some other local minima (e.g. lead multistart
  n2 s=.6 with c≈.173 but higher m≈.093264 vs w2 m=.09325707) are NOT
  global and are not counterexamples.
- **Verification (w5):** constants, W1(u1) PSD eigenvalues and hyperplane
  KKT certificate `W3 p=m·1` (m=θ^{-3}), 11 candidate rows + cap-collision
  all pass H/gap17/qx, n=1 exact rational interval points, definition checks
  (I_q=D(q‖p⊗p)≥0, q_x=‖p‖²/m, H2=L_n+ln(1/q_x)) all consistent. w5
  rigorous Fraction interval/log certifier over
  `s∈[0.55495813208737,3/5]` for the n=1 Branch-A global minimizer proves
  all four floors positive: H−(17/16)L lower **.11134**,
  H2−(17/16)L lower **.070474**, and (2/3)nln7 floors positive.

## 1. Definitions and exact reductions (verified)

C7 on Z7, `W_s=I+sA`, `s∈[u1,3/5]`, `u1=1/(2cos(π/7))=.5549581320873712`,
`θ=7/(1+2u1)=3.3176672073940954`, `M=W_s^{⊗n}`,
`m_n(s)=min_{p∈Δ_n} p^T M p`, `L_n=−ln m_n`,
`q_{xy}=p_xp_yM_{xy}/m_n`, `q_x=‖p‖²/m_n`, `H₂=−ln‖p‖²=L_n+ln(1/q_x)`,
`a=#adjacent coords`, `Λ_n=E_q[a]/n`,
`I_q=L_n−nΛ_n ln(1/s)=2H(p)−H(q)` (verified),
`nΔ_n=H(p)−L_n=H(Y|X)−nΛ_n ln(1/s)` (w3).
Implications: `H≥(17/16)L_n ⇒ TRMI(1/16) ⇒ conditional Θ≤3.3141480544`;
any `H≥L_n+c n` (`c>0`) ⇒ TRMI(β=c/lnθ) ⇒ conditional Θ<θ.
`q_x≤m_n^{1/16} ⇔ ‖p‖²≤m_n^{17/16} ⇒ H≥H₂≥(17/16)L_n`.

## 2. w3 nonlinear bounds (new)

Let q be the Gibbs coupling of a global minimizer. KKT `(Mp)_x=m_n` on
supp(p) gives both marginals of q equal p (row sum `p_x(Mp)_x/m_n=p_x`).
Since `M_xx=1`, `q_{x|x}=p_x/m_n=t_x`, so
`H(Y|X)≥Σ_x p_x h(p_x/m_n)` (with `h` binary entropy). Exact identity
`H(p)−L_n=H(Y|X)−nΛ_n ln(1/s)` (checked to 4.4e−16 at hyperplane candidate)
yields
```
H(p)−L_n ≥ Σ_x p_x h(p_x/m_n) − nΛ_n ln(1/s).        (★)
```
At u1 hyperplane n=3: `Σp h(p/m)=.56749291`, `nΛln(1/s)=.45003705`,
RHS `=+.11745586`, actual gap `.29403464`. Uniform positivity of (★) for
all global minimizers is open; max-atom bound `p_x≤m_n` alone insufficient
(concentrating at `p_x=m_n` makes Σp h(p/m) small). Rényi monotonicity gives
only trivial ≤L_n bounds; concave-tangent variational formula yields upper
bounds only. `H(Y|X)≥...` is the first genuinely nonlinear (entropy of
conditional) lower bound with positive value at the tightest candidate.

## 3. n=1 exact and n=2 KKT (w2)

- n=1 support KKT enumeration over all 127 supports with exact rational dual
  feasibility: unique global support S={0,1,2,3,5}; closed form above.
  Values: s=u1 m=.3014166092 H=1.527638 c=.328376 gap17=.253422;
  s=.56 m=779/2579≈.30205506 H=1.525958 c=.328812 gap17=.253990;
  s=.58 m=3109/10209≈.304535214 H=1.519033 c=.330064 gap17=.255754;
  s=.6 m=31/101≈.306930693 H=1.511664 c=.330531 gap17=.256710.
  (w2's u1 p branch gives H=1.527638, c=.328376; other u1 minimizers exist
  in P_1, but all have c≥this by concavity/vertex check; lead multistart
  found higher-H P_1 branches.)
- n=2 exact rational KKT candidates: u1 m=.090851972 H=3.891820 c=.224005
  gap17=.298103; s=.56 m=.091162998 H=2.826457 c=.215676 gap17=.281657;
  s=.58 m=.092265388 H=2.77777 c=.197340 gap17=.245738; s=.60
  m=.093257070 H=2.73547 c=.181535 gap17=.214796. Compare product `m1²`:
  .09123726(.56), .09274170(.58), .09420645(.60) — non-product strictly
  beats product for s>u1. Global optimality for n≥2 open: DNN copositive
  SDP lower bounds .09085207(.56), .09085221(.58), .09085115(.60) (SCS)
  bracket candidates with gap ~3e−4.
- Structural note: full-support KKT point is the unique product
  `p_1^{⊗n}∝(W_s^{-1}1)^{⊗n}` with value `m_1^n`; for s>u1 this vector has
  negative entries, and global minimizers lie on boundary supports with
  lower `m_n<m_1^n`. This explains why product ansatz fails and suggests
  exact boundary-support KKT enumeration as a route.

## 4. u1 face (w1) and searches (w4, lead, w5)

- u1 face: `P_n={p∈Δ: p̂=0 on B^n\{0\}}`, `B={0,±1,±2}`; affine dim
  7^n−5^n; vertices support≤5^n. Box-line enumeration F7²/F7³ as above.
  Tensor Delsarte LP for norm L2: n1 norm²≤.3014166; n2 Smin=4.451746642⇒
  norm²≤.0908520,H2≥2.398524; n3 Smin=9.392812644⇒norm²≤.0273843,
  H2≥3.597786 — below floors 2.594547/3.89182; linear/tensor LP
  insufficient. Nonlinear n2 vertex p2 (support21, Fourier residual
  1.5e−15): norm²=.0631731563, H=2.8465342631; Frank-Wolfe ascent for
  norm² over P2 (120 LP vertex starts +6 SLSQP): best norm²=.0631731563,
  min H=2.8465342631 both at p2; no violation. Sparse reweighted-L1 n2:
  support24 norm²=.05463205 H=3.008276; n3 iterate support125
  norm²=.01220214 H=4.564556 (partial; passes). Missing lemma:
  `‖p‖²≤7^{−2n/3}` for all p∈P_n ⇒ H≥floor>(17/16)nlnθ.
- w4 nonconvex multistart n=1..5, s=u1..0.6: no violation; all c>0,
  gap17>0. Min c per config: n1 .32838–.33053; n2 .181535–.224005;
  n3 .098011–.328376 (u1 hyperplane gives .098011); n4 .181535–.328376;
  n5 .14426–.21414. max qx ratio .9332 (n3 u1 hyperplane). Correlated
  beats product for s>u1 (n2–n5), but all pass floors.
- w5: 11 candidate rows from Pod E table all pass H/gap17/qx; hyperplane n3
  `W1(u1)` PSD eigenvalues [2.109916,1.692021,.753020,0,0,.753020,1.692021],
  `W3 p=m·1` (max dev 6.94e−18), `m=θ^{-3}`; n1 exact rational points
  s=14/25 etc with interval H/L/c/ratio; definition checks all consistent.
- Lead n=1/n=2 multistart agrees with w2's exact values on global branches.
  Caution: at n=2 s=.6 a different local minimum has lower entropy
  (c≈.173) but higher energy m≈.093264>w2 .09325707; it is not a global
  minimizer and must not be counted as a counterexample. Only global
  minimizers enter the entropy gap.

## 5. Status / next

Proved: n=1 exact global minimizer + entropy gap; n=2 KKT candidates
(non-product beats product) but global certification open; new nonlinear
lower bound (★) positive at tightest candidate; no window violation found.
Open: uniform positivity of (★) / any `c>0`; `H≥(17/16)L_n`; u1-face norm
bound `‖p‖²≤7^{−2n/3}`; rigorous global certification of n≥2 minimizers
(DNN copositive gap, higher-order/interval B&B); all-n proof. No
unconditional Θ improvement; corridor unchanged.

## 6. Artifacts

Root: `PHASE10_RESULTS.md`, `PHASE10_BLOCKER.md`, `PHASE10_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`.
Lead: `scripts/entropy_n1.py`, `scripts/entropy_n2.py`,
`outputs/entropy_n1.json`, `outputs/entropy_n2.json`.
Members: `agents/{c7-a-w1..w5}/` (README/submission/scripts/outputs).
