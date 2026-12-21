# c7-e-w5 — Phase 10: Paley–Zygmund/two-moment audit, E2/D/E2max table, derivative identities

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-96` (phase 10).
**Harness status:** `PASS`, **6/6 checks** (`outputs/ptc_phase10_report.json/.txt`).
**Status:** `partial` — PZ/two-moment bounds, E2max thresholds and the chain
to TRMI(1/16)/conditional Theta verified; candidate E2/D/E2max table audited;
w1–w4 phase-10 claims audited. **Key correction:** the phase-10 brief identity
`E2 = s m'/m + s² m''/m` with total envelope derivative `m''` is **false**
when `p(s)` varies; exact n=1 BranchA counterexample given. No proof of the
universal PZ condition or any entropy gap; no new certified-global
counterexample. **No finite-only Theta claim; EOH out of scope.**

---

## 0. Deliverables and command

| Path | Purpose |
| :--- | :--- |
| `scripts/{ptc_core,exact_cert,renyi_cert}.py` | verified exact core reused |
| `scripts/phase10_harness.py` | PZ/LP bounds, E2/D/E2max table, derivative audit, phase-10 member-claim audit |
| `outputs/ptc_phase10_report.json/.txt` | report (PASS, 6 checks; 11-row E2 table; thresholds; audits) |
| `README.md`, `submission.json` | this note / machine-readable submission |

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase10_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1; deterministic; no RNG/network/
installs/pycache. All writes inside this member dir.

Constants: `u1=.5549581320873712`, `theta=3.3176672073940954`, `lnθ=1.19926188758`;
`a=#{i:x_i~y_i}` under q; `E=E_q[a]=nΛ`, `E2=E_q[a²]`, `D=nE−E2=E[a(n−a)]≥0`;
`q_x=Pr_q[a=0]=‖p‖²/m`; `L_n=−ln m`, `m18=m^{1/16}`.

---

## 1. PZ / two-moment bounds and exact chain

- **Paley–Zygmund:** `q_x=Pr(a=0)≤Var(a)/E[a²]=1−E²/E2`. Proof: `P(a≥1)≥E[a]²/E[a²]` by Cauchy–Schwarz.
- **Two-moment LP `B_LP`:** max `q0` over probability distributions on `a∈{0,…,n}`
  with mean `E` and second moment `E2` (scipy HiGHS, independent from w1).
  `B_LP≤B_PZ`; both were computed for all 11 rows.
- **PZ sufficient condition:** `E2≤E2max_PZ:=E²/(1−m^{1/16})`
  `⇔ q_x≤m^{1/16}` (using PZ bound) `⇒ H2=L+ln(1/q_x)≥17/16 L`
  `⇒ H≥H2≥17/16 L ⇒ nΔ≥L/16≥I_q/16 ⇒ TRMI(1/16)`
  `⇒` Phase-7 conditional integration `Theta≤3.3141480544` (conditional on
  the PZ condition holding for all window global minimizers; unproved).
  Equivalently `D=nE−E2≥D_floor_PZ:=nE−E2max_PZ`.
- This chain gives **only** the 17/16 entropy-gap floor / TRMI(1/16), **not**
  `H≥(2/3)n ln7` and **not** TRMI(1/8): `H` deformation at s=.6 has
  `a∈{0,3}`, `D=0`, passes PZ/Hgap/TRMI(1/16) but fails TRMI(1/8) (ratio
  .11694495). `H` accordingly is not global at s=.6.
- PZ condition is sufficient, not necessary; actual `q_x` can pass even when
  actual E2 exceeds a worst-case LP E2 threshold.

**11-row PZ/E2/D table** (exact rows: Hdef, S62, S65, p*, n2 S20, n1 BranchA;
numeric u1 rows from w1: hyperplane, p1, p2, p1⊗p2, p2⊗p2; full intervals in report):

| row | n | E | E2 | D=nE−E2 | qx | B_PZ | B_LP | m^{1/16} | E2max_PZ | D_floor_PZ | PZ/LP |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| Hdef s=.6 | 3 | .905028 | 2.715084 | **0** | .698324 | .698324 | .698324 | .801880 | 4.134232 | −1.419148 | pass/pass |
| S62 | 3 | .504709 | 1.056110 | .458018 | .701091 | .758802 | .755427 | .801036 | 1.280288 | .233841 | pass/pass |
| S65 | 3 | .525595 | 1.098188 | .478598 | .684669 | .748449 | .745035 | .801087 | 1.388798 | .187988 | pass/pass |
| p* | 3 | .388861 | .597992 | .568591 | .705607 | .747132 | .715705 | .800514 | .758011 | .408572 | pass/pass |
| n2 S20 | 2 | .299809 | .406033 | .193585 | .753303 | .778625 | .753303 | .862194 | .652261 | −.052643 | pass/pass |
| n1 BranchA | 1 | .229958 | .229958 | **0** | .770042 | .770042 | .770042 | .928838 | .743107 | −.513148 | pass/pass |
| u1 hyperplane | 3 | .764248 | 2.292744 | **0** | .745251 | .745251 | .745251 | .798627 | 2.900459 | −.607715 | pass/pass |
| p1 u1 | 1 | .234113 | .234113 | **0** | .765887 | .765887 | .765887 | .927786 | .758983 | −.524870 | pass/pass |
| p2 u1 | 2 | .388068 | .554888 | .221249 | .695342 | .728599 | .695342 | .860787 | 1.081777 | −.305640 | pass/pass |
| p1⊗p2 | 3 | .622181 | .970705 | .895839 | .532553 | .601208 | .552080 | .798627 | 1.922349 | −.055805 | pass/pass |
| p2⊗p2 n4 | 4 | .599618 | .991836 | 1.406634 | .567466 | .637499 | .596492 | .743379 | 1.401058 | .997412 | pass/pass |

- All rows pass PZ, LP and actual `qx≤m^{1/16}`. `B_LP≤B_PZ` with strict
  improvement at interior-`a` points (S62 .755427<.758802, p* .715705<.747132,
  p1⊗p2 .552080<.601208, p2⊗p2 .596492<.637499); hyperplane/Hdef/p1 have
  `B_LP=B_PZ=qx` (extremal).
- **E2max thresholds:** PZ `E2max=E²/(1−m^{1/16})`; LP threshold (numeric
  bisection) matches w1 `second_moment_thresholds` for n≥2: Hdef 2.715084,
  S62 1.329761, S65 1.434496, p* .767610, n2 S20 .599618, hyperplane 2.292744,
  p2 u1 .776137, p1⊗p2 1.866544, p2⊗p2 1.458361. Actual E2 below both
  thresholds on these rows. **n=1 caveat:** `a∈{0,1}` forces `E2=E=μ`; w1
  LP threshold `.054809` for p1 u1 is an infeasibility artifact of varying E2
  away from μ, not a PZ violation. PZ `E2max=.758983>.234113`, and
  `PZ=LP=qx=.765887≤.927786`; both bounds pass. (w1's `second_moment_thresholds`
  note "actual E2 below threshold at all tested points" should be read with
  this n=1 exception; w2's face table correctly has `E2max_PZ=.758983`,
  `Dmin=nE−E2max=−.52487`, D_pass=True.)
- `D=0` at H, Hdef, p1 (binary or `a∈{0,n}`), yet PZ/LP pass; `D>0` at
  S62 (.4580), S65 (.4786), p* (.5686), p2 (.2212), p1⊗p2 (.8958), p2⊗p2
  (1.4066). No universal `D>0` lower bound; any bound must be structure-dependent.

---

## 2. Derivative / moment identities — correction

For a **fixed** distribution `p`, let `F_p(s)=p^T W_s^{⊗n}p=Σ_{a=0}^n c_a(p)s^a`
(`c_a≥0`, weight of pairs with overlap a). Under `q_p`,
```
E_p[a]=sF_p'/F_p,   E_p[a²]=sF_p'/F_p+s²F_p''/F_p.
```
At a stationary/global branch `m_n(s)=F_{p(s)}(s)`, the first envelope
derivative survives: **`E[a]=s m_n'(s)/m_n(s)`** (verified exactly). But the
second total derivative includes `p'(s)` response; **`E2≠s m'/m+s²m''/m` in
general** when `p(s)` varies.

**Exact counterexample n=1 BranchA, s=3/5:**
`m(s)=(1+s−s²)/(5−s²−s)`, `m=31/101`,
`m'=1200/10201`, `m''=−221500/1030301`.
- `E_direct=720/3131=.2299584797`, and `s m'/m=720/3131` exactly ✓.
- `s m'/m+s²m''/m = −7020/316231 = −.02219896215`, whereas actual
  `E2_direct=720/3131=.2299584797` (for n=1 `a∈{0,1}` so `E2=E`). Difference
  `−79740/316231 ≈ −.252`; formula gives a negative second moment — impossible.

**Positive fixed-p check:** along `p_H` uniform on H for s>u1,
`F_p(s)=m_H(s)=(1+2s³)/49` (`p` is fixed/stationary on this polynomial branch);
at s=3/5 `m=179/6125`, `m'=54/1225`, `m''=36/245`; both formulas hold exactly:
`E=162/179`, `E2=486/179`. w3 phase-10 correctly uses the fixed-`p`
polynomial `m_p(s)` (`E=s m_p'/m_p`, `E2=s m_p'/m_p+s²m_p''/m_p`) with residuals
≤1e-17 on p1,p2,H,S62,S65,p*; it does **not** claim the false total-`m_n`
envelope identity. w1 phase-10 independently identifies the envelope
`p'(s)` term and numerically finds `log m_n` **concave** in `t=ln s` on
window branches (opposite of fixed-p log-convexity):
- w1 `logm_shape.json`: `D_t² ln m_n<0` numerically on all tested branches;
  our independent exact n=1 BranchA at s=3/5 gives
  `D_t² ln m₁ = E + s²m''/m −E² = −736020/9803161 = −0.0750798645<0`.
- Fixed-p identity at S62: `E=.504709427`, `E2=1.056109804`, both match
  finite differences; `Var_p(a)=.801378>0`; but envelope second derivative
  includes p-response and is not `E2−E²` (w1 envelope at p* `D_t² ln m_n≈−1.725`
  while `Var_p(a)=.446779>0`). This is **numeric/labelled** evidence, not a
  proof of concavity; no upper E2 bound follows either way.

**Conclusion:** coefficient positivity / fixed-p log-convexity cannot give the
needed E2 upper bound or entropy gap; the brief's `E2` total-envelope formula
must be corrected (use fixed-p `F_p''` or add `p'(s)` terms). `E[a]=s m'/m`
and the PZ/LP chain remain valid.

---

## 3. Phase-10 member claim audit

- **w1 `cap_collision_thresholds.json`:** `N2_cap(m)` solves
  `minH_capcollision(m,N2)=17/16 L`; thresholds are only .3–1.3% above
  `m^{17/16}` (e.g. hyperplane `.0219364` vs `H2_threshold .0218698`,
  ratio 1.00304; Hdef ratio1.00353); actual norm² below all tested points.
  Proving `N2≤N2_cap(m)` (weaker than H2 floor) would suffice via cap+collision
  distributional entropy; no universal proof.
- **w1 `logm_shape.json`:** numeric log-concavity of envelope `log m_n(t)` on
  tested window branches; fixed-p S62 identity checked; no proof/counterexample
  (see §2 correction).
- **w2 `01_pz_face.json`:** face sampling n1/n2/n3; `any_PZ_fail=False`,
  `any_E2_fail=False`, `any_D_fail=False`; quadratic ascent n2/n3 best norm
  ratios `.818/.765<1`; no violation. E2max/Dmin per row consistent with PZ.
- **w3 `01_derivative_moment_checks.json`:** fixed-p identities correct;
  a-supports: p1 {0,1} (binary, PZ=qx equality), p2 {0,1,2}, p*/S62/S65
  {0,1,2,3} interior mass; residual ≤1.4e-17; exact obstruction: H (u1 and
  s=.6) realises two-point extremal `a∈{0,n}` (`E2=nE`, `D=0`, `PZ=qx=1−Λ`
  at H: u1 `.74525`, s=.6 `.698324`), so no universal E2 improvement follows
  from `a∈[0,n]` and mean alone; any proof must distinguish H from interior-a
  points (trivial `1−Λ` fails S62/S65 where E2<nE is essential). At u1 H is
  global, so not KKT-only. `02_n3_vertex_sample.json`: 25 random n3 face
  vertices all support125, `H∈[4.49268,4.54783]>floor`, norm²
  `.012335–.013481<1/49`; no low-support<49 vertex found; numeric sample.
- **w4 `pz_table.json`:** 34 rows/28 window: PZ and LP pass all window,
  trivial mean-only not all; min PZ margin `.05337606` at hyperplane; min PZ
  E2 deficit `.16002` at p*; min LP E2 deficit `0` at p1 u1 (n1 E2 fixed);
  matches our table/chain.
- **w4 `structured_pz.json` / `n3_global_pz.json`:** structured linear
  subgroups positive PZ/E2 margins; n3 random multistart at s=.6 best
  `m=.02873468>p* .02843799`, support73, PZ margin `.09549`, E2 deficit
  `.46670`, Hgap17 `.32752`, trivial margin `−.02060`; numeric lab only, not a
  global certificate, no counterexample.
- **w1/w3 `logm_shape` obstruction:** w1/w3 agree log envelope concavity is
  numeric and fixed-p log-convexity does not transfer; `E2` total-envelope
  formula invalid. No proof of universal PZ condition, no new certified-global
  counterexample. Phase-8/9 refutations and conditional bounds remain.

---

## 4. Positive/negative, open items

**Positive (verified):** PZ and two-moment LP bounds, E2max threshold
equivalences, D identity; chain PZ⇒collision⇒H2/Hgap⇒TRMI(1/16)⇒conditional
Theta≤3.3141480544; 11-row table all pass; derivative correction exact;
w1–w4 claims audited incl w3 two-point extremal obstruction and w4 PZ table.

**Negative / open:**
- No proof of `E2≤E²/(1−m^{1/16})` or any entropy gap for all window global
  minimizers; no universal E2 upper bound or D>0 lower bound. H extremal shows
  mean+range alone insufficient; global/face structure needed.
- `E2=s m'/m+s²m''/m` false for varying-p envelope (exact n1 counterexample);
  fixed-p/`E[a]` parts only. Log-concavity of envelope is numeric, no proof.
- PZ chain yields only TRMI(1/16)/17-16 floor, not strong `(2/3)nln7` or
  TRMI(1/8). No certified-global counterexample. Corridor unchanged
  `3.2588407547461085≤Theta≤3.3176672073940954`; no finite-only Theta claim;
  EOH out of scope.

---

## 5. Provenance

Read-only: phase-10 `PHASE10_BRIEF.md`, `PHASE9_SYNTHESIS.md`; phase-0
`n3_pstar_exact.json`, W6 supports; phase-8/9 w5 reports; phase-9 w1
`second_moment_bound.json`, `second_moment_thresholds.json`; phase-10 w1
outputs (`cap_collision_thresholds`, `logm_shape`), w2 `01_pz_face`, w3
`01_derivative_moment_checks`, `02_n3_vertex_sample`, w4 `pz_table`,
`structured_pz`, `n3_global_pz`. All outside files read-only; no writes
outside this member dir; no git/installs/network/pycache.
