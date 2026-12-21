# Pod E — Phase 14 brief (goal round 13): sequential full-row entropy / scalar collision bound

**Program:** Shannon C7 first-principles program · **Phase:** 14 (goal round 13)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-112` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase14/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Test the wildcard **sequential full-row entropy / scalar collision bound** at
u1-face/global candidates p1,p2,p1^3,p1⊗p2,hyperplane,uniform,H^{⊗m}, plus
other known window candidates: compute `C_i`, `φ(C_i)`, the chain-rule gap
`R_phi=Σ_i E φ(C_i)−nΛ_n ln(1/s)`. If positive, seek a uniform proof of a
positive gap; if negative anywhere, record immediate death. No unconditional
Theta claim; EOH out of scope.

## Exact definitions (natural logs)

At `s`, global minimizer `p` on `V_n=(F7)^n`; `m_n=p^TW_s^{⊗n}p`,
`W_xy=s^{a(x,y)}` (product over coordinates), `K_x(y)=p_yW_xy/m_n` (row sums1
on support), `q(x,y)=p_xK_x(y)`.

- **Chain rule:** `H(Y|X)=Σ_x p_x H(K_x)=Σ_{i=1}^n E[H(q_i)]`, where
  `q_i(·)=Pr_q(Y_i=· | X=x, Y_{<i}=y_{<i})` is a **7-symbol conditional
  row** given the past coordinates. Explicitly
  `q_i(y_i|x,y_{<i}) = Σ_{y_{>i}} K_x(y_{<i},y_i,y_{>i}) / Σ_{y_{≥i}}...`
  (zero if prefix weight0). Then
  **`H(p)−L_n = H(Y|X)−nΛ_n ln(1/s) = Σ_i E H(q_i)−nΛ_n ln(1/s)`**
  (`L_n=−ln m_n`, `I_q=L_n−nΛ_n ln(1/s)`, `Λ_n=E_q[a]/n`, and the target
  `nΛ_n ln(1/s)=E_q[a]ln(1/s)`).
- **Collision:** `C_i=Σ_{symbols y_i} q_i(y_i)² ∈[1/7,1]` (random variable
  over x,y_{<i}; report per-level expectation `E C_i`, and per-x/prefix range).
- **Scalar bound:** `φ(C)=min{H(r): r∈Δ_7, Σ_j r_j²=C}` (minimum Shannon
  entropy of a 7-symbol distribution with collision C). By Lagrange, minimizers
  have at most two distinct positive values (`k` atoms at `b>a`, `m−k` at `a`,
  `m≤7`, `kb+(m−k)a=1`, `kb²+(m−k)a²=C`); enumerate all `m=1..7,k` and take
  min. Also `φ(C)≥H₂(r)=−ln C` (Rényi-2 bound) and `H(r)≥1−C` (since
  `−ln t≥1−t`), hence `Σ E H(q_i)≥Σ E φ(C_i)≥n−Σ E C_i`.
- **Candidate scalar bound:** `R_phi := Σ_i E φ(C_i) − nΛ_n ln(1/s)`; if
  `R_phi≥c n>0` uniformly, then `H(p)−L_n≥c n` and Phase-7/11 conditional
  chain gives `TRMI(c/ln theta)>0`, conditional `Theta<theta`. Any known/window
  point with `R_phi≤0` kills the wildcard immediately (not TRMI itself).

## Lead pilot (all POSITIVE so far; to be independently verified)

At u1 unless noted; `Ephi=Σ_i Eφ(C_i)`, `target=nΛln(1/s)`, `EH=Σ E H(q_i)`,
`gap=H−L`, `loss=EH−Ephi`:
| point | Ephi | target | Rphi | EH | gap | loss |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| p1 n1 | .46581743 | .13786050 | **+.32795693** | .46623639 | .32837590 | .00041897 |
| p2 n2 | .66020421 | .22851886 | **+.43168535** | .67652935 | .44801049 | .01632514 |
| p1² n2 | .93163486 | .27572100 | **+.65591386** | .93247279 | .65675179 | .00083793 |
| p1³ n3 | 1.39745229 | .41358149 | **+.98387080** | 1.39870918 | .98512769 | .00125690 |
| p1⊗p2 n3 | 1.12602164 | .36637936 | **+.75964228** | 1.14276574 | .77638639 | .01674410 |
| H n3 u1 | .60252771 | .45003705 | **+.15249066** | .74407168 | .29403464 | .14154397 |
| H n3 s=.6 | .65960992 | .46231146 | **+.19729846** | .82138353 | .35907207 | .16177361 |
| uniform n1 | 1.04970262 | .30976973 | **+.73993289** | 1.05641799 | .74664826 | .00671537 |
| uniform n2 | 2.09940523 | .61953945 | **+1.47986578** | 2.11283598 | 1.49329652 | .01343074 |
| uniform n3 | 3.14910785 | .92930918 | **+2.21979867** | 3.16925396 | 2.23994478 | .02014611 |

H×H n6: by block product/factorization q=q_H^{⊗2}, sequential conditional
contributions per coordinate repeat; expect `Rphi=2*Rphi(H)=+.30498132>0`,
`target=2*.45003705`; verify. p2² n4, p1⁴, etc likewise expected positive.
Notice `φ(C)` is close to `H(q_i)` for p1/p1³ (loss tiny), while for H/uniform
the scalar collision bound loses more but still stays above target.

## Phase-14 tasks

1. **w1:** independently implement the exact chain-rule/sequential conditional
   rows and φ(C) enumeration; verify lead pilot values at p1,p2,p1²,p1³,
   p1⊗p2,H (u1,s=.6),uniform n1-3; compute per-level `E C_i`, ranges of C_i,
   `E H(q_i)`, `E φ(C_i)`, Rphi; compute H×H n6, p1⁴ n4, p2² n4, p1²⊗p2,
   p1⁵ etc as feasible; exact/high-precision where possible.
2. **w2:** search for any candidate with Rphi≤0: additional u1-face vertices/LP
   points n=2,3, random convex mixtures, products, s=.6 candidates S62/S65/p*
   (need full joint q; use prior p distributions), n=2 S20; optimize/minimize
   Rphi if feasible; report min Rphi per n and any negative.
3. **w3:** analytic proof attempt: use `H(q_i)≥φ(C_i)`, structure of 7-symbol
   minimizers, simple bounds `φ(C)≥1−C`/`−ln C`, and relations of conditional
   collisions `C_i` to `Λ_n`, `q_x`, support/KKT, `nΛln(1/s)`; try prove
   `R_phi≥c n` (any c>0) uniformly, or identify the exact missing bound.
   Also check tensor factorization of q_i/C_i for H^{⊗m}: does Rphi scale
   linearly? Is φ(C) additive under products? (H(q_{p⊗r}) additive, but
   scalar bound may lose.) Report proof fragments/obstructions.
4. **w4:** compute Rphi/per-level C_i at window s=.6 candidates and other
   global candidates; search for negativity; compute H^{⊗m} scaling and
   products; exact rational if any point gives Rphi≤0; verify no counterexample.
5. **w5:** PTC audit: definitions/conventions, exact φ(C) minimization
   enumeration, chain-rule identity residuals, pilot values at requested
   points, `E C_i`/margins, proof/counterexample audits from w1-w4; deterministic
   PASS/FAIL harness.

## Deliverables

Root (lead): `PHASE14_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief.
Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
No unconditional Theta claim; EOH out of scope; corridor unchanged
`3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
