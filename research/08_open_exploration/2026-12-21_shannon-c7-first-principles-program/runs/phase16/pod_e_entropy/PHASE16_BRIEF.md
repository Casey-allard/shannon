# Pod E — Phase 16 brief (goal round 15): Jensen collapse R_rep of R2; identity check

**Program:** Shannon C7 first-principles program · **Phase:** 16 (goal round 15)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-117` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase16/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Test the new Jensen collapse of `R2`:
`Z=∏_i C_i` (random over `x,Y_{<i}` under q; `C_i=Σ q_i²` sequential
conditional collision), `R_rep:=−ln E_q[Z]−nΛ_n ln(1/s) ≤ R2=Σ_i E[−ln C_i]−
nΛln(1/s)` (Jensen). Check proposed identity
`E Z = m^{-2} Σ_x p_x p_y² W_xy²` (summed x,y) and evaluate `R_rep` at
H u1, H×H, p2, p1, uniform, etc.; seek uniform proof of `R_rep>=c n` or
falsify only this relaxation. Deliver PHASE16_RESULTS/blocker/ledger.

## Lead pilot — identity FAILS at p2; R_rep positive at tested points

- **Identity `E Z = m^{-2}Σ p_x p_y²W_xy²`** (candidate `=Σ_x p_x Σ_y K_x(y)²`):
  - holds at n=1 and at H u1 (E Z=.587847182779, both), H s=.6 (.533160637933);
  - **FAILS at p2 n2:** actual `E_q[∏ C_i]=.617499500040`, candidate
    `m^{-2}Σp_xp_y²W²=.612973524595` (difference `.004525975445`, ~.74%).
  - Reason: candidate equals `E_q[Σ_y K_x(y)²]` (full row collision), not
    `E_q[∏ C_i]` (product of sequential conditional collisions). In general
    `Σ_y K_x(y)² != ∏_i C_i(x,Y_{<i})`; identity holds only special cases
    (n=1, or C_i deterministic/constant such as H where C2=C3=1 and C1 const).
- **R_rep pilot** (`−ln E Z−target`): p1 n1 `+.20499990` (E Z=.7097372833;
  R2=.263963); p2 n2 `+.25355816` (E Z=.6174995000; R2=.311469; Jensen gap
  .0579106); H u1 `+.08125121` (E Z=.5878471828; equals R2 — C1 constant,
  C2=C3=1); H s=.6 `+.16662106` (=R2); H×H n6 `+.16250242=2×H` (expect
  equality); uniform: C_i constant `.362994` ⇒ Z constant, R_rep=R2
  (n1 .703599 etc.). R_rep positive at all these; no negative yet.

## Established definitions / Phase-14 facts

- `q_i(·)=Pr_q(Y_i=·|X=x,Y_<i=y_<i)`; chain rule exactly;
  `C_i=Σq_i²` random over `(x,y_<i)`; `R2=E[−ln∏C_i]−target`, `target=nΛln(1/s)`,
  `μ=E[a]=nΛ`. Phase 14 R2 positive all tested: min H u1 `+.08125121`;
  Rphi valid too (min +.15249066 H u1); tensor additivity of R2/Rphi.
- H u1 `a∈{0,3}`, C=[.587847,1,1]; Hdef s=.6 C=[.533161,1,1];
  p1 C∈[.364666,1] E C=.709737; p2 C ranges; uniform C=.362994 constant;
  S62/S65/p* etc C_i values in Phase-14 reports.
- **Phase-15 correction:** support-size `H(Y|X)>=E[L(a)]` invalid; Sgap
  empirical only. Not relevant to R2/R_rep (valid via entropy inequality).
- Phase-12 Fourier-width false; true collision/entropy floors and weak TRMI
  remain open/unrefuted: prove `R_rep>=c n>0` or `R2>=c n>0` would give
  `H−L>=c n`? Wait `R_rep` derived from R2: since `E[−lnZ]>=−ln EZ`,
  `R2=E[−lnZ]−target>=R_rep`; `R_rep>=c n` ⇒ `R2>=c n` ⇒ `H−L>=?`
  H(Y|X)=ΣEH(q_i)>=ΣE[−lnC_i]? Since H(q_i)>=−ln C_i; yes
  `H(Y|X)>=E[−lnZ]=R2+target`; so R2≥c n ⇒ H−L≥c n; R_rep≥c n ⇒ R2≥c n
  ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7.
  If R_rep negative at some point, only this stronger relaxation dies
  (R2 itself may stay positive).

## Phase-16 tasks

1. **w1:** independently implement actual `E_q[Z]`/`R_rep` (enumerate x and
   y-paths under K_x or nested dynamic programming) and candidate formula;
   verify identity failure at p2 and values p1,H u1,H s=.6,H×H,uniform;
   compute R_rep at all known candidates (p1²,p1³,p1⊗p2,p2²,S62,S65,p*,S20,
   BranchA,etc.), compare R2, Rphi, find min R_rep/R_rep per n, any negative.
2. **w2:** search for candidates where R_rep≤0 (kills this relaxation): u1-face
   LP vertices/mixtures, products, uniform/H; compute E Z/R_rep; report min and
   any negative; check identity failure cases.
3. **w3:** analytic: derive/refute identity; find correct expression/bounds for
   E[∏C_i]; try prove uniform `R_rep>=c n>0` via Jensen/conditional collisions/
   q_x/PZ/KKT; or identify obstruction (Jensen gap large). Check tensor scaling:
   for product q, C_i sequences/ Z factor? E Z multiplicative? R_rep additive?
4. **w4:** compute R_rep/R2 at window s=.6 candidates and products; search
   counterexample; verify identity failure there; exact rational if negative.
5. **w5:** PTC audit: implement E Z both by exact enumeration and candidate
   formula, verify failure at p2, check R_rep≤R2 and pilot values, audit w1-w4,
   deterministic PASS/FAIL.

## Deliverables

Root: `PHASE16_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
