# Pod E — Phase 22 brief (goal round 21): prove R_J positivity or find a negative R_J point

**Program:** Shannon C7 first-principles program · **Phase:** 22 (goal round 21)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-134` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase22/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Attack the cleanest valid bound
**`R_J=Σ_i ln(1/(E C_i))−nΛ_n ln(1/s) = Σ_i −ln(E C_i)−target`**, where
`C_i=Σq_i²` are sequential conditional collisions. Either:
(a) **analytic proof** of uniform positivity `R_J≥c n>0` via collision
moments/variance/second moments, `−ln` expansions, KKT/global optimality,
support/energy; or
(b) **wider direct optimization/search for a negative R_J** (or below-H
value) over larger u1 face supports / non-product n6 / other window `s`.
Deliver PHASE22_RESULTS/blocker/ledger. No unconditional Theta claim; EOH
out of scope.

## Established facts (Phase 14–21)

- `q_i(·)=Pr_q(Y_i·|X=x,Y_<i)` 7-symbol rows support≤3; `C_i∈[1/3,1]`
  random; `E C_i` mean collision; `target=nΛln(1/s)=E[a]ln1/s`.
- **Valid inequalities:** `R_J=Σ−ln(E C_i)−target≤R2=ΣE[−lnC_i]−target≤R_phi
  ≤H−L`; `R_rep=−ln E[∏C_i]−target≤R2`; `R_full=−ln C_full−target≤H−L` with
  `C_full=E_q[∏q_j(Y_j)]`; `R_full,R2,R_J` not ordered in general. Tensor
  additive for R_J/R_full; `q_{p⊗r}=q_p⊗q_r`, C_i sequence concatenates.
- **R_J positive at all tested points; min `+.0812512111` at H n3 u1**
  (E C=[.587847,1,1], R_J/n=.02708374); H×H `.16250242`; H s=.6 `.16662106`;
  p1 `.20499990`; p2 `.23469653`; p1⊗p2 `.43969643`; uniform n1/2/3
  `.70359941/1.40719882/2.11079823`; S62 `.21074461`; S65 `.23244166`; p*
  `.25273391`; n2 S20 `.19338871`; BranchA s=.6 `.20850467`; H³ .24375363;
  p1⁴ .81999961; p2² .46939306; S20² .38677742. No negative found.
- Per-coordinate energy-weighted margins at H: delta=`[+.381276,−.150012,
  −.150012]`, sum `.081251`; S62 `[+.17993,+.03920,−.00838]`; S65
  `[+.18942,+.05580,−.01279]`; p* all positive; per-coordinate positivity
  fails, prefix sums positive empirically. H level1 C1 likely constant; C2=C3=1
  deterministic (variance0). Need global cross-coordinate argument.
- **Moment expansion idea:** for x∈[1/3,1], y=1−x∈[0,2/3],
  `−ln x = y+y²/2+y³/3+...`. Since `E[(1−C_i)²]=Var(C_i)+(1−E C_i)²`,
  `R_J ≥ Σ(1−E C_i)+½ΣVar(C_i)+½Σ(1−E C_i)²−target` (using first two
  lower terms); higher terms/tighter expansion or moments may help. At H
  `Σ(1−EC)=.412153<target .450037` (linear term alone fails by −.037884),
  but quadratic adds `.08495` and higher terms make exact `.531288`; so
  **variance/second-moment terms are essential**. Check whether KKT/global
  minimality can lower-bound `Σ(1−EC_i)` and `ΣVar(C_i)` or full moments.
- KKT: `W^{⊗n}p≥m1` equality on support; H boundary deterministic rows;
  ordinary Hessian/convexity at H not usable. Phase-18 optimization: n1 p1,
  n2 p2, n3 face 98 points all ≥H; no below-H. Need wider search.

## Phase-22 tasks

1. **w1:** exact fast R_J evaluator + invariance checks; compute collision
   moments `E C_i, E C_i², Var(C_i), Cov(C_i,C_j), E[(1−C_i)^k]` at all
   known candidates; evaluate lower-truncation bounds
   `Σ_{k=1}^K E[(1−C_i)^k]/k` or moment-based `−ln` lower bounds; identify
   which terms carry positivity; wider multistart optimization of R_J over
   P3/P2/n1/P4–6 products (SLSQP/Powell/kernel directions) for R_J<0 or
   below-H; report minima.
2. **w2:** targeted wider face search for negative/below-H R_J: more random
   LP vertices/mixtures, deformed H directions, non-product n6 mixtures,
   higher-support extreme rays, other s in window; exact evaluator; report
   min R_J and any negative/below-H; nonexsample coverage.
3. **w3:** analytic proof attempt for R_J≥c n using collision moments/variance/
   second moments, `−ln` expansions, KKT/global optimality/support/energy;
   derive explicit inequalities, prove what is possible, identify exact missing
   moment/KKT bound; test against H/S62/p* etc. Avoid invalid support-E L.
4. **w4:** compute/test candidate moment lower bounds and KKT-derived
   inequalities; search for where proposed bounds fail/are tight; optimize
   variance/second-moment terms; check n6 nonproduct/H×H; find any negative
   R_J or counterexample to a candidate proof inequality.
5. **w5:** PTC audit: independent R_J evaluator and moments, verify known
   min H .0812512111/all-positive table, tensor additivity, audit w1–w4
   optimization/counterexample/proof claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE22_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
