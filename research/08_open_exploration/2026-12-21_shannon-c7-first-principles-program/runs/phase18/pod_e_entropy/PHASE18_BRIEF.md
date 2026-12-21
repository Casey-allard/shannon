# Pod E — Phase 18 brief (goal round 17): direct search R_J≤0 / R_full≤0 or uniform positivity

**Program:** Shannon C7 first-principles program · **Phase:** 18 (goal round 17)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-123` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase18/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

**Direct optimization/search for `R_J<=0` or `R_full<=0`** over u1 face/global
candidates (P3 face dim218, P2 face dim24, n1 exact, n6 products/non-product
mixtures as feasible), or prove uniform positivity `R_J>=c n`/`R_full>=c n`.
Known minimum of both is `.0812512111` at H n3 u1 (H×H `.16250242`); no
counterexample so far. Deliver PHASE18_RESULTS/blocker/ledger; no unconditional
Theta claim; EOH out of scope.

## Definitions / valid bounds (Phase 17 synthesis correction)

- `q_i=Pr_q(Y_i·|X=x,Y_<i)` (7-symbol rows support≤3), `C_i=Σq_i²` random;
  target `=nΛln(1/s)=E[a]ln(1/s)`.
- `R_phi=ΣEφ(C_i)−target`, `R2=ΣE[−lnC_i]−target`, `R_J=Σ−ln(E C_i)−target`
  (valid by per-level Jensen; `R_J≤R2`), `R_rep=−ln E[∏C_i]−target≤R2`.
- **`R_full=−ln C_full−target` with
  `C_full=Σ_x p_x C_x=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W²`.**
  Phase-17 synthesis: **R_full IS a valid lower bound on H−L**
  (`R_full≤H−L`) via full-row conditional Rényi-2/Jensen; **R_full and R2 are
  not ordered in general.** The w3 arbitrary-joint “counterexample” to
  `R_full≤R2` had the sign reversed; do not treat R_full as invalid. It is a
  valid target for search. `R_full` is not necessarily ≤R2, but all tested
  points so far satisfy R_full≤R2 as well; both min H `.08125121`.
- Tensor: `R_J`, `R_full`, R2, R_phi additive under products; H×H doubles;
  positive linear on products.
- Hierarchy verified: `R_rep≤R2≤R_phi≤H−L`, `R_J≤R2≤H−L`, `R_full≤H−L`.
  If uniform `R_J≥c n` or `R_full≥c n` proved: `H−L≥c n` ⇒
  `TRMI(c/lnθ)>0` ⇒ conditional `Θ<θ` via Phase-7. Any c>0 suffices.

## Known values (min H .08125121; all positive; no negative anywhere)

`R_J`: p1 `.20499990`; p2 `.23469653`; p1² `.40999981`; p1³ `.61499971`;
p1⊗p2 `.43969643`; H `.08125121`; H s=.6 `.16662106`; uniform n1/2/3
`.70359941/1.40719882/2.11079823`; S62 `.21074461`; S65 `.23244166`; p*
`.25273391`; S20 `.19338871`; BranchA `.20850467`; H×H `.16250242`.
`R_full`: p1 `.20499990`; p2 `.26091468`; p1⊗p2 `.46591458`; p2² `.52182935`;
H `.08125121`; H s=.6 `.16662106`; uniform `.70359941/1.40719882/2.11079823`;
S62 `.24157123`; S65 `.25948500`; p* `.23834819`; S20 `.21028498`; H×H
`.16250242`. R_J and R_full are close at H/uniform/p1 powers; differ at
non-symmetric/partially deterministic points.
- Known structure: H u1 `a∈{0,3}`, `C=[.587847,1,1]`, E C1 constant; P_n face
  affine dim 7^n−5^n; H is boundary with deterministic rows C2=C3=1; ordinary
  Hessian/convexity at H not usable. Per-coordinate positivity fails at H
  (delta `[+.381276,−.150012,−.150012]`); all prefix sums positive empirical.
- Phase-17 Pod S found no n6 non-product point below H×H for Rphi/R2; our task
  directly minimizes R_J/R_full.

## Phase-18 tasks

1. **w1:** exact fast evaluators for R_J and R_full on P2/P3 (sequential rows;
   C_full candidate formula) with verified known values; optimize over n=2 u1
   face (dim24) and n1 exact via SLSQP/trust-constr/multistart/random
   parameterizations; seek R_J≤0 or R_full≤0 or below-H values; report min and
   any negative.
2. **w2:** n=3 u1 face direct optimization (dim218): parameterize affine face
   via nullspace/LP vertices; SLSQP/Powell/coordinate/Random-UNIFORM mixtures
   from H, LP vertices, interior .99H+.01uniform; seek R_J≤0/R_full≤0 or min
   below H `.08125121`; report minima, gradient/slope at H if computable.
3. **w3:** analytic: attempt proof uniform R_J≥c n or R_full≥c n; check
   whether H/H^⊗m is global minimizer of R_J/R_full on u1 face; tensorization/
   reduction n3→n6; correct status of R_full (valid on H−L, not ordered R2);
   or derive obstruction/counterexample direction.
4. **w4:** evaluate/search n=4,5,6 products and non-product mixtures
   (H×H±perturbations, hyperplane/coset mixtures, LP/random face points) for
   R_J/R_full below H×H or ≤0; tensor additivity; any negative candidate. Also
   s=.6 candidates S62/S65/p*/S20.
5. **w5:** PTC audit: independent evaluator for R_J/R_full/C_full; verify min
   H values, all-positive table, tensor additivity, R_full validity direction
   per Phase17 synthesis, and audit w1-w4 optimization/counterexample claims;
   deterministic PASS/FAIL.

## Deliverables

Root: `PHASE18_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
