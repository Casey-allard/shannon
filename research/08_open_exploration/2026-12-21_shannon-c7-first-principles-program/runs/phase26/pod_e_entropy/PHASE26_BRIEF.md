# Pod E — Phase 26 brief (goal round 25): test/prove universal R_J X-slice superadditivity, equality, iteration

**Program:** Shannon C7 first-principles program · **Phase:** 26 (goal round 25)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-146` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase26/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Test/prove the **universal X-slice superadditivity**
`R_J(p) ≥ Σ_a w_a R_J(p_a)` for **arbitrary probability distributions p**
(including non-face / non-minimizers), where `p_a=p(a,·)/w_a`,
`w_a=Σ_z p(a,z)` are first-coordinate slices normalized on `V_{n−1}` and
`R_J(q)=Σ_i −ln(E_q C_i)−target_q` is defined by the same u1 Gibbs kernel for
the slice (using slice energy `m_a=q^TW^{⊗(n−1)}q`). **Characterize equality**;
**check whether iteration gives an all-n linear entropy gap on P_n**.
Root sampled n=1 arbitrary p 25k points and found `R_J≥0`. Deliver
PHASE26_RESULTS/blocker/ledger. No invalid support-`E L`; no unconditional
Theta claim; EOH out of scope.

## Definitions/known facts

- For any probability `p` on `V_n` (not necessarily P_n):
  `W=W_{u1}`, `m=p^TW^{⊗n}p`, `q(x,y)=p_xp_yW_xy/m`,
  `K_x(y)=p_yW_xy/m`, `q_i(·|x,y_<i)`, `C_i=Σq_i²`;
  `R_J(p)=Σ_i−ln(E_q C_i)−nΛln(1/u1)`, `Λ=E[a]/n`, `target=E[a]ln(1/u1)`.
- **Phase25 w2** tested `R_J(p)≥Σw_aR_J(p_a)` on 10 face points and found it
  held (surplus H `.081251` since H slice R_J=0; p2 +.124613 with w2 weighted
  `.110084`, whereas w3/w4 exact weighted X-slice `.120482`; discrepancy to
  resolve; products +.205; uniform +.703599; S62 u1eval +.067947 min; etc).
  **Note Phase25 w4 negative gaps included first-level term**; the present
  inequality omits first-level term and may be different.
- **Slice facts (Phase25):** H n3 first slices are uniform affine lines
  (R_J=R2=R_phi=0); p2 slices nonface with R_J range 0–.399924, weighted mean
  `.120482`; H×H slices line⊗H R_J `.08125121`; products slice face. But
  these are face parents only; arbitrary p behavior unknown.
- Iteration: if `R_J(p)≥Σw_aR_J(p_a)` universally, iterate recursively to 1D
  slices: `R_J(p)≥Σ_{leaves z} mass(z) R_J(p_{leaf})`; with n1 `R_J≥0` gives
  `R_J≥0` all n (not automatically linear `c n` unless a per-level surplus
  or a quantitative leaf/n1 bound holds). Check whether repeated surplus
  sums to linear n or only constant; find worst/equality families where
  inequality is equality (e.g. point masses, product/codes, line-uniform
  slices?).

## Phase-26 tasks

1. **w1:** implement exact/high-precision arbitrary-p R_J evaluator and
   X-slice recursion for n1,n2,n3; verify known face values/surpluses; random
   arbitrary p (Dirichlet/uniform/sparse/near-crystal/atomic), compute
   `Δ=R_J(p)−Σw_aR_J(p_a)`, min Δ and any negative; equality cases.
2. **w2:** targeted optimization/search for violations of `R_J(p)≥Σw_aR_J(p_a)`
   over arbitrary distributions at n2/n3 (not just face): Dirichlet families,
   vertices/extreme/sparse/mixture supports, near p=δ, optimize Δ with
   SLSQP/Powell/multistart/random; report min Δ, any counterexample, equality
   families; also n1 R_J≥0 search/min.
3. **w3:** analytic proof attempt of universal superadditivity (entropy chain/
   conditional collision/Jensen/KKT-free); derive exact/inequality
   decomposition of R_J(p) vs slices; characterize equality; analyze iteration
   to 1D leaves and whether gives linear c n gap; identify exact obstruction
   or proof.
4. **w4:** numeric iteration tests: recursively slice to n1 leaves for
   n2/n3/n4 arbitrary p and face points; compute total leaf weighted R_J,
   accumulated surpluses per level, whether sum grows linearly; search for
   equality families/low-surplus; optimize Δ; any counterexample to linear
   gap.
5. **w5:** PTC audit: independent arbitrary-p R_J/slice evaluator; verify
   face surpluses/known values/weighted means; audit w1–w4 counterexample/
   equality/iteration claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE26_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
