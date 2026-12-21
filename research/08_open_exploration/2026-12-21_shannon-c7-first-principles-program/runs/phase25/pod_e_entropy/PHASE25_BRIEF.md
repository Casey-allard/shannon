# Pod E — Phase 25 brief (goal round 24): all-n entropy slicing/induction proof attempt for R_J/R2/R_phi

**Program:** Shannon C7 first-principles program · **Phase:** 25 (goal round 24)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-144` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase25/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Attempt a **new all-n proof** of `R_J`/`R2`/`R_phi ≥ c n` using **slicing /
conditional face structure at u1 and entropy chain rule**; in particular
**test whether slices of global minimizers are face points** (`P_{n−1}`) and
seek a valid **induction/amortized potential**. **No invalid support-`E L`**
(Phase15 retracted; support size gives an upper bound `H(Y|X,a)≤E L(a)`).
Deliver PHASE25_RESULTS/blocker/ledger. No unconditional Theta claim; EOH out
of scope.

## Slicing setup / questions

- Global p on `V_n=(F7)^n` at u1 (`p∈P_n=ker R_n∩Δ`, `W^{⊗n}p=θ^{-n}1` on
  support, KKT `≥`). For first coordinate `a∈F7`, slice
  `p^{(a)}(z)=p(a,z)` on `V_{n−1}`, mass `w_a=Σ_zp(a,z)`, normalized
  `p_a=p^{(a)}/w_a` when `w_a>0`.
- **Test A:** Is `p_a∈P_{n−1}` (u1 face)? Check energy/KTT
  `W^{⊗(n−1)}p_a` vs `θ^{-(n−1)}1`, Fourier zeros/support, and R_J/R2/R_phi
  values. Known products: p1^k slices p1^{k−1}∈face; p1⊗p2 slices p2∈P2 for
  a∈supp p1; p1² slices p1. **What about p2 n2 slices (P1?), H n3 slices
  (uniform on affine lines), H×H, S62/S65/p*, p_outer?** Likely many slices
  are NOT face points; quantify.
- **Test B:** Other conditional structures: slices fixing last coordinate or
  conditioning on Y1; conditional measures of suffix coordinates given
  X=x,Y1; row/column blocks. Check whether any block/conditional is face or
  satisfies a modified KKT/amortized inequality.
- **Slicing identities:** decompose `R_J/R2/R_phi` via entropy chain rule:
  e.g. `H(Y|X)=H(Y_1|X)+H(Y_{>1}|X,Y_1)`; `R2=Σ_i E[−ln C_i]−target` with
  `C_1` first-level followed by conditional suffix levels; can weighted slice
  R_J/R2/R_phi of `p_a` plus first-level term/target decomposition yield an
  induction `f(n)≥f(n−1)+δ`? Test exact identities/numeric residuals.
- **Amortized potential:** seek `Φ(p)` or per-slice inequality with
  compensation for non-face slices (e.g. boundary/KKT slack, energy
  mismatch, entropy surplus) such that `R_J(p) ≥ c n` inductively; check
  known tight H (slices line uniforms?) and H×H, products.

## Known values (to verify)

H n3 u1 R_J `.0812512111` (min), R2 `.08125121`, R_phi `.15249066`; H×H
R_J `.16250242`; p2 n2 R_J `.2346965315`, B2 `.2261146694`; p1² `.40999981`;
p1 `.20499990`; uniform n2 R_J `1.40719882`; uniform n3 `2.11079823`;
S62 `.21074461`; S65 `.23244166`; p* `.25273391`; p1³ `.61499971`;
p1⊗p2 `.43969643`. R_J valid `R_J≤R2≤R_phi≤H−L`; R2/R_phi for p2 etc.
H has deterministic rows C2=C3=1 and H slices likely non-face line uniforms,
so naive "slices∈face + induction" may fail exactly at tight point H; check.

## Phase-25 tasks

1. **w1:** compute slices p_a at u1 for p1,p2,p1²,p1³,p1⊗p2,H,H×H,S62/S65/p*,
   uniform etc; test membership in P_{n−1} (energy/KKT/Fourier zeros), support
   sizes, R_J/R2 values of slices; report which are face/nonface, exact
   line-slice examples at H; check p2 slices.
2. **w2:** derive/test slicing/entropy-chain decompositions of R_J/R2/R_phi
   into first-level/slice terms numerically at known points; test candidate
   induction inequalities/amortized potentials; report identities/residuals
   and where they fail/pass.
3. **w3:** analytic: attempt proof of uniform R_J/R2/R_phi≥c n by induction
   using slices/conditional face/KKT plus amortized potential; analyze whether
   non-face slices can be controlled by boundary slack/tensor additivity;
   identify exact obstruction or valid induction theorem; no invalid support-E L.
4. **w4:** compute/test worst slices, conditional blocks, slice energy/slack;
   search for a counterexample to slice-face claim or amortized inequality;
   optimize potential/correction terms; check H,H×H,nonproduct n6.
5. **w5:** PTC audit: independent slice evaluator/face membership tests,
   known values, audits of w1–w4 proof/counterexample/amortized claims;
   deterministic PASS/FAIL.

## Deliverables

Root: `PHASE25_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
