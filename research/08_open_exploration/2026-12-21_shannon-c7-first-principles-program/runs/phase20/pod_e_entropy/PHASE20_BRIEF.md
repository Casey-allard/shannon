# Pod E — Phase 20 brief (goal round 19): nonconstant Bellman potential LP / contraction certificate

**Program:** Shannon C7 first-principles program · **Phase:** 20 (goal round 19)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-129` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase20/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.


## *** URGENT CORRECTION (Pod V audit, final) ***

The Phase-19 mixture R_full=.11489899 / c_cap=.01914983 was WRONG (script
double-counted p_y). Correct for mixture `0.8H×H+0.2H2×H2`:
`C_full=.199885639488`, `target=1.206808258269`, **`R_full=.403201620267`**,
`R_full/6=.06720027 > c_H=.027083737`. **RETRACT c_cap=.01914983**; use
`c=c_H=.02708374` only. H still tightest tested per-coordinate R_full
(.08125121/3=.02708374); H and H×H saturate at cH. Mixture root_B at cH is
`exp(−R_full+6cH)=exp(−.2406992)=.7862<1`, not a root>1 obstruction. All
c_cap-based claims in earlier sections are superseded. Correct Phase-19 record
in Phase20 root note: .11489899→.40320162.

## Mission

Build/fit a **nonconstant Bellman potential V** for the R_full/path-probability
operator (B) or R_rep/C-collision operator (A) on a finite reachable prefix
tree, verify `T V<=ρ³V` with terminal `V>=1` (and root normalization `V(root)<=1`
needed to derive the bound), via exact coefficient arrays/LP by symmetry; or
prove no linear-potential/ρ contraction exists; or find a positive-probability
cycle counterexample. Deliver PHASE20_RESULTS/blocker/ledger. No unconditional
Theta claim; EOH out of scope.

## CRITICAL target update (lead Phase-19 w2 finding)

Phase-19 w2 found the **non-product n=6 u1 face mixture
`0.8 H×H + 0.2 H2×H2` (`H2=ker((1,2,4)·x)`) has `R_full=.11489899`**, so
**`R_full/n=.0191498317 < c_H=.02708374`**. Thus the H margin `c=.02708374`
**cannot be a uniform target for R_full on n=6**: at this point
`R_full-6c=-.04760345<0`; any Bellman potential at c=.02708374 would need
root `V(root)>=1.0478>1` (B operator), so terminal≥1/root≤1 certificate
impossible there. **Use `c<=c_cap=.0191498317` (or any c<c_cap)** for R_full
target; this mixture is the new tightest known per-coordinate R_full point
(saturating at c=c_cap). Check whether an even lower R_full/n point exists;
R_rep may have a different cap (compute R_rep of this mixture).
At c=.02708374 H/H×H saturate; H density no longer min for R_full.
Report both c=0.02708374 (where fails at mixture) and c<=c_cap.

## Definitions

- `q_i(·)=Pr_q(Y_i·|X=x,Y_<i=y_<i)` (7-symbol rows support≤3); prefix
  `u=(x,y_1..y_i)`; `C_j=Σq_j²`.
- Operator A (R_rep): `T_A V(u)=E[∏_{j=1}³ C_{i+j} V(u_{i+3})|u]`;
  root expectation `E_q[∏C_j]=E[Z]`; `R_rep=-ln E Z-target`.
- Operator B (R_full): `T_B V(u)=E[∏_{j=1}³ q_{i+j}(Y_{i+j}|·) V(u_{i+3})|u]`;
  root expectation `=C_full=E_q[∏q_j(Y_j)]=Σ_xp_xΣ_yK_x(y)²`;
  `R_full=-ln C_full-target`.
- Target `ρ³=exp(−3Λln1/s−3c)`; c any >0 / c<=c_cap. Terminal
  `V(u_n)>=1`; if `TV<=ρ³V` on reachable prefix tree and `V(root)<=1`, tower
  gives `C_full<=ρ^n V(root)/V(terminal)<=ρ^n` ⇒ `R_full>=c n` (or E Z/R_rep
  for A). Without `V(root)<=1` certificate does not imply the bound.
- **Finite DAG fact:** for any finite acyclic prefix tree and any ρ>0, terminal
  `V=1`, backward recursion `V(u)=ρ^{-3} T V(u)` gives an exact harmonic
  potential satisfying `TV=ρ³V`; its root is `V(root)=Eproduct/ρ^n`
  (`E Z` for A, `C_full` for B). Thus root≤1 iff the desired averaged bound
  holds at that point; arbitrary-V LP is not an independent shortcut unless
  an additional structural/symmetry/low-degree restriction on V is imposed.
  Verify this numerically and report; fit LP min-root/dual and explicit
  nonconstant V arrays. Also test linear/low-degree potentials (e.g. V linear
  in indicator basis of prefix features, Csuf, energy) and show whether any
  strict contraction exists; H×H saturation/H boundary behavior.

## Candidates

H u1 n3, Hdef s=.6, H×H n6, non-product n6 mixture
`0.8H×H+0.2H2×H2` (R_full=.11489899, c_cap=.0191498317; get p/C_full/R_rep
from Phase-19 w2 output), p1 n1, p2 n2, p1³, p1⊗p2, uniform n3, S62, S65, p*,
S20, p1⁴,p2²,S20²; plus any lower-R_full/n point found.

## Phase-20 tasks

1. **w1:** implement finite prefix-tree LP for operator B (path-prob) and A
   (C-collision) on n=3 candidates and n=2/n=1 (block min3/n); variables V(u)
   for reachable prefixes; constraints `V(u)-ρ^{-3}T V(u)>=0`, terminal
   `V>=1`, objective minimize `V(root)`/max margin; report min root, V
   nonconstant array/stats, slack, for c=.02708374 and c=c_cap (and e.g. .019).
   Compare exact backward harmonic V; verify root=e^{-(R_full-cn)}/etc. Include
   n6 H×H/nonproduct via factored/compressed tree or report exact roots.
2. **w2:** fit/check nonconstant V on n=6 H×H and non-product mixture
   (symmetry/block factorization or exact arrays), and search for points with
   R_full/n < c_cap / lower cap; test positive-probability cycle counterexample
   (product≥threshold) for V=1/V candidate; report critical c.
3. **w3:** analytic: prove finite-DAG backward potential equivalence; analyze
   linear-potential/low-degree restriction (no linear contraction?); check
   whether a single V (function of prefix features independent of p) can work
   across candidates; H×H saturation/nonproduct mixture; update target c cap;
   derive obstruction or counterexample. No invalid support-E L.
4. **w4:** numerical V fit/check at s=.6 candidates and products; LP min-root
   and nonconstant V; compare root≤1 vs R_full/R_rep margins; c thresholds;
   any point root>1 at c=.02708 (nonproduct n6) and c_cap; search lower cap.
5. **w5:** PTC audit: independent LP/backward tensor verifier; check TV≤ρ³V
   residuals, terminal≥1, root values, nonproduct n6 R_full=.11489899 and
   c_cap; A/B operators; audit w1–w4 claims/counterexamples; deterministic
   PASS/FAIL.

## Deliverables

Root: `PHASE20_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
