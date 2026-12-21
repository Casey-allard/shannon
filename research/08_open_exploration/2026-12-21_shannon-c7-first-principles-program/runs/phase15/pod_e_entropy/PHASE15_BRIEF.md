> **CORRECTION (added at finalization):** the support-size step `H(Y|X)>=E[L(a)]` suggested below is INVALID (support gives an upper bound; see PHASE15_RESULTS.md/BLOCKER.md and Pod V audit). Sgap values are empirical diagnostics only, not bounds.

# Pod E — Phase 15 brief (goal round 14): support-size bound and lower bounds on Lambda

**Program:** Shannon C7 first-principles program · **Phase:** 15 (goal round 14)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-115` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase15/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Attempt a **uniform proof** of `R_phi=Σ_i Eφ(C_i)−nΛ_n ln(1/s)>=c n` or
`R2=Σ_i E[−ln C_i]−nΛln(1/s)>=c n` (or any weak entropy gap). New lead
suggestion: **support-size bound** `H(Y|X)>=E[L(a)]`,
`L(a)=log C(n,a)+a ln2`, where `a=a(x,Y)` under q (for fixed X=x, the number
of Y with a(x,Y)=a is `C(n,a)2^a`). Explore whether this plus a lower bound
on `Λ` (or more careful support/collision argument) yields a uniform positive
gap. Or find a certified-global counterexample. Deliver PHASE15_RESULTS/
blocker/ledger; no unconditional Theta claim; EOH out of scope.

## Lead reduction/analysis (verify independently)

- `H(Y|X)=H(Y,a|X)`? More precisely conditional on `X,a`, Y lies in a set of
  size `C(n,a)2^a` (choose adjacent coordinates and ± direction), so
  `H(Y|X)>=H(Y|X,a)>=E[log C(n,a)+a ln2]` (all logs natural; entropy of uniform
  on that support is log count). Equivalently direct refinement over the
  partition by a.
- Define `μ=E_q[a]=nΛ_n`, `L(a)=log C(n,a)+a ln2`, and
  `Sgap=E[L(a)]−nΛ_n ln(1/s)=E L(a)−μ ln(1/s)`.
  Then `H(p)−L_n=H(Y|X)−μln(1/s)>=Sgap`.
- Since `log C(n,a)>=0`, `L(a)>=a ln2`, so
  **`E L(a)>=E[a]ln2=μln2`**, hence
  **`Sgap>=μ(ln2−ln(1/s))>=μ(ln2−ln(1/u1))=:κ μ`**, where
  `κ=ln2−ln(1/u1)=.693147−.588?≈.1045` (compute exact). Equality in
  `L(a)>=a ln2` iff `a∈{0,n}` a.s. (since `C(n,a)>1` for `1<=a<=n−1`).
  So the crude support bound gives `Sgap>=κ μ`; to get `Sgap>=c n` uniformly
  need `μ=nΛ>= (c/κ)n`, i.e. a uniform **lower bound `Λ>=Λ0>0`** (or quantify
  extra `E log C(n,a)` from interior a, or use stronger R2/φ).
- Root observed Sgap positive: H u1 `+.0797`, p* `+.383`, S62 `+.344`, S65
  `+.359`. Lead quick note: p1 n1 Sgap is smaller: a distribution
  `{0:.765887,1:.234113}`, `E L=.234113 ln2=.16228`, target `.13786`, Sgap
  `≈+.02442`; uniform n1 Sgap `≈+.0549`; p2 n2 `≈+.1938`. **Compute exact
  Sgap minimum over all candidates; p1 may be tightest.** Equality route is
  a∈{0,n}; H u1 has a∈{0,3}, Sgap=μ(ln2−ln(1/u1))=`+.0797`; p1 has
  a∈{0,1} interior (n=1), L(1)=ln2, hence Sgap=κμ with μ=.234113.
- For n=1, Λ=μ; p1 μ=.234113. Known Λ values: p1 .234113; p2 .194034;
  H u1 .254749; Hdef s=.6 .301676; uniform u1 Λ=.526048; p* s=.6 E[a]=.388861,
  n=3 Λ=.129620; S62 E[a]=.504709, Λ=.168236; S65 .5256,Λ=.1752; n2 S20
  μ=.388068,Λ=.194034. **Known minimum Λ≈.1296 at p* n3 s=.6.** If uniform
  Λ>=Λ0 e.g. .1, support bound gives Sgap>=κΛ0 n; even tiny Λ0>0 suffices
  for positive beta/conditional Theta<θ. But no lower bound on Λ is proved.

## Phase-15 tasks

1. **w1:** implement/compute exact a-distribution and support bound
   `Sgap=E[log C(n,a)+a ln2]−μln(1/s)` for all known candidates (p1,p2,p1²,
   p1³,p1⊗p2,H u1/s=.6,uniform n1-3,S62,S65,p*,S20,BranchA,products). Report
   min Sgap, E L, μ, Λ, gap vs Rphi/R2; verify lead p1 `.02442`, root values
   H `.0797`, p* `.383`, S62 `.344`, S65 `.359`. Test `Sgap>=κμ` and equality
   cases; exact rational where possible.
2. **w2:** search for candidates with small/negative Sgap or small μ/Λ:
   u1 face LP vertices/random mixtures n=2,3, products; compute a-distribution
   and Sgap, μ; find minimum known Λ and whether any face point has Λ→0;
   attempt construct a∈{0,n}-like points/codes (note codes not global for
   s<1). Any negative Sgap or tiny Λ report.
3. **w3:** analytic: try prove uniform lower bound on Λ_n=E_q[a]/n for
   global minimizers on window (from KKT/global minimality/energy/
   non-crystallinity/q_x/PZ/reverse envelope/face geometry), or prove
   `Sgap>=c n` directly using interior-a `log C(n,a)` extras without Λ lower
   bound. Identify exact missing lemma; test against codes/crystals.
4. **w4:** compute Sgap/Λ at window s=.6 candidates and products/global search;
   test formulas; look for counterexample with negative Sgap or small Λ; exact
   rational if found.
5. **w5:** PTC audit: verify support bound proof/refinement
   `H(Y|X)>=E L(a)`, `Sgap>=κμ`, equality characterization `a∈{0,n}`,
   candidate values/min, any proof/counterexample; deterministic PASS/FAIL.

## Deliverables

Root (lead): `PHASE15_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief.
Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
No unconditional Theta claim; EOH out of scope; corridor unchanged
`3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
