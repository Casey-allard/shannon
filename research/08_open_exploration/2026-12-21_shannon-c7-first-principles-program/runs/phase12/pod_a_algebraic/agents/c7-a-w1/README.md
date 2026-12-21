# c7-a-w1 — Phase 12: Gibbs variational dual with local potentials at u1

**Agent:** `c7-pod-a/c7-a-w1` (Pod A direct worker). **Tree/task:** tree-6be26c8968d658d3, Phase-12 task-107.
**Scope:** wildcard idea 4 — Gibbs variational dual with translation-invariant 1-body/2-body
(and full local 1+2-body) potentials on the u1 face `P_n` for n=2,3.
**Write scope:** this directory only.

## 0. Summary

- Implemented the local Gibbs dual `D_f(p)=E_p[f]+log sum_x e^{-f(x)}`
  for translation-invariant 1-body, 2-body, 1+2-body classes and full
  (non-translation-invariant) local 1+2-body classes, with the inner LP over
  `P_n` and alternating minimization over `(p,f)`.
- **Bound direction is one-sided: `H(p) <= D_f(p)` for every p,f.** Gibbs
  gives an **upper bound on entropy**, never a lower bound.  The only
  certification this inequality can give is a **counterexample** if some
  explicit `(p,f)` has `D_f(p) < target` (then `H(p)<=D_f(p)<target`).
  Minimizing `U_min(f)=logZ_f+min_{p in P_n} E_p f` over f is the meaningful
  best upper-envelope computation; **maximizing** over f is not a lower
  certificate (it makes the upper bound larger; see section 1).
  Likewise inner **max** `logZ_f+max_P E_p f` bounds max entropy from above,
  not the desired minimum.
- **n=3:** alternating local-dual search gave best (minimum) values
  `D≈4.5732` (full12), `4.6227` (ti12), `4.7107` (ti2), `4.5829` (ti1),
  **all strictly above `ln49=3.8918202981106265`**; no `D<ln49` and hence no
  counterexample to `H>=ln49` was found.  At the known hyperplane minimizer
  `p_H` (support49, `H=ln49`), every local class, including full
  non-translation-invariant 1+2-body, has `D_local(p_H)=ln343=5.83773045`
  (gap `ln7=1.94591`); `f=0` is optimal numerically.  Thus local potentials
  are far from tight on the global hyperplane minimizer and **nonlocal /
  global-constraint terms are required** for a tight Gibbs representation.
- **n=2 sanity:** local dual minimum found `≈3.00189` (full12) to `4.58`
  (ti1), all above the gated floor `(4/3)ln7=2.59455`; no `D<floor`.
  At the known nonlinear vertex `p2` (.56, H=2.82645729), full12 reaches
  `D=H` to `1.3e-15`, while ti1/ti2/ti12/full1 have gaps ~`1.03–1.06`;
  full local 1+2-body is tight at this sparse vertex but translation-invariant
  local potentials are not.

## 1. Rigorous direction of the Gibbs variational inequality

For any probability `p` on `X=Z7^n` and any potential `f:X->R`,
```
q_f(x)=e^{-f(x)}/Z_f,  Z_f=sum_x e^{-f(x)},
D_f(p):=E_p[f]+log Z_f = H(p)+D_KL(p||q_f) >= H(p).
```
Equality iff `p=q_f`.  Therefore:
- `H(p) <= D_f(p)` for every p,f (Gibbs upper bound).
- For fixed f, `min_{p in P_n} H(p) <= min_{p in P_n} D_f(p)=U_min(f)`.
  `U_min(f)` is an **upper bound** on the minimum entropy.  If for some
  explicit f (or p) `U_min(f)<target`, the LP minimizer p has
  `H(p)<=D_f(p)=U_min(f)<target`, a counterexample.
  `inf_f U_min(f)=min_{p in P_n}H(p)` when all potentials are allowed
  (choose `f=-log p`), so minimizing `U_min` over local f is the standard
  Gibbs upper-envelope approximation.  If the local minimum is `>=target`,
  it gives **no lower-bound certificate**.
- **Maximizing** `U_min(f)` over f is not a valid lower certificate: it
  merely picks a worse upper bound.  (Similarly, `max_P D_f` is an upper
  bound on the maximum entropy, not a lower bound on the minimum.)
- To certify `H>=target` one needs an inequality bounding entropy **from
  below** (e.g. a lower-bound dual/convex-envelope or direct inequality),
  not the Gibbs variational inequality.  At best a local-potential Gibbs
  computation can find counterexamples (`D<target`) or quantify the
  upper-envelope gap.

## 2. Implemented classes and optimization (`01_gibbs_local_dual.py`)

`P_n={p>=0,sum p=1, Fourier(p)(k)=0 for k in B^n\{0}}`; `B={0,±1,±2}`.
Inner problem for fixed f is the LP `min_{p in P_n} E_p f` (HiGHS), plus
`logZ_f`.  Potential classes:
- `ti1`: translation-invariant one-body `sum_i phi(x_i)` (built with all
  nonconstant coordinate-delta features; SVD removes redundancies);
- `ti2`: translation-invariant two-body `sum_{i<j} psi(x_i-x_j)`;
- `ti12`: shared translation-invariant one-body + two-body;
- `full12`: full non-translation-invariant local 1-body and 2-body potentials
  `sum_i phi_i(x_i)+sum_{i<j} psi_{ij}(x_i,x_j)`.

Alternating minimization: given `theta`, solve inner LP for p; compute
`D`; then minimize the convex function `D_theta(p)` at fixed p by L-BFGS
(gradient `E_p F - E_{q_f} F`); repeat.  Two seeds per class/n.

Results of alternating search (`outputs/01_gibbs_local_dual.json/.log`):

| n | class | best D found | H at that p | target |
|---:|---|---:|---:|---:|
| 2 | ti1 | 3.055276 | 3.055276 | 2.594547 |
| 2 | ti2 | 3.473548 | 3.017201 | 2.594547 |
| 2 | ti12 | 3.062805 | 2.989813 | 2.594547 |
| 2 | full12 | 3.001890 | 3.001890 | 2.594547 |
| 3 | ti1 | 4.582913 | 4.582913 | 3.891820 |
| 3 | ti2 | 4.710719 | 4.551925 | 3.891820 |
| 3 | ti12 | 4.622710 | 4.464036 | 3.891820 |
| 3 | full12 | 4.573196 | 4.480042 | 3.891820 |

None below target; all returned p have H≥target as well.  At n=3 the best
local-dual value is about `4.5732`, strictly above `ln49=3.89182`.

## 3. Local dual at known face points (`02_local_dual_known_points.py`)

For fixed known p, minimize `D_f(p)` over f in each class (convex; L-BFGS
with two starts).

| point | H(p) | floor | ti1 D | ti2 D | ti12 D | full1 D | full12 D |
|---|---:|---:|---:|---:|---:|---:|---:|
| n2 p2 (.56) | 2.826457 | 2.594547 | 3.859198 | 3.888331 | 3.857287 | 3.859198 | **2.826457** (gap 1e-15) |
| n3 hyperplane p_H | 3.891820=ln49 | 3.891820 | 5.837730 | 5.837730 | 5.837730 | 5.837730 | 5.837730 |
| n3 p1^{\otimes3} | 4.582913 | 3.891820 | 4.582913 | 5.580301 | 4.582913 | 4.582913 | 4.582913 |
| n3 p2⊗p1 | 4.354095 | 3.891820 | 5.386835 | 5.824787 | 5.384924 | 5.386835 | 4.354095 |

Observations:
- At the n=3 hyperplane `p_H`, all local classes give exactly
  `D=ln343=5.83773`; the best is `f=0` (uniform Gibbs reference), gap
  `ln7=1.94591` above `H=ln49`.  So no finite 1/2-body local potential
  captures the global hyperplane constraint; **nonlocal terms are required**
  for tightness at p_H.  (This is an obstruction to tightness of the Gibbs
  upper envelope, not a proof of a lower bound.)
- At n=2 p2, full12 is tight (`D=H`), showing full local potentials can be
  tight at sparse nonlinear vertices; translation-invariant 1/2-body are not.
- At n=3 p1^{\otimes3}, ti1/full1/full12 (and ti12) are tight at the product
  point; at p2⊗p1 only full12 is tight.

## 4. Interpretation / feasibility of a local-potential finite certificate

- The strict values **above** `ln49` for the local Gibbs dual mean local
  potentials do not find a counterexample and their best upper envelope is
  loose; they do **not** certify `H>=ln49`.
- A finite local-potential **Gibbs** certificate for `H>=ln49` is not
  possible in principle: Gibbs bounds entropy from above.  Even allowing
  nonlocal f makes the bound tight at known minimizers (`f=-log p_H` gives
  D=H=ln49) but still does not prove a lower bound.
- For local f specifically, the gap at `p_H` (`D=ln343` vs `ln49`) shows that
  a finite-range local potential cannot even reproduce the hyperplane
  minimizer; nonlocal/global terms (e.g. an indicator/linear-code constraint)
  are needed for tightness.  A genuine lower-bound certificate must use a
  different inequality (lower-bound entropy dual, collision/uncertainty
  argument, etc.), not Gibbs variational upper bounds.

## 5. Files / reproduce

Scripts:
- `01_gibbs_local_dual.py` — classes, inner LP, alternating minimization.
- `02_local_dual_known_points.py` — fixed-point local dual values.
- `03_inner_lp_extremes.py` — inner min/max LP extremes (written; not run at
  Phase-12 close-out; no outputs used in this report).

Outputs:
- `outputs/01_gibbs_local_dual.json/.log`
- `outputs/02_local_dual_known_points.json/.log`

Run with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

No proof or counterexample to `H>=ln49` is claimed; all values are numerical
optimization results.  No Θ(C7) bound.
