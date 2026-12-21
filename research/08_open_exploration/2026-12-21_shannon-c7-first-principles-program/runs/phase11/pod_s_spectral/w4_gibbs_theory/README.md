# Phase 11 / W4 — Gibbs coupling / conditional-entropy test at u1

**Worker:** `c7-pod-s/c7-s-w4` (task-101, tree-6be26c8968d658d3)
**Write scope:** `runs/phase11/pod_s_spectral/w4_gibbs_theory/` only.

## 0. Bottom line

Checked the Gibbs coupling/CE route numerically at uniform full-support, p_H
(n=3 hyperplane), p1 (n=1) and p2 (n=2). **The diagonal-atom CE lower bound is
not strong enough**: it is negative at uniform n=2,3 and below both the weak
and strong gap targets at p_H. No proof of the entropy gap/collision bound and
no counterexample obtained. No finite-only Θ(C7) claim.

## 1. Setup and exact identities

At u1: `m=θ^{-n}`, `p∈P_n`, `t_x=p_x/m∈[0,1]`,
`W^{⊗n}t=1`, `Σt=θ^n`; `K(x,y)=t_y W^{⊗n}_{xy}` has row sum 1 and stationary
distribution `t` (normalized `p=m t`); `q(x,y)=p_xK(x,y)` has marginals `p`.
Exact identities:

- `H(p)−L=m(−Σ_x t_x log t_x)` (`L=n logθ`);
- `H(Y|X)=H(p)−I_q=H−L+nΛ log(1/u1)`;
- hence `H−L=H(Y|X)−nΛ log(1/u1)`.

The CE bound under test is
`H(Y|X) ≥ mΣ_x t_x h(t_x)`, i.e.
`H−L ≥ mΣ_x t_x h(t_x)−nΛ log(1/u1)` (`h` binary entropy).
At n=2,3 uniform it gives a **negative** RHS, so it cannot even prove
positivity of the gap; at n=3 p_H its RHS is `.11746`, well below weak target
`.22486` and strong target `.29403`.

## 2. Numerical checks

All with natural logs; `ln(1/u1)=0.588...`.

| point | n | H−L | mΣ t h(t) | nΛln(1/u1) | CE RHS | weak target | strong target |
|---|---:|---:|---:|---:|---:|---:|---:|
| uniform | 1 | .746648 | .691790 | .309770 | **+.382020** | .074954 | .098012 |
| uniform | 2 | 1.493297 | .532707 | .619539 | **−.086832** | .149908 | .196023 |
| uniform | 3 | 2.239945 | .339059 | .929309 | **−.590250** | .224862 | .294035 |
| p_H | 3 | .294035 | .567493 | .450037 | **+.117456** | .224862 | .294035 |
| p1 vertex | 1 | .328376 | .380801 | .137860 | **+.242940** | .074954 | .098012 |
| p2 prior | 2 | .448010 | .492252 | .228519 | **+.263733** | .149908 | .196023 |

(Exact values in JSON; p_H CE RHS `.117456` verified by script.)

- **Uniform full-support** is in `P_n` for every n. At n=3:
  actual `mΣt h(t)=.339059` (for reference `h((θ/7)^3)=.3427`), subtract
  `3*(2u1/(1+2u1))*ln(1/u1)=.929309` gives **`CE RHS=−.59025<0`**, while
  actual `H−L=3ln(7/θ)=2.23994>0`. (Lead's approximate `−.5867`; exact value
  from script is `.59025`.)
- **p_H n=3**: actual gap `.294035`, CE RHS `.117456`; weak target
  `3*.0749539=.224862`, strong `.294035`. Thus CE alone misses both targets.
- **p1 n=1** passes CE; **p2 n=2** passes CE; but CE cannot certify the needed
  uniform lower bound because of uniform n≥2 and p_H margin.

## 3. Gibbs kernel / spectral gap at uniform

At uniform `p=1/7^n`, `t=(θ/7)^n` and `K=(θ/7)^n W^{⊗n}`; eigenvalues are
`(1+2u1 cos(2πk/7))/(1+2u1)`:
`1, 0.801938 (×2), 0.356896 (×2), 0 (×2)`.
Spectral gap `=1−0.8019377358=0.1980622642`. A simple spectral-gap argument
did not yield a quantitative lower bound on `H(Y|X)` reaching the target; the
uniform example shows the CE diagonal bound is looser than the actual
conditional entropy by a large margin at n≥2. Any proof through this route
needs a sharper lower bound on the **full conditional distribution**
`K(x,·)` (support/weights), a log-Sobolev/entropy-contraction inequality
strong enough for all p∈P_n, or a different entropy inequality.

## 4. Files

- [scripts/01_gibbs_ce.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase11/pod_s_spectral/w4_gibbs_theory/scripts/01_gibbs_ce.py>)
- [outputs/01_gibbs_ce.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase11/pod_s_spectral/w4_gibbs_theory/outputs/01_gibbs_ce.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase11/pod_s_spectral/w4_gibbs_theory/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
