# Submission — c7-pod-s/c7-s-w4, Phase 11 (task-101)

**Scope:** `runs/phase11/pod_s_spectral/w4_gibbs_theory/` only. Prior dirs read-only.

## Result (Gibbs/CE route obstruction; no proof, no counterexample)

Verified Gibbs coupling/CE identities and tested the diagonal-atom CE lower bound
`H−L ≥ mΣ t_x h(t_x) − nΛ ln(1/u1)` at u1. It is **too weak**:

| point | n | H−L | mΣt h(t) | nΛln(1/u1) | CE RHS | weak target | strong target |
|---|---:|---:|---:|---:|---:|---:|---:|
| uniform | 1 | .746648 | .691790 | .309770 | +.382020 | .074954 | .098012 |
| uniform | 2 | 1.493297 | .532707 | .619539 | **−.086832** | .149908 | .196023 |
| uniform | 3 | 2.239945 | .339059 | .929309 | **−.590250** | .224862 | .294035 |
| p_H | 3 | .294035 | .567493 | .450037 | **+.117456** | .224862 | .294035 |
| p1 | 1 | .328376 | .380801 | .137860 | +.242940 | .074954 | .098012 |
| p2 prior | 2 | .448010 | .492252 | .228519 | +.263733 | .149908 | .196023 |

- Uniform full-support is in P_n for all n. At n=3 CE RHS `−.590250<0` while actual gap `2.239945>0` ⇒ CE bound alone cannot even prove positivity.
- At n=3 p_H, CE RHS `.117456` < weak target `.224862` < strong `.294035`, so cannot prove either target.
- n=1 p1 and n=2 p2 pass CE; n=2,3 uniform and p_H show it is not a valid route to a uniform floor.

### Gibbs kernel identities/spectrum

`m=θ^{-n}`, `t=p/m∈[0,1]`, `W^⊗n t=1`, `Σt=θ^n`, `K(x,y)=t_yW^⊗n_xy` Markov, stationary t (normalized p). `H(p)−L=m(−Σt logt)`, `H(Y|X)=H−L+nΛln(1/u1)`. Uniform kernel `K=(θ/7)^nW^⊗n` has eigenvalues `1,.801938×2,.356896×2,0×2`, spectral gap `.1980622642`; simple spectral-gap bound did not reach target and CE is loose at uniform n≥2. A proof needs sharper lower bound on full conditional `K(x,·)` (support/weights), entropy contraction/log-Sobolev strong enough for all P_n, or another inequality.

## Files

`README.md`, `submission.md`; `scripts/01_gibbs_ce.py`; `outputs/01_gibbs_ce.json`.
