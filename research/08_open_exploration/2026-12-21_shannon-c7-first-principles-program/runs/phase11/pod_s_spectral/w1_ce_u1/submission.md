# Phase 11 submission — `c7-s-w1`: Gibbs coupling / conditional entropy at u1

**Scope:** Phase 11, Pod S, task-101. Write scope only this directory.
**Verdict:** Gibbs identities verified; **CE lower bound is not uniformly positive** and cannot prove the entropy/collision gap. No counterexample to the gap; no finite-only `Theta(C7)` claim.

## 1. Exact coupling and t-parametrization

At `u1=1/(2cos(pi/7))`, `θ=7/(1+2u1)`, `m=θ^{-n}`, `W=W_{u1}^{⊗n}`, `L_n=nlnθ`:
```
P_n=ker R_n∩Δ  ⇔  p≥0, sum p=1, Wp=m1.
t:=p/m∈[0,1]^N,  Wt=1,  sum t=θ^n,  t=r1+z (r=(θ/7)^n, z∈ker W, Fourier support Z).
```
Gibbs coupling `q_{xy}=p_x p_y W_{xy}/m = m t_x t_y W_{xy}` has marginals `p` (since `Wp=m1`); `K(x,y)=t_y W_{xy}` is row-stochastic with stationary `t`. Let
`a(x,y)=#{i:x_i~y_i}`, `Λ=E_q[a]/n=(m/n)Σ_{x,y}t_x t_y W_{xy}a(x,y)`.
Then
```
H(p)−L_n = H(Y|X) − nΛ ln(1/u1).                                  (1)
```
The conditional law `Y|X=x` has diagonal atom `t_x=p_x/m`. A law with atom mass `t` has entropy `≥h(t)`, hence
```
CE(p) := m Σ_x t_x h(t_x) − nΛ ln(1/u1) = Σ_x p_x h(p_x/m) − nΛ ln(1/u1) ≤ H(p)−L_n.   (2)
```

## 2. Numerical test: CE is negative at uniform and below targets at hyperplane

`scripts/01_ce_probe.py` builds `W^{⊗n}` and the adjacency-count matrix exactly and evaluates (2). Key values (`outputs/01_ce_probe.json`):

| point | H | gap H−L | term `mΣth(t)` | Λ | CE RHS |
| :--- | ---: | ---: | ---: | ---: | ---: |
| uniform n=1 | 1.945910149 | 0.746648261 | 0.691789617 | 0.526047542 | **+0.382019891** |
| uniform n=2 | 3.891820298 | 1.493296523 | 0.532707001 | 0.526047542 | **−0.086832451** |
| uniform n=3 | 5.837730447 | 2.239944784 | 0.339058823 | 0.526047542 | **−0.590250355** |
| n=1 face vertex | 1.527637785 | 0.328375897 | 0.380800879 | 0.234113181 | +0.242940381 |
| n=3 hyperplane (49-uniform) | 3.891820298 | 0.294034635 | 0.567492909 | 0.254749321 | **+0.117455862** |
| Phase-8 n=2 random vertex | 2.913449425 | 0.514925650 | 0.494813464 | 0.269430737 | +0.177498092 |
| Phase-8 n=3 random vertex | 4.478590781 | 0.880805118 | 0.581815888 | 0.333884389 | **−0.008020206** |

Uniform has `Wt−1=0`; n=2/n=3 `Wt−1` residuals `≤6e−15`/`≤8e−12`. At uniform n=3:
`t=(θ/7)^3=.1064643827`, `h(t)=.3390588234`, `Λ=2u1/(1+2u1)=.5260475418`,
`nΛln(1/u1)=.9293091787`, CE `=−.590250355`. (Lead's approximate
`h(.1065)=.3427`, CE≈`−.5867`; exact values give the slightly more negative
`−.590250`; same conclusion.) For general uniform `n`, `h((θ/7)^n)→0` while
`nΛ0ln(1/u1)≈0.3098n→∞`, so **CE(uniform)→−∞**.

Random LP vertices (light): n=2 100 vertices: min CE `.136838`, max `.257588`,
0 negative, 2 below weak target `.149908`, max Λ `.361228`, min gap `.508439`.
n=3 15 vertices: min CE `−.061648`, max `−.003139`, all 15 negative, all below
weak target `.224862` and strong target `.294035`, max Λ `.371890`, min gap
`.873427`. Thus negative CE is not limited to uniform.

Targets: strong gap per n `(2/3)ln7−lnθ=.0980115451`; weak gap per n
`lnθ/16=.0749538680`. At n=3: strong `.294034635`, weak `.224861604`.
Hyperplane CE `.117455862` is below weak (and strong), despite actual gap
`.294034635` meeting strong exactly.

## 3. Proof attempts / obstruction

- **Uniform obstruction is decisive for CE alone:** uniform `p` is a valid
  global minimizer (`p∈P_n`, `z=0`); CE RHS is negative for all `n≥2` and
  diverges linearly negative. No lower-bound proof on `mΣt h(t)` using only
  `t∈[0,1]`, `Wt=1`, `sum t=θ^n` can yield a uniform positive CE RHS.
- **Term lower bound:** `h` is concave and `t` may approach 0/1; concavity gives
  upper, not lower bounds. `t≤1` allows `h(t)=0`. At uniform term `.339` decays
  to0, while `nΛln=.929` grows. At hyperplane term `.5675` vs `.4500`; the
  balance reverses because Λ is large (`.5260`) at uniform.
- **Λ upper bound:** trivial `a≤n` gives `Λ≤1`, `nΛln≤.5889n`; uniform attains
  `Λ0=.5260` (observed max). Even proving `Λ≤Λ0` gives `nΛln≤.3098n`, which
  cannot beat `term→0` at uniform. No Λ bound can rescue diagonal-atom CE.
- **Full conditional entropy:** actual `H(Y|X)=gap+nΛln` at uniform n=3 is
  `3.1694` vs atom bound `mΣth(t)=.3391`; off-diagonal conditional mass carries
  almost all entropy. Any successful entropy proof must bound full `H(Y|X)` /
  `H(p)` using spectral/support structure, not only the diagonal atom.
- **t-kernel:** `t=r1+z`, `z∈ker W` (Fourier support Z), `0≤t≤1`. Uniform is
  `z=0`; hyperplane is nonzero z. No new inequality beyond `Wt=1,t∈[0,1]` found.

## 4. Remaining target / files

**No proof and no counterexample.** Missing lemma unchanged:
`||p||₂²≤7^{-2n/3}` or `H≥(2/3)nln7` or weaker `H≥(17/16)L_n` for all
`p∈P_n`. CE alone insufficient; full conditional entropy remains open.

Files: `scripts/01_ce_probe.py`, `outputs/01_ce_probe.json`, `README.md`,
`submission.md`. Reproduce with pinned python; <3 s. No `__pycache__`; no
finite-only `Theta(C7)` claim.
