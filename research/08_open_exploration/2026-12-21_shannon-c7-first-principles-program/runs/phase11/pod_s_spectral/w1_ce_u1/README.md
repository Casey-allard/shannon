# Phase 11 / Pod S / worker `c7-s-w1` — Gibbs-coupling conditional entropy at `u1`

**Write scope:** only `runs/phase11/pod_s_spectral/w1_ce_u1/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

We analyzed the Pod-A Gibbs-coupling CE lower bound at the `u1` face and found a **rigorous obstruction: the diagonal-atom CE RHS is not uniformly positive and is arbitrarily negative along the uniform state.**

- **Uniform `p=1/7^n` (a valid `u1` global minimizer, `z=0`):**
  - n=1: CE RHS `+0.382019891` (actual gap `0.746648261`);
  - n=2: CE RHS **`−0.086832451`** (actual gap `1.493296523`);
  - n=3: CE RHS **`−0.590250355`** (actual gap `2.239944784`).
  - In general `t_x=(θ/7)^n`, `Λ=Λ0:=2u1/(1+2u1)=0.5260475418`, so
    `CE(uniform)=h((θ/7)^n)−nΛ0 ln(1/u1)→−∞` as `n→∞` (since first term→0,
    second `≈0.3098 n`).
- **At the tightest nontrivial candidate** (n=3 hyperplane, uniform on 49 points):
  `CE RHS=+0.117455862`, actual gap `0.294034635`, weak target
  `(1/16)·3lnθ=0.224861604`, strong target `0.294034635`. CE is below both targets.
- **Random LP vertices:** n=3 (15 vertices) all had **negative** CE RHS
  (`min −0.06165`, `max −0.00314`) while all actual gaps were ≥`0.87343`; n=2
  (100 vertices) min CE `0.13684` (2 below weak target `0.14991`), max `0.25759`.
  A saved Phase-8 n=3 vertex has CE `−0.00802` with actual gap `0.88081`.
  No vertex/sample has negative actual gap, but CE lower bound is far from tight.
- **Conclusion:** CE alone cannot prove `H−L_n>0`, `H≥(17/16)L_n`, or the strong
  `(2/3)n ln7`/collision floor. Any proof must use the **full conditional
  distribution** (off-diagonal `Y|X` mass), not only the diagonal atom
  probability `h(t_x)`.

## 1. Identities and `t`-parametrization (verified numerically to ~1e-15)

At `u1=1/(2cos(pi/7))`, `θ=7/(1+2u1)`, `m=θ^{-n}`, `W=W_{u1}^{⊗n}`:
```
p∈P_n ⇔ p≥0, sum p=1, Wp=m1, R_n p=0.
t := p/m ∈[0,1]^N,  Wt=1,  sum t=θ^n.
Equivalently t = r1 + z, r=(θ/7)^n, z∈ker W (Fourier support Z={ξ:some ξ_i∈±3}); uniform p ⇔ z=0.
```
Gibbs coupling `q_{xy}=p_x p_y W_{xy}/m = m t_x t_y W_{xy}` has both marginals `p`.
`K(x,y)=t_y W_{xy}` is row-stochastic (`Wt=1`) with stationary distribution `t`.
```
H(p)−L_n = H(Y|X) − nΛ ln(1/u1),   L_n=n lnθ,   Λ=E_q[a]/n,
a(x,y)=#{i:x_i~y_i},   E_q[a]=m Σ_{x,y} t_x t_y W_{xy} a(x,y).
```
Conditional law `Y|X=x` has diagonal atom `P(Y=x|X=x)=p_x/m=t_x`. Since a
probability law with an atom of mass `t` has entropy `≥h(t)` (`h` binary entropy),
```
H(Y|X) ≥ Σ_x p_x h(p_x/m)=m Σ_x t_x h(t_x),
CE(p) := m Σ_x t_x h(t_x) − nΛ ln(1/u1) ≤ H(p)−L_n.        (CE)
```
Here `−nΛln(1/u1)` is positive because `u1<1`; `CE` can be negative.

## 2. Numerical evaluation (light, exact `W^{⊗n}` matrix; `scripts/01_ce_probe.py`)

| point | H | actual gap H−L | CE term `mΣ t h(t)` | Λ | CE RHS |
| :--- | ---: | ---: | ---: | ---: | ---: |
| uniform n=1 | 1.945910 | 0.746648 | 0.691790 | 0.526048 | **+0.382020** |
| uniform n=2 | 3.891820 | 1.493297 | 0.532707 | 0.526048 | **−0.086832** |
| uniform n=3 | 5.837730 | 2.239945 | 0.339059 | 0.526048 | **−0.590250** |
| n=1 face vertex | 1.527638 | 0.328376 | 0.380801 | 0.234113 | +0.242940 |
| n=3 hyperplane, 49-uniform | 3.891820 | 0.294035 | 0.567493 | 0.254749 | +0.117456 |
| Phase-8 n=2 vertex | 2.913449 | 0.514926 | 0.494813 | 0.269431 | +0.177498 |
| Phase-8 n=3 random vertex | 4.478591 | 0.880805 | 0.581816 | 0.333884 | **−0.008020** |

Random LP vertices: n=2 (100): min CE `0.136838`, max `0.257588`, 0 negative,
2 below weak target `0.149908`, max Λ `0.361228`, min gap `0.508439`.
n=3 (15): min CE `−0.061648`, max CE `−0.003139`, all 15 negative, all below
weak target `0.224862` and strong target `0.294035`, max Λ `0.371890`, min gap
`0.873427`. `Wt−1` residuals are ~`1e-15` (n=2) and `~1e-11` (n=3 vertex
support truncation at 1e-11).

## 3. Why CE cannot prove the targets; attempted bounds

1. **Uniform state kills positivity.** Uniform `p` is in `P_n` with `z=0`. Exact
   `t_uniform=(θ/7)^n: n=2 .224630933, n=3 .106464383`, `Λ=Λ0=.526047542`.
   `h(t)→0` while `nΛ0ln(1/u1)≈0.3098n`; hence CE→−∞. (Lead's estimate
   `h(t3)≈.3427` is slightly high; exact `h(.106464)=.339059`, giving
   `−.590250` instead of `−.5867`; conclusion stronger.)
2. **Hyperplane is below weak target.** At n=3 hyperplane, `CE=.117456` is well
   below `(1/16)L_3=.224862` and strong target `.294035`, even though actual gap
   equals the strong target. So even at the extremal candidate CE is too lossy.
3. **Lower bound on `mΣt h(t)`:** `h` is concave and allowed `t` can approach 0
   or 1; concavity gives upper not lower bounds. Trivial `t≤1` allows `h(t)=0`
   at `t∈{0,1}`; uniform gives term→0 while `Λ` stays `.526`. We did not obtain
   any `Wt=1,t≤1,sum t=θ^n`-only lower bound matching `nΛln(1/u1)+target`.
   At n=3 hyperplane term `.5675` vs `nΛln=.4500`; uniform term `.3391` vs
   `.9295` — the balance reverses because Λ is large at uniform.
4. **Upper bound on `Λ`:** trivial `a≤n` gives `Λ≤1` and `nΛln(1/u1)≤.5889n`,
   much larger than term bounds; uniform achieves `Λ0=.5260`. Even if one proves
   `Λ≤Λ0` (numerically observed max `.5260` at uniform), this gives
   `nΛln≤.3098n`, which still swamps `term→0` for uniform. No upper bound on Λ
   can rescue the diagonal-atom CE at uniform.
5. **Stronger `H(Y|X)` is the missing ingredient.** At uniform n=3 actual
   `H(Y|X)=gap+nΛln=2.239945+.9295=3.1694`, whereas the atom lower bound
   `mΣth(t)=.3391`; off-diagonal conditional mass carries almost all entropy.
   Bounding it needs the full conditional distribution / spectral or support
   structure of `W`, not just the diagonal atom `h(t)`.
6. **t-kernel structure:** `z∈ker W` has Fourier support in `Z`; the
   `u1` face is exactly `t=r1+z, 0≤t≤1`. No new inequality beyond `Wt=1` and
   `0≤t≤1` was found; uniform (`z=0`) and hyperplane are opposite regimes of Λ.

## 4. Verdict / missing lemma

**No proof and no counterexample.** The Gibbs identities are valid, but the CE
lower bound is **not uniformly positive** (negative at uniform n≥2, diverges
−∞) and is below the weak target even at the tightest n=3 hyperplane. Thus CE
alone is insufficient. Remaining targets unchanged:
`||p||₂²≤7^{-2n/3}`, `H≥(2/3)nln7`, or weaker `H≥(17/16)L_n`. A successful
entropy proof must bound the full conditional entropy `H(Y|X)` (equivalently
`H(p)`), not only its diagonal-atom part. No finite-only `Theta(C7)` claim.

## Files / reproduce

- `scripts/01_ce_probe.py` — builds `W^{⊗n}`, adjacency-count matrix, evaluates
  H, gap, Λ, CE on uniform n=1,2,3, n=1 vertices, n=3 hyperplane, saved Phase-8
  vertices and light random LP vertices n=2 (100), n=3 (15).
- `outputs/01_ce_probe.json` — machine-readable values and findings.
- `README.md`, `submission.md`.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_ce_probe.py` (<3 s). No `__pycache__`.
