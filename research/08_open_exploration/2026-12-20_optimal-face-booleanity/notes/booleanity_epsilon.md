# Exact $\varepsilon$-slice Booleanity $\Phi_d(\rho)$: local lower bounds

Task `task-17`, tree `tree-9397f39c91e7da39`, campaign
`research/08_open_exploration/2026-12-20_optimal-face-booleanity/`.

Files:

- [checks/booleanity_epsilon.py](../checks/booleanity_epsilon.py)
- [results/booleanity_epsilon.json](../results/booleanity_epsilon.json)
- this note

Reproduce (from the campaign directory; CPU only, ~171 s for d=2,3 on this machine):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B -W error checks/booleanity_epsilon.py --d 2 3 --output results/booleanity_epsilon.json
```

## Result (local lower bounds only)

With
$$\Phi_d(\rho):=\max_{x\in P_d(\rho)}\frac{\|x\|_2^2}{\|x\|_1}
=\max_{x\in P_d(\rho)}\frac{\sum_v x_v^2}{\rho^d},$$
the verified feasible points give the following **local lower bounds**:

| $d$ | $\rho=\vartheta$ (exact face) | $\rho=3.30$ | $\rho=3.28$ | $\rho=3.26$ |
|---:|---:|---:|---:|---:|
| 2 | **0.432756632478** | **0.575769054178** | **0.618928949023** | **0.673959174075** |
| 3 | **0.368568422157** | **0.546710261010** | **0.570483042058** | **0.577901889031** |

These are lower bounds from multi-start feasible points, not optima and not upper
bounds. In particular, at $\rho=3.30$ the returned trajectories stay well below
$1$ in both $d=2$ and $d=3$; they do not exhibit a climb toward $1$. That is a
statement about the searched trajectories, not a proof that no other feasible
point can be closer to $1$.

Supplied / prior baselines and comparison:

- $d=1$ theta-face benchmark: our exact-enumeration check reproduces
  $0.4917601403006566$ (matches the lead's `0.49176014`).
- $d=2,\rho=\vartheta$: prior local lower bound $0.429810$ is improved here to
  $0.432756632478$.
- $d=3,\rho=\vartheta$: the supplied prior lower bound $0.357178$ is surpassed
  by our independent run ($0.368568422157$) and by the lead's earlier
  $0.3747991262$. The stronger supplied lead value $0.3747991262$ should be
  quoted as the current lower bound, not treated as an optimum.

## Definitions and the Fourier/quadratic normalization

Let $\mathbb Z_7^d$ be indexed by $\{0,\dots,6\}^d$. We use the **unnormalized**
forward DFT
$$\hat x(\chi)=\sum_{v\in\mathbb Z_7^d}x(v)e^{-2\pi i\chi\cdot v/7},
\qquad
\sum_v |x(v)|^2=\frac1{7^d}\sum_\chi|\hat x(\chi)|^2.$$

The one-dimensional Lovász kernel is the circulant kernel $K$ with entries
$K(0)=1$, $K(\pm1)=u_1=1/(2\cos(\pi/7))$, $K(\pm2)=K(\pm3)=0$. Its Fourier
eigenvalues are
$$\hat K_{\mathrm{Lov}}(k)=1+\frac{\cos(2\pi k/7)}{\cos(\pi/7)}.$$
Numerically (formula values), for $k=0,\dots,6$:
$[2.109916264175,1.692021471630,0.753020396283,1.1102\times10^{-16},0,
0.753020396283,1.692021471630]$. The exact algebraic value at
$k=\pm3$ is zero; the floating formula residual is $1.11\times10^{-16}$ and is
snapped to zero in the product kernel. We have
$\hat K_{\mathrm{Lov}}(0)=7/\vartheta$ to $4.44\times10^{-16}$, and
$\hat f_d:=\hat K_{\mathrm{Lov}}^{\otimes d}>0$ precisely on
$B_0^d=\{0,\pm1,\pm2\}^d=\{0,1,2,5,6\}^d$. Let
$\lambda_0=(7/\vartheta)^d$ and $\sigma:=\sum_v x_v=\rho^d$.

For $x\ge0$ with $\sum x=\sigma$, define
$$Q(x):=x^\top K^{\otimes d}x
=\frac1{7^d}\left[\lambda_0\sigma^2
+\sum_{\chi\in B_0^d\setminus\{0\}}\hat f_d(\chi)|\hat x(\chi)|^2\right].$$
The exact Lovász complementary-slackness quadratic inequality on $P_d(\rho)$ is
equivalently
$$Q(x)\le \sigma
\iff
\sum_{\chi\in B_0^d\setminus\{0\}}\hat f_d(\chi)|\hat x(\chi)|^2
\le \lambda_0\,\sigma\,(\vartheta^d-\sigma)
=\left(\frac7\vartheta\right)^d\rho^d(\vartheta^d-\rho^d). \tag{Qraw}$$

**Normalization flag.** The brief writes the RHS as
$(7/\vartheta)^d(\vartheta^d/\rho^d-1)$. That is the correct RHS after
normalizing to the probability vector $p=x/\sigma$:
$$\sum_{\chi\in B_0\setminus\{0\}}\hat f_d(\chi)|\hat p(\chi)|^2
\le \left(\frac7\vartheta\right)^d\left(\frac{\vartheta^d}{\rho^d}-1\right). \tag{Qprob}$$
Because $\hat p=\hat x/\sigma$ and the left side is quadratic, the unnormalized
count vector $x$ in (Qraw) needs the extra factor $\sigma^2=\rho^{2d}$.
The script implements and checks the mass-scaled form (Qraw), and reports both
sides in the JSON (`E_raw_U` vs `RHS_raw_mass_scaled`, and
`E_raw_over_sigma2` vs `RHS_task_probability_normalized`). For a $d=1$
independent set $\{0,2,4\}$ ($\sigma=3$), the raw energy equals
$\lambda_0\sigma(\vartheta-\sigma)$ to machine precision while the literal
probability-normalized RHS is smaller by the factor $\sigma^2=9$. That
calibration sits in the script's d=1 branch (run with `--d 1`); the saved
main JSON is the d=2,3 run and only records the mass-scaled d2/d3 checks.

**Theta endpoint.** At $\rho=\vartheta$ we have $\sigma=\vartheta^d$ and the
RHS of (Qraw) is $0$. Since $\hat f_d>0$ on $B_0^d\setminus\{0\}$, this is
equivalent to
$$\hat x(\chi)=0\qquad\forall\chi\in B_0^d\setminus\{0\},$$
i.e. Fourier support in $\{0\}\cup\{\chi:\exists j,\ \chi_j\in\{\pm3\}\}$.
The theta-face solver enforces these linear Fourier zeros directly, and the
returned points satisfy $\max_{\chi\in B_0\setminus\{0\}}|\hat x(\chi)|$ at
most $1.79\times10^{-13}$ ($d=2$) and $9.25\times10^{-11}$ ($d=3$).

**Literal `3.3177` is not a feasible endpoint.** The exact
$\vartheta=3.317667207394096\ldots$. If one takes the decimal `3.3177`
literally, then $\rho>\vartheta$ and $\sigma=\rho^d>\vartheta^d$; since every
term of $Q(x)$ is nonnegative and the zero mode contributes
$\lambda_0\sigma^2/7^d=\sigma^2/\vartheta^d$, we have
$Q(x)\ge\sigma^2/\vartheta^d>\sigma$, so $P_d(3.3177)=\varnothing$. The script
records this emptiness certificate; the endpoint of the requested list is the
exact theta face. No infeasible points are reported as lower bounds.

## Feasible set $P_d(\rho)$ and verification

The script uses
$$P_d(\rho)=\left\{x\in\mathbb R_{\ge0}^{7^d}:
\sum_v x_v=\rho^d,\
\sum_{v\in a+\{0,1\}^d}x_v\le1\ \forall a\in\mathbb Z_7^d,\
Q(x)\le\sum_v x_v\right\}.$$
Every translate of the $2^d$ box is a maximal clique of
$C_7^{\boxtimes d}$; $x_v\le1$ follows from the clique inequalities.

Each best point in the JSON includes a `best_stats` record with independent
verification of:

- normalization `sum_error` (all $\le3.3\times10^{-13}$);
- nonnegativity `min_x` (all $\ge-2.4\times10^{-13}$);
- `max_clique_sum` (all $\le1+1.8\times10^{-11}$);
- quadratic constraint `Q_minus_sigma` (all $\le2.2\times10^{-14}$);
- Fourier identities via both direct FFT and Plancherel:
  `E_raw_U` and `E_raw_from_plancherel` agree to roundoff;
- the mass-scaled and probability-normalized quadratic RHS (§ above).

No point is reported unless it passed these feasibility checks.

## Methods

Two multi-start LP-oracle methods were used; both are feasible-point methods,
so every output is a valid lower bound.

1. **Exact theta face.** Generate random LP vertices of the polytope
   $\{x\ge0,\ Cx\le1,\ \sum x=\vartheta^d,\ \hat x(\chi)=0\ (\chi\in
   B_0^d\setminus\{0\})\}$ by solving LPs with Gaussian random objectives.
   From each vertex run Frank–Wolfe ascent for the convex quadratic
   $\|x\|_2^2$: at $x$, solve the LP maximizing $\langle x,s\rangle$ over the
   same polytope; a convex quadratic on the segment $[x,s]$ is maximized at
   an endpoint, and the linear oracle has nonnegative directional derivative
   at $x$, so move to $s$ whenever $\|s\|_2^2>\|x\|_2^2+10^{-11}$.
   Budgets: $d=2$: 400 starts, at most 60 improvements; $d=3$: 40 starts, at
   most 50 improvements. Best trajectories: $d=2$ best $\Phi=0.432756632478$
   (13 improvements from its starting vertex; the other recorded best run had
   8); $d=3$ best $\Phi=0.368568422157$ (31 improvements from its starting
   vertex, below the 50 cap).

2. **Slices $\rho<\vartheta$.** Sample random LP vertices of the linear clique
   polytope $\{x\ge0,\ Cx\le1,\ \sum x=\sigma\}$. If the vertex violates
   $Q\le\sigma$, radially restore it toward the uniform vector
   $u=\sigma/7^d$ to the point where $Q=\sigma$ (a convex combination, so all
   linear constraints remain valid). Rank these feasible starts by
   $\Phi=\|x\|^2/\sigma$, and run a quadratic-penalty Frank–Wolfe local ascent
   over the same linear clique polytope:
   maximize $\|x\|^2/\sigma-\lambda\max(0,Q(x)-\sigma)^2$, using an LP oracle
   for $\langle\nabla,\cdot\rangle$, exact piecewise line search along the
   segment, and $\lambda\in\{0.1,1,10,100,1000\}$. After each stage, if the
   penalty point has $Q>\sigma$, radially restore it toward $u$; all reported
   values are taken from the restored (verified feasible) point. Budgets:
   $d=2$: 240 sampled LP starts, 30 local starts, 70 FW iterations per
   $\lambda$; $d=3$: 100 sampled LP starts, 12 local starts, 60 FW iterations
   per $\lambda$.

Representative best trajectories (best feasible $\Phi$ after each penalty
stage; full traces are in the JSON `best_trace` / `start_results`):

| $d$ | $\rho$ | radial start | after $\lambda=0.1$ | after $1$ | after $10$ | after $100$ | after $1000$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3.30 | 0.461829141 | 0.527180072 | 0.527180072 | 0.575769054 | — | — |
| 2 | 3.28 | 0.518705093 | 0.540994239 | 0.540994239 | 0.606639472 | 0.618176875 | 0.618928949 |
| 2 | 3.26 | 0.587237668 | 0.664295793 | 0.664295793 | 0.673959174 | — | — |
| 3 | 3.30 | 0.276512051 | 0.400588654 | 0.523509733 | 0.543979158 | 0.546437238 | 0.546710261 |
| 3 | 3.28 | 0.400416658 | 0.535223678 | 0.570483042 | — | — | — |
| 3 | 3.26 | 0.425577804 | 0.552675247 | 0.577901889 | — | — | — |

A dash means the point had become strictly feasible ($Q<\sigma$) and larger
penalty stages did not improve it (or were not needed; the full JSON records
every stage). At $d=2,\rho=3.30$ the best point is an LP vertex with
$Q-\sigma=-0.0323504$ (strictly inside the quadratic boundary); at
$d=2,\rho=3.26$ the best has slack $-0.0103433$. At $d=2,\rho=3.28$,
$d=3,\rho=3.30$ the best points lie on the quadratic boundary to roundoff;
$d=3,\rho=3.26,3.28$ best points have quadratic slack.

## Interpretation and scope

- All tabulated values are **local lower bounds** from explicitly verified
  feasible points. Multi-start/local search does not certify maxima and this
  note makes no upper-bound claim for any $\Phi_d(\rho)$.
- For the slices searched, $\Phi_d(3.30)$ stays bounded away from $1$ in the
  returned trajectories: the best points are $0.575769$ at $d=2$ and
  $0.546710$ at $d=3$. The trend along the returned best points increases as
  $\rho$ decreases toward the lower values ($0.674/0.578$ at $\rho=3.26$), but
  none of the returned trajectories approaches $1$.
- The exact theta values here are local lower bounds only; in particular the
  $d=2$ and $d=3$ theta numbers are not upper bounds, and the stronger supplied
  $d=3$ lower bound $0.3747991262$ is not contradicted by our independent
  smaller run.

## $d=4$ status

$d=4$ was **not completed and is not included in the JSON**. A limited
tractability probe built the $N=2401$ problem and measured the LP oracles:
the linear clique-polytope LP takes about $0.37$ s per solve, while the exact
theta-face LP with the $625$ Fourier/equality rows took about $25$ s per solve.
The optional $d=4$ job was stopped by the lead during its theta-face solve to
leave time for audit, so there are no $d=4$ numbers or claims in this note or
the results file. The script's $d=4$ path is present as an optional
small-budget probe for a future run; it is not part of the reported results.
