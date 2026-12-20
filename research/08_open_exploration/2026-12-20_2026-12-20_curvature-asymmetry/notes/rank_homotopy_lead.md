# Lead note: rank-inequality corner homotopy (new candidate, killed at Gate 1)

## 1. Definitions

For a finite graph $H$, let
$$\operatorname{QSTAB}(H)=\{x\in\mathbb R_{\ge0}^{V(H)}:\ \sum_{v\in K}x_v\le1\text{ for every clique }K\subseteq V(H)\}.$$
Its total-mass optimum is the fractional clique cover number
$$\tau_f(H):=\max_{x\in\operatorname{QSTAB}(H)}\sum_{v\in V(H)}x_v.$$
For every vertex subset $S\subseteq V(H)$, write $\alpha_H(S)$ for the independence number of $H[S]$ and $\tau_f(H[S])$ for the same LP on the induced subgraph. Since $\operatorname{STAB}(H)$ is described by the rank inequalities $\sum_{v\in S}x_v\le\alpha_H(S)$ over all $S$, the following is a convex corner for every $a\ge0$:
$$\mathcal C_a(H)=\left\{x\in\mathbb R_{\ge0}^{V(H)}:\ \sum_{v\in S}x_v\le \alpha_H(S)+a\bigl(\tau_f(H[S])-\alpha_H(S)\bigr)\quad\forall S\subseteq V(H)\right\}.$$
At $a=0$, $\mathcal C_0(H)=\operatorname{STAB}(H)$; at $a=1$ these all-subset fractional rank inequalities equal $\operatorname{QSTAB}(H)$ (and in fact $\mathcal C_a(H)=\operatorname{QSTAB}(H)$ for every $a\ge1$). This is a homotopy inside the interval between the stable-set corner and the clique-relaxation corner; it is not a radial rescaling or a log-convex combination of known spectral points.

For a graph $G$, put $H=\overline G$ and define
$$f_a(G):=2^{\max_{P\in\Delta(V(G))}H_{\mathcal C_a(\overline G)}(P)}.$$
Every proper induced subgraph of $C_7$ is perfect, so any candidate spectral point must agree with the known points there; scalar comparison will be done below.

## 2. Exact value on vertex-transitive graphs

If $H$ is vertex-transitive with $n$ vertices and $G=\overline H$, every $\mathcal C_a(H)$ is $\operatorname{Aut}(H)$-invariant. The entropy minimizer in Vrana's
$$H_A(P)=\min_{x\in A}\left(-\sum_v P_v\log x_v\right)$$
can be averaged over $\operatorname{Aut}(H)$ (concavity of $\sum P_v\log x_v$), so the maximum over $P$ is at uniform, and the value is $1/\mu$, where
$$\mu=\max\{t:t\mathbf 1\in\mathcal C_a(H)\} =\min_{\varnothing\ne S\subseteq V(H)}\frac{\alpha_H(S)+a(\tau_f(H[S])-\alpha_H(S))}{|S|}.$$
Also $\mathcal C_1(H)=\mathrm{QSTAB}(H)$: the clique constraints are exactly the $S$ that are cliques, and every $x\in\mathrm{QSTAB}(H)$ restricts to $\mathrm{QSTAB}(H[S])$, whose total mass is at most $\tau_f(H[S])$.

For $0\le a\le1$ the numerator is the convex combination $(1-a)\alpha_H(S)+a\tau_f(H[S])$. Both ratios are minimized at $S=V$ for vertex-transitive $H$: for the first, $\chi_f(H[S])\le\chi_f(H)$ gives $\alpha_H(S)/|S|\ge\alpha_H(V)/n=\omega(G)/n$; for the second, $\tau_f(H[S])=\chi_f(G[S])\ge|S|/\alpha(G)$ gives $\tau_f(H[S])/|S|\ge1/\alpha(G)=\omega(H)/n=\tau_f(H)/n$, using $\omega(H)=\alpha(G)$ and the vertex-transitive identity $\tau_f(H)=n/\omega(H)$. Hence for $0\le a\le1$,
$$\mu=\frac{\omega(H)+a(\tau_f(H)-\omega(H))}{n},\qquad
f_a(G)=\frac{n}{\omega(G)+a(n/\alpha(G)-\omega(G))}.$$

For $a\ge1$, every clique constraint is present and $\mathcal C_1(H)=\mathrm{QSTAB}(H)\subseteq\mathcal C_a(H)\subseteq\mathrm{QSTAB}(H)$ (the final inclusion is exactly the $S=K$ clique constraints), so $\mathcal C_a(H)=\mathrm{QSTAB}(H)$ for every $a\ge1$. Uniform membership at $c=1/\alpha(G)$ is feasible (it is the QSTAB value), while a maximum clique $K$ of $H$, of size $\omega(H)=\alpha(G)$, imposes $c|K|\le1$. Thus the uniform radius is $1/\alpha(G)$ and $f_a(G)=\alpha(G)$ for every vertex-transitive $G$. In particular the closed formula below is used only for $0\le a\le1$; it is **not** extrapolated past $a=1$.

## 3. Closed-form values and Gate 1 kill

Let $s=a$ be the interpolation parameter.

| $G$ | $H=\overline G$ | $n$ | $\alpha(H)$ | $\omega(H)$ | $\tau_f(H)$ | $f_a(G)$ for $0\le a\le1$ (exact in this range) |
|---|---:|---:|---:|---:|---:|---:|
| $C_5$ | $C_5$ | 5 | 2 | 2 | $5/2$ | $10/(4+a)$ |
| $C_5^{\boxtimes2}$ | $\overline{C_5^{\boxtimes2}}$ | 25 | $\omega(C_5)^2=4$ | $\alpha(C_5^{\boxtimes2})=5$ | 5 | $\ge25/(4+a)$ |
| $C_7$ | $\overline{C_7}$ | 7 | 2 | 3 | $7/3$ | $21/(6+a)$ |
| $\overline{C_7}$ | $C_7$ | 7 | 3 | 2 | $7/2$ | $14/(6+a)$ |
| $C_7^{\boxtimes2}$ | $\overline{C_7^{\boxtimes2}}$ | 49 | $\omega(C_7)^2=4$ | $\alpha(C_7^{\boxtimes2})=10$ | $49/10$ | $\ge490/(40+9a)$ |
| $C_7\boxtimes\overline{C_7}$ | complement | 49 | $\omega(C_7)\omega(\overline{C_7})=6$ | $\alpha(C_7\boxtimes\overline{C_7})=7$ | 7 | $\ge49/(6+a)$ |

The last row uses $\alpha(C_7\boxtimes\overline{C_7})=7$ (Lean-certified exact equality; equivalently $\Theta(C_7\boxtimes\overline{C_7})=7$). The $C_5^{\boxtimes2}$ row uses the certified value $\alpha(C_5^{\boxtimes2})=5$.

### The $C_5^{\boxtimes2}$ obstruction

For $0<a\le1$, the exact formulas give
$$
f_a(C_5^{\boxtimes2})=\frac{25}{4+a}
\;>\;\frac{100}{(4+a)^2}=f_a(C_5)^2,
$$
because the inequality is equivalent to $25(4+a)>100$, i.e. $a>0$. At $a=0$ the two sides are equal ($25/4=(5/2)^2$). For $a\ge1$, the range where the formula must not be used, the limit formula is even simpler: $f_a(C_5)=\alpha(C_5)=2$ and $f_a(C_5^{\boxtimes2})=\alpha(C_5^{\boxtimes2})=5>4=2^2$. Thus **Gate 1 fails on $C_5^{\boxtimes2}$ for every $a>0$**. The same case split works on the other two required products.

For $0<a\le1$:
$$
f_a(C_7^{\boxtimes2})=\frac{490}{40+9a},\qquad f_a(C_7)^2=\frac{441}{(6+a)^2},
$$
with $490(6+a)^2-441(40+9a)=1911a+490a^2>0$, and
$$
f_a(C_7\boxtimes\overline{C_7})=\frac{49}{6+a},\qquad f_a(C_7)f_a(\overline{C_7})=\frac{294}{(6+a)^2},
$$
with $49(6+a)-294=49a>0$. For $a\ge1$: $f_a(C_7^2)=10>3^2$ and $f_a(C_7\times\overline C_7)=7>3\cdot2=6$. Hence all three required product checks fail for every $a>0$ (with $a=1$ a common boundary value). The representative $a=2/5$ has $f_a(C_7)=3.28125<\vartheta_7$, $f_a(C_5)=25/11>\sqrt5$, and $f_a(\overline C_7)=35/16>\vartheta(\overline C_7)$, so Gate 2 and Gate 3 pass while every Gate-1 product inequality is false.

The strict target $f_a(C_7)<\vartheta(C_7)=3.317667207\ldots$ requires
$a>21/\vartheta_7-6=0.3297487925\ldots$; the $C_5$ calibration $f_a(C_5)\ge\sqrt5$ requires $a\le10/\sqrt5-4=0.4721359550\ldots$; the complement squeeze requires $a<14/\vartheta(\overline C_7)-6=0.6353344148\ldots$. The interval nonempty but entirely inside the already-failing $a>0$ region. Thus the candidate is *not* rescued by any choice of parameter.

This is a useful sharp negative result: it is an explicit homotopy from the valid fractional-clique-cover point $a=0$ toward an invalid corner, and the C5 calibration window already sits strictly to the left of the first Gate-1 failure.

## 4. Status and honesty

- Definition/derivation: written proof, to be independently checked.
- Values: finite exhaustive/symmetry argument for vertex-transitive graphs; needs executable verification of the minimum at $S=V$ for the tabled graphs.
- Verdict: **refuted / Gate 1 failure** for every $a>0$ (on $C_5^{\boxtimes2}$, $C_7^{\boxtimes2}$, and $C_7\boxtimes\overline{C_7}$). Not a spectral point for any $a$ in the target interval.
- Novelty caveat: closest prior work includes `research/02_discovery_stages/stage14/seminar/pos1_ub_corner.md` (Stage 14) and Cycle 8 `Thm B8.1` on TH–VP radial/geometric/gap single-copy interpolations, which already identify the enlarged-$C_7$/shrunk-$\overline{C_7}$ requirement and C5² calibration trap. This candidate differs in using all-subset rank inequalities and solves its parameter thresholds exactly, but it meets the same C5² multiplicativity wall.

## 5. Reproducible check

`checks/verify_rank_homotopy.py` will evaluate the formulas with exact rationals/Fraction arithmetic, verify the local rank inequality minima on the finite tabled graphs (using explicit induced-subgraph enumeration / Aut-orbit reduction), and assert the Gate-1 failure. The independent auditor should rerun it with `python3 -B -W error` and no third-party solver.

## 6. Follow-up: a graph-dependent theta-controlled repair also dies

A natural way to try to escape the constant-$a$ multiplicativity wall is to choose $a(G)$ from a multiplicative spectral invariant. Since $\vartheta$ is multiplicative and additive in the disjoint-union exponent, the simplest attempt is
$$u(G):=\log_2\vartheta(G),\qquad a_{\lambda,\mu}(G)=\lambda u(G)+\mu u(G)^2 .$$
For $0\le a(G)\le1$ the vertex-transitive formula of §2 gives
$$f_a(G)=\frac{|V(G)|}{\omega(G)+a(G)\bigl(|V(G)|/\alpha(G)-\omega(G)\bigr)},$$
and for $a(G)\ge1$ the piecewise result is $f_a(G)=\alpha(G)$.

Numerically, $(\lambda,\mu)=(0.18,0.01)$ passes the selected C5, C5², C7, C7², C7⊠C7bar checks, with $f(C_7)\approx3.31159<\vartheta(C_7)$ and $f(\overline C_7)\approx2.25606>\vartheta(\overline C_7)$. The correction is at order $n=3$: here $a(C_7^3)\approx1.2037>1$, so $f(C_7^3)=\alpha(C_7^3)=33$ (not the extrapolated $0\le a\le1$ formula, which would give $31.52$). At $n=6$, $a(C_7^6)\approx2.946>1$, so $f(C_7^6)=\alpha(C_7^6)\ge1109$ (the certified lower record). Therefore
$$f(C_7^6)\ge1109>1089=33^2=f(C_7^3)^2,$$
so **submultiplicativity fails on $C_7^3\boxtimes C_7^3$**. This uses only certified/record finite-power lower bounds; the pointwise values for $a\ge1$ are exact on vertex-transitive graphs. With $\mu=0$ the C5² obstruction of §3 already applies. Thus the whole additive-log-theta controller is dead, for a different reason than an erroneous extrapolation would suggest. This is a numerical threshold check (large margin), labelled accordingly.
