# The complementary law with a prescribed input

Take [ROWLAW](ROWLAW.md) notation, $p\to0$, $k=np\to\infty$. Suppose $0\le z\le p$, $L=o(k)$ and $m=o(n)$. These hold with uniform inputs in B at the specified tilt. Unlike [LAYERS](LAYERS.md), no eigenvector hypothesis is used. All limits are under the stationary law associated to the chosen input.

## Recovering the tensor law

For a uniform $r$-set $S$ with $r$ fixed put
$$
 h_{S,x}(b)=\frac{\sum_{y:y_S=b}a_y\prod_{j\notin S} B_{x_j y_j}}{(Fa)_x}.
$$
By (1) of ROWLAW, $\mathbb E\|B^{\otimes r}h_{S,x}-\mathbf1\|_\infty=o(1)$ and $\mathbb E\|h_{S,x}\|_1=O_r(1)$. Define $\sigma_d$ as in LAYERS with input $a$ in place of $f$. Its mass is at most $(7/(w-2z))^d$ by PSD comparison with $J$. The estimate on $j$, the number of twos, holds unchanged. Indeed $\int 2^j\,d\sigma_d\le T^d e^{O(k)+L}$ by increasing the reset rate to $2p$ and removing the tilt.

One cannot infer $\int i/n\,d\sigma_d=o(1)$ just from a bound $T^d e^L$ on its exponential moment at tilt $cz$ when $zn$ stays bounded. Instead increase $z$ by $1/n$, writing primes for the resulting quantities. The new energy satisfies
$$
 1\ge\lambda'/\lambda=\mathbb E_\nu(1-1/(nB_{01}))^i\ge1-m/(n B_{01})=1-o(1).
$$
At both tilts, replacing a uniform $d$-set of factors by $J$ gives average energy $(T^d+o(1))\lambda$. Indeed the ratio to the corresponding unmodified energy is $(7/(w-2z))^d$ times the Fourier probability of being constant on the chosen sites, with the analogous primed formula. That probability tends to one by ROWLAW's frequency estimate, which works identically up to $2p$ for the tilt. The difference of the two replacements has nonnegative entries. On pairs with exactly the designated threes it captures a fraction at least $1-e^{-i/n}\ge (1-e^{-1})i/n$ of the original mass. Averaging gives $\int i/n\,d\sigma_d=o(1)$ for each fixed $d$. The sampling argument in LAYERS, splitting by the **entire** set of threes, bounds the expected mass of prefixes with any neighbor by
$$
 C_r\sum_{d<r}\int(i/n)(1+j/k)^{r-d-1}\,d\sigma_d=o(1).
$$
The fixed five-column inverse proves
$$
 \mathbb E_{S,x}\max_b |h_{S,x}(b)-R^{\otimes r}(x_S,b)|\to0 .
$$
This is mean absolute convergence. It suffices for the layer mass limits, Poisson perturbation and factorial moment proofs of LAYERS, including $j/k\to\mu$ in mean square under $\nu$. For a single site, $m=o(n)$ alone controls the neighbor mass, so the single-site version only needs $L=o(k)$ and $m=o(n)$ even at zero tilt.

## Conditional support entropy and avoidance

Write $D$ for the set of twos. For any event $U$ on the start and specified positions $E$,
$$
 \Pr(X\in U,\ E\subseteq D)
 \le (pt\,7/(w-2z))^{|E|}\sqrt{\pi(U)}.
$$
Indeed replace the factors on $E$ by $ptJ$ entrywise on the event, then use Cauchy–Schwarz in this PSD form on $a\mathbf1_U,a$. It is dominated by the stated power times $F$ in PSD order, and the restricted-input energy in $F$ is at most $\lambda\pi(U)$ by nonnegativity.

If the conditional probability of exactly $E$ exceeds $b>0$ on $U$, the display implies $\Pr(X\in U,D=E)\le (pt\,7/(w-2z))^{2|E|}/b$. This is the same bound needed in the support-surprisal proof of LAYERS. Also sum over fixed $r$-sets $E$ with $U$ the event that $E$ lies in a start-dependent set of size at most $l$. Cauchy–Schwarz on the sum of square roots gives exactly its adaptive avoidance bound. Thus under the full tensor hypotheses,
$$
 H(D\mid X)=(\mu+o(1))k\log(n/k).
$$
The lower count of supports on typical starts and the private positions among a fixed number of partners persist. For uniform inputs these conclusions now hold on at least $T^n e^{-o(k)}$ starting words when $\Delta=o(k)$, by the collision estimate of ROWLAW. No upper bound on the exceptional **fraction** under counting measure follows.
