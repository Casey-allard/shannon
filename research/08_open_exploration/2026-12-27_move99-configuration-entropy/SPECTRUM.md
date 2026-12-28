# The exterior forces many large singular values

The [assignment matrices](FLOWS.md) are signed. Independently choosing good transports between the slices would lose their joint PSD constraint. Here we retain a second condition, the **same exterior coordinates on every edge**. [Move 96](../2026-12-27_move96-tilted-activity/README.md) uses positive trigonometric weights. Our test has a negative Fourier coefficient so its value is exactly constant on the three allowed displacements while its mean is zero. No linearity of the code or matrix positivity of the test is assumed.

## Finite setting and application

Let $A,B$ be nonempty sets of words in a code of length $n$. Let $m$ be the number of exterior axes being tested. Take any real rectangular contraction $W$ with rows $A$ and columns $B$, supported on pairs confusable on those $m$ axes. Define
$$
 \sigma=\frac{|\mathbf1^\top W\mathbf1|}{\sqrt{|A||B|}},\quad
 D=\log(T^n/|A|),\qquad
 q=\cos(\pi/7),\quad c=\cos(2\pi/7),\quad
 \rho=\frac{q+c}{2+q-c}>0.66 .
$$
Write $N_W(\tau)$ for the number of singular values strictly above $\tau$. When $D=o(m)$ and $\sigma$ stays bounded below by a positive constant,
$$
 \boxed{N_W(\sigma\rho-\epsilon)=\Omega_\epsilon(m)}
 \tag{1}
$$
for any fixed $\epsilon>0$ with $\sigma\rho>\epsilon$. Below we also obtain a count at smaller thresholds uniform in tensor degree. The hypothesis on $D$ can instead be imposed on the other side by transposition.

For an exterior-first assignment in a block of $k=o(n)$ axes with $\Delta=o(k)$, take **any** of the [feasible matrices with total error $o(kM)$](FLOWS.md), including after the specified edge deletions. On all but $o(k)$ axes, each of the fourteen off-diagonal blocks $W$ between separated slices has $\sigma=R_{ab}+o(1)$, by the row sums and the slice-size argument in [TRIANGLES](TRIANGLES.md). Each is a contraction by the two-slice PSD constraint, and $D=\Delta+O(1)$. Since $m=n-k$, the number of singular values above any fixed positive threshold below $\rho R_{ab}$ grows at least linearly in $n$. In particular this applies at $0.53$ for gap two and $0.23$ for gap three. It also applies on a linear block with a positive fraction of axes remaining exterior.

## A matrix test that does not lose signs

Put $p=(1+q)/(2+q-c)$ and $\phi_j(a)=(\cos(2\pi ja/7),\sin(2\pi ja/7))$. Let $U_x$ be the concatenation over the exterior letters of
$$
 (\sqrt p\,\phi_1(x_i),\sqrt{1-p}\,\phi_3(x_i))/\sqrt m.
$$
Let $V_y$ have the same formula with the second sign reversed. They are unit vectors. At displacement zero the local inner product before division by $m$ equals $2p-1=\rho$. At displacement $\pm1$ it equals $pc+(1-p)q=\rho$. Consequently for **every** positive integer $d$, letting $L,R$ have rows $U_x^{\otimes d}/\sqrt{|A|}$ and $V_y^{\otimes d}/\sqrt{|B|}$ respectively,
$$
 |\operatorname{tr}(L^\top W R)|=\sigma\rho^d,\qquad
 \|L\|_F=\|R\|_F=1. \tag{2}
$$
If $\Pi$ projects onto the left singular subspace of $W$ above $\tau\ge0$, the part using $I-\Pi$ contributes at most $\tau$ by Cauchy–Schwarz. Thus $\|\Pi L\|_F\ge\sigma\rho^d-\tau$. By singular value decomposition, some subspace of the feature space of dimension at most $N_W(\tau)$ captures at least this much Frobenius norm from $L$.

## Entropy controls all low-dimensional projections at once

For any law $\pi$ on the code with coordinate marginals $\pi_i$,
$$
 \sum_i\|\pi_i-\mathrm{Unif}_7\|_2^2
 \le C(n\log T-H(\pi)) . \tag{3}
$$
Indeed merge components in [BALANCE_COMPONENTS](BALANCE_COMPONENTS.md) for the seven pairs of letters at distance two. Since each merged mass is at most one, this controls the sum of squared differences across that cycle. Its Laplacian has smallest positive eigenvalue $2-2c$, giving $C=1/((2-2c)c_*)$ in that note's notation.

Take $X$ uniform on $A$ and any deterministic finite message $Z=Z(X)$. The local feature has mean zero under a uniform letter. Cauchy–Schwarz followed by (3) conditional on $Z$ gives
$$
 \mathbb E\|\mathbb E[U_X\mid Z]\|^2\le 7C(D+H(Z))/m. \tag{4}
$$
Now take any rank-$h$ orthogonal projection $P$ in feature space. Quantize $P U_X$ by a Euclidean $\eta$-net of its unit ball with at most $(1+2/\eta)^h$ points, by packing disjoint radius-$\eta/2$ balls. Given the net index, the conditional mean approximates $P U_X$ in mean square at least as well as the chosen point. Therefore
$$
 \mathbb E\|P U_X\|^2\le \eta^2+7C(D+h\log(1+2/\eta))/m .
$$
Apply (2) at $d=1,\ \tau=\sigma\rho-\epsilon,\ \eta=\epsilon/2$. The left side for a suitable $P$ is at least $\epsilon^2$, proving (1). In particular the claim concerns the singular subspace chosen **after** seeing the code.

## A spectrum of thresholds

For $d\ge1$ and $0\le\tau<\sigma\rho^d$,
$$
 \boxed{N_W(\tau)\ge(\sigma\rho^d-\tau)^4
 \left(\frac{m}{7C(D+\log 2+d)}\right)^d .} \tag{5}
$$
For fixed $x$ write $Y\sim\mathrm{Unif}(A)$ and $Z_x=\langle U_x,U_Y\rangle$. Condition on $Z_x\ge u$ or separately on $Z_x\le-u$. For each nonempty event of probability $\alpha$, the mean feature has norm at least $u$. Apply (3) to this conditional law, of deficit $D+\log(1/\alpha)$. Thus
$$
 \Pr(|Z_x|\ge u)\le 2\exp(D-mu^2/(7C)).
$$
For a mean-one exponential random variable $E$, $mZ_x^2/(7C)$ is stochastically dominated by $D+\log 2+E$. Its $L^d$ norm is at most $D+\log 2+d$ by Minkowski and $d!\le d^d$. Averaging the resulting moment over $x$ gives
$$
 \|LL^\top\|_F^2\le(7C(D+\log 2+d)/m)^d .
$$
Finally $\|\Pi L\|_F^2=\operatorname{tr}(\Pi LL^\top)\le\sqrt{N_W(\tau)}\|LL^\top\|_F$. Combine with (2).

For example, if $D=o(m)$ and $\sigma$ is bounded below, take $d=\lfloor\eta m\rfloor$ with sufficiently small fixed $\eta>0$, and $\tau=\sigma\rho^d/2$. Then (5) gives at least $\exp((\eta\log(1/\eta)-O(\eta))m)$ singular values above $\tau$. This is a statement about the distribution of singular values, not just rank. The explicit constants are conservative.

## What is excluded

A transport that mixes all nonconstant functions rapidly cannot have the required physical support. In particular, if **any** normalized averaging operator between equal slices is a contraction with row sum one and every singular value after the first below $0.66$, its support cannot consist entirely of confusable exterior pairs under the stated size assumption. This obstruction is independent of which signed transport the dual selects. [Translation examples](LIFTS.md) separate these necessary conditions. The argument is specific to confusable exterior displacements, makes no assumption about the existence of equality codes, and supplies no capacity gap by itself.
