# The two-step transfer would have to exclude the short-contact case itself

[PARITY](PARITY.md) disproves the unrestricted estimate. Its codes alone are far too small for [LOCALIZED](LOCALIZED.md). Here is the conditional status of that estimate for case B. The [earlier feedback example](../2026-12-27_move97-localized-extraction/EXPANSION.md) let an exceptional component dominate the volume of a union. Now an exceptional component must beat the **spectral norm** of a large physical code while preserving its uniform short-pair mass to the required exponential scale. We thin the bulk before adjoining the component.

**Theorem.** If any sequence satisfying the case B short-contact premise exists, there is such a sequence with $N/(np^2)\to\infty$, where $N$ is the stationary two-step expectation of COMPOSITION. This holds on the constructed sequence for **every** nonnegative unit Perron vector and every $0\le z\le p$, in particular the tilts required by RESET. Indeed one can make $N/k$ decay arbitrarily slowly in $p$ along the admissible tilts. Thus a universal $O(np^2)$ conclusion under those premises would imply that B never occurs. This is a conditional implication. No theta-rate family is constructed from scratch.

## Thinning lemma

Let $W$ be a symmetric nonnegative PSD contraction on $M$ labels, all diagonal entries at most $q\in(0,1)$. Let $0\le H\le W$ entrywise be symmetric with total sum $M h$, $h>0$. There is a nonempty subset $S$ with
$$
 \max_{x\in S}\sum_{y\in S}W_{xy}\le 32q/h,\quad
 \sum_{S\times S}H_{xy}\ge q^2 M h/4,\quad
 \frac1{|S|}\sum_{S\times S} H_{xy}\ge q h/4.
$$
In particular $|S|\ge q M h^2/128$.

Select labels independently with probability $q$, giving $D$. For a label $x$ let $r_x=\sum_{y\in D}W_{xy}$. Conditional on selecting $x$, its mean is at most $q(1+(W\mathbf1)_x)$ and variance at most $q(W^2)_{xx}\le q^2$ by $W^2\preceq W$. Summing second moments gives
$\mathbb E\sum_{x\in D}r_x^2\le 5q^3M$
using $\|W\mathbf1\|^2\le M$. Delete the selected labels with $r_x>32q/h$. The lost $H$ sum is at most twice their row sum, hence has expectation at most $10q^2 M h/32$. Before deletion the expected sum was at least $q^2 M h$. After subtracting the penalty $(qh/4)|S|$, the expected remainder still exceeds $q^2 M h/4$. Some outcome has all three inequalities, and the first two imply the size bound.

## Construct both components

Take any B subsequence in dimension $a$ with block size $k_0=pa$, deficit $\Delta=o(k_0)$ and uniform $L_p$ mass at least $e^{-r}$ on pairs with at most $\epsilon a$ ones, $r=o(k_0)$ and $\epsilon\to0$. Here $L_p=(1-p)P+pQ$, with no gap three. Choose $\delta\to0$ so slowly that
$$
 p+\epsilon+(1+r+\Delta)/k_0=o(\delta).
$$
It can also dominate any prescribed function tending to zero with $p$. Take a sufficiently large integer $M_0$ for each member, $n=M_0a$, $k=M_0 k_0$. Require $a=o(\delta k)$ and $\delta k\to\infty$. Reserve the first $a$ sites as fixed markers and let $g=a\lfloor\delta M_0\rfloor\sim\delta n$. In particular $gp\sim\delta k\to\infty$.

**Bulk.** Use $M_0-1$ copies of the original code, with a fixed all-zero marker. It has size $M=T^n e^{-o(\delta k)}$. Let $W=L_p^{\otimes n}$ restricted to it and let $H$ keep the pairs meeting the original short-pair test in every copy. Then $h\ge (1-\mu p)^a e^{-(M_0-1)r}=e^{-o(\delta k)}$, where $\mu=1-Q_{00}$. Apply the lemma with $q=e^{-\delta k}$, which dominates the diagonal $(1-\mu p)^n$. The retained code has size at least $T^n e^{-(1+o(1))\delta k}$ and uniform short mass at least $e^{-(1+o(1))\delta k}$. Its restricted norm is at most $e^{-(1-o(1))\delta k}$ even after the tilt $B=L_p-zA$, since entries only decrease.

**Exceptional component.** Change the first marker letter to three, keep $M_0-1-g/a$ full copies of the original code and fill $g$ positions with the product construction of PARITY at the same $p$. This is a code and the two components are mutually separated. The marker makes the cross block of $B^{\otimes n}$ zero. The exceptional size relative to the retained bulk goes to zero since it is at most $T^{n-g}3^g$ in absolute size, $3<T$, and $g\gg\delta k$.

At any $0\le z\le p$ the original copies cost at most $(M_0-1)(r+Cz\epsilon a)=o(\delta k)$ in negative log norm by testing uniform weights on the indicated pairs. The marker and parity positions have norm at least their diagonal product $(1-\mu p)^{g+a}$. Thus the exceptional norm is at least
$$
 e^{-(\mu+o(1))\delta k}
$$
with $\mu<1$. It strictly wins, so **all** maximizing vectors live there. Its parity factor has a simple top eigenvalue by the block construction, even with singleton padding. The top eigenspace of the tensor factors through this vector since the matrices are PSD. Thus the two-step contribution of the parity positions alone is at least $c gp\sim c\delta k$ for an absolute $c>0$.

The union has log deficit $o(k)$ and uniform short-contact mass at least $e^{-2\delta k}$ eventually, since the retained bulk supplies a $1-o(1)$ fraction of all words. For example $z=p\sqrt{2\delta+1/k}$ is admissible in RESET, giving $\log(1/\lambda)=o(zn)$. Yet $N/(np^2)\gtrsim\delta/p\to\infty$. This proves the theorem.

## What survives

The argument applies to Perron optimization on a supplied code. It does not apply to the maximum over all codes, or to an estimate after a suitable restriction to a large subcode. It also leaves open statements using weights with a lower bound on their effective support at the **block** scale. In this example the Perron distribution sees a component occupying at most $e^{-\Omega(\delta n)}$ of the words, with $\delta n\gg k$. The $n$-scale entropy estimate $H(f^2)=n\log T-o(n)$ cannot prevent it.
