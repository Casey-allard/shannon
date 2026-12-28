# Translation stability and projected weights at a spectral maximum

The [feedback obstruction](WALKS.md) permits rearranging a near-rate family. The [ordinary matching argument](../../05_exact_theta_stages/stage26_theta_c7/dual/CYCLE3_COMMUTING_TRANSPORTS.md) optimizes cardinality. Here we optimize the restricted norm, and obtain a single set of weights for all replacements, projections and conditional contact rows. No commuting matching hypothesis enters.

Put $Q=P^2/w$ as in [TILT](TILT.md), $F=Q^{\otimes n}$, and
$$
 M_n=\max_{C\ \mathrm{code}}\|F[C,C]\| .
$$
Set $M_0=1$. Choose an attaining code $C$ and a nonnegative unit maximizing eigenvector $f$, extended by zero off $C$. Discard zeros. Let $\lambda=M_n$, $g=Ff/\lambda$, $\pi(x)=f_x^2$. In the notation of [BRIDGE](BRIDGE.md) the same low-frequency argument works for this $Q$, since the ratio to $P$ is strictly below one at every surviving nonconstant frequency. Thus $\Theta=T$ implies $\lambda=e^{-o(n)}$ by the constant mode and $M_n\le1$, and a strict gap implies exponential decay of $M_n$.

## One score for all replacements

We have $g=f$ on $C$ and for **every** code $D$ in this dimension,
$$
 \sum_{z\in D}g_z^2\le1.
$$
Indeed $v=F^{1/2}f/\sqrt\lambda$ has norm one and $g=F^{1/2}v/\sqrt\lambda$. Restricting $F^{1/2}$ to rows in $D$ costs at most $\sqrt{\lambda}$ in norm. Thus the weighted replacement condition is exact. For example, for a code $B$ the sum of $g^2$ on $B$ cannot exceed the mass of its closed neighborhood in $C$, since one can replace that neighborhood by $B$.

The optimizer also cannot hide on a small collection of labels. For a subset $S\subseteq C$ the same row argument gives $\pi(S)\le\|F[S,S]\|/\lambda$. Under equality, the low-frequency estimate in BRIDGE therefore gives exponentially small mass uniformly on sets of size at most $T^n e^{-\delta n}$ for every fixed $\delta>0$. Apply this to all atoms above $T^{-n}e^{\delta n}$ to see $H(\pi)=n\log T-o(n)$.

## Stability under shifting an axis

For $T_{i,r}$ the shift of axis $i$ by $r$, the row restriction bound and commutation give
$$
 \sum_{x\in C}(g_{x+r e_i}-f_x)^2\le\|(T_{i,r}-I)v\|^2 .
$$
Use the normalized Fourier law $|\widehat v|^2$. It has mean frequency weight at most $\log(1/\lambda)/\log(1/\beta)$, where
$\beta=\max_{j\ne0}\lambda_j(P)/w<1$.
Indeed its expectation of $\beta^{-\mathrm{wt}}$ is at most $\lambda^{-1}$ by comparison to $P^{\otimes n}$, which restricts to identity on $C$. Jensen proves the estimate. In particular,
$$
 \frac1n\sum_i\sum_{x\in C}\pi(x)\max_r
 \left|g_{x+r e_i}/f_x-1\right|^2
 \le\frac{24\log(1/\lambda)}{n\log(1/\beta)} .
$$
This tends to zero under equality. For any fixed number $k$ of axes the same result holds on a uniform $k$-subset, with constant $4(7^k-1)k$ instead of $24$, by a union bound on hitting a nonconstant frequency.

## The tail weights must survive every projection test

Write a word as $(a,z)$ with $a$ on a $k$-set $J$, and put $b_J(z)=7^{-k}\sum_a g(a,z)$. For **every** independent set $D$ of tails,
$$
 T^k\sum_{z\in D} b_J(z)^2\le M_{n-k}/M_n.
$$
The averaging row applied to $(Q^{1/2})^{\otimes k}$ has squared norm $(w/7)^k=T^{-k}$. The other factor restricts to $D$ with squared norm at most $M_{n-k}$. Apply this tensor bound to $v/\sqrt\lambda$.

There is a sharper error bound for this average. Let $\delta_J$ be the squared Fourier mass of $v$ on frequencies nonzero somewhere on $J$. The uniform average of translations on $J$ is the orthogonal projection onto the remaining modes and commutes with $F^{1/2}$. Restriction to $C$ thus gives
$$
 \sum_{(a,z)\in C}(f_{a,z}-b_J(z))^2\le\delta_J,\qquad
 \mathbb E_J\delta_J\le k\log(1/\lambda)/(n\log(1/\beta)).
$$
For any subset $S$ projecting injectively to an independent set of tails, the triangle inequality gives
$$
 \sqrt{\pi(S)}\le T^{-k/2}\sqrt{M_{n-k}/M_n}+\sqrt{\delta_J}.
$$

Under equality take record dimensions $n\to\infty$ with $M_{n-k}/M_n\le e^{o(1)k}$ simultaneously for $0\le k\le n$. For each positive $\epsilon\downarrow0$ choose a sufficiently late running maximum of $M_n e^{\epsilon n}$, possible by subexponential decay. For every fixed $k$, on a $1-o(1)$ fraction of $k$-subsets $J$ the preceding translation estimate gives $\sum_{(a,z)\in C}(f_{a,z}-b_J(z))^2=o(1)$. Hence for **every** subset $S$ of $C$ whose projection off $J$ is injective and independent,
$$
 \pi(S)\le T^{-k}+o(1).
$$
In fact take the projected set for $D$ and use the triangle inequality. The same approximation is uniform over all choices of $S$ for a good $J$. At $k=1$ the conflict graph of the projection keeps repeated tails as distinct adjacent vertices. Its fractional chromatic number is at least $T-o(1)$ by weighting every color class with $\pi$. This is stronger than the necessary threshold from a single [fiber step](G12-REVIEW.md).

## The same weights determine every typical local transition

On $C$ define the reversible Markov transition
$$
 K(x,y)=F(x,y)f_y/(\lambda f_x).
$$
Its stationary law is $\pi$. For $x=(i,z)$ with the chosen letter first, set
$$
 h_j=\frac{\sum_{(j,z')\in C} Q^{\otimes(n-1)}(z,z') f_{j,z'}}{\lambda f_x}.
$$
Then $\Pr(Y_1=j\mid X=x)=Q_{ij}h_j$ and $(Qh)_l=g(l,z)/f_x$ for all seven $l$. On a uniform random axis and $x\sim\pi$, under equality this last vector approaches the all-ones vector in mean square by translation stability. The only possible limiting $h$ are
$$
 h_j=w^{-1}(1+\Re(\gamma\,\omega^j)),\qquad
 \omega=\exp(6\pi\mathrm i/7),\qquad |\gamma|\le1/q,\quad h_j\ge0 .
$$
Indeed $h\ge0$, the sum of its entries is controlled by $Qh$, and $\ker Q$ consists of the two modes $\pm3$. The amplitude bound is the seven-point minimum in TILT. Compactness gives convergence in probability to this family. Unlike an averaged gap histogram, this is conditional on the **whole starting word**. Moreover the unnormalized vector is the same for all starting letters over a common tail $z$.

The remaining question is whether the same projected weights can satisfy both the packing inequalities and these local transitions on overlapping blocks. Ordinary Hall matchings impose neither the score formula nor the stationary transitions. No contradiction follows just from the displayed marginals.
