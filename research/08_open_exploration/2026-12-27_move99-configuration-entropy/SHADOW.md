# Simultaneous replacement tests can miss the original conflicts

[G13](G13.md) asks about a single abstract graph with a nonnegative Gram matrix. Here the entries are actual products of the physical $Q$ on common tails, with the right exponential normalization. We retain a whole family of graphs on the **same** labels. We relax one particular requirement. When drawing projected edges we omit pairs that were already confusable in the full space. On a code this omission has no effect. On the examples below it matters.

B70 treated prescribed tests on fixed trees of actual codes. This result covers **adaptive** tests on overlapping erasures, at the cost of relaxing original independence. Neither theorem implies the other.

## Tests required at equality

Use [PERRON](PERRON.md) notation. On erasing $J$ of size $k$, write $c_x=x_J$ for the old prefix. Join distinct labels in $H_J$ when their tails are confusable (including equal) and their old prefixes are separated, meaning some gap two or three. For a code this includes **every** pair with confusable tails. Let $S_x$ be an independent set in $C_7^{\boxtimes l}$, possibly empty, such that along each edge $S_x,S_y$ are disjoint with independent union. At $l=0$ the only available word is the empty word. On indices $(x,b)$ for $b\in S_x$ put
$$
 W_{(x,b),(y,d)}=Q_J(x,y)Q^{\otimes l}(b,d)
$$
using [RESTRICTION](RESTRICTION.md) notation. For an actual code these are the entries of the restriction to the new code. Thus $\|W\|\le M_{n-k+l}$ simultaneously for every such assignment.

Under $\Theta=T$ we can choose **two-sided** record dimensions. Write $d_j=-\log M_j=o(j)$ and choose any $\epsilon\downarrow0$. Minimize $d_j+\epsilon |j-N|$ over nonnegative integers, taking $N$ sufficiently large that $d_N<\epsilon N/2$. Each minimizer $n$ exceeds $N/2$ and satisfies $M_m/M_n\le e^{\epsilon|m-n|}$ for all $m\ge0$. Therefore the norm test normalized by $s=M_n$ has upper bound $1+o(1)$ for all fixed $k,l$. At $l=k$ the upper bound is exactly one. At $l=0$ [PERRON](PERRON.md) also bounds the mass of every independent set in $H_J$ by $T^{-k}+o(1)$ for typical fixed $k$ erasures.

## Counterexample to an inference using those tests alone

For **any** $0<s\le1$ with $-\log s=o(n)$, take $X$ from [RESTRICTION](RESTRICTION.md), with uniform mass and constant unit vector $f=|X|^{-1/2}\mathbf1$. For some fixed $\kappa,c>0$ we have, simultaneously for every $J$ of size $k\le\kappa n$, **every** integer $l\ge0$ and **all** admissible assignments,
$$
 \|W\|/s\le 1+e^{-cn},\qquad
 \frac{\alpha(H_J)}{|X|}\le (1+e^{-cn})T^{-k}.
$$
The old assignment has Rayleigh quotient $1+O(e^{-cn})$ after division by $s$. All fixed-size conditional row tests of G13 hold to vanishing error. The graph condition is imposed **only** on the edges as defined above.

**Proof.** With $q=\cos(\pi/7)$ define the complementary Gram matrix
$$
 R_{ij}=\left(1+q^{-1}\cos(6\pi(i-j)/7)\right)/w .
$$
It has unit diagonal, zeros on neighbors and $R\succeq \mathbf1\mathbf1^\top/w$. Write $U_{xy}=R^{\otimes k}(c_x,c_y)$, so $U\succeq\mathbf1\mathbf1^\top/w^k$. By the Schur product theorem and (1) of RESTRICTION, with $\eta$ exponentially small,
$$
 Q_J\preceq w^k(U\circ Q_J)
 \preceq w^k\big(U\circ(P_J-I)+\eta I\big)
$$
on $X$, since $U$ has unit diagonal. Tensor first with $Q^{\otimes l}$, then increase that factor to $P^{\otimes l}$ on the PSD upper bound and restrict to the selected indices. The $\eta$ term costs only $w^k\eta$, since each $S_x$ is independent.

In the remaining term distinct prefixes have zero block. A neighboring letter gives a zero in $U$. Otherwise distinct prefixes are separated, so either $P_J(x,y)=0$ or the corresponding edge forces $P^{\otimes l}[S_x,S_y]=0$. Within each common prefix, off-diagonal blocks have norm at most $P_J(x,y)$ because each $S_x$ indexes orthonormal vectors for $P^{\otimes l}$ and the cross Gram has norm at most one. Diagonal blocks vanish. Apply (2) of RESTRICTION to the scalar matrix of these bounds and use the vector of block norms in the Rayleigh quotient. Multiplication by $w^k$ gives $s$ plus an exponentially small error, independently of $l$.

Take $l=0$ on an independent set $D$ and use the constant Fourier component $Q_J[D,D]\succeq T^{-(n-k)}\mathbf1\mathbf1^\top$. This yields the second estimate by the size of $X$. The original quotient and the conditional estimates follow from the last section of RESTRICTION. In particular for one erased axis $B=Q_J/s$ is completely positive by the nonnegative square root $P/\sqrt w$ of $Q$, and $B_{xx}=a^{n-1}/s$. Its edge mass tends to zero. Indeed on confusable tails $Q_J\le r^{n-1}P_J$ with $r=\max(a,2/w)<1$, and the total off-diagonal $P_J$ row is $O(1)$ for fixed $k$ by the same truncated scalar bound as (2), summing over all old prefixes. For this last bound use distance at least $\delta n-k$ in the tail and mean at most $sT^k$. Thus all G13 limits hold with the same weights.

## What is missing

The average off-diagonal $P_\varnothing$ row in this model is $s+O(e^{-\Omega(n)})$, versus exactly zero in every code. In particular $X$ is **not a code**. The difference survives division by $s$ even if $s\to0$. The model supplies an approximate eigenvector and tests for allowed assignments. It makes no claim of exact spectral optimality, and omits the old conflicts even from tests retaining all coordinates. With every original conflict included, the old assignment would itself be illegal.

Consequently an argument using only the displayed limiting inequalities and the common conditional law cannot force excess projected mass. One can still exploit exact zeros, exact equality conditions at the optimum, or an inference unstable at exponentially small errors. [UNIFORM](UNIFORM.md) upgrades this to the actual Perron vector on the sampled set. The earlier [sampling theorem](SAMPLING.md) applies before deletion, so one can also require every genuine code inside $X$ to have root at most $\sqrt{7T/3}+o(1)$, below 2.783 asymptotically. Both events hold with high probability. No unrestricted capacity bound follows from this construction.
