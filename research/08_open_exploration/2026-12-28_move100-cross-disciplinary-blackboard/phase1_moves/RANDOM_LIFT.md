# Selecting whole quotient fibers does not make random supports liftable

**Written result.** In the [Move 99 biased sample](../../2026-12-27_move99-configuration-entropy/QUOTIENT.md), with probability tending to one, every separated physical code over the sampled quotient words has size at most $T^{3n}e^{-\Omega(n)}$. The result also holds for uniform sampling with the same sample size. **Arbitrary nonlinear subsets of all fibers** are allowed, including choices depending on the full sample.

B57 allows bias with a shared check at the relaxation optimum. Move 99 excluded low-rank affine fillings of the sample. We remove the rank hypothesis by combining the [unique shift](../../2026-12-27_move98-quotient-fibers/FIBERS.md) with [random compression](../../2026-12-27_move99-configuration-entropy/RESTRICTION.md) on whole fibers. This conclusion does not cover deliberately structured supports.

## A deterministic necessary test

Let $T=\vartheta(C_7)$, $t=T^3/7$, $K=I+u A(C_7)$ with $u=1/(2\cos(\pi/7))$, and $F$ the [quotient kernel](../../2026-12-27_move98-quotient-fibers/FACE.md). Use the uniform law or the [verified biased law](../../2026-12-27_move99-configuration-entropy/checks/constants.py) $\mu$ on the 49 quotient letters. Both satisfy $F\mu=\mathbf1/t$ and $\max\mu<1/40$. Restrict all operators to complete fibers over the positive support. Put $\tilde\mu(a)=\mu(\pi a)/7$ and
$$
 P=T^3\operatorname{diag}\sqrt{\tilde\mu}\ K^{\otimes3}\ \operatorname{diag}\sqrt{\tilde\mu}.
$$
It is PSD and fixes $v=\sqrt{\tilde\mu}$ since each nonzero quotient block of $K^{\otimes3}$ is $F_{xy}$ times a permutation. It is similar to a stochastic matrix. The eigenvalue one is simple. For the biased law only the kernel line is removed. Distinct deleted points have cyclic maximum distance three. A coordinate path can detour around each deleted point through its punctured unit cube, which is connected and contains no other deletion. Thus the positive graph is connected.

Index a block by a quotient word $x$. Let $R$ be block scalar with entries $r_x=t^n\mu^{\otimes n}(x)$ and $D$ any selector of complete blocks. Define
$$
 A(z)=((1+z)P-zI)^{\otimes n},\qquad B(z)=R^{-1/2} A(z)R^{-1/2}.
$$
Each one-site block in $B$ is a permutation times $(1+z)F_{xy}-\mathbf1_{x=y}z/(t\mu(x))$, or zero. Choose a sufficiently small fixed $0<a<1/6$. On $|z-a|=a/2$ all these norms are at most a fixed $\xi<1$. Off the diagonal use $(1+3a/2)u$, and on it use $|1-z(1/(t\mu(x))-1)|$ with finitely many positive coefficients. Thus on a separated code $C$ inside $D$ the normalized indicator $h$ has $|h^*B(z)h|\le\xi^n$ by the exact support.

Let $\Pi$ project onto tensors with at most $\delta n$ factors in $v^\perp$ for small fixed $\delta>0$. It commutes with $A(z)$. The following two estimates **together exclude** theta rate.
$$
 \|D R^{-1/2}\Pi R^{-1/2} D\|\le e^{o(n)},\qquad
 \mathop{\mathrm{avg}}_{|z-a|=a/2}\|D R^{-1/2}(I-\Pi) A(z)R^{-1/2}D\|\le e^{-\Omega(n)}. \tag{1}
$$
Indeed $f(z)=h^*R^{-1/2}\Pi A(z)R^{-1/2}h$ is a polynomial. Its mean absolute value on that circle is exponentially small, hence so is its maximum on radius $a/4$ about $a$ by Cauchy's formula. Its maximum on radius $2a$ is at most $e^{o(n)}$ by the first test, since $|\lambda-(1-\lambda)z|\le1$ for $0\le\lambda\le1$, $|z|\le1$. The three-circles inequality gives $|f(0)|\le e^{-\Omega(n)}$ using the intermediate radius $a$. At zero the retained PSD tensor includes $v^{\otimes n}$ with eigenvalue one. After scaling this vector is constant $(7t)^{-n/2}$ so $f(0)\ge |C|/(7t)^n$. The estimates work for every $h$ at once.

## Why independent block selection passes both tests

Use independent Bernoulli block selectors of means $r_x$. The following form of the restriction estimate applies with $H=\log(2\dim A)=O(n)$ and block operator norms. For any zero block-diagonal matrix $Y$,
$$
 E\|DYD\|\lesssim\|\sqrt R Y\sqrt R\|+
 \sqrt H\left(\max_i\|Y_{i,*}\sqrt R\|+\max_j\|\sqrt R Y_{*,j}\|\right)+H\max_{ij}\|Y_{ij}\|.
$$
For a rectangular $X$ put $b=\max_i\|X_{i,*}\|$. Apply [matrix Bernstein, Theorem 1.4](https://arxiv.org/pdf/1004.4389) to $X^*(D-R)X$. Each centered summand has norm at most $b^2$ and the variance sum is bounded by $b^2 X^*RX$ since $(X_i^*X_i)^2\preceq b^2 X_i^*X_i$. Thus $\|DX\|\le\|\sqrt R X\|+2b\sqrt s$ except with probability at most $\dim(A)e^{-s}$. Integration gives the expectation estimate, also for a maximum over the block columns by union bound. Split block indices into two random parts. Each ordered off-diagonal block survives with probability $1/4$ in the restriction from the second part to the first. Apply convexity with factor four, then condition on the first side and apply the rectangular estimate to the other via adjoint. Apply it again to the weighted matrix and to each block column on the first side. This proves the display for complex matrices as well.

For the low projector,
$$
 \|\Pi_{xx}\|/r_x\le t^{-n}\sum_{j\le\delta n}\binom nj(\min_{\mu>0}\mu)^{-j}\le e^{-\Omega(n)}
$$
for sufficiently small $\delta$, by expanding $\Pi$ and using $\|(vv^*)_{xx}\|=\mu(x)$ at one site. Thus $X=R^{-1/2}\Pi$ has exponentially small maximum block row norm and $\|\sqrt R X\|=1$. The rectangular estimate proves the first part of (1), even with bound two, with high probability.

For the high operator $Y=R^{-1/2}(I-\Pi) A(z)R^{-1/2}$ on the circle we have three estimates.

* The weighted operator norm is exponentially small since each non-Perron eigenvalue has modulus strictly below one after perturbation and more than $\delta n$ such factors occur.
* The weighted block row norm squared is bounded by $\|A(z)_{x,*}\|^2/r_x$ by commutation and projection. At $z=0$ the one-letter ratio is $t\sum_y\mu(y) F_{xy}^2\le u+(1-u)t\max\mu<1$. By continuity shrink $a$ if needed. Tensoring gives exponential decay and the same argument applies to columns.
* Every block of $B(z)$ has norm at most $\xi^n$. Each subtracted low block has exponentially small norm by factoring through $\Pi$ on both sides and applying the diagonal estimate. Thus all blocks of $Y$ are exponentially small. Removing the diagonal changes the three bounds and the final norm by exponentially little since $\|R\|\le1$.

Integrate the expectation estimate on the circle and apply Markov. This proves (1). For $M=\lfloor t^n/n^2\rfloor$ independent draws, first draw a Poisson number of mean $2M$, at least $M$ with high probability. Occupied blocks are independent with probabilities $1-\exp(-2M\mu^{\otimes n}(x))\le r_x$. Couple by inclusion and use monotonicity of maximum code size.

**Scope.** This argument gives a necessary spectral test for deterministic supports and an exclusion of these two sampling rules. A large norm alone provides no code. In particular the known pentagon and keyed constructions cannot be excluded by applying a random-support conclusion to a selected support. No general graph functional, complement claim or Haemers improvement is used.
