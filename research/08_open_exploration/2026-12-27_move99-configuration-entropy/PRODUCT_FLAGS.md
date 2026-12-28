# Two conditional product laws on the same block

[B78](MENUS.md) excludes reliance on a universal decoder. Instead require vanishing gap and permit many simultaneous changes to one vector per word, keeping it independent of the observation. Independent Codex review supplied both erasure arguments. In [RESAMPLING](RESAMPLING.md) notation put
$$
 C_i=\min(X_i,7-X_i),\quad \pi=(1,1-r,1-b),\quad
 \rho=\tfrac13\sum_c\pi_c,\qquad
 q^1_c=\pi_c/(3\rho),\quad q^0_c=(1-\pi_c)/(3(1-\rho)).
$$
The reference pair has uniform class and then a Bernoulli flag with parameter $\pi_c$. At inactive endpoints only, set $C^*=2$ instead of 1 and $F^*=1$ instead of 0. Use just one correction at a time. Both cost $o(j)$ expected edits.

**Claim.** Suppose $g_+=o(m)$. Take $J,U,F$ as in RESAMPLING. For some constant $\eta>0$ and uniform $K\subset J$ of size $k=\lfloor\eta j\rfloor$,
$$
 \begin{aligned}
 \mathbb E D(P_{F^*_K\mid X}\Vert\bigotimes_{i\in K}\mathrm{Bern}(\pi_{C_i}))&=o(k),\\
 \mathbb E D(P_{C^*_K\mid U}\Vert\bigotimes_{i\in K}q^{F_i})&=o(k),\\
 \mathbb E D(P_{F_K}\Vert\mathrm{Bern}(\rho)^{\otimes k})&=o(k).
 \end{aligned} \tag{1}
$$
All laws implicitly condition on the sampled sets and expectations include them. Keep $U$ at the original outside reports. Thus $I(C_K;U\mid F_K,J,K)=o(k)$ and the pairs $(C^*,F)$ have sublinear divergence from the reference product. This allows substantial total variation on growing blocks.

## Reading flags from the word side

On $J$ use $e_a=v_a\otimes h$ for letters and $H_f=h_f\otimes h$ for tests, with $h_1=h,h_0=(\sqrt T h-v_0)/\sqrt s$. At interior letters add $w_a=(d_a/\|d_a\|)\otimes v_a$ and a private fresh unit direction orthogonal to everything else. Retain just the original line at endpoints. Subspaces of separated letters are orthogonal by the two factors and the defining zeros of $d_a$. For $N_a=\sqrt T\|d_a\|$ the overlap of $w_a$ divided by that of $e_a$ with $H_f$ is $(f-\pi_c)/N_a$.

Choose a basis indexed by $*,0,1$. With $z=\pi_c$, $\delta=z(1-z)/N_a^2$ and $q=(1-\delta,\delta(1-z),\delta z)$ take the coordinates of $e_a,w_a$ respectively to be
$$
 \sqrt{q_t},\qquad N_a\sqrt{q_t}\,(0,-1/(1-z),1/z)_t.
$$
These are orthonormal rows, with $0<\delta<1$ since $\|d_a\|\ge1$. Complete the basis. Each basis vector's test overlap divided by the original overlap is $P(t\mid f)/\sqrt{q_t}$, where the channel erases the flag with probability $1-\delta$ and otherwise returns it.

Let $Q_x$ be the law of all independently erased interior flags conditional on $X=x$, averaging over reports. Replace the word's interior tensor on $J$ by the unit vector with coefficients $\sqrt{Q_x(t)}$ in the product basis. Orthogonality survives every original separation. The ratio of new to old overlap is
$$
 \mathbb E_{t\mid F,x}\sqrt{Q_x(t)/\prod_i q_{i,t_i}} .
$$
Jensen gives a gain in twice the expected log overlap at least $\mathbb E_X D(Q_X\Vert\bigotimes_i q_i)$. The common Bessel budget in RESAMPLING makes this $o(j)$. Thin revelations further to one positive constant probability independent of the letter and add independent marks on endpoints, where the corrected flag is deterministic. Data processing and conditioning on the marks give the first divergence on a random revealed set.

## Reading classes from the test side

Return to the original letter vectors. The sum of $v_a$ with weights $R_{a0}$ over path letters is $\sqrt s\,h_0$ by [ALLOCATION](ALLOCATION.md). Subtracting from the unweighted sum gives $(7-T)h/\sqrt T$ for weights $\pi_c$. These weights sum to $s$ and $7-T$ respectively. Thus the symmetric letter law with class weights $q^f$ has mean $h_f/\sqrt{T_f}$ where $T_1=T,T_0=s$. Its supported letters have overlap $1/\sqrt{T_f}$ with $h_f$.

For each supported class define a vector $a_{fc}$ by
$$
 \langle a_{fc},v_l\rangle=\langle h_f,v_l\rangle\,\mathbf1\{C^*(l,f)=c\}.
$$
The path Gram has rank five and its sole null direction is antisymmetric under reversal (the sine relation of [PREDICTION](PREDICTION.md)). The right side is symmetric. These vectors exist uniquely in the letter span, sum to $h_f$, and have inner product $q_c^f$ with $h_f$ by the mean identity.

Take the columns $\sqrt{1-\delta}\,h_f$ and $\sqrt{\delta/q_c^f}\,a_{fc}$ for a common small fixed $\delta>0$. Their matrix is a contraction. Indeed the sum of column outer products fixes $h_f$ and is $O(\delta)$ on its orthogonal complement. For each $U$ apply their tensor product to the unit vector of square roots of the actual conditional probabilities of independently revealing each corrected class with probability $\delta$. Use this result as the test inside $J$. It has norm at most one and different $U$ are still orthogonal outside. The same overlap ratio and Jensen argument give the second divergence on a random revealed set.

For both tests take $\eta$ less than half the smaller revelation probability. With probability tending to one there are at least $k$ revelations. Subsample uniformly to $k$ of them. Conditional on success the resulting set is uniform and independent of the original variables, so data processing and division by the success probability prove the first two lines of (1) for the same distribution of $K$.

## Closing the two conditionals

Order $K$ and set $\lambda_i=P(F_i=1\mid F_{<i})$. The first line gives $H(F_K\mid X)=\sum_i\mathbb E h_2(\pi_{C_i})+o(k)$ by expanding the divergence. Indeed the conditional marginal probabilities given $X$ approach $\pi_{C_i}$ in mean absolute error by Pinsker, interior log costs are bounded and the entropy cost of the error pattern is $o(k)$ by subadditivity. Hence $\sum_i I(F_i;F_{<i}\mid X)=o(k)$. Conditioning and Pinsker now give
$$
 \lambda_i=\mathbb E[\pi_{C_i}\mid F_{<i}]+o_{L^1}(1)
$$
on average. By the second line and the same marginal argument $\mathbb E[\pi_{C_i}\mid U]=\beta_{F_i}+o_{L^1}(1)$ with $\beta_f=\sum_c q^f_c\pi_c$. Therefore $\lambda_i=\beta_1\lambda_i+\beta_0(1-\lambda_i)+o_{L^1}(1)$ on average. The unique fixed point is $\rho$ by the reference law and $\beta_0>0,\beta_1<1$. Continuity and the divergence chain rule prove the last line. The claimed mutual information follows by decomposing the second divergence given $F_K$ and paying the entropy cost of the corrections.

The conclusion concerns a smaller random block and leaves open the cost of the remaining coordinates. [Clique labels](CLIQUE_COST.md) test the limits of this information.
