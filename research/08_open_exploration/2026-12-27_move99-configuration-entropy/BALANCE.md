# Localized mixed contacts with both kinds of differences at linear scale

[Move 97](../2026-12-27_move97-localized-extraction/AVOIDANCE.md) precludes extracting a large set without mixed pairs. B67 lost the budget to exclude pure pairs by one PSD comparison. We retain the contacts and combine [positive flow](HEAT.md) with the geometry of the **full** averaged kernel. This removes the small-fiber assumption of [LOAD](LOAD.md) for the following consequences.

Write $T=7/(1+2u)$, $u=1/(2\cos(\pi/7))$, $P=I+uA$, $K_u=P^{\otimes n}$. Take any code $U$, size $M$, deficit $\Delta=\log(T^n/M)$, and any prescribed $k$-set $J$. Its incidence set $V$ consists of the $N=M2^k$ outputs $z=x+a$ with $x\in U$ and $a$ a binary mask on $J$, zero elsewhere. Each output identifies its origin and mask by independence. A common sign per axis is equivalent by reflection. Use the symmetric weights
$$
 W(z,w)=2^{-k}K_u(z,w),\qquad z=x+a,\quad w=y+b .
$$
For a positive entry no original difference has Lee distance three and all twos lie in $J$. Write $i,j$ for counts of ones and twos **inside** $J$, and $h$ for the exterior ones. Set
$$
 A_0=(1+u)/2,\quad A_1=(1+2u)/4,\quad A_2=u/4,\quad
 d=4q-2,\quad e=2(1-q),\quad q=\cos(\pi/7).
$$

**Theorem.** Suppose $k\to\infty$ and $\Delta=o(k)$. This includes every prescribed linear block along any theta-rate sequence. For any fixed $\epsilon>0$, call a positive entry good if
$$
 i+h\ge k/7000,\qquad 0.049k\le j\le0.223k,\qquad
 \left|\frac{j}{A_2}-\frac{d(k-i-j)}{A_0}-\frac{ei}{A_1}\right|\le\epsilon k.
$$
For every fixed $\eta>0$, apart from an exponentially small fraction in $k$ of the **incidences**, the good row sum is at least $e^{-\eta k}$. The exceptional set may depend on $J$. The estimate also holds into any subset of incidences of relative size $e^{-o(k)}$ for all but an exponentially small fraction of that subset, with the same original weights.

In particular all those rows have at least $e^{(0.049\log(1/u)-\eta)k}$ distinct partner labels, since every two forces a one in the outputs and summing over a single partner's masks costs at most $u^j$. The two linear counts refer to the original words. The result neither assumes nor produces independence of the shifted words.

## Two upper estimates on the discarded mass

For any $S\subseteq V$, with $\sigma=|S|/N$, the constant Fourier mode of $K_u$ gives
$$
 N^{-1}\sum_{z,w\in S}W(z,w)\ge e^{-\Delta}\sigma^2 .
$$
The total mass with this normalization over $V^2$ is at most one. Indeed it equals the normalized quadratic form on $\mathbf1_U$ of the mask-averaged kernel. Off $J$ the factor is $P$. On $J$ it is
$$
 Q=A_0 I+A_1 A+A_2 B=P-A_2D,\qquad D=dI+eA-B ,
$$
where $B$ is distance-two adjacency. Here each endpoint uses an independent fair bit. By [HEAT](HEAT.md), $D\succeq0$. Since $D=(2I-A)P/u$, the whole family $Q(t)=P-tD$ is PSD for $0\le t\le u/(2+2q)$ and bounded above by $P$. The value $t=A_2$ is interior. Tensoring and restricting to the code gives the upper bound one throughout this interval.

**Few ones.** On $J$ replace $A_1$ by $0.0008$. The bound $e^{-k/1000}$ from HEAT still holds on every $k$-axis code. In the final comparison there, the argument increases from $e(A_2-0.02)$ by $0.0008$, remaining below $0.003^{4/7}0.4^{3/7}$. The modified matrix stays positive definite by $1-(d+2)A_2-0.0016>0$.

On the exterior replace $P$ by $I+A/2$. It is the sum of $(e_l+e_{l+1})(e_l+e_{l+1})^\top/2$ over the seven edges. Each exterior tensor summand selects a clique of exterior words. Within that clique the projections of the selected codewords to $J$ are distinct and independent. Apply the modified HEAT estimate to the corresponding weighted projections and sum. The total squared norms sum to $M$ because the exterior diagonal is one. Thus the modified normalized mass is at most $e^{-k/1000}$. Restoring the factors multiplies each original pair's weight by
$$
 (A_1/0.0008)^i(2u)^h\le e^{6.5(i+h)} .
$$
Consequently the mass with $i+h<k/7000$ is at most $e^{-k/14000}$. This argument permits arbitrarily large exterior fibers.

**Balance.** For the family $Q(t)$ the derivative of the log of a surviving original pair weight at $t=A_2$ is
$$
 j/A_2-d(k-i-j)/A_0-ei/A_1 .
$$
On a fixed neighborhood all three coefficients are positive and second log derivatives are bounded in absolute value by a constant per axis. For each sign, a small fixed displacement of that sign multiplies all weights with signed derivative above $\epsilon k$ by at least $e^{c_\epsilon k}$ for some $c_\epsilon>0$. The displaced total is at most one. The same reasoning excludes the indicated tails for $j$ since the zero-derivative range for $j/k$ lies in
$$
 \left[\frac{eA_2}{A_1+eA_2},\frac{dA_2}{A_0+dA_2}\right]
 \subset(0.049,0.223).
$$
Indeed the extrema come from all non-twos being ones or zeros. Outside the enlarged interval the absolute derivative is uniformly bounded below by a positive multiple of $k$.

The discarded mass is therefore $\le e^{-ck}$ for some $c>0$ eventually. Apply the lower bound to the set of rows with good sum into $S$ below $e^{-\eta k}$ inside $S$. Its relative size $\tau$ in $V$ satisfies $e^{-\Delta}\tau^2\le e^{-ck}+\tau e^{-\eta k}$. This proves the theorem.

## Simultaneous partners with prescribed marginals

In fact the good entries support a symmetric substochastic matrix with almost every row summing to one, and entries at most $e^{\eta k}W(z,w)$. Start from zero and increase each unordered good entry symmetrically as far as its cap and the two row budgets permit. Among the final unsaturated rows all mutual good entries are at their caps. The same inequality for $\tau$ bounds their fraction exponentially. Add each residual on its diagonal. The resulting symmetric stochastic matrix couples the uniform incidence law to itself with exponentially small probability of a nongood pair. This yields simultaneous coverage without requiring the original rows to be uniform.

## One small pool for almost every shift

For any fixed $s\in(u,1]$ and $0<\delta<0.049\log(s/u)$ choose $\eta>0$ with $\delta+\eta<0.049\log(s/u)$. Retain each original independently with probability $e^{-\delta k}$ and draw one uniform mask per retained label. For each of the typical rows above, its good $K_u$ load from this pool has expectation at least $e^{-(\delta+\eta)k}$. Each independent summand is at most $u^{0.049k}$ so the variance is at most this bound times the mean. By Chebyshev the probability of falling below half the stated lower bound is exponentially small. Averaging and Markov give one pool of at most $3Me^{-\delta k}$ outputs leaving only an exponentially small fraction of rows below that threshold. For these covered rows the good $K_s$ load is at least
$$
 \tfrac12\exp((0.049\log(s/u)-\delta-\eta)k).
$$
The pool uses distinct origins and works jointly for typical labels and masks. Its internal $K_s$ load is uncontrolled. See [LOAD](LOAD.md) for the different condition on interactions among the chosen outputs.
