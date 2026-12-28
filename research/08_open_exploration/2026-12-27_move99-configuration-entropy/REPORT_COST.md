# What correlations a violating test would need

Use [PRODUCT_TESTS](PRODUCT_TESTS.md) with its fixed $p<2$. Write $Q$ for an arbitrary joint law on a word $X$ of a genuine length-$D$ code and a bit string $Y$. Put $K=\mathbb E D(Q_{Y\mid X}\Vert W(\cdot\mid X))<\infty$. Use natural logarithms. Define
$$
 \mathcal C_p(Q)=\inf_B\left\{
 \operatorname{TC}(Y\mid B)+I(X;B\mid Y)+(p-1)I(Y;B\mid X)\right\}
$$
where $\operatorname{TC}(Y\mid B)=\sum_i H(Y_i\mid B)-H(Y\mid B)$ and the auxiliary $B$ can be any finite random variable jointly distributed with $X,Y$.

**Claim.** Uniformly over all such codes,
$$
 H(X)+D(Q_Y\Vert\mu_D)\le D\log T+pK+\mathcal C_p(Q).
 \tag{1}
$$
For constant $B$ this follows by restricting the variational proof of [EXPONENT (2)](EXPONENT.md) to product functions. The restricted supremum is the sum of output marginal divergences, short of the full divergence by exactly total correlation. Now condition on $B$. The input entropy loses $I(X;B)$, the output divergence gains $I(Y;B)$, and $K$ gains $I(Y;B\mid X)$. Rearrange by the chain rule. The conditioning calculation was independently checked.

## The burden on the exterior

Under the hypothetical $g_+=o(m)$ take exactly the edge experiment of [EXPONENT](EXPONENT.md), with outside words $X$ and outside reports $U$ given $J,L$. For each such conditioning the outside projection identifies the full word because the inside lies in a product of cliques. Write $Q_{J,L}$ for its joint word/report law. Then
$$
 \mathbb E_{J,L}\mathcal C_p(Q_{J,L})\ge (2-p)\kappa j-o(j).
 \tag{2}
$$
Indeed the average $K$ equals $I(U;L\mid\text{full word},J)=(\kappa+o(1))j$. The average slack at exponent two is $o(j)$ by the proof of EXPONENT (3), since both label divergences and that slack are nonnegative and together $o(j)$. Apply (1). In particular the average conditional total correlation of the outside reports is at least the right side, and the same lower bound survives the indicated information costs after conditioning on arbitrary auxiliaries. The scale is $j$ even for exterior length much larger than $j$.

## Approximation by product mixtures

For any mixture $P_Y=\sum_b \lambda_b\prod_i P_{ib}$ with $r$ components,
$$
 \mathcal C_p(Q)\le D(Q_Y\Vert P_Y)+(p-1)\log r .
 \tag{3}
$$
Generate $B$ from $Y$ by the posterior of that mixture. This makes $I(X;B\mid Y)=0$. The joint divergence from the mixture with its label is the marginal divergence by construction. It bounds $\operatorname{TC}(Y\mid B)$ by the divergence chain rule. The other information term is at most $(p-1)\log r$. Thus even approximate representations with mean log component count and mean divergence both $o(j)$ are excluded by (2).

## A criterion on the actual test before optimization

Given any nonnegative nonzero test $a$ with some $Wa(x)>0$ and $p\le c\le2$, set
$$
 P_a(y)=\frac{\mu_D(y)a(y)^c}{\mathbb E_{\mu_D}a^c},\quad
 Q_X(x)\propto(Wa(x))^c,\qquad
 Q(y\mid x)=W(y\mid x)a(y)/Wa(x)
$$
on the positive support. Write $\rho$ for the log of the ratio of the two sides in EXPONENT (1) at exponent $c$. Direct substitution gives
$$
 \rho+D(Q_Y\Vert P_a)=H(X)+D(Q_Y\Vert\mu_D)-D\log T-cK .
$$
Combine (1) and (3) with any mixture $P$ satisfying $P_a\le e^\epsilon P$ pointwise to obtain
$$
 \boxed{\rho+(c-p)K\le\epsilon+(p-1)\log r.} \tag{4}
$$
A single ratio violation can be raised to powers, retaining the chosen exponent. Its normalized test law then requires exponentially many product components even with a sublinear log domination loss. This concerns mixtures of the **normalized powered test**, not the nonnegative rank of $a$ itself.

For instance if $P_a$ is permutation invariant inside a partition into blocks of sizes $n_i$, mix over the vectors of block weights, with the actual masses of those weights. In each component use independent bits of probabilities equal to the respective empirical frequencies. In each block the probability of the specified weight is at least $1/(n_i+1)$ because it is a binomial mode. Thus $\epsilon,\log r\le\sum_i\log(n_i+1)$. This rules out linear log gain for a fixed number of macroscopic symmetric blocks. A sublinear upper bound on one sequence of test gains does not prove exact feasibility at any fixed length.
