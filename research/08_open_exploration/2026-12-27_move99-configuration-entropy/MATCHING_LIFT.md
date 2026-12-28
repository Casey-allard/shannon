# Charging agreement without transmitting a witness

[B85](G25-REVIEW.md) defeats tests on prescribed groups because the group visible to the word can be hidden among many candidates. We let the word and the observer weight **all** groups differently. A common matching of their choices contributes to the inner product. This changes the premise in [SUCCESS](SUCCESS.md) that the observer must decode a particular location or rank.

Assume $g_+=o(m)$ and use the terminal sets $K\subset J$, $|K|=k$ of [PRODUCT_FLAGS](PRODUCT_FLAGS.md), with outside reports $U$ on $J^c$. All laws condition on the sampled sets and all final expectations average over them. Write $I(X)$ for the outside positions carrying interiors $2,3,4,5$. Let $s=T-1$, $\tau=2/s=0.86293666\ldots$.

## A pair of inequalities

Fix $r\ge1$. Index arrays by $e=(i,H)$, with $i\in K$ and $H\subset J^c$ of size $r$. Use nonnegative amplitudes $a_e(X)$ and $b_e(U)$, with
$$
 a_e=0\text{ unless }C_i=1,\ H\subset I(X),\qquad
 b_e=0\text{ unless } F_i=1.
$$
For every realization the sum of the **squares** incident to any path or outside position must be bounded by a constant independent of the code size. The families can have arbitrarily many entries, arbitrary overlap, and depend on the full inputs indicated.

Then with $d^2=(T/2)(s/2)^r$,
$$
 \begin{aligned}
 d^2\mathbb E\sum_e \mathbf1_{\{C_i=1,H\subset I(X)\}}
               (\mathbb E[b_e\mid X])^2 &\le \mathbb E\sum_e b_e^2+o(k),\\
 d^2\mathbb E\sum_e F_i(\mathbb E[a_e\mid U])^2 &\le \mathbb E\sum_e a_e^2+o(k).
 \end{aligned} \tag{1}
$$
Only the input array on the right is required for each inequality. The constant in the load condition may depend on $r$. No uniform estimate in growing $r$ is asserted.

## Proof by a direct sum over matchings

Use the word and test families of [RESAMPLING](RESAMPLING.md#selecting-a-test-direction). A test uses the outside bit directions and one handle $h_{F_i}$ at each site of $J$. The original overlaps are positive on the joint support. The Bessel and Jensen estimate there allows a gain of only $o(k)$ in expected twice log overlap, since $k$ is a fixed fraction of $|J|$ asymptotically.

For nonnegative weights $w_e$ write
$$
 Z(w)=\sum_{M\text{ disjoint}}\prod_{e\in M} w_e ,
$$
including the empty matching. Use orthogonal summands for different matchings. In summand $M$, the word has coefficient $\prod_{e\in M}(\sqrt t\,a_e)$ divided by $\sqrt{Z(ta^2)}$. The test uses $b$ in the same way. These are unit vectors after inserting the unit local factors below.

* Unmatched sites retain their original vectors.
* A matched path position uses separate orthogonal basis vectors for 1 and 6 on the word side and their normalized sum on the test side. Only these letters and the active test occur with positive coefficients in the respective families.
* A matched outside position uses one basis vector on 2 and 3 and another on 4 and 5. Silence uses their normalized sum. A report uses a third perpendicular direction.

In each common summand, separated words remain orthogonal at a separating site. Different outside strings remain orthogonal at a differing bit, including a matched bit. Thus each family is orthonormal. All overlaps remain nonnegative even off the supported pairs. On a supported pair, every common matched edge multiplies the original overlap by $d$, since its outside bits are silent and its path overlap was $1/\sqrt T$. The full ratio is
$$
 \frac{Z(td ab)}{\sqrt{Z(ta^2) Z(tb^2)}} .
$$

If $\sum_{e\ni j}w_e\le L$ everywhere, then $\sum_e w_e\le kL$ and
$$
 0\le t\sum_e w_e-\log Z(tw)
 \le \tfrac12t^2(r+1)L\sum_e w_e .
$$
Indeed the derivative of the logarithm is the sum of $w_e$ times the probability under matching weights $tw$ that no chosen edge meets $e$. Each edge has inclusion probability at most $tw_e$. Apply the union bound and integrate. Cauchy–Schwarz bounds the incident sums for the mixed weights too.

Take twice logs, divide by $tk$, take the upper limit for fixed $t>0$, then send $t$ down to zero. This gives
$$
 2d\,\mathbb E\sum_e a_e b_e\le\mathbb E\sum_e(a_e^2+b_e^2)+o(k).
$$
Choose $a_e=d\,\mathbf1_{\{C_i=1,H\subset I(X)\}}\mathbb E[b_e\mid X]$ or $b_e=d F_i\mathbb E[a_e\mid U]$. Conditional Jensen preserves bounded squared loads, proving (1).

## Why one site already matters

Take weights $p_{ij}(U)\ge0$ per active row with sum at most one, zero on inactive rows, and with bounded column sums. Use $b_{ij}=\sqrt{p_{ij}}$. For $U'$ drawn independently at the same word, the first inequality in (1) says
$$
 \mathbb E\sum_{i:C_i=1}\sum_{j\in I(X)}
       \sqrt{p_{ij}(U)p_{ij}(U')}
 \le 2u\tau\,\mathbb E\sum_{i:C_i=1}\sum_j p_{ij}(U)+o(k). \tag{2}
$$
Indeed $\Pr(C_i=1\mid U)=F_i/(Tu)+o_{L^1}(1)$ in row average by PRODUCT_FLAGS. As $2u\tau<0.958$, any scheme of linear class 1 mass loses over four percent of it to instability or to sites outside the true interiors. This tests a randomized posterior proposal with no bound on the entropy of its address.

Equivalently, the advantage factor on the active path is $q=T/(2Tu)=1/(2u)=0.90096886\ldots$. In the [edge experiment](CLIQUE_COST.md), on an active row the outer edge event (12 or 56) has conditional probabilities $(1,u,0)$ on the three classes. Bayes gives class 1 probability $1/(1+u\pi_2)=q$ on that event in the reference law. The cubic for $u$ gives the identity. Thus $q>\tau$. The direct sum proves (2) without conditioning on signed labels.

A single added deterministic interior would let every row point to the same site at constant extra loss. This is why an unrestricted sum of repeated uses would be false. [Capping the total](CAPPED.md) handles that case. [Higher moments](WITNESS_MOMENTS.md) test both resampling and posterior draws.
