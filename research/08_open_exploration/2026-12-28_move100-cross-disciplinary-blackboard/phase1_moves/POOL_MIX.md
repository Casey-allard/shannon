# A random fraction of any prescribed linear pool suffices

[Random coordinate lemma](MASK.md) · [Physical moment argument](PHYSICAL.md) · [B158](ORIENTATION.md)

**Theorem.** Let $V\subseteq\mathbb F_7^n$ be a linear space of size $T^n e^{o(n)}$ with $Z=\sum_{v\in V}L^{\otimes n}(v)=e^{o(n)}$. Prescribe any pool $P$ of $k=\Omega(n)$ positions. Choose a uniform subset $S$ of $r$ of them with $r/k\to\alpha\in(0,1)$. Replace the rows in $S$ by independent uniform linear combinations of **all positions in the pool**, conditioning the transformation to be invertible. Leave every other position unchanged. Except with probability $e^{-\Omega(n)}$, every separated subset of the transformed space has density at most $e^{-\Omega(n)}$.

In particular use a B131 graph space $V=\{(x,Cx)\}$, with $n=3m+k_{out}$ and size $343^m$. Its physical mass equals the board mass by summing lifts. The pool can be just one prescribed triple pool, or all outputs in any prescribed linear-sized region. This preserves the suffix kernel when the pool lies in the suffix. It covers arbitrary partial fibers. It also applies to any hypothetical linear code at theta rate, for which $Z=1$. B158's global rank argument did not supply this conclusion.

## The observed marginal

Write $d=v_P$ and split $V$ linearly into this observed image and a hidden kernel. Extend the following function by zero off the image:
$$
 F(d)=\sum_{v\in V:v_P=d} L^{\otimes P^c}(v_{P^c}).
$$
It is nonnegative and positive definite by restriction and pushforward (or sum the product kernel times $1_V$). We have $F(0)\le Z$ and $\sum F L^{\otimes P}=Z$. Put $A=P\setminus S$. By [the mask lemma](MASK.md) for $L$, except with exponentially small probability,
$$
 \sum_{d:d_A=0} F(d)^2\le T^r e^{-\Omega(n)}.
$$
The same estimate holds with the constraint replaced by the weight $L^{\otimes A}(d_A)^2$. Indeed for each fixed $d_A$ the sum on its coset is bounded by that at zero by positive definiteness of $F^2$. The number with weight at most $\eta n$ costs an arbitrarily small exponential rate for sufficiently small fixed $\eta$. On the rest gain $L(1)^{\eta n}$ against a single power and use
$$
 \sum F^2 L^{\otimes A}\le F(0)\sum F L^{\otimes A}\le F(0) T^r Z
$$
by comparing the free kernel on $S$ with $TL$ in frequency.

## Reduction to the physical proof

For a good mask put $f_0(v)=L^{\otimes S^c}(v_{S^c})$. The constant Fourier term gives $\sum_V f_0\ge |V|T^{-(n-r)}=T^r e^{o(n)}$. Set $f=T^r f_0/\sum_V f_0$. Its marginal $G$ on the **whole** observed image is a scalar at most $e^{o(n)}$ times $F L^{\otimes A}$. Thus $\sum G^2\le T^r e^{-an}$ for some fixed $a>0$, and $G(0)\le e^{o(n)}$. Conditioning on only $d_S$ would require a different estimate.

Before conditioning on invertibility the new rows are independent uniform forms on the observed image, by surjectivity of restriction of linear functionals. Apply the [dense specialization](ORIENTATION.md#applying-the-moment-proof) of the physical moment argument with $NM=|V|$, $N=|V_P|$ (image size), $M=|\ker(v\mapsto v_P)|$, and $r$ fresh rows. In detail, remove $d=0$ and $G(d)>e^{-an/2}$, losing relative mass at most $G(0)/T^r+e^{-an/2}$. The uncut $D_2$ is at most $e^{-an}$ and the truncated primal factors gain $e^{-(v-2)an/2}$ at order $v\ge2$. Use $\log7$ as the per-$n$ bound on $\log(NM)/n$, with $r/n$ bounded below. The exact span, proportional pair and uniform shift arguments then apply unchanged. A difference in the support of the cut kernel times the fresh output weights is nonzero and confusable at every transformed position. The signed test therefore bounds any separated subset in the original message space. Conditioning the $r\times r$ minor on columns $S$ to be invertible costs a factor below $6/5$ by the projective line union bound. This proves the claim.

**Scope.** The set of changed rows is random inside the prescribed pool. The theorem does not claim failure for every choice of that set, for combinations restricted to those changed rows, or for a deterministic transformation. Taking a fixed fraction as small as desired does not give a uniform exponent as that fraction tends to zero. Changing $o(n)$ positions of an already separated code always preserves a subexponential fraction by fixing their original values.
