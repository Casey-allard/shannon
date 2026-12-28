# Forcing the separation threshold in a matched block

[ADAPT](ADAPT.md) matches an arbitrary block input law but requires enough distance-two contacts in the new reference. Here we obtain both the prescribed marginal and the separation threshold, with no loss at the discrete benchmark, for **every fixed block law allowed by the band test at theta**. The output overlap hypothesis still refers to the resulting channel.

Let $p$ be a distribution on $k$-letter words, $u_0$ uniform, $P=I+uA$ as in [SHIFT](SHIFT.md), and assume
$$
 P^{\otimes k}p=T^{-k}\mathbf1. \tag{1}
$$
This is precisely vanishing of all nonconstant Fourier coefficients avoiding frequencies $\pm3$. For any positive density of disjoint ordered $k$-blocks of a code approaching theta, the limiting average word distribution across those blocks obeys (1). Indeed apply the [perturbed handle argument](BAND.md#why-a-bandlimited-test-constrains-partial-codes) to the real and imaginary parts of each such character with either sign. This works also after taking any subcode of the same limiting rate.

Write $\Pi=\pi^{\otimes k}$, $N$ for the total number of distance-two contacts over all ten pairs and all $k$ sites. There is a symmetric joint law $Q$ of five words with marginal $p$ on each, supported on compatible tuples, such that
$$
 \mathbb E_Q N\ge 0.102 k,\qquad
 D(Q\Vert\Pi)\le5D(p\Vert u_0).
$$
The divergence inequality is strict if $p$ is nonuniform. Symmetry gives at least $0.0102k$ twos per pair in expectation. The law can be chosen in the form
$$
 Q\ \propto\ \Pi\,e^{\alpha N}\prod_r s(X^r),\qquad 0\le\alpha\le7.
$$

## Pressure at a prescribed marginal

Define
$$
 G(\alpha)=5D(p\Vert u_0)+
 \max_{Q:\,Q_r=p}\big[\alpha\mathbb E_Q N-D(Q\Vert\Pi)\big].
$$
For finite $\alpha$ the same scaling proof as in ADAPT works after multiplying the reference by $e^{\alpha N}$. In particular the optimizer has the displayed form, is unique and depends continuously on $\alpha$ by compactness and strict concavity. The derivative of the convex function $G$ is its expected $N$, by bounding a difference quotient using the two optimizers. Equivalently, for $s$ normalized by $\mathbb E_{u_0}s=1$,
$$
 G(\alpha)=\inf_s\left[\log\mathbb E_\Pi e^{\alpha N}\prod_r s(X^r)
                +5D(p\Vert u_0 s)\right].
$$
This follows by taking divergence to the scaled reference, with equality at the matching scale. We prove
$$
 G(\alpha)>0.102 k\alpha \qquad(\alpha>0).
$$
If $G'(0)\ge0.102k$ take $\alpha=0$ and use ADAPT. Otherwise (1) gives $p(x)\le T^{-k}$ since the matrix is nonnegative with unit diagonal. Thus $G(0)\le5D(p\Vert u_0)\le5k\log(7/T)<4k$. The last estimate below gives $G(7)/k>0.62+4\cdot1.26$. The secant from zero to seven forces $G'(7)>0.102k$. At a crossing $G'(\alpha)=0.102k$, the strict bound gives $5D(p\Vert u_0)-D(Q\Vert\Pi)=G(\alpha)-\alpha G'(\alpha)>0$.

## Lower estimates

Write $K=(b,c_1,t,0)$ by distances. All margins in this proof have a [rational replay](../checks/five.py).

1. For $0\le\alpha\le0.04$, $K$ with $t$ replaced by $te^\alpha$ is PSD. The two lower Fourier modes stay positive, the third increases from zero. Thus the five-clique convexity from CLOSURE still applies. Averaging translates gives $G(\alpha)\ge k\log\mathbb E_\pi e^{\alpha N_1}\ge0.599k\alpha$, where $N_1$ counts all twos on one site. Monotonicity of $G$ covers the interval up to $0.18$.

2. For a ternary vector $v$ let $\mu_v$ be the distribution of five iid letters in a uniformly translated and reflected window, with offset distribution $v$. Direct comparisons on the nine orbits give
$$
 \pi e^{0.18 N_1}\ge e^{0.075}\mu_{(.1127,.5673,.3200)},\qquad
 \pi e^{0.6 N_1}\ge e^{0.45}\mu_{(.28,.44,.28)}.
$$
For each of these mixtures $\mathbb E_{\mu_v^{\otimes k}}\prod_r s(X^r)\ge1$ by conditional independence and convexity of the fifth power. This uses a reward, so [the zero-reward obstruction](CEILING.md) does not apply. Monotonicity covers $[0.18,0.6]$ and $[0.6,3]$ respectively.

3. For large $\alpha$, use the coupling
$$
 \nu(x,y)=p(x)p(y)T^k K^{\otimes k}(x,y).
$$
It has marginal $p$ by (1), since $K$ is $P$ followed by a stochastic shift. Take the tuple $(x,x,y,y,y)$. If $r_i$ is the expected fraction of sites at distance $i$ in this pair, substituting the coupling in $G$ and using $H(p)\le k\log7$ gives, with $z=\sum W/(7b^{10})$,
$$
 G(\alpha)/k\ge\log(7/(zTb))
       +5r_1\log(c_1/b)+5r_2\log(t/b)+6\alpha r_2 .
$$
Indeed $H(\nu)=2H(p)-k\log T-\mathbb E_\nu\log K^{\otimes k}$ and four edges join identical copies. To evaluate the pair write $s_0$ for the site average of $T^k p^\top(I_i\otimes K^{\otimes(k-1)})p$, with identity at the designated site. The constant eigenmode gives $s_0\ge T/7$ by PSD. Replacing that identity by $P$ instead gives exactly one by (1). Thus $s_0\le1$, $r_0=bs_0$, $r_1=c_1(1-s_0)/u$, $r_2=1-r_0-r_1$. The lower estimate at $\alpha=3$ is affine in $s_0$ and exceeds $0.62$ at both endpoints. Its slope in $\alpha$ exceeds $1.26$ throughout. This completes the bound.

## Applying the result to the overlap test

For a prescribed partition into finitely many bounded block types, take the reference $Q$ in each block and its actual marginal $p$. The role construction is available for the rewarded tensor. To see this, on one site assign each compatible tuple a containing consecutive triple. Replace each deterministic letter by an independent perturbation giving probability $1-2\eta$ to the old letter and $\eta$ to each other letter of that triple. As $\eta$ decreases to zero the matrix of these columns tends to identity on compatible tuples. The normalized target $\pi e^{\alpha N_1}$ after division by its mass is strictly positive there. Thus for sufficiently small fixed $\eta>0$ the inverse gives strictly positive mixture weights. Symmetrize by role permutations, then take products and scale as in ADAPT. At zero reward one may keep the original nine templates.

The proof of ADAPT now uses the empirical law $Q$ and its divergence to the **original** $\Pi$. The gain per block is exactly $5D(p\Vert u_0)-D(Q\Vert\Pi)$, and every pair exceeds the required threshold. An output overlap estimate must hold under the selected frame construction. A perturbation close to deterministic can disclose too much, so existence of a representation alone does not provide that estimate.
