# Matching the local input distribution in the role test

[ROLES](ROLES.md) tests against uniform input. [The two-letter example](DETECT.md) makes that test exponentially successful using a known local correlation, even though the far count exceeds its benchmark. We absorb local correlations into the reference **before** testing. The change has a nonnegative gain in the count. It need not preserve the threshold on twos, so we give two ways to check that threshold.

## A family of lower bounds

Partition the positions in advance into blocks from any fixed finite list of types. A block of type $a$ has length $k_a$ and a prescribed distribution $q_a$ on its words. The numbers of blocks divided by $n$ tend to $c_a$, with $\sum c_a k_a=1$. For one block suppress subscripts, let $u$ be uniform on its $7^k$ words, and write $\Pi=\pi^{\otimes k}$ for the five-word target of ROLES. Put
$$
 s=q/u,\quad Z_s=\mathbb E_\Pi\prod_{r=1}^5 s(X^r),\qquad
 \Pi_s=\Pi\,\prod_r s(X^r)/Z_s.
$$
Write $p$ for its common word marginal, with the same support as $q$ by the all-equal configurations. Write $d$ for the expected number of distance-two positions on one specified pair in this block under $\Pi_s$. Assume $\sum_a c_a d_a>0.01$.

For a code sequence of rate tending to $R$, use the block role channels below with any fixed positive probability of revealing an entire block in the auxiliary test. Assume the augmented output law on the code has overlap $e^{-o(n)}$ with its product reference. Use codes supported on the product of the supports of $p_a$, or any such subcodes losing $o(n)$ log size. Then
$$
 \boxed{\displaystyle\liminf Z_{\rm far}^{1/n}
 \ \ge\ L_*(R)\exp\!\left(\sum_a c_a
 \left[\log Z_{s_a}+5D(p_a\Vert q_a)\right]\right).}
$$
In particular a strict failure at the discrete benchmark requires an exponentially successful detector against **every** such eligible product model. The statement is for each prescribed sequence of partitions, with no simultaneous selection claim.

## Why the gain has this sign

The functional $Z_s$ is the five-clique sum with vertex weights $s$, divided by its value at one. [CLOSURE](CLOSURE.md) gives convexity on the positive orthant by the conditional two-vertex Hessian. Averaging translates gives $Z_s\ge1$. In fact $Z_s>1$ for nonuniform $q$. At the constant vector the Hessian is a positive multiple of the ordered pair marginal of $\Pi$. Its one-site factor is a symmetric circulant with normalized eigenvalues
$$
 1-a-b+a\cos(2\pi j/7)+b\cos(4\pi j/7),
$$
where $a,b$ are the single-pair probabilities of distances one and two under $\pi$. All eigenvalues exceed $0.055$ by the [replay](../checks/five.py). The tensor Hessian at one is therefore positive definite. The first derivative along the mean-zero displacement vanishes and convexity continues the strict gain out to the boundary.

Conversely **every** desired marginal $p$ can be matched. Restrict to its positive support and minimize $\log\mathbb E_\Pi\exp(\sum_r v(X^r))-5\langle p,v\rangle$, assigning zero exponential weight outside that support. Normalize $\max v=0$. All-equal configurations bound the log term below uniformly, and the linear term tends to infinity if any retained coordinate tends to minus infinity. A minimizer exists and stationarity gives the desired marginal. The variance of $\sum_r v(X^r)$ is strictly positive along every nonconstant direction by the same all-equal configurations. Thus $q$ is unique after normalization.

## Channel and proof

Start with the product ROLES reference on one block, before restricting any word to the code. Write $Z$ for all its frames and $P^0_r(x\mid Z)$ for its role posteriors. Multiply the frame law by
$$
 \prod_{r=1}^5 m_r(Z)/Z_s,\qquad m_r(Z)=\sum_x P^0_r(x\mid Z)s(x),
$$
and the individual conditional word laws by $s(x)/m_r(Z)$. Drop zero-mass frames. This gives exactly $\Pi_s$ after averaging. The channel is the conditional law of this frame given the corresponding role word under this new reference. Its input law is $p$. All five posterior supports at a given frame agree, even with zeros of $q$.

For the coarse observation retain the orbit of the frame under a **single simultaneous permutation of the five roles throughout the block**. Given the orbit the reference is uniform on that orbit by symmetry. Averaging it makes the coarse channel the same for all roles. Conditional on the coarse sequence the new reference permutations are independent across blocks. A change of one permutation multiplies the likelihood at any compatible input by a bounded factor, since the list of block types is finite and the supports agree. This does not assume independence of the permutations at individual sites inside a block.

Apply [the overlap argument](ROLES.md#removing-the-moment-hypothesis) on block alphabets. All estimates there use independent coordinates conditional on an input, a common bound on positive transition ratios, and bounded differences under independent permutations. These hold for the present finite list and linearly many blocks. In particular one may pass to a common subcode of relative size $e^{-o(n)}$ and then use the shared coarse law and independent posterior role words as in ROLES. With probability tending to one, all five output log likelihood ratios and the coarse log likelihood ratio are $o(n)$. For every type with positive limiting density, empirical block tuple frequencies approach $\Pi_s$ by the same shared reveal proof. Blocks of zero density affect bounded log weights by $o(n)$. The ten separations follow.

For clarity, use $M$ for the retained size and $E$ for this tuple type restriction with a sufficiently small fixed tolerance. Under the tilted product reference the probability that all words belong to the retained code and satisfy $E$ is at least
$$
 M^5\exp\left[-5n\sum_a c_a H(p_a)-o(n)\right]
$$
in the limit as the tolerance vanishes. Indeed the product of the five reference **input** masses on such tuples is $\exp[-5n\sum c_a H(p_a)+o(n)]$. Replacing each reference input by a uniform member of the code gives the frame likelihood ratios in the exact change of law in ROLES, divided by the coarse ratio. Restrict to typical ratios and types. Equivalently one can take a sufficiently slowly vanishing tolerance by diagonal selection.

Undo the tilt. The log likelihood cost per site on this type is $\sum c_a D(\Pi_{s_a}\Vert\Pi_a)+o(1)$. Convert the resulting probability under $\pi^{\otimes n}$ to the weight by multiplying by $(\sum W)^n/M$. Relative to $L_*(M^{1/n})^n$ the log gain per block is
$$
 5D(p\Vert u)-D(\Pi_s\Vert\Pi)
 =5D(p\Vert q)+\log Z_s.
$$
This proves the bound without a constant-composition assumption on the input code.

## Checking the separation hypothesis

One can leave a fraction at least $0.18$ of the sites as uniform singleton blocks. Those sites alone supply over $0.18\cdot0.056>0.01$ twos per pair. The new distributions on the other sites may have arbitrary supports.

Alternatively put $\psi(z)=\mathbb E_\pi z^{N_2}$ with $N_2$ the total number of twos on all ten edges. For $0<z<1$, comparison with the exponentially tilted reference gives
$$
 \sum_a c_a D(\Pi_{s_a}\Vert\Pi_a)
 \ge 10\log z\sum_a c_a d_a-\log\psi(z).
$$
Consequently $5\sum c_a D(p_a\Vert u_a)<0.1\log z-\log\psi(z)$ suffices for the required twos. Here the upper bound on the left uses the nonnegative gain above. At $z=0.35$ the [replay](../checks/five.py) verifies that a mean input divergence below $0.037$ per site suffices. This allows every site to be in a correlated block. [REWARD](REWARD.md) handles general block laws passing the theta band test by changing the frame distribution.
