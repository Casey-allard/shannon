# A necessary spectrum for the actual report process

The proposed selector implication fails from distribution tests alone by [B84](G24-REVIEW.md). Here is a target that does not stipulate any circuit for the flags. It uses the same sets as [PRODUCT_FLAGS](PRODUCT_FLAGS.md) and assumes $g_+=o(m)$ throughout.

At fixed sampled sets let $U'$ be fresh outside reports at the same word, independent of $U,V$ given $X$. Use $L^2$ spaces of the actual laws. Define
$$
 Tf=\mathbb E[f(U')\mid U,V],\quad Lf=f(U),\quad
 A_V f=\mathbb E[f(U)\mid V],\quad A_Z f=\mathbb E[f(U)\mid Z].
$$
Here $L$ maps into the pair space of $(U,V)$ and $Z$ is a fresh symmetric noisy copy of the silence string as in [SMOOTHING](SMOOTHING.md), with any one admissible fixed crossover. The usual posterior resampling operator is $K=L^*T$, a positive semidefinite contraction since it factors through conditional expectation given the word and its adjoint.

With uniform class $c$ set
$$
 \lambda=\frac{\mathrm{Var}(\pi_c)}{\rho(1-\rho)}
 =0.45394570896\ldots,\qquad
 f_i=\frac{F_i-\rho}{\sqrt{\rho(1-\rho)}}.
$$
The one-step prediction $Tf_i$ must be close in mean square to $\lambda Lf_i$ even when retaining the true marks. The same holds simultaneously for products of any fixed number of distinct flags with the corresponding power of $\lambda$.

## Multiplicity and information

Fix $d\ge1$, $N_d={k\choose d}$, and write $f_D=\prod_{i\in D} f_i$ for $|D|=d$. Then
$$
 M_d=(T-\lambda^d L)^*(T-\lambda^d L)+A_V^*A_V+A_Z^*A_Z
$$
satisfies
$$
 \mathbb E\sum_{|D|=d}\langle f_D,M_d f_D\rangle=o(N_d).
$$
For each fixed $\epsilon>0$ the spectral subspace of $M_d$ in $[0,\epsilon]$ has dimension at least $(1-o(1))N_d$ in probability over sampled sets. On this entire subspace the three residual norms are each at most $\sqrt\epsilon$ times the input norm. The usual operator $K$ then has at least this many eigenvalues within $2\sqrt\epsilon$ of $\lambda^d$, by projection onto that spectral interval. The conclusion for $M_d$ retains the additional tests.

**Proof.** For any product reference law the mean marginal divergence on a uniform $d$-set is at most $d/k$ times the joint divergence. Expand marginals in index order and condition on the entire past in the joint expansion. Apply this conditionally to the two corrected laws of [THINNING](THINNING.md). A uniform fixed-size set meets a correction with probability $o(1)$. Thus, in averaged squared norm by boundedness at fixed $d$ and Pinsker, conditional prediction at $X$ replaces each factor by $(\pi_{C_i}-\rho)/\sqrt{\rho(1-\rho)}$ and multiplies. Conditional prediction again at $(U,V)$ replaces each $\pi_{C_i}-\rho$ by $\lambda(F_i-\rho)$ and multiplies. The scalar formula follows from Bayes' rule on the reference pair. Jensen controls the transported first error.

Also $\mathbb E D(P_{F\mid V}\Vert{\rm Bern}(\rho)^{\otimes k})=o(k)$ by the marginal divergence and hidden information, and likewise for $Z$. The same subset argument gives both vanishing conditional averages of products. This proves the quadratic estimate.

For the rank claim, couple $F$ to independent Bernoulli flags of parameter $\rho$ in index order, maximally coupling the actual next conditional law with the fixed parameter. The expected mismatch count is $o(k)$ by Pinsker and the divergence chain rule. On the enlarged probability space the corresponding normalized reference products are orthonormal. Their total squared distance from the actual products is $o(N_d)$ in expectation by the union bound on a uniform $d$-set. Project the actual products onto the indicated spectral subspace. Their total squared residual is at most the quadratic estimate divided by $\epsilon$. Thus the reference products have total squared distance $o(N_d)$ in expectation from this same subspace. Bessel bounds the sum of squared projected norms by its dimension, proving the claim. Simply estimating each off-diagonal Gram entry by $o(1)$ would not suffice.

## Proposed contradiction test

The missing implication is geometric. For a fixed positive tolerance, can the small-loss projection support $k$ nearly independent Boolean observables with these residuals? A sufficient estimate for $d=1$ is
$$
 \sum_i\langle f_i,M_1 f_i\rangle + C g_+\ \ge\ c k
$$
for some fixed $c,C>0$ on the tested families, in expectation. A proof must use the true word geometry or equivalent slack. [B84](G24-REVIEW.md) passes the spectral conclusions as well, since its conditional laws and marks suffice for the proof. Mere dimension can also count many functions of very few random bits. Retain the product entropy and Boolean range.

A concrete comparison to investigate is
$$
 \|(T-\lambda L)f\|^2
 =\|(K-\lambda I)f\|^2+\mathbb E\,\mathrm{Var}(Tf\mid U).
$$
The second term measures what the true marks add about resampling when the original reports are already known. Test whether a large collection of Boolean approximate eigenfunctions with small second term forces a deficit in [conditional letter frequencies](JOINT_TILT.md) after revealing a low-cost statistic. This is an open question. No bound on unrestricted capacity follows from the necessary spectrum.
