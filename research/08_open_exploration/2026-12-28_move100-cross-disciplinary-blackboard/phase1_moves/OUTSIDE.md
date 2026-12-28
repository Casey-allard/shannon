# Localized partners move on both sides of a random cut

[SHIFT](SHIFT.md) forced twos in a given block and ones somewhere. On a product cut those ones can all lie inside. [RANDOM_CUT](RANDOM_CUT.md) permits a different conclusion by conditioning on a random set of exterior incident edges. In contrast to the contact count on a single edge, we also get an exterior distance between independent partners of the same word.

## Result

Take $v\in(0,0.4]$, possibly tending to zero. Choose disjoint uniform sets $J,D$ of sizes $k,l$ independently of a uniform codeword $X$ (uniform among all disjoint pairs). Put
$$
 s= v\frac{k}{n-l}\min(l,n-l).
$$
Suppose $s\to\infty$, $\Delta=n\log T-\log|C|=o(s)$. Let $W$ be the [SHIFT](SHIFT.md) matrix on the code, using $K_v=P((1-2v)I+vA)$ inside $J$, $P$ outside. Draw partners independently from the row $W(X,\cdot)/r_X$, $r_x=\sum_y W(x,y)$.

For some absolute $c>0$, with failure probability $e^{-\Omega(s)}$, among $X$ and $\lfloor e^{cs}\rfloor$ partners **every two words differ at at least $cs$ sites of $D$**. For a partner versus $X$ all these differences are ones. All twos from $X$ lie in $J$ and no three occurs. Two partners may differ by one or two outside $J$.

For $D=J^c$ the scale is $v\min(k,n-k)$. For $v=0.4$, $k\le0.8n$ and $\Delta=o(k)$ this gives linearly many **exterior** ones in $k$, even for $k=o(n)$. Simultaneously, by SHIFT, every partner has at least $0.079k$ twos inside $J$, and every pair of partners has at least $0.051k$ twos and $0.063k$ threes there, decreasing $c$ if necessary. The conclusion holds on most cuts, not on a cut chosen adversarially. It does not bound the number of ones inside $J$.

## A spectral estimate for a small code

For a separated $F$ in length $d$ put $\mu=|F|/T^d$. We claim
$$
 \frac{\mathbf1_F^\top K_v^{\otimes d}\mathbf1_F}{|F|}
 \ \le\ \mu^{2v/49}. \tag{1}
$$
In fact this is an operator norm bound on the restriction. Write $w=1+2u=7/T$, $P=I+uA$, $\lambda_j=(1+2u\cos(2\pi j/7))/w$ and $N_j=1-2v(1-\cos(2\pi j/7))$. The support of $P$ in frequency is $0,\pm1,\pm2$. On the two nonconstant absolute modes there,
$$
 0\le N_j^{1/(2v)}\le e^{-(1-\cos(2\pi j/7))}<0.88\lambda_j .
$$
The [finite check](../checks/cuts.py) uses rational enclosures. No power of a negative multiplier on the nullspace is required.

Take a nonnegative Euclidean unit vector $a$ supported on $F$. In the unitary Fourier expansion, $w^d\prod_i\lambda_{\xi_i}|\widehat a(\xi)|^2$ sums to one since $P^{\otimes d}$ restricts to identity. Jensen bounds $a^\top K_v^{\otimes d}a$ by the $2v$ power of the expectation of $\prod_i N_{\xi_i}^{1/(2v)}$ for these weights. Put $f=\sqrt{T^d} P^{\otimes d}a$ and use normalized counting measure on the ambient alphabet. The expectation is at most
$$
 \|L_{\sqrt{0.88}}^{\otimes d}f\|_2^2,\qquad L_\rho=\rho I+(1-\rho)\mathrm{Avg},
$$
by the multiplier comparison and Parseval. Also $\|f\|_1=\|a\|_{\ell^1}/\sqrt{T^d}\le\sqrt\mu$ and $\|f\|_2\le1$ by $P^2\preceq wP$.

For $p=1.96$, $\|L_{\sqrt{0.88}}g\|_2\le\|g\|_p$. By positivity take nonnegative $g$ of mean one, so $g\le7$. Taylor at one and convexity of the $2/p$ power give
$$
 (\mathbb E g^p)^{2/p}\ge 1+(p-1)7^{p-2}\operatorname{Var}(g)
 \ge1+0.88\operatorname{Var}(g).
$$
Tensorize by Minkowski's mixed-norm inequality, moving the inner $p$ norm outside the $2$ norm at each step since $p\le2$. Interpolation between $1$ and $2$ yields $\|f\|_p^2\le\mu^{2/p-1}=\mu^{1/49}$. This proves (1). Absolute values suffice for signed vectors since $K_v$ has nonnegative entries.

## Edge observations and the random part of the cut

Write $q=1/(2u)=\cos(\pi/7)$, and $H_D(x,y)=q^{d_H(x_D,y_D)}$. This matrix is PSD since its one-letter factor is $(1-q)I+q\mathbf1\mathbf1^\top$ and outside $D$ the factor is all ones. Multiplying $W$ entrywise by $H_D$ replaces $P$ on $D$ by $I+A/2$. This last matrix is the probability that a uniform incident edge of the first letter also contains the second.

For given $D$ let $F$ be the random set of completions on the $d=n-l$ unreported sites given the random incident edges on $D$ as in RANDOM_CUT. Averaging the row sum over uniform $X$ and its incident edges, the normalized pairing $\operatorname{tr}(WH_D)/|C|$ equals the mean over the reports of
$$
 \mathbf1_F^\top (K_{v,J}\otimes P_{D^c\setminus J})\mathbf1_F/|F|,
$$
where the displayed factors denote products on the indicated sites. This identity uses the uniform conditional input on each fiber.

Average now over $J\subset D^c$ of size $k$. The mean matrix is dominated in PSD order by $K_{vk/d}^{\otimes d}$. Indeed on each nonzero Fourier mode of $P^{\otimes d}$ write $a_i=2v(1-\cos(2\pi\xi_i/7))\in[0,1]$. The desired ratio is $\mathbb E_J\prod_{i\in J}(1-a_i)\le\prod_i(1-(k/d)a_i)$. To see it, independently mark each site with probability $a_i$. Given $h$ marks the probability of no hit by $J$ is $\binom{d-k}h/\binom dh\le(1-k/d)^h$. Average over the marks. Both sides vanish on the nullspace after restoring the common factor.

Apply (1) and the exponential tail in RANDOM_CUT. On the exceptional fibers the quadratic form per word is at most one. Hence
$$
 \mathbb E_{J,D}\operatorname{tr}(WH_D)/|C|\le e^{-\Omega(s)}. \tag{2}
$$

## From the operator to actual branches

Since $0\preceq W\preceq I$, also $W^2\preceq W$. Pair with the **same PSD** $H_D$. This step compares traces and makes no entrywise inference from Loewner order. The mean unnormalized sum for two independent partners is therefore covered by (2) as well.

For either one or two partners restrict first to $r_X\ge e^{-\eta s}$. The normalization costs at most $e^{2\eta s}$. An event with distance below $\tau s$ costs at most $q^{-\tau s}$ when removing the test. The discarded starts have probability at most $e^{\Delta-\eta s}$ by [the reciprocal bound](SHIFT.md#lifting-a-row-by-a-translation). Choose $\eta,\tau>0$ small compared with the exponent in (2), then use the union bound over the sampled branches and their pairs. This proves the result.

In particular the exterior of a fresh partner avoids any list of $e^{c's}$ predicted strings on $D$, even if the list uses the start, cut, and already drawn partners, for sufficiently small $c'>0$. This holds with exponentially small probability of hitting Hamming balls of a sufficiently small radius proportional to $s$. Indeed the squared probability for a single ball given the start is bounded by the conditional probability that two fresh partners are within twice the radius. Use Cauchy–Schwarz and then sum the list. This implication is about exterior words, not just the sets of changed coordinates.

## Cost of sharing an observation

Draw the original noisy role observation of $X_D$ independently of a partner conditional on $X,J,D$. On each differing site the observed triple excludes the partner with probability at least $0.001$ by full support of all nine templates. By (2) and the row transfer, the chance that the partner fits all windows is exponentially small in $s$. The same holds for fitting with fewer than a sufficiently small constant times $s$ misses by a binomial tail. Therefore a coupling preserving both conditional marginals and forcing compatibility with nonvanishing probability must spend $\Omega(s)$ conditional mutual information by the binary divergence inequality. This obstructs a cheap common-window coupling even on a typical cut. The weaker possibility of sharing a predictive statistic remains open.
