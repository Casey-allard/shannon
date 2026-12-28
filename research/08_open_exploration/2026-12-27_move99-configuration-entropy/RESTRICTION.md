# Random restriction after the diagonal is removed

This is the analytic input to [the simultaneous replacement example](SHADOW.md). The point is the scale. A random fraction $p=s/w^n$ of the grid is far too sparse to ignore the unit diagonal by an ordinary positive-semidefinite estimate, even for $s=1$. We remove it first. Use the notation $P,Q,T,w,u,a$ of [TILT](TILT.md), with $s\le1$ positive and $\log(1/s)=o(n)$.

## A restriction estimate

Write $D$ for a diagonal selector with independent Bernoulli entries of mean $p$. For a fixed real symmetric zero-diagonal matrix $A$ of order $N\ge2$, let $L$ be the maximum Euclidean row norm, $b$ the maximum absolute entry, and $h=\log(2N)$. Then with a universal implicit constant,
$$
 \mathbb E\|DAD\|\lesssim p\|A\|+\sqrt{ph}\,L+h b .
$$

Here are details to specify the random matrix input. For any fixed rectangular matrix $B$ with both dimensions at most $N$, row norms at most $r$, apply [Tropp, Theorem 1.4](https://arxiv.org/pdf/1004.4389) to the centered row sum $B^*(D-pI)B$. Each summand has norm at most $r^2$ and the variance norm is at most $p r^2\|B\|^2$, since the square of a row outer product is that product times the squared row norm. With failure probability at most $N e^{-t}$,
$$
 \|DB\|\le \sqrt p\,\|B\|+2r\sqrt t.
$$
Indeed square the right side and compare with the Bernstein upper tail $\sqrt{2p r^2\|B\|^2 t}+2r^2t/3$ above the mean matrix norm. Integration from $t=\log(2N)$ gives the corresponding expectation bound with an absolute constant on $r\sqrt h$. Applying the same estimate one column at a time and integrating the union bound from $2h$ gives expected largest selected column norm at most $\sqrt p$ times the largest original column norm plus $O(\sqrt h)$ times the maximum absolute entry.

Randomly split the indices into two parts by independent fair coins. The off-block matrix retaining only edges across the split has expectation $DAD/2$ conditional on $D$, since the diagonal vanishes. Its norm equals the norm of its rectangular upper block. For a fixed split the restrictions on the two sides of that block are independent. Select rows, then columns, using the transposed estimate conditionally for the second selection. Taking expectations and inserting the largest selected column bound gives the display by convexity. This argument also works for a fixed rectangular block with independent selectors on opposite sides.

## The sparse grid

Take $N=7^n$. Index all matrices on the full grid. For an erasure set $J$ of size $k$, let $P_J(x,y)=P^{\otimes(n-k)}(x_{J^c},y_{J^c})$, with **ones** on erased axes. Define $Q_J$ likewise. Use Hamming distance $d$ on complete words. There exist constants $\delta,\kappa,c>0$ and a set $X$ of size $(1+O(e^{-cn}))s T^n$ with minimum distance at least $\delta n$ such that simultaneously for every $k\le\kappa n$ and every $J$ of that size, on $X$,
$$
 Q_J\preceq P_J-I+e^{-cn}I. \tag{1}
$$
We may require the error after multiplication by $w^k$ still to be exponentially small. Also for every $x\in X$,
$$
 \sum_{\substack{y\in X,\ y\ne x\\y_J=x_J}} P_J(x,y)
 \le s/w^k+e^{-cn} . \tag{2}
$$
Again the error survives multiplication by $w^k$. For $J=\varnothing$ the average row in (2) is $s+O(e^{-cn})$.

**Proof.** First sample the full grid by $D$. Choose small fixed $\rho,\delta>0$ so the numbers of words of weight at most $\rho n,\delta n$ are at most $e^{b_\rho n},e^{b_\delta n}$ with $b_\rho<\log T$, $b_\delta<\log w$. This follows from the binomial estimate with exponent $H_2(t)+t\log6$ in nats. Take $k/n$ sufficiently small throughout.

Split $P_J-Q_J$ into low and high Fourier parts at weight $\rho n$. Both are PSD. Each entry of the low part has absolute value at most
$$
 7^k w^{n-k} e^{b_\rho n}/7^n
$$
by the flat Fourier basis. Write $A$ for the high part with all entries at $d(x,y)<\delta n$ set to zero. We check the three terms in the restriction estimate.

* The uncut high part has norm at most $7^k w^{n-k}\beta^{\rho n}$ with $\beta=\max_{j\ne0}\lambda_j(P)/w<1$. All removed entries are bounded by a constant from the low-part estimate and the original entries. Thus $p\|A\|\le T^k\beta^{\rho n}+O(p e^{b_\delta n})$.
* The squared row norm is bounded by $7^k(1+2u^2)^{n-k}$. Indeed projection to high modes can only decrease row norms and the full Fourier eigenvalues of the difference are between zero and those of $P_J$. The cutoff only deletes entries. Thus $p L^2\le T^k a^{n-k}$ with $a=(1+2u^2)/w<1$.
* Each surviving entry is bounded in absolute value by $u^{\delta n-k}+a^{n-k}$ plus the low-part bound.

All three terms decay exponentially with rates bounded away from zero as $k/n\to0$. Markov's inequality and a union bound over $\sum_{k\le\kappa n}\binom nk$ choices preserve an exponential estimate by decreasing $\kappa$, since $H_2(\kappa)\to0$. Delete all sampled words in close pairs. The expected fraction relative to $sT^n$ deleted is at most $p e^{b_\delta n}$, exponentially small. Markov and binomial concentration give the size claimed. On this principal submatrix the cut only removed the high diagonal, which equals $1-a^{n-k}$ minus the low diagonal, hence is $1-O(e^{-\Omega(n)})$. Restoring it and the PSD low part proves (1).

For (2) sum only over distances at least $\delta n$ before pruning. The mean lies between $s/w^k-p e^{b_\delta n}$ and $s/w^k$. Each summand is bounded by $u^{\delta n}$, and the sum of variances by that bound times the mean. Scalar Bernstein gives exponentially small absolute error with doubly exponentially small failure probability uniformly over the grid and the indicated sets. Deletion only decreases the sum. At $k=0$ symmetry and the same uniform upper bound on deleted rows show the average change is exponentially small. Shrinking $\kappa$ once more absorbs $w^k$.

## The smoothed rows

Before deletion the $Q_\varnothing$ row sum into the sample is $s+O(e^{-\Omega(n)})$ uniformly at **every ambient word**, by the same scalar argument with maximum entry $a^n$. For each fixed $k$ we can also prescribe letters $y_J=b$ and use $Q_J$ in the sum. Its mean is $s/w^k$ and the maximum entry is $a^{n-k}$. Even for $k\le\kappa n$ this gives exponentially small absolute error uniformly.

After deletion the full row upper bounds continue to hold. For the prescribed-letter sums averaged over starting labels $x\in X$ the loss is exponentially small, uniformly in $J,b$. Each discarded endpoint costs at most its pre-deletion $Q_J$ row sum, at most $7^k(s/w^k+e^{-\Omega(n)})$. Decrease $\kappa$ if needed. Consequently for uniform unit weights on $X$, the original $Q_\varnothing$ Rayleigh quotient is $s+O(e^{-\Omega(n)})$, and the conditional rows with any fixed number of letters prescribed approach their uniform reference values in mean square after division by $s$. This uses boundedness of the normalized sums for fixed $k$ and $\log(1/s)=o(n)$.
