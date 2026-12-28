# The sampled family even has pointwise Perron control

[SHADOW](SHADOW.md) used uniform test weights. The exact Perron vector of the sampled compression is exponentially close to uniform in **relative** error at every point, and its extended score is as flat on the entire ambient grid. This is eigenvector optimality on a specified set. The set is inadmissible for the optimization over codes.

## Strengthen the deletion estimate

Use the events and constants of [RESTRICTION](RESTRICTION.md). Consider any ambient word $x$ and coefficients $K_y=Q_J(x,y)\mathbf1_{\{y_J=b\}}$. Also allow $P_J$ in place of $Q_J$ with the additional cutoff $d(x,y)\ge\delta n$. Each coefficient is at most $e^{-\alpha n}$ for some $\alpha>0$ uniformly for $k\le\kappa n$, after decreasing $\kappa$. The pre-deletion sums have mean $s/w^k$ up to an exponentially small error. For the truncated rows use the same count of removed positions as in (2) and the bound $u^{\delta n-k}$ in Bernstein. The sums concentrate to exponentially small absolute error with doubly exponentially small failure probability.

Let $Z$ be the loss from deletion. Split the grid independently into left and right by fair coins. Let $Z_L$ count the sum over sampled left endpoints with a distinct close sampled right witness. Conditional on the sample, each deleted endpoint is counted with probability at least $1/4$ by fixing one witness. Since $0\le Z_L\le Z$, this gives $\Pr(Z>t)\le7\Pr(Z_L>t/8)$.

Condition instead on the split and sampled right side. Eligible positions on the left are fixed and their indicators are independent Bernoulli variables. The conditional mean is at most
$$
 p\sum_{0<\mathrm{wt}(h)<\delta n}\ \sum_{z\ \mathrm{sampled\ right}} K_{z-h}.
$$
Each inner sum is bounded by two with doubly exponentially high probability simultaneously. Indeed it is dominated under coupling by a full pre-deletion row with start $x+h$ and prescription $b+h_J$, and goodness of the right sums is measurable using the split and right sample alone. Thus the conditional mean is $O(p e^{b_\delta n})$. By the maximum coefficient bound, scalar Bernstein gives doubly exponentially small failure probability for $Z_L>e^{-cn}/8$ for sufficiently small $c>0$. A union bound applies over every ambient start and prescription. Shrink $\kappa$ for relative estimates. In particular after deletion
$$
 \sum_{y\in X,\ y_J=b} Q_J(x,y)
 =\frac{s}{w^k}(1+O(e^{-cn}))
$$
uniformly with a possibly smaller positive $c$. The same holds for the truncated $P_J$.

## A spectral gap in the sampled compression

Let $W=Q^{\otimes n}[X,X]$. We can require that its second eigenvalue be at most $(\beta^2+o(1))s$ with $\beta<1$ from RESTRICTION. Split the full $Q$ tensor at weight $\rho n$. The high part has norm at most $w^n\beta^{2\rho n}$, squared row norms at most $(1+2u^2)^n$, and maximum absolute entry at most $a^n$ by PSD and its diagonal. Zeroing its diagonal increases its norm by at most $a^n$. The restriction estimate in RESTRICTION, Markov and restoring the diagonal therefore give norm $e^{-\Omega(n)}$ on the sample, persisting after deletion.

Let $V$ consist of the full-grid orthonormal Fourier columns of weight at most $\rho n$, of count $m\le e^{b_\rho n}$. For the pre-deletion selector $D$,
$$
 \|V^*DV-pI\|\le p e^{-\Omega(n)}
$$
with high probability. Apply the Bernstein estimate of RESTRICTION to both signs, with summand bound $m/7^n$ and variance at most $pm/7^n$. Here $p7^n/m$ grows exponentially. Deletion preserves the upper bound on $V^*DV$. Thus the nonconstant low part of the compression has norm at most $(1+e^{-\Omega(n)})p w^n\beta^2$. The constant part has rank one. The min-max principle proves the claim.

## From a spectral gap to relative precision

The row estimates at $k=0$ give $\lambda=\|W\|=s(1+O(e^{-\Omega(n)}))$. Put $A=W/\lambda$ and $e=|X|^{-1/2}\mathbf1$. For a unit nonnegative Perron vector $f$, the gap and the Rayleigh quotient give $\langle e,f\rangle=1-O(e^{-\Omega(n)})$. For $m=\lceil Cn\rceil$ with $C$ sufficiently large, the spectral theorem gives
$$
 \|A^m e-\langle e,f\rangle f\|_\infty
 \le \|A^m e-\langle e,f\rangle f\|_2
 \le r^m
$$
for any fixed $\beta^2<r<1$ eventually. Choose $C$ so $r^m\sqrt{|X|}$ decays exponentially. The row bounds and nonnegativity sandwich $A^m e$ between $(1\pm e^{-\Omega(n)})^m e$. Thus $f_x=(1+O(e^{-\Omega(n)}))/\sqrt{|X|}$ uniformly. Applying the ambient row estimate shows the same for $g=Q^{\otimes n} f/\lambda$ everywhere, with $f$ extended by zero.

Consequently [SHADOW](SHADOW.md) still holds with normalization $\lambda$, mass $f^2$, and pointwise conditional estimates. At $s=1$ even $\sum_{x\in D}g_x^2\le 1+e^{-\Omega(n)}$ for every genuine code $D$, by $|D|\le T^n$. This last assertion is global. It does not establish the neighborhood replacement inequality for arbitrary external codes.
