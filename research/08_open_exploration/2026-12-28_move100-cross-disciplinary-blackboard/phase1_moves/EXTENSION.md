# B150 · A different extension survives restoration

[Matched plateau](MATCHED.md) · [Failed restoration](RESTORE.md) · [Integer certificate](../checks/extension.py) · [Application](TWO_CORES.md)

B149 used a correction constant on each fiber of the first output. We allow the correction to see the individual second-port inputs. This kills all singleton and pair contributions at the plateau while retaining the physical weight at every allowed output.

Use the notation of B148–149 with first-port signs absorbed into the boards. Write $J=\{0,\pm1\}$, $S=\{0,\pm1,\pm2\}$, $v$ for the first signed sum on a triple, and $z\in\mathbb F_7^3$ for the three individual second-port values before their incidence signs. Write $G=T\kappa^{\otimes3}$.

## The correction

Keep $D=G$ on $v\in J$. For $j=2,3$ set $p(z)=\sum_{v=j,\,z\ {\rm fixed}}G$ and let $A$ be the character matrix on $z$ for the 61 frequencies in $S^3$ with at least one zero. With $e_0$ the zero-frequency unit vector define
$$
 y=A^*(A\,\mathrm{diag}(p)A^*)^{-1}e_0(b_j-d_j),\qquad D=G(1-y(z))\quad(v=j).
$$
Use reflection for negative $j$. The matrix is invertible by the certificate, and conjugation permutes its character basis, so $y$ is real. The checker gives $.1<y<1.9$. Hence $|D|\le G$, its fiber masses are the $d_j$ of B148, and $G-D$ has exactly zero transform on each fiber at the 60 nonconstant tested frequencies.

Write $B_\xi(k)=\widehat D(\xi+(k_i h_2)_{i=1}^3)$ on a triple, for $k\in S^3$. A good shift has $\xi=(x h_1,x h_1,x h_1)$ with $x\in S$. Here $B_\xi(0)=1$ by the plateau. If one or two entries of $k$ are nonzero, the correction contributes zero and $T\prod_i V(x,k_i)$ also vanishes. For $x=0$ use a nonzero slot, for $x=\pm2$ a zero slot, and for $x=\pm1$ any slot.

## A uniform estimate at every frequency

On a connected simple cubic bipartite graph of the two pools, with $r$ triples per side and arbitrary signs, we claim
$$
 \left\|\widehat{T^r L^{\otimes r}(H_2\cdot)D^{\otimes r}}\right\|_\infty\le1+.27^r .
$$
For each left shift, give the right labels product weights $\prod_i W(k_i)$ and use the **unnormalized** cubic norm of $B_\xi$. The checker establishes these local inequalities.

* For a good shift the norm restricted to all three labels nonzero is below $.27$.
* Each other shift admits a preferred binary activity pattern. If any subset of the three activity bits is prescribed, the restricted norm is below $.95\cdot .72^j$ for $j$ prescribed disagreements. The same pattern works for all restrictions. It suffices to check prescriptions containing disagreements only, by monotonicity. Sign reversals preserve every restricted norm.

Expand the transform in the right labels as in B149. For a product of left absolute factors, summation under product weights is bounded by the product of their cubic norms. Indeed eliminate a right variable by Hölder on its three incident factors and repeat, also for restricted alphabets.

By the exact zeros, each connected component of good left vertices joined through shared right neighbors forces a single activity bit on its right neighborhood. Fix those bits before applying Hölder. If all vertices are good the two terms give the claim. Otherwise let $d>0$ count defective left vertices. Each good component with $t$ left vertices and $n$ right neighbors has $b=3(n-t)$ boundary edges to defective vertices. Thus $b\ge3$ by connectivity, and $b=6$ if $t=1$ by simplicity. With $q$ boundary preferences for activity, summing its two states costs at most
$$
 .72^q+.27^t .72^{b-q}\le 1+.27^t .72^b\le e^{.01 b}.
$$
The first inequality follows by convexity in $q$ and comparison of endpoints. For the second use $.27(.72)^6<.06$ and $.27^2(.72)^3<.03$. Since $\sum b\le3d$, the product including defect costs is at most $(.95 e^{.03})^d<1$. This proves the uniform estimate.

## Arithmetic audit

Run `python3 -B -W error checks/extension.py` in the campaign directory with the project CPU settings. It reuses the B147–149 interval checks. NumPy inversion only proposes a witness and coefficients. The acceptance tests use integers. Here are bounds for the fixed-point truncations in units of $1/N$, $N=10^{22}$.

* The input intervals give errors below two units. Integer square roots give sine errors below 12 since nonzero sine magnitudes exceed .4. Board triple entries have error below 30 by expanding the four factors ($T<4$ and board probabilities at most one). Each Gram entry sums over at most $7^5$ physical atoms with two character factors. Including floors, its complex error in the sum of absolute real and imaginary parts is below $10^8/N=10^{-14}$, using character component errors below $12/N$, absolute components at most $1+2/N$, and triangle inequality. The right-hand side error is below $4/N$.
* The proposed left inverse has maximum absolute row sum below 40. Its checked residual below .01 increases by at most $40\cdot61\cdot10^{-14}$ for the true Gram matrix, so the true inverse norm is below 41. The proposed solution has maximum component norm below 4 and residual below $10^{-12}$ before correcting for Gram errors. Thus its error is below $41(10^{-12}+244\cdot10^{-14}+4/N)<2\cdot10^{-10}$ per entry. Multiplication by the 61 characters gives error below $2\cdot10^{-8}$ per $y$, covered by the slack in the printed ranges.
* The input error for the six-axis transform in total absolute mass is below $2\cdot10^{-8}T+7^6\cdot100/N$. Each axis has seven summands per entry. With exact intermediate entries of modulus at most $T$, the maximum new error is at most $7(1+20/N)$ times the preceding maximum plus $600/N$. Apply the total mass bound for the initial error separately by the triangle inequality for the exact transform. The resulting error is below $10^{-6}$. The true transform is real by reflection.
* Round absolute entries and weights upward at scale $10^4$, then cube the entries and sum one axis at a time rounding upward after division. The nonnegative integer steps stay below $7\cdot10001\cdot10^{14}+10000<2^{63}$. Both port forms together are a basis, so the $343^2$ shifts exhaust all possibilities. The five good shifts use the exact zeros proved above, separately from the rounded tests.
