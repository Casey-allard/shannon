# Rigidity of the joint letter table under a common observer

The [physical theta face](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/README.md) governs individual site probabilities at the exact relaxation optimum. Here the table counts **two actual endpoints at matching coordinate positions**, under the [TILT](TILT.md) mass. We allow subexponential losses in total mass. The [signed disk](SIGNED.md) concerns the difference alone. We now keep the absolute letters as well.

Use $P,Q,u,q,w,\mu$ as in TILT. In a prescribed $k$-set of coordinates write $\nu_{ij}$ for the fraction of positions where the ordered letters are $(i,j)$. The indices are residues modulo seven. Put $\omega=\exp(6\pi\mathrm i/7)$.

**Theorem.** Outside exponentially small absolute mass in $k$, the empirical table is within any fixed positive tolerance of the following family of probability tables
$$
 \boxed{\displaystyle
 \nu_{ij}=\frac{Q_{ij}}{7w}\left(1+\Re(\alpha\omega^{j-i}+\beta\omega^{j+i})\right),
 \qquad |\alpha|,|\beta|\le\frac{1}{2q^2}.}
$$
The two parameters are complex. Nonnegativity of every entry is also required. We prove necessity only. In particular both marginals are uniform in the limiting family. This conclusion can be added to the simultaneous block tests of TILT without reducing the partner count there. Constants in the exponential estimate may depend on the tolerance.

## Step 1. Uniform marginals with exponential errors

Let $E$ be the orthogonal projection onto frequencies $\pm3$, i.e. $\ker P=\ker Q$, and $V$ their span together with the constants. For any real diagonal prescription $d_i$ of mean zero there exists a real symmetric matrix $B$ supported on the diagonal and adjacent entries, with that diagonal and zero compression to $V$.

Indeed put $B_{i,i+1}=B_{i+1,i}=b_i$ and $\zeta=\exp(2\pi\mathrm i/7)$. In modes $r,s\in\{0,3,-3\}$ the matrix element is
$$
 \widehat d(r-s)+(\zeta^s+\zeta^{-r})\widehat b(r-s)
$$
for the normalized negative-exponent Fourier transform. At zero use $\widehat b(0)=0$. At difference $3$ the two equations have the same nonzero coefficient $1+\zeta^{-3}$, and at difference $6$ the sole coefficient is $2\zeta^{-3}$. Use conjugacy for the opposite differences and zero for the unused modes.

Since $P-Q$ is positive definite on $V^\perp$ and zero on $V$, the Schur complement gives
$$
 Q\preceq P+z B+C z^2 I
$$
for all sufficiently small real $z$ and some constant $C$. Indeed the off-diagonal block is $O(z)$ while the lower block on $V^\perp$ stays bounded below. On any code the tensor of the right hand side on the selected axes and $P$ elsewhere restricts to a diagonal. Hence on words with $k^{-1}\sum d_{x_s}\ge\epsilon$, where the sum runs over the selected positions, the quadratic form of the $Q$ tensor is at most $\exp(k(z\epsilon+Cz^2))$ times the squared norm for small negative $z$. Cauchy–Schwarz in the PSD form bounds the mass with just one endpoint in that set by the square root of this estimate for unit $f$. Use both signs and centered single-letter indicators. This proves the marginal assertion, including for arbitrary code weights.

## Step 2. A two-sided test without symmetry of the perturbation

Let $\mathcal S$ be the support of $Q$ and let $K$ be any real matrix supported there with zero row and column sums and $\|E K E\|<2q$ in operator norm. Write $m=(2-1/q)/w$. We claim that except for exponentially small mass,
$$
 \sum_{(i,j)\in\mathcal S}\nu_{ij} K_{ij}/Q_{ij}
 \le 2/w-m+\epsilon .
$$

For small $z>0$ use $L=Q-zA$, $R=P-zA$ as in TILT and set
$$
 B_z=L+\sqrt z\,(R-L).
$$
First, for the product of $B_z$ on the selected sites and $Q$ elsewhere, its quadratic form at $f$ is at most $\exp(-(m-o(1))zk)$ in the following uniform sense. Any fixed positive loss in $m$ is allowed for all sufficiently small $z$. To verify, the eigenvalue ratios of $R$ to $L$ lie in $[1,1+K_0]$ for a fixed constant by TILT. Thus $B_z\preceq L^{1-\lambda}R^\lambda$ for $\lambda=(1+K_0)\sqrt z<1$, using $\log(1+\sqrt z\, r)\le\sqrt z\,r\le\lambda\log(1+r)$ for $0\le r\le K_0$. Hölder on the common Fourier basis gives the bound from the TILT estimate on $L$ and the code bound one on $R$.

Second, for all sufficiently small $z$,
$$
 \left\|B_z^{-1/2}(Q+zK)B_z^{-1/2}\right\|\le\frac{w}{w-2z}.
$$
The constants are a separate block with this value, by the two zero-sum conditions. On $\operatorname{ran}E$ the diagonal block is $E K E/(2q)$ since $B_z=2qz I$ there. Its norm is bounded away from one. On $V^\perp$ the diagonal block has norm at most $1-c_0\sqrt z$ for some $c_0>0$ by the positive gap of $P-Q$ there, with perturbation $O(z)$. The two cross blocks have norm $O(\sqrt z)$. For clarity, the operator on the two nonconstant blocks is bounded in norm by the symmetric two-by-two matrix of these bounds, taking the larger cross bound for both entries. Subtracting this matrix from identity leaves positive diagonal entries with product of order $\sqrt z$ and squared off-diagonal of order $z$. Thus the nonconstant part is contractive.

Tensoring the normalized operators and using the first estimate bounds the form of $Q+zK$ on the selected sites by $\exp((2/w-m+o(1))zk)$ with $Q$ elsewhere. All entries on $\mathcal S$ stay positive. The multiplier for a given pair has log $zk\sum\nu_{ij}K_{ij}/Q_{ij}+O_K(kz^2)$, proving the claim. The small extra positive term in $B_z$ is important here, since $K$ need not commute with $Q$.

## Step 3. Recovering the table

Consider a probability table satisfying the limiting tests and the uniform marginal equations. Put $Z_{ij}=\nu_{ij}/Q_{ij}$ on $\mathcal S$. On the space of supported zero-sum tests in Step 2 the functional $K\mapsto\langle Z,K\rangle$ vanishes if $E K E=0$, by arbitrary rescaling. Its norm as a functional of $E K E$ is at most
$$
 (2/w-m)/(2q)=1/(2q^2 w).
$$
By finite-dimensional norm-preserving extension and operator/nuclear norm duality, it is represented by $N=E N E$ with nuclear norm at most this number. Thus on $\mathcal S$, $Z_{ij}=N_{ij}+a_i+b_j$ by the annihilator of the row and column constraints. Here all norms and pairings are over the reals.

The term $Q_{ij}N_{ij}$ has zero row and column sums because $QE=0$. Uniform marginals imply $a_i+b_j=1/(7w)$ on $\mathcal S$. Indeed subtract that constant and take the inner product of the zero-marginal residual with the remaining sum of row and column potentials. The sum of their squares weighted by $Q$ must vanish. Finally a real operator on the two modes has entries
$$
 N_{ij}=\frac{1}{7w}\Re(\alpha\omega^{j-i}+\beta\omega^{j+i}).
$$
In the complex Fourier basis its two singular values are $(|\alpha|+|\beta|)/(2w)$ and $\big||\alpha|-|\beta|\big|/(2w)$, giving the asserted bounds.

For any fixed tolerance, the compact set of supported probability tables outside the tolerance neighborhood is covered by strict violations of individual limiting tests or marginals. A finite subcover with positive margins suffices, so the absolute mass bound is exponential. No exchange of an infinite union and a tail estimate is needed.

The same absolute-mass conclusion holds for $f_x g_y Q^{\otimes n}(x,y)$ with nonnegative unit vectors supported on two possibly different codes. Apply Step 1 to the two vectors separately and in Step 2 bound the bilinear form by the normalized operator norm times the two transformed vector norms. A lower bound on cross mass would be needed to infer partner counts across those codes.

These are constraints on realized pairs in the heptagon model. They do not exclude the unmodulated table $\alpha=\beta=0$ or supply a capacity gap.
