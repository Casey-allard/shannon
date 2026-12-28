# Conditional uncertainty on any common block

[M99.21](TRANSPORT.md) uses exterior theta, which can hide a large loss on small blocks. Here masks can move on **all** coordinates. Condition on the label and the actual exterior mask and use the exterior **independence number**. B53 excludes cheaply deleting all mixed contacts. Instead bound the mass of conflicts landing in small Hamming balls after movement. Independent review supplied the interpolation and finite-error refinements.

## Statement

Use base-two logs. Write $A_n=\alpha(C_7^{\boxtimes n})$, $\Theta=\Theta(C_7)$ and $a=\log_2(7/(2\Theta))<0.103$. Draw a uniform label $X$ on $\ell$ independent words, any conditional binary mask $M$, and let $\mu$ be the law of $Z=X+M$. Use closed confusability and the [coupling excess](TRANSPORT.md#a-finite-inequality) $D$ in **bits**. Choose any common block $J$ of $k\ge1$ coordinates, possibly depending on the code. Put
$$
 \eta=\frac1k\log_2\frac{(7/2)^k A_{n-k}}{\ell},\quad
 g(t)=\min\{1,\max_{0\le z\le\min(t,1)} [h_2(z)+t-z]\}\quad(t\ge0)
$$
with binary entropy $h_2$ in bits. This increasing concave function follows $h_2$ up to $1/3$, then its tangent of slope one until reaching one. Uniformly in the code, block and mask law,
$$
 \boxed{\frac1k H(M_J\mid X,M_{J^c})\le
 g\left(\eta+\frac Dk+O\left(\frac{\log(k+1)}k\right)\right)
 +O\left(\frac{\log(k+1)}k\right).}
$$
If $k\to\infty$, $\log_2(A_n/\ell)=o(k)$ and $D=o(k)$, then $\eta\le a+o(1)$ by $A_n\ge A_k A_{n-k}$. The bound is at most $h_2(a)+o(1)$ with $h_2(a)<0.479$. In fact the mass of conditional atoms below $2^{-ck}$ tends to zero for each fixed $c>h_2(a)$. No convergence rate for $A_n^{1/n}$ relative to $k/n$ is needed.

## Removing small pieces of faces

Let $\nu$ be a subprobability on the binary $k$-cube with atoms at most $2^{-ck}$. Write $R_d=\sum_{i=0}^d\binom ki$. Fix $d$ and $0<\epsilon\le1$. One can remove mass at most $R_d 2^{-ck}/\epsilon$ so that for **every** face $F$ fixing $j\le d$ bits and every center in its free coordinates, the remaining mass in the ball of radius $d-j$ on that face is at most $\epsilon\nu(F)$, using the **original** face mass.

While a ball violates the bound, record its remaining positive-mass points and delete the entire remaining part of its face. Deleted mass is at most $1/\epsilon$ times recorded mass. At most $R_d$ points can be recorded. On each selected face complement free bits to move the center to zero. Monomials indexed by subsets of size at most $d-j$ interpolate arbitrary values on the radius-$(d-j)$ ball. Ordered by subset size their evaluation matrix is triangular with diagonal one. Multiply the interpolating polynomials for the recorded points by the face indicator, a product of $j$ literals. In the original variables they have degree at most $d$. Their values give the identity on their own batch and vanish on every subsequent batch because the face was deleted. The combined evaluation matrix is block triangular and invertible. The multilinear dimension bound proves the claim.

For $b\ge0$ with $g(b)<1$ we have $b<1/2$. Apply the claim separately to the original measure for each integer $0\le d\le bk$ with $\epsilon_d=2^{d-bk}$, then take the union of deletions. Its mass is at most
$$
 \sum_{d\le bk} R_d 2^{-ck+bk-d}\le(k+1)2^{k(g(b)-c)}
$$
by $R_d\le2^{kh_2(d/k)}$.

## Comparing physical neighborhoods

Suppose a set $T$ of outputs satisfies
$$
 \mu(T\cap N(w))\le 2^{2\tau k}/\ell\quad(w\in T)
$$
and each realized interior mask has conditional mass at most $2^{-ck}$ given its label and exterior mask. These are determined by the output since the boxes are disjoint. For each such conditioning use the conditional interior law restricted to $T$ without renormalizing. Apply the deletion lemma at $b$ and call the union of survivors $T'$.

Fix a second output $w\in T'$, a first label and a first exterior mask. A separated exterior contributes nothing. On each inside position the two possible outputs are consecutive letters. The ones confusable with $w_i$ are either absent, a singleton different from $w_i$, or both letters with exactly one equal to $w_i$. Thus the admissible first masks, when nonempty, form a face. On its $j$ fixed positions the outputs differ, and on the others their Hamming distance from $w_J$ is exactly the distance to one center.

For each total inside distance $d\le bk$ the surviving mass at that distance is at most $2^{d-bk}$ times the original $T$-mass of the face. Give this mass weight $2^{-d}$. Larger distances have weight at most $2^{-bk}$ directly. Sum and average over first labels and exterior masks to get
$$
 \sum_{z\in T'\cap N(w)}\mu(z)2^{-d_H(z_J,w_J)}
 \le(k+2)2^{-bk}\mu(T\cap N(w))\le(k+2)2^{(2\tau-b)k}/\ell .
$$

Sum the left side against $\mu(w)$ on $T'$ to get $E$. The kernel at each inside coordinate is the sum of outer products of the seven edge indicators divided by two. Tensor over $J$. For each of the $7^k$ edge boxes use the masses of $T'$ inside it, projected to the exterior. Their closed confusability energy is at least squared total mass divided by $A_{n-k}$ by [mass transfer](PROFILE.md#proof). Every point lies in $2^k$ boxes. Cauchy–Schwarz gives
$$
 E\ge (2/7)^k\mu(T')^2/A_{n-k}.
$$
Applied to the original unshifted code this also proves $\eta\ge0$. Cancel one factor of $\mu(T')$ in the comparison, treating zero mass separately. We obtain
$$
 \mu(T)\le(k+1)2^{k(g(b)-c)}+(k+2)2^{k(\eta+2\tau-b)}.
$$

## From the tail to entropy

Use the scaling weights $m_z$ from [M99.21](TRANSPORT.md#a-precise-geometric-target). They obey $\mu_z=\ell m_z m(N(z))$, $\sum m_z\le1$ and $\mathbb E\log_2(\mu_Z/m_Z)=D/2$. Set $V=(\log_2(\mu_Z/m_Z))_+/k$. The expected negative part before dividing by $k$ is at most $1/(e\ln 2)$ by $-t\ln t\le1/e$. Every subset of $\{V\le\tau\}$ satisfies the required degree bound, by comparing $\mu$ to $2^{\tau k}m$ on that set.

Write $W$ for the negative base-two log of the conditional atom divided by $k$. Take $s=6\log_2(k+1)/k$, $b=\eta+2\tau+s$, $c=g(b)+s$ and $T=\{V\le\tau,W\ge c\}$. The tail estimate gives $\mu(T)\le(2k+3)2^{-ks}$. For $g(b)=1$ use the direct atom count $2^k$ instead. Apply these bounds for $\tau=j/k$ with $0\le j\le k$ and round $V\le1$ up to the next grid point. For $V>1$ use the unconditional tail $\Pr(W\ge1+s)\le2^{-ks}$. Thus outside a set of probability $O(k^{-4})$,
$$
 W\le g(\eta+2V+2/k+s)+s.
$$
The contribution of $W>2$ to its expectation is at most $2^{1-k}$ by the atom count and monotonicity of $-t\log_2 t$ on $[0,2^{-2k}]$. Take expectations and apply Jensen and $2\mathbb E V\le D/k+2/(ek\ln2)$ to prove the bound. For $D=o(k)$ also $V\to0$ in probability, giving the conditional atom conclusion.

The result applies even on a common sublinear block for exact optimizers. Strongly correlated masks can have the exterior determine the interior. Dispersed low-density free axes varying by label also remain possible under this test. For the pentagon substitute $5$ and $\sqrt5$. The face rule still holds and $\log_2(5/(2\sqrt5))<1/3$. There is no contradiction on the diagonal or nonlinear keyed products. No new graph parameter, complement estimate or claim on the Haemers graph is involved. See [component checks](checks/faces.py).
