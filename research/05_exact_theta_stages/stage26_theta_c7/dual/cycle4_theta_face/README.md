# Which correlations can survive an optimal Lovász relaxation?

Let $G_n=C_7^{\boxtimes n}$ and let $T=7\cos(\pi/7)/(1+\cos(\pi/7))$. In the real theta SDP, maximize $\langle J,X\rangle$ over positive semidefinite $X$ with trace one and $X_{xy}=0$ on all graph edges. The maximum is $T^n$. Let $\mathcal P_n$ be the set of diagonals of optimal $X$. These diagonals are probability laws on $\mathbb Z_7^n$. We determine their **affine hull**, including which correlations can vary without any loss in the relaxation.

Write $S=\{3,-3\}$ in $\mathbb Z_7$. At every frequency $t\ne0$, the Fourier coefficient of every $p\in\mathcal P_n$ vanishes unless

1. $t$ has at least two nonzero coordinates, and
2. at least one coordinate of $t$ belongs to $S$.

Conversely, for each frequency satisfying these two conditions, both sine and cosine perturbations of the uniform law of sufficiently small amplitude belong to $\mathcal P_n$. Thus its real affine dimension is exactly

$$7^n-5^n-2n.$$

The first three dimensions are 0, 20 and 212. In particular a single physical letter has a rigid optimal distribution. Adjacent letters in a block can have nontrivial joint correlations at the exact SDP optimum. Tensor products can repeat such joint correlations on a positive fraction of the coordinates.

## Every optimal diagonal obeys the two restrictions

Set $F=I+cA(C_7)$ with $c=1/(2\cos(\pi/7))$. The one-letter eigenvalues are $1+2c\cos(2\pi k/7)$, nonnegative with zeros exactly at $k\in S$. The constant eigenvalue is $a=1+2c=7/T$. For $N=7^n$ let $K=F^{\otimes n}$. The slack matrix $T^n K-J$ is positive semidefinite and its Fourier kernel consists precisely of

$$Z_n=\{0\}\ \cup\ \{k:\ k_i\in S\text{ for some }i\}.$$

For feasible $X$, $\langle K,X\rangle=1$ because its only contributing entries are diagonal. Optimality forces the range of $X$ into the displayed kernel. Another identity at any optimum is $X\mathbf1=T^n\operatorname{diag}X$. Indeed congruence by any positive diagonal matrix and division by the resulting trace preserve feasibility. Differentiating the objective at the optimum along a change of the $i$th diagonal scale gives the $i$th identity. Hence every diagonal has Fourier support in $Z_n$.

At one letter, consider a remaining nonconstant frequency $t=3$ or $-3$. In Fourier coordinates the slice of $X$ with index difference $t$ has just two possible entries, since both indices lie in $\{0,3,-3\}$. For displacements $d=1,-1$, the physical edge zeros give two homogeneous equations with coefficients $\omega^{d k}$, where $\omega=e^{2\pi i/7}$ and $k$ runs over the two permitted first indices. The determinant is nonzero since twice their difference is nonzero modulo seven. Thus the slice is zero, and the only optimal one-letter diagonal is uniform.

Each one-letter marginal of an optimal $n$-letter diagonal is itself optimal in this trace-one convention. For $n\ge2$ write indices as $(i,u)$. Set $Y_{ij}=\sum_{u,v}X_{iu,jv}(F^{\otimes(n-1)})_{uv}$. The matrix $Y$ is positive semidefinite by Gram contraction. Its trace is one, its diagonal is the desired marginal, and its heptagon edge entries vanish by the edge constraints on $X$. The positive semidefinite matrix $J_7\otimes(T^{n-1}F^{\otimes(n-1)}-J_{7^{n-1}})$ gives $\langle J_7,Y\rangle\ge T$. Thus $Y$ is optimal. Permuting the axes eliminates the remaining $2n$ singleton frequencies from $Z_n$.

## Constructing every surviving direction

First construct a translation-invariant optimal matrix whose Fourier diagonal is positive everywhere on $Z_n$. In one dimension let $\mu$ be supported on $\{0,3,-3\}$ with $\mu(0)=T/7$ and equal masses at the other two points. Its characteristic function vanishes at $1,-1$. Choose a random ordering of the $n$ axes. Draw successive frequencies from $\mu$ until the first nonzero draw, then draw all later frequencies independently and uniformly. Call the joint law $\rho$. The only outcome without a coordinate in $S$ is zero, with probability $(T/7)^n$. Conversely every outcome with at least one coordinate in $S$ has positive probability by taking such a coordinate first. For any physical displacement $d\in\{0,1,-1\}^n\setminus\{0\}$, condition on the draws before the last nonzero position of $d$ in the chosen order. Conditional on this past, the current draw has law $\mu$ or the uniform law, both giving zero characteristic function at $d_i$. All later phase factors are one.

In the unitary Fourier basis the diagonal matrix with entries $\rho(k)$ therefore defines a feasible physical matrix with objective $N\rho(0)=T^n$. The law $\rho$ is invariant under negation, so this matrix is real. Its physical diagonal is uniform, and it admits small Hermitian perturbations supported on $Z_n\times Z_n$ while remaining positive semidefinite.

Fix a desired nonzero frequency $t$ and first suppose every coordinate is active, so $n\ge2$ and some $t_i\in S$. Put $I_t=Z_n\cap(Z_n+t)$. We claim the complex evaluation matrix

$$A_{d,k}=\omega^{d\cdot k},\qquad d\in\{-1,0,1\}^n,\quad k\in I_t,$$

has full row rank. A linear row dependency would give a Laurent polynomial vanishing at every $\omega^k$ for $k\in I_t$. Multiply by the product of the variables to obtain a polynomial of degree at most two in each variable. In each coordinate choose a basis of this three-dimensional space beginning with the monic quadratics $s_i,r_i$ whose roots are $\omega^S,\omega^{S+t_i}$, respectively. The quadratics are independent because $t_i\ne0$.

For each ordered $i\ne j$ the set $I_t$ contains the entire grid with $k_i\in S$ and $k_j\in S+t_j$, all other entries arbitrary. Restriction to the two points in the $i$th coordinate has kernel spanned by $s_i$, restriction in the $j$th coordinate has kernel spanned by $r_j$, and restriction to all seven points in each remaining coordinate is injective. Hence every nonzero basis tensor in the polynomial must use $s_i$ at $i$ or $r_j$ at $j$. Imposing this for all $i\ne j$ leaves only $\prod_i s_i$ and $\prod_i r_i$. Indeed if some site lacks its $s_i$, all other sites must use $r_j$. Any of those sites then forces the first one to use $r_i$ as well. Evaluating at $k=0$ and $k=t$, both in $I_t$, kills the two coefficients separately. This proves full row rank.

Choose complex weights $w_k$ such that $Aw=\mathbf1_{d=0}$. In Fourier coordinates add the entries $w_k$ at $(k,k-t)$ and their conjugate transposes, scaled by a sufficiently small real number. In physical coordinates the first entries contribute $N^{-1}\omega^{t\cdot y}\sum_k w_k\omega^{k\cdot(x-y)}$. This vanishes on edges, has zero trace, leaves the objective unchanged and gives the desired pure cosine on the diagonal. Take the real part of the physical Hermitian matrix to stay within the real SDP. Replacing $w$ by $iw$ produces a sine. For $t$ with zero coordinates, tensor the construction on its active support with a uniform-diagonal optimal matrix for the other coordinates. Convex combinations of small positive and negative perturbations supply a neighborhood of the uniform law in the asserted affine hull. The count follows by subtracting the $5^n$ frequencies avoiding $S$ and the $2n$ exceptional singletons.

## Implication for the capacity program

This theorem concerns the exact theta relaxation in every dimension. A physical code of size $M$ gives a feasible matrix $X=\mathbf1_C\mathbf1_C^\top/M$ with objective $M$. General optimal SDP matrices can have higher rank. For the heptagon square, for example, the integer optimum is ten while the theta value exceeds eleven. A proposed converse forcing every joint marginal to uniformity would need a physical independence argument that can distinguish these integer codes from the optimal SDP matrices above.

The result strengthens the archive's marginal projection calculation by giving all allowed affine directions and constructing each of them. It gives an exact control for pointed or entropy-based attempts to turn gluing loss into a smaller capacity. [Earlier projection program](../../../../01_spectral_and_upper_atlas/upper_attack_v6/gen2/fourier/gen2_proposal.md) · [Unrestricted gluing identity](../cycle3_box_gluing/README.md) · [Small finite-field replay](check_face.py)

For genuine codes there is a quantitative one-site inequality that applies even after observing side information. A separate construction gives codes at any fixed subcapacity rate with many distinguishing positions and exactly uniform projections on a small positive fraction of sites. [Conditional bias bound](STABILITY.md) · [Construction and limits of local observations](ROBUST_CODES.md)
