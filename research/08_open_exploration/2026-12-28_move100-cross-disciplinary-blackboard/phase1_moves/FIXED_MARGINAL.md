# Two phases and the cost of restoring full overlap

The [band calculation](BAND.md) and prior spherical harmonics work already use Fourier geometry. We drop the assumption that one positive inner product should control full conflicts. The [three energies](THREE_ENERGIES.md) already optimize couplings at a common marginal. Here we follow a **single** word law through a continuous change in overlap, and characterize extraction after discarding a vanishing fraction of its mass. This avoids assuming that the optimizer at one overlap continues to optimize at another.

## A four-dimensional polar picture

Put $z_j=e^{2\pi i j/7}$ and $u=1/(2\cos(\pi/7))$. For $b_r(t)=1+2t\cos(2\pi r/7)$ take
$$
 P_j=(\sqrt{2b_1(u)/7}\ z_j,\sqrt{2b_2(u)/7}\ z_j^2)\in\mathbb C^2 .
$$
The real dot product plus $b_0(u)/7$ is exactly the one-site kernel $K_u(i,j)$ with values $1,u,0,0$ at cyclic distances $0,1,2,3$. Indeed the Fourier coefficients of the loop and two neighbors are $b_r/7$, with $b_3(u)=0$. The affine constant matters. The centered points span four real dimensions by Fourier orthogonality, and the uncentered Gram matrix has rank five. At $t>u$ the third harmonic has **negative** coefficient. A Euclidean Gram representation of that kernel in any dimension is impossible. This sign change is exact and does not prove a capacity gap.

On allowed pairs the sum of squared displacements in these coordinates equals $2(1-u)d(x,y)$, where d counts changed notes. To test whether a pair is allowed, multiply the affine overlaps across positions. Summing distances alone can lose the distinction between one forbidden note and many neighboring notes.

## Keep the input law fixed

Use [edge split notation](EDGE_SPLIT.md). Assume $K_s w=1$ on the support for $0<s<1$ fixed, $M=\sum w\ge3^n$, $p=w/M$. Define
$$
 g_t=\max_{Y}\{H_Y(Z\mid X)+(\log t)\mathbb E_Y d(X,Z)\},\qquad D=g_1-g_s ,
$$
over pairs of words with **both** marginals p and only allowed pairs (including loops). The unique maximizing law $Y_t$ is symmetric by strict concavity and reversal. On the positive support it has form $a_x K_t(x,z)a_z$ with positive a. Indeed a small symmetric positive assignment on all allowed off-diagonal pairs can be completed on the diagonal. Mixing it into a boundary optimum has infinite positive entropy derivative. Lagrange multipliers for the two marginals give two positive factors, which by symmetry can be replaced by their geometric mean. At s the factors are $w/\sqrt M$, as verified by the marginals and entropy stationarity. Thus
$$
 g_s=\mathbb E_p\log(1/w),\qquad
 D=\frac1{2(1-u)}\int_s^1\mathbb E_{Y_t}\sum_i\|P_{X_i}-P_{Z_i}\|^2\,\frac{dt}{t}.
$$
Indeed the maximum is convex in log t. Its derivative is the mean distance by uniqueness (sandwich difference quotients between the two optimizing slopes and use compactness). Hence $D=o(n)$ iff the mean distance is sublinear at **every fixed** $s<t<1$, by monotonicity and the bound n.

## Exact test for this extraction procedure

The following conditions are equivalent along a sequence.

1. $D=o(n)$.
2. After discarding $o(M)$ weight and multiplying all remaining weights by a common $e^{-o(n)}$ factor at most one, $R_1\preceq I$.
3. With the same allowed changes, at most $e^{o(n)}$ eigenvalues of $R_1$ exceed one.

For 1 to 2, $D\ge\log(1/s)\mathbb E_{Y_s}d$, so $g_s=o(n)$ by encoding changed positions and signs as in [odds clipping](ODDS_CLIP.md). Thus $g_1=o(n)$. At t=1 put $v_x=a_x^2/p_x$ on the support. Then $R_1(v)\sqrt p=\sqrt p$, so its largest eigenvalue is one, and $v_x\le1$. Expanding conditional entropy gives $g_1=\mathbb E_p\log(1/v)$. Discard rows with $\log(1/v_x)>\sqrt{n(1+g_1)}$. Their p-mass vanishes by Markov. Multiplying retained w by the exponential of minus that threshold makes it at most v entrywise. Perron monotonicity proves 2. Clearly 2 implies 3.

For 3 to 1 fix any $0<r<1$. Apply [odds clipping](ODDS_CLIP.md) at r to the changed weights. The additional loss is at most $2^{n+o(n)}$, so rows losing more than half their changed weight have original p-mass $o(1)$. On the remaining set B, entrywise comparison using $K_1\le r^{-n}K_r$ gives
$$
 \log\lambda_{\max}(R_1(w|_B))\le n\log(1/r)+o(n).
$$
Condition $Y_1$ on both endpoints in B. The resulting symmetric law Q has equal marginals. For any such Q,
$$
 H_Q(Z\mid X)+\mathbb E_Q\log w_X\le\log\lambda_{\max}(R_1(w|_B)).
$$
Use relative entropy of each conditional row against the transition probabilities $R_{xz}h_z/(\lambda h_x)$ made from the positive Perron vector on its component. The log h terms cancel by stationarity. Returning to the original pair costs at most $\log 2+o(1)n\log7$ in the entropy upper estimate by revealing the conditioning event, and omitted log weights are nonpositive. Hence $D/n\le\log(1/r)+o(1)$. Let r increase to one.

Condition 2 yields a genuine code of mass scale $M e^{-o(n)}$ by [pair merging](SPECTRAL_EXCEPTIONS.md). The [rare spectrum example](RARE_SPECTRUM.md) violates 3 even after these changes, so its integrated displacement is extensive despite tiny starting displacement. For the latter, the off-diagonal soft probability is at most the maximum off-diagonal soft row sum. Conversely an independent support gives zero displacement throughout, including the pentagon diagonal code. These proofs use the heptagon edge lemma for 3 to 1, with no new upper bound on any calibration graph.

**Unresolved.** At $s=u$ uniform p already gives $D=n\log(3/(1+2u))$ by constant rows, despite being a global energy minimizer by positive semidefiniteness. The target is a sequence of fixed $s>u$ tending to u with a choice of global optimizers having sublinear D as n grows for each s. This would give equality since uniform trial energy gives $M\ge[7/(1+2s)]^n$. Failure for one choice of optimizer cannot prove strictness.
