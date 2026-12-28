# Which quotient marginals are forced at the Lovász bound?

**Result.** In the ordinary 49-letter quotient $Q$, every optimal theta primal has uniform diagonal. At any number of letters, all its one-letter marginals are uniform. For a sequence of ordinary quotient codes approaching $\vartheta(Q)$ in root rate, the mean squared $\ell^1$ deviation of the letter marginals from uniform tends to zero. Deleting any single letter gives an exact strict upper certificate.

The [partial-coset version](SECTORS.md) has a different conclusion even with just **one** shared check. This difference matters before using a marginal obstruction against a new code.

[Stage 26](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/README.md) describes the physical heptagon face. Its single-letter argument has only two unknown Fourier entries. Our 49-letter quotient has 33 kernel frequencies. We need new exact slice ranks and a positive spectrum on the entire kernel. B21's scalar spectral mass constraints do not impose the simultaneous edge equations used here. The [earlier stability warning](../2026-12-18_founding_lab/seats/theta-stability.md) applies throughout. A root limit does not require the ratio to the theta power to tend to one.

## Notation and one-letter certificate

Use the [quotient and projection](FIBERS.md#exact-constraint) $Q$, $\pi$ and $D=\pi(\{-1,0,1\}^3)$ including zero. For a graph $G$, a theta primal is a real symmetric positive semidefinite matrix $X$ of trace one, zero on distinct adjacent entries. The objective is $\langle J,X\rangle$, with $J$ all ones. Complex Hermitian matrices can be used by taking real parts. A real positive semidefinite matrix $F$ of diagonal one supported on the diagonal and edges satisfies $\langle F,X\rangle=1$. Thus $tF\succeq J$ implies $\vartheta(G)\le t$. Such bounds tensor by positivity. Primal tensors attain the product.

Put $u=1/(2\cos(\pi/7))$. For $d=\pi(a,b,c)\in D$, set $F_{xy}=u^{|a|+|b|+|c|}$ if $y-x=d$, and zero off $D$. The ternary lift is unique. At frequency $k=(r,s)$, its eigenvalue is
$$
g(-2r-3s)g(r)g(s),\qquad g(j)=1+2u\cos(2\pi j/7).
$$
All are nonnegative. Write $B$ for the 32 frequencies whose lifted triple contains $3$ or $-3$, and $Z=B\cup\{0\}$. With $t=49/(1+2u)^3=\vartheta(C_7)^3/7$, the slack $tF-J$ is positive semidefinite with kernel exactly $Z$ in Fourier coordinates.

[The verifier](checks/face.py) gives a symmetric probability law $\mu$ positive at every point of $Z$, zero elsewhere, whose characteristic function vanishes on $D\setminus\{0\}$. It stores each pair's combined mass as a quadratic in $z=2\cos(2\pi/7)$ divided by 301. The cubic $z^3+z^2-2z-1=0$ has just one positive root. Integer interval checks establish positivity. With $\mu$ on its Fourier diagonal, the primal has range in the slack kernel and objective $t$. This also proves $t>5.21$.

## Why uniformity holds

Every optimal primal has range in that same kernel by positivity. In the unitary Fourier basis write $\widehat X_{k,l}$. Fix $h\ne0$ and consider $k-l=h$. Reality and symmetry give $\widehat X_{k,k-h}=\widehat X_{h-k,-k}$. With $\omega=e^{2\pi i/7}$, the edge equations on this slice read
$$
\sum_{k\in Z,\ h-k\in Z}\widehat X_{k,k-h}\omega^{k\cdot d}=0
\quad(d\in D\setminus\{0\}).
$$
Group the unknowns by $k\leftrightarrow h-k$, doubling the column of a fixed point and halving that unknown if necessary. Every resulting matrix has full column rank. The verifier reduces $\omega$ to 16 modulo 29, a primitive seventh root. A nonzero minor after reduction is nonzero over the cyclotomic field.

| Columns and rank | Number of nonzero slices |
|---:|---:|
| 9 | 2 |
| 10 | 8 |
| 11 | 18 |
| 12 | 12 |
| 13 | 8 |

Thus **every optimal primal is translation invariant**, a stronger conclusion than diagonal uniformity. It need not have a unique Fourier diagonal.

## A rate consequence for actual independent sets

There is a finite constant $C$ depending only on $Q$ such that any nonempty code $S\subseteq Q^n$ with uniform-word letter marginals $p_i$ satisfies
$$
\sum_i\|p_i-U\|_1^2\le C\big(n\log t-\log|S|\big),
$$
where $U$ is uniform on $Q$. Here and below $Q^n$ means the strong power.

To see this, put $\Delta=t-\langle J,X\rangle$ for any feasible one-letter primal. Let $P$ project to the slack kernel and $\gamma$ denote the least positive slack eigenvalue. Then $\operatorname{tr}((I-P)X)\le\Delta/\gamma$ and $\|X-PXP\|_F^2\le2\Delta/\gamma$ by $X^2\preceq X$. On the real symmetric space supported on $P$, the map taking the diagonal minus its mean factors through the map taking the edge entries, by the slice argument (no positivity needed there). This factor has finite norm in fixed dimension. Since $X$ has zero edge entries, $\|\operatorname{diag}X-U\|_1=O(\sqrt\Delta)$.

Diagonal rescaling of $X$ gives $t\operatorname{Diag}(\operatorname{diag}X)-X\succeq0$ by testing any real rescaling and normalizing trace. Cauchy–Schwarz in this matrix gives, for any sign vector $h$,
$$
|h^TX\mathbf1-t h^T\operatorname{diag}X|\le\sqrt{t\Delta}.
$$
Set $v=\exp(sh/2)$ entrywise, $0\le s\le1$. Taylor expansion, uniform over the compact feasible set, bounds $v^TXv$ by $t-\Delta+st h^TU+O(s\sqrt\Delta+s^2)$. Maximizing over $\Delta\ge0$ gives
$$
\log\max_X v^TXv\le\log t+s h^TU+C_0s^2
$$
for some $C_0\ge1$. The weighted bound tensors. Indeed SDP duality gives a matrix supported on diagonal and edges with diagonal equal to the weighted optimum and dominating $vv^T$ (the normalized identity is strictly feasible in the primal). Tensor these matrices and restrict to $S$, where the tensor is diagonal. Hence $\sum_{x\in S}\prod_i v_i(x_i)^2$ is bounded by the product of the optima. Apply Jensen under a uniform word, choose $h_i=\operatorname{sign}(p_i-U)$ with ties arbitrary, and $s_i=\|p_i-U\|_1/(2C_0)$. This proves the claim with $C=4C_0$. No numerical value of $C$ is used.

### A numerical constant for an omitted letter

For any vertex $v$ of $Q$,
$$
\vartheta(Q-v)\le729/140=5.207142857\ldots < 5.21<t.
$$
Translate $v$ to zero. The [certificate](data/quotient_weights.txt) labels the nonzero pairs lexicographically by 1 through 48. Each row supplies two such indices and an integer weight on their unordered edge orbit under $(x,y)\mapsto(-2y,x-3y)$. The [verifier](checks/face.py) expands these weights $W$ with zeros elsewhere. It tests all 48 leading minors of $364500000 I+W-70000000 J$ by exact fraction-free elimination. Dividing by $70000000$ gives the claimed dual. Consequently $k$ positions each omitting any letter imply
$$
|S|\le (729/140)^k t^{n-k}.
$$
This bound concerns ordinary quotient codes. The [search](deletion.py) is unnecessary for verification. A direct unscaled SCS run estimated $5.2070415$ and the orbit search gave the same scale. The rational bound is the accepted evidence.

## Higher powers and the affine hull

The real affine dimension of optimal diagonals of $Q^n$ is
$$
49^n-17^n-32n.
$$
The allowed nonconstant frequencies $h$ have at least two nonzero letters and at least one letter in $B$. The first condition follows by contraction onto one coordinate as in [the sector proof](SECTORS.md). For the second, the slack $t^n F^{\otimes n}-J$ forces Fourier support on $Z_n=\{0\}\cup\{k:\exists i,\ k_i\in B\}$. The row sums of any optimum equal $t^n\operatorname{diag}X$ by equality on $\mathbf1$ in the diagonal-rescaling inequality. This puts its diagonal frequencies in $Z_n$.

For sufficiency adapt the [Stage 26 stopped sampling argument](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/README.md#constructing-every-surviving-direction). Order the positions uniformly at random, draw from $\mu$ through the first nonzero draw, then uniformly on the entire frequency alphabet. For each nonzero displacement in $D^n$, condition on all draws before its **last** nonzero displacement position. The character mean there vanishes under either law. The later displacements are zero. The resulting law is symmetric, positive on all of $Z_n$, and has mass $(t/49)^n$ at zero. It gives a primal positive definite on the whole slack kernel.

Drop zero letters of $h$ and restore them later by tensoring uniform-diagonal optima. For at least two active positions let $I_h=Z_n\cap(h-Z_n)$. The matrix with columns $(\omega^{k\cdot d})_{d\in D^n}$ for $k\in I_h$ has full row rank. Here are the details.

* In one coordinate the coefficient space on $D$ has dimension 27. Evaluation at $B$ has rank 26 by the same exact modular check and the vanishing of the transform of $F$ there. Its kernel is the line of the coefficient vector of $F$. Evaluation at $h_i-B$ has the corresponding modulated kernel. These two lines are distinct since $h_i\ne0$ and $D$ spans the group.
* For every ordered pair $i\ne j$, $I_h$ contains the grid with $k_i\in B$, $k_j\in h_j-B$, other coordinates arbitrary. Use a basis in each coefficient space beginning with the first and second kernel vectors. A tensor in the row dependence space must lie in the sum of the two grid kernels. Equivalently each nonzero basis coefficient must choose the first vector at $i$ or the second at $j$. Imposing every ordered pair leaves only the all-first and all-second tensors.
* The frequencies $0$ and $h$ belong to $I_h$. Evaluation at zero kills the all-second tensor and detects the all-first, since some $h_i\in B$. Evaluation at $h$ does the reverse. Thus no dependence remains.

Solve for column weights giving the delta at zero displacement. Insert them at Fourier entries $(k,k-h)$ plus the Hermitian transpose. On physical entries this gives a pure real sinusoid of $h$ on the diagonal and zero on every edge. Take the real part, vary the phase, and scale sufficiently small inside the positive kernel block. Trace and objective are unchanged. This realizes all claimed directions. In particular, one-letter rigidity cannot justify joint uniformity.

**Controls.** This argument uses specific finite ranks on $Q$. It assumes no independence of two-letter marginals, consistent with the diagonal and keyed pentagon examples. It introduces no new multiplicative invariant, W32.3 complement claim or Haemers gap. For a general graph the weighted bound uses the theta optimum, which can exceed actual capacity as on the Haemers control. The calibration suite checks the baselines.
