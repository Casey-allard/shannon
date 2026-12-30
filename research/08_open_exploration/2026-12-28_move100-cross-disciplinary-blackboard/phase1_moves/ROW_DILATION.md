# Orthogonal rows with prescribed triples

Unlike bucket 80 we use a different conditional covariance for every
row without requiring common domination of powered amplitudes.
We address all frequencies jointly, relaxing [full PSD](PINNED_SQUARE.md)
by keeping ordered pairs distinct.

Use [clipped](CLIPPED_TRIANGLES.md) moments E through triples including
repeats at $k=\lfloor q/C\rfloor$ with sufficiently large C possibly
growing subexponentially. Put $p=k/N,\rho=q/N,\delta=p/\rho$.
There exist real vectors with
$$
 \langle s_x,s_y\rangle=E X_x X_y,\qquad
 \langle t_{xy},s_z\rangle=\langle t_{xy},t_{xz}\rangle=E X_xX_yX_z,
 \qquad \langle t_{xy},t_{uv}\rangle=0\quad(x\sim u),
$$
where adjacency means distinct confusable words. Furthermore
$t_{xx}=s_x$, $\sum_y t_{xy}=k s_x$, and uniformly
$$
 \|t_{xy}-t_{yx}\|^2\le O(\delta) E X_x X_y.
$$
Relative squared error can decay faster than any inverse polynomial
at theta rate. Exact exchange remains open.

## Conditional spectrum

In counting measure let $M=E XX^t=pL$, $m_x=E[X\mid X_x=1]$ and
$C_x$ the conditional covariance, all just moment formulas. Clipping
gives $L\succeq cI$ for absolute positive c. Put $d(y)=D_2(x,y)$,
vanishing on x and neighbors. Then $\sum d=N$, $m_x=e_x+(k-1)d/N$.
In form order
$$
 C_x=(1\pm O(\delta))\frac{k-1}N(\operatorname{diag}d-dd^t/N). \tag{1}
$$
Restrict to allowed y where d is bounded above and below and center
$d^t f=0$ by fixed conditional size. The diagonal contribution is exact.

Apply the two-pin decomposition with pins x,w and average w. Write
$h(y)=H_{xy}$. The kernel $W_{xw}(y)-h(y)$ from y to w has uniform
operator norm $O(1/q)$, setting $W=h(y)H_{wy}$ on unused forbidden w.
Indeed the main difference is $-h(y)G(w-y)$ and remaining terms have
Hilbert–Schmidt norm $O(.297^n)$ by the fixed-x Q bound. Up to bounded
normalization the main kernel for $D_3(x,y,z)$ is
$E_w h(w)W_{xw}(y)W_{xw}(z)$. The omitted $G(y-z)$ costs $O(1/q)$
in operator norm by bounded multipliers, and the error costs
$O(.297^n)$. Replacing both W operators by h costs $O(1/q)$.
This leaves $a h(y)h(z)$ with a bounded away from zero. Applying
to 1 gives $\|d-a(E h)h\|_2=O(1/q)$. Therefore the centered rank-one
contribution costs $O(q^{-2}) E_y f^2$ in uniform averages. Multiplying
the total bound by $(k-1)(k-2)$ proves (1).

## Dilation

Realize M by singles. Choose $v_{xy}$ in their span with cross Gram
against singles $p C_x$ for fixed x. Their Gram is $p C_x L^{-1} C_x$.
Use a [Lovász handle](https://lovasz.web.elte.hu/bookxx/geombook-almost-final.pdf#page=198).
Take unit vectors on one letter with first coordinate $\sqrt{T/7}$
and remaining coordinates at angle $6\pi j/7$. Adjacent inner
products vanish. Tensoring gives unit $r_x$ with common handle e
of overlap $\sqrt\rho$. Embed singles along e and put
$$
 t_{xy}=m_x(y)s_x\otimes e + v_{xy}\otimes r_x/\sqrt\rho+b_{xy}.
$$
Take b orthogonal to this tensor space with row Gram
$R_x=p(C_x-\rho^{-1} C_x L^{-1} C_x)$.
By (1), $\|C_x\|=O(p)$, so
$(1-O(\delta))p C_x\preceq R_x\preceq p C_x$.
The v term is orthogonal to its own first term. Against adjacent
rows all tensor cross terms vanish since forbidden bits have zero
conditional covariance. This proves the requested Grams provided
adjacent b rows are orthogonal. Null directions give row sums and
the repeated index. Equivalently $t_{xy}=P_x s_y$ for projection
onto row x by testing all its generators.

Use a basis indexed by unordered separated pairs. For allowed y set
$$
 u_{xy}=\sqrt{d(y)}e_{\{x,y\}}-
 \frac{d(y)}N\sum_z\sqrt{d(z)}e_{\{x,z\}},
$$
omitting forbidden terms and setting zero elsewhere. The Gram is
the bracket in (1). Adjacent rows have disjoint basis supports.
Include in b these vectors scaled by $\sqrt{(1-A\delta)p(k-1)/N}$
for a sufficiently large absolute A. Fill the PSD remainder of
each $R_x$ in a private space. Its diagonal is $O(\delta p^2)$,
as is the squared norm of the lifted v term. The first term for
separated pairs costs $O(p^3)$. The leading shared coefficients
agree by pair symmetry and subtractions cost $O(p^2/N)$ after
scaling. This proves the swap estimate.

## Exact threshold

Maximize $\sum_{x,y}\langle t_{xy},t_{yx}\rangle$ under the stated
Grams. The deficit from $k^2$ is half the sum of squared swap errors.
The feasible Gram set is compact. Equality would enforce every
repeated entry and all forbidden zeros by swapping. For a disjoint
four-set we still need equal entries on all three pairings and
nonnegativity. These additional linear constraints with exact swaps
give precisely the original degree-four problem by the row sums,
using $\sum_x s_x/k$ for the constant. Failure for these marginals
alone would require universalization before bounding capacity.

## The error is unavoidable for this entire tensor construction

Even changing the handle representation cannot give exact swaps here.
Allow arbitrary unit $r_x$ orthogonal on edges with the same handle
overlap $\sqrt\rho$, and arbitrary fillings orthogonal to the tensor
space. Project a swap difference onto the tensor factor perpendicular
to e. For $a_x=r_x-\sqrt\rho e$ the resulting squared norm is
$$
 \rho^{-1}\|v_{xy}\otimes a_x-v_{yx}\otimes a_y\|^2
 \ge \rho^{-1}(1-\rho-|\langle a_x,a_y\rangle|)
 (\|v_{xy}\|^2+\|v_{yx}\|^2).
$$
On separated pairs $\|v_{xy}\|^2\ge p C_x(y,y)^2\gtrsim p^3$
by testing against $s_y$ and the Bernoulli variance.

For any fixed x, $\sum_y|\langle r_x,r_y\rangle|^2\le q$.
Indeed take unit vectors $w_y$ with Gram the tensor power of
the circulant with diagonal 1, neighbors $1/(2\cos(\pi/7))$ and
other entries zero. Its eigenvalues are nonnegative by the cosine
formula. The normalized sum handle has squared overlap $1/q$
by constant row sums. The $r_y\otimes w_y$ are orthonormal, so
Bessel against $r_x$ tensored with this handle proves the bound.
Hence all but $O(q)$ choices per row have absolute overlap at most
one half, and only $3^n$ are forbidden. The total deficit is therefore
at least a constant times $\delta k^2$. The upper construction
attains this order. This argument also works for the pentagon with
its corresponding cosine and handle. It restricts the tensor ansatz
alone, leaving unrestricted code Grams untouched.
