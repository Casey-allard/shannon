# Linearizing quadratic check assignments

[Systematic setup](SYSTEMATIC.md) · [G51 question](../G51.md) · [B105](CYCLES.md)

B105 concerns a single shared map on all original products. Here we can change the support to a derivative graph and spend linear equations on **inputs** as well as on shifts. We count their combined cost. The conclusion is a physical linear code, with no assertion that the original support admits the same checks.

## The pencil of centers

Use $V=Q^m$, $N=m+k$, $f(x)=Ax+B(x,x)$ with $B$ symmetric bilinear. Keep a common check $h$ on shifts. Suppose on every unresolved edge the two chosen second normals agree modulo $h$ after normalization and detect its shift. Assume throughout the main reduction that these normalized classes in $W=(\mathbb F_7^N)^*/\langle h\rangle$ have the form
$$
 b(x)=b_0+Lx+P(x,x)
$$
with $P$ symmetric bilinear. A global polynomial choice is a restriction. Write $B_d(v)=B(d,v)$, $P_d(v)=P(d,v)$.

For each nonzero input direction $d$ confusable coordinatewise, call it live at $c$ if the difference $(d,Ad+2B_d(c))$ is confusable and its shift $s$ has $h(s)=0$. This is an actual edge between $c\pm d/2$. For every $v\in K=\ker B_d$, the same difference and shift occur at $c+v$. Endpoint agreement gives
$$
 Ld+2P_d(c+v)=0,\qquad K\subseteq\ker P_d .
$$
Thus whenever $d$ is live anywhere, $P_d$ factors through $B_d$. This tests entire parallel families. A single failure of containment requires separation or detection by $h$ at **every** center in that direction.

Detection further requires
$$
 g(v)=(b(c+v)+P(d,d)/4)(s)\ne 0\qquad(v\in K).
$$
The scalar form $P(\cdot,\cdot)(s)$ restricted to $K$ has rank at most one. Indeed a linear term nonzero on the radical gives all values. Otherwise complete squares on a nonsingular complement. Two nonzero diagonal squares with coefficients already sum to all of $\mathbb F_7$ since two translates of four-element sets intersect. In particular on $V$ this form has rank at most $2\operatorname{rank} B_d+1$ by adjoining rows and columns.

## Compressing low directional ranks

Fix any center $c$ and a subset $E$ of its live directions. Let $H=\operatorname{span}E$, $p=\dim H$. Suppose $\dim P_d(H)\le r$ for every $d\in E$. No small bound on the span of **all** these images is needed. With $p>0$ and $1\le r\le p$, all of $E$ can be eliminated at total dimension cost at most
$$
 2 + 2r\sqrt p+\log_7\left(\sum_{i=0}^r\binom pi\right)+1
$$
including $h,b(c)$. For $r=0$ these two suffice. Empty $E$ needs no extra rows.

Choose a basis $d_1,\ldots,d_p$ from $E$. For each $d\in E$ select at most $r$ basis indices $J$ whose values $P(d,d_j)$ span $P_d(H)$. By symmetry this image lies in $U_J=\sum_{j\in J}P_{d_j}(H)$, of dimension at most $r^2$. There are at most $M=\sum_{i=0}^r\binom pi$ choices.

For $U\le W$ let $H_U=\{d\in H:P_d(H)\subseteq U\}$. Choose $W_0$ maximizing
$$
 \dim H_U-\lambda\dim U,\qquad \lambda=\sqrt p/r .
$$
Comparison with zero gives $\dim W_0\le p/\lambda$. Since $H_{U_J}+H_{W_0}\subseteq H_{U_J+W_0}$, the image of $H_{U_J}$ in $H/H_{W_0}$ has dimension at most $\lambda r^2$. Choose $\lfloor\lambda r^2+\log_7 M\rfloor+1$ random independent uniform linear equations on this quotient. The expected number of nonzero vectors in the union of those images surviving all equations is below one. Fix a successful choice, pull back to $H$ and extend linearly to $V$.

All surviving $d\in E$ lie in $H_{W_0}$, so $P(d,d)\in W_0$. Add a lifted basis of $W_0$ to the shared shift checks $h,b(c)$. They detect every such $s$ since $(b(c)+P(d,d)/4)(s)\ne0$. Adding the two costs proves the estimate.

**Physical dimension.** Use graph words $(x,Df_c x)$ with inputs satisfying the homogeneous input equations. Fill each fiber by the common kernel of the shift checks. This is a linear space in $\mathbb F_7^{3N}$ by the [fiber parametrization](../../2026-12-27_move98-quotient-fibers/FIBERS.md). When every live direction is covered, no nonzero ternary difference remains. Each input equation costs at most one of the $2m$ dimensions and each shift check at most one of the $N$ fiber dimensions. The independent computer science reviewer verified the quotient count and emphasized charging the input restriction.

## A range where a nonlinear gain is impossible

Choose $r=o(\sqrt m)$. For a uniform center, the expected number of live directions with $\operatorname{rank}P_d>r$ is at most
$$
 Z_r=\sum_{d}7^{-\operatorname{rank}P_d},
$$
where the sum is over those higher-rank confusable nonzero inputs satisfying $\ker B_d\subseteq\ker P_d$ and $Ld\in\operatorname{im} P_d$. The affine center equation proves this. We may also omit directions known never to be live. Pick a center with at most $Z_r$ such directions. An additional $\lceil\log_7(1+Z_r)\rceil$ random input rows suffice by the same first moment argument. Apply the low-rank proof to the rest. In particular if $\log(1+Z_r)=o(m)$, total loss is $o(m)$.

At the target ratio the resulting linear code would attain the Lovász root. This is a reduction to a still open problem, not an upper gap. The result applies for instance when all the $B_d$ have rank $o(\sqrt m)$ by containment. It also handles a mixture where all remaining eligible directions have rank at least $m\log_7 27-o(m)$ since there are at most $27^m$ candidates. A gain beyond linear codes within this model would have to survive the intermediate ranks, including the tighter rank test on the actual span $H$. The argument uses no assumption that the finite linear rate $3/5$ in base seven is an upper bound.

## Why the center must be chosen from the data

The computer science reviewer supplied this negative control for arbitrary component checks. Fix in advance any nonempty list of $o(m)$ centers. Their affine span has dimension $r=o(m)$. In input coordinates $p u_i+q v_i$ with $p=\pi(1,0,0)$ and $q$ independent, choose $r$ scalar pivots giving coordinates on that span. For each nonpivot $u_i$ subtract its affine prediction from the pivots. Identify the resulting $d\ge m-r$ residual scalars with one element $w$ of $\mathbb F_{7^d}$. Output all inactive scalars (the $v$'s and pivot $u$'s) and $w^2$ in a field basis, encoding each of the $2m$ scalars $z$ by $(pz,2pz)$. This is quadratic over the base field. Only multiples $0,\pm p$ on the line of $p$ are confusable, so distinct scalar values separate.

Confusable pairs must have identical inactive scalars and equal squares, hence opposite residuals for distinct inputs. Their graph is a matching plus singletons. The first check can read one output shift. On each edge choose an active coordinate where the inputs differ. It has nonzero shift, so a second check works.

At every prescribed center $w=0$ the derivative of squaring vanishes. Every ternary difference on the active $u$ coordinates with zero elsewhere gives exactly that shift and zero suffix difference. Any shared shift map detecting all of them must distinguish $2^d$ binary arrays. Its rank is at least $d\log_7 2$. At every center with $w\ne0$ the derivative of squaring is invertible, hence the guard resolves all differences. The ratio $k/m=4$ is far too expensive. This example excludes a universal short list of centers chosen before the encoder is known. It makes no claim about quadratic second normals.
