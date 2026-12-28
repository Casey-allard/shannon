# Exact pure norm by a two-sided nonnegative decomposition

[HEAT](HEAT.md) supplies a strict gap by positive flow. There is a shorter argument with the sharp constant. The [Move 96 weighted proof](../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md#weighted-version) already has the one-coordinate inequality, but expands only one side and keeps a mixed error term. Here **both** bounding kernels split into nonnegative rank-one matrices. This lets the other coordinates change one at a time. It bypasses B67 and needs no assumption about the mixed pairs.

Let $A,B$ denote distance-one and distance-two adjacency on the heptagon. Take $a,x,t\ge0$ with
$$
 a\ge 2(x+t),\qquad r=a+\sqrt2t\ge2(x+\sqrt2t).
$$
Write $L=aI+xA+tB$ and $R=rI+(x+\sqrt2t)A$. Both matrices are completely positive. For each edge with coefficient $b$ use $b(e_i+e_j)(e_i+e_j)^\top$ and fill the remaining nonnegative diagonal. For nonnegative $v$,
$$
 v^\top(R-L)v=t v^\top(\sqrt2(I+A)-B)v\ge0
$$
by the adjacent mass transfer in HEAT.

In a product of such factors replace one $L$ by $R$, leaving the others unchanged. Expand **all other factors** into nonnegative rank-one terms. Contracting a nonnegative test vector against each term leaves a nonnegative seven-vector on the chosen axis. Thus this replacement cannot decrease the quadratic form. Iterating gives, on every code $C$,
$$
 \langle f,L^{\otimes k} f\rangle
 \le\langle |f|,R^{\otimes k}|f|\rangle
 =r^k\|f\|^2,\qquad \operatorname{supp} f\subseteq C .
$$
The equality uses only the absence of confusable distinct words on $C$. The argument also allows exterior factors $I+A/2$ left unchanged. A bare copositive comparison without the other factors' decompositions would not justify this step.

**Sharpness.** On $\{0,2,4\}^k$ the tensor of $(1,\sqrt2,1)$ in that letter order attains $r^k$. For $x=0$, $a=(1+s)/2$ and $t=s/4$ the hypotheses hold for $0\le s\le1$. Thus the maximum restricted spectral radius in [G11](G11.md) and its tilted extension is exactly
$$
 \boxed{\left((1+s)/2+\sqrt2\,s/4\right)^k}.
$$
At $s=u$ the root is below $0.974$. This concerns the pure kernel on codes of arbitrary size. It does not bound the full kernel on the same codes.

**Boundary.** The full averaged matrix in [BALANCE](BALANCE.md) at $u$ is outside this argument. In fact it cannot have a completely positive decomposition. Each nonnegative rank-one summand must be supported on a clique of the squared heptagon, hence on three consecutive positions or a subset. Each must annihilate frequency three since the sum does. On three consecutive letters the only such nonnegative vector up to scale is $(1,2q,1)$, by taking the imaginary and real parts after centering, with $q=\cos(\pi/7)$. Averaging translates would force the ratio of distance-one to distance-two entries to be $4q$. The actual ratio is $2+2q$. For the family $P-tD$ in BALANCE the only possible positive $t$ is $u/(2+2q)$, at which the ratio agrees and the diagonal follows from the null mode.
