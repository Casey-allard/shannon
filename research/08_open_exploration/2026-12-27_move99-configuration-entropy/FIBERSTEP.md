# Erase one coordinate while keeping the actual projected support

The [B68 obstruction](BRIDGE.md) permits different codes for different centers. Here there is one fixed projection. The estimate compares with **the best code inside that projection**, which may be smaller than the best unrestricted code one dimension down. This distinction is the [G12 question](G12.md).

Take $P=I+uA$ as before, $Q=P^2/(1+2u)$ or $Q=P-0.2269D$ as in [PARTNERS](PARTNERS.md). Write $F_m=Q^{\otimes m}$ and $\lambda(C)=\|F_{m+1}[C,C]\|$ for a code $C$ on $m+1$ axes. Let $U$ be its projection onto the last $m$ axes, and $L(U)$ the maximum restricted $F_m$ norm over codes contained in $U$. At length zero the nonempty norm is one.

## If even one letter is missing

If a first letter is absent then
$$
 \lambda(C)\le r L(U),\qquad
 r=\begin{cases}0.977 & Q=P^2/(1+2u),\\
 0.965 & Q=P-0.2269D .
 \end{cases}
$$
By rotation take the surviving alphabet in order $1,\ldots,6$. Let $R$ be tridiagonal with diagonal $r$ and successive edge entries $x,y,x,y,x$. Use $(x,y)=(0.643,0.409)$ for the first matrix and $(0.692,0.328)$ for the second. The [rational certificate](checks/fiberstep.py) verifies $R\succ0$ and $R-Q[1{:}6,1{:}6]\succ0$ using all six letters. Cholesky on a positive definite tridiagonal matrix has lower bidiagonal factors, so each column has support in a singleton or an edge.

For a unit vector $f$ supported on $C$, write $f_i$ for its tail components. A factor column $b$ gives the tail vector $g_b=\sum_i b_i f_i$. Two consecutive letters have disjoint tail supports whose union is a code, so $g_b$ is supported on a code inside $U$. Tensor comparison gives
$$
 f^\top(Q\otimes F_m) f
 \le\sum_b g_b^\top F_m g_b
 \le L(U)\sum_b\|g_b\|^2
 =r L(U).
$$
The last equality uses disjointness within each column. Both sides allow arbitrary interactions elsewhere in $U$. Erasures iterate on any coordinates missing a symbol throughout $C$. In particular $k$ such coordinates cost a factor $r^k$ relative to the best code in their joint projection.

## Why the same comparison fails on the full alphabet

For the same argument with one-letter columns supported on cliques, suppose $\sum_b bb^\top=R\succeq Q$ with maximum diagonal $r$. Every clique has size at most two, so
$$
 7w\le \mathbf1^\top R\mathbf1\le 2\operatorname{tr}R\le14r,\qquad w=1+2u.
$$
The cost $w/2>1$ is exact for both matrices. Take $R=w(2I+A)/4$, a sum over the edges. The Fourier inequalities in the certificate give $R\succeq Q$. This blocks even signed clique columns. It does not refute the support-dependent estimate itself.

In Gram form let $G_{ij}=\langle f_i,F_m f_j\rangle/L(U)$ and $p_i=\|f_i\|^2$ for the seven slices. The two-by-two submatrix of $G$ on every edge is bounded above by the corresponding diagonal matrix of masses. For $Q=P^2/w$, $G$ also has a nonnegative Gram representation when $f\ge0$. Even imposing these requirements simultaneously admits $p_i=1/7$ and $G_{ij}=1/14$ for all $i,j$. Its objective $\langle Q,G\rangle=w/2$. Thus proving a contraction on the full alphabet would require further use of the particular shared tails or of codes in their projection.

## A consequence for a minimal counterexample

If one letter carries mass $p$ in the squared coordinates of a unit maximizing vector, split off this component. Triangle inequality after applying $(Q\otimes F_m)^{1/2}$ gives
$$
 \sqrt{\lambda(C)/L(U)}\le\sqrt{r(1-p)}+\sqrt{Q_{00}p}.
$$
For the first kernel $p\le 1/10000$ forces strict contraction below one with uniform slack. For the second kernel the same is true. Any counterexample sequence with ratio approaching one from below or higher must therefore give each letter mass greater than $1/10000$ eventually on the axis in question. This is a necessary condition on a Perron vector even when the unweighted slice sizes are unknown.
