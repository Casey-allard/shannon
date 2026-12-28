# G13 review and an exact one-coordinate example

Gemini Neon High via agy answered [G13](G13.md) from b8e0c975c with an orthogonality construction, a fractional packing argument and two ways to distinguish its matrix from physical tails. The returned independence bound was $(2+5/\sqrt r)/7$ for field size $r$. Its assignment norm estimate had a matching vanishing error. Keeping the variance factors in its mixing calculation gives **exact** bounds for all sufficiently large $r$.

## Graph and weights

Take a prime power $r>36$ and the $m=r^2+r+1$ projective points of $\mathbb F_r^3$. Let $L$ be the symmetric zero-one matrix of orthogonality under the standard dot product, retaining isotropic diagonal entries. It has row sum $r+1$ and $L^2=rI+J$ for the all-ones $J$. Each perpendicular plane has $r+1$ points, and two different planes share one point.

Take seven copies, coloring by the copy index. Join vertices exactly when their colors are at distance two or three and their points are orthogonal. This gives a simple graph $H$. Give every vertex mass $1/(7m)$ and let $f$ be the vector of square roots. Put $B=Tff^\top$. This is completely positive. Its diagonal is $1/(wm)$ and its ordered edge mass $\sum_{x\sim y}f_x B_{xy} f_y=4(r+1)/(wm)$ tends to zero. Every color has mass $1/7$, so $Q\mathbf1=w\mathbf1$ gives G13 condition 3 exactly.

## Exact independence

For any independent set write $d_i$ for its fraction of copy $i$. If $i,j$ are at distance two or three, decompose the indicators into their means and centered parts. Their pairing by $L$ vanishes and the operator norm on centered vectors is $\sqrt r$. Thus
$$
 d_i d_j\le \frac{r}{(r+1)^2}(1-d_i)(1-d_j)
$$
after squaring and canceling, including the trivial zero cases. Fractions at least $1/\sqrt r$ can occur in at most two adjacent copies. If there is at most one, the total is below two for $r>36$. Otherwise write $d,d'$ for the two adjacent large fractions. Each of the other five copies is incompatible with at least one of them. Its fraction is therefore at most $(2-d-d')/\sqrt r$ by the display. The sum is at most two. Adjacent full copies attain it. Hence $\alpha(H)=2m$, and condition 1 follows from $2<w$ and $\|B[D,D]\|=T\pi(D)$.

## All assignments

For any assignment in G13 put $p_i=\pi\{x:i\in S_x\}$. Two consecutive classes are disjoint and have independent union, giving $p_i+p_{i+1}\le 2/7$. By factoring the matrix through its letter index its norm is
$$
 T\| Q^{1/2}\operatorname{diag}(p) Q^{1/2}\| .
$$
Indeed the incidence matrix with rows $f_x e_i^\top$ for $i\in S_x$ has column Gram $\operatorname{diag}(p)$. The norm is convex in $p$. Rescale to $y=7p/2$. At any extreme point, fractional coordinates must form an odd cycle of tight edges, since a bipartite component of tight fractional edges permits alternating perturbations in both directions. No fractional coordinate can be tight against an integral one. The only possible odd cycle is the whole heptagon, forcing all halves. This gives norm one. Integral points are independent indicators $1_I$ and give norm $2\|Q[I,I]\|/w\le2/w$ since $Q\preceq P$. Thus condition 2 holds exactly.

## Distinguishing tests

For an actual tail matrix every distinct nonedge of the full projected conflict graph has normalized entry $B_{xy}/\sqrt{B_{xx}B_{yy}}\le u^2/(1+2u^2)$ by a separated letter. The rank-one construction gives one. Also it has no zero entries, so any second letter factoring this matrix through $Q$ must avoid distance three. The distance-three graph is a seven-cycle, so at most three letters occur. Some letter has mass at least $1/3>1/T$ and is itself an independent class for the second projection. This defeats even the limiting projection test there.

[SHADOW](SHADOW.md) addresses both objections with product entries and simultaneous tests. Its different failure is explicit there. Neither example is an independent heptagon code.
