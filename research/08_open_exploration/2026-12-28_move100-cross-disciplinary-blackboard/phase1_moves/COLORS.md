# B173. Adding a color requirement to actual blocks

The [Hedetniemi counterexamples, Section 2](https://arxiv.org/pdf/2610.41977) use a complete factor in the categorical product of distinguishability graphs. Their construction exploits different spectral costs on different components. Here we test that resource on an ordinary heptagon block. Unlike [B172](../G88.md), a color may depend on the entire message. Even granting lossless assignment of colors, the following rank obstruction survives.

Let $X$ be any nonempty vertex-transitive confusability graph. In $Z=Z_m(X)$ two vertices $(v,i),(w,j)$ are separated precisely when $v,w$ are separated in $X$ **and** $i,j$ are distinct colors among $m$. Thus $\overline Z=\overline X\times K_m$ with categorical product. Projection gives $\Theta(Z)\le\min(m,\Theta(X))$.

**Theorem.** For fractional Haemers $h$ over every field,
$$
 h(Z)=\min(m,h(X)),\qquad \vartheta(Z)=\min(m,\vartheta(X)).
$$
For $X=C_7^k$ the two base values are $(7/2)^k$ by [Bukh and Cox](https://arxiv.org/abs/1802.00476) and $T^k$ respectively. Neither direct bound gains anything beyond the color budget and ordinary theta. This also applies to geometric interpolation of these probabilistic refinements on $Z$, since uniform maximizes all of them by transitivity, concavity and invariance. No claim is made that capacity attains either bound.

## Private and shared dimensions

Projection gives both upper bounds. Take a rank $r$ matrix fitting $Z$ with identity diagonal blocks of size $d$ and zero blocks on separated pairs. Factor through dimension $r$ into block rows and columns. By taking direct sums over automorphisms from the two factors and also transposes, keep the ratio and make the following dimension $p$ constant for rows and columns at every vertex. It is the dimension of the column space at $(w,i)$ modulo the sum of the column spaces at $(w,j)$ for $j\ne i$. Each space has dimension $d$. Thus $e=d-p$ independent columns after a basis change lie in the span of the other colors at the same base vertex.

These shared columns at $w$ are annihilated by **every** row at each separated $v$. For distinct colors this follows directly. For the same color use the expansion in the others. Write $T_w$ for the span of all rows at $w$ and $F_w$ for the sum of $T_v$ over all separated $v$. Then
$$
 \dim T_w\ge d+(m-1)p=mp+e,\qquad
 \dim T_w-\dim(T_w\cap F_w)\ge e .
$$
For the first start with one full row space and add the others successively. For the second evaluate on the shared columns of one fixed color at $w$. Its matching row block has rank $e$ on these by the identity diagonal, whereas $F_w$ vanishes there.

The first estimate alone covers $e=0$. For $e>0$ independent review supplied the following strengthening of the original argument on a single far neighborhood. Take a generic subspace $L$ of codimension $mp$ in the ambient row space. For each of the finitely many spaces $S=T_w$ or $T_w\cap F_w$, arrange $\dim(S\cap L)=(\dim S-mp)_+$. Indeed a linear map to dimension $mp$ can have maximal rank on each $S$ separately and hence simultaneously by a product of nonzero minors, including full rank on the ambient space. Take its kernel. Over a finite field use a sufficiently large finite extension.

It follows by subtraction that $\dim(T_w\cap L)-\dim(T_w\cap L\cap F_w)\ge e$. Choose $e$ rows in $T_w\cap L$ independent modulo $F_w$. In $L$ they admit dual columns vanishing on $L\cap F_w$, by extending a basis in the quotient. Doing this for every vertex fits $X$ with block size $e$ in dimension $r-mp$. For a finite extension replace each scalar by its regular multiplication matrix over the original field, multiplying both dimensions by the same degree. Thus
$$
 r\ge mp+(d-p)h(X)\ge d\min(m,h(X)).
$$
Take the infimum. The constant private dimension uses transitivity.

## Theta and scope

For completeness take an optimal trace-one primal PSD matrix zero on edges of $X$ and average by automorphisms. Scale to diagonal one to get $B$ with constant row sum $\vartheta(X)$. Its top eigenvalue is at most $\vartheta(X)$ since scaling by the coordinates of any unit vector on both sides gives a feasible primal. Mix with identity until the row sum and top eigenvalue are $s=\min(m,\vartheta(X))$. For $m>1$ use
$$
 I+(B-I)\otimes(J_m-I_m)/(m-1)
$$
with the mixed $B$. The two color eigenspaces give PSD by $0\preceq B\preceq mI$. This matrix has diagonal one, zeros on edges of $Z$ and row sum $s$. Normalize by trace. Projection gives the other direction and $m=1$ is immediate.

A true upper transfer would still need a way to color ordinary codes without exponential loss. At growing block size even the true capacity of the colored graph has the same limiting root as ordinary capacity when $m\ge T^k$, by coloring an independent set injectively. The argument excludes the stated direct bounds even at fixed block size. It leaves other spectral points and costs for incompatible assignments on different blocks open.

The rank proof makes no assumption of theta sharpness on Haemers graphs. On the pentagon square the five-word code attains the color minimum, and no step assumes linearity for the keyed control. No reverse W32.3 complement comparison is used.

There is a distinction for individual spectral points. Take the equal-weight geometric interpolation of theta and fractional Haemers in the cited paper. At $X=C_7^2,m=12$ its value on $Z$ is $T\\sqrt{12}$, strictly less than both 12 and its value $7T/2$ on $X$, because $T^2<12<49/4$. Thus a minimum formula for **every** spectral point fails even on this transitive heptagon example. The interpolated value on $Z$ still exceeds $T^2$.
