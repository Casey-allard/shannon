# The rank cost of oblique overlaps

[Joint colors](JOINT_COLORS.md) absorbs added zeros by diagonal loading for positive semidefinite matrices. That step can destroy a low-rank fit. We instead measure the ranks of the blocks that need to vanish. B178 leaves open whether these costs yield a strict gap.

## A field-independent inequality and its equality case

Let $P_i$ be idempotents on an $r$-dimensional space over any field, $1\le i\le N$, with images $U_i$ and kernels $K_i$. Write $d_i=\dim U_i$, $\lambda=\sum_i d_i/r$. Then
$$
 \boxed{\epsilon=\sum_{i,j}\operatorname{rank}(P_iP_j)-r\lambda^2\ge0.}
$$
Equality holds precisely for a simultaneous diagonalization with exactly $\lambda$ ones at every diagonal position across the family. All dimension arithmetic here takes place over the reals.

For a subspace $W$ put $f(W)=\sum_i\dim(U_i\cap W)$. Start with $W_0=0$. In the quotient by $W_{l-1}$ take a nonzero subspace maximizing the sum of intersection dimensions with the projected $U_i$ divided by its dimension. Let $W_l$ be its preimage, $s_l$ its dimension increment, and $\lambda_l=(f(W_l)-f(W_{l-1}))/s_l$ its slope. Indeed a projected intersection with this subspace is the projection of $U_i\cap W_l$. Continue to the whole space. The slopes decrease weakly since taking two steps at once was available in the previous maximization.

Fix $i$. The induced map from $W_l/W_{l-1}$ to $P_i W_l/P_i W_{l-1}$ has rank $\Delta_{il}$. Its kernel meets the projected layer pieces of the $U_j$ in total dimension at most $\lambda_l(s_l-\Delta_{il})$ by maximality. Hence the images of those pieces have total dimension at least $\lambda_l\Delta_{il}$. Summing layers is a lower bound on $\sum_j\dim P_iU_j$ since the target is filtered by $P_iW_l$. Also $\sum_i\dim P_iW_l\ge f(W_l)$. Summation by parts against the decreasing slopes gives
$$
 \sum_{i,j}\operatorname{rank}(P_iP_j)
 \ge\sum_l\lambda_l\sum_i\Delta_{il}
 \ge\sum_l s_l\lambda_l^2
 =r\lambda^2+\sum_l s_l(\lambda_l-\lambda)^2 .
$$

Set $\delta(W)=\lambda\dim W-f(W)$. This is submodular, and $\sum_i\delta(K_i)=\epsilon$ by rank-nullity. In equality all slopes equal $\lambda$, so $\delta$ is nonnegative by the first maximization. Every $K_i$ has zero defect. For any two zero-defect spaces $A,B$, submodularity is tight, meaning for every $j$
$$
 U_j\cap(A+B)=(U_j\cap A)+(U_j\cap B).
$$
Take $A=K_i$, $B=K_j$. For $v\in K_i$, $P_jv$ belongs to the left side, hence to $K_i$ since $U_j\cap K_j=0$. Thus each kernel is invariant under all projectors. Transposition preserves the total rank sum, so the dual argument gives invariance of each image as well. This proves commutation. Splitting into simultaneous eigenspaces and using equality in the sum of squared occupancies proves the assertion in both directions.

## Uniformity in the block dimension

Independent review checked the filtration and supplied the following quantitative argument. Suppose the idempotents annihilate on edges of a graph $X$ with independence number $\alpha$. Put $e=\sqrt{r\epsilon}$. We have $\delta(W)\ge-e$ for every $W$. Indeed filter $W$ by $W\cap W_l$. Its intersections with the $U_i$ project into the corresponding layer intersections, so $f(W)$ is at most the sum of its dimension increments weighted by $\lambda_l$. Apply Cauchy–Schwarz and the variance estimate above.

Use $g=\delta+e\ge0$. Start with the interval $[A,B]=[0,V]$ of nested subspaces. For each $i$ split it at $C=A+(B\cap K_i)$ and keep the half with larger dimension difference. Twice using submodularity gives $g(C)\le g(A)+g(B)+g(K_i)$. Thus the final gap $s$ is at least $r/2^N$ and
$$
 g(A)+g(B)\le 2^N(2e+\sum_i g(K_i))=2^N(\epsilon+(N+2)e).
$$
For each processed index either $B\subseteq A+K_i$ or $B\cap K_i\subseteq A$, preserved by further shrinking. In the first case $\dim(U_i\cap B)-\dim(U_i\cap A)$ is at most $g(A)+g(K_i)$ by the modular defect of $A,K_i$ (its $i$th term, since $U_i\cap K_i=0$). Among the remaining indices those with positive increment form an independent set, since an edge forces $U_j\subseteq K_i$. Each increment is at most $s$. Consequently
$$
 \lambda s+g(A)-g(B)=f(B)-f(A)
 \le\alpha s+Ng(A)+\epsilon+Ne .
$$
This forces a positive normalized excess $\epsilon/r$ whenever $\lambda$ exceeds $\alpha$ by a fixed amount at fixed $N$. The exponential dependence on $N$ prevents an asymptotic inference on growing powers.

## Transfer to arbitrary added cliques

Fix a field and a block length $b$. On $G^b$ for $G=C_7$ take idempotents annihilating on strong edges, with common rank $d>0$ and ambient dimension $r$. These are equivalent to a block fit of the complement by [Cross rank](CROSS_RANK.md). Set $N=7^b$ and
$$
 H=r/d,\qquad p=\frac{1}{N^2d}\sum_{i,j}\operatorname{rank}(P_iP_j).
$$
For $J_n$ as in [Joint colors](JOINT_COLORS.md) and $D_n$ the maximum added set size, we obtain
$$
 \boxed{h(\overline{J_n})\le e^{o(n)} H^{n/b}\max(1,D_n p^{n/b}).} \tag{1}
$$
The error is for fixed $b$ and subexponential load. Here $h$ denotes fractional Haemers over the chosen field.

On any remaining vertex set choose a good half and an order as in (2) of Joint colors. Use blocks of length $b$ and pad a final short block by fixed zeros. Assign each word the tensor product of the corresponding projections, translating the next block independently and uniformly at each prefix node of the whole word tree. The first differing block preserves annihilation on strong edges. Put $m=\lceil n/b\rceil$. The resulting fit has block size $d^m$ and rank at most $r^m$. Its $(x,y)$ block rank equals the rank of the product of the two projections, by factoring each through its image.

After divergence the subsequent factors use independent uniform vertices for the two paths. Thus for divergence after $k$ letters the expected block rank divided by $d^m$ is at most $p^{m-k/b-1}$. For each good $y$ the expected sum down column $y$ over distinct added neighbors in the good half, normalized by $d^m$, is at most
$$
 B=e^{o(n)}\max(1,D_n p^{n/b})\ge1
$$
by the prefix bound and summation over blocks and incident sets. Choose a uniform upper estimate across stages. Independently retain each good vertex with probability $1/(4B)$. Conditional on retaining $y$, its expected normalized column cost among retained neighbors is at most $1/4$. Discard vertices with cost above $1/2$. Some realization keeps at least a $1/(16B)$ fraction of the remaining set.

On each kept column restrict its input to a subspace of dimension $\lceil d^m/2\rceil$ in the common kernel of its added neighbor blocks. Apply a left inverse of this inclusion at the corresponding row. This preserves identity diagonal and existing zeros, kills all required blocks and costs at most a factor two in rank ratio. Repeat on the remainder, using $O(nB)$ parts, and take a block diagonal fit across parts. This proves (1).

## The rate question

The inequality above gives $Hp\ge1$. Equality forces the diagonal model and $N/H\le\alpha(G^b)$ since each diagonal position is an independent set. Conversely translated indicators of a maximum code attain equality. For the target $R=7/\vartheta(G)$, a strict augmented lower bound $h(\overline{J_n})^{1/n}\ge R+\eta$ along an unbounded sequence with $D_n\le R^n e^{o(n)}$ would therefore require, **for every** block length and fit over that field,
$$
 \max(H^{1/b},R(Hp)^{1/b})\ge R+\eta .
$$
The fixed-size equality theorem does not settle whether both costs can approach their thresholds together with $Hp=e^{o(b)}$. This is a sufficient test for the transfer construction, not a converse to (1). The overlap inequality uses no positivity or graph assumptions. Pentagon codes, including nonlinear keyed ones, give equality in the diagonal case by translation. No complementary price in W32.3 or theta equality on Haemers graphs enters.

## Why subexponential overhead alone cannot round arbitrary graphs

Vary the dimension in the binary control of [G89](../G89.md). On the $2^{m-1}$ odd vectors $x\in\mathbb F_2^m$ join distinct vertices when $x^\top y=0$. Replace each vertex by a clique of $s$ copies with complete connections across edges. At copy $a$ use the rank-one idempotent
$$
 (xx^\top)\otimes(e_a e_a^\top)
$$
over $\mathbb F_2$. These annihilate on edges and $H=ms$. For $m\ge2$ even, each odd $x$ gives a nonconstant functional on the affine set of odd vectors, since it differs from both zero and the all-ones vector. Hence $p=1/(2s)$ and $Hp=m/2$.

Even the Lovász upper bound of this graph is at most $2^{m/2}$. On the original vertices use the negative Walsh matrix $-(-1)^{x^\top y}$, a symmetric theta dual witness with ones on the diagonal and nonedges. Its norm is at most $2^{m/2}$ by restriction from the full Walsh matrix. Forgetting copy labels preserves separation, so the bound survives the clique replacement.

Choose even $m=n\log_2 T+O(1)$, $s=\lceil(7/T)^n\rceil$, $T=\vartheta(C_7)$. Then the vertex count has root tending to seven, $H^{1/n}\to7/T$ and $(Hp)^{1/n}\to1$. Yet the independence number has upper root at most $\sqrt T$ instead of the root $T$ predicted by lossless rounding of $N/H$. These are varying graphs, **not** heptagon powers. A proof for $C_7^n$ must use more information than those rates alone.

Even matching the theta exponent does not suffice without additional structure. Take the disjoint union of the preceding graph and $\lceil T^n/9^k\rceil$ copies of $G_{27}^k$, $k=\lfloor n/10\rfloor$, where $G_{27}$ is the Schläfli complement of theta nine and Haemers bound seven as in [G91](../G91.md#adjudication). By theta additivity and multiplicativity the union now has theta root tending to $T$. Its independence number has upper root at most
$$
 \max(\sqrt T,T(7/9)^{1/10})<T
$$
by additivity of independence number on disjoint unions. Add a separate ambient summand of dimension $27^k$ and use distinct coordinate projections within each new copy, reusing the coordinates between copies. This does not change the root of $H$ since $27^{1/10}<7/T$. The new vertices have count $O(T^n 3^k)$ and contribute at most the square of their fraction to $p$, with zero cross terms to the original component. Since $3^{1/5}<7/T$, their contribution is exponentially smaller than $1/s$. This second example lacks transitivity. It makes no claim on the capacity of the disjoint union.
