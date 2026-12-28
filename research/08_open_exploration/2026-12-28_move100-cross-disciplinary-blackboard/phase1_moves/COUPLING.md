# Harmonics exclude every 49-point restriction of the square

[Board](MELODY.md#two-intervals-on-a-seven-by-seven-board) · [Exact arithmetic](../checks/coupling.py) · [Deletion certificates](../checks/deletion_dual.txt) · [Weighted certificate](../checks/weight_dual.txt)

**Theorem.** Let $G$ be the degree-22 graph in board coordinates, $t=T^3/7$. Every induced subgraph on at most 49 vertices of $G^{\boxtimes 2}$ has ordinary Lovász theta strictly below $t^2$. Consequently arbitrary nonlinear rules $b_i=f_i(a_i,a_{j(i)})$ on any subset of first strings have a uniform exponential rate gap below $t$, even with feedback, unbounded reuse of an input and different rules at each site.

B108's separate-function argument assumes the symbol at a site is fixed by that site's input. We drop that assumption. Unlike the [degree-26 face](../../2026-12-27_move98-quotient-fibers/FACE.md), the edge equations here leave eight nonconstant diagonal modes. The remaining harmonic is enough. This is a restriction theorem, with no change to either unrestricted capacity bound.

## The one-site marginal

Write $D$ for the closed conflict region and $K$ for the unit-diagonal dual obtained by summing the heptagon product weights over ternary lifts in [MELODY](MELODY.md). Thus $K$ is entrywise nonnegative, positive exactly on $D$ in difference coordinates. Its Fourier eigenvalues are products of $1+2\cos(2\pi j/7)/(2\cos(\pi/7))$ at $j=s,r-s,r+s$. Its row sum is $49/t$ and the positive frequencies are
$$A=\{(r,s): |s|,|r-s|,|r+s|\le2\}.$$
Absolute values here are circular. A primal $X$ is real PSD of trace one with zeros on distinct conflicts. For $n$ sites the slack $t^n K^{\otimes n}-J$ is PSD by Fourier diagonalization. At optimum $t^n$ this slack annihilates $X$, since its pairing is zero. Each column of $X$ therefore vanishes in Fourier coordinates on $A^n$ except at frequency zero.

An optimal primal on two sites contracts to an optimal one-site primal
$$Y_{u,v}=\sum_{s,r}K_{s,r}X_{(u,s),(v,r)}.$$
Positivity follows by factoring $K$ into rank-one terms. Conflict zeros and the formula $Y_{u,u}=\sum_s X_{(u,s),(u,s)}$ follow from the support of $K$. Its objective is $t$ because $J\otimes J\preceq t J\otimes K$ and the one-site upper bound is $t$.

Here are three facts about **any** such optimal $Y$.

1. Put $Z=(\mathbb F_7^2\setminus A)\cup\{0\}$. In a Fourier slice of difference $h\ne0$, both $k,h-k$ must belong to $Z$. Symmetry and reality equate the entries indexed by $k$ and $h-k$. For each nonzero $d\in D$ the Fourier transform in $x$ of $Y_{x+d,x}=0$ gives, after removing the common midpoint phase, a row with entries
$$2\cos(2\pi (k-4h)\cdot d/7).$$
Use one column per unordered pair and absorb the factor two for a fixed point into its unknown. Here $4$ is the inverse of two modulo seven. The diagonal uses the all-ones row up to scale. The checker appends that row and computes both ranks over the real cubic field by exact elimination. Only $h=(\pm1,\pm2),(\pm2,\pm2)$ increase rank. Thus for every fixed $a$
$$49Y_{(a,b),(a,b)}=1+U_a\cos(4\pi b/7)+V_a\sin(4\pi b/7).$$
No converse about these modes is needed.

2. At most one symbol has zero weight. Two zeros would delete their rows and columns by positivity. Translate their midpoint to zero and reflect axes to get $\pm p$ with $p\in\{0,1,2,3\}^2\setminus\{0\}$. For all 15 cases the checker constructs a positive definite matrix $5.216750 I-J+$ symmetric edge terms on the remaining points. Pairing with $Y$ would give $t<5.216750$, whereas $t>5.2167547$.

3. If the missing point is translated to zero, on the remaining 48 points the weighted certificate gives
$$5.2167187 I-J+0.001 E_{(0,2),(0,2)}+\text{ symmetric edge terms}\succ0.$$
Hence $49Y_{(0,\pm2),(0,\pm2)}>1.76$ by reflection. Both certificates use integer edge lists in the order generated in the checker. After clearing denominators it verifies positive leading minors by fraction-free elimination. The numerical search is unnecessary for replay.

## No supported row of an optimal primal can be nonnegative

Let $C_j(x)=\cos(2\pi jx/7)$. The polynomial
$$H(a,b)=2C_1(b)+16C_2(b)-16C_1(a)+22C_1(a)C_1(b)+5C_2(a)-28C_3(a)C_2(b)$$
uses only $A\setminus\{0\}$ and is strictly positive at zero and at every nonconflicting offset, checked in the cubic field. For any supported point $x$ of an optimal primal on $n\ge1$ sites, pair its row with
$$H(y_1-x_1)\prod_{i=2}^n K_{x_i,y_i}.$$
The pairing is zero by its Fourier support. Wherever the product is positive and the row is nonzero the first difference must be zero at the diagonal or a nonconflict off diagonal. The diagonal contributes strictly positively. Thus the row needs a negative entry. This argument works at every site and every power. It does not imply a uniform gap in capacity.

## Why 49 points fail

Assume an optimal two-site primal with at most 49 positive diagonal entries. Put $p_x=t^2 X_{xx}$, $c=t^2/49>0.555$. From $t^2 K^{\otimes2}X=JX$ on the diagonal and the conflict zeros we get $X\mathbf1=p$. Gram vectors $v_x$ for $X$ therefore satisfy
$\langle v_x,\sum v_y/t\rangle=p_x/t$ with a unit second vector. Orthogonality on edges gives $p_x\le1$ and $p_x+p_y\le1$ on distinct conflicts by Bessel. Also $K^{\otimes2}p=\mathbf1$ by applying the slack identity to $\mathbf1$.

Project to the first board. Each marginal mass $q_u=t^2Y_{uu}$ is a sum of the corresponding $p_x$. There are two cases.

* With 49 positive marginal masses the projection is bijective on support. Let $R$ be the largest amplitude of the seven sinusoids for $q$ (including the factor $c$). Then $\max p\ge c+0.9R$ by the nearest sample, $\min p\ge c-R$ and $R\le(1-c)/0.9$. Thus $\max p+\min p>1$, taking the minimum on support.
* With 48 masses translate the hole to zero. On $a=0$ the values are $c(1-\cos(4\pi b/7)+V\sin(4\pi b/7))$. At $b=\pm2$ their average exceeds $1.9c>1.05$. The larger one must split into two masses. These exhaust the only possible duplication. Both pieces exceed $0.05$ since neither exceeds one. The other peak is a singleton above $1.76c>0.97$ by the weighted certificate. That same certificate implies $|V|<(1.901-1.76)/0.433<0.326$. At the four other nonzero positions the normalized expression is at least $1-0.624-0.326(0.783)$ for the positive cosine, and at least $1-0.326$ for the negative cosine. Thus each mass exceeds $0.06$. On the other rows the amplitude bound above gives $p\ge c-(1-c)/0.9>0.06$. Again $\max p+\min p>1$.

A maximizer has no distinct conflict on support, hence has $p_x=1$ from $K^{\otimes2}p=\mathbf1$. Equality in the Gram projection gives $v_x=(\sum v_y)/t^2$, so $X_{xy}=p_y/t^2\ge0$ for every $y$. This contradicts the row polynomial. By compactness and finiteness there is one strict theta ceiling for all the restrictions in the theorem.

## From two boards to arbitrarily many

Draw an arrow $i\to j(i)$ only for an additional input, so outdegree is at most one. Extend partial rules arbitrarily. We bound theta on the allowed board strings using subadditivity on vertex partitions and multiplicativity on strong products. For subadditivity, split the Gram-vector sum by part, bound each norm by the square root of that part's theta times its trace contribution under the radical, and apply Cauchy–Schwarz. Dropping any dependencies merely enlarges the allowed set.

A site with its additional input fixed costs at most $r=2+\sqrt5$. The checker translates $f(0)$ to zero and partitions all $7^6$ possible rows into the minimum number of cliques by recursion. Exactly 68601 need three, 48796 need four and 252 need five. The latter have two isolates and five degree-two vertices, hence a pentagon and two isolates. Use $\vartheta(C_5)=\sqrt5$. Fixing just a site's first symbol leaves a clique, even if its second symbol is free.

Every disjoint triple of the following shapes costs strictly less than $t^3$ after dropping all dependencies except the indicated arrows.

* Two arrows into one site. Partition by the common input and pay $7r^2$.
* $i\to j\to k$ with three distinct sites. Fix the first symbol at $k$. A row at $j$ with at most four cliques can be partitioned into exactly four, including a singleton. The singleton fixes the input for $i$, so the cost per fixed symbol is at most $r+3t$. In the exceptional row separate the two isolates and the pentagon, giving at most $2r+\sqrt5\,t$. Both costs are below $t^3/7$ (use $t>5.2167547$, $\sqrt5<2.237$ and monotonicity of the differences). This includes directed triangles.

Weak components of size one cost at most $r$ and size two cost strictly less than $t^2$ by the square theorem, since two inputs give at most 49 distinct outputs including their inputs. Among the $N$ vertices in larger components take a maximal packing of $p$ disjoint triples of either shape. If $p\ge N/30$, multiplication gives a uniform exponential saving. Otherwise the induced remainder has components of size at most two, since any connected triple contains an incoming star or a directed path. Every remaining component touches a packed vertex, and at most $3p$ can be reached by arrows from packed vertices. At least $(N-3p)/2-3p>0.35N$ remaining vertices therefore read packed inputs. Fix all packed first symbols and use the row bound at these readers. Relative to $t^N$ the cost is at most
$$(7/t)^{0.1N}(r/t)^{0.35N},$$
exponentially small since $(7/t)^2(r/t)^7<1$. The fractions only separate two counting cases. This proves the uniform rate gap.

The same argument survives $o(m)$ exceptional sites with unrestricted rules. Drop their outgoing arrows and project them away after fixing their first symbols, paying at most $7^{o(m)}$. The remaining rules still have at most one other input.

**Consequence.** Any equality construction on this board must use at least two other first symbols at a positive fraction of positions in every representation by input subsets. This is only necessary. It says nothing against unrestricted dependence or the other quotient. The row polynomial also shows precisely where the finite proof needs more work for long blocks. It forbids an exactly nonnegative row at the optimum, while a rate approaching $t$ can have a ratio to $t^m$ tending to zero.

## A test for unrestricted constructions

The square theorem has a distributional consequence even when every site reads the entire input. Let $s<t^2$ be the maximum theta over the finite list of restrictions of size at most 49 and $\rho=s/t^2$. Choose a fixed $0<\delta<1/2$ so that
$$h(\delta)+(1-\delta)\log\rho<0,$$
where $h$ is binary entropy in nats. This is an existence statement. We have not evaluated the worst-case $s$.

Take **any** matching of $L$ pairs of positions and prescribe up to 49 joint symbols separately on each pair. For a code of size $M$, the fraction of words outside the prescriptions at at most $\delta L$ pairs is bounded by
$$\frac{t^m}{M}\sum_{j\le\delta L}\binom Lj\rho^{L-j}
\ \le\ \frac{t^m}{M}\exp\{L[h(\delta)+(1-\delta)\log\rho]\}.$$
Indeed, after specifying the exceptional pairs use the unrestricted product on them and the induced theta ceiling on each remaining pair. This calculation also tolerates a union of $\exp(o(m))$ different prescriptions and matchings, each with $L\ge\epsilon m$ for fixed $\epsilon>0$.

Consequently at rate $t$, under the uniform message law, after removing $o(m)$ positions **every pair** has mass greater than $\delta/2$ outside its 49 most likely symbols. Otherwise a maximal matching among violating pairs would have linear size on a subsequence (its endpoints form a vertex cover). On that matching the expected number of exceptions is at most $\delta L/2$, giving probability at least half of at most $\delta L$ exceptions by Markov, contradicting the exponential bound.

This detects concentrated pair laws. Pairwise dispersion alone does not ensure independence of entire words. In particular, it gives no license to assume a cheap conditioning variable that reduces the support.
