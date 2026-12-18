# Exact classification of the two-word handle test

There are exactly three types of word pairs for which conditioning on both words improves the standard heptagon product-vector bound. Write a pair's circular coordinate distances, discard zeros and ignore order. The three exceptions are **$(2)$, $(3)$ and $(1,3)$**. Each saves at least $3/100$ from the real-valued Lovász bound, independently of the number of coordinates on which the words agree. Every other distinguishable pair saves exactly zero, even if one optimizes an arbitrary positive mixture of handles after seeing the pair. Keeping one marked word also saves exactly zero.

There is a finite integer consequence. In dimension 14 any code containing an exceptional pair has at most **19,573,093** words. The ordinary integer Lovász bound is 19,573,094. Whether the larger integer can occur in a code without such pairs remains open here. In fact the natural strengthened graph that forbids all of them still has Schrijver theta-prime exactly $\vartheta(C_7)^n$ for **every $n\ge4$**. Thus the ordinary two-point semidefinite program, including nonnegative pair entries, cannot finish this finite dichotomy.

## What is optimized

Let $a=(2\cos(\pi/7))^{-1}$, $T=7/(1+2a)$, and $G=I+aA(C_7)$. Choose real unit vectors with this Gram matrix. Their $n$-fold products $v_x$ have Gram matrix $G_n=G^{\otimes n}$; a pair of distinguishable words gives orthogonal vectors. The common handle $h_n=(\sum_jv_j/(1+2a))^{\otimes n}$ (using letter vectors inside the parentheses) has all word correlations one and squared norm $T^n$.

For a marked independent family $R$ let $S$ be the words distinguishable from *every* word of $R$. Define

$$U(R)=|R|+\min_{Q\succeq 0}\{\operatorname{tr}Q: v_x^*Qv_x\ge1\quad(x\in S)\}.$$

Bessel's inequality proves $|C|\le U(R)$ whenever $R\subseteq C$. The definition allows an arbitrary positive combination of squared, unequal, root-adaptive handles on the fixed product vectors. A new representation of the residual graph is a different optimization. Always $U(R)\le T^n$: the single residual handle $h_n-\sum_{r\in R}v_r$ realizes this bound since the marked vectors are mutually orthogonal and each has unit correlation with $h_n$.

Suppose $p$ on physical words satisfies $p\ge0$, $G_np=\mathbf1$, and $p(r)=1$ for $r\in R$. At any marked site the unit diagonal already contributes one. All other words confusable with that site must therefore have zero mass. Summing the equations gives $\sum p=T^n$. Furthermore

$$\sum_x p(x)v_xv_x^*\preceq I.$$

Indeed its nonzero eigenvalues are those of $\operatorname{diag}(\sqrt p)G_n\operatorname{diag}(\sqrt p)$ on the positive support. The latter matrix is entrywise nonnegative and has positive eigenvector $\sqrt p$ of eigenvalue one; conjugating by its entries yields a matrix of row sums one. For any feasible $Q$, the dual mass on $S$ gives $\operatorname{tr}Q\ge\sum_{x\in S}p(x)=T^n-|R|$. Hence **such a $p$ proves $U(R)=T^n$**.

For one marked letter $r$, take $F_r(j)=[c+\cos(6\pi(j-r)/7)]/(1+c)$ where $c=\cos(\pi/7)$. This is nonnegative, equals one at $r$, and vanishes at its two neighbors. Its Fourier support lies at $0,\pm3$. The nonconstant modes are killed by $G$ and the constant term gives $GF_r=\mathbf1$. Products give the certificate for a single marked word in every dimension.

## The five small positive certificates solve all other word pairs

Take marked words $0,t$. Exact nonnegative solutions of $G_dp=\mathbf1$ with $p(0)=p(t)=1$ are provided for the five distance patterns

$$ (1,2),\quad (2,2),\quad (2,3),\quad (3,3),\quad (1,1,3). $$

The [certificate file](pair_certificates.json) lists the cubic-field values on orbits under coordinate permutations preserving $t$ and the anchor interchange $x\mapsto t-x$. The independent checker expands every orbit, checks its sign, then convolves every physical row exactly. It uses $a^3=2a^2+a-1$; no numerical optimization is needed to replay the result. The original solutions were found by a symmetric nonnegative linear program and recovered over this cubic field.

If a pair contains one of those patterns in any subcollection of coordinates, the certificate can be extended while prescribing **arbitrary** extra coordinates for both marked words. Given their projected certificate $p(x)$, choose a map $b(x)$ into the new physical coordinates whose values at the two distinct projected roots are the required extra words. Use $p(x)\,F_{b(x)}(y)$, with $F$ the translated product one-word certificate. Convolving in $y$ first returns $p(x)$ at every $y$, so convolving in $x$ gives one everywhere. Both prescribed roots have mass one. Signs, translations and coordinate permutations give the general case. A distinguishable pair either has two coordinates at distance at least two, or exactly one. In the latter case the location of the remaining distance-one coordinates either supplies $(1,2)$ or $(1,1,3)$, or it leaves one of the three exceptional patterns listed above.

## The exceptional cases and the dimension-14 bound

For distances $(2)$ the residual consists of adjacent letters 4 and 5. The handle $(v_4+v_5)/(1+a)$ has squared norm $2/(1+a)$. For $(3)$ just letter 5 remains. Including both roots gives bounds $2+2/(1+a)$ and 3, respectively. For $(1,3)$ in the square, there are 31 residual words. The [checker](check.py) specifies a positive rational combination of 15 of their vectors, verifies all 31 handle correlations are at least one, and verifies that the squared norm plus two is less than $T^2-3/100$. The first two base cases also save at least $3/100$.

If $r,s$ have a common tail $z$ and $h'$ is a working residual handle on their $d$ active coordinates, use

$$h'\otimes v_z+h_d\otimes(h_m-v_z)$$

on the $d+m$ axes. For a residual word $(x,y)$ the correlation is $G_m(z,y)\langle h',v_x\rangle+1-G_m(z,y)$. When the coefficient $G_m(z,y)$ is positive, $x$ must be distinguishable from both active roots, so this correlation is at least one. When it vanishes the correlation is one. The tail factors $v_z$ and $h_m-v_z$ are orthogonal, so the squared norm is $\|h'\|^2+T^d(T^m-1)$. The same absolute improvement therefore holds in every dimension. Exact rational isolation of $a$ gives $19\,573\,094<T^{14}<19\,573\,094+3/100$, proving the conditional integer decrement.

## Forbidding all exceptions still attains the full two-point bound

Let $D_n$ be the graph on $\mathbb Z_7^n$ obtained from physical confusability by adding the three exceptional distance types as edges. For $n=4,5,6,7$, the [spectral certificates](exception_free_certificates.json) give an even probability law on the dual group with mass $(1+2a)^{-n}$ at frequency zero. Its inverse characteristic function $f$ satisfies $f(0)=1$, $f(x)\ge0$ everywhere, and $f(x)=0$ on every nonzero difference that is an edge of $D_n$. Hence $X_{uv}=f(u-v)/7^n$ is an entrywise nonnegative positive semidefinite theta-prime matrix of trace one. Its objective is $7^n/(1+2a)^n=T^n$. Monotonicity under adding edges and $\vartheta(C_7^{\boxtimes n})=T^n$ give equality.

The packet assigns total mass to each signed coordinate-permutation orbit of frequencies, before dividing by $(1+2a)^n$; the zero-frequency mass is initially one. To check signs and zeros for every physical difference orbit, multiply the single-coordinate polynomials $1+\sum_{j=1}^3 2\cos(2\pi k j/7)X_j$ across a frequency word $k$. The coefficient at $(m_1,m_2,m_3)$ is the sum of characters over the physical orbit with these counts of distances 1, 2, 3. Orbit averaging is symmetric between the two arguments. Thus summing the coefficients with the specified masses gives the correct sign and vanishing after division by the positive physical orbit size. All computations take place in $\mathbb Q(a)$.

The pointwise product of such kernels on independent blocks stays positive semidefinite and nonnegative. A nonzero ordinary physical edge has a nonzero physical-edge restriction to some block. For an exceptional difference, its unique distinguishing coordinate lies in a block where the restriction is still exceptional, with or without the additional distance-one coordinate. The product vanishes there. Every integer $n\ge4$ is a sum of block sizes from 4 through 7, so $\vartheta'(D_n)=\vartheta(D_n)=T^n$ throughout this range. This particular graph family need not be multiplicative; the stated direction follows from the explicit kernels.

There is also a direct obstruction at the level of genuine codes. The archived guard construction selects sequences approaching the true physical capacity with minimum Hamming distance greater than any prescribed sublinear quantity. Such sequences avoid all three exceptions and every two-word fixed-frame handle bound on them equals $T^n$. The open finite question is whether an **exact maximizer** at a chosen dimension, such as 14, must contain an exceptional pair, or whether stronger integrality information rules out its high cardinality in $D_n$. The single-root theorem refines the earlier asymptotic bound based on the size of a deleted neighborhood. It gives exact equality for each dimension and for the complete family of positive handle mixtures on the fixed frame. [Guard selection](../CYCLE3_KEYED_SELECTION.md) · [Earlier deletion obstruction](../../../../02_discovery_stages/stage23/cycle2/wedge_d_c2.md) · [Mixed finite catalyst](../../synth/mixed54/README.md)

Run `python3 -B check.py` in this directory. The replay uses only the Python standard library and the two JSON packets.
