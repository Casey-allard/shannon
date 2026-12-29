# Plane compatibility and complementary rank

[Cross rank](CROSS_RANK.md) uses line defects and their simultaneous sums. B175 assumes scalar convolution. Here we retain arbitrary matrices and test whether different axis decompositions refer to common vertex spaces.

Let $G=C_7$, $m\ge2$, $B_m=\overline{G^m}$. Index binary cubes $a+\{0,1\}^m$ by anchors in $\mathbb Z_7^m$. Over any field use idempotents $Q_a$ of rank $2^m d$ in dimension $r$.

* On a coordinate line require $Q_i=R_i+R_{i+1}$ for idempotents annihilating their neighbors in both orders.
* On a coordinate plane require the 49 matrices to be the binary square sums of an array of 49 idempotents annihilating in both orders on strong edges of $G^2$. Each plane gets its own witness of arbitrary ranks.

**Exact criterion.** A block fit of $B_m$ of block size $d$ and rank at most $r$ exists iff such matrices pass every plane test. Every passing array has a unique decomposition as cube sums of rank-$d$ vertex idempotents annihilating on strong edges.

A fit gives vertex idempotents by [factorization](CROSS_RANK.md), padding the ambient space if necessary. Sum over the remaining binary positions to obtain plane witnesses. Conversely, factor each vertex idempotent as inclusion times retraction through its image and take all retraction-inclusion products to get a fit.

On a split line a vector in all images of $Q_i$ satisfies $R_i v+R_{i+1}v=v$, hence $R_i v=R_{i+2}v$. Oddness and adjacent annihilation force all these vectors and then $v$ to vanish. Two splittings differ by alternating matrices with image in this common intersection, proving uniqueness even in characteristic two.

Each plane induces both line splittings by summing pairs. At anchor $a$ the two pieces of each axis correspond to bits zero and one. Different axes' pieces commute because in their plane they sum subsets of the same four mutually annihilating idempotents. The products for all bit strings therefore decompose $Q_a$ into mutually annihilating idempotents. Changing anchor by $+e_j$ preserves the shared bit-one piece as the next bit-zero piece. Its product with any other selected axis piece is also preserved, being the same shared vertex in that plane witness. Multiplying these pair products proves equality of the full products. All anchors containing a vertex are connected by such changes in either direction. Thus the products define global $P_x$. Every strong edge lies in a cube. Finally
$$
 \prod_j(I+T_j)\operatorname{rank}P=2^m d\,\mathbf 1
$$
for coordinate shifts $T_j$. This integer identity can be inverted over the rationals by oddness, giving every rank $d$ regardless of the field.

## Sequential recognition

An independent reviewer supplied another exact test for given $Q$. In one fixed order split all lines of the next axis, replacing the array by the resulting pieces indexed by that vertex coordinate. Check zero common image on each such line and solve the linear equations
$$
 Q_i=R_i+R_{i+1},\qquad Q_kR_i=R_i=R_iQ_k\quad(k=i-1,i).
$$
Indeed $R_i-R_i^2=R_iR_{i+1}=R_{i+1}-R_{i+1}^2$ is constant with image in every $Q_i$, hence zero. The reverse product vanishes too. These steps are necessary by uniqueness and summation of a genuine decomposition. They suffice since two strong neighbors first differ at an axis where the previous coordinates agree and the later ones admit a shared cube. Their final pieces lie under annihilating neighbors on that line. The same rank argument applies. Finding the initial array remains nonlinear.

## Stripes and missing pairs

Partition the axes into $k$ nonempty groups. Even checking every line and every plane between different groups allows
$$
 r/d=2^m(7/4)^k .
$$
In characteristic two the witnesses even satisfy all linear summation identities from one common unrestricted matrix array.

For one group use seven diagonal positions indexed by $t\in\mathbb Z_7$ and write $s=t+\sum a_j$ over that group. Use entry $q(s)=1_{\{0,1,2,3\}}(s)$ and line piece $u(s)=1_{\{1,3\}}(s)$. Then $q(s)=u(s)+u(s+1)$ and consecutive pieces annihilate. Tensor the group matrices. Different groups split independently, giving the plane witnesses. Rank is $4^k$ in dimension $7^k$ before repetitions. Take $2^m$ copies and $d=4^k$. Within a repeated group the two axis splits coincide, so all mixed-bit products vanish. A plane witness would make every vertex a mixed-bit product in some square, impossible.

In characteristic two $A=I+T$ on functions of $s$ is invertible on the zero-sum subspace since its kernel consists of constants and seven is odd. Both $q,u$ have zero sum. For a group of size $b$ take diagonal entries $A^{-b}q$ and tensor across groups. Summing over all binary axes gives $Q$, leaving one axis unsummed gives the indicated line piece, and leaving two in distinct groups gives the specified plane pieces. No rank or idempotence condition is imposed on this primitive.

One group gives root tending to two. Groups of eleven for $11\mid m$ omit only ten partners per axis, a fraction $10/(m-1)$ of pairs, yet
$$
 2(7/4)^{1/11}<1+200/181<1+\sec(\pi/7)=7/\vartheta(G).
$$
The first inequality follows by powering. For the second, $2\cos(\pi/7)$ is the root above $\sqrt3$ of $x^3-x^2-2x+1$, increasing there and positive at $181/100$.

This excludes deriving the [required rate](DOMINATION.md) from those relaxed tests. Every plane or differently arranged subsets remain available. The exact gluing argument also applies to the pentagon by oddness and preserves diagonal constructions including nonlinear keyed codes. The stripe example is specific to the stated alphabet and relaxation. Neither argument assumes a product price at W32.3 or theta equality on Haemers graphs.
