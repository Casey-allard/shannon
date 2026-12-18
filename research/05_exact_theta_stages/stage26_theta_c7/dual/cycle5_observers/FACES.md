# The first overload in a six-plus-one parity block

Fix a physical location $y\in\mathbb Z_7^n$. A codeword $x$ contributes to its reading if each $x_i-y_i$ is $0$, $1$ or $-1$. Its contribution is $a^h$, where $h$ counts its nonzero offsets and $0<a\le1$. The Lovász product representation has $a=(2\cos(\pi/7))^{-1}$. A reading above one then supplies a strict improvement to the bound obtained after marking these codewords. [Handle inequality](../cycle4_upper/COLLECTIVE.md)

Among all physical codes in which every distinct pair has **at least two distinguishing coordinates**, the largest possible reading at any single observer is exactly

$$\max\left(1,\frac{(2a)^n}{2}\right),\qquad n\ge1.$$

At the Lovász weight the first overload in this class occurs in **seven coordinates**. Use six binary payload bits and set the seventh bit to their XOR. Send each bit as one of the opposite signed letters $-1,+1$ around the physical origin. This gives 64 independent words. Every pair differs in an even positive number of positions and each such bit difference is physically distinguishing. At the origin the combined reading is $64a^7>1$. For six or fewer positions every code with two separating coordinates per pair has reading at most one, irrespective of how the symbols were encoded. This is a sharp threshold for a geometric observation; the 64 messages give a small illustrative code.

The threshold depends on the physical separation requirement. With only one separating coordinate required, the three words $(1,0,0),(-1,1,0),(-1,-1,1)$ already have origin reading $a+a^2+a^3>1$. Their three nonzero distance patterns are $(1,2),(1,1,2),(1,2)$ up to reordering. Each pair separately admits the full Lovász completion. In dimensions one and two no family in which every pair admits that completion can overload an observer. To see this in the square, the touching codewords correspond to disjoint subfaces of a binary square. A whole square leaves no other face. Two parallel half-squares, or two adjacent point corners, are twins with the forbidden single-distance-two pattern. Two perpendicular halves intersect. With one half there is room for at most one allowed corner, and with only corners at most two opposite corners. Their largest readings are $a+a^2<1$ and $2a^2<1$. The same reasoning on an edge handles dimension one. The inequalities follow from $11/20<a<14/25$.

## Counting faces and their edges

Associate a sign-cube face $F_x\subseteq\{-1,+1\}^n$ to every contributing codeword. A nonzero offset fixes the sign and a zero offset leaves that sign free. A face with $h$ fixed signs has size $2^{n-h}$. The minimum Hamming distance between two such faces is exactly the number of their opposing fixed signs. Those are precisely the distinguishing positions of the two contributing words. Every family of these faces at the required distances gives physical words with the same readings.

Suppose this distance is at least two. The faces are disjoint, and all $h2^{n-h}$ edges leaving a face enter the complement of their union. A complementary vertex receives at most $n$ edges. Adding the sizes of the faces gives

$$\sum_x 2^{-h_x}(1+h_x/n)\le1.$$

Thus the reading is at most $\max_{0\le h\le n}(2a)^h/(1+h/n)$. The log of this last expression is convex in $h$, so its maximum occurs at an endpoint. A single word at the observer realizes the first endpoint. All even-parity sign words realize the second, proving equality. To check the first dimension exactly, let $c=\cos(\pi/7)$. The polynomial $8c^3-4c^2-4c+1$ and its increasing branch above $\sqrt3/2$ give $9/10<c<901/1000$. Hence $2c^6>1>2c^7$.

## Higher separator distances

Write $V_h(t)=\sum_{j=0}^t\binom hj$ and use zero for binomial coefficients beyond $h$. For $1\le d\le n$, if each distinct pair has at least $d$ separating positions, then its reading is at most

| Separation requirement | Upper bound |
| --- | --- |
| $d=2t+1$ | $\max\{1,(2a)^n/V_n(t)\}$ |
| $d=2t+2$ | $\max\{1,(2a)^n/[2V_{n-1}(t)]\}$ |

For the odd requirement the radius-$t$ Hamming neighborhoods of the faces are disjoint. A codimension-$h$ face covers $2^{n-h}V_h(t)$ corners after enlargement. For the even requirement the enlarged sets are also nonadjacent. There are $2^{n-h}(t+1)\binom h{t+1}$ edges leaving the enlarged face. Counting the receiving edges adds $(t+1)\binom h{t+1}/n$ to its factor $V_h(t)$. Call the corresponding factor $W_h$. In the even case $W_n=2V_{n-1}(t)$ by Pascal's identity.

For both bounds the maximization of $(2a)^h/W_h$ again reduces to the two endpoints. Indeed $W_h=\sum_k\binom hk b_k$, with $b_k=1$ for $0\le k\le t$, $b_{t+1}$ equal to zero or $(t+1)/n$, and later terms zero. On positive $b_k$, the ratios $b_{k+1}/b_k$ decrease weakly. Pascal gives $W_{h+1}/W_h=1+\mathbb E_h[b_{k+1}/b_k]$ under masses proportional to $\binom hk b_k$. In passing from $h$ to $h+1$, the likelihood ratio is proportional to $(h+1)/(h+1-k)$, increasing in $k$, with any new support point at the right. The expectation of the decreasing ratios therefore decreases. This proves log-concavity of $W_h$ and the endpoint maximum. If $d>n$ only a singleton can occur.

A binary perfect code of distance $2t+1$ attains the second term in the odd bound when its Hamming balls tile the cube. Extending such a perfect code of length $n-1$ by a parity bit similarly attains the second term for distance $2t+2$. For other parameters these formulas are upper bounds. In particular the 63-bit Hamming code in the preceding cycle's many-word counterexample attains the maximal possible reading at minimum separation three for its dimension and Lovász weight. [Earlier 63-bit construction](../cycle4_upper/COLLECTIVE.md)

## Relation to binary box codes

Langberg, Schwartz and Tamo call a coordinate with an assigned sign *protected* and allow an unprotected position to take either value. Their box distance counts disagreements at positions protected in both words. Under the translation above this is exactly the physical separator count within a shared observation. Their length parameter averages the number of protected entries. Here the ambient dimension is fixed and the quantity optimized is the sum of the exponential weights $a^h$. The radius-neighborhood argument uses the same binary box geometry. The endpoint optimization and the six-plus-one consequence are proved above. [*Bounds on Box Codes*, version 1, definitions and section II](https://arxiv.org/html/2501.05593v1)

[Finite replay of the three-word and parity examples](check_faces.py)

## Seven observed words with one separating coordinate per pair

Suppose exactly $m\ge2$ words are visible at one observer and **every pair separates in exactly one coordinate**. They can be realized in $n$ coordinates if and only if $n\ge m-1$. For $1/2<a<1$ and every such $n$, their maximum total reading is

$$
 (2^{d+1}-m)a^d+(2m-2^{d+1})a^{d+1},\qquad d=\lfloor\log_2m\rfloor .
$$

In particular, seven such words require **six** physical coordinates. Their sharp reading there is $a^2+6a^3$. Seven words can be visible in three coordinates if some pairs have additional separators. For example, take any seven of the eight sign vectors. This gives a finite distinction between the number of physical coordinates and the number of bits needed to index the words.

To see the dimension threshold, each coordinate supplies the complete bipartite graph between the plus words and the minus words. These graphs partition the edges of the complete graph on the $m$ words. The Graham–Pollak dimension argument is short. If $n<m-1$, there is a nonzero real vector $v$ on the words with $\sum_i v_i=0$ and zero sum on the plus side of every coordinate. Summing $v_i v_j$ over the edges of each bipartite graph gives zero. Summing over all unordered pairs of words instead gives $-\frac12\sum_i v_i^2<0$, a contradiction.

For the upper reading, let $h_i$ be the number of fixed signs on each word's face. Put $t_i=2^{-h_i}$ and $\lambda=-\log_2 a$. The disjoint faces give $\sum_i t_i\le1$. The reading is $\sum_i t_i^\lambda$, with $0<\lambda<1$. On the possible dyadic values of $t_i$, the line through the graph at $2^{-d}$ and $2^{-d-1}$ is an upper bound by concavity: no dyadic value lies strictly between these two points. This line has positive slope. The resulting sum of upper bounds is attained by taking $2^{d+1}-m$ terms at $2^{-d}$ and the remaining $2m-2^{d+1}$ at $2^{-d-1}$.

Start with a complete binary tree of depth $d$ and split $m-2^d$ of its leaves once more. Give each of its $m-1$ internal nodes its own coordinate. A leaf-word takes the sign of its own turn along its root-to-leaf path and takes the value zero at all other coordinates. Two paths turn oppositely at exactly their last common node. Their words are visible at the origin and have exactly one separator. This attains the reading and dimension bounds together. [Triple separator masks and physical counts](TRIPLE_MASKS.md)

The sharp reading is also attained in three coordinates if additional separators are permitted. One word fixes two signs and leaves the third free. Its face is an edge of the sign cube. Use the six remaining corners as the other words. Among seven physical words jointly visible in three coordinates, **at least ten of the 21 pairs must have two or more separators**, and at least two pairs must have three. Indeed seven disjoint nonempty faces fit in the eight corners in only two ways up to symmetry. Seven corners give counts $(9,9,3)$ of pairs with one, two, three separators. One edge and six remaining corners give $(11,8,2)$. This is an exact finite obstruction to representing all 21 decisions by a single differing sign per pair. [Enumeration at a fixed observer](check_faces.py)
