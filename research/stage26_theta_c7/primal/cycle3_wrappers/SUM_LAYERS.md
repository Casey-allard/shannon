# A seven-letter checksum and the message cubes in its sum layers

Write $\sigma(x)=\sum_{i=1}^7 x_i\bmod 7$. A deterministic wrapper $x_7=-\sum_{i=1}^6x_i+c$ places every word in the layer $\sigma=c$. Allowing several values of $\sigma$ permits different offsets for different payloads. The following upper bounds even allow arbitrary independent sets in the specified layers, without requiring deterministic encoding.

## Counting the cells

An independent set gives disjoint unit-cell boxes $x+\{0,1\}^7$ in $\mathbb Z_7^7$. For every word with sum $c$, precisely $\binom73=35$ of its cells have sum $c+3$. That layer contains $7^6$ cells. Hence at most $\lfloor 7^6/35\rfloor=3361$ words have the same sum. This geometric counting argument already excludes a seven-letter improvement from an ordinary fixed checksum.

## A weighted count on one or two layers

Take $t=5549581/10^7$. On one heptagon let $k(0)=1$, $k(1)=k(-1)=t$ and give other differences weight zero. The matrix $k(x-y)$ is positive semidefinite. Its smallest eigenvalue is $1-2t\cos(\pi/7)>0$. Indeed $a=1/(2\cos(\pi/7))$ is a root of $1-z-2z^2+z^3$ in $(1/2,\,1/\sqrt3)$, by the heptagon cosine polynomial. The cubic decreases on $[1/2,3/5]$ and has positive value at $t$.

The matrix $K(x,y)=\prod_i k(x_i-y_i)$ is positive semidefinite by tensor product. Restrict it to a single layer or the union of two layers at circular spacing $d$. Write

$$S_j=\sum_{\delta\in\{-1,0,1\}^7,\ \sigma(\delta)=j} t^{|\operatorname{supp}\delta|}.$$

On a single layer the row sum is $S_0$. On two layers it is $S_0+S_d$ at every vertex, using $S_d=S_{-d}$. For an independent set of size $M$, its indicator $v$ satisfies $v^TKv=M$, since only the diagonal survives. Projecting $v$ onto the constant vector gives $M\ge sM^2/N$ when the restriction has $N$ vertices and row sum $s$. In particular

$$S_0=1+42t^2+210t^4+140t^6+2t^7,\qquad
M\le\frac{7^6}{S_0}<3098.$$

| Allowed sums in each seven-coordinate block | Real upper bound, rounded up to six places | Integer upper bound for one block |
|---|---:|---:|
| One sum | 3097.994659 | 3097 |
| Two sums at distance 1 | 3284.791194 | 3284 |
| Two sums at distance 2 | 3794.599556 | 3794 |
| Two sums at distance 3 | 4327.556935 | 4327 |

All table entries follow by rational arithmetic. A separate four-character dual certificate proves that at the limiting weight $1/(2\cos(\pi/7))$ this is the exact Lovász number of the one-sum graph. All maximum-size linear subcodes there have 2401 words and belong to four planar parity classes. [Exact checksum theta](CHECKSUM_THETA.md) · [Linear classification](PLANAR_CHECKS.md) For a joint code over $b$ such blocks, tensor the restricted kernels. The real upper bounds multiply even when the encoder couples its choices across block boundaries. For example fixed-sum blocks have per-use root rate at most $(7^6/S_0)^{1/7}<3.153014$.

The distance-two upper bound also holds for **three consecutive sums**. Let $w$ be a probability distribution uniform over the two extreme layers, with zero on the middle layer. On either extreme, $Kw$ has constant value $c=(S_0+S_2)/(2\cdot7^6)$, and on the middle it has value $S_1/7^6\ge c$, as the rational checker verifies. We have $w^TKw=c$. For the indicator $v$ of an independent set, Cauchy–Schwarz in the positive kernel gives $M=v^TKv\ge(v^TKw)^2/c\ge cM^2$. Tensoring $w$ proves the joint-block extension.

There is a quantitative target for a search on the two surviving layers at distance three. A 3904-message code there must put **at least 932 messages in each layer**. With sizes $a,b$, average the indicator of the code under translations of the zero-sum subgroup. The squared kernel norm decreases by convexity. The averaged indicator now takes values $a/7^6,b/7^6$, so

$$7^6(a+b)\ge S_0(a^2+b^2)+2S_3ab.$$

For $a+b=3904$ this inequality fails at the smaller size $a=931$ and at all more imbalanced splits. A larger code contains a 3904-word subcode, so both layers must still have at least 932. The test specifies how large both branches of a proposed wrapper must be.

The same translation averaging yields a constraint on an **unrestricted** code in $7b$ uses. Let $p_s$ be the fraction of codewords with block sums $s\in\mathbb Z_7^b$. All inter-layer kernel entries are nonnegative, so keeping the terms with equal sum vectors gives

$$M\sum_s p_s^2\le (7^6/S_0)^b.$$

Indeed every single sum vector defines a translated product of the zero layers, giving the stronger $M\max_s p_s\le (7^6/S_0)^b$ directly from the product bound. At the present lower-bound rate, the aggregate collision entropy $-\log_2\sum_s p_s^2$ must therefore exceed $0.33339\,b$ bits. This is an extensive necessary condition on how an arbitrary encoder distributes its block sums. Obtaining an upper bound on that distribution from physical separation would require another argument.

The independently verified current witness requires at least 3904 words in seven uses to improve its lower endpoint. Consequently a single sum or a choice between two sums at distance one or two cannot supply the improvement, even under joint block encoding when each block has the same restriction. Two complementary offsets at distance three survive this test. A construction or a stronger converse is needed to decide that case. This conclusion concerns the signed sum after a choice of cycle orientation in each coordinate. The full channel permits arbitrary word sums and arbitrary nonlinear checks. [Exact rational replay](check_sums.py) · [Physical capacity benchmark](../mixed700/README.md)

## One global sum preserves the exact capacity

Changing the spacing between checks changes the conclusion. Let $A_n$ be the largest independent set among words of length $n$ whose total sum is zero. Partition an optimal unrestricted code by its seven possible sums. The largest part retains at least $\lceil\alpha(C_7^{\boxtimes n})/7\rceil$ words. Translate a single coordinate by the negative of that part's sum. Translation preserves the physical channel and sends the entire part to the zero layer. Thus

$$\frac{\alpha(C_7^{\boxtimes n})}{7}\le A_n\le\alpha(C_7^{\boxtimes n}),\qquad
\lim_{n\to\infty} A_n^{1/n}=\Theta(C_7).$$

The last symbol of every retained word is determined by its prefix. The sum constraint costs at most $\log_2 7$ bits over the whole growing codeword. The seven-use cap above quantifies the different cost of imposing a fresh local sum at positions 7, 14, 21 and so forth. This reduction expresses the unrestricted asymptotic problem exactly through a sequence of systematic wrap codes. Determining their optimal cardinality as the block length grows still requires a capacity argument.

For a finite block of width $n$, the same kernel gives $A_n\le7^{n-1}/u_n(0)$, where $u_0(j)=\mathbf1_{j=0}$ and $u_{n+1}(j)=u_n(j)+t(u_n(j-1)+u_n(j+1))$ on the seven-cycle. Exact rational comparison excludes every width from one through ten as a fixed-checksum block for beating the current rate. The first width this test leaves open is eleven. The real per-use upper bounds are approximately $3.252327$ at width ten, $3.269015$ at eleven and $3.297094$ at fourteen. One checksum spanning fourteen positions therefore passes this necessary test, while two separate seven-symbol checks are excluded.

For one prescribed checksum, a four-character dual certificate now proves that the exact tensor kernel at $a=(2\cos(\pi/7))^{-1}$ attains the **native Lovász number** of the induced graph. Thus the SDP optimum on that layer is exactly $7^6/(1+42a^2+210a^4+140a^6+2a^7)$. [Exact proof and four-character packet](CHECKSUM_THETA.md)
