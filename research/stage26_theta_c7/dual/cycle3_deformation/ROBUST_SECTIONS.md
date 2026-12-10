# How many coordinate erasures a section can detect

For two physical words write $s(x,y)$ for the number of coordinates whose circular distance is at least two. Words are distinguishable exactly when $s>0$. In a code of minimum $s>b$, puncturing any $b$ coordinates is injective and preserves independence. Equivalently, for every prefix of at most $b$ coordinates and every clique in the remaining coordinates, the physical section over that clique has size at most one. Indeed two confusable suffixes extend to a common binary cube, coordinate by coordinate.

## Erasing all small sections without changing the limiting rate

Fix any prescribed integer function $b(N)=o(N)$. Every sequence of independent codes of limiting rate $r$ has a replacement sequence, of possibly different block lengths $N$, of the same limiting rate with minimum $s>b(N)$. In particular, even a section deliberately selected around a known root cannot detect any pair on these blocks. This statement concerns sequences selected for rate. The replacement does not in general maximize its individual finite power.

The short rate-only construction uses an ordinary outer Hamming code. For an inner physical code $I$ of length $m$ and size $q$, concatenate $t$ codewords according to a $q$-ary outer code with minimum Hamming distance greater than $b(mt)$. Each differing block supplies a physically distinguishing coordinate. Greedy deletion in the $q$-ary Hamming graph retains at least

$$q^t\bigg/\sum_{j=0}^{b(mt)}\binom tj(q-1)^j$$

outer words. For fixed $m,q\ge2$, the denominator is $\exp(o(t))$. Taking $t$ sufficiently large for each successive inner code yields the claimed rate. A sequence of singletons is immediate.

There is also a linear embedding preserving the original normalized additive energy through the extra coordinates. This matters for excluding mandatory low-energy section witnesses. For fixed $m$ and large $t$ set $\beta=\max(1,\max_{mt\le N\le2mt}b(N))$, so $\beta=o(t)$. Let

$$L=\sum_{j=0}^\beta\binom tj(7^m-1)^j,\qquad h=\lceil4\log_7 L+8\beta+\sqrt{mt}\rceil.$$

For fixed $m$, $h=o(mt)$ since $\log L=O(\beta m+\beta\log(et/\beta))$. Take a random linear map $B:\mathbb F_7^{mt}\to\mathbb F_7^h$. There is a choice for which every nonzero input supported on at most $\beta$ inner blocks has more than $\beta$ nonzero output symbols. For each such input the output is uniform. The probability of any failure is at most

$$L\,7^{-h}\sum_{j=0}^\beta\binom hj6^j
 \le (2\,6^{1/8}/7^{3/4})^h<1.$$

On input $w\in I^t$ use the word $(w,Bw,2Bw)$. Any nonzero field difference $u$ yields a physically separating coordinate in $(u,2u)$, since $u=\pm1$ gives $2u=\pm2$. Two inputs differing in more than $\beta$ inner blocks already have that many separators in the payload. Other unequal inputs get more than $\beta$ separators from checks. The final length $N=mt+2h$ lies between $mt$ and $2mt$ for sufficiently large $t$, so the distance exceeds the prescribed $b(N)$. This systematic linear map is injective on the ambient group. Thus the normalized ordered additive energy $E/|I|^3$ of the final code is exactly $(E(I)/|I|^3)^t$. Take $t$ large enough along the inner sequence that $h/(mt)\to0$ to preserve both limiting exponents.

As an entropy consequence, choose a uniform occupied unit cell $Y=X+U$ with $X$ uniform on the replacement code and $U$ uniform on $\{0,1\}^N$, independently. For each $|B|\le b$, $Y_{B^c}$ fixes the entire codeword, because its suffix cube can belong to only one physical center. Hence $H(Y_B\mid Y_{B^c})=|B|\log2$. On every partition into such blocks the dual total correlation $H(Y)-\sum_B H(Y_B\mid Y_{B^c})$ is exactly $\log |I_{\rm final}|$.

## What remains visible under conditioning

For an arbitrary independent $I$ of size $M$ and a fixed set $B$ of $b$ coordinates, define $d_B(x)$ as the number of other codewords whose suffix on $B^c$ is confusable with the suffix of $x$. The relation defines a graph on the codewords. Any independent subset in that graph punctures injectively onto an independent set in $C_7^{\boxtimes(n-b)}$. A random ordering picks a vertex earlier than all its neighbors with probability $1/(1+d_B(x))$, and the selected vertices are independent. Thus

$$\mathbb E_{x\in I}\frac1{1+d_B(x)}\le\frac{\alpha_{n-b}}M,\qquad
 \Pr(d_B(x)\le D)\le(D+1)\frac{\alpha_{n-b}}M.$$

For a strict finite record with $r_n=\alpha_n^{1/n}$ the ratio is at most $r_n^{-b}$, with $\alpha_0=1$. For any capacity-rate sequence, write $\Delta_n=n\log\Theta-\log M=o(n)$. For each fixed choice of $B$ of size $b$, the ratio is at most $\exp(\Delta_n-b\log\Theta)$. Thus on blocks with $b\to\infty$ and $\Delta_n=o(b)$, for any fixed $\eta>0$ a uniform root has at least $\exp((\log\Theta-\eta)b)$ available partners except with probability tending to zero. These partners can require different containing cliques. The roots with many partners may differ with $B$.

For a single physical suffix clique, choose a uniform codeword then a uniform binary suffix clique containing it. If the resulting section has size $S$, its distribution on cliques weights each clique by its section size. There are $7^{n-b}$ binary cliques and total incidence $M2^{n-b}$. Consequently $\Pr(S\le K)\le K(7/2)^{n-b}/M$. This exposes large actual sections on sufficiently extensive blocks. On the other hand, if *every* section on blocks of size $b$ has size at most one, the puncturing argument directly gives $M\le\Theta^{n-b}$. Erasure resistance on a positive fraction of coordinates incurs a positive rate penalty.

One guard-stable statistic counts all possible partners over random erasures. For $0<p<1$ put $Z_I(p)=M^{-1}\sum_{x,y\in I}p^{s(x,y)}$. This multiplies under Cartesian products and changes by a factor between $p^h$ and $1$ when a systematic $h$-symbol header is appended to every word without changing cardinality. Independently erase each coordinate with probability $p$. A pair stays in the same candidate-partner graph with probability $p^{s(x,y)}$. Jensen's inequality in the preceding reciprocal-degree bound gives

$$Z_I(p)=\mathbb E_B\mathbb E_x[1+d_B(x)]
 \ge \frac{M}{\vartheta^n}(1-p+p\vartheta)^n,$$

where $\vartheta=\vartheta(C_7)$ and $\alpha_k\le\vartheta^k$. The familiar ten-word square $\{(\lfloor7j/10\rfloor,\lfloor21j/10\rfloor)\bmod7:0\le j<10\}$ already defeats the reverse pointwise bound at $p=1/2$. Its ordered separator counts for $s=0,1,2$ are $(10,64,26)$, so $Z(1/2)=97/20>((1+\vartheta)/2)^2$ since $\vartheta<10/3$. The violation persists exponentially under products. A useful converse has to join partner counts to the geometry of their simultaneous sections, or estimate them in a more restricted class.
