# Every assignment of separating coordinates must use almost every letter

The [common umbrella profile](../2026-12-18_invention-first-blackboard/session1/round2/sceptic-U.md) can concentrate its entire handle on one word. B71 loses original confusability. Here the handle stays fixed and each vector depends on the **partners actually assigned to that word**. A second tensor factor makes all changes simultaneous. The [reciprocal graph](RECIPROCAL.md) suggested retaining both endpoint lists, even when only a single coordinate is charged for each pair.

## Finite theorem

Take any nonempty heptagon code $C$ of size $M$ in dimension $n$. For every unordered pair choose **one** axis where the letters have cyclic distance two or three. Make all choices arbitrarily, even with knowledge of the entire code. For word $x$ and axis $i$ let $S_{xi}$ be the set of letters $y_i$ from pairs assigned to $i$ at $x$. Put $m_{xi}=4-|S_{xi}|$ and $m_x=\sum_i m_{xi}$. With the notation of [RESET](RESET.md) set
$$
 \lambda_0=1-2u\cos(\pi/5),\qquad
 c=\lambda_0\min(R_{02},R_{03})^2/T,\qquad
 \beta=\tfrac14\log(1+4c)>0 .
$$
Then
$$
 \boxed{\displaystyle \sum_{x\in C} e^{\beta m_x}
 \ \le\ \sum_{x\in C}\prod_i(1+c m_{xi})\ \le\ T^n .} \tag{1}
$$
In particular with $\Delta=\log(T^n/M)$ the mean number of missing incidences is at most $\Delta/\beta$, and the fraction of words with at least $a$ missing incidences is at most $e^{\Delta-\beta a}$. Each assignment has its own exceptional words.

## Orthogonal representation with a fixed handle

Take real unit vectors $v_a$ of Gram $P=I+uA$ and the unit vector $h=\sum_a v_a/\sqrt{7w}$. Thus $\langle h,v_a\rangle=1/\sqrt T$. From $PR=J$ we have
$$
 h=T^{-1/2}\left(v_a+\sum_{j:\ d(j,a)\ge2} R_{aj}v_j\right)
$$
by pairing with every $v_b$ in their span. For a particular occurrence $(x,i)$, let $a=x_i$, $S=S_{xi}$ and let $d$ be the residual of $h$ after orthogonal projection onto the span of $v_a$ and all $v_s$ with $s\in S$. Set $r=\|d\|^2$. Hence $\langle h,d\rangle=r$.

The four possible partners form a four-vertex path in the cycle. Their Gram has minimum eigenvalue $\lambda_0>0$, and all four vectors are orthogonal to $v_a$. Every missing coefficient in the expansion of $h$ therefore costs its square times at least $\lambda_0$, even after optimizing the other coefficients. This proves $r\ge c m_{xi}$.

Replace this occurrence's vector by
$$
 V_{xi}=\frac{v_a\otimes h+d\otimes v_a}{\sqrt{1+r}}.
$$
It has unit norm. For a pair assigned to this site, $a$ and the other letter $b$ are separated. The two like terms of the inner product vanish by $v_a\perp v_b$. Both mixed terms vanish because each residual is orthogonal to the opposite letter's vector. Thus the full word tensors are orthonormal. Each local squared overlap with $h\otimes h$ equals $(1+r)/T$. Bessel gives (1), including the exponential form by concavity of $\log(1+cm)$ on $[0,4]$.

The same construction works on fixed blocks by taking $v_a$ to be a block tensor and $S$ the assigned block partners. It gives the product of $1+r$ with the **actual** squared residuals. A missing block word alone need not force any positive residual since the available block vectors can be linearly dependent.

## Exponentially many partners, even after assignment

Write $d_{xig}$ for the number of assigned partners whose letter is $x_i+g$, $g=\pm2,\pm3$. If $b_x$ counts the incidences $(i,g)$ of degree at most $a$, $a\ge1$, then
$$
 \frac1M\sum_x e^{\beta b_x/2}\le 2a e^\Delta . \tag{2}
$$
Indeed retain labels independently at probability $p=1/(2a)$, inheriting the assignments on surviving pairs. Given retention of $x$, each indicated incidence is missing with probability $(1-p)^{d_{xig}}\ge1/2$. Apply conditional Jensen in (1) and take expectations. The empty set contributes zero.

For $\Delta=o(k)$ and every fixed $\epsilon>0$, taking $a=e^{\beta\epsilon k/4}$ gives an exponentially small fraction of words with at least $\epsilon k$ low-degree incidences. The exponent depends on the tolerated fraction. For any prescribed $k$-set first assign outside it whenever possible. Then the counted partners on the block have **all** their separations there. A typical word has exponentially many partners in each of the four directions at all but $\epsilon k$ of its positions in the block. The partner sets assigned to different axes are disjoint. They may still have many other separations in that block. No singleton contact conclusion follows at positive deficit.

## A graph of unavoidable conflicts between choices

For each $x,i$ mark any subset of the four possible partner letters, with $b_x$ marks in total at $x$. Join $x,y$ if every separating axis has either $y_i$ marked at $x$ or $x_i$ marked at $y$. Call this graph $D$. Then
$$
 \sum_{x\in C} \frac{e^{\beta b_x}}{1+\deg_D(x)}\le T^n.
$$
Indeed within any independent subset every pair has an axis avoiding both marks. Assign that axis and apply (1). Now take a uniform random order, selecting vertices preceding all their neighbors, and average. If only one direction per position is marked then $\beta$ can be increased to $\log(1+c)$.

The main gain is for word-dependent marks. For a common prescription marking both signs of one gap at each of $k$ sites, an independent subset must have some other separation for each pair. At those sites the remaining separating relation is itself a seven-cycle. Hence the usual complement representation gives the stronger bound $T^{n-k}w^k$ on its size.

## Controls

The same residual argument works with the two nonneighbors on the pentagon, whose Gram is positive definite. Exact theta codes must use every available letter at every occurrence for **every** assignment. In particular each possible signed separation has a witness separated at that axis alone, by assigning elsewhere whenever possible. [Checks](checks/allocation.py) test this on the diagonal square and nonlinear keyed fourth power. The argument uses neither a new multiplicative invariant nor a sharpness assumption on the Haemers graph. [Balance](BALANCE_COMPONENTS.md) gives a stronger condition even when no letters are missing.
