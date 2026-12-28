# Charging prediction against capacity at arbitrary width

**Synthesis.** [SWITCH](SWITCH.md) charges hidden changes of alphabet. [BAND](BAND.md) tests a particular class of translations using physical input frequencies. [OCCUPIED](OCCUPIED.md) gives a local entropy balance but needs boundedly many states for recurrence. Here the number of states and the number of previous letters read are unrestricted. Unlike [B84](../../2026-12-27_move99-configuration-entropy/G24-REVIEW.md) we measure a predictor by the norm it needs on the actual confusability graph of the prefix. The proof below gives an upper bound on predictability. **A universal lower estimate is missing.**

Use any law $p$ on a separated code. Work first with full words and any ordered partition into blocks of length at most $b$. Do not merge prefixes. Their graph joins distinct confusable prefixes. Write $U$ for the current prefix, $B$ for the next block of length $k$, and $\pi$ for the prefix law. At every cut choose **any** representation attaining $F$ of [OCCUPIED](OCCUPIED.md), with handle $h$, vectors $a_u$ and positive overlaps $\sqrt{x_u}$. Ignore zero mass prefixes. Define
$$
 A_u=a_u/\sqrt{x_u},\qquad Z_j=T^{k/2}u_j ,
$$
where $u_j$ is the product Lovász representation of the next block with handle $h_0$. Then for $R=\max(1,\sqrt{T^b-1})$,
$$
 \boxed{\quad
 \sum_{\rm steps}\left\|\mathbb E[A_U\otimes(Z_B-h_0)]\right\|^2
 \le (R+2)^2\big[n\log T-H(p)\big].
 \quad} \tag{1}
$$
The supremum over optimizing representations can be taken separately at every step. For separated partial words put the handle on a star, use $T^{k_{\rm fixed}/2}$ in $Z$, and replace $n$ on the right by the expected number of fixed letters. Confusability then means no separating letter on the common fixed sites.

## Proof

The supporting derivative of $F$ gives $\mathbb E[A_U A_U^*]\preceq I$: any unit vector can serve as another handle for the same representation. As $\langle h,A_U\rangle=1$, equality on $h$ gives $\mathbb E A_U=h$.

At the next cut let $x'_{uj}$ maximize the log objective. The vectors $a_u\otimes u_j$ form a valid prefix representation there. Define
$$
 r^2=\frac{x_U T^{-k_{\rm fixed}}}{x'_{UB}},\quad
 V=A_U\otimes Z_B,\quad H=h\otimes h_0,\quad
 M=\mathbb E[r^2 VV^*].
$$
Again $M\preceq I$ by the supporting derivative applied to this alternate representation. We have $\langle H,V\rangle=1$, so $\mathbb E r^2\le1$. The step loss $L=-\mathbb E\log r^2$ telescopes over the entire order to the right-hand deficit, since the final graph is edgeless and its maximizing point is $p$. Thus
$$
 \mathbb E(1-r)^2\le L,\qquad
 \|(I-M)H\|^2\le1-\mathbb E r^2\le L
$$
by $\log r\le r-1$, Jensen and $0\preceq M\preceq I$.

For a unit $v$ in the tensor product of the prefix space with $h_0^\perp$, write $q=\langle V,v\rangle$. Then $\mathbb E r^2 q^2\le1$. Also $\mathbb E q^2\le R^2$ by contracting $v$ against $A_U$ first, using $\mathbb E A_U A_U^*\preceq I$ and $\|Z_B-h_0\|\le R$ pointwise. Hence
$$
 |\mathbb E q|
 \le|\langle v,MH\rangle|+
 \mathbb E|(1-r)q|+\mathbb E|(1-r)r q|
 \le(2+R)\sqrt L .
$$
Taking the supremum and summing proves (1).

## A checkable pair test and a target

The summand in (1) is exactly
$$
 T^k\mathbb E_{U,B,U',B'}\left[\langle A_U,A_{U'}\rangle K^{\otimes k}_{B,B'}\right]-1
$$
for two independent full-word draws and $K$ from BAND. The prefix Gram can have signed entries. No positivity of an individual pair score is assumed. For $k=1$ the pentagon diagonal has zero score on the second step: $T^2/5-1=0$. The corresponding seven words $(j,2j)$ give $T^2/7-1>0.57$ since confusable distinct first letters force nonconfusable second letters. Here the uniform one-letter prefix uses $x=1/T$ by symmetry and the optimal theta representation. The full nonlinear keyed pentagon has zero score in every order directly by (1).

For a concrete prediction task take the translated five-block dictionaries of BAND with **any** prefix-dependent selector $s(u)$. Let $b_s$ represent the centered majorant so $\langle Z_j,b_s\rangle=f_s(j)-\mu$ and $b_s\perp h_0$. If one can interpolate $b_{s(u)}$ by contracting a tensor $v$ against $A_u$ with $\|v\|\le C$, success probability is at most $\beta+C(R+2)\sqrt L$. The squared minimum cost is a finite Gram problem. For $G_{uu'}=\langle A_u,A_{u'}\rangle$ and matrix $D$ with rows $b_{s(u)}$, it equals $\operatorname{tr}(D^*G^\dagger D)$ if $GG^\dagger D=D$ and is infinite otherwise. This follows by least squares. The vectors are fixed by the dictionary, while the Gram is chosen on the actual prefix graph. No exact readout measurement is required.

Thus beating the $0.569$ hit fraction by a fixed margin on a positive fraction of steps at bounded cost forces an extensive loss. A more direct sufficient target is to force the sum in (1) above $\epsilon n$ on some order for every putative equality family. An order may depend on the code. The entire partition must be fixed before sampling a word. The inequality introduces no new multiplicative functional and makes no converse assertion about the Haemers graph.

## What the test misses

[The two-order example](ORDERS.md) rules out a lower estimate at each individual step. It also rules out an extensive lower estimate for an order fixed before the code. The question for an order selected after seeing the code remains open.

## Conditional test after the masked obstruction

The predictor can also use a side observation $Z$. Choose each order after seeing $Z$, before drawing the residual word from its conditional law. On the unchanged full coordinates, averaging (1) prices this by $I(X;Z)$ in addition to the original deficit. This is immediate by the entropy chain rule. In particular setting $Z=a$ in [the masked family](ORDERS.md#hiding-from-a-menu-of-orders-and-from-a-random-order) costs only $\log7$. Once conditioned, read all bulk pairs first. Each completion is a visible slope-two map and contributes $T^2/7-1$. A residual pair of letters can be read in either order, since either one is uniform and together they separate; take consecutive pairs. This bypasses the hidden checksum completely.

There is a cheaper test when the observation identifies cliques in selected coordinates. At each step, using previous observations, pick an unused coordinate and emit one of the two adjacent edges containing its letter, uniformly with fresh randomness. The stopping rule may depend on the transcript. Denote the transcript by $Z$ and query count by $J$. Use only the remaining coordinates for (1), possibly in a different order on each transcript. At a fixed transcript every pair has to separate on the remaining coordinates, so the residual word determines the original word there. The conditional entropy is $H(X\mid Z)$ and the expected length is $n-\mathbb E J$. Hence
$$
 \frac{\mathbb E[\text{residual score sum}]}{(R+2)^2}
 \le n\log T-H(X)+I(X;Z)-(\mathbb E J)\log T
 \le n\log T-H(X)+(\mathbb E J)\log(7/(2T)).
$$
Indeed the chain rule on the transcript padded after stopping charges at most $\log7-\log2$ per query. Any policy whose expected score divided by $(R+2)^2$ exceeds this last query cost by a fixed positive multiple of $n$ proves a strict gap on that family. This accounts for the chosen information only once, as in [Move 99's joint address argument](../../2026-12-27_move99-configuration-entropy/ADDRESS_LIST.md). It requires neither a uniform decoy law nor a fixed number of continuation states.

On the masked family, query copies of $a$ until two different edges appear or all copies are used. If two edges appear their intersection reveals $a$. This event has probability $1-2^{1-r}$ and $\mathbb E J\le3$, by a geometric tail after the first query. Read the bulk pairs consecutively on success. The expected score is at least $(1-2^{1-r})m(T^2/7-1)$ for a bounded information charge. This control proves the procedure can expose a shared key. It does not show that every relevant code has such a key.
