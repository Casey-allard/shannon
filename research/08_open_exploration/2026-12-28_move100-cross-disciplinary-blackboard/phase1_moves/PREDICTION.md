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
