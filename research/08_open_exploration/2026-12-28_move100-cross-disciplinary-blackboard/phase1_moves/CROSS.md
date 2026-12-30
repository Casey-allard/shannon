# From coordinated pairs to actual codes

## Decision after reviewing the index

The [spectral atlas](../../../../docs/MATHEMATICAL_ATLAS.md) and the obstruction inventory distinguish three different problems. A signed upper witness must keep its advantage through arbitrary products. Tensoring an indefinite Hermitian matrix with positive and negative counts $a,b>0$ gives $((a+b)^k+(a-b)^k)/2$ positive eigenvalues, losing the sign advantage in the root. A construction must pay for its next use. [Weighted phases](PHASE23.md) and [whole squares](CUBE23.md) both fail this test even below the achieved rate. Finally the [partner laws](../G146.md) can already reproduce the fixed-tree frequency predictions at the actual rate. A test of typical frequencies would miss a small number of very expensive pairs.

Combine the [S1 interior tests](../G150.md), [all seven frequencies](ALL_SEVEN.md), and the two-law suggestion in [G151](../G151.md). The old volume objection B1 applies to covering every coordinate with cliques. Here we cover a random subset, keep an actual code on the others and account for the displacement of a *coupled* pair. This also avoids assuming that a single law minimizes every mixed kernel.

## Random projections

Write $c=\Theta(C_7)$, $A_j=\alpha(C_7^{\boxtimes j})$, $A_0=1$, $C_s=I+sA(C_7)$ and $B(s)=p^\top C_s^{\otimes n}q$. Let $R$ be any coupling of probability laws $p,q$ supported on equal or confusable pairs of words. Let $d$ be their Hamming distance. For $0<r<1$ set $L=(1-r)/c+2r/7$. Then
$$
 B(1-r/2)\ \ge\ L^n\left(\mathbb E_R[(r/(7L))^d]\right)^2. \tag{1}
$$

Fix a subset $S$ of $k$ sites. For each list of cycle edges on $S$, keep pairs that lie in the indicated edges at both ends and agree off $S$. Let their mass be $m$. Project their common outside word. Two independent retained samples have outside confusability probability at least $1/A_{n-k}$. Indeed for a probability law on vertices one can merge any two adjacent atoms onto the cheaper endpoint without increasing closed collision, then apply Cauchy on an independent set. Moving mass $t$ from $b$ to $a$ changes collision by $2t((Cf)_a-(Cf)_b)$ for the current law $f$ and closed adjacency matrix $C$, since the entire two-by-two submatrix consists of ones. Thus the cross mass under independent $p,q$ in the same edge list with confusable outside words is at least $m^2/A_{n-k}$, by domination of each retained marginal.

Sum over the $7^k$ lists and divide by $2^k$. A matched letter admits two edges and a neighboring pair one. With $D$ the set of differing sites, Cauchy gives
$$
 \mathbb E_{p\otimes q}[1_{\rm confusable}2^{-|D\cap S|}]
 \ge \frac{(2/7)^k}{A_{n-k}}
 \left(\mathbb E_R[1_{D\subseteq S}2^{-d}]\right)^2.
$$
Here confusability includes equality. Choose sites independently with probability $r$. Use $A_{n-k}\le c^{n-k}$. The coefficients on the right sum with the sampling weights to $L^n$ and change the inclusion probability to $2r/(7L)$. Jensen gives (1). This proves the inequality for unrestricted lengths and admits arbitrary dependence within each word.

## What would decide equality

Let $T=\vartheta(C_7)$, $u=1/(2\cos(\pi/7))$. For two [positive endpoint laws](ALL_SEVEN.md), $C_u^{\otimes n}p=C_u^{\otimes n}q=T^{-n}\mathbf1$. Hence $R(x,y)=T^np_x C_u^{\otimes n}(x,y)q_y$ has the required marginals and
$$
 \rho=T^n B(1)=\mathbb E_R u^{-d}.
$$
If $\log\rho=o(n)$ along any unbounded sequence, Jensen gives $\mathbb E_R d=o(n)$. For each fixed $r$ the moment in (1) is then at least $\exp(-o(n))$. Since $B(1-r/2)\le B(1)$, take roots and then $r\downarrow0$ to get $c\ge T$. This sufficient condition makes no assumption on either self-collision. It has no established converse for exact endpoint laws.

In fact any such construction must have $H(p),H(q)=n\log T+o(n)$. The coupling gives $H(Y|X)=H(q)-n\log T+\log(1/u)\mathbb E d$. Describing the differing sites and signs costs at most $nh(\mathbb E d/n)+\mathbb E d\log2$ with binary entropy in nats. Reverse the roles for $p$. Small entropy alone does not bound the exponential moment. Independent uniform translations average $B(1)$ to $(3/7)^n$, too large. **The unresolved step is to coordinate the two laws so that even the far confusable pairs have small total mass.** Failure on the exact face alone would not prove strictness. For a necessary and sufficient version allow arbitrary $R$ with $\mathbb E d=o(n)$ and $B(1)\le T^{-n}\exp(o(n))$. Necessity at equality uses the diagonal coupling of a uniform optimal code.

For the pentagon replace seven by five. Every theta-sized code, including a nonlinear keyed product, has the diagonal coupling and is on the endpoint face by equality in the PSD constant-mode bound. The projection argument uses the cycle edge incidence count. It claims no multiplicative upper parameter, no violation of the complement diagonal test W32.3 and no equality implication for the Haemers graph without the requisite coupling.
