# How long can all prefix cubes remain occupied?

[B176](CUBE_PLANES.md) drops some coordinate planes. Here we enforce all of them using actual independent sets. The hidden assumption under test is that the dimension spanned by the surviving vertex spaces must lose a definite fraction at successive binary restrictions in a prescribed order.

Put $L=7/2$, $A_j=\alpha(C_7^j)$, $c=\Theta(C_7)$ and $A_0=1$. For a code $C$ of length $n$ define
$$
 N_k(a)=|\{x\in C:x_{1:k}\in a+\{0,1\}^k\}|.
$$
The order may be fixed arbitrarily before choosing the code. The largest $k$ for which all $N_k(a)>0$, optimized over codes, divided by $n$ converges to
$$
 \rho=\log c/\log L.
$$
Moreover there are codes of size $c^{n-o(n)}$ and depths $k=\rho n+o(n)$ where **every** count is within relative error $n^{-1/4}$ of a common mean between $n^2$ and $7Ln^2$. Even the set of all suffixes at this depth can be chosen independent.

## Proof

The mean is $|C|/L^k$ by counting anchors per word. Full coverage forces $L^k\le c^n$. For the converse let $k$ be largest with
$$
 \mu_k=A_k A_{n-k}/L^k\ge n^2 .
$$
For large $n$ zero qualifies and $n$ fails since $c\le T<L$. The next value is at least $\mu_k/(7L)$ by monotonicity and slicing off one letter, so $\mu_k<7Ln^2$. Since $\log A_j=j\log c+o(j)$, the combined log error for $k,n-k$ is $o(n)$ uniformly, giving the claimed depth and size.

Take a maximum suffix code. For each suffix independently choose a uniform translate of a maximum prefix code and attach that suffix to all its words. Distinct suffixes separate automatically. Each prefix cube contains at most one word per translate, with hit probability $A_k/L^k$. Thus each count is binomial of mean $\mu_k$. The multiplicative Chernoff bound and union bound give failure probability at most
$$
 2\cdot7^k\exp(-n^{-1/2}\mu_k/3)=o(1).
$$
All earlier counts have the same relative control about $|C|/L^j$ by averaging over the remaining $k-j$ anchors and multiplying by $L^{k-j}$.

## Consequence for rank arguments

For the diagonal representation take coordinates indexed by translations of $C$, with $P_x$ the indicator of translates containing $x$. This gives the full plane tests and $r/d=7^n/|C|$. At every depth $j\le k$, for every prefix cube, the sum of images of all compatible vertex idempotents is the entire ambient space. Each diagonal coordinate occurs with nearly uniform multiplicity at that depth. Thus even an exact representation can postpone the first loss of span to beyond $0.943n$ by the [audited lower bound](EXTERNAL.md). This rules out compulsory early decay along any one preassigned order. It says nothing comparable for orders selected after seeing the code.

The Lovász threshold for this covering problem is $\log T/\log L\approx0.957294$. A uniform exclusion below that threshold would imply strictness, and reaching it would prove equality. The construction uses unknown maximum codes and transfers no new numerical rate. Any proposed exclusion has to account for the freedom to translate independently behind separated suffixes. One remaining distinction is how many orders the **same** code can cover. The counting and translation proof works also for the pentagon with its own alphabet and rate, and imposes no linearity, complementary price or Haemers equality assumption.
