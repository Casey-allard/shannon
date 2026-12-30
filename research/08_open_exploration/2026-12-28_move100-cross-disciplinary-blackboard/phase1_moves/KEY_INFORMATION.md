# Information cost on unrestricted codes

[The phase key](PHASE_KEY.md) controls a specific prefix. Here we derive a necessary information inequality on **any** true-rate sequence minimizing the harmonic cost. No matrix library, product assumption on the code or restriction on the alphabet of a finite auxiliary variable is needed. The change from [G154](../G154.md) is to compress a stochastic label into a deterministic key on many copies, then use the key in the reverse order for constructing a positive face law.

Put $d_F(X)=\min_{p\in\mathcal F_n}D(\mu_X\Vert p)$ and $d_F(X|Z)=\sum_z\Pr(z)d_F(X|Z=z)$. For any joint law on two blocks,
$$
 d_F(X,Y)\le d_F(Y)+d_F(X|Y).
$$
Indeed a face law for $Y$ followed by a conditional face law for $X$ for each $Y$ gives a joint face law by Fourier cancellation. Apply the KL chain rule. Also $d_F$ is convex by joint convexity, so its conditional version decreases when the conditioning is coarsened. The same chain inequality holds with the roles exchanged.

Let $c=\Theta(C_7)$ and $b_*$ be the smallest limiting $d_F(X)/n$ over uniform laws of separated codes with size root tending to $c$. The atom bound gives $b_*\ge\log(T/c)$. Along every such minimizing sequence,
$$
 d_F(X|Z)-d_F(X)\ \ge\ \frac{b_*}{\log(7/c)} I(X;Z)-o(n) \tag{1}
$$
uniformly over finite channels from $X$ to $Z$. A failure by a linear amount would yield a new true-rate sequence with strictly smaller normalized cost.

## Coding the labels

First fix a length-$n$ code $A$ and $X$ uniform on it. Fix any finite joint law with $Z$, and let $I=I(X;Z)>0$. For $k$ independent copies there exists a subset $A'\subseteq A^k$ of relative size $1-o(1)$ partitioned into labels $J$ such that for $X'$ uniform on $A'$,
$$
 \max_j\Pr(J=j)\le e^{-kI+o(k)},\quad
 H(J)\le kI+o(k),\quad
 d_F(X'|J)\le k d_F(X|Z)+o(k).
$$
All limits here take $k$ to infinity for fixed input data. To see this, draw a list of independent $Z^k$ strings with the product marginal. Under the joint product law, except on probability $o(1)$, the sum of information densities differs from $kI$ by at most $k^{2/3}$, and the sum of $-\log p_{Z_i}(X_i)$ differs from $k[H(X|Z)+d_F(X|Z)]$ by at most $k^{2/3}$, where $p_z$ minimizes the conditional divergence. Both random variables are finite on the joint support. Require these two tests and membership in that support.

For all but $o(1)$ of the inputs the conditional chance of passing is at least $1/2$. Changing to the product marginal for the label string gives success probability at least $e^{-kI-k^{2/3}}/2$ per trial. Thus $\lceil e^{kI+2k^{2/3}}\rceil$ trials cover a $1-o(1)$ fraction for some list. Assign each covered input to its first passing label. For any fixed label the fraction of original inputs that pass is at most $e^{-kI+k^{2/3}}$ by the reverse likelihood ratio bound. This proves the label estimates. The product of the $p_{Z_i}$ is a feasible conditional face law. Its average cross entropy is bounded by the second test. Subtract $H(X'|J)=\log|A'|-H(J)\ge kH(X|Z)-o(k)$ to get the divergence estimate.

## Reusing the labels

Fix $0<\epsilon<1$. Append a maximum separated suffix $D$ of length $l=\lfloor (1-\epsilon)kI/\log(7/c)\rfloor$, independently uniformly translated for each label. The resulting code is separated: different prefixes already separate, and for identical prefixes the suffix translation is fixed. Write $Y$ for the suffix of a uniform codeword. Given the realized list of translations, its law is a mixture of the translated uniform suffix laws with label weights $\pi_j$. Averaging over the translations gives
$$
 \mathbb E[7^l\|\mu_Y\|_2^2]
 = 1+(7^l/|D|-1)\sum_j\pi_j^2
 \le 1+\exp(-\epsilon kI+o(k)).
$$
Choose translations attaining at most this average. Since the uniform law belongs to the face, Jensen gives $d_F(Y)\le\log(7^l\|\mu_Y\|_2^2)=o(1)$. The Markov property $X'\to J\to Y$ and convexity give $d_F(X'|Y)\le d_F(X'|J)$. Hence the joint normalized cost is at most
$$
 \frac{d_F(X|Z)+o(1)}{n+(1-\epsilon)I/\log(7/c)+o(1)}.
$$
For a purported countersequence to (1), convexity implies $I=\Omega(n)$ and $b_*>0$. Choose $\epsilon$ tending to zero and $k$ sufficiently large for each separate instance. The new code has true rate since both constituent rates tend to $c$. Its cost contradicts minimality by a fixed amount. This proves (1), including uniformity by selection of a violating channel if one exists.

## A concrete test on optimal decompositions

Take an optimal face law $p$ for $X$ and its complementary $q$ from [G154](../G154.md), so $\mu_X=7^n p q$ pointwise. For any convex decomposition $p=\sum_z\pi_z p_z$ into face laws, let $\mu_{X|z}=7^n p_z q$. These are probabilities by orthogonality, and averaging their divergences to $p_z$ gives exactly $d_F(X)$ by the common likelihood ratio. Thus the left side of (1) vanishes. If $b_*>0$, every such decomposition on a minimizing sequence can reveal only $o(n)$ information about the word. This also works if the $p_z$ are not required to average to $p$, provided their induced laws average to $\mu_X$ with that same $q$.

This consequence does not guarantee the existence of informative decompositions. In particular if $b_*=\log(T/c)$, the atom cap already gives $d_F(X|Z)-d_F(X)\ge I(X;Z)-o(n)$ on the minimizing codes. A proof via strict decay would have to handle that regime separately. If $b_*=0$ the heptagon attains theta and (1) is just convexity, as on the pentagon with exact keyed codes. The argument uses no claim equating a graph parameter on the complement or the Haemers graph with its capacity.
