# What a successful exterior observation would have to do

The [terminal theorem](TERMINAL.md) leaves the exterior unmeasured. Here keep its binary reports $V$ with any fixed pivots in addition to the path reports $Z$. Write
$$
 g_+=(m+d)\log T-H(X)-D(P_{Z,V}\Vert\mu_m\otimes\mu_d).
$$
It is nonnegative by [PIVOT](PIVOT.md) for uniform words. A uniform lower bound on $g_+/m$ would give the fixed-pivot ambiguity theorem even with all exterior reports. The following result identifies a necessary source of randomness if that bound fails.

**Claim.** For any sequence of path-prefix codes with $m\to\infty$ and $g_+=o(m)$, there are choices of the subsets $S_i$ used in TERMINAL for which the vector of active flags $F$, now using
$$
 r_i=\Pr(X_i\in\{1,6\}\mid Z_{S_i},V),\qquad F_i=\mathbf1\{u r_i\ge p/2\},
$$
satisfies $H(F\mid X,Z)\ge0.018m$ eventually. In particular two independent exterior observations given the same word and path reports must, on average, disagree on a positive fraction of the flags.

## Cost of choosing cliques after seeing reports

Write $E$ for the exterior letters and $W$ for their observation channel. Set $b=d\log T-\mathbb E D(W(\cdot\mid E)\Vert\mu_d)$. Let $L$ label a product of path cliques containing the actual prefix, possibly using $V$ as well as $X,Z$. Then
$$
 H(X\mid Z,V)\le b + I(X;L\mid Z,V)+I(V;L\mid X,Z). \tag{1}
$$
Given $Z,L$, the possible exterior words form an independent code and identify the full words, since the prefix is confined to a product of cliques. Apply the conditional Jensen bound of [RANDOM_PIVOT](RANDOM_PIVOT.md#keeping-the-exterior-charge) to this exterior code with its actual prior and conditional channel. In detail it gives
$$
 H(X\mid Z,L)+\mathbb E D(P_{V\mid Z,L}\Vert\mu_d)
 \le d\log T+2\,\mathbb E D(P_{V\mid X,Z,L}\Vert W(\cdot\mid E)).
$$
The last averaged divergence equals $I(V;L\mid X,Z)$ by conditional independence before labeling. The divergence on the left equals
$\mathbb E D(W(\cdot\mid E)\Vert\mu_d)+I(V;L\mid X,Z)-I(X;V\mid Z,L)$.
Rearrange and use the chain rule to obtain (1). Simply charging the clique index bits given the reports can underestimate the cost.

## Repeating the last-block argument

In TERMINAL (1)–(3) keep $V$ in the conditioning throughout, and use $g_+$ and $b_t=\mathbb E H(Z_i\mid Z_S,V)$ with $|S|=m-t$. Take $j_\ell=\lfloor m/2^\ell\rfloor$ at the same fixed range of indices for sufficiently large $m$. Then $j_{\ell+1}\le j_\ell/2$ and $g_+/j_\ell\to0$ uniformly on this finite range. Hence (3) holds on the original codes eventually.

For the first clique estimate omit $Z$ from (1) and choose the fixed three-clique partition independently of $V$. Thus $H(X\mid V)\le b+m\log3$. As
$$
 H(X\mid V)=b+m\log T-g_+-\mathbb E D(P_{Z\mid V}\Vert\mu_m),
$$
the conditional divergence has the required lower bound. The upper bound uses the same chain rule as before with $V$ included. Hence $w<0.41$ eventually.

For the second clique estimate use (1) with the actual clique partition in TERMINAL, including the activity status and exceptions in the label. Conditional on $Z,V$ the status is known. The estimate for $I(X;L\mid Z,V)$ averaged over subset choices is thus at most $m[\log2+h(10^{-4})+(su w+0.007)\log(3/2)]$. Given $X,Z$, the only extra information needed to specify $L$ is $F$, so the second mutual information is at most $H(F\mid X,Z)$. But
$$
 H(X\mid Z,V)-b=m[(1-uw)\log s+w h(u)]-g_+ .
$$
The same numerical comparison gives the claim on average and hence for some fixed subset choices.

If $F'$ is formed using a fresh independent $V'$ conditional on the same word, the mean bit disagreement $e$ satisfies $mh(e)\ge H(F\mid F',X,Z)=H(F\mid X,Z)$ by coding the disagreement bits. Hence $e$ is bounded below. The stronger entropy conclusion excludes using a single random switch repeated across coordinates.

The remaining question is whether a physical code can support this much information in a nearly binary decision between $r_i$ near zero and $r_i$ near $p/u$. Deciding it requires controlling the **joint** activity pattern. A single conditional marginal or an assumed independence of the exterior channel after selection does not suffice.
