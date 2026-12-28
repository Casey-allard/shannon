# Changing the frequency of rare observations inside ordinary groups

[B87](TAGGED_GROUPS.md) balances the address entropy of the exceptional endpoint. Even [correcting small input marginals](BALANCED_TAGS.md) leaves a physical cost on the **ordinary groups**. The change of channel uses only the input and the count of silences, so the tag may be noisy given the word.

## Statement

Take a physical realization of one B87 random bit with either the original uniform tags or the balanced ones. Let $Y$ be the body reports and $B$ all remaining observed reports, from which the tags $L$ can be read. Assume the prescribed joint law of body input and tags, including independent tagging of ordinary groups given the inputs and mask. Other aspects of $B$ are unrestricted. Write $M$ for the group types including the exceptional index, a function of the body input. Let $Z$ denote just the free-group reports, indexed using $M$. With $r=\lfloor m/100\rfloor$,
$$
 \boxed{g+H(M\mid Y,B)+I_P(Z;B\mid M,L)-I_Q(Z;B\mid M,L)
         \ \ge\ \Omega(5^r/\sqrt m).} \tag{1}
$$
Here $P$ is the original law and $Q$ the explicit change below. In particular $H(M\mid Y,B)\le\log n$ since the group ANDs determine every type once the exceptional index is given. The residue announcement in B87 is determined by $M$. If the remaining observations contain at most polynomial conditional information beyond these tags and types, the original loss is exponentially large in the width. Arbitrary additional observations could still compensate through a large decrease of conditional information.

## The score of a tag

Work inside one ordinary free group. Write $y$ for its reports, $S$ for its silent set of size $h\ge1$, $a=1/(3-u)$ and
$$
 \ell(j,y)=\log\big(m P(L=j\mid y)\big).
$$
The tag is uniform before the report. The ordinary report law equals the product reference conditioned on a nonempty silence set. The submeasure $B_j$ in TAGGED_GROUPS divided on outputs by the unconditioned product reference has ratio $\mathbf1_{j\in S}a^{h-1}$. Indeed the distinguished position has letter measure $\eta$ of mass $1-p$, and $R$ has silence mass $2/7$ and report mass $p$. For balanced tags the signed corrections have pointwise input density $O(m)(0.8)^m$ against the uniform product, hence the same absolute bound on their output density. In both versions,
$$
 P(L=j\mid y)=\tfrac1m+
   (\mathbf1_{j\in S}-h/m)a^{h-1}+O(m)(0.8)^m . \tag{2}
$$

Put $E=\{h=r\}$, $z=P(E)=\binom mr s^r p^m/(1-p^m)$ and $b=(2/5)^{2r}$. On $E$ the posterior probability of any one specified silent index exceeds $1/m$ by at least $(2/5)^r$ for all large $m$. Thus
$$
 \mathbb E[\ell(L,Y)\mid E]\ge 2 b
$$
by Pinsker against the uniform tag law. Here $Y$ inside the single-group calculation denotes that group's output.

At a fixed input redraw this group's reports independently, keeping its tag. Given an original pattern in $E$, the letters at its $m-r$ reporting sites are independent uniform-input letters conditioned on reporting. The signed product term vanishes when marginalized over any of the silent sites. This assertion averages over tags. Each such reporting position now goes silent independently with probability $\theta=2uv/(1+2u)$. If the redraw has $h'$ silences then (2) bounds its log score above uniformly in the tag by $m a^{h'-1}+O(m^2)(0.8)^m$. Therefore
$$
 \mathbb E[\ell(L,Y')\mid E]\le
 (m/a)(1-\theta(1-a))^{m-r}+O(m^2)(0.8)^m=o(b).
$$
No independence after revealing the tag is needed. Null tag-pattern pairs are absent on both draws.

## The change of law

At the input $x$ put $e(x)=P(E\mid x)$ and multiply the channel by
$$
 1+t(\mathbf1_E-e(x)),\qquad t=b/4.
$$
This is positive and normalized. Mean conditional KL is at most $t^2 z$ by the chi-squared bound. The tag law given inputs is unchanged. The score expectation increases by
$$
 tz\,\mathbb E[\ell(L,Y)-\ell(L,Y')\mid E]\ge tzb
$$
for large width. By the tangent inequality for divergence, the conditional report divergence to the product reference given the tag increases by at least this amount. Indeed the original conditional log density is $\ell-\log(1-p^m)$ on the support. After paying twice the channel cost as in [SILENCE](SILENCE.md), at least $zb^2/8$ remains per free group.

## Accounting for the rest of the code

Condition first on $M$. Its average original slack equals $g+H(M\mid Y,B)$ by [SELECTORS](SELECTORS.md). Apply the channel change independently on all free groups. All other reports have unchanged joint marginal. The joint divergence splits into that unchanged term, the divergence of $Z$ given $M,L$ against the product reference, and its conditional information with the remaining reports given $M,L$. The exceptional group's output adds zero to that information under both laws. Its site is known from the tag, all other letters are zero and the report at the endpoint is an independent draw of probability $u$ regardless of its sign. Forced groups give deterministic reports. The conditional law of $Z$ given $M,L$ factors under both laws by the specified joint input and tag law. Thus the remaining change is the displayed difference of informations in (1).

There are $(n-1)/2$ free groups in expectation. The net gain is bounded below by a constant times
$$
 nz b^2\ge \Omega\left(m^{-1/2}[100s(2/5)^4]^r\right),
$$
using $\binom mr\ge(m/r)^r$ and $np^m\sim1/\sqrt m$. The bracket exceeds five. This proves (1). For independent input and tag copies and any joint extra reports, condition on all masks and sum the changes, using the joint information difference once.

**Limit of the result.** Width $m$ here is internal to a construction of exponential length. This bound excludes a proposed implementation at loss negligible per random bit under the stated information condition. It supplies no uniform loss per heptagon coordinate. It leaves open whether a different tag kernel can hide the correlation in (2) away from the singleton layer.
