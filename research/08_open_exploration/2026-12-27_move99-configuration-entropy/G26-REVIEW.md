# G26 · What a selected silence costs

[Gemini's brief](G26.md) asked whether class 1 posterior sampling can supply a cheap witness. Two calculations survive review. The proposed general impossibility does not follow. A lower bound on one information cost does not upper-bound the geometric gain. Here is a direct bound independent of the unknown tangent constant in [JOINT_TILT](JOINT_TILT.md).

## Two verified information costs

Use an actual code, any prior and the unmodified channel on all observed positions. Write $Y$ for the reports, $U$ for any fixed subset and $g$ for the initial slack. A randomized label $L$ based on $X,U$ specifies positions of known silence and known report in $U$. Let $N$ be the expected number of specified silences, $M$ the expected number among them at endpoints, and $R$ the expected number of specified reports at endpoints. Then
$$
 I(U;L\mid X)\ge M\log(1/v)+R\log(1/u),\qquad v=1-u. \tag{1}
$$
At each word the reference is a product. Its conditional divergence given the label dominates the sum of marginal divergences. On each specified endpoint the bit is deterministic, giving the displayed costs. Other bits and induced dependence may increase the bill.

In the escape experiment of [PRODUCT_FLAGS](PRODUCT_FLAGS.md), suppose the observer chooses rows $A(U)$ among the active rows in $K$. Let $L$ list exactly which of those rows have $C_i=1$, optionally with data determined by this list and $U$. Then
$$
 I(X;L\mid U)=h_2(1/(Tu))\,\mathbb E|A|+o(k).
$$
Given $U$ the label is equivalent to the selected class indicators. Push the conditional divergence to those indicators. The class correction is absent there, and the comparison is a product of identical Bernoulli laws. Cross entropy differs from the reference entropy by $o(k)$ by marginal Pinsker and Cauchy–Schwarz. Subtract the divergence. The sign of the total error is unspecified. A union omitting row identities can be cheaper.

## A uniform charge even at unknown endpoint frequency

Let $G_L$ denote the mean slack of the conditional laws. By [SELECTORS](SELECTORS.md),
$$
 G_L=g+I(X;L\mid Y)+I(Y;L\mid X)
 \le g+I(X;L\mid U)+I(U;L\mid X)=B .
$$
Here $I(Y;L\mid X)=I(U;L\mid X)$ and the remaining reports are independent of the label given $X,U$.

For any $0<p<1/3$,
$$
 G_L\ \ge\ (N-M)\log\frac{s(1-p)}2+M\log\frac{sp}{v^2}. \tag{2}
$$
Indeed, at any specified silence the letter lies on the path. Place weights
$$
 (p,(1-3p)/2,p,(1-3p)/2,p)
$$
on its five edges. Use their square roots as the silence direction. Represent each letter by the normalized restriction of that vector to its incident edges. Separated letters have disjoint supports. Take a perpendicular report direction. The squared silent overlap is $p$ at endpoints and $(1-p)/2$ elsewhere, compared with $v^2/s$ and $1/s$ originally. Keep ordinary factors at unselected sites. Apply Bessel and Jensen under each conditional law and average. This is the weighted path behind the one-letter silence example in [EXPONENT](EXPONENT.md). The independent triple $\{1,3,5\}$ gives the sharp common multiplier by Bessel.

Taking $p=v^2/(2+v^2)$ gives $G_L\ge N\log(s/(2+v^2))$ with coefficient above $0.05298$. This step works even with the changed laws of SILENCE if $G_L$ is their mean conditional slack. With the original product channel one obtains
$$
 \boxed{g+I(X;L\mid U)+I(U;L\mid X)\ge 0.05585\,N.} \tag{3}
$$
For $M\ge0.069N$ use (1). Otherwise use (2) with $p=0.069$, whose right side decreases with $M$ and exceeds $0.05585 N$ at that boundary for positive $N$. [Rational checks](checks/matching.py) verify both margins. At $M\le0.01N$, setting $p=0.01$ gives more than $0.1145 N$ for positive $N$.

## Which inference failed

Gemini correctly pointed out that several posterior draws need not agree on the same sites and that the membership of a selected interior can still depend on random reports elsewhere. Neither fact establishes impossibility. Its proposed model of many indistinguishable planted blocks did not give a physical code at the asserted deficit, and disjoint certificates alone do not fix the other sites' posterior laws. Even the two close numbers in its comparison are distinct. For $\delta=v/(3-u)$ one has $\delta\log(1/v)<0.14737<0.14741<\log(s/2)$. A shared controlling bit cannot be billed once per site it changes.

To refute escape it suffices to find a label exposing linearly many silent sites whose two information costs together are below $0.05585$ nats per exposed site by a fixed margin. There is no required posterior purity for this test. The [list bound](WITNESS_LISTS.md) and [entropy argument](ENTROPY_CERTIFICATES.md) give complementary restrictions. No physical counterexample to the general extraction has been certified.
