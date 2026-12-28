# A degree and distance test using only actual words

The [short-shell obstruction](../2026-12-18_pan-math-synthesis/wave1/LEDGER.md#L87) permits sets larger than theta with no short conflicts. [B63](G08-REVIEW.md#why-typical-distant-pairs-are-insufficient) permits vanishing-mass contamination to dominate distant conflicts. Here both conditions apply to **every word of the same set**. We measure excess relative to the actual maximum $A_n$, so the test does not require the value of the capacity as an input.

Let $P=\log\Theta(C_7)$, $u=1/(2\cos(\pi/7))$, and $R(t),\kappa$ be as in [G08](G08-REVIEW.md#consequences-for-actual-masks). Distances below are Hamming distances. Use natural logs and closed confusability.

## Exact equivalence

$\kappa>0$ if and only if there are constants $c,\delta>0$ such that for **every sufficiently small fixed** $\epsilon>0$, in arbitrarily large dimensions $n$ there is a set $S$ with
$$
 |S|\ge A_n e^{c\epsilon n},\qquad
 \max_{x\in S}|N(x)\cap S|\le e^{\epsilon n},\qquad
 d(x,y)\ge\delta n\quad(x\ne y,\ x\sim y\text{ in }S).
$$
The forward direction even gives all sufficiently large $n$ for each fixed $\epsilon$. These sets need not be codes. Greedy deletion forces $c\le1$.

**Forward.** Choose $0<\delta<\kappa/4$ and $t=\epsilon/2$. For all small enough $\epsilon$ and all sufficiently large $n$ take an energy minimizer with $m=m_n(e^{-t})<\exp(-n(P+3\delta t))$. Here convergence for each fixed $t$ follows from products. The [minimum-row construction](../2026-12-27_move96-tilted-activity/README.md#a-stronger-statement-for-uniform-sets) gives at least $\lceil e^{-2\delta t n}/m\rceil$ distinct words each with off-diagonal tilted row below $e^{-2\delta t n}$. Explicitly, minimize total off-diagonal weight among tuples of that size with repeats allowed. Replacing one word by a draw from the minimizer has expected row at most the number of other positions times $m$, because its potential equals $m$ on the support, to which we restrict the tuples. Thus each row is below threshold and repetitions are impossible. Every conflict has distance above $2\delta n$. Each weighs at least $e^{-tn}$, giving closed degree at most $1+e^{tn}$, eventually below $e^{\epsilon n}$. Size exceeds $\exp(n(P+\delta t))\ge A_n e^{\delta\epsilon n/2}$.

**Reverse.** Take $t=\epsilon/\delta$. The uniform law on $S$ has tilted energy at most $(1+e^{\epsilon n-t\delta n})/|S|=2/|S|$. Send $n$ to infinity along the supplied dimensions. Then $R(t)\ge P+c\delta t$, proving $\kappa\ge c\delta$. In fact **one** fixed $\epsilon\le-\delta\log u$ meeting the size and degree conditions at arbitrarily large lengths already gives
$$
 \Theta(C_7)\le \vartheta(C_7)e^{-c\epsilon}.
$$
This follows at $t=-\log u$ from the same energy estimate. Neither the test nor its consequences assert existence.

## What sparse lists would give directly

Suppose a linear-block witness from [M99.21](TRANSPORT.md#a-precise-geometric-target) exists in length $n$. Absorb its linear fraction into the constants so that each of $\ell\ge A_n e^{-o(n)}$ labels has $L\ge e^{b n}$ masks for fixed $b>0$ and every option has closed degree at most $L e^{o(n)}$. For every sufficiently small fixed $\epsilon>0$ the above test then holds along the **same** dimensions. In fact one can retain equal numbers of masks on almost all these labels.

Choose $\delta>0$ small enough that $h_2(\delta)+\delta\log2<b/2$ and $\delta<1/2$. Each option has at most $e^{bn/2}$ short confusable neighbors eventually, because there are only two nonzero confusable differences per position. Independently mark each option with probability $e^{\epsilon n/2}/L$, for $\epsilon<b/2$. Expected marked size per label is $m=e^{\epsilon n/2}$ with variance at most $m$. Given an option is marked, the probability of another marked short neighbor is at most $e^{(\epsilon-b)n/2}$. The probability of more than $e^{\epsilon n}$ marked closed neighbors is at most $(1+me^{o(n)})e^{-\epsilon n}$ by Markov. Delete marked options involved in either event. Expected losses per label are $o(m)$ uniformly. By Chebyshev and Markov the expected fraction of labels with fewer than $m/2$ survivors tends to zero. Some realization retains $\lfloor m/2\rfloor$ masks on a $1-o(1)$ fraction of labels. This gives the test with $c=1/3$.

## A sharper form of the list target

The same thinning actually preserves the degree relative to the list length. Write the original degree bound as $L e^{r_n}$ with $0\le r_n=o(n)$. Replace the degree cutoff in the deletion by $m e^{r_n+\sqrt n}$. The conditional failure probability still tends to zero by the displayed expectation estimate, and the new cutoff stays below $e^{\epsilon n}$ eventually. Thus one may demand the linear minimum distance **without loss of existence** in the original linear-block list target. The converse just forgets this extra condition. This reduction does not preserve a particular family of lists such as affine spaces.

In this form each single list is a binary code. Two different labels whose exterior projections are confusable interact only if no interior gap is three. Each two-step gap forces an ordered pair of bits, and each one-step gap forbids one ordered pair. For a fixed first option the other list is therefore tested on an explicit face. In particular if fewer than $\delta n$ free coordinates remain on that face, it contains at most one second mask, by the new within-list distance. Many different labels can still contribute one option each. The next question is how the number of such labels trades against the size of intersections on the remaining larger faces.

The pentagon cannot pass the test for any positive $c,\delta$ and small $\epsilon$, since its optimal diagonal products attain theta. The statement introduces no spectral point or estimate on the complement or the Haemers graph.
