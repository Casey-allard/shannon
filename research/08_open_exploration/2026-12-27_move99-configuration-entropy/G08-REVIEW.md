# Variable sets of free bits and the slope at the unweighted endpoint

Gemini returned [G08](G08.md) through agy at `77bf4e65f`. Its direct comparison agrees with the affine special case of the [polynomial bound](HILBERT.md) on exponential mean growth. It did not settle arbitrarily low positive densities. A proposed equivalence involving typical confusable pairs needs an additional condition. Below are the checked parts, a counterexample to the converse as stated, and a replacement criterion.

## The direct comparison

Take the mean $C$ of [NOISE](NOISE.md), with free sets $J_x$ chosen separately, other bits fixed. Let $B_s$ have Lee weights $(1,s,0,0)$, $0<s<1$, $\beta=(1+s)/2$, and $m_n(s)$ be the minimum energy on all output laws for $B_s^{\otimes n}$. On one coordinate the shifted pair's expected $B_s$ entry is at most its confusability probability times $\beta$ if either endpoint is free. With one free bit the nonzero ratios are $\beta,s$. With two free bits they are $\beta,(1+2s)/3,s$, all at most $\beta$. Fixed pairs pay at most one. Thus the tilted expectation on a pair pays at most $\beta^{(|J_x|+|J_y|)/2}$ times its confusability probability.

Weight each output law by $\beta^{-|J_x|/2}$, sum and apply the energy minimum before normalizing. This gives
$$
 C\ge \ell m_n(s)\left(\frac1\ell\sum_x\beta^{-|J_x|/2}\right)^2
 \ge \ell m_n(s)\beta^{-\mathbb E|J_X|}.
$$
The last bound also follows for affine masks from the Hilbert theorem with $p=1$ and $\log C\ge D$. At $s=u$ it suffices for dimension density above $0.072$ at the project rate. The different thresholds for a common block and variable sets are real for general graphs. Add edges to $C_7$ until the only distinct nonedges are $02,04,05,24,25$. Three cliques cover this graph and $\{0,2,4\}$ is independent, so its power optima are $3^n$. Give the letter 4 the two options 4 and 5 while leaving 0 and 2 fixed. Taking strings with at least $\delta n$ fours for any $\delta<1/3$ retains fraction $1-o(1)$ and gives $C=1$. The common-block estimate still holds by entrywise domination. This is Gemini's counterexample to a graph-independent extension.

## Consequences for actual masks

Let $P=\log\Theta(C_7)$ and
$$
 R(t)=\sup_n -\frac1n\log m_n(e^{-t}),\qquad
 \kappa=\liminf_{t\downarrow0}\frac{R(t)-P}{t}.
$$
By products the supremum is the limit, $R(0)=P$ by mass transfer, and $R$ is nondecreasing and 1-Lipschitz. The parameter $1-s$ gives the same slope. This is the opposite endpoint from the Lovász kernel. Assume $\log\ell=nP-o(n)$ and $D=o(n)$. A mean affine dimension $\delta n$ with $o(n)$ entropy deficit in the lists forces $\kappa\ge\delta/2$ by taking $s=e^{-t}$ in the preceding bound for $D$.

There is an implication for **arbitrary** mask lists. If $h\ge cn$ in nats with $0<c\le\log2$, take $p=b/t$ for fixed $b>0$ and $0<t\le b$ in the Hilbert theorem on all axes. The full cube gives
$$
 c\le b\frac{R(t)-P}{t}+\log(1+e^{-b})
$$
after sending $n$ to infinity. Hence $c\le\inf_{b>0}\{b\kappa+\log(1+e^{-b})\}$, or $\kappa\ge h_2^{-1}(c)$ using the increasing branch in nats. Thus zero slope would rule out the entire linear-block sparse-list target. Positive slope would itself imply strictness since $R(t)\le\log\vartheta(C_7)$ for small $t$. Neither sign has been established. A proof of zero slope alone would not settle equality.

## Why typical distant pairs are insufficient

The response suggested that eliminating near-optimal energy laws with almost all confusable pairs at linear distance was equivalent to zero slope. One direction fails by a rare clique mixture, related to the [Move 96 atom warning](../2026-12-27_move96-tilted-activity/README.md#2-the-tilted-sandwich-is-sharp-on-the-right). Use the pentagon in even dimension $n$ with $A_n=5^{n/2}$. Here $R$ is flat for $e^{-t}\ge1/(2\cos(\pi/5))$ by the physical PSD kernel and the optimal code, so $\kappa=0$.

Mix the uniform optimal code law with mass $w=e^{\sqrt n}/\sqrt{A_n}$ on a uniformly weighted translated binary clique. Take $n$ sufficiently large. By averaging translations choose one with cross confusability probability at most $(3/5)^n$. The energy is $(1+o(1))w^2=A_n^{-1}e^{o(n)}$ since the original term is at most $1/A_n$ and the cross contribution is at most $2w(3/5)^n=o(w^2)$. Conditional on confusability both draws therefore come from the clique with probability tending to one. Their distance is binomial with parameters $n,1/2$. The same construction works on the heptagon using $3/7$ and $A_n\le T^n$. The added mass vanishes, yet it dominates the observed pairs. This is not evidence for positive slope. Also, pointwise convergence of the minima permits a diagonal sequence of scales but need not justify the specific suggested scale $n^{-1/2}$.

## Exact replacement using both marginals

For any fixed output law $\mu$ on length $n$ use all confusable self-couplings $Q$. Write $d(Q)$ for expected Hamming distance. Then
$$
 -\log m_n(e^{-t})=\max_\mu\min_Q\{I(Q)+t d(Q)\}.
$$
The upper bound is the scaling argument in [HILBERT](HILBERT.md#from-couplings-to-minimum-energy). For the lower bound choose an energy minimizer $\mu$. For any feasible $Q$, relative entropy against the normalized weights $\mu_z\mu_w K_{e^{-t}}(z,w)/m_n(e^{-t})$ gives $I(Q)+t d(Q)\ge-\log m_n(e^{-t})$. This uses the whole word alphabet and does not assert a one-letter product rule.

It follows that $\kappa>0$ **if and only if** there exist constants $a,b,c>0$ such that for every sufficiently small $\epsilon>0$ some dimension $n$ and law $\mu$ satisfy both conditions.
1. Every confusable coupling has $I(Q)/n\ge P-a\epsilon$.
2. Every such coupling with $I(Q)/n\le P+b\epsilon$ has $d(Q)/n\ge c$.

For necessity choose a law whose minimum at $t=\epsilon$ is above $n(P+2b\epsilon)$ for a fixed $2b<\kappa$. Since $d\le n$ use $a=1,c=b$. Conversely take $t=2a\epsilon/c$. Every coupling costs at least $n(P+\min(a,b)\epsilon)$ by the two cases. This proves the equivalence on a whole interval of scales. The rare-clique example cannot keep both marginals and force that cost.

The missing input is geometric. One must constrain **all** low-information couplings of the same physical law, or construct a cheap short coupling. A typical pair from two independent draws conditioned on confusability generally has different marginals. This distinction survives tensor powers.
