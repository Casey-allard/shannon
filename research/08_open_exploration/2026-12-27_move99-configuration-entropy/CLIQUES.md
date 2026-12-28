# Removing the input code from the search

The one-sided version of [M99.28](JOINT.md) has an exact interpretation. We may allow each label to choose which way it moves on each coordinate. This keeps all the alternatives for one label in a single clique. B64 shows why one exceptional observer is inconclusive. A transitive set lets one clique supply alternatives throughout the set.

## Four equivalent quantities

Use nats, $P=\log\Theta(C_7)$ and $J$ from [JOINT](JOINT.md). The following suprema agree. All limits over sets allow subsequences of lengths $n\to\infty$.

1. Take the list rate $\mathcal L$ from JOINT, allowing per-label signs $\sigma_x\in\{-1,1\}^n$ so options belong to $x+\sigma_x\{0,1\}^n$ coordinatewise. Count degree on **occurrences** even in case of overlap. The labels still form a code of rate $P$.
2. Take the limit as $r\uparrow P$ of the supremum of $H(Z\mid B)/d$ over finite random variables $B$ and length-$d$ words $Z$ with $J(Z)>dr$, where each conditional support of $Z$ given $B$ is a clique. No condition on $J(B)$ or independence of the boxes is required.
3. Take the supremal limsup of $\log\omega(S)/n$ over vertex-transitive induced sets $S$ of physical words with common closed degree $D$ satisfying
$$
 \frac1n\log(|S|/D)\longrightarrow P.
$$
Here $\omega$ is the clique number. Orbits under permutations of whole $d$-coordinate blocks suffice.
4. Use (1) but require that each label itself is an option, the lists are disjoint, and every option has **other-list** degree $o(L)$ uniformly. One may also require every option to be a legal single replacement of its own label against all the other selected labels.

**1 to 2.** Take the uniform occurrence $(B,Z)$ on $\ell L$ options indexed by label and word. Any confusable self-coupling of $Z$ lifts to occurrences by independently sampling labels given the two words, preserving mutual information by the chain rule. Conditional entropy of the second occurrence given the first is bounded by log maximum closed degree. Thus $J(Z)\ge\log\ell-o(n)$ and $H(Z\mid B)=\log L$.

**2 to 3.** Use a rational joint law as in JOINT. On $N$ copies the output type class $S$ is transitive under block permutations. Its ratio $D/|S|$ is the probability that two independent uniform words conflict. Hence $\log(|S|/D)\ge NJ(Z)-O(\log N)$. For a fixed sequence of indices of type $B$, the conditional type class is a clique inside $S$ of size $\exp(NH(Z\mid B)+O(\log N))$. Greedy deletion gives $|S|/D\le A_{dN}$. Rational approximation, then diagonal selection as in JOINT, prove the assertion.

**3 to 2.** Take the image of a maximum clique under a uniform random automorphism of the induced graph and choose a uniform member. This gives uniform $Z$ with $H(Z\mid B)=\log\omega(S)$ for the image index $B$. Here $J(Z)=\log(|S|/D)$, attained by the uniform closed-neighbor walk by regularity. Abstract automorphisms suffice.

**3 to 4.** Write $L_0=\omega(S)$. Sample $m=\lfloor e^{-\sqrt n}|S|/D\rfloor$ independent images of a maximum clique as above. Expected total ordered conflict count between different occurrences of cliques is at most $e^{-\sqrt n}m L_0^2$. Take a realization at most this large. As in JOINT, remove options with other-list degree above $e^{-\sqrt n/2}L_0$, drop lists losing more than half and equalize at $L=\lceil L_0/2\rceil$. The remaining $(1-o(1))m$ lists are disjoint, since an overlap conflicts with an entire other list. Write their maximum other-list degree as $\rho L$ where $\rho=o(1)$.

Sample one uniform representative per list, independently across lists. For each option the probability of conflict with some other representative is at most $\rho$ by a union bound. The expected fraction of bad representatives is also at most $\rho$. Choose a realization with the sum of the bad option fraction and bad representative fraction at most $2\rho$. Discard lists with bad representatives or over half their options bad. Remove bad options and equalize again at $\lceil L/2\rceil$, keeping the representatives. The retained representatives are an independent code of rate $P$. Every remaining option can replace its own representative individually. Every clique projects in each coordinate onto a singleton or two adjacent letters, so its options are binary moves with signs chosen relative to its representative. This proves (4), which implies (1).

## Finite control using just one marginal

For a law as in (2), write $L_b$ for the conditional support in binary coordinates on its box. Extend a singleton coordinate projection to an arbitrary incident edge, keeping the unused value outside the list. For $p\ge1$, $T=\vartheta(C_7)$, $u=1/(2\cos(\pi/7))$,
$$
 \boxed{ H(Z\mid B)\le p(d\log T-J(Z))+\mathbb E\log P_{L_B}(u^p). }
$$
Here $P_L$ is the [binary polynomial dimension series](HILBERT.md). To see this, lift a confusable coupling $Q$ of the words to the occurrences as in (1). The minimum information on occurrences equals $J(Z)$ by projection and lifting. Apply the joint-type argument of M99.24 to occurrence sequences. For clarity, fix a rational lifted joint type with equal marginals. Each index sequence of the marginal type has $\exp(NH(Z\mid B)+O(\log N))$ output choices. For a fixed second occurrence sequence, closed conflict on each first box cuts a face with distance equal to forced positions plus distance from a center on free axes. This uses only the box of the first index, even if other boxes overlap. The multiplicative weighted deletion bound at $t=u^p$ thus applies on every index fiber. It retains at least three quarters of each, hence at least half the pairs of the joint type. The total unweighted count before deletion is at most $\exp(N(2H(B,Z)-J(Z))+O(\log N))$. Comparing as in M99.24 gives
$$
 H(Z\mid B)\le\mathbb E\log P_{L_B}(t)+\log(1/t)\,\mathbb E_Q d_H+I(Q)-J(Z).
$$
Here $I(Q)$ is unchanged by the lift. Rational approximation can be performed on the lifted coupling with equal marginals and prescribed allowed support, using lower semicontinuity of the minimum and the same supporting lists. Minimize $I(Q)+(-\log u)\mathbb E_Q d_H$ on the output words. Its value is at most $d\log T$ by the scaling argument of M99.24. This proves the display.

In particular use $P_L(t)\le(1+t)^d$ in (3). Under Lovász equality the normalized bound tends to at most $\log(1+u^p)$ for every fixed $p$, forcing zero by sending $p$ to infinity. Thus **any positive common value proves strictness**. The same holds with pentagon parameters, including keyed examples. Neither complement multiplicativity nor a Haemers bound is assumed.

The input relaxation is real in the proof. A representative of a box need not be its lower corner. For example the two binary options $01,10$ admit neither member as a common lower corner. This does not prove the two asymptotic optima differ. The [configuration count](PROFILE.md) only needs exponential degree in (3). Exponential clique size is a stronger requirement on that set. Whether such cliques exist at the required rate on the heptagon is open.
