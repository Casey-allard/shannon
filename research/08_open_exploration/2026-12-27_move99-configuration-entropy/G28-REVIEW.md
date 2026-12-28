# G28 · Hidden locations with an observed mask

[Gemini's assignment](G28.md) returned a positive construction. Independent work arrived at the same product submeasures in [TAGGED_GROUPS](TAGGED_GROUPS.md). The two versions balance different lists. Here are the verified steps specific to Gemini's version, and its sharper obstruction for observations that ignore the internal letters.

## An observed mask and buckets of sites

Write $S$ for the set of ordinary forced groups. Give $S$ to the observer. On ordinary free groups announce the index of the part $B_j$ in (1) of TAGGED_GROUPS, or a null tag for the remaining mass. Announce only the bucket of a non-null index, partitioning the $m$ sites as evenly as possible into $\lfloor(2u/v)\sqrt m\rfloor$ buckets. On the exceptional group announce the bucket of the true endpoint. These announcements form $W$.

On $b=0$ every singleton silence is again equally likely to be exceptional since its tag is forced. On $b=1$ the observer knows the exceptional group by subtracting $S$ from the all-report groups. Its address within the group is uniform on a bucket of size $(v/(2u))\sqrt m+O(1)$. Consequently $H_1-H_0=\log(v/(su))+o(1)$ as in TAGGED_GROUPS, giving the required tangent for all $q$. The mark calculation applies with the null part separated, which also has the reference law. For stable parity zero use the actual mask and ordinary tags. For stable parity one remove a uniform forced group from the mask announcement and give it the bucket of a fresh uniform site. The likelihood comparison uses the same singleton and forced counts as in TAGGED_GROUPS. In particular these extra observations can be simulated under both stable input laws, up to vanishing total variation in the outputs.

The input law of these tags is distinguishable by [conditional tilt](TAG_COST.md). This construction answers the distributional question in the brief. No physical low-loss realization follows.

## A stronger negative result when ordinary letters are hidden

Assume $W$ is conditionally independent of all ordinary free draws given $I,J,S$ and the exceptional sign. In particular it uses no reports. Put $U=S\cup\{I\}$, $a=sp^m/(1-p^m)$ (a specified singleton pattern under an ordinary free group), and define the random probabilities at the actual address by
$$
 \pi=P(A\mid S,W),\qquad y=P(A\mid U,W),\qquad
 x=a\,P(S\mid W)/P(U\mid W).
$$
The bijection keeping the address gives $\pi=ay/x$. On a report, the remaining group contents give no information about the address given $U,W$, so $H_1=\mathbb E[-\log y]$. On silence the posterior on singleton candidates is proportional to their prior given $S,W$. Write $N$ for the total prior of the false candidates. Given $A,S,W$, it has mean at most $a$. By Jensen,
$$
 H_0-H_1\le\mathbb E\log(y+x),\qquad
 \mathbb E x\le a(n+1)/2=O(m^{-1/2}).
$$
For the second inequality fix $W$ and sum over $S,i\notin S$. The ratio $P(S,I=i\mid W)/P(U=S\cup\{i\}\mid W)$ is at most one. The remaining weight is $aP(S\mid W)$ per choice, giving $a\mathbb E(n-|S|)$ after averaging. This already recovers the obstruction at $q=\beta$.

If the conditional mark divergence on silence is $o(1)$, write $z_j$ for the posterior probabilities of candidate addresses. Each corresponding mark has conditional probability $u(1-z_j)$. By product reference, marginal Pinsker and conditional Jensen,
$$
 o(1)\ge 2u^2\mathbb E\sum_j z_j^2
 =2u^2\mathbb E\frac{\pi}{\pi+N}
 \ge 2u^2\mathbb E\frac{y}{y+x}.
$$
Hence $y\le x$ with probability $1-o(1)$. On this event of probability $P_*$ the log contribution is at most $P_*\log(2\mathbb E x/P_*)$. On the complement use $\log(y+x)\le x$. It follows that $H_1-H_0\ge(1/2-o(1))\log m$. Even the deterministic overwrite costs order $\log m$ here. This stronger conclusion uses the stated independence from ordinary inputs. The more general [list argument](ADDRESS_LIST.md) needs only conditional unpredictability of the singleton positions.
