# Every signing of the four-level cover has a collision

[Construction and port numbers](FEED.md) · [Local checks](../checks/middle.py) · [Growth barrier](LIFT_ENTROPY.md)

B123 eliminates all assignments based entirely on two hard ports by twisting the root cycles. It gives a third-direction collision only for particular signs. Here the two middle levels cooperate. The conclusions hold for **any finite incidence cover of the specified base**, with signs chosen after lifting. Arbitrary rewiring that forgets the base triples need not preserve them.

## The last level alone is cheap

Suppose the other levels are zero. Every $W$ board has ternary port 3. For every nonzero such difference in $D$, port 5 is nonternary. Thus the next board on its final pair cycle has to be active. A single extra port 5 letter on one board per cycle kills every difference supported on $W$. At growing girth the number of cycles is sublinear. The same reasoning handles the terminal portion $V[t:]$ if all earlier sources are zero.

## The two middle levels

Fix one consecutive triple $3j,3j+1,3j+2$. Use every lifted copy of the last two indices on $U$, and the first two on $V$. Set all other boards to zero. This works because $t$ is divisible by three. In the port 3 row on $V$, the source at port 5 is the next $U$ index.

Use $Y=(2,0)$ up to sign on active $U$ boards. Its evaluations are $(-3,-3,-1,-1,2)$. Each first- and second-port triple gets two values of magnitude three, whose sum is ternary for either relative sign. Port 3 is ternary. Choose signs on $U$ **after** assigning $V$. Each active port 5 then cancels the corresponding port 3 on $V$ exactly. Each leftover port 4 has magnitude at most one.

On active $V$ boards use $\pm A,\pm B$ from B123. The raw signs $(s,t')$ of ports 1 and 2 can be prescribed independently. The signs agree for type $A$ and disagree for type $B$. For $A$ only port 4 is nonzero among the two outgoing ports and equals $-s$. For $B$ only port 5 is nonzero and equals $-s$. Port 3 has magnitude two in either case.

The two active members of each lifted port 1 triple form a perfect matching $M_1$ on active $V$. Demand opposite signs after applying the incidence signs. Then the sum is ternary since magnitudes are one or two. Impose the same condition on $M_2$ for port 2. The active outgoing pairs from the first to the second index of this triple form another perfect matching $P$, through either $W$ or the terminal pairs of $V$. Other outgoing rows contain at most one active contribution. On $P$ the only danger is type $A$ followed by type $B$ with equal signed contributions.

Choose $s$ arbitrarily at each lifted copy of the first index, and satisfy the opposite-sign condition on $M_1$ by assigning the second indices. At the first index of each $P$ edge choose $t'$ so that the contribution there vanishes. This means type $B$ when the first index supplies port 4 and type $A$ when it supplies port 5. Every $M_2$ edge joins a first index to a second index, so its opposite-sign requirement now determines $t'$ on the second index. Every downstream output has at most one soft contribution.

Thus every signing gives at least $2^n$ distinct missed differences on each triple for an $n$-sheeted cover. The construction uses no girth assumption. The directions vary with the signing, but the support is fixed.

## An induced heptagon power

Carry this out separately on the $b=p/3$ base triples. All $b$ differences $d_j$ can be superposed with coefficients $0,\pm1$. The middle cancellation is exact within each triple, with at most one soft term left over, and the downstream pairs that could see two nonzero contributions stay within a single triple. Thus the graph of input conflicts remaining after the encoder, on the span of the $d_j$, is exactly $C_7^{\boxtimes b}$. Any coefficient of absolute value two or three sends the corresponding active $V$ differences outside $D$, as checked directly.

For any additional $r$ letters and any valid input subset $S$, average over translates of this span. Its intersection with $S$, with repairs appended, is a separated code on $b+r$ physical letters. Therefore
$$\frac{|S|}{49^m}\le \frac{T^{b+r}}{7^b},$$
where $m$ now counts lifted boards. Full input requires $r\ge b(\log_T7-1)$. On the span alone $b$ extra letters suffice by sending twice each coefficient. The same letters extend linearly to the ambient space to eliminate these differences.

For covers of growing degree, $b=o(m)$. This bound rules out unmodified full encoders, but does not rule out sublinear repairs. Indeed [the entropy bound](LIFT_ENTROPY.md) shows that a binary clique argument like B122 can fail on this very family.
