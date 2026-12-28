# A directed contact requirement on every hypothetical equality sequence

Fix $C\subseteq C_7^{\boxtimes n}$ independent, $|C|=M=T^{n+o(n)}$, along any unbounded sequence. Choose any prescribed $J$ with $k=|J|=\Omega(n)$. For $i\in J$ and $P\subset J\setminus\{i\}$, define $d_i^+(x;P)$ to count $y\in C$ satisfying all three conditions:

1. $y_i=x_i+2\bmod 7$.
2. On $P$ all Lee distances are at most two.
3. Outside $P\cup\{i\}$ all Lee distances are at most one.

Use $-2$ for $d_i^-$. These are counts in the original code. We relax only the coordinates in $P$, and **a three-step difference is still forbidden there**. Unlike the [Move 96 partner count](../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md), we prescribe a particular oriented two-step coordinate. We do not require a one-step coordinate. The proof uses many possible legal evolutions, bypassing the B53 cost of removing contacts.

## Statement

Take $x$ uniform on $C$, $i$ uniform on $J$, and $P$ a uniformly random $\lfloor\delta k\rfloor$-subset of $J\setminus\{i\}$, with $0<\delta<1$ fixed. For **every** sequence $a_n\ge1$ with $\log a_n=o(n)$,
$$
\Pr\{\min(d_i^+(x;P),d_i^-(x;P))\le a_n\}\longrightarrow0.
$$
Consequently for each fixed error tolerance $\epsilon>0$ and $\delta$, some constant $c>0$ makes the two counts at least $e^{cn}$ with probability at least $1-\epsilon$ eventually. Otherwise take a subsequence of violations with $c\downarrow0$, contradicting the first statement. The constant may depend on the sequence and the tolerances.

For each given subexponential threshold we can also take some $\delta_n\to0$ by a diagonal choice. This does not mean every vanishing fraction works. The [outer-code control](SWITCHING.md#simultaneous-restriction-after-a-short-sequence) shows why the distinction matters.

## Proof by random thinning and ordered slides

Thin independently with probability $p=1/(2a_n)$ to a code $C'$. Use a random permutation of $J$, independent of thinning, and the uniform legal update process in [the switching proof](SWITCHING.md#hereditary-restriction-under-the-equality-hypothesis). Condition on the whole permutation for the entropy calculation. The initial random choices of code and order do not contribute to the entropy we use.

At a step with preceding axes $P'$ and current axis $i$, every outgoing arc in the evolving code has to come from one of the original $d_i^+(x;P')$ possibilities, with both words retained. Indeed, each prior bit update can change a separation by at most one on its own axis. In particular every retained word with no retained candidate is a sink for **every** preceding legal history. If $d_i^+(x;P')\le a_n$, this event has probability at least
$$
p(1-p)^{d_i^+(x;P')}\ge p(1-pa_n)=p/2.
$$
The sink count lower bounds the current width, so the log count of legal moves is at least that number times $\log2$. For in-degree use sources instead.

By Chebyshev, the retained size $m$ is between $pM/2$ and $2pM$ except with probability $O(1/(pM))$. On the typical sizes the uniform entropy bound for the whole trajectory is $o(npM)$. On the exceptional event bound it by $nM\log2$, which contributes $o(npM)$ since $p=e^{-o(n)}$. Thus for a uniformly random step in the permutation, the original probability that $d_i^+(x;P')\le a_n$ is $o(1)$ by summing the lower bound and dividing by $kpM$. The same holds in reverse.

Given a step index, $i$ is uniform and $P'$ is a uniform subset of the corresponding size. The failure probability decreases with that size by nested coupling. Its mean over all $k$ sizes is $o(1)$, so its value at $\lfloor\delta k\rfloor$ is $o(1)$ for every fixed $\delta>0$. A union bound over the two signs completes the proof.

## A test for a contradiction

A positive limiting fraction of low directed counts on a chosen linear block and a fixed small positive $\delta$ would now suffice to rule out equality, if forced on every candidate sequence. A useful alternative is to keep the actual legal history in the proof. The conditions above ignore whether *all* two-step differences on $P$ shrink in the same history, and whether initial one-step differences instead become separating. The number of possible partners and the number active together can differ substantially. An argument from a raw mean over pairs must address this distinction.

**Pentagon check.** In the optimal Cartesian power of the diagonal pentagon square every single-axis directed contact graph has five-cycles. A randomly chosen linear fraction of all axes contains both members of linearly many square blocks with high probability, allowing exponentially many candidates. For an arbitrary prescribed linear $J$, even when it chooses only one axis per square, varying the word on each square hit by $P$ by the appropriate signed two-step move leaves the other axis at distance one. A square with both axes in $P$ gives five choices, more than four. These choices give at least $2^{|P|-1}$ independent choices of candidate per sign after excluding the distinguished square. The result is therefore consistent with pentagon equality. For a general pentagon code the proof also works, since every original difference is of Lee size at most two.

## Exact conditional probability for one required shrink

At an earlier axis $j\in P$ suppose $y_j=x_j+2$ and the designated contact axis $i$ is still to come. Let $A,B$ be the current strongly connected components of $x,y$ for axis $j$, ordered by reachability. The required shrink is the event $e_x=1,e_y=0$. If $A\le B$ this has probability zero. Otherwise write $\mathcal P$ for the component order and $L$ for its number of upward closed sets. The conditional probability given the current state is exactly
$$
\frac{L(\mathcal P\setminus(\uparrow A\cup\downarrow B))}{L(\mathcal P)}.
$$
Indeed the two displayed cones are forced to one and zero respectively, and any upward closed set of the remaining induced order extends uniquely. Exchange $x,y$ for a negative two-step orientation. A one-step separation $y_j=x_j+1$ instead requires **avoiding** the event $e_y=1,e_x=0$, evaluated by the same rule in reverse.

There is a geometric cost for the zero-probability case. A path certifying $A\le B$ from $x$ to $y$ advances by two each step in axis $j$, so its length is one modulo seven. A direct arc is impossible because $i$ still separates the two words. Hence the path must have at least eight edges. It can use the same intermediates for many candidates. The formula is conditional on the actual previous choices, so multiplying unconditional fractions would be invalid.
