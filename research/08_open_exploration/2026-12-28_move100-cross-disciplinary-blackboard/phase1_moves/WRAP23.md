# Twenty-three signals from seven distinguishable choices

Casey's proposed $23/7$ lies strictly inside the current capacity interval. A direct reduction of labels modulo seven aliases them. A seven-step schedule of independent one-letter codes has at most $7\cdot3=21$ slots even with phase disclosed. The assumption to drop in the [chain](CONTRACT.md) and row tests is that only already distinguished choices survive the cut. Keep a whole ring of alternatives alive.

## Exact one-step ratio from the ten-square picture

Use $H=C_7$, $P=K_1$, plus for disjoint union and multiplication for strong product. In $H^2$ take
$$
 S=(\{0,2\}\times\mathbb Z_7)\cup\{(4,0)\}\simeq 2H+P.
$$
Then $\alpha(S)=7$ and $\alpha(SH)=2\cdot10+3=23$. Indeed $\alpha(H^2)=10$ by the ten squares in the [checker](../checks/wrap23.py) and the adjacent-row bound (each pair carries at most three, each word counted twice). Use those ten pairs in each full row and three final notes on the isolated point. Even if each row is initially read as three notes, its unchosen positions matter. Freezing the original seven words allows only 21 continuations.

## Exact limit of renewing whole rings and points

At a cut retain any disjoint union of rings and points. Append one use, then encode any new such union into the available graph by a map preserving distinguishability. Adjacent labels may collapse. This permits regrouping across all components and variable inventories. It excludes overlapping residual components. Give each ring value $\sqrt{10}$ and each point value one. **Value grows by at most $\sqrt{10}$ per step.** This is tight over two steps by keeping one ring then extracting ten points. In particular one cannot renew seven copies of $S$ into 23 copies in one step.

Here is the finite lemma. An induced seven-cycle in $H^2$ has at most six mutually distinguishable vertices outside its closed neighborhood. The checker translates one cycle vertex to zero and generates all paths of distinct adjacent vertices, forbidding earlier chords and requiring closure at length seven. There are 816 different vertex sets. For each, remove the union of all seven closed neighborhoods. To find seven separated vertices in the rest, try each possible first vertex and recurse after removing its closed neighborhood, with the alternative of skipping that vertex. All fail. This is finite exhaustive evidence with a short reproducible verifier.

For the value bound, each output ring either maps to an induced cycle or has four mutually distinguishable images. Indeed losing any cycle edge leaves a path admitting four independent vertices. Collapsing an edge while retaining all others contradicts separation at distance two. Replace any broken ring by four points, which increases value and preserves all external separations. Each remaining ring lies in a single connected input component. In an $H$ component after expansion one can keep one ring or at most three points. In an $H^2$ component write $a,b$ for retained rings and points. If $a=0$, then $b\le10$. Otherwise take one ring and select triples in the others. The lemma gives $3(a-1)+b\le6$, so $a\sqrt{10}+b\le3\sqrt{10}<10$. Summing proves the bound. A final extraction costs no extra factor since three is below the ring value.

This excludes a whole mechanism even with arbitrarily many copies at each cut. It does not exclude $23/7$ for unrestricted codes. To exceed the bound the interface must retain more general confusability than disjoint rings and points or change the one-letter renewal rule. In particular the seven initially resolved choices here are a comparison of packing numbers, not seven prior messages that remain separately decodable after the repacking.
