# A mixed pair at a single prescribed coordinate

[Move 97](../../2026-12-27_move97-localized-extraction/AVOIDANCE.md) bounded mixed avoidance on a prescribed block. At a singleton its size bound is $3A_{n-1}$. The [record](RECORD.md) restriction makes this useful on every site simultaneously. Here we give a coloring proof, localize it to **each component**, and extend it to partial words. The hidden assumption in transferring the [full projection](../../../02_discovery_stages/stage21/routing_twistor/ROUTING_TWISTOR_REPORT.md) is that a pair without one-step differences has identical exteriors. In a partial code the two exteriors can require different sets of letters. Even nested sets of requirements can be handled.

Fix site $i$. On words fixed at $i$ let $H_i$ have edges exactly for pairs separated only at $i$. Write $e_x$ for the partial assignment off $i$, regarded as a set of (site, letter) pairs. Let $B_i$ consist of the distance-two edges in $H_i$ on which neither $e_x\subseteq e_y$ nor $e_y\subseteq e_x$.

**Coloring lemma.** On every independent set of $B_i$ the induced graph of $H_i$ is three-colorable. This concerns induced subgraphs after vertex removal, not deleting just the marked edges.

**Proof.** Work on the retained vertices. Order by inclusion of exterior assignments, breaking ties among equal assignments by a fixed order. Call the minimal elements roots. Comparable vertices are adjacent in $H_i$, because their exteriors are confusable and the code is separated. Moreover, for adjacent vertices their two downward closures together form a clique. Indeed weakening either exterior preserves confusability. Such a clique has at most three elements since its site letters must be mutually separated.

Distinct adjacent roots must be at distance three. Color roots using a three-coloring of the seven-cycle of step three. Each nonroot has one or two root ancestors. A vertex with two has only those two neighbors by the clique size bound, and takes the remaining color. Vertices having different unique roots cannot be adjacent, since the two vertices and the two roots would form a four-clique. Nor can a one-root nonroot $y$ be adjacent to a foreign root $z$. The two roots would have distance three and $y$ would complete their triangle, necessarily at distance two from **both**. Thus $y$ and $z$ would be comparable and $z$ would also be its ancestor. Finally, among vertices with the same unique root, the four possible letters form a four-vertex path in the separation graph. Use its bipartition and the other two colors. This completes the proof.

## What a record forces

For a full code $B_i$ is exactly the graph of pairs with a two at $i$, at least one one elsewhere, and no other separation. Each color class punctures injectively to a separated $(n-1)$-code, recovering the singleton bound. For a strict full record $M=R^n$, a vertex cover of $B_i$ therefore costs at least $M-3A_{n-1}>(1-3/R)M$. Even a maximal matching has more than $(1-3/R)M/2$ edges. The edges for different sites are disjoint as pairs. On **any** block of $k$ sites this gives more than $(1-3/R)kM/2$ actual mixed pairs with one separating site, whenever $R>3$. They may reuse vertices.

For a [minimal partial witness](REASSEMBLY.md) and **each** component $C$ of $H_i$, (1) of [RECORD](RECORD.md#selective-erasure-gives-a-local-constraint) bounds the weight of each color by less than $w(C)/r$. Thus every vertex cover of $B_i[C]$ costs more than $(1-3/r)w(C)$. Packing edges with vertex capacities $w_x$ gives total edge mass above $(1-3/r)w(C)/2$. To see this, repeatedly put the smaller remaining endpoint capacity on an edge and subtract it at both ends. Saturated vertices cover the graph when no edge remains, and their weight is at most twice the packed mass. Summing over all components and sites forces more than
$$
 \tfrac12(1-3/r)\sum_x d(x)w_x
$$
in assigned pair mass, with vertex capacities renewed at each site. The coefficient tends to $0.047875\ldots$ at $T$.

Each packed edge has either a real one-step difference, or a fixed position private to each endpoint relative to the other. In the latter case the two partial exteriors agree on every jointly occupied position. **Both directions** of missing occupancy are required. A one-sided extension cannot supply the obstruction.

## Why this still has a gap

Take seven words labeled by their letter at site $i$. Give each cycle edge $(a,a+1)$ a private site on which just those two words are fixed, to 0 and 3 respectively. Each word has cost three. The code is separated. Adjacent labels separate at their private site by a three. Other distinct labels separate only at $i$, with no one-step difference off $i$. The graph $H_i$ is the complement of the seven-cycle. Its seven distance-two edges have incomparable exteriors. The largest independent set has size two and the single-site closed-neighborhood minima are five and seven at sizes one and two, so even the strict test at $i$ passes. Yet **there are no Move 97 mixed pairs at all**. Each private site fails the expansion test, as it is used by just two words. This is a control for one graph, not a smallest witness.

A prospective contradiction has to use different sites together. In particular, for a full record, linear mass in matchings is much less than the exponential multiplicity in [FOCUS](FOCUS.md) at other support sizes. It cannot simply be substituted for an exponential rate improvement. For partial codes the open issue is whether the two-way escapes can themselves satisfy the constraints at their private positions. [Checks](../checks/reassembly.py) verify the local geometry, the private-site control and a nonvacuous record instance.
