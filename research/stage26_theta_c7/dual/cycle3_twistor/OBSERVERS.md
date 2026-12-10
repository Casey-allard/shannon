# Which of the seven words did the observer see?

The user proposed treating the central self-pair as a positive observer hit. Take a yes/no probe at a chosen word $p$. It returns one on hidden word $x$ when their cube neighborhoods intersect, including $x=p$. The probe at the origin returns one on all seven candidates. An equality-only sensor at the origin would return one on the origin and zero on the other six. Each interpretation makes the center observable, with different resolving power.

With closed-neighborhood probes, three off-center positions identify all seven. Use $(1,1,1)$, $(1,-1,-1)$ and $(-1,1,-1)$, in that order, with signs interpreted modulo seven.

| Hidden word | Probe returns |
|---|---|
| $0$ | 111 |
| $+e_1$ | 110 |
| $-e_1$ | 001 |
| $+e_2$ | 101 |
| $-e_2$ | 010 |
| $+e_3$ | 100 |
| $-e_3$ | 011 |

Two yes/no observations have at most four outcomes. Thus three is the exact minimum, including for adaptive probes. If probes must themselves belong to the seven candidates, each of the six noncentral probes excludes only its opposite. Distinguishing the origin from every neighbor then requires all six.

The same construction identifies the origin and $2n$ signed axis neighbors in every dimension with exactly $q=\lceil\log_2(2n+1)\rceil$ binary probes. Give each axis a different complementary pair of nonconstant $q$-bit strings. There are $2^{q-1}-1\ge n$ pairs available. Use one representative as that axis's column across the probes, writing $+1$ for one and $-1$ for zero. The two signs read complementary strings, and the origin reads all ones. The number of candidates proves the matching lower bound on queries. [Exact checker](observer_hits.py)

These signatures describe an **active observation system**. The confusability graph specifies which pairs of inputs could produce a shared channel output. It does not supply several simultaneous closed-neighborhood queries for a single transmitted word. Consequently identifying the seven candidates with probes and packing mutually nonconfusable channel inputs are different operational tasks. If one wants to use such probes in a zero-error protocol, their physical implementation, transmission cost and the receiver's available observations must all be specified.

For a concrete channel with the heptagon graph, a letter $x$ can produce either $x$ or $x+1$ modulo seven. An observed output $(0,0,0)$ is compatible with four candidates in the table, namely $0,-e_1,-e_2,-e_3$. Adding the self-hit matters to this list. The receiver still needs further information to distinguish the four possibilities.
