# Why four switches cannot wrap two independent five-bit packets

A natural twelve-bit construction starts with five data bits in each of two three-coordinate blocks, adds two switch bits, and transmits a seventh heptagon check. For each switch setting $s\in\{0,1\}^2$, allow *any* physical 32-word cube codes $A_s,B_s$ and transmit their full product in the first six positions. Allow the last heptagon letter to depend arbitrarily on the switch and on both five-bit inputs. No encoder of this form can transmit all 4096 messages.

To see why, consider four independent cube codes $A_1,\ldots,A_4$, each of size 32. Their occupied cells are $W_i=A_i+\{0,1\}^3\subseteq\mathbb Z_7^3$. Each has $32\cdot8=256$ cells because its message cubes are disjoint. Let $a(y)=\sum_i\mathbf1_{W_i}(y)$. Its total signed deficit from multiplicity three equals $3\cdot343-4\cdot256=5$.

On each of the 49 lines parallel to a fixed physical axis, each $W_i$ covers an even number of cells. This follows because every message cube that meets the line supplies a disjoint pair. The sum of $3-a(y)$ on a line is therefore an odd integer, since the baseline line sum is 21. Its absolute value is at least one. Summing the triangle inequality along these disjoint lines gives $\sum_y|3-a(y)|\ge49$. Let $U$ count cells contained in all four $W_i$. Only $a=4$ contributes a negative deficit, exactly $-1$. Thus

$$5+2U=\sum_y |3-a(y)|\ge49,\qquad U\ge22.$$

Apply the same proof to the four second-block codes $B_s$. Their six-dimensional product occupancy sets have at least $22^2=484$ common observation cells. At each common observation the receiver has a possible prefix message from every one of the four switch settings. The four full messages are distinct because the switch is part of the payload. Their checks would need four pairwise distinguishable letters in one physical heptagon. That heptagon can carry only three.

Even allowing the encoder to discard arbitrary payloads from these products gives a finite cap. Every original four-way observation must lose at least one of its messages. A removed six-coordinate prefix covers only $2^6=64$ cells, so at least $\lceil484/64\rceil=8$ of the original 4096 messages must go. Thus any such restricted encoder carries at most **4088** messages. The current seven-coordinate improvement threshold of 3904 lies below that cap.

The same count applies to four cube codes of differing sizes. The common intersection has at least $(8\sum_i |A_i|-980)/2$ cells whenever that expression is positive. In particular four 31-word books still have at least six common cells. The obstruction depends on the Cartesian product within each switch branch. An encoder that couples the two three-coordinate blocks can change the six-dimensional intersection pattern. [Physical occupied-cell model](../../dual/cycle3_energy/COATING.md) · [Pair-dependent XOR test](README.md)
