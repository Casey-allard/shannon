# Two punctures can exclude a common law that passes each separately

Use the [record dual](UNIFORM.md#keeping-the-record-condition-in-the-dual). Scale the capped probabilities by the target size, so each word has weight at most one. In length two with target ten, give each independent set of the cut graph $H_i$ budget $A_1=3$. Index coordinates by 0 and 1. Here $H_i$ requires the pair to separate at $i$ and to be confusable at the other coordinate. Any separated family in an independent set punctures at $i$. An adjacent box, meaning a product of two adjacent pairs, has budget one by separation.

## With all adjacent boxes imposed

Take the following 31 candidates in the heptagon square.
```
01 02 03 04 05 10 12 14 15 16 20 21 23 26 31 32
34 35 36 40 43 45 46 50 53 56 61 62 63 64 65
```
Each individual cut together with **all 49 box constraints** permits mass at least ten. The two cuts together with the box constraints imply mass at most
$$
 \frac{109}{11}<10.
$$
In particular no common fractional law at target ten exists. This example requires the exact one-letter budget three for the displayed dual calculation.

[The verifier](../checks/fibers.py) gives the two primal assignments with denominators six and two, of total mass $61/6$ and $10$. Scaling the former down gives the target. It checks the box sums and recursively checks every independent set by branching on its first positive-weight vertex. The upper certificate lists 13 independent sets across the two cuts and six boxes with integer multiplicities. The sum of their budgets with those multiplicities is 109 and every candidate is covered at least 11 times. A numerical linear program located the assignments. Only the integer checks enter the proof.

## A product gap for the cut-only test

A different 15-point universe $U$ is the union of the following three disjoint parts. Each row specifies an independent set for the indicated cut.

| Site deleted | Labels |
|---|---|
| 0 | 12 20 21 45 54 |
| 1 | 02 25 26 41 52 62 |
| 1 | 14 33 56 65 |

On $U^t$ consider all cuts deleting exactly one coordinate per block. For target $10^t$ and the weaker strict-record threshold $10^{t/2}$ per independent set, each cut individually admits a capped law. The **combined** bounds imply total mass at most $(3\sqrt{10})^t$. This tests the stated inequalities only. Powers of the ten-word square are not strict records.

For each cut choose a ten-point support in every block according to its deleted site.

| Site | Seven labels | Three labels |
|---|---|---|
| 0 | 21 41 02 12 52 62 33 | 45 65 26 |
| 1 | 12 14 20 21 25 26 33 | 54 56 62 |

The seven give each deleted letter once. Their cut graph contains $\overline{C_7}$ on those letters. The three induce a clique. The verifier checks these claims and the one-block independence upper bound three. The product cut graph contains the strong product of these disjoint-union graphs, since at least one block must supply a separation and every block is confusable on the retained coordinate. Its independence number is at most
$$
 (1+7/T)^t<10^{t/2}.
$$
Indeed on the seven use unit vectors proportional to $(1,\sqrt{2u}\cos(6\pi j/7),\sqrt{2u}\sin(6\pi j/7))$ for deleted letter $j$, orthogonal for adjacent cycle letters. Their squared overlap with the first axis is $T/7$. Use one new unit vector orthogonal to this space for all three clique members. Split the handle's squared norm between the two spaces in ratio $(7/T):1$. Each squared overlap becomes $1/(1+7/T)$. Tensor and apply Bessel on an independent set. Unit weights on the chosen product support therefore suffice for that cut.

Conversely take products of the first table's parts. Each of the $3^t$ cells is independent for its own cut since any separation between two members persists on a retained site. Adding the budgets gives the claimed joint bound. For the literal one-block budgets three this already excludes ten by the sum nine.

The example isolates the gain from mixing cuts. It has an even simpler solution if the box constraints are available. The verifier supplies eight confusable boxes and a matching eight-word separated family, proving maximum size $8^t$ on $U^t$ by products. This is why the 31-point test above matters. Neither example yields a uniform saving on near-theta candidates. A capacity argument would need a cover or another obstruction on **every** relevant candidate, with attention to how many words it covers.
