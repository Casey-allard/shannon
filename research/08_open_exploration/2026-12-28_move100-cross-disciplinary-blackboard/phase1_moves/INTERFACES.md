# Which missing edges can carry extra messages?

[G126](../G126.md#adjudication) suggested splitting the two heavy sets because very few pairs actually collide. [THREE](THREE.md#a-construction-on-707-words) uses only label separations. Here we allow **all** physical separations across the heavy sets and between neutral and marker sets at once. There is still no gain at any length until at least one marker can separate from a heavy word on its adjacent side.

## A random choice of representatives

Let the five internally separated parts be $K,A,U,V,B$ in cycle order and let $w_i$ be their sizes. Nonconsecutive parts separate. If a random transversal selects one word per part, uniformly within each part, and every consecutive pair is confusable almost surely, then at every length the physical independence number equals the maximum separated pattern weight on the pentagon with weights $w_i$.

Indeed choose independent transversals at different sites. Retain words using only the selected representatives, then project each survivor to its labels. This is injective and preserves separation. A word survives with probability the reciprocal of its label weight, so the expected total projected weight is exactly the original count. The other direction expands each label freely. The same argument works alongside other channels, with an extra internally separated common class, or with partial patterns and blanks. It permits arbitrary correlations inside the code. No label information is sent to the decoder.

## Applying the criterion

The [physical checker](../checks/interfaces.py) gives these numbers of confusable pairs.

| Pair | Actual | Possible |
|---|---:|---:|
| $K,A$ | 5 | 25 |
| $A,U$ | 27 | 1650 |
| $U,V$ | 1943 | 108900 |
| $V,B$ | 25 | 1650 |
| $B,K$ | 5 | 25 |

Both edges touching $K$ give bijective matchings. The heavy pair $U,V$ has a perfect matching too. Now **complete only** $A,U$ and $V,B$ to all possible conflicts. Choose a uniform $K$ with its matched $A,B$ and independently a uniform matched pair $U,V$. The criterion applies. Thus the completed 707-word model has capacity exactly $32+330 f(1/66)$, including arbitrary message-dependent choices of the 32 common words (binomial placement). This proves much more than invariance of a first derivative on deleting the 40 neutral edges. Even deleting another 106,957 heavy edges in the physical arrangement changes no finite optimum.

In particular if a physical code exceeds the weighted optimum at its length, for **every** heavy perfect matching there must be two distinct words with the following property. At each position they coincide, follow a matched edge at the neutral or heavy pair, or use one of the two marker-to-heavy interfaces. At least one of the latter comparisons separates them, and every separation between them is of this latter kind. Otherwise the code would work even after reducing the completed graph to the selected matching on the heavy side, where the same averaging proof applies.

For the actual interfaces the criterion fails sharply. There are only five possible transversal pentagons, one through each neutral, with ten distinct heavy vertices. No distribution supported there has uniform heavy marginals. The remaining heavy vertices admit 325 disjoint matching edges. Deleting all other conflicts therefore gives the physical upper bound $32+325+5\sqrt5$ per block by the pentagon handle and orthogonal direct sums. Failure of the uniform criterion does not prove a gain. A construction must use the extra distinctions consistently across messages. A construction purely on the weighted pentagon can still beat the current heptagon benchmark if it reaches the [sparse target](RARE_MARKERS.md).

Run in the [Ocean reproduction](OCEAN_AUDIT.md#reproduction) directory with the same arguments as the cover checker.

~~~bash
python3 -I -B "$checks/interfaces.py" "$tmp/atoms.json"
~~~
