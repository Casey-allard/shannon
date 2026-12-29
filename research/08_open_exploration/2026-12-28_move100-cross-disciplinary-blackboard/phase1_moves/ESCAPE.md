# When a coordinated change can escape the seed

[Move 99](../../2026-12-27_move99-configuration-entropy/MASKS.md) observed that a simultaneous change can survive single-axis locking. Its line analysis fixed an alphabet. Here allow new words from the entire channel after every change, including changes coupling arbitrarily many blocks.

Let $W$ denote the 367 five-note words from the [Ocean audit](OCEAN_AUDIT.md). Start at $W^m$ for any $m\ge1$. In each step remove at most four **whole messages** and insert at least as many, maintaining zero error. There is no bound on the number of steps or on how many coordinates of a message change. **Every reachable code still has size $367^m$.** A temporary decrease in size, or a simultaneous replacement with wider support, is outside the argument. This does not cover Ocean's recursive partial words.

## The alternatives

Partition the five-note words touching exactly one seed word into classes $V_i$ by that seed index. Here touching means closed confusability, equivalently intersecting binary output boxes. The [checker](../checks/escape.py) finds 357 singleton classes and ten two-element cliques. Among the ten alternatives, conflicts form five disjoint edges. Thus the induced graph on their union with the seed is 357 isolated vertices and five four-vertex paths. Denote this 377-word alphabet by $L$. Its capacity is exactly 367 by the partition and the seed.

At one block there are $3^5=243$ full transversals. One may change either endpoint of a path to the adjacent interior point but cannot make both changes on the same path. In every power each full transversal in $L^m$ is reachable by single replacements. Changing a letter from an interior point back to its seed can only remove conflicts inside $L$. Hence restoring whole messages to their seed versions in turn is legal. Reverse the sequence to reach the original transversal.

## The deletion test

For any five-note word $x$ let $D(x)$ be all indices $i$ such that $x$ touches **every** member of $V_i$. On $L$ this is the singleton class index. Outside $L$ every $D(x)$ has size at least two, checked over all 16,430 remaining words.

On a connected union $K$ of sets $D(x)$ of outside words with $|K|\le4$, designate any one index $b\in K$. We can assign **every** outside word with $D(x)\subseteq K$ to an index in $D(x)\setminus\{b\}$ so that words assigned the same index are mutually confusable. Connected means the sets making the union can be ordered with each after the first meeting the preceding union. The checker starts at each distinct set and appends all intersecting sets increasing the size to at most four. It finds 310, 2,360 and 15,590 unions at sizes two, three and four. All 70,060 choices of a forbidden index give a checked assignment. This assertion concerns the seed only.

Suppose a step starts at a full transversal. Let $R$ be the removed index tuples. Each inserted word $x=(x_1,\ldots,x_m)$ has
$$
 \prod_j D(x_j)\subseteq R
$$
since it conflicts with any retained representative on that product. If one insertion leaves $L^m$, choose a tuple $r$ in its product. No inserted word entirely in $L^m$ can have index tuple $r$ because it would conflict with that insertion.

At position $j$ take the connected components of the outside sets $D(x_j)$ over all insertions. Their unions are contained in the projection of $R$, so each has size at most four. Use the checked assignment on each component, forbidding $r_j$ when present and an arbitrary index otherwise. On letters in $L$ use their natural indices. Equal assigned indices imply confusability even for a mixed pair, by definition of $D$. Applying these maps to the inserted words gives an injection into $R$ by separation. Every outside word misses $r$ on at least one coordinate and every inside word misses it by the preceding paragraph. This contradicts the number of insertions. If all insertions are inside, the ordinary clique partition forces a full transversal again. Induct over the steps.

In fact a first escape requires some **single block** to have a connected union of at least five indices, even when the total number of removals is large. The proof uses only the component sizes. Run python3 -B checks/escape.py with the same input as the [phase lift](PHASE_LIFT.md#verification).

## How much rearrangement stays inside?

Let $N_m$ count full transversals. Then
$$
 \lim_{m\to\infty}\frac{\log_2 N_m}{m\,367^m}=\frac5{367}.
$$
Indeed components of $L^m$ with $r$ path factors occur $\binom mr357^{m-r}5^r$ times. In each the count is the number $F_r$ of full transversals in $P_4^r$. By [Move 99's two-alternative result](../../2026-12-27_move99-configuration-entropy/LINES.md#exact-answer-for-two-alternatives), $\log_2 F_r/(r2^r)\to1/2$. The single directed edge comes from reversing the names of the two choices in one of the two classes. Taking logs of the product of counts gives the expectation of $(r/m)\log_2 F_r/(r2^r)$ for $r$ binomial with parameters $m,10/367$, defining the zero term as zero. The ratio is bounded by one, giving the claimed limit. This counts alternative codebooks. A receiver knowing only the common alphabet cannot treat those alternatives as extra messages.
