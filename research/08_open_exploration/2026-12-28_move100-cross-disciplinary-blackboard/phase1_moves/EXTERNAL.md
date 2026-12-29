# External lower bound and a ceiling on its alphabet

Jason Champagne's [sixty-round certificate](https://github.com/champagnej/c7-matching-9a/tree/57c1bb18934af4b8b1a687f8e63d58e58edd6140/sixty) implies $\Theta(C_7)>3.2588576710968$.

**Attribution and scope.** We read the published format and integer checker, implemented [a separate evaluator](../checks/sixty.py) with different geometry, inferred relations and binary rounding, and reviewed the mathematical conversion. No upstream code is executed. This is a written, computer-assisted audit of outside work, separate from the repository's Lean lower bound. The [public tracker](https://teorth.github.io/optimizationproblems/constants/9a.html) lists higher provisional candidates including Pulikkoonattu and Shivaram's 3.25885888350982. This audit does not cover those inputs.

## Why the verification works

A partial word fixes some positions and leaves the rest free. Every pair must be separated on a coordinate fixed by both. Put $d(w)$ equal to its number of fixed letters. Give a word weight $t^{-d(w)}$. On disjoint positions multiply weights and on separated unions add them.

1. Each concrete leaf is a union of binary output cubes, one per five-letter word. Verify exact disjointness by volume. Disjoint output sets also give all valid separation comparisons of leaf labels. The two orientations exchange auxiliary roles without changing the even set or the combined odd set.
2. A public node is a union of products with aligned splits. Every pair of terms must separate on one side. Compute the two-bit mask of parities of ordinary words that can touch a public partial word. Product masks use addition modulo two and a free block touches both parities. Keep multiplicities by mask and fixed count.
3. On the private trees propagate relations by testing every pair of product terms in the two expansions. Verify separations inside each label independently. The ordinary spine on the physical five-blocks partitions the product into $N$ (even) and $A,D$ (odd) by the four parity cases. Construct it alongside the extended labels with unused private coordinates free. The initial even and odd weights follow by multiplying parity counts by 322 and 45.
4. For each later list all rows use the **same** private forest. Distinct rows must separate on the public part or on a common private tree. Split the result into $P$ if the public mask includes even and $Q$ otherwise. Their separation is inherited from the row code. Also $Q$ separates from $N$ on the public positions. These are the only extra comparisons introduced at a call. Use the preceding round's public part on the left spine and reserve a fresh disjoint interval for its private part. Within a node all uses of the same call share that placement. Other nodes receive separate intervals. A repeated table still calls the previous round. Total length is finite by induction.
5. Evaluate the 18 terminal patterns with the same tests. Every pattern fixes at least one block because each nonstar tree label requires an occupied right factor. Lower rounding in units $2^{-224}$ gives excess weight above $2.17\cdot10^{-11}$ at the displayed rational $t$. A separate review checked the layout and reported agreement using direct Lee neighborhoods. The adjacent last-digit cutoff serves only as a negative control.

With $M$ the finite layout length and $a_n=\alpha(C_7^{\boxtimes n})$, for $n\ge M$ fill each word's free coordinates and the remaining tail with an optimal code of length $n-d(w)$. This gives $a_n\ge\sum_w a_{n-d(w)}$. By continuity the weight sum exceeds one at some $r>t$. Induction gives $a_n\ge r^n\min_{j<M} a_j r^{-j}$, proving strictness of the lower bound.

## Original restriction on the same input

We computed a fractional clique cover on the union of all 1,017 five-letter seed and public leaf words. The linear program used output cubes as candidate cliques. We solved the tight equalities on the resulting support by rational elimination. Only the integer [witness](../data/cover372.txt) is needed. The first line is the denominator $D$, followed by output centers and positive integer weights of sum $372D$. Each center is encoded in little-endian base seven and covers that vector minus $\{0,1\}^5$. The [check](../checks/cover.py) verifies that **6,163** distinct blocks have coverage at least $D$, including all 1,017 inputs. No optimality of this cover is assumed.

Sample an output independently at each site using these weights divided by $372D$. A fixed block in the covered set is accepted with probability at least $1/372$ and a free block always passes. Different messages' acceptance events are disjoint. Hence $\sum_w 372^{-d(w)/5}\le1$ when each block is entirely fixed from the covered alphabet or entirely free. Even an arbitrary new schedule over the enlarged set has root at most $372^{1/5}=3.26669500135\ldots<T$. Each site may use a different fixed automorphic image with its own output law. Message-dependent choices are a distinct problem. This result cannot upper bound unrestricted capacity, since there are 16,807 possible blocks.

## Extending the final forest

The sixty-round cutoff is a schedule choice. Keep the pinned input, run its sixty rounds, then repeat the final forest on all eleven widths twenty more times before using the terminal patterns. Each repeat uses fresh space as in step 4 above. No convergence assumption enters.

At $t=3.2588576710969$, the original sixty rounds fail the lower-weight test. The [same checker](../checks/sixty.py) at depth eighty returns an excess of
$$
2617244379212220971237124574890375688215719892885340043\,/\,2^{224}>9.70\cdot10^{-14}.
$$
All fixed-point divisions round down on nonnegative inputs. An independent reviewer using 55-place downward decimal arithmetic and a separate recurrence with the same loader and cube geometry obtained margins of approximately $-4.10085207\cdot10^{-13}$ and $+9.70789895\cdot10^{-14}$ respectively.

Thus $\Theta(C_7)>3.2588576710969$ by the filling argument above. The 372 ceiling still applies. This small improvement to the local audit remains below the provisional Ocean value.
