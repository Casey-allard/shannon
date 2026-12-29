# What can the unchosen positions transmit?

Casey's two-stage question suggests a different use of the [Stage 26 cyclic gluing identity](../../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_box_gluing/README.md). Instead of specifying every available set in advance, leave two consecutive sets open. Unlike [preassigned partial words](OCCUPIED.md), the receiver need not identify a first-stage pattern before the second choice. No mask is sent.

## An actual gain in two uses

Start with the nine messages
~~~
02  10  14  22  34  36  41  60  64
~~~
Neither 3 nor 5 occurs in the second position. Retire 64 and add 53 and 55. Both new messages have first note 5, so only first notes 4, 5, 6 can interfere. Of the surviving messages only 41 and 60 have such first notes. Both 3 and 5 separate from both 1 and 0, and from each other. Thus ten messages work. This recovers the known optimum since each adjacent pair of first notes has at most three messages and each message is counted twice. The gain is an explicit mechanism, not a new numerical record.

## Eliminate the two open sets exactly

Let $H$ be any finite suffix confusability graph, including an arbitrary power of the channel. A position on a seven-cycle holds an independent set of suffixes. A message uses an edge and a suffix present at both ends. The seven edges are the seven first notes. For a given suffix the chosen edges must be disjoint. Different suffixes on incident edges are separated because they occur together in the shared independent set. Conversely every code has this form by putting the union of the two incident suffix sets at each vertex.

Fix five consecutive independent sets $B_0,\ldots,B_4$. Leave the last two positions open. For each suffix $x$ take the binary string of its five memberships. Let $b_x$ be the maximum number of disjoint adjacent pairs of ones on this path. Count one endpoint opportunity each for an odd initial run and an odd final run of ones, except that 11111 counts only once. Call this multiplicity $h_x$. Write $N[Z]$ for the closed neighborhood in $H$. The exact largest size for these five sets is
$$
 \boxed{\sum_x(b_x+h_x)+
 \max_{Z\ \mathrm{independent\ in}\ H}
 \left(|Z|-\sum_{x\in N[Z]}h_x\right).}
$$

Indeed let $Z$ be the messages' suffixes on the edge between the two new positions. For $x\in N[Z]$ neither outside edge can carry $x$, leaving exactly the internal path optimum and the new edge for $x\in Z$. Elsewhere a new endpoint extends its run profitably precisely at odd length. The two gains add on distinct runs. On 11111 the seven positions permit just three edges. All profitable endpoint choices can be made simultaneously since they are subsets of $B_0,B_4$ respectively and avoid $N[Z]$. This proves both directions. In the example use the sets 024, 024, 024, 246, 146 (digits denote members). The initial score is nine. Choosing $Z=\{3,5\}$ pays once for 4 and earns two.

Maximizing over the five sets gives $\alpha(C_7\boxtimes H)$ exactly. For $H=C_7^n$ this separates the value of unused positions from the number of displaced opportunities at **every** length. The rate still requires controlling that optimum as $n$ grows. A single missing set cannot introduce a suffix absent everywhere else, since every edge needs two ends.

## Tested on the 367 seed

Use the [Ocean seed](OCEAN_AUDIT.md) and take first-note slices $S_i$. At position $i$ put $S_{i-1}\cup S_i$. Fix five consecutive positions as above. In the first orientation the base is 317. There are 153 suffixes available without paying anything. Exactly 50 can be chosen, including a realizing set with 48 absent from all five initial positions. The other starts give the same total 367. The signed coordinate rotation of the seed transports these tests to every axis.

For each start the checker covers the suffixes of zero cost by as many cliques as the chosen seed slice. Then it releases any one opportunity of multiplicity one and covers the enlarged region with at most one more clique. A suffix of multiplicity two cannot be released for cost one. Across seven starts all 733 covers pass. Thus a gain over the seed using these fixed five sets needs **at least two displaced opportunities**. This conclusion permits arbitrary replacement of the entire remaining slice. It does not apply to other five-set choices.

Run [unused.py](../checks/unused.py) with the [audit input](OCEAN_AUDIT.md#reproduction) from the campaign.
~~~bash
python3 -B checks/unused.py "$OCEAN/pairpass3/strongest.json"
~~~
It checks all 128 membership masks by disjoint edge enumeration and verifies the nine- and ten-message families directly. The general identity uses no heptagon-specific assumption on the suffix graph. The numerical checks refer only to the stated heptagon examples.
