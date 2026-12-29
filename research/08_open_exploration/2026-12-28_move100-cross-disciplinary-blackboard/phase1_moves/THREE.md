# Which unchosen words carry the gain?

The [escape theorem](ESCAPE.md) kept the alternatives of one seed and bounded the size of a change. Drop both assumptions. Allow arbitrary codes over the entire [Ocean library](OCEAN_AUDIT.md), including arbitrary message-dependent whole-block holes. No channel output reveals a choice of arrangement. The gain requires three specific kinds of physical words to occur as alternatives at the **same** sites.

## Three deletions with exact capacities

Let $U$ be the 1,352 five-note words, $W=N\cup A\cup D$ including exits, and $X_i=f^iW$ for the order-four isometry in the audit. Write $P=X_0\cup X_2$ and $Q=X_1\cup X_3$. Mark three disjoint classes.

* $J$ consists of the ten nonseed words touching exactly one word of $W$. The same ten work for each $X_i$ by invariance.
* $Q\setminus P$ and $P\setminus Q$ each have 580 words.

The remaining 182 words are unrestricted throughout. In particular the 60 words outside all four seeds and $J$ survive every deletion.

Deleting **any one** class leaves a channel of capacity exactly 367 per block. Each remaining alphabet contains an entire seed. For the reverse inequality the [integer checker](../checks/ocean_cover.py) verifies [1,342 words](../data/noJ367.txt) after deleting $J$ and [772 words](../data/par367.txt) after deleting $Q\setminus P$. Apply $f$ to the latter cliques for the third deletion. The certificates came from solving fractional output covers then solving the tight incidence equations on positive columns by rational elimination. Only the integer sums are needed. Reproduce with the ocean_cover command in the [audit](OCEAN_AUDIT.md#reproduction).

A cover charges output cells, and a word accepts its binary output box. Normalize by total charge and sample independently at each site. Separated messages accept disjoint events, with a star accepting everything. Thus even if a different class is omitted at each site, $\sum_w367^{-b(w)}\le1$ for $b$ occupied blocks. This applies to arbitrary joint coding.

In contrast, the full block channel has capacity above $R=3.258858884^5>367.5596$. The [audited partial family](OCEAN_AUDIT.md#prefixes-and-the-rate) fixes whole blocks from $U$ only, including prefixes and private roles. Fill the holes and tail in whole blocks with codes over $U$ itself. The same induction gives the claim with $b$ in place of fixed pitch count.

## How much coexistence is necessary?

At each site choose one marked class to discount. For $0<t\le1$, combine $1-t$ times its deletion cover with $t$ times the full 372 cover. The charge is $367+5t$, covering the chosen class to at least $t$ and all other words to at least one. For each message let $k$ count occupied sites in the chosen classes. Hence
$$
 \sum_w t^{k(w)}(367+5t)^{-b(w)}\le1.
$$
This fractional price is sharp. Give half weight for each occurrence in $X_0,X_1,J$, adding multiplicities. Every output sees at most one unit by direct counting, so every clique does too since pairwise confusable notes in a coordinate share an output. For discounting $J$ this gives exactly $367+5t$ in weighted demand. For either other class the same dual certifies the undiscounted price 372 only.

Take $t=1/40$. The checker proves $40(367+1/8)^{3120}<R^{3120}$. For a full length $m$ block code of size at least $R^m$, the fraction with $k\le m/3120$ is at most
$$
 \left(40^{1/3120}(367+1/8)/R\right)^m .
$$
For a partial family with $\sum R^{-b}>1$, normalize these weights to a probability law. Jensen applied to the exponential of $b\log(R/(367+1/8))-k\log40$ gives $\mathbb E k>\mathbb E b/3120$. The same strict inequality holds for the full code by the strict rational comparison.

Choose at each site the least probable of the three classes under that law. The **sum of the sitewise minima** exceeds $\mathbb E b/3120$. In particular more than $\mathbb E b/1040$ sites support all three classes because each minimum is at most a third. Permitting the alternatives only at times reserved for one family of rotations loses the gain. This concerns different messages at a common site. It does not require a particular time order within a message.

The fractional jump already occurs on 712 words $X_0\cup X_1\cup J$. Whether these alone transmit above 367 remains a separate construction question. The proof uses specific heptagon lists and implies no stronger universal upper bound or analogous deletion pattern on the calibration graphs.

## A construction on 707 words

Yes. The [G110 pentagon](../G110.md) and [G111 common core](../G111.md) work together once we release the fixed 322-word core. Use the actual intersection $S=X_0\cap X_1$ of size 32. Pick the smaller endpoint of each of the five conflict edges in $J$ to form $K=\{6110,12277,13158,13358,13677\}$. Let $A,B$ be the words touching $K$ in $X_0,X_1$ respectively. Order the groups as
$$
 K,\quad A,\quad X_1\setminus(S\cup B),\quad X_0\setminus(S\cup A),\quad B.
$$
Each group is separated internally and from $S$. Nonconsecutive groups are separated, including $A$ from $B$. Use all ordered pairs of words in rectangles $(0,3),(1,0),(2,2),(3,4),(4,1)$. For any two rectangles with consecutive first indices, the second indices differ by two modulo five. The checker also verifies the output disjointness of every rectangle pair directly.

The sizes are $5,5,330,330,5$. Thus the noncore pair count is
$$
5\cdot330+5^2+330^2+330\cdot5+5^2=335^2+25.
$$
Use $X_0$ for pairs with either entry in $S$, giving $367^2+25=134714$ messages in total. For an arbitrary number of blocks choose the core positions freely, put any core words there, and pair the remaining sites in order. Distinct choices of core positions separate automatically. With $r$ remaining sites the count there is $112250^{\lfloor r/2\rfloor}335^{r\bmod 2}$, at least $335/\sqrt{112250}$ times $(\sqrt{112250})^r$. The binomial theorem therefore gives capacity at least $32+\sqrt{112250}>367.0373$ on 707 words. Removing any of the three marked classes gives at most 367 by the previous certificates. This proves sufficiency for some gain, well below the audited Ocean rate.

More generally with core size $s$, seed size $m$, and group sizes $k,k,m-s-k,m-s-k,k$ satisfying the same separations, the rate is at least $s+\sqrt{(m-s)^2+k^2}$. With $s=32,m=367$, beating the audited benchmark requires $k\ge20$ in this formula. The five disjoint edges cap a separated subset of $J$ at five. A larger construction needs to change the groups or the decoding rule.
