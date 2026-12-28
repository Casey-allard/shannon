# Many initial private choices can coexist with dense conflicts

The question in [G10](G10.md) concerns codes **at the limiting rate**. B64 gives one exceptional observer. Here every word gets an exponential private list on the pentagon and every list has high mean conflict with other lists. This is a calibration counterexample. No unconditional heptagon example at its unknown limiting rate is claimed.

## A constant-composition construction

In a length-two pentagon block put $a_j=(2j,4j)$ modulo five for $0\le j<5$. These are independent. Give $a_j$ the option $b_j=a_j+(1,0)$ if $j<4$, as well as staying. Among the five original labels $b_j$ is confusable exactly with $a_j,a_{j+1}$, by direct subtraction. Thus each allowed rival strictly increases the index. This is a special case of ordering an arbitrary code and allowing only options whose other rivals in that code come later.

Take $k$ a multiple of five and use strings of $k$ blocks with exactly $k/5$ occurrences of each index. Their number
$$
 m=\frac{k!}{((k/5)!)^5}=5^{k}e^{-o(k)}
$$
has the optimal pentagon rate in length $2k$. Each label has a clique of $L=2^{4k/5}$ options obtained by independently using the allowed moves, including staying. Every option is private. Indeed any confusable original must weakly increase the index in every block. The index sum is fixed among the retained labels, so the original is unchanged. The same proof works with any ordered block code and per-label cliques having only forward rivals, using a type class for equal list sizes.

## Direct count of interfering options

For a given original, pair its $k/5$ occurrences of 3 bijectively with those of 4. Swap the two indices on any subset of these pairs to form another label in the code. Under independent uniform options at the two labels, one swapped block is confusable with probability $1/2$ since only the index 3 can move, and has to. Unswapped blocks always remain confusable. Thus the mean other-list degree over the given list is at least
$$
 L\left((1+1/4)^{k/5}-1\right).
$$
This holds at every label. Even retaining arbitrary subfamilies of labels at limiting rate and arbitrary exponential sublists cannot reduce the mean to list length times $e^{o(k)}$ for equalized sizes. Otherwise deleting options above four times the mean and equalizing the surviving half-lists on at least half the labels would contradict [M99.29](CLIQUES.md) for the pentagon. Equivalently the one-marginal polynomial bound applies to uniform occurrences and Jensen's inequality for the log degree. This strong statement uses the pentagon bound, not the swap count alone.

## What changes during a sweep

Initially there are at least $L$ current private choices at **every** word. Nevertheless [the short update bound](PEELING.md) at $K=1$ implies that, for each fixed $0<b<(2/5)\log 2$, one can change an exponentially small fraction of the words and leave fewer than $e^{2kb}$ current private options at each untouched word. A proof by contradiction has to explain why this loss of freedom cannot happen on the heptagon. The example rules out using initial individual flexibility as a graph-independent shortcut.

## Gemini's independent control and a second proof

[Gemini G10](G10.md) returned a second ordered construction and a useful collision argument. On the diagonal $(j,2j)$ use $(j,2j+b)$ with $b$ binary, allowing $b=1$ only at indices below four. Again the only new possible original is the next index. Take words with index sum $2k$. There are at least $5^k/(4k+1)$ by symmetry and unimodality of the coefficient sequence of $(1+z+\cdots+z^4)^k$. For the latter, convolution with the five ones takes successive differences equal to the entering minus the departing coefficient, nonnegative up to the new midpoint by symmetry and unimodality. At least half the indices of each word are below four. Use any $\lfloor k/2\rfloor$ such positions for a common list length. This achieves any fixed entropy density below $(\log2)/4$ eventually in physical length $2k$. At odd $k$ the floor precludes the exact finite lower bound with that endpoint exponent suggested in G10.

For any retained $m'$ labels and $L'$ choices per label, map each occurrence $(x,b)$ to the index string $x+\mathbf1_S b$ for a uniformly random subset $S$ of the $k$ blocks. There is no wrap. Equal images force physical confusability. Indeed at a selected axis $y-x=b-b'$ gives $2(y-x)+b'-b=b-b'$, while an unselected axis requires $y=x$. For a pair capable of collision, the probability is $2^{-d_H(b,b')}$. Where the bits differ the subset membership is forced, and where they agree the indices must also agree. At distance $j$ each occurrence has at most $\binom kj 2^j$ potentially colliding partners since each differing position has just two possibilities for the other index.

By Cauchy the expected ordered collision count is at least $(m'L')^2/5^k$. Bound all pairs at distance at most $\epsilon k$ by the preceding count and all farther pairs by $2^{-\epsilon k}$ times total ordered conflicts. For mean other-list degree $D'$ this gives
$$
  1+D'/L'\ge 2^{\epsilon k}\left(\frac{m'}{5^k}-
                   \frac{\sum_{j\le\epsilon k}\binom kj2^j}{L'}\right).
$$
For any positive list rate take $\epsilon>0$ sufficiently small. At optimal label rate this forces exponential excess. The same collision proof applies to the first construction by using $x+\mathbf1_S b$ on the ordered indices $x$ of $(2x,4x)$, since $4\equiv-1$.

On the heptagon G10 verified forward order on one designated axis of an arbitrary code block. For a label with first letter at most four, a different original confusable with its positive slide has first letter larger by two. Average over translations so that at least $5/7$ of labels qualify. Using the uniform label type on many copies gives exponential private lists at fixed block length $d$, with the guaranteed log list rate $(5/7)\log(2)/d$ and label rate $\log A_d/d$ for a maximum block. As $d$ grows, this guarantee vanishes. Neither G10 nor the constant-composition argument decides existence of exponential private lists at the heptagon's limiting rate.
