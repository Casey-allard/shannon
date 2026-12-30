# Exactly how much of two layers can coexist?

Take any two nonempty separated sets $A_0,A_1$ of words of the
same length. They may overlap. For $F\subseteq\{0,1\}^m$ form the
union of $\prod_i A_{u_i}$ over $u\in F$. Allow arbitrary deletions
and ask for the maximum separated size in that union.

[Interfaces](INTERFACES.md) used simultaneous uniform representatives.
Here the uniform marginals need not admit a confusable coupling.
We condition representatives on a partition, then use likelihood
comparison to attain the bound even across different parts.
The partition is the bipartite graph entropy decomposition of
Körner and Marton (see [Simonyi, p. 8](https://www.renyi.hu/~simonyi/grams.pdf#page=8)).
We derive the properties used below.

## Partition

Use the bipartite relation E from the first set to the second with
an edge for physical confusability, including equality. Treat shared
words as separate occurrences. Group isolates on each side in a
separate one-sided bin. If edges remain take a probability law
on E maximizing $H(r)+H(s)$ for its two marginals. Use natural
logs. Write $K=\exp((H(r)+H(s))/2)$. Every nonisolated
vertex has positive marginal, since mixing in an incident edge would
otherwise have infinite positive derivative. Differentiating toward
the point mass on any edge gives
$$
 -\log(r_x s_y)-2\log K\le0.
$$
Equality holds on every positive mass edge by averaging.

Group left vertices of equal $r_x$ with right vertices having
$s_y=1/(K^2r_x)$. In bin c let $a_c,b_c$ denote the two counts.
The maximizing law conditioned on this bin couples uniform
vertices of the two sides on edges, and $a_c r_x=b_c s_y$.
Thus $a_c/b_c=1/(K^2r_x^2)$. For an edge from bin c to bin d,
$r_x$ is at least the left marginal in d, so
$$
 a_c b_d\le b_c a_d. \tag{1}
$$
Isolated bins have no edges. When E is empty the two isolated
bins suffice. A proposed partition needs only uniform couplings
and (1) as certificates.

## Exact finite formula

Put $w_{0c}=a_c,w_{1c}=b_c$ and
$W(u,c)=\prod_{i=1}^m w_{u_i,c_i}$ for bin strings c. The answer is
$$
 \boxed{\displaystyle\sum_c\max_{u\in F} W(u,c)} \tag{2}
$$
with an empty maximum taken as zero.

Assign every retained word to one generating u. Fix c. Pick a
uniform coupled pair in each bin independently, or only the
available side in a one-sided bin. All positive weight patterns
select mutually confusable representatives. At most one assigned
occurrence survives this sampling. Each assigned occurrence at
$(u,c)$ survives with probability $1/W(u,c)$. The sum of counts
divided by their respective weights is at most one, proving
the upper bound separately for each c.

For attainment choose a maximizing pattern in each positive bin
string with a single fixed tie order. Keep all its occurrences there.
Suppose two such choices $(u,c),(v,d)$ conflict. At equal labels
confusability forces identical words and the same bin. At unequal
labels use (1) in the appropriate direction. Multiplication gives
$$
 0<W(u,c)W(v,d)\le W(v,c)W(u,d).
$$
Both choices maximize, so both patterns tie at both strings. The
tie order forces the same pattern, and separation within that pattern
forces identical occurrences. This also rules out double counting.

The argument works for positive prior weights on patterns by multiplying
W by the prior. It works for any number of labels if each bin has a
joint uniform clique of representatives for the available labels
and (1) holds for every pair in their common partition. Having
different partitions for each pair does not justify that proof.

## Exponent with vanishing deletions

For $|A_0|=|A_1|=M$, set $P(c\mid i)=w_{ic}/M$. Divide (2) by
$M^m|F|$ to get exactly optimal average decoding success for a
uniform pattern in F transmitted through the memoryless channel P.
The construction gives the individual success fractions of maximum
likelihood decoding. By the
[channel coding theorem](https://ocw.mit.edu/courses/6-441-information-theory-spring-2016/5d8f16adc3385c9ff2975b121bd620e4_MIT6_441S16_course_notes.pdf#page=166),
the supremum of label rates with a vanishing fraction of deletions
is $\max I(U;C)$ for this channel. This holds with vanishing loss
in **every** pattern by discarding patterns whose loss exceeds the
square root of the average. This is existence over codebooks, not
a guarantee on each prescribed F.

There is positive rate precisely when the two sets lack a perfect
cross matching. Identical channel rows mean all bins have equal
sizes and the couplings give a perfect matching by Hall. Conversely
a perfect matching couples uniform marginals and maximizes both
entropies. For any finite number of equal layers the same positive
rate criterion holds with at least one deficient pair. If every pair
has a perfect matching, every two product patterns admit a product
matching, precluding two surviving fractions both above half.
In fact patterns above half form a separated set in powers of the
label graph joining perfectly matched pairs.

With unconstrained deletions, taking all binary patterns gives
$(\sum_c\max(a_c,b_c))^m$. This is precisely the m-th power of
the one-block answer. Thus (2) prices partial copies but binary
products cannot increase the unrestricted one-block root.

## Two scalar shears

Use $(x,2x)$ and $(x,3x)$ for x modulo seven. Index each side by x.
The five bins in left/right order are
$$
 (0;0),\quad (1,2;1),\quad (5,6;6),\quad
 (3;2,4),\quad (4;3,5).
$$
The cross graph is exactly these five disjoint stars. The channel
rows are $(1,2,2,1,1)/7$ and $(1,1,1,2,2)/7$. Symmetry and
concavity give uniform optimal input, so
$$
 C=\frac47\log(4/3)+\frac27\log(2/3)
  =\frac27\log(32/27).
$$
Thus for any label rate below C we can simultaneously use
exponentially many slope choices, each retaining fraction $1-o(1)$,
with **no header**. The limiting physical rate is
$\sqrt{7e^C}=2.71075275\ldots$. Allowing arbitrary deletions here
gives exactly $9^m$, still below the heptagon benchmark.
Each full shear alone was maximal since $\{0,\pm1\}-b\{0,\pm1\}$
covers all residues for either slope b. Maximality did not predict
the simultaneous survival rate.

## Three equal layers can already behave differently

Inside four physical letters, embed a pentagon by a closed five-step
walk in three letters. The three columns of its step matrix are the
cyclic shifts by 0,1,2 of $(1,1,-1,-1,0)$. Consecutive steps in
the same nonzero direction in one column separate every distance-two
pair. Use first letter 0,2,4 for three disjoint copies. In each
copy color the five cycle vertices in order by $0,1,0,1,2$ and
rotate colors by the copy index. The three color classes are
separated of size five each. Their union has independence number
six. Its square admits 45 messages by using $(i,2i)$ in every
ordered pair of copies, exceeding $6^2$. This control shows that
three layers suffice for an increase over the induced one-block
optimum. It is not competitive on the ambient four letters.

[Integer checks](../checks/layer_decoding.py) verify the witnesses,
the bin criterion and actual two-block selections.
