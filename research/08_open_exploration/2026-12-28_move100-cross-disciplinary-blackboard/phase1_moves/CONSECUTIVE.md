# Three consecutive omitted sums

Use the [sum construction](SUM_CLIQUES.md) on m five-site blocks
with sums $0,1,2$ omitted. Write $M=7^{3m-1}$ for one class size.
Let U contain all physical words compatible with every word of
the four retained classes, excluding those classes themselves.
Consider the alphabet X consisting of U and the retained classes,
with the induced confusability graph. Every separated completion
keeping those four classes lies inside X.

The residual graph on U has fractional clique cover weight at most
$$
 M\begin{cases}2732/810&m=1,\\4&m\ge2.\end{cases}
$$
Add $4M$ singleton cliques for the retained words. The total is
strictly less than $3.2588^{5m}$ for every m. Indeed check m=1,2
directly and use $343<3.2588^5$ thereafter. Thus no correlated code
in products of these alphabets beats the existing lower bound,
even with different block counts. Multiply clique weights across
factors. Every word receives weight at least one and every product
clique contains at most one selected word. This also works for
other omissions of at most three sums by Sum cliques (the total
there is $7M$).

## Exact certificates

The [integer checker](../checks/consecutive.py) contains the complete
tables. Fractional weights are important here. An initial five-family
cover charges a whole extra class to resolve a few exceptional
syndrome pairs. The following version charges fractions instead.

As before, subtract any ternary error of the specified syndrome.
The eligible words are those for which every resulting center sum
lies in $\{0,1,2\}$. Only two blocks can have nonzero syndrome
since each such block allows at least two fifth errors and summing
grows the set by at least one until saturation.

* For $m\ge2$, each entry $(s,p,w)$ of MANY places a clique
  of weight $w/21$ at **each** original center of sum s.
  Position errors can be zero or the corresponding sign of p,
  repeating p on all blocks. For every one of the 323 eligible
  ordered triples of two syndromes and total fifth sum, the checker
  adds w if some pair of errors in that box has those syndromes
  and adjusts the sum to s. The minimum is 21. Pad the exceptional
  blocks to two if necessary, using zero error everywhere else.
  Thus every physical word in U is covered. Total numerator per
  class size is 84.
* At $m=1$ the tighter ONE table allows centers outside the kernel
  code. For each $(i,j,s,w)$ use all words of syndrome $(i,j)$
  and fifth letter s as centers. There are exactly 49 by the first
  two parity columns. Use weight $w/810$ per positive binary box.
  Subtracting a binary error reduces coverage to the displayed
  finite test on all 65 eligible syndrome and fifth-letter pairs.
  Total numerator is 2732 and the minimum coverage numerator is 810.

The weights were found by small fractional covering programs and
are verified without a solver. The conclusion concerns alphabets
retaining these classes. Replacing individual original centers or
changing the parity construction changes U and requires a new test.
