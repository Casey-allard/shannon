# Which joint tests can detect a capacity loss?

[Causal](CAUSAL.md) exposed one path per test and [tree laws](TREE_LAWS.md)
handled a particular multiword law. Here several messages are read
jointly. Children of the same parent share a translation **even
when their letters differ**. Accounting for that dependence defeats
the new [decoder tests](DECODER_PARITY.md).

## Local hypothesis

Fix arity r at least two and $1\le a\le7$. At each site a test
chooses a nonnegative kernel H of r letters based on the preceding
letters of all r words. At every past require

* $\max H\le a^{r-1}$.
* Whenever d independent uniform letters are used at least once
  each among the r inputs, with arbitrary additive shifts per
  occurrence and arbitrary constants elsewhere, require
  $\mathbb E H\le a^{r-d}$ for $1\le d\le r$.

Average the product across sites over r iid uniform codewords,
calling the result Z. Prescribe a menu of N such tests with
$\log\log(3+N)=o(n)$ before constructing the code. Any menu
member can be selected after seeing the code.

## Translated tree estimate

Use m message blocks, each a fixed separated set of B words of
length l with $b=B^{1/l}$ and $n=ml$. At every parent translate
the next block independently and uniformly. For positive integer p,
$$
 \mathbb E Z^p\le
 [rp(m+1)B]^{rp}\max(1,a/b)^{(r-1)np}.
$$
Fix all rp message paths. At a coordinate each different parent
supplies an independent uniform letter shared by all its children
up to fixed shifts. This holds conditionally on earlier coordinates,
even within a block, by independence of translation coordinates.
Process the p tuples in reverse order. If d parent sources of a
tuple do not occur in earlier tuples, integrate those sources
conditional on all others. The cost including d zero is at most
$a^{\min(r-1,r-d)}\le b^{r-d}\max(1,a/b)^{r-1}$.
Iterate from the last site to the first since the bound is
independent of the past.

The sum of $r-d$ over tuples counts paths minus distinct parents.
Thus each block costs B per path with an earlier occurrence of
its parent, ordering paths by tuple and then slot. If the longest
shared prefix with a preceding path has h full blocks, at most
$h+1$ blocks charge this path. Given preceding paths the probability
of that h is at most $rp B^{-h}$ by the union bound, including
duplicates and setting h zero for the first path. Integrate paths
backwards to get the stated prefactor.

Take $p=\lceil n+\log(3+N)\rceil$. Markov at e times the p-th
root works simultaneously by a union bound. For fixed r and
$l=o(n)$ the prefactor after taking the root is $e^{o(n)}$.
Let l grow slowly and use maximum blocks for $b\to R=\Theta(C_7)$.
Append fewer than l fixed sites at cost at most $a^{(r-1)l}$.
The proof works for other additive alphabets including the
pentagon with nonlinear keyed blocks. For other transitive graphs
replace shifts by images under one uniform automorphism per parent
and check the corresponding local bounds separately. No such
bounds are assumed for W32.3 or G27.

## Counterexample at rate three

Take r and a both three and one-letter blocks $\{0,2,4\}$.
For a simultaneously translation-invariant kernel of mean one,
it suffices to check peak at most nine and pair marginals (average
over one argument) at most three. With two sources either one
argument is fixed and the others uniform or one source occurs
twice, making the pair bound sufficient. One source needs only
the peak. Independent fixed shifts of the three arguments and
mixtures preserve the bounds.

The decoder bias numerators use S off the mask, and on the mask
either $H_o$ or the equal mixture of $H_e$ and its reflected,
shifted counterpart. Average over remaining visible noise shifts
**after** taking the conditional absolute value. S has mean one,
the other means are below .413 and .366 respectively. All three
kernels divided by their means satisfy the local bounds by
[exact checks](../checks/decoder_parity.py).

Thus a single sequence of root-three codes simultaneously has
for **every** mask of size k
$$
 Z\,\mathrm{bias}_{\rm noise}\le e^{o(n)}(.366)^k,
 \qquad
 Z\,\mathrm{bias}_{\rm orientation}\le e^{o(n)}(.413)^k,
$$
where Z here is the decoder normalizer. Both estimates persist
at every attainable limiting block rate at least three, including
R. Restricting the proposed contradiction to optimal rates cannot
rescue the parity lower bound. The construction needs no tags.

## Sharp scale

For fixed r, over all such prescribed menus, the worst optimal
log Z per site divided by $r-1$ is exactly
$\max(0,\log(a/R))$ for the joint test score.
The upper bound was proved above. For the lower include the
constant one and the product of r minus one spokes from letter
one to the others, each with value a at equality and $(7-a)/6$
otherwise. Keep one spoke for each independent source other than
the center's source and bound the rest by a. The retained spokes
average to one conditional on the center, proving the local
condition. The all-equal message tuples give
$Z\ge(a^n/M)^{r-1}$ with $M\le R^n$.

Even requiring **all r messages distinct**, taking the supremum
over fixed r gives the same answer. Sample without replacement on
codes with at least r messages. The upper construction changes
by at most a factor $M^r/(M)_r=1+o(1)$ for growing M. In the
lower menu permit all fixed shifts of the spoke equalities at
all sites. One prescribed distinct tuple then earns $a^{n(r-1)}$
in some test, giving a lower normalized exponent of
$\log(a/R)-\log R/(r-1)$. Send r to infinity after n. A single
rare tuple can drive this last bound. It does not establish a
collective geometric effect.

For a test meeting the local condition below the existing lower
bound, an exponential excess over the uniform benchmark cannot be
forced at optimal rate. A new proof by such an excess must break
the local condition, menu hypothesis or method of combining scores.
The scale formula alone does not independently evaluate R.
