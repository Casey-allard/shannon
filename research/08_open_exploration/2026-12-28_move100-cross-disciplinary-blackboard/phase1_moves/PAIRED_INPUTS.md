# One code with exponentially many choices of systematic inputs

[Record](RECORD.md) covers all inputs by translates and labels the
copies. [Systematic](SYSTEMATIC.md) does this for local spaces.
[Regular arcs](REGULAR_ARCS.md) balances allowed transitions in an
auxiliary graph. [Latent phases](LATENT.md) conceal information on
incomplete pairs of a probability model. We drop the assumption that
the encoder must choose the input positions in advance. The same
physical separated set is a graph over every allowed choice.

Pair up $2n$ physical sites and allow another s single sites. An
input reads all singles and exactly one member of each pair. A class
is a set projecting bijectively onto all $7^{n+s}$ inputs for **each**
of the $2^n$ choices. Require the union of the classes to be separated
and the classes disjoint. Let $D_n$ be the largest number of classes
with $s=0$, and $S_n$ the largest s allowing one class. For
$R=\Theta(C_7)$,
$$
 \boxed{\lim D_n^{1/n}=R^2/7,\qquad
 \lim S_n/n=\frac{2\log_7 R-1}{1-\log_7 R}.}
$$
Even reading a fresh pair adaptively gives uniform answers for
the uniform law on the union. Fix the random coins. Each answer
transcript determines the sites read and prescribes their values,
with exactly one compatible word per class for a complete reading.

For two n-site sides, let $e_n$ be the minimum closed collision
probability of two iid draws from a joint law with each marginal
uniform on **all** $7^n$ words. Then
$$
 \lim e_n^{-1/(2n)}=R.
$$
Indeed $e_n\ge R^{-2n}$ by merging adjacent masses as in
[Ordered fields](ORDERED_FIELDS.md). Take one side per member of
each pair. The uniform class union achieves $1/(7^nD_n)$.
Independent coupling costs $(3/7)^{2n}$. The exponential reduction
keeps both marginals unchanged, but inherits its rate from a seed.

## Two operations on classes

A single pair admits $(x,2x)$. For growth use two copies of the
[343 code](SAFE_CENTERS.md) with parity columns
$(1,0),(0,1),(1,2),(1,4),(3,1)$ modulo seven. Pair positions 1 and
2, then 3 and 4 within each copy. Pair the fifths across copies.
Partition by the **sum of the fifth letters**. Given that sum and
any input, recover both fifths, then solve for the missing two
letters in each copy. Any two of the first four columns are
independent. This gives seven classes on five pairs. Products give
$D'_0=7^k$ classes on $5k$ pairs.

Take any separated F of size $7^d<M<7^{2d}$ on $2d$ sites.
An odd-length seed can first be squared. Given D old classes,
choose one operation.

* **Add d pairs.** Group the classes in batches of $7^d$, discarding
  any incomplete batch. Index each batch by $i\in\mathbb Z_7^d$.
  Append to every word in class i all of F translated by $(i,i)$,
  pairing corresponding sites in the two halves.
* **Add $2d$ singles.** Use batches of $7^{2d}$ and translate F by
  the entire index i.

In either case form one new class per batch and fixed label $f\in F$.
The new input letters minus the corresponding letters of f recover i,
then the old input recovers the old word. Conversely each input is
attained. Different old words already separate. At a common old word
the translation preserves separation of F. The count is exactly
$$
 D'=M\lfloor D/7^a\rfloor,\qquad a=d\ \text{or}\ 2d.
$$

## Bounded total loss for a fixed seed

Set $p=M/7^d>1,\ q=M/7^{2d}<1$. Each step multiplies D by p or q
and loses less than M. Using only paired steps gives
$D'_m\ge p^m(D'_0-M/(p-1))$. Choose k to make the bracket positive.
The root of the union size approaches $M^{1/(2d)}$ with length
$10k+2dm$.

For one class take $h=\lfloor m\log_7(p)/d\rfloor$ and use $m-h$
paired steps then h single steps. The ideal multiplier
$P=p^{m-h}q^h$ belongs to $[1,7^d)$. Sum each rounding error times
its own remaining multiplier to obtain
$$
 D'_m\ge D'_0P-M\left(q^h\frac{p^{m-h}-1}{p-1}
              +\frac{1-q^h}{1-q}\right)
 \ge P\left(D'_0-\frac M{p-1}\right)-\frac M{1-q}.
$$
Choose k once with $D'_0\ge 1+M/(p-1)+M/(1-q)$. The last bound is at least one. Zero is absorbing,
so no intermediate count vanishes. Retain one final class. It has
$n=5k+d(m-h)$ pairs and $s=2dh$ singles. Hence
$$
 \log_7|C|=n+s=5k+m\log_7 M-\log_7 P.
$$
The total log loss relative to running F at the same length is
bounded in m, including the initial $10k$ sites. Every complementary
output has exactly $7^s$ preimages since the opposite input includes it.

The upper bounds follow from $7^n D_n\le R^{2n}$ and
$7^{n+S_n}\le R^{2n+S_n}$. Products give superadditivity of both
$\log D_n$ and $S_n$, so subsequences suffice. The ratio $h/m$ tends
to $2\log_7(M^{1/(2d)})-1$. Let seed roots tend to R to obtain both
claimed limits.

## An exact construction and converse target

A class on n pairs alone is the graph of a permutation $\pi$ on
$\mathbb Z_7^n$ such that for every I the map
$x\mapsto(\pi(x)_I,x_{I^c})$ is bijective. Equivalently every partial
transpose of its permutation matrix is a permutation matrix. Swap
row and column indices at the selected sites and check the two
complementary projections.

Form the simple graph H on these permutations whose individual graphs
are separated. Join two when their graphs are disjoint with separated
union. Then $D_n=\omega(H)$ and $S_n$ is the largest s with a graph
homomorphism $C_7^{\boxtimes s}\to H$. Fixing the singles selects one
permutation. Confusable distinct settings require precisely an edge,
and separated settings impose no condition. Conversely such a map
builds the class by adjoining the settings. This uses adjacency, distinct
from nonadjacency preservation in
[Graph Information Ratio](https://epubs.siam.org/doi/10.1137/16M1110066).

To beat a benchmark t between $\sqrt7$ and seven it suffices, and
for some finite n is necessary, to build either $D_n>(t^2/7)^n$
compatible permutations or a homomorphism with
$s/n>(2\log_7 t-1)/(1-\log_7 t)$. The second construction can reuse
the same permutation at separated settings. Upper bounds on either
growth rate give converses. At the current lower benchmark the
thresholds are about 1.517166 for the degree root and 0.545227 for
singles per pair. At Lovász they are about 1.572417 and 0.606194.

## Keeping the weakest mixed field at the same time

Trimming can leave uncovered targets. Here is a weighted version
that never drops a word. Keep an index i of d letters determined by
the old word and uniform independently of **each** transversal.
Start with d copies of the two-code initial construction and use
their class indices. Take $5\mid d$ so the
[ten-site menu](ORDERED_FIELDS.md) respects every boundary.
Partition F into $7^d$ bins of sizes $\ell=\lfloor M/7^d\rfloor$
or $\ell+1$. Independently draw f with law w giving each bin equal
mass and uniform within each bin. Append $f+(i,i)$ on d pairs.
The new index is the bin of f, recoverable since the old word
determines i.

Given f, the new transversal answers specify i exactly. Together with
the old answers this event has probability $7^{-d}$ times the
uniform old answer probability. Thus the enlarged transversal is
uniform conditionally on f, proving the invariant for the next index.
A bin can contain several labels. Exact uniformity here is under
the assigned weights.

Use J, E and the minimum field from Ordered fields. Hard energy
multiplies by $E(w)$ exactly by first divergence. At any target and
schedule the conditional new field is at least the minimum for w
because the translation only changes the target. Thus
$J_{\rm new}\ge J_{\rm old}J(w)$. For uniform law U on F,
$$
 \min Ww\ge\frac M{7^d(\ell+1)}\min WU,\qquad
 E(w)=\sum_f w(f)^2\le\frac M{7^d\ell}E(U).
$$
Therefore $J(w)\ge\ell J(U)/(\ell+1)$. The initial law has positive
minimum by maximality of the 343 code. Use separated F from Ordered
fields with scaled J roots approaching R, hence also size roots
approaching R. First repeat at fixed F to amortize the initial cost,
then increase d. The factor $\ell/(\ell+1)$ costs at most
$\log 2/(2d)$ per site. Thus the variational supremum remains
exact even imposing all transversal marginals simultaneously.
This does not assert J optimality of the trimmed systematic code.

The starting construction uses the heptagon parity columns.
No such growth for W32.3 or G27 is assumed. For the pentagon
$(x,2x)$ gives one class and its theta bound forces degree one
and zero singles. The argument does not assume that every keyed
nonlinear pentagon code works for an arbitrary pairing.

[Integer checks](../checks/paired_inputs.py) · [Independent review](../G257.md)

## Encoder replay

Number each new class by batch times M plus the appended label
index. Given this class number, process blocks backwards. Recover
the batch and label by division, read off the shift from the
chosen input sites, and combine batch and shift to obtain the
previous class number. Finally invert the five-pair initial
classes. This uses no table of the large code.

The checker squares the [367 seed](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json)
and takes $k=7,m=1000,h=213$. It obtains 3970 pairs and 2130
singles, hence 6100 input letters on 10070 physical sites.
It replays the first and last surviving classes with complementary,
alternating and pseudorandom readings of the same encoded words.
These are implementation checks. The all-input result follows by
induction. The seed is a reproducible control, below the Ocean rate.
