# Matching permutation families with auxiliary labels

[Paired inputs](PAIRED_INPUTS.md) used only mutually compatible
classes. [G113](../G113.md) selects complementary labels on physical
prefixes. [Transfer](TRANSFER.md) warns that parallel labels in a
strong power cannot be removed by applying a one-label rule to the
whole word. Here the objects being combined are entire permutations,
and new classes can depend on the full earlier label history. We give
the two label rules different exact growth laws.

Put $G=C_7$, $H=\overline G$, $R=\Theta(G)$, $T=\vartheta(G)$.
Products are strong. Let $B_n$ have as vertices the separated classes
on n pairs, two distinct vertices adjacent when some two physical
words, one from each class, are confusable including equality.
Write $D_n=\alpha(B_n)$, $D_0=1$. By Paired inputs,
$D_n^{1/n}\to R^2/7$. A product of classes is a class. In particular
$\alpha(B_n W)$ counts how many class-label occurrences we can take
such that confusable W labels on distinct occurrences require
disjoint classes with separated union. Expanding every occurrence
into its $7^n$ physical words is injective with the labels attached.

## A direct construction

Each copy of the [343 code](SAFE_CENTERS.md) gives two pairs
$(x_1,x_2),(x_3,x_4)$ and a single t in position five.
Fixing t gives a class by the parity minors. Classes for different
t and u are compatible when $t-u=\pm1$, because those fifth letters
could not have supplied separation. These seven classes therefore
simulate H on two pairs. Here simulation means that distinct
nonadjacent symbols map to compatible classes.

Now keep t and pair it with $t+z$ for a fixed $z\in G$. Any reading
recovers t and hence the word, and the first five sites already
separate. This gives a class on **three** pairs for each z. Different
z and w yield compatible classes exactly when z and w are separated.
Indeed for different underlying five-site words we already have
separation, and for equal words only the last letter changes. Thus
$B_3$ contains G as an induced graph.

Consequently, for all a and b,
$$
 D_{3a+2b}\ge\alpha(G^a H^b).
$$
Choose the class in each component by its symbol. Some component
separates any two distinct label words. This permits nonlinear
outer codes. For instance the [367 seed](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json)
gives 367 classes on 15 pairs by a direct formula, compared with
343 from three copies of the five-pair initialization. This improves
the count of that particular construction. It does not improve the
seed's physical rate.

## Recycling the labels into new classes

Let $A(n,m)=\alpha(B_n\overline{G^m})$. Distinct labels require
compatible classes when **some** coordinate separates in G.
Equal labels on distinct occurrences also require compatibility.
For a family of size a, take k independent copies and keep tuples
whose concatenated labels lie in one translate of a largest
G-code on mk sites. Averaging guarantees
$$
 D_{nk}\ge(a/7^m)^k\alpha(G^{mk}),\qquad
 R^{2n-m}\ge 7^{n-m}a. \tag{1}
$$
Distinct retained label strings separate in some block. For identical
strings use any block with differing occurrences. There is no
physical label cost. In particular for even mk we can feed the
previous construction back in place of the largest code, obtaining
$D_{nk}\ge(a/7^{m/2})^kD_{mk/2}$. Iterating with $2n>m$ recovers
the rate in (1) from a base class. For $m>0$ start with
$k=2(2n)^{j-1}$ and multiply k by $m/(2n)$ at each of j reductions.
All j multipliers of the block length are even integers before use,
and the remaining index $m^j$ costs a vanishing fraction of the length.

### First one-label target that can beat the benchmark before a clique does

Write $t=3.2588588840205$. If $D_n\le(t^2/7)^n$, then a one-label
family meeting (1) strictly above t must satisfy
$$
 t^{2n-1}/7^{n-1}<a\le
 \left\lfloor7\lfloor(t^2/7)^n\rfloor/3\right\rfloor .
$$
Indeed layers $i,i+2,i+4$ pool into a compatible family. The first
four n have empty intervals. At five pairs one needs exactly 18
occurrences, and eight compatible classes are then necessary.
Nine compatible classes would independently beat t. The 18 would give
$$
 R\ge(18\cdot7^4)^{1/9}=3.273963638\ldots.
$$
This is a sufficient target, not an existence claim.

There are just four layer size profiles up to dihedral symmetry
when no nine are compatible. Start each layer at two. Put two
extra dominoes on the seven-cycle, each adding one occurrence at
each endpoint. To prove necessity, the deficits of the seven triple
sums from eight are nonnegative integers summing to two. Each domino
meets all triples except one, and each triple has a unique avoiding
domino. Use one domino per deficit unit on that triple. This
reconstructs the counts uniquely since consecutive step-two triple
sums differ by $a_i-a_{i-1}$, and the total is fixed. The distance
between the two domino starts is 0, 1, 2 or 3. The two ends need
not carry the same permutation. Compatibility remains to be built.

### A smaller sufficient pattern on the same five pairs

Use the [earlier pentagon mechanism](../G119.md) on whole
permutations. Seek six classes compatible with each other and with
five further classes indexed cyclically. Require compatibility among
the latter only for nonconsecutive distinct indices. This specifies
eleven permutations with all projection and separation requirements,
leaving five pair comparisons free.

Two copies already give $6^2+2\cdot6\cdot2+5=65$ compatible
products. In the mixed cases choose two nonconsecutive indices,
and in the last case use $(i,2i)$ modulo five. In arbitrarily many
copies first prescribe which positions use the five choices.
Positions of different kinds always separate. On the positions
of the second kind take pentagon diagonal pairs with two choices
on an odd leftover. The binomial sum gives
$$
 D_{5k}\ge (2/\sqrt5)(6+\sqrt5)^k,\qquad
 R\ge[7^5(6+\sqrt5)]^{1/10}>3.26678
$$
**if** the eleven classes exist. This uses the pentagon's ordinary
diagonal and does not assume a weighted pentagon value. The earlier
neutral cover concerns a restricted five-site alphabet. These
permutations occupy ten physical sites without that restriction.
This pattern and the 18 occurrences are alternative targets.

### Sharpness of the recycling rule

For $2d\le m$, $d\le n$, we have
$$
 A(n,m)\ge7^{2d}2^{m-2d}\left\lfloor D_{n-d}/7^d\right\rfloor .
$$
Group the old classes in batches indexed by $i\in G^d$.
For every label prefix $y\in G^{2d}$ append $y+(i,i)$ on d new
pairs to each old word in the batch. For fixed batch and y this
gives a class since the new reading determines i. Different old
words already separate. For equal old words, translation preserves
the separation in y. Use all suffix labels in a fixed adjacent-pair
box, so any label separation must be in y.

Thus whenever $m/n\to x\le2-1/\log_7 R$,
$$
 A(n,m)^{1/n}\longrightarrow R^{2-x}7^{x-1}.
$$
Below the boundary take $d=\lfloor m/2\rfloor$. The ratio in the
floor grows exponentially since
$(1-x/2)\log(R^2/7)>(x/2)\log7$. At equality first use
$d=\lfloor (x-\epsilon)n/2\rfloor$, then send $\epsilon$ to zero.
The upper bound is (1). In particular, since $R^5>343$,
$$
 A(3m,m)^{1/m}\to R^5/49 .
$$

## When the complement is taken before the power

For any nonempty finite W and positive d define
$L_m=\alpha(B_{dm} W^m)$. Consider a physical independent family F in
$G^{2db} W^b$ of size M using L distinct external label words.
Put $Q=7^{db}$. Then
$$
 \boxed{\lim_m L_m^{1/m}
  =\sup_{b,F:\ M\ge Q L}(M/Q)^{1/b}.} \tag{2}
$$
This is an **average number of physical words per used label**.
No minimum on individual label counts is required. For the upper
bound expand a maximizing family into $7^{dm}$ words per occurrence.
Every used label has at least this many words. Products give
supermultiplicativity of $L_m$.

For the reverse initialize $7^k$ mutually compatible classes on $5k$
pairs, padding with single diagonal pairs to a multiple of d and
one fixed external word of the corresponding length. Let $N_j$
count class occurrences after j rounds. Group separately by the
entire external history. For each history make batches of Q classes
and discard the remainder. For each batch and seed word $(f,w)$
make one new class. Append $f+(i,i)$ to every old word of class
index i and extend the common external history by w. Here the
two halves of f of length db are paired.

For each new class the transversal answers recover i and the old
input. When two full external histories are confusable, their
prefixes are confusable. Distinct old occurrences then separate,
and distinct old words of the same occurrence also separate.
For identical old words of the same occurrence the translation is
identical, so F supplies separation for distinct new seed words.
There are at most $L^j$ old histories. With $p=M/Q$ this gives
$$
 N_{j+1}\ge pN_j-ML^j,\qquad
 N_j\ge p^j\left(7^k-M\sum_{i=0}^{j-1} (L/p)^i/p\right).
$$
For $p>L$ fix $7^k>M/(p-L)$. At equality choose $7^k>2jM/p$
for the planned depth j. Startup then costs $O(\log j)$ pairs.
The limit in (2) follows in either case. This differs from
[fixed-state transitions](REGULAR_ARCS.md) because the label
histories are retained and the rounding cost grows with their count.

Writing $C=\Theta(G^{2d}W)$, whenever $C>7^d |V(W)|$ the right
side equals $C/7^d$, by taking maximum physical families at large b.
For $W=H,d=3$, the diagonal on $GH$ gives
$C\ge7R^5>7^4$. Even at $b=1$ use the 367 seed and that diagonal
to get $M=2569,L=7,Q=343$. Five initial five-pair units suffice.
The two exact rates here are
$$
 \lim_m \alpha(B_{3m} H^m)^{1/m}=C/343,\qquad
 \lim_m \alpha(B_{3m}\overline{G^m})^{1/m}=R^5/49.
$$
The first does not automatically yield (1). For example differences
$(1,2)$ separate in G on the second coordinate but also in H on
the first. The first rule need not force the corresponding classes
to be compatible.

The ratio of the first rate to the second is $C/(7R^5)$. It equals
one exactly when [Transfer's mixed gain](TRANSFER.md) vanishes.
Indeed $G^6H=G^4(G^2H)$ gives one direction by supermultiplicativity.
Conversely the common minimizing spectral point in Transfer prices
$G^6H$ at $7R^5$. A different comparison, the first rate divided
by the unlabelled rate $R^6/343$, is at least $7/R$. It equals
$7/T$ exactly when $R=T$, since then theta also gives $C\le7T^5$.
These identities isolate the cost of simultaneously handling
several labels. They do not evaluate that cost.

The product and selection arguments use only effective class
expansion and translations. For the pentagon the diagonal gives
degree one, so the growing bootstrap in (2) is unavailable. No such
bootstrap is assumed for keyed pentagon codes, W32.3 or G27.

[Checks](../checks/class_labels.py) · [Independent reviews](../G258.md)
