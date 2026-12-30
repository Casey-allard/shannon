# Testing all separated sets by graphs of functions

In [All sections](ALL_SECTIONS.md) one missing label is enough.
Its preimages form the graph of a function from exterior words to
pivot words. Here different codes can fail on different functions.
Unlike the Hamming-radius queries of [Move 99](../../2026-12-27_move99-configuration-entropy/RADIUS.md)
the requested pivot is allowed to depend arbitrarily on the exterior.
The challenge is the number of functions needed.

Write $n=t+m$, $t\ge1$, $Q=7^t$, $a=A_t$, $b=A_m$ and
$\lambda=-\log(1-a/Q)$. A graph test f marks one word $(f(z),z)$
in each row z. A miss means the separated code contains no marked word.

## Finite probabilities and family size

Let V be the maximum, over distributions of f, of the minimum miss
probability over separated codes. Let B be the smallest number of
functions such that every code misses at least one. Then
$$
 \lambda b\le -\log V\le\lambda A_n/a,\qquad
 \lambda b\le\log B\le\lambda A_n/a+\log(2+7^n\log2).
$$

* Take the random translated rows of All sections. Each fixed test
  is missed with probability $(1-a/Q)^b$. Averaging proves the
  upper bound on V and the union bound gives the lower bound on B.
* For the opposite direction choose independent uniform marks.
  For a code with row counts $c_z$ the miss probability is
  $\prod_z(1-c_z/Q)$. Convexity of $-\log(1-x/Q)$ on $[0,a]$
  puts it below its chord, so the product is at least
  $p=\exp(-\lambda A_n/a)$. Draw $\lceil(1+7^n\log2)/p\rceil$
  functions. The chance that any one of at most $2^{7^n}$ codes
  meets all of them is less than one.

Since $a/Q\le(3/7)$ by slicing on one coordinate,
$a/Q\le\lambda\le(7/4)a/Q$. For $7^{t/n}\to R$ the squeeze gives
$$
 \Theta(C_7)=R\lim(-\log V)^{1/n},\qquad
 \lim(\log B)^{1/n}=\max(1,\Theta(C_7)/R).
$$
For the latter also use $B\ge2$. A proved family of size F on
unbounded lengths therefore gives $\Theta(C_7)\le
R\liminf(\log F)^{1/n}$ along those lengths. This prices even
doubly exponential families. The bound uses a guarantee on **every**
code, not a comparison against one sampled construction.

## Exact value with feedback

Now a randomized test may see all earlier rows of the code before
placing a mark in the next unvisited row. The tested code is fixed
independently of the test randomness. Its minimax miss probability
is exactly
$$
 V_{\rm feedback}=(1-a/Q)^b .
$$
The same random translated rows bound this value from above since
unseen translates remain independent. For the lower bound, whenever
an earlier nonempty row has a confusable exterior, mark a pivot
already present there. That mark is impossible by separation.
Otherwise choose a fresh uniform pivot. The nonempty rows using
fresh randomness have mutually separated exteriors, so there are
at most b. Their miss probabilities are at least $1-a/Q$ each.
This proof works in a fixed order and generalizes to arbitrary
exterior graphs with b their independence number.

If a static distribution attains this feedback value and $7\nmid a$,
its marks on every maximum separated exterior set must be jointly
uniform. Indeed for any such set and any fixed maximum pivot code,
the miss probability against its translated rows must be constant
in all translates since it is at least the value and its average
is the value. This function of translates is the joint mark law
convolved with a product of reflected complement indicators.
The one-row Fourier coefficients never vanish. At zero use $Q-a$.
Else a vanishing sum of seventh roots would require seven equal
histogram entries by the cyclotomic polynomial, impossible since
$7\nmid a$. Fourier inversion proves the claim.

## How close are independent marks for one pivot?

Set $t=1$. Let S count singleton rows, D double rows, E triple
rows and $D_3$ doubles of cyclic distance three. Then
$$
 D+E\le b,\qquad 2S+4D+D_3+7E\le7b. \tag{1}
$$
Two confusable distinct exterior rows must have disjoint pivot
sets whose union is independent. Thus doubles and triples together
are separated. Choose a uniform edge of the pivot cycle.
Keep singleton rows on that edge, all triples and doubles whose
possible extending letters do not meet that edge. The selected
exteriors are separated. A distance-three double has one extending
letter and is retained on five edges. A distance-two double such
as $\{0,2\}$ has **two** extending letters $\{4,5\}$ and is retained
on only four. This corrects the first proposed selection argument.
Averaging proves (1).

Put $u=\log(7/6)$, $v=\log(7/5)$, $w=\log(7/4)$.
For independent uniform marks the negative log miss is
$$
 uS+vD+wE
 \le (v+3u/2)b-(v+3u/2-w)E-uD_3/2 .
$$
Use (1) and $v>2u$. Hence the worst negative log miss is between
$wb$ and $(v+3u/2)b$, a factor less than 1.015. The earlier claim
of exact static optimality for all m remains unproved.

This estimate for independent marks is sharp for arbitrary exterior
graphs. Make three vertices per singleton and two per distance-two
double. Join two vertices exactly if their masks are disjoint with
independent union. These masks give a legal code. All 14 doubles
are mutually nonadjacent. An independent set using singletons
uses at most two adjacent singleton types. One type allows three
vertices but excludes two double types, two allow six but exclude
three double types. Thus $b=14$ and $S=21,D=14$. This example is
not asserted to be a power of the seven-cycle.

At $t=m=1$ independent marks do attain the exact value $64/343$.
The checker minimizes the product over all seven counts in
$0,1,2,3$ with neighboring counts summing to at most three.
The minimum is attained by three full triples at separated tags.

At $t=2,m=1$, independent uniform marks fail to attain the feedback
value even on the actual channel. The [33-word code](../../../../external/c7_proof_bundle/certificates/witness_k3_33.json)
has counts $4,5,5,4,6,3,6$ on one exterior position. Its miss
probability is
$$
 333445701600/678223072849 < (39/49)^3.
$$
Here $A_2=10$ by the [witness](../../../../external/c7_proof_bundle/certificates/witness_k2_10.json)
and the double-row bound (every adjacent pair of rows contains
at most three words). This does not preclude correlated marks.

## Binary restriction

With one pivot restrict marks to 0 and 1. A family tests every
code exactly when its binary functions realize every bit assignment
on every separated set of exteriors. The rows containing 0 or 1
form such a set with at most one of these letters per row. Prescribe
the opposite bit. Conversely put the opposite pivot at each word
of any separated exterior set. Thus at least $2^b$ functions are
needed. Independent fair bits have worst miss probability $2^{-b}$,
optimal by uniform assignments on a maximum exterior set.

For one exterior site eight functions suffice. Use the three-bit
columns encoded by $(1,2,4,3,6,7,5)$ and all binary linear forms.
Every separated triple has rank three. The [checker](../checks/all_sections.py)
verifies the masks, the abstract control, the witness and all
triples. Tensoring just these columns would give dimension nine
on two sites, insufficient for the separated ten. A general upper
bound by this route must control all independent restrictions with
the correct exponential cost.
