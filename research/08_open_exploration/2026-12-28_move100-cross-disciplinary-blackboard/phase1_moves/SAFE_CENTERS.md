# Private distance can be suppressed at full rate

[Earlier inverse means](PRIVATE_RADIUS.md) · [G229](../G229.md) · [G230](../G230.md) · [Finite checks](../checks/safe_centers.py)

Let $R=\Theta(C_7)$ and $T=\vartheta(C_7)$. In a maximal separated
code C call z private if exactly one x in C is within cyclic distance
one in every coordinate. Write h(C) for the largest Hamming distance
to that unique x. The distance is zero for a codeword.

**There are maximal codes approaching R with $h(C)=o(n)$.**
The previous switch at 15120 needed a good alphabet as input.
[G229](../G229.md) explains why a given maximal alphabet can have
no safe centers. Instead, thin *before* completing the alphabet.
Unlike [Shared helpers](SHARED_HELPERS.md) only one changed site
per added word is needed. There are no tag sites to protect.

## One exceptional block along any private path

Fix any separated F of length d. In $F^r$, with r a multiple of
five, greedily choose centers D at block Hamming distance at
least three. For $b=rd$,
$$
 |D|\ge |F|^r/\big(1+r(|F|-1)+\tbinom r2(|F|-1)^2\big).
$$
Keep all centers. For each x in D adjoin the $2b$ words
$x\pm2e_i$ modulo seven. Within one group distinct shifts differ
by two at one site or by four at their common site. Across groups
at most two blocks change, leaving a separating block. Extend
this separated family to any maximal B by inclusion.

A target z confusable with x but unequal to it has some
$z_i=x_i+\sigma$, $\sigma=\pm1$. It is also confusable with
$x+2\sigma e_i$. Thus **every center in D is safe** even when
the target changes many other coordinates.

Build a tree of m blocks of length b. Use B until the first output
in $B\setminus D$, then use products of the [343-word code](VACANCY_SPAN.md)
for the rest. Its parity columns $(1,0),(0,1),(1,2),(1,4),(3,1)$
give every ternary syndrome and only zero has multiplicity one.
It is maximal with h zero by [exact enumeration](../checks/private_radius.py).
Each leaf code is separated by first divergence. Every suffix can
be matched from every node by maximality, so the tree is maximal.
A private target must have a unique child at every step. Before
the switch that child, if in D, equals its target block. After the
switch all unique choices equal their targets. Only the switch
block can cost distance. Hence
$$
 h(C_m)\le b,\qquad |C_m|\ge |D|^m .
$$
Take m and r large, then a sequence of F approaching R. The bound
is on maximal codes, without assuming maximum cardinality in any
length. By concatenating many copies of any such good finite code
and padding a bounded remainder with a maximal code, the asymptotic
claim can also be realized through all lengths by diagonalization.

## Consequence for the weakest field

For $0<s\le1$ set $F_s(z)=\sum_{x\in C:\,x\sim z}s^{d_H(x,z)}$
where $\sim$ includes equality, and $P(s)=\lim_n(\max_C\min_z F_s(z))^{1/n}$.
Products give the limit. For $1/2\le s\le1$,
$$
 \boxed{P(s)=\min\{1,(1+2s)R/7\}.}
$$
The upper bounds come from a center and the mean. For the lower
bound apply the [translated tree](PRIVATE_RADIUS.md#worst-target-with-polynomial-loss)
to each fixed switched code above, then pass to the limit.
The second moment condition still holds down to 1/2 since
$7(1+2s^2)/(1+2s)^2\le21/8<3$ and we use roots above three.
There are **two separate tree operations**. Switching prevents
linear private distance. Random translations use that fact to
raise the minimum. At a target copying an occupied prefix, the
field is exactly the suffix field. A fixed unmodified 343 terminal
alphabet alone therefore cannot imply exact stationarity when
its mean is below one. Even the translated-tree result is only
an exponential statement.

At $s=1/(2\cos(\pi/7))$ this reads $P=R/T$. The first s in
this interval with $P(s)=1$ is $(7/R-1)/2$. Neither relation
evaluates R independently.

### A discrete form at one half

Let $Q=\{0,1\}^n$ and pack disjoint translates $x+Q$ in the
seven-torus. Write U for their union and $J_n$ for the largest
possible minimum of $|U\cap(z+Q)|$ over all z. A pair of boxes
intersects in $2^{n-d_H(x,z)}$ cells if confusable, zero otherwise.
Thus the count is $2^n F_{1/2}(z)$, and
$$
 \boxed{R=\frac74\lim_n J_n^{1/n}.}
$$
Here $2R/7<1$ by Lovász. If even one packing covers at least j
cells in every query box it certifies $R\ge(7/4)j^{1/n}$.
For a particular packing this follows from averaging and cannot
beat counting its centers. The reverse implication at the limit
is the useful part. A uniform upper bound on the least occupied
box at a base strictly below $4T/7$ would force strictness.

## All positive weights and an exact covering radius

Set $f(a)=-a\log a-(1-a)\log(1-a)+a\log2$ and let
$\delta\in(0,2/3)$ solve $f(\delta)=\log(7/R)$.
Then for every $0<s\le1$
$$
 \log P(s)=\min\left(0,\max_{\delta\le a\le2/3}
 [\log(R/7)+f(a)+a\log s]\right).
$$
In particular it equals $\delta\log s$ for
$s\le\delta/(2(1-\delta))$ by differentiation.
For the converse bound discard targets hit by a confusable word
of distance below $(\delta-\epsilon)n$. They have fraction at most
$(R/7)^n\sum_{j\le(\delta-\epsilon)n}\binom nj 2^j=o(1)$.
Average the remaining weighted shells over all targets and divide
by the surviving fraction. The binomial exponent gives the stated
upper bound on sending $\epsilon$ down to zero. No maximizer lies
above 2/3. A center gives the cap zero.

For the lower bound take one of the constructed maximal blocks B
of length D, root $M=|B|^{1/D}>7/3$ and private distance h.
Fix $a\le2/3$ with $f(a)>\log(7/M)$, and fix $\epsilon>0$.
Use independent translated copies of B at every node. At each
group of L levels retain descendants confusable with the fixed
target on those levels and differing in exactly $j=\lfloor aLD\rfloor$
places. Each prescribed path is uniform by independent translations,
so the offspring mean is
$$
 \nu=(M/7)^{LD}\binom{LD}{j}2^j>1
$$
for sufficiently large fixed L, with
$\log(\nu s^j)/(LD)\ge g:=\log(M/7)+f(a)+a\log s-\epsilon$.
The offspring counts at distinct nodes of this grouped tree are
independent with the same law (target translations preserve it).
They are bounded. For generation l the count divided by $\nu^l$
has mean one and variance at most
$\operatorname{Var}(\text{offspring})/(\nu(\nu-1))$ by conditional
variance. Hence with probability bounded below uniformly in l
the count exceeds or equals $\nu^l/2$. At depth $m=lL+r$ with
$0\le r<L$, each such path has a continuation of weight at
least $s^{Dr}$ by maximality.

Consequently for $\rho=\min(s^h,e^{Dg})$, the field divided by
$\rho^m$ exceeds a fixed positive constant with probability
bounded away from zero uniformly in m. This one-target estimate
is all that is needed. At the **original** block scale a unique
child has normalized weight at least one. Two children have
independent subtrees and normalized weights at least $s^D/\rho$.
Thus the supremum G over depths of the lower-tail probabilities
satisfies $G(v)\le G(v/c)^2$ for $0<v<1$ with
$c=\min(1/2,s^D/\rho)$, by moving the singleton term to the
left as in [Private radius](PRIVATE_RADIUS.md). Iterating from
the fixed positive quantile and taking a union bound gives
$\min_z F_s(z)\ge\rho^m/\mathrm{poly}(m)$ for some tree at
each sufficiently large m. Take m to infinity first. Then use
$M\to R$, $h/D\to0$, any fixed $a>\delta$ up to 2/3, and
$\epsilon\downarrow0$. Continuity includes the endpoint.

### Covering while allowing only unit changes

Let $r_n$ minimize over maximal codes the maximum over targets
of distance to the closest **confusable** codeword. This is more
restrictive than [allowing arbitrary missed positions](DEEPEST_HOLE.md):
a far coordinate disqualifies a candidate altogether. Then
$$
 \boxed{\lim_n r_n/n=\delta,\qquad R=7e^{-f(\delta)}.}
$$
Products give subadditivity. The same volume bound proves the
lower estimate. For the upper bound use a packing attaining the
best minimum at a fixed sufficiently small s. At its worst radius
target the field is at most $R^n s^{r_n}$ (its own radius may be
larger). Taking lengths to infinity gives
$\lim r_n/n\le\delta+\log R/\log(1/s)$.
Only now send s to zero.

## A simultaneous entropy condition

Take a uniform target Z and choose a deterministic confusable X
within $(\delta+o(1))n$ changes. Write $D=Z-X$, and let Q give
probabilities $1-\delta,\delta/2,\delta/2$ to $0,+1,-1$.
Then $H(X)\le n\log R$ and $H(D\mid X)=n\log7-H(X)$.
Since $\delta<2/3$, the distance budget gives
$\mathbb E[-\log Q^n(D)]\le nf(\delta)+o(n)$. Consequently
$$
 H(X)=n\log R-o(n),\qquad
 D_{KL}(P_{X,D}\Vert P_X Q^n)=o(n).
$$
Couple D, one letter at a time given X and the past, to fresh
Q letters by maximal coupling. The chain rule, Pinsker and
Cauchy–Schwarz give expected Hamming error $o(n)$.
Thus independent noise $D'\sim Q^n$ produces
$H(X+D')=n\log7-o(n)$ by the entropy bound for this sparse error.
But for independent uniform binary noise B the same X has
$H(X+B)=H(X)+n\log2$ exactly by disjointness. Near saturation
of both conditions is necessary at the true R. The small relative
entropy per coordinate does not guarantee total variation convergence.

The same argument applies to the pentagon using its diagonal
products with h zero and root $\sqrt5$ (and bounded padding).
The checker tests that control, the keyed fourth power and the
binary box identity. General graphs would require their own
safe-center and coverage arguments. No endpoint has moved.

With the audited capacity corridor the [integer comparisons](../checks/safe_centers.py)
give $0.2562<\delta<0.2666$. This is a translation of the existing
bounds. An independent lower bound strictly above the solution
of $f(a)=\log(7/T)$ would prove strictness. The entropy comparison
must retain the support or covering geometry: a small per-letter
conditional entropy is weaker than exact separation.
