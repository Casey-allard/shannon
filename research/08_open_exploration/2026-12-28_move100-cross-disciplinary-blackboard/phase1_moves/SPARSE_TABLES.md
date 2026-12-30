# How many prefix decisions expose a hole?

[Deepest hole](DEEPEST_HOLE.md) allows a small prescribed family
of tests but arbitrary prefix tables can defeat any packing.
[Field squares](FIELD_SQUARES.md) shows why averaging those tables
one at a time over codes can lose the decisive quantifier.
Here measure the **number of exceptions** needed to a common list
per time, allowing the exceptions to depend on the packing.

A table offers two distinct letters at each prefix. A word pays one
for every letter outside its offered pair. Each level has one
default pair. Charge one exception for each prefix using a different
pair. Write $k_n(a)$ for the maximum over separated codes of the
least exceptions needed to force every word above $r=\lfloor an\rfloor$
misses. Put $D(a)=D_{KL}(a\Vert 5/7)$, $C=\log\Theta(C_7)$,
and $D(\rho)=C$ on the decreasing branch. For $0<a\le 1/4$,
$$
 \boxed{
 C\frac{(a-\rho)_+}{1-\rho}
 \le \liminf_n \frac{\log(1+k_n(a))}{n}
 \le \limsup_n \frac{\log(1+k_n(a))}{n}
 \le (C-D(a))_+.}
$$
Thus both growth exponents start being positive at exactly the
capacity radius. The upper estimate is sharp for unrestricted
sets of prescribed exponential size, even when that size is the
maximum packing size. Improving it requires a property of the set.

## One default plus exceptional prefixes

Take **any** M words with $M<6^{n-r}$, which holds in our range
for separated codes since $T<6^{3/4}$. Keep a prefix active if
it has N positive continuations (counting words) and remaining
miss budget $j\ge0$. For m sites left maintain
$$
 N<6^{m-j}.
$$
If $N\ge6^{m-j-1}$, offer the two letters with smallest child
counts. The second smallest is at most N/6, so either hit
preserves the strict inequality. Otherwise any default works.
A miss consumes one budget unit and automatically preserves the
inequality. At depth n no active word can remain.

Set $s=2a/(5(1-a))\le1/6$, $b=(2+5s)/7$. Charge each active
node potential $N b^m s^{-j}$. At each level the total potential
does not increase for some **single** default. Indeed a uniform
pair has multiplier b in expectation before removing the factor b
for the consumed site. The two smallest children can only decrease
the sum, and removing exhausted paths helps. At every exceptional
prefix the potential is at least
$$
 (6b)^m/(6(6s)^j)\ge1/6.
$$
Thus at most $6nM b^n s^{-r}\le6nM\exp(-nD(a))$ exceptions
suffice. In particular the construction never needs to enumerate
all possible causal policies.

To see sharpness without packing, take a uniform M-subset.
For any fixed table the target fraction is
$P=\Pr(\mathrm{Bin}(n,5/7)\le r)=\exp(-nD(a)+O(\log n))$
by sequential counting. Its failure probability is at most
$\exp(-MP)$ by sampling without replacement. There are at most
$21^n(1+21\cdot7^n)^k$ tables with at most k exceptions, listing
prefixes with padding. The union bound gives the matching
exponential lower estimate whenever $\log M/n-D(a)$ stays
positive. A finite packing cannot be substituted for the uniform
subset in this step.

## The cost that survives separation

For $a>\rho$ reserve a fraction $v<(a-\rho)/(1-\rho)$ of the
last sites for distinct separated tags of rate tending to C in
nats. Use one independent translated tree per tag. With any
fixed body tolerance strictly between $\rho$ and $(a-v)/(1-v)$,
the branching proof of Deepest hole gives a constant success
probability against **each** prescribed causal table on the body.
Use a fixed sufficiently large inner block, ignoring rounding
positions at cost O(1). Count all tag sites as misses. A fixed
table fails on all trees with probability at most
$\exp[-\Omega(\exp(v C n-o(n)))]$. The preceding count now
handles every $k\le\exp(\lambda n)$ with $\lambda<vC$.
Take v to its endpoint. This proves the lower bound with actual
codes. It uses the capacity limit for the tags and gives no
numerical construction beyond available block rates.

## Quantitative test

At $a=0.01$, a universal bound of $\exp(0.0025 n+o(n))$
exceptions for separated codes would force strictness. At
$C=\log T$ the lower exponent exceeds 0.0025. The general
upper estimate there exceeds 0.011. The [rational check](../checks/field_squares.py)
verifies both inequalities. The lower expression is increasing in
C above $D(a)$, so an improved upper exponent also gives a rate
bound by inversion. A single example requiring this many exceptions
would refute that specific target, without proving equality.

The pentagon replaces six by four and $5/7$ by $3/5$ with
$s=2a/(3(1-a))$. In the same range $4s\le1$ and
$\sqrt5<4^{3/4}$. Its known rate fixes the transition, including
for constructions using keyed blocks. The combinatorics uses
no conjecture about W32.3 or Haemers graphs.

## A stronger construction using the untouched prefixes

The preceding tag argument throws away the whole suffix. Instead
make the suffix respond to the default pairs and the prefix avoid
the exceptions. For $a>\rho$ put $H(a)=C-D(a)$ and
$L=\log7-C$. For any $0<v<1$ with $t=(a-v\rho)/(1-v)<5/7$,
$$
 \liminf_n n^{-1}\log(1+k_n(a))
 \ \ge\ \min\{vL,(1-v)H(t)\}. \tag{3}
$$

Fix a positive exponent $\lambda$ strictly below both terms and
allow $k=\lfloor\exp(\lambda n)\rfloor$ exceptions. The first
$vn+O(1)$ positions are the body, the rest the suffix. Choose
body tolerance $u>\rho$ and suffix tolerance $t'<t$ with
$vu+(1-v)t'<a$ and $(1-v)H(t')>\lambda$.

1. Fix a separated suffix code having more than
   $\exp((\lambda+\epsilon)n)$ matching suffixes within tolerance
   $t'$ for **every default sequence of pairs** for some
   $\epsilon>0$. To see existence, choose a slightly smaller
   tolerance above $\rho$. Use the [branching multiplicity proof](../G218.md#exact-deficit-of-the-softened-field)
   with fixed sufficiently large block length d. For each list
   the offspring mean is $A_d\Pr(\mathrm{Bin}(d,5/7)\le d t'')$
   at the smaller tolerance $t''$. Its log per site approaches
   $H(t'')$. A constant success probability for half the expected
   leaf count suffices. Linearly many independent trees with
   logarithmic final tags handle all lists and absorb rounding.
2. Give each suffix word its **own independent** randomly translated
   body tree, using the body construction at tolerance u. This
   union is separated between trees by the suffix and inside by
   the body. For a fixed table, the body succeeds with probability
   at least a constant p by the branching argument. Each given
   body string occurs with probability at most
   $\exp(-vnL+O(1))$ by uniform translations and the size bound
   on each block. Use whole blocks by rounding the split.
3. List the body-length prefixes of all exceptions **in the suffix**.
   There are at most k. With probability at least
   $p-k\exp(-vnL+O(1))\ge p/2$ a particular tree succeeds and
   contains none of those prefixes. Its successful word then sees
   only defaults throughout the suffix. The body already handles
   exceptions earlier in the word. For this fixed table, each
   matching suffix gives an independent chance. Failure probability
   is at most $\exp[-(p/2)\exp((\lambda+\epsilon)n)]$.
   The table count above completes the union bound. No conditioning
   on a randomly chosen winning code is needed.

### What scale of improvement would decide strictness?

As $a=\rho+z$ decreases to the transition, choose $v=H(a)/L$.
Then $v=O(z)$ and the second term in (3) is
$(1-v)H(\rho+z/(1-v))=H(a)-O(z^3)$ by Taylor expansion.
Thus the unknown exponent agrees with the volume expression
through **second order**, without assuming that the limit exists.
At the theta radius, a universal saving even of positive constant
times $z^2$ for arbitrarily small positive z would contradict
equality. The argument supplies no such saving.

At one percent, if $R=T$, using $v=0.016$ gives a necessary
exponent above 0.011659, while the unrestricted bound is below
0.011664. Thus a universal exponent at most 0.011659 would already
force strictness. The earlier 0.0025 test is superseded. These
figures concern decision counts conditional on theta equality.
They are **not** improvements of the capacity interval.
