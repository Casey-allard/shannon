# A quantitative transfer from arbitrary codes to exponentially small Fourier bias

B18 warns against assuming one large Fourier peak. [G207](../G207.md)
constructs codes with many peaks at every attainable rate. [G245](../G245.md)
goes the other way with random headers. We remove the requirement that
whole branches be separated before placement. Retain the individual words
that fit, controlling every frequency even after that selection.

## Packing the unused positions

Let C be any nonempty independent set of size m in the nth strong power.
Write N for $7^n$, V for its closed neighborhood and $v=|V|/N$.
For any nonempty D use the maximum bias
$$
 \beta(D)=\max_{k\ne0}|\sum_{x\in D}\exp(2\pi i k\cdot x/7)|/|D|.
$$
There is a separated D of size at least $m/(2v)$ with
$\beta(D)\le 1000\sqrt{nv}$. In particular no product or Fourier
hypothesis on the initial code is needed.

Draw $L=\lceil1/v\rceil$ independent uniform shifts. At step i keep
all points of the shifted C outside **all earlier shifted V**, even the
neighborhoods of points previously rejected. This is separated within
and across steps. Each candidate survives with probability $(1-v)^{i-1}$,
so expected size is $m(1-(1-v)^L)/v\ge(1-e^{-1})m/v$.
The same formula with arbitrarily many steps gives $\alpha_n\ge m/v$
by taking a limit. In particular any code near the true capacity in
root size has $v=\exp(-o(n))$.

Each nonconstant character sum has expectation zero by translation.
For its real or imaginary part, or for size, reveal shifts in order.
Changing the current shift changes the current contribution by at most
$2m$. In any future copy only points in the symmetric difference of the
two current neighborhoods can change status. Conditional on either
history their expected number under the same future draws is at most
$2mv$ per copy, since we inspect the unfiltered copy. Thus the range
of the current conditional expectation has width at most
$2m+2mv(L-1)\le4m$. This is a martingale bound, not a deterministic
Lipschitz estimate for changing an early shift after seeing the others.

By Azuma at threshold $16m\sqrt{nL}$ the failure probability per real
component is at most $2e^{-8n}$, so all bounds hold together by union
over at most $2N$ components. When $\sqrt{nv}\le1/1000$ this leaves
size at least $m/(2v)$ since $L\le2/v$, with the asserted bias.
Otherwise bias at most one suffices and use the expectation for size.

## An unrestricted upper-bound test

Let $b=\log(7/3)$ and let $A(s)$ be the supremum of limsup log rates
$\log |D|/n$ along unbounded sequences with
$\liminf(-\log\beta(D))/n\ge s$. For $0<s<b/2$,
$$
 (1-2s/b)\log\Theta+2s\ \le A(s)\le\log\Theta.
$$
Indeed pad an optimal code by fixed zeros in a fraction $2s/b+o(1)$
of the final positions. Each padding site multiplies neighborhood
density by $3/7$. Apply the packing above. The original code can be
chosen maximum, in which case its neighborhood is the whole space.
The resulting **single indicators** have all hard displacement zeros
and the exact identity $F*F=NF$ under unnormalized Fourier transform.
These conclusions also hold on a fixed sum class using relative
characters: keep the largest of seven slices and translate it to sum
zero. Its nontrivial relative biases are at most seven times the
original bias by the character filter. Ambient constant-vector modes
then have bias one and must be excluded.

Consequently $\Theta<T$ is equivalent to finding **one** interior s
with
$$
 A(s)<\log T-p_*s,\qquad p_*=2\log(3T/7)/b=0.8307917\ldots .
$$
The forward implication uses small positive s. In the other direction
a margin h below this line gives $\log\Theta\le\log T-h/(1-2s/b)$.
Even a single finite code can be powered before padding, so that
the same upper bound applies to every finite root size. The lower
bound on A improves the random prefix in G245 from header rate
$\sqrt{7/3}$ to $7/3$ and doubles the guaranteed bias exponent.

**Failed stronger premise.** An unrestricted estimate
$|D|\le T^n\beta(D)^p e^{o(n)}$ for $p>p_*$ would appear sufficient.
It is already false: start with a singleton, so $v=(3/7)^n$, obtaining
log rate at least b and bias exponent at least $b/2$. A converse must
respect this endpoint. This transfer gives no strict inequality by
itself. The same argument works with five and $b=\log(5/3)$, including
optimal keyed pentagon blocks. There it forbids any improvement below
the corresponding line. The packing step also works on a vertex
transitive graph with uniform random automorphisms and any bounded
mean-zero observables in place of characters. It uses no theta
attainability premise for Haemers examples.

## What to test

At $s=b/4$, the target is a root size below $\sqrt{7T/3}$ for
exponentially flat codes. Parseval alone gives $|D|\ge
N/(1+(N-1)\beta^2)$, in the wrong direction. A test must use the
simultaneous identities for **all** forbidden shifts d:
$$
 \sum_j F(j)F(k-j)e^{2\pi i j\cdot d/7}=0\quad(k\text{ arbitrary},\ d\ne0),
$$
from $1_D(x+d)1_D(x)=0$, or other information beyond this norm bound.
A mean over k that loses the exclusion of the constant mode may
erase the entire advantage. An upper estimate for flat codes at one
interior exponent can now be audited against a numerical threshold
before attempting any unrestricted generalization.
