# Separated codes strictly beyond the Fourier midpoint

[Priority laws](PRIORITY_LAWS.md) obstructs a fixed padding block.
Here we choose a new block for each placement. We transfer the
low-mode correction of [Flat holes](FLAT_HOLES.md) from a density
outside the code to the actual selected words.

**Theorem.** Along unbounded lengths there exist separated codes with
$$
 \liminf n^{-1}\log |C_n|\ge 1.02331384,\qquad
 \liminf -n^{-1}\log\beta(C_n)\ge .21211766 .
$$
Both exceed the [midpoint](PRIORITY.md) requirements $1.02327988$
and $.21182447$ (rounded up). This defeats that converse test.
It does not give the Lovász rate.

Use normalized Fourier coefficients (uniform expectation against
a character) on functions. For a law use its density with respect to
uniform measure. Write $w(k)$ for Hamming weight, $H$ for binary
entropy in nats and $D(x)=H(x)+x\log6$. Polynomial factors are uniform.

## Placement and the seed estimate

Take $p=.47265$, $h=pn$, $m=(n-h)/5$ integral along a subsequence.
Let $b=\log(7/3)$, $v=e^{-bh}$, $L=\lceil1/v\rceil$.
One seed consists of h zero positions and m independent blocks of
the [367 words](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json).
Its blocking cylinder allows ternary values on the h positions
and anything elsewhere. This contains the entire closed neighborhood.
For each of L rounds independently permute all n coordinates
uniformly and translate uniformly, using the same permutation
and translation for seed and cylinder. Keep every seed word outside
all earlier cylinders. Block even with discarded proposals. This
gives separation and no repeated retained words.

For either seed or cylinder let f be its uniform probability density
after permutation, before translation. Put $d=.033$. We claim
$$
 \mathbb E_{\rm perm}|\widehat f(k)|^2
 \le {\rm poly}(n)\exp[-.72\min(w(k),dn)].                 \tag{1}
$$
For the cylinder the probability that the support lies in padding
is at most $p^{w(k)}$. For the seed the squared block biases at
weights zero through five are bounded by $u=(1,.001,.003,.04,.45,.45)$
by the [integer check](../checks/variable_padding.py). With
$P(t)=\sum_{j=0}^5\binom5j u_j t^j$, average over the uniform
support of size $w=xn$. The bound is the coefficient of $t^w$
in $(1+t)^h P(t)^m$ divided by $\binom nw$. No distributional
assumption about the nonzero letters is needed.

For $0<x\le.1$ use $t=x/(p-x)$ and bound the coefficient by
evaluation divided by $t^w$. Up to $O(\log n/n)$ the log per site
is at most
$$
 pH(x/p)-H(x)+(1-p)\log P(t)/5 \le x\log p+.025x<-.72x.
$$
For the first term integrate the derivative
$\log((p-x)/(1-x))\le\log p$. For the second,
$(P(t)-1)/x$ increases with x and the endpoint suffices.
For $x\ge.1$ use $t=x/(1-x)$, by a limit at one. Then
$P(t)/(1+t)^5\le .45+.55(1-x)^5$ and
$(1-p)\log(.45+.55\cdot.9^5)/5<-.026$.
This proves (1), including the trivial zero mode.

## The changing mask

Let $A_i$ indicate sites outside the first i cylinders, $A_0=1$.
At step i write $A=A_{i-1}$. For either type of translated density
set $X_i(k)=\widehat{A f(\cdot-t_i)}(k)$ and
$Z_i(k)=X_i(k)-\widehat A(k)$. Conditional on the past, Z is centered,
bounded in modulus by two, and has second moment at most
$$
 \sum_j \mathbb E_{\rm perm}|\widehat f(j)|^2
                   |\widehat A(k-j)|^2.                       \tag{2}
$$
Indeed the translated coefficients pick up orthogonal characters
of the fresh shift. For cylinder innovations the exact recursion is
$$
 \widehat A_i(k)=(1-v)\widehat A_{i-1}(k)-v Z_i^{\rm cyl}(k).
$$
First, uniformly in i and k,
$|\widehat A_i(k)-(1-v)^i1_{k=0}|\le n/\sqrt L$
with probability tending to one. Unroll at each deterministic i,
apply Azuma to each component with increments bounded by $2v$,
and union bound over $L7^n$ choices. Stop subsequent innovations
after the first violation, a predictable decision before each step.

Write $B(k)=\exp[-.72\min(w(k),dn)]$. Before stopping, (2) is at
most $\mathrm{poly}(n)B(k)$ for both types. Indeed the term $j=k$
uses (1), the other terms of weight at most dn cost at most
$\mathrm{poly}(n)e^{nD(d)}/L$ by the first mask estimate, and all
higher weights together cost at most $\mathrm{poly}(n)e^{-.72dn}$
by Parseval on A. Here $D(d)<.20415$ and $pb>.40047$.

For either type the sum of stopped innovations up to any i with
deterministic weights bounded by one in modulus is
$O(\mathrm{poly}(n)\sqrt{L B(k)})$ with failure probability at most
$\exp(-\Omega(n^2))$ for each fixed choice. Apply
[Freedman, Theorem 1.1](https://arxiv.org/pdf/1101.3039) to real
and imaginary parts and their negatives with total conditional
variance bounded by $L\,\mathrm{poly}(n) B(k)$, using n times the
square root of this upper bound as threshold. Even the smallest
$LB(k)$ grows exponentially. We need only the geometric weights
in the mask recursion and unit weights for the seed sum. Union
bound, then discard the exceptional stopping event. Consequently
$$
 |\widehat A_i(k)-(1-v)^i1_{k=0}|
 \le \mathrm{poly}(n)\sqrt{B(k)/L}.
$$

The retained indicator divided by $L367^m/7^n$ has Fourier
coefficients $L^{-1}\sum_{i=1}^L(\widehat A_{i-1}(k)+Z_i^{\rm seed}(k))$.
The constant is $(1-(1-v)^L)/(Lv)+o(1)\to1-e^{-1}$.
For the resulting uniform law with density F and coefficients c,
$$
 |c_k|\le \mathrm{poly}(n)\sqrt{B(k)/L}\quad(k\ne0).             \tag{3}
$$
This includes the drift from all earlier rejected words.

## Flattening and selection

Let S contain the nonzero frequencies of weight at most dn and
let g be the real Fourier projection of F onto S. By (3),
$$
 \|g\|_\infty\le\sum_{j\in S}|c_j|
 \le \exp[n(D(d)-pb/2-.36d)+o(n)]=o(1),
$$
since $D(x)-.36x$ increases on this interval and the exponent
is below $-.0079$. Use the nonnegative density $F(1-g)$, with
mass $1+o(1)$. At nonzero k the term $j=k$ in the product convolution
exactly cancels $c_k$ if k belongs to S. All remaining terms together
cost at most
$$
 \sum_{j\in S,\ j\ne k}|c_j c_{k-j}|
 \le \exp[n(D(d)-pb-.72d)+o(n)].
$$
By Cauchy each square sum here uses at most $|S|$ distinct nonzero
frequencies. Sum (3) squared over the lowest weights first, since
the bound is nonincreasing, and use monotonicity of $D(x)-.72x$
up to d. This exponent is below $-.220$. Uncanceled high coefficients
cost at most $\exp[-n(pb/2+.36d)+o(n)]$.

Finally retain each surviving word x independently with probability
$(1-g(x))/2$. Expected Fourier sums are proportional to those of
the corrected law. Hoeffding and a union bound give deviations
$O(\sqrt{nM})$ simultaneously, M the size before this last thinning.
Expected size is $(1+o(1))M/2$. Thus normalized error is at most
$\exp[-n(pb+(1-p)\log(367)/5)/2+o(n)]$, negligible. Separation
persists, proving the theorem since
$$
 pb+(1-p)\log(367)/5=1.0233138478\ldots,\quad
 pb/2+.36d=.2121176668\ldots .
$$

**Scope.** This constructs a restricted family and imposes no
upper bound. The pentagon and its keyed optimal blocks still obey
Priority. The numerical margins require the heptagon seed and are
not assumed on pentagons or the Schläfli complement. No change to
the W32.3 window or multiplicative invariant is proposed.

## The entire upper half of the transfer curve

In the notation of [Priority](PRIORITY.md), with $t=\log T$,
$$
 A(s)>t-2(t-b)s/b\qquad (b/4\le s<b/2).
$$
The endpoint $b/2$ has the known non-strict guarantee. In particular
any strict converse using that line must use a smaller exponent.

Take $p_*=.47265$, $p\in[p_*,1)$,
$q=1-p$, $d=.033+.06(p-p_*)$, $z=.044q/d$.
First take rational p. In the proof above replace .72 by z and .36
by $z/2$. For $0<x\le .1$ the block cost is at most $.048qx$:
$(P(x/(p-x))-1)/(5x)$ decreases in p and is below .048 at the
old worst endpoint. Also
$$
 d(-\log(p)/q-.048)
 \ge d(1+q/2+q^2/3+q^3/4+q^4/5-.048)>.044.
$$
The polynomial on the right is concave in q since all coefficients
of degree at least two are negative. Check both endpoints.
For $x\ge.1$ the old binomial estimate costs at most $-.05q$
in log per site. Thus (1) holds with these replacements.

The required correction margin is $D(d)<pb/2+.022q$. It holds
at $p_*$ and the derivative of the left side with respect to p is
at most $.06\log(6(1-.033)/.033)<.32$, below $b/2-.022$.
Also $D'(d)>z$, since $d<.065$ and $z<1$. This margin implies
$D(d)-pb<-zd$ for the coarse mask step since $pb/2>.066q$.
It gives both positivity and the residual bound after correction.
Thinning is harmless because $r=\log(367)/5>.044$.

We obtain log rate at least $pb+qr$ at $s(p)=pb/2+.022q$.
The same follows for real p by taking rational parameters approaching
from above and using monotonicity of A. This rate exceeds the line
there since
$$
 .044>b(t-r)/(t-b)=.04378839\ldots .
$$
Finally $s(p_*)>b/4$ and the construction at $p_*$ already strictly
exceeds the higher line value at $b/4$. This covers the short
remaining interval too.
