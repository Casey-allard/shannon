# Seventh harmonics and the price of a common origin

[Polar contact](POLAR_CONTACT.md) tests distances. Here we retain complex phase.
[Hidden lists](HIDDEN_LISTS.md) allows arbitrary samples. We remove that freedom by
requiring exactly one lift of **every** relative address. The failed premise is
that controlling all overlapping list sizes suffices to control global labels.

## What comes free

Interpret seven as harmonic degree. Put $z=\zeta^x/\sqrt2,w=\zeta^y/\sqrt2$
on the unit three-sphere in four real dimensions, $\zeta=e^{2\pi i/7}$.
The complex polynomials $z^6w,z^6\bar w$ are homogeneous harmonic of degree seven
since the Laplacian pairs each variable with its own conjugate derivative.
After multiplying by $2^{7/2}$ their phases have indices $d=y-x,b=-x-y$.
Thus $x=-(b+d)/2,y=(d-b)/2$ mod seven. Even the two original first harmonics
are recoverable. All holomorphic degree-seven terms alone are invariant under
simultaneous seventh-root rotation. And the pure seventh power is constant on
one seven-note circle. These distinctions require phase, not just intensity.

This inverse recovers the pair **fed into it**. For channel outputs it recovers
outputs. Inputs (0,0) and (1,1) can both yield (1,1). No function of that reading
can separate them. A packing constraint must act before the measurement.

## A sharp control from G200

Use the equivalent channel $x\mapsto x+\{0,1\}$. For a triple, keep only
the two differences from the first received symbol. Relative noise is
$E=\{0,1\}^2\cup\{0,-1\}^2$. The functional $u+2v$ maps E bijectively
to the seven residues. Its kernel tiles the plane by translates of E, so exactly
$7^n$ messages survive n such triples by disjoint volume and product tiling.
Sending differences through fresh channels is a different operation [G200](../G200.md#adjudication).

## Keeping the origin

Write $c=\Theta(C_7), T=\vartheta(C_7), A_m=\alpha(C_7^{\boxtimes m})$.
Let $G=\mathbb Z_7^n$, $L=49^n$. At each address $a=(u,v)\in G^2$ choose
one origin $f(a)\in G$ and transmit $(f,f+u,f+v)$. Color the addresses so
that any two sharing a possible physical reading have different colors.
Write $K_n$ for the minimum number over all tables. These are auxiliary labels,
not free channel symbols. The largest color is a genuine code.

**Normalization.** For large n the same minimum holds if every reading must see
$(1\pm1/n)(8/7)^n$ addresses. Indeed, independently translate each color by
a uniform common shift $(h,h,h)$. Addresses and within-color separation survive.
For a fixed reading each color contributes an independent zero or one. Summing
over all addresses and averaging over shifts counts each physical word with
weight $7^{-n}$, so the mean is $8^n/7^n$, also the deterministic spatial
average. Chernoff and a union bound cost at most
$2\cdot343^n\exp(-(8/7)^n/(3n^2))=o(1)$. The largest list equals the
clique number since pairwise intersecting consecutive pairs on a seven-cycle
share a vertex, coordinate by coordinate.

**Rate.** We have
$$
 L/A_{3n}\le K_n\le\left\lceil(1+\log L)L/s\right\rceil,
 \qquad s\ge M-M^2/(2L),\quad M=A_n A_{2n}.
$$
The lower inequality counts one color at a time. Take optimal codes U,V at
lengths n and 2n. For each $x\in U$ independently translate V uniformly in
$G^2$ and prepend x. Separation survives. Relative addresses within a slice
are distinct and each pair of slices has expected intersection $|V|^2/L$.
Delete duplicate addresses, retaining s distinct ones with the stated guarantee.
Uniform independent translates of that set at the displayed budget leave fewer
than one address uncovered in expectation. Realize translations on the last two
blocks and assign each address to its first covering copy. Since $T^3<49$,
$s/M\to1$. By supermultiplicativity of code sizes,
$$
 \lim K_n^{1/n}=49/c^3.
$$
Concatenating tables and color pairs also gives $K_{n+m}\le K_nK_m$.
Thus any table with $K^{1/n}<49/3.2588588840205^3$ improves the cited
lower bound. Reaching $49/T^3$ asymptotically would settle equality.
The proof of the upper inequality imports optimal codes and supplies no such construction.

## Why local checks miss the cost

Take iid uniform origins. The same list concentration holds by independent
addresses. Yet with high probability every separated subset has size below
$3.02^{3n}$. Apply the [container proof](HIDDEN_LISTS.md) at $m=3n$.
Each container meets the table in a sum of independent indicators with mean
at most $(5.76^m+O(m2.92^m))/7^n$. Since $5.76^3/7<3.02^3$,
the tail at $3.02^m$ beats the log container count $O(m^2 2.92^m)$.
Hence even simultaneously near-minimal lists permit exponentially excessive
label cost.

Even adaptive probes of addresses can miss this. Start with a fixed optimal
table and coloring. Independently assign each address a uniform bucket among
$H=\lceil1.22^n\rceil$, refining each color. Shift each refined color as above.
Compare with iid origins carrying the same tags (possibly invalid).
A probe returns origin and tag together. Even given the base table and partition,
before a repeated refined color on distinct addresses every fresh answer has
a fresh uniform shift. Cache repetitions. The transcript variation distance
for $Q\le1.1^n$ probes is at most $\binom Q2/H=o(1)$ by sequential coupling.
Conditioning on the high-probability properties above adds $o(1)$.
The label budgets still separate exponentially since $1.22<(3.25/3.02)^3$.
This excludes advance access to the bucket map and reverse lookups by reading.

## How rare would equality be?

For $K=(49/T^3)^n\exp(o(n))$ the number of properly colored tables with
labels in $[K]$ is at most $\exp(o(nL))$. For fixed small $\eta>0$ rerun
the same container proof with cutoff $(Te^\eta)^m$. Choose small $a>0$
with binary entropy in nats $h(a)+a\log(2r)<\eta$, $r=1/(2\cos(\pi/7))$.
The short-distance weighted sum is then negligible against the average row
at cutoff. Positive long entries are at most $r^{am}$, giving the same
pivot proof with $Tr^a$ replacing 2.92. Choosing K containers costs
$O(Km^2(Tr^a)^m)=o(L)$ nats. For fixed containers the sum over addresses of
allowed origin-label counts is at most $K((Te^\eta)^m+O(m(Tr^a)^m))$.
AM-GM bounds the product by $\exp((3\eta+o(1))nL)$. Send $\eta$ to zero.
Among iid tables the probability of such a coloring is therefore at most
$\exp(- (\log7-o(1))nL)$. If equality holds, some such budget admits at
least one regular table, matching this leading exponent. Counting gives no
efficient way to find it.

Calibration uses only odd-cycle binary noise and the cited C7 kernel. For C5
the rate proof works unchanged since $(\sqrt5)^3<25$, yielding root $\sqrt5$
even for nonlinear choices of optimal seeds. No W32.3 or Haemers graph
analogue is assumed.
