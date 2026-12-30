# Uniform loss for overlapping phase rules

The [three-coordinate test](PHASE_CHAIN.md) has a strict separator
$(r,r^2,r^3)$ even for **50** labels. The sink argument required nonnegative
entries individually. Here we allow a negative pair and count seven layers
jointly instead of bounding each center separately.

Use $r=1/(2\cos(\pi/7))$, $K=(I+rA)^{\otimes3}$ and $Q=(7/(1+2r))^3$.
Let Y be PSD of trace one on at most 50 cube labels, padded by zero,
with at most two nonzero unordered off-diagonal confusable entries.
If $\langle K-J/Q,Y\rangle=0$, we claim
$$
 \sum_{\{i,j\}\text{ confusable},\ i\ne j} K_{ij}Y_{ij}<0.
$$

Suppose the sum is nonnegative. Then $\langle K,Y\rangle\ge1$.
By [complementary slackness](PHASE_SUPPORT.md) rescale the Gram vectors
to give a unit b with $\sum_j K_{ij}v_j=b$ at every physical center.
Write
$$
 a_i=\|v_i\|^2,\quad p_i=\langle b,v_i\rangle
 =a_i+\sum_{j\sim i}K_{ij}\langle v_i,v_j\rangle,\quad
 \sum_i p_i=Q.
$$
Discard zero vectors from the support of size M. Ordinary points are
those incident to no nonzero confusable entry. At ordinary points $p_i=a_i$.
Count by I the ordinary points with $v_i=b$, and write $F=M-I$.
We use F also for that remaining set.

## Signs and parallel vectors

Either all confusable entries are nonnegative or there is exactly one
negative pair u,v and one positive pair. In the mixed case order
$a_u\le a_v$, set $c=K_{uv}$ and note
$$
 p_v\ge(1-c)a_v>0,\quad p_u\ge a_u-c\sqrt{a_u a_v}.
$$
If $p_u<0$, then $\sqrt{a_u}<c\sqrt{a_v}$, whence
$p_v\ge(1-c^2)a_v$ and $cp_v\le c/(1-c^2)<1$ by Cauchy.
Neither negative endpoint can be parallel to b. Otherwise their inner
product is $p_u p_v<0$ and $(1-cp_v)p_u\ge a_u>0$, impossible.
All other points have $p_i\ge a_i>0$. Thus F contains at most s vectors
parallel to b, with $s=2$ in the mixed case and $s=4$ otherwise.
Each I point is isolated. Its neighbors must have $p_j=0$, possible
only at u, and the vector equation forbids a lone nonzero neighbor.

## Degree upper bound

Write $d_i=\sum_{j\in F,\ j\sim i} K_{ij}$. Summing the scalar equations
over F gives
$$
 2Q-2M+F=\sum_{i\in F}(1-d_i)p_i.
$$
At ordinary x in F set $R=\|b-v_x\|>0$. Each neighbor j other than the
negative endpoints has $\|v_j\|\le R$, since
$a_j\le p_j=\langle b-v_x,v_j\rangle$. The triangle inequality in the
vector row implies $d_x\ge1$ unless a negative endpoint is present.
Without a negative pair the right side is therefore at most four.

In the mixed case charge ordinary x of degree below one adjacent to u
at most $4.86 K_{xu}p_x$, since $r^{-3}-1<4.86$. For remaining deficient
ordinary points v is a neighbor, so $\|v_v\|\le R/(1-c)$ by the same
inner product argument. Thus $1-d_x\le K_{xv}c/(1-c)\le1.25 K_{xv}$.
Summing these charges by the rows at u,v costs at most
$$
 4.86(1-p_u-cp_v)+1.25(1-p_v-cp_u).
$$
This plus the two endpoint terms is at most 6.11. Indeed the deductions
have coefficients $A=3.86+1.25c+d_u$, $B=0.25+4.86c+d_v$.
For negative $p_u$, completing the square gives
$-p_u\le c^2a_v/4\le c^2p_v/[4(1-c)]$.
Since $d_u\le(1+2r)^3-1<8.5$, we have
$Ac^2/[4(1-c)]<4.08c<B$. The other exceptional endpoints contribute
at most $2(1-r^3)$ because each has $d_i\ge r^3$ and $0<p_i\le1$.
Hence in either case
$$
 F\le2M-2Q+6.11+2(1-r^3)<2M-65,
$$
so $F\le34$ and $I\ge16$ (use $F\le2M-66$).
In the all-nonnegative case the better bound $F\le2M-70$ gives
$F\le30$ and $I\ge20$.

## The seven layers force the opposite inequality

Fix a center on the first two axes. In each third-coordinate layer i
sum the vectors in the centered three-by-three square with the first
two kernel weights, obtaining $g_i$. Then
$g_i+r(g_{i-1}+g_{i+1})=b$ cyclically.
If two layers have no F point in the square, **all** $g_i$ are parallel
to b. Indeed the perpendicular projection solves the homogeneous equation,
whose modes are frequencies 3 and −3. Their values at any two different
indices are linearly independent as evaluation rows.

If three consecutive layers lack F, their middle physical center is an
I point. Otherwise the scalar row would express 1 as a nonnegative integer
sum of $r,r^2,r^3$, impossible by the irreducible cubic
$r^3=2r^2+r-1$. At a centered I point (index zero), isolation and the
recurrence force
$$
 g_0=b,\quad g_{\pm1}=0,\quad g_{\pm2}=(2r-r^2)b,\quad
 g_{\pm3}=(-1+3r-r^2)b.
$$
Thus only one I point can be centered on this line. Each of the four
outer layers must contain F because neither coefficient is a nonnegative
integer combination of $1,r,r^2$.

Consequently at least three layers contain F. Two or fewer leave three
consecutive gaps and hence force four occupied layers. With a centered
I point at least four contain F. If six or more layers contain F the
baseline six entries already hold (a centered I point has empty adjacent
layers). Otherwise two empty layers force parallel sums, so each occupied
layer needs at least two F points unless one is itself parallel to b.
Summing over 49 centers, with each F point counted nine times, gives
$$
 9F\ge294+2I-9s.
$$
In the mixed case this says $306\ge308$. Without a negative pair it says
$270\ge298$. This proves strict separation.

## What transfers to capacity

Compactness of the normalized systems in [the chain test](PHASE_CHAIN.md)
now gives one $B<Q$ for all path lengths. In fact any decomposition used
there with at most two surviving confusable entries per aggregate and
at most 50 labels works. By the [adaptive inequality](PHASE_SUPPORT.md#adaptive-strengthening-without-paying-for-a-public-history),
a positive average density of such steps on the actual prefix components,
even after conditioning costing sublinear information, would force strictness.

**Counterexample to using the worst component.** In length N, take every
choice of three positions and nine disjoint guard positions. Assign these
polynomially many groups distinct base words over 0 and 2 at Hamming
distance at least 25 (repeat each bit 25 times and pad for large N).
In each group overwrite the triple by all 343 possibilities and the guards
by distinct identifiers over 0 and 2. This remains a code since two groups
change at most 24 positions between them. For every ordering of triples
and every step with at least nine later positions, some group has identical
prefix and all possible next triples. Hence the whole cut has full price Q.
These extra words can be united with any near-endpoint family after a
common random translation of the extras and deletion of conflicting old
words. Expected lost fraction is at most the number of extras times
$(3/7)^N$ by a union bound. This attacks unconditional worst-cut density
only. A one-bit tag can separate the extras from the old code.

The unresolved test is on components carrying substantial probability
under cheap conditioning. No numerical bound changes here. The pentagon
admits $1=r+r^2$ and a tight diagonal, so the layer argument cannot be
exported to it. No universality is assumed for nonlinear pentagon products,
W32.3 or Haemers. See [exact checks](../checks/phase_balance.py).
