# A stronger entropy inequality away from missing outputs

Use [G271 notation](OUTPUT_SLOPE.md) with $T=\vartheta(C_7)$,
$L=\log(7/6)$, $\beta=\log(T/3)/L$. Put $p=61/20$,
$B=1-1/p=41/61>\beta$. Write $y_i$ for the actual fair output
marginals of any input law, and $D_i=\log7-H(y_i)$ (different
from G271's coverage deficit).

**Interior theorem.** If every $y_i(j)\ge.01$, then
$$
 J\le n\log T-B\sum_i D_i. \tag{1}
$$
At uniform marginals the right side is unchanged. For nonuniform
marginals the coefficient of the entropy loss has increased.
Independent triples violate (1) without the floor.

**Finite extraction.** For $.64\le b<\beta$, if **any** law of
length n has $F_b=g-be>0$, there is a separated code on
$1\le m\le n$ letters with rate strictly greater than
$$
 R(b)=T\exp\left[-\frac{B(\beta-b)L}{B-b}\right]. \tag{2}
$$
This also holds inside the original finite host for any weighted
path sum above one. The input to the implication need not obey
the floor. The [rational checker](../checks/interior_slope.py)
gives the following rounded down thresholds.

| b | R(b) exceeds |
|---:|---:|
| .65 | 3.2724 |
| .652 | 3.3018 |
| .6529 | 3.31713 |

For b=.647 the [erasure theorem](SLOPE_ERASURE.md) gives the
stronger threshold 3.259. These are implications, with no witness
asserted. Equation (2) tends to T without a fixed loss.

## Local proof

Take the coverage $c_j=p'_j+p'_{j-1}$ of a point of the theta body,
$A=2T/7$, $t=\min c_j$, and $w_j=c_j^p/(7A^p)$. We claim for
every probability vector y with minimum at least .01 that
$$
 \sum_j y_j\log(y_j/w_j)\ge0. \tag{3}
$$
Use infinity when any w entry vanishes. The w need not sum to one.

If $t\ge1/2$, use the centered reflection angles of G271 with
$d=2A-1$, $v=\pi/14$. Their sum is at least $\pi/2$, each is in
$[0,\pi/4]$, and $c_j^p/A^p=f(a_j)$ for
$f(a)=[A/(d+\tan^2 a)]^p$. Here $f(v)=1$.
As in G271 the sign of the second derivative is the sign of
$$
 -d+(2p+1-3d)x^2+(2p-1)x^4,\qquad x=\tan a.
$$
The expression increases and is negative at v. Thus the tangent
at v majorizes f through the concave region and also through
the following convex region if it wins at the last endpoint.
There $f(\pi/4)=2^{-p}<1/8$, whereas the tangent exceeds
$1-2p(.229)(1+.229^2)(5\pi/28)/.9479>1/8$.
Summing the decreasing tangent yields $\sum w_j\le1$.

If $t\le1/2$, the uncentered reflections of G271 give a total
loss at least $.38t$ on the six other sites at exponent q, hence
also at $p>q$. Thus
$$
 \sum c_j^p\le6-.38t+t^3 .
$$
On $[.16,.5]$ the maximum is at an endpoint and is at most
5.943296, below $7A^p>5.945$. For smaller t we only know
$\sum w_j\le6/5.945<1.01$, but the least w is below .0007.
At this coordinate $y_j\ge.01$ gives
$y_j\log(y_j/w_j)-y_j+w_j\ge.01(\log(100/7)-1)>.01$.
All other scalar remainder terms are nonnegative. This pays for
the excess mass and proves (3) in the last regime.

From (3),
$H(y)+\sum y_j\log c_j\le \log(2T)-B(\log7-H(y))$.
Apply the weighted theta and clock argument in G271 through the
supporting derivative step, taking at each site coverage maximizing
$\sum y_j\log c_j$. Subtracting $n\log2$ proves (1).

## Extraction and the host

Round conflicts by [SHORTEST](SHORTEST.md). For a weighted code
with sum above one, normalizing its word weights gives positive F
by the same Gibbs identity. On the current separated support take
the actual output marginals as weights' parameters. This always
gives a sum at least $\exp F$. If any marginal has minimum at most
.01, the five-plus-two estimate in SHORTEST gives half weight
at most one and every triple has weight at most one. Keep an
adjacent pair at that coordinate and project as in the deletion
lemma, retaining a sum above one. Renormalize and repeat.
Each such projection stays on the same host by the table composition
proof in SLOPE_ERASURE. When starting from a full path family,
all surviving paths are retained at each restriction. Length zero
cannot give a strict excess.

On the final m sites put $D=\sum D_i$. We have
$$
 m\log T-(\beta-b)mL-bD < H(X) \le m\log T-BD.
$$
Thus $(B-b)D<(\beta-b)mL$. Substitute in the **lower** bound
and use $\log|S|\ge H(X)$ to prove (2). For a path family the
initial and terminal sets remain a clique and an independent set.

As a consequence, for every fixed finite H some $b_H<\beta$
admits an invariant body even for arbitrary simplex weights.
Indeed [SWITCH](SWITCH.md) bounds ordinary path rates strictly
below T for large lengths, since a prefix determines a subset
of the states and hence there are at most $2^{|H|}$ continuation
sets at every cut. At each smaller positive length strictness
follows from integrality and irrationality of $T^m$ (its real
conjugate of larger modulus rules out rationality). Choose
$R(b_H)$ above this host's supremal ordinary rate. No weighted
product then beats one, giving the reachable hull in
[SLOPE_TABLES](SLOPE_TABLES.md). This does not give a uniform
$b_H$ as H grows. The construction side now has a quantitative
target for growing hosts, without an assumption of periodicity.
