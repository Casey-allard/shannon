# Imperfection and the length of a physical witness

Use [weighted tables](SLOPE_TABLES.md), with a finite nonempty
state graph H and a fixed allowed family of letter weights.
A path starts in a clique and ends in an independent set.
Let $L_n$ be the maximum such path sum on n steps. Include
unweighted tables by using weight one throughout. Put
$$
 I=\operatorname{imp}(H)=
 \max_{u\in\mathrm{QSTAB}(H),\,v\in\mathrm{QSTAB}(\bar H)}
 u^\top v .
$$
This is the imperfection ratio since the second body is the
nonnegative polar of STAB(H). In particular $1\le I\le |H|$.

## A two-sided estimate

For all positive m and n,
$$
 L_m L_n\le L_{m+n}\le I L_m L_n,\qquad
 L_d^{1/d}\le \rho:=\sup_n L_n^{1/n}\le (I L_d)^{1/d}.
$$
For the lower bound identify all allowed first sources with one
state and all allowed last targets with that same state, discarding
other starts and ends. At the start the sources already formed a
clique. At the end any two distinct transitions into the independent
set could not have both confusable sources and confusable letters.
Thus no duplicate entries are created, even on one step.
Concatenate at this single state with no reset letter.
For the upper bound cut a product after m steps. Its column of
remaining weights divided by $L_n$ is in QSTAB(H) by testing
every possible starting clique. The row of prefix weights divided
by $L_m$ is in the complementary body by testing every independent
terminal set. Pair them. Zero maxima give zero products directly.
The root bounds follow by repeating to a common multiple.

For ordinary letters on $G=C_7$, $L_d\le\alpha(G^{\boxtimes d})$
by path separation. Therefore for every host, regardless of order,
$$
 \rho\le\inf_d (I\,\alpha(G^{\boxtimes d}))^{1/d}. \tag{1}
$$
In particular if a geometric-weight product beats one at b in
G273's range, then by [interior extraction](INTERIOR_SLOPE.md)
the **ordinary** growth on this same host exceeds $R(b)$. Hence
$$
 \alpha(G^{\boxtimes d})>R(b)^d/I\quad\text{for every }d.
$$
At $b=.6529$ this rules out all hosts with
$I\le(3.31713)^3/33$ simultaneously by the
[cube value](PHASE_TREES.md). The one-step bound alone covers
$I\le3.31713/3$. This includes cycles of every odd order at
least eleven. Indeed on an odd cycle of order $2j+1$ the edge
polytope has only the half vector beyond independent indicators
by alternating perturbation. The uniform rotation of a maximum
independent set has each coordinate $j/(2j+1)$, giving
$I=(2j+1)/(2j)$ by scaling and the sum test. By symmetry this
also covers the complements. There is no fixed order restriction.

## Shortening at two exponents

Take $.64\le b_0<b_1<\beta$ and put
$$
 \delta=(b_1-b_0)L(B-\beta)/(B-b_1).
$$
A path sum above one at $b_1$ implies a path sum above one at
$b_0$ of length at most
$$
 d=\lfloor\log I/\delta\rfloor+1 .
$$
Use all simplex parameters here. Indeed G273 gives a path
family on the same host with positive $F_{b_1}$ and actual
marginal floor .01. Its excess per site exceeds
$L(B-\beta)/(B-b_1)$ by the interior theorem. Use its actual
marginals at $b_0$. The weighted sum exceeds $\exp(n\delta)$
on the resulting n letters by the Gibbs identity. The two-sided
estimate gives $L_d>\exp(d\delta)/I\ge1$ at $b_0$.
Applying G273 again gives an ordinary code of length at most d
with rate above $R(b_0)$. This bound has no dependence on the
length of the original table sequence.

For a second version use [the envelope graph U](SLOPE_ENVELOPE.md).
If an ordinary path family on H with letters in U beats
$(2^{156}D)^n$, take
$d=\max(1,\lceil\log I/3.2\rceil)$. Some d-step family then has
more than $(2^{156}D)^d/I$ paths. Since
$$
 156\log2-3.2 >
 .5+321/8+6\log(1+200\sqrt{16000\pi}),
$$
the same finite interpolation as in the envelope proof forces
a physical code of length at most kd beating $R(b)$. Here we
claim a physical code, without requiring one-letter transitions
on the original host inside each block.

## Scope

It suffices for the universal test to use the single host sequence
$H_m=\overline{G^{\boxtimes m}}$. Each code of length m is itself
a clique of starting states. Emit and discard the first letter
and pad the suffix by zero at every step, ending at one state.
Confusable emissions from distinct adjacent states force distinct
adjacent successors. This realizes the exact weighted sum.

The imperfection grows on these hosts. For the complementary
graph $G^{\boxtimes m}$ the constant $2^{-m}$ column is in QSTAB
by the clique bound. Its total divided by maximum independence
is $(7/2)^m/\alpha(G^{\boxtimes m})$. Thus
$I\ge(7/(2T))^m$ by complement symmetry. No uniform bound
on this factor is established here.
