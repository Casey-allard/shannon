# Common conditional distributions and the cost of local choices

[Four waves](LINE_CONES.md) · [G239](../G239.md) · [G240](../G240.md) · [G241](../G241.md) · [G242](../G242.md) · [Checks](../checks/shared_lines.py)

Let $A$ be cycle adjacency, $M=I+A$, $P=I+uA$,
$u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$ and J the all-ones matrix.
Put $E=p^t M^{\otimes n}p$ for a word law p and $D_n=\log(T^n E)$.
All logs are natural. The goal of reaching Lovász is equivalent to
$D_n=o(n)$ along some sequence, by merging conflicts as in
[Rival waves](RIVAL_WAVES.md).

Two necessary conditions follow here.

* For **any** mixture of product distributions representing p,
  the expected sum of the conditional letter uncertainties
  $1-\max_j p_i(j\mid\text{mixture component})$ is $O(D_n)$.
  This includes message-dependent choices of which sites vary.
* If on m sites every occupied line has two **nonadjacent** letters
  of probability at least a fixed h, then $D_n\ge c_h m$ for some
  $c_h>0$. No conditional independence is needed here. The same
  conclusion holds for maximum atom uniformly below 1/2, since
  the three largest letters then have probabilities bounded below.

The first result pays for randomness that remains independent after
fixing a hidden state. The second uses the whole law directly.
Neither assumes that different lines can be sampled
independently. The argument of Line cones tested one matrix on
letters. Instead lift the comparison to labels for **distributions**,
then use spectral smoothing when a joint product representation is
unavailable.

## The label inequality

Use the seven point masses and the 21 uniform pairs as column
vectors $v_a$. Let V have these columns. Put $K=V^t M V$.
There is a fixed $\epsilon>0$ such that, with $d_a=1$ for points
and $1+\epsilon$ for pairs, there is a matrix H satisfying
$$
 0\le H\le K\quad\text{entrywise},\qquad H\succeq dd^t/T .
$$
This does not contradict the obstruction in Line cones. The matrix
can depend on which pair was used, even for the same realized letter.

It suffices for every PSD matrix X to prove
$$
 \langle K,X_+\rangle\ge d^tXd/T,
$$
where the positive part is entrywise. Indeed the left side maximizes
the linear functional X on the compact symmetric matrix box $[0,K]$.
If the box misses $dd^t/T+$ the PSD cone, a strictly separating
functional bounded below on that translate must be PSD.

Write $X_{ab}=\langle\xi_a,\xi_b\rangle$, and
$g_i=\sum_a v_a(i)\xi_a$. Let
$D=\langle K,X_+\rangle-\mathbf1^tX\mathbf1/T$. For $L=V^t P V$,
$$
 D=\langle K-L,X_+\rangle+\langle L,X_-\rangle+
 \langle P-J/T,\operatorname{Gram}(g)\rangle ,
$$
with entrywise negative magnitude $X_-$. All terms are nonnegative.
The last controls the sum of squared norms of the Fourier components
of g on modes $\pm1,\pm2$, since the eigenvalues there are positive.
Thus each $g_i$ is within $O(\sqrt D)$ of a vector-valued combination
of 1, cosine and sine at frequency three. All constants are uniform,
since the label system is fixed.

Fix a pair label a. For each neighbor i of either letter, whenever
$v_b(i)>0$ both $(K-L)_{ab}$ and $L_{ab}$ are strictly positive.
Thus $|X_{ab}|=O(D)$ for those b, and
$\langle\xi_a,g_i\rangle=O(D)$ at these i. There are at least three
distinct neighbors. Values on any three determine a constant plus
the third harmonic by an invertible real system (three distinct
circle points are noncollinear). Consequently on **all** i,
$$
 |\langle\xi_a,g_i\rangle|=O(D+\|\xi_a\|\sqrt D).
$$
On a letter in the pair this same inner product is at least
$\|\xi_a\|^2/2-O(D)$, since negative entries on intersecting
supports are charged by L. The quadratic inequality yields
$\|\xi_a\|^2=O(D)$, so $(X\mathbf1)_a=O(D)$ by summing over i.
For the pair indicator vector b, both $|b^tX\mathbf1|$ and
$b^tXb$ are therefore $O(D)$. Expanding $d=\mathbf1+\epsilon b$
and taking a sufficiently small fixed epsilon proves the claim.
Grouping all occurrences of the same pair **before** bounding its
norm avoids a loss exponential in the number of exterior words.

## A moving set of independent choices

For one distribution v write $q(v)=\min(1,2(1-\max v))$.
It is a mixture with total weight q on uniform pairs and the rest on
points. If its largest atom exceeds 1/2, pair every other atom with
that one. Otherwise the capped simplex has only uniform pair vertices
(two coordinates strictly between the bounds allow a perturbation).

Suppose $p=\mathbb E_Z\bigotimes_i v_{Z,i}$ for any latent variable Z.
Refine each factor into labels independently given Z, and write π for
the law of the resulting label word. If N counts its pair labels,
$$
 E=\pi^t K^{\otimes n}\pi\ge\pi^t H^{\otimes n}\pi
 \ge T^{-n}(\mathbb E_\pi (1+\epsilon)^N)^2.
$$
The first comparison uses entrywise nonnegativity and the second PSD
tensor order. Hence $D_n\ge2\log(1+\epsilon)\sum_i\mathbb E q(v_{Z,i})$.
In particular near theta $H(X|Z)=o(n)$ by concavity of binary entropy
and the bound $H(v)\le h_2(1-\max v)+(1-\max v)\log6$.

For a uniform separated code decomposed into disjoint product sets,
this bounds even the exponential moment of the number of nonsingleton
sites of its cells. The partition may change sites from cell to cell.
For a general factor graph on letters with bounded interaction degree,
a positive density of thick sites forces loss: choose a linear-size
independent subset in the interaction graph and condition on its
complement. Every factor then touches at most one remaining site,
so these sites are conditionally independent. In particular this
settles the five-wave question for bounded interaction degree, with
arbitrary phase choices subject to the line condition. Bounded
incidence alone allows long factors and need not bound interaction degree.

## Smoothing without a joint label law

Take m sites at which every line v has maximum atom at most $1-h$
for fixed $0<h\le1/2$. A line conditions on *all* other letters.
At these sites put
$$
 W=(1-\delta)P+\delta J/T,\qquad U=(1-\delta)M+\delta J/T,
 \qquad 0<\delta<1/2.
$$
Use P elsewhere in both products. Write F and G for the corresponding
quadratic forms of p with W and U respectively. Then $T^{-n}\le F\le E$
by the constant mode, PSD order and entrywise comparison.

At one selected site i use W's product on the exterior (including
P at unselected sites). Let R be that exterior matrix. For exterior
words x set $B_{xa}$ equal to the exterior marginal times the label
weight of a on its line. Set $X=B^t R B$ divided by the sum of its
entries, which is positive. Then X is PSD and entrywise nonnegative.
No common decomposition is needed across sites. Write
$$
 b_i=\langle V^tPV,X\rangle-1/T,\quad
 a_i=\langle V^t A V,X\rangle,\quad
 w_i=1/T+(1-\delta)b_i.
$$
Here $b_i,a_i\ge0$ and $1/T\le w_i\le1$.
The label inequality gives
$$
 b_i+(1-u)a_i\ge\gamma:=((1+2h\epsilon)^2-1)/T>0
$$
because the exterior weights are nonnegative and each line's mean
d is at least $1+2h\epsilon$.

Two estimates keep these separate comparisons on a common scale.
In Fourier coordinates F is a polynomial in $1-\delta$ with nonnegative
coefficients: only the nonconstant positive modes of P are rescaled.
Convexity of its log in $\log(1-\delta)$ gives
$$
 \sum_i(1-\delta)b_i/w_i\le D_n/[-\log(1-\delta)].
$$
Indeed the left side is the log derivative and the value at zero
smoothing is at most E. Next use the probability on word pairs
proportional to the W integrand defining F. Jensen bounds
$\log(G/F)$ below by the sum of the expected log ratios of U and W
entries. Use $\log(U/W)\ge(U-W)/U\ge U-W$. On adjacent letters
the W weight is at least $(1-\delta)u$ and $w_i\le1$. Thus
$$
 \log(G/F)\ge (1-\delta)^2 u(1-u)\sum_i a_i.
$$

Combining gives
$$
 \gamma m\le 2D_n/\delta+(4/u)\log(G/F). \tag{1}
$$
If all pairs of lines on each selected site satisfy $v^t M w\ge\kappa$
for a fixed positive constant, then
$G\le E\exp(m\delta/(T\kappa))$ by replacing one matrix at a time,
holding both exteriors fixed as in Line cones. Choose fixed δ
small enough that $4\delta/(uT\kappa)<\gamma/2$.
Equation (1) proves the claimed linear loss. Two nonadjacent letters
of mass h on each line suffice with $\kappa=h^2$: if the two pairs
were cross separated their union would be an independent four-set.
For maximum atom $a<1/2$, the third largest atom is at least
$(1-2a)/5$. For the pentagon any two two-sets have confusable
cross letters, since a closed neighborhood of a two-set has size
at least four. The label proof uses the top pentagon harmonic
instead of three, so the full thickness conclusion holds there.
The optimal pentagon diagonal and its keyed variants do not violate
it. No statement on W32.3 or G27 is assumed.

## What a counterexample would require

For $D_n=o(n)$ and $m\ge\eta n$ with fixed positive η, take
$\delta=\sqrt{(1+D_n)/n}$ in (1). Then $G/E\ge\exp(\Omega(n))$.
Expand the selected U entries as a random subset of erasures,
using $J/T$ at erased sites. Unselected P entries can be increased
to M. Each term with k erasures is bounded above by $T^{-k}$
times the hard energy of the marginal on the surviving sites.
For $k\ge n/\sqrt{\log(1/\delta)}$ the total contribution is at
most $2^n\delta^{n/\sqrt{\log(1/\delta)}}$, negligible even
compared to $T^{-n}$. Therefore deleting **o(n)** selected coordinates
must raise the hard energy exponentially. This applies within
every fixed positive fraction of the thick sites. Even a single
fixed pair of tags can hide many conflicts, so the jump alone is
not a contradiction.

A second diagnostic uses surprise. For any fixed $s>0$ let L contain
words with mass at most $e^{-n(\log T+s)}$. Restrict p to L without
renormalizing. Its P energy is at least $p(L)^2T^{-n}$. Pairs at
distance above tn contribute at most $u^{tn}E$. The remaining
contribution is at most
$e^{-n(\log T+s)}\sum_{j\le tn}\binom nj2^j$.
Choose small fixed t so the sum has log rate below s.
Hence $p(L)$ is exponentially small if $D_n=o(n)$. The entropy
chain rule gives $H(X)\le n\log T+o(n)$. For $Y=X+$ independent
fair binary noise, $H(X|Y)\le H(X)+\log E$: conditional on Y the
expected prior mass of its compatible list is at most E, so the
mutual information is at least $-\log E$ by support and Jensen.
In particular $H(X|Y)=o(n)$. It dominates
$\sum_i H(X_i|X_{-i},Y_i)$ by conditioning. Two adjacent letters
of probability at least h give at least $h\log2$ in that line's
conditional entropy by their shared output. Such lines are rare
under the ordinary marginal averaged over sites. The smoothing
argument needs control under a different, pair-weighted law.

For a check against overextension, the uniform law on
$\sum x_i\in\{0,1\}\pmod7$ has two equiprobable letters on every
line. No product component of a positive mixture can vary two
sites, since their two two-sets have sumset size at least three.
This example does not approach theta: increments in $\{0,\pm1\}^n$
of sum zero alone give $E\ge(3^n+o(3^n))/(14\cdot7^{n-1})$
by character orthogonality. It refutes the proposed automatic lift.
The remaining task is to relate the rare adjacent choices to the
erasure jump, or construct a law realizing both at near-zero deficit.
