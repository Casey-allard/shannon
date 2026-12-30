# Mixed fields on a single code and a test for improving products

[Private targets](PRIVATE_RADIUS.md) and [safe centers](SAFE_CENTERS.md)
control one constant weight. [Causal](CAUSAL.md) controls peaks.
[Product observations](PRODUCT_OBSERVATIONS.md) allows varying channels
but averages information over outputs. [Mask tilts](MASK_TILTS.md)
distinguishes individual sets with the same scalar energies.
The assumption dropped here is a common field drift at every level.
A target can follow a unique path for a while and then use the whole
remaining tree. The place where it changes behavior matters.

## Exact cut prices

Fix a maximal separated alphabet B in d sites, of size $M>3^d$.
Take m levels of independent uniform translates of B, one per node,
in fixed block order. First divergence separates the leaves. On each
site use $I+sA(C_7)$ with $s\in\{1/2,1\}$ chosen separately.
For a schedule and a target z sum the resulting product weights over
the leaves to obtain Z. Write $W_i$ for block i's kernel and put
$$
 \mu_i=M\prod_{j\text{ in }i}\frac{1+2s_j}{7}
$$
where the division by seven is **per site**. Equivalently
$\mu_i=M7^{-d}\prod_j(1+2s_j)$ over the block.
Let $a_i$ be the minimum weight over block targets having **exactly
one** contributor in B. Centers qualify. Define
$$
 P_i=\prod_{j=i}^m\mu_j,\qquad
 L_i=\min_{i-1\le k\le m}\left(\prod_{j=i}^k a_j\right)P_{k+1},
 \qquad U_i=\max_{i-1\le k\le m} P_{k+1}.
$$
Empty products are one. There is one tree on which **every** schedule satisfies
$$
 L_1/\mathrm{poly}_B(m)\le\min_z Z\le L_1,\qquad
 U_1\le\max_z Z\le U_1\mathrm{poly}_B(m).
$$
The inner inequalities hold on any such tree. For the first, follow
minimizing private targets through cut k. For the second copy a leaf
prefix, giving sole weight one. In either case average the suffix
target uniformly. Every remaining subtree has mean $P_{k+1}$.

For a fixed schedule and target write $Z_i$ for a fresh subtree
field starting at i. Its expectation is $P_i$. Conditional on the
first block weights, positive children have independent remaining
fields of the same law. In the second moment recursion for $Z_i/P_i$
the diagonal multiplier is
$$
 M^{-1}\prod_{j\text{ in }i}
 \frac{7(1+2s_j^2)}{(1+2s_j)^2}\le (21/8)^d/M<1.
$$
The remaining term is at most $M^2/\mu_i^2\le(7/2)^{2d}$.
Thus second moments are bounded by a fixed H, for example
$1+(7/2)^{2d}/(1-(21/8)^d/M)$. By Cauchy,
$\Pr(Z_i/P_i\le1/2)\le c=1-1/(4H)$.

Now $L_i=\min(P_i,a_iL_{i+1})$. Normalize by $L_i$.
A sole child has coefficient at least one, and any positive child
has coefficient at least $2^{-d}$. The probability b of one child
is constant across schedules and strictly below one by maximality
and mean count $M(3/7)^d>1$. For the supremum G of lower tails
of $Z_i/L_i$ over all suffix problems, including the empty one,
$$
 G(v)\le bG(v)+(1-b)G(2^dv)^2\quad(0<v<1).
$$
Since $L_i\le P_i$, $G(1/2)\le c$. Hence
$G(2^{-dj}/2)\le c^{2^j}$. Choose the least nonnegative j with
$2^j(-\log c)>md\log14+\log 4$. This costs only a polynomial.

For the upper tail expand the pth moment as a sum over ordered paths.
Given the translations exposed by the first $l-1$ paths, group the
next path by longest common prefix length k with any of them.
For $k<m$ there are at most $(l-1)M^{m-k}$ choices. Bound the
prefix and split block weights by one. The remaining translations
are fresh and each fixed continuation has expected weight
$P_{k+2}/M^{m-k-1}$. Repeated paths cost at most $l-1$ in total.
The first path sum has expectation $P_1$. Iteration gives
$\mathbb E Z^p\le[p(m+1)MU_1]^p$. Take integer
$p>md\log14+\log4$ just above this threshold and use Markov at e
times the bracket. The union of both failure events over $14^{md}$
tests has probability below one half.

## A rational test with a fixed menu

Group the n sites in tens. Each group has one freely chosen hard
site ($s=1$), with $s=1/2$ elsewhere. Write W for the rectangular
matrix of all such schedules and targets, K for the full hard kernel,
$R=\Theta(C_7)$ and $D=7/(2(3/2)^{1/10})>3.318>T=\vartheta(C_7)$.
Every column has mean $D^{-n}$ over targets of any schedule.
For any probability vector p define
$$
 f(p)=\min Wp,\qquad E(p)=p^\top Kp,\qquad J(p)=f(p)/E(p).
$$
Then
$$
 \boxed{\sup_{10\mid n,\ p} D J(p)^{1/n}
 =\lim_{10\mid n,\ n\to\infty}D(\max_p J(p))^{1/n}=R.}
$$
This holds also restricting to uniform separated laws. Indeed
$f\le D^{-n}$ and $1/E\le\alpha_n$ by [Move 96](../../2026-12-27_move96-tilted-activity/README.md).
Explicitly, merge two confusable positive masses onto the endpoint
with lower interaction with the rest. Their internal energy stays
fixed. At termination Cauchy gives a separated set of size at least
$1/E\ge D^n J$. Both scores multiply on products, so the limit
exists by supermultiplicativity of the maxima. A maximal code gives
positive score at every length.

For the reverse take safe alphabets with $r=M^{1/d}\to R$ and
private distance $h=o(d)$. Taking ten copies if necessary preserves
the root and relative private distance and aligns the groups.
Every block now has $\mu_i=(r/D)^d<1$ and $a_i\ge2^{-h}$.
Consequently $U_1=1$ and $L_1\ge 2^{-mh}(r/D)^{md}$.
On the tree J is the minimum unnormalized field. Take m to infinity
first, then d. The same trees also have only polynomial peaks for
fixed B. The known seed rate above three suffices to start this
conversion. It supplies no assumption of theta equality.

In fact let S be any nonempty support. Maximize $\min W_S w$ over
$w\ge0$ with $K[S]w\le1$. Its value is bounded by the maximum J
on S by normalizing w and using $w^\top K[S]w\le\sum w$.
For separated S the all-ones vector is optimal. Thus this linear
program also gives R after maximizing over S and taking scaled roots.
Its dual minimizes $\sum y$ over $y\ge0$ and a probability q on
tests with $K[S]y\ge W_S^\top q$. Product primal and dual witnesses
give exact multiplicativity on product supports. Enlarging S adds
constraints as well as variables.

## When can a perturbation improve some power?

Here is a way to choose a change to a law without enumerating powers.
Fix p with $f>0$, put $b=Kp/E$ and let A contain the rows of $W/f$
attaining the minimum at p. A positive one-sided derivative of J
toward some law on **some** tensor power exists exactly when
one of these conditions holds.

1. Some $b_x<1$.
2. No probability q on active rows has $A^\top q\le b$.

Indeed the log derivative on power k toward law v is
$$
 1+\min A^{\otimes k}v-2\langle b^{\otimes k},v\rangle .
$$
All active product rows are precisely products of active rows since
$f>0$. In case 1 concentrate on k repetitions of x with $2b_x^k<1$.
In case 2 finite minimax gives a law w with
$a=\min Aw>c=b^\top w$. Use $v=w^{\otimes k}$ with $a^k>2c^k$.
Otherwise test the minimum against $q^{\otimes k}$ and use $b\ge1$
to get derivative at most zero for **every correlated v**.
A positive derivative gives a finite strict gain by continuity of
the finitely many inactive slacks and the quadratic energy expansion.
Zero derivative leaves higher order gains open. This criterion is
for improving the score. A rate record still needs $D^n J>t^n$
at the resulting physical length and benchmark t, or a separate
rounding argument.

## A coupled construction

Use the [343 alphabet](SAFE_CENTERS.md) with syndrome
$H(x)=(x_1+x_3+x_4+3x_5,x_2+2x_3+4x_4+x_5)$ modulo seven.
Replace two independent zero syndromes by
$$
 H(x)=0,\quad H(y)=-(x_1,x_2).
$$
First divergence gives separation and the size remains $343^2$.
For target minus codeword, sum over ternary errors with the target's
joint syndrome. This counts every contributor exactly once.
[Integer enumeration](../checks/ordered_fields.py) gives minimum J
over the ten hard-site choices and all targets of $187/512$ before
and $189/512$ after coupling. Thus k copies improve J by
$(189/187)^k$ at identical hard energy. This gain is real but bounded
by the unchanged code size. A construction that also reduces energy
at the required scale remains missing.

Both endpoints also pass the no-ascent test on **every power**.
For either linear code let $h_i(z)$ count the scaled weights at
syndrome z for hard position i, and N count unweighted ternary
errors. Take q uniform on minimizing pairs $(i,z)$ then uniform
over the targets of syndrome z. For a column of syndrome y,
$b_y=N(y)\ge1$ since $E=1/343^2$. The normalized averaged row is
$\mathbb E_{(i,z)}h_i(z-y)/\min h$. The checker verifies this is
at most $N(y)$ at all 2401 syndromes, using 112 minimizing pairs
before and two after. Thus a finite change of the second block
improves an objective stationary against even correlated first-order
perturbations of arbitrary powers. This is a reason to build
couplings directly.

The cut calculation needs independent translations and the displayed
moment margin. It assumes no linear structure of B. On a pentagon
the diagonal alphabet has private distance zero, but the numerical
C7 menu and its margin cannot simply be imported. The energy,
dual and derivative arguments apply to other graphs with their own
nonnegative test rows and symmetric closed-conflict kernel. Merging
uses unit diagonal and unit entries on confusable pairs. No theta tightness is inferred on W32.3 or G27.
