# Exact exchange by a signed four-word correction

[Row dilation](ROW_DILATION.md) could only approximate swaps in its
tensor construction. Here we achieve exact swaps for the earlier
[cycle repair](CYCLE_EXTENSION.md) triples. This changes the lower
moments relative to Clipping. Unlike direct product corrections in
bucket 152 we impose support by extension in a single cut norm,
then restore the marginals independently.

Keep the cycle notation, use uniform measures throughout and take
$k=\lfloor q\exp(-n^{2/3})\rfloor$. Use the normalized cycle densities
$D_j$. There is a PSD Gram of $1,X_x,X_x X_y$ with all prescribed
entries through triples, all confusability zeros, all size equations
and $t_{xy}=t_{yx}$ exactly. We allow different real entries on the
three pairings of four distinct separated words. This does not give
a Boolean moment functional on all fourth monomials.

## Star covariance

In cut $12|34$ put
$$
 K(1,2;z)=H_{12}G_{1z}G_{2z},\qquad
 F=E_z G_{1z}G_{2z}G_{3z}G_{4z}.
$$
We construct W supported on separated quadruples, invariant within
each pair and under exchanging pairs, with every one-word average
zero and
$$
 \|W-KK^*\|_{12|34}\le\operatorname{poly}(n)q^{-3}. \tag{1}
$$

Extend F from the four forbidden cross faces. For face 13 take the
one-site F times $b(x_1-x_3)$, where
$b=(1,1,-.76,.30,.30,-.76,1)$. The [integer checker](../checks/cycle_extension.py)
certifies unnormalized norm at most $1.330049<49/T^3$. Relabel within
the cut for the other faces. As in Cycle extension use symmetric
tensor multiplication and the formal series U of powers of one-site
F. Take D the product of the four linear denominators for these
extensions. On each face DU truncates at degree four since one
factor cancels. Truncate DU globally there and divide back by D.
Its degree n term Z equals F on every forbidden cross face and has
operator norm at most $\operatorname{poly}(n)q^{-3}$ by
submultiplicativity. Thus $A=H_{12}H_{34}(F-Z)$ has the support
and differs from $KK^*$ by at most four times this cost.

Averaging one endpoint in K gives $G(x-z)(1/q-(G*G)(x-z))$.
Its operator norm is at most $q^{-2}+.105^n$ by the absolute mean
bound on $g(g*g)$. Also $\|K\|\le 2(.223)^n$ since without H the
squared norm is bounded by the mean of $(G*G)^2$. Both constants
are certified, with $.223\cdot .105<T^{-3}$. All one-word averages
of A therefore cost $\operatorname{poly}(n)q^{-3}$ in the same cut.

## Marginal restoration

For supported A let $E_i$ average and replicate word i and put
$\epsilon=\max_i\|E_i A\|$. The lift $B=(I-\prod_i(I-E_i))A$ has
the same one-word averages and norm at most $15\epsilon$. Masking B
to separated tuples changes it by $O(\sqrt p\,\epsilon)$ with
$p=(3/7)^n$.

Expand in nonempty omitted subsets S and then by inclusion and
exclusion over forbidden events (including equality). Each $E_S A$
has norm at most $\epsilon$ even as an operator on retained variables.
Retained words are already separated. For any nonempty intersection
of events fix the omitted variables. All masks on retained words
are separate left and right multipliers bounded by one. Test
against unit left and right functions.

* For a cross event linking an omitted word to a retained word,
  keep its mask on the retained test function. Integrate the product
  of sliced test norms by Cauchy–Schwarz over omitted words. The
  squared masked norm averages to p because the opposite omitted
  word is independent of that function.
* For a cross event linking two omitted words, drop all other masks
  after taking sliced norms. The scalar indicator on opposite
  variables has operator norm p by constant row and column sums.
* Otherwise integrate the omitted variables into each test first.
  On a side with an event its probability given retained variables
  is at most p, gaining $\sqrt p$ by Cauchy–Schwarz.

Subtract the masked B from A. The new maximum marginal norm is
$O(\sqrt p\,\epsilon)$. Iterate to obtain zero marginals at a
total cost $O(\epsilon)$ for large n. Average within cut symmetries
to finish (1).

## All mixed squares simultaneously

Replace $D_4$ in this cut by $D_4+100 k W$ only on four distinct
words. Equation (1) preserves support and the size equations. The
pair index is unordered, so swaps are exact. To test PSD use
$P_f=\sum_{x\ne y} f(x,y)X_x X_y$ for symmetric f on separated
pairs centered in each H row. Additive pair functions reduce to
linear sums by size. These span the orthogonal complement of the
centered space in the H measure, so this suffices together with
constants and mean-zero $S_t=\sum_x t(x)X_x$.

Write m for the original cycle normalizer, tending to one. For
unit f and t in uniform norms the original forms obey
$$
 E S_t^2=k(1+o(1)),\quad E P_f=o(k),\quad
 E P_f^2\gtrsim k^2,\quad
 E P_f S_t=(k)_3\langle K^* f,t\rangle/m+o(k^{3/2}).
$$
Here E denotes Gram evaluation. For the linear estimate each
nonempty retained graph costs at most $1/q$ by fixing all but
the endpoints of one edge and applying convolution (if both tests
are on fixed vertices integrate their absolute product afterwards).
The cycle replacement costs $e^{O(\log^2 n)}q^{-2}$. For the pair
mean, graphs confined to 12 sum to H and cancel. For any other
retained graph choose an incident integrated vertex. Degree one
integrates to $1/q$. For higher degree with two fixed neighbors
and no other neighbor the result is $G*G$ of their difference,
of norm at most $.223^n$. With an edge between integrated vertices
use convolution on that edge for fixed 12. Thus the pair mean is
$O(k^2/q)$ up to the smaller replacement error. The original pair
square estimate is [Cycle extension](CYCLE_EXTENSION.md#all-centered-pair-squares).

For the mixed estimate, repeats cost $O(k^2/q)$ by H centering.
Use the uniform row norm
$\sup_x\|D_2(x,\cdot)-H(x,\cdot)/m\|_2=O(1/q)$ by translation
invariance and the preceding graph bounds. Apply Cauchy–Schwarz
in the second variable, then in the first against t.
For distinct terms label the single 3 and integrate 4. When 4 is
isolated the triangle sum leaves exactly K by H centering and
mean-zero t. Isolated 3 contributes zero, as does a component
consisting of edge 34 alone. For every other retained graph the
checker integrates 4 at one site and certifies the $12|3$ matrix
norm below $T^{-3/2}$ in uniform measure (raw matrix norm divided by $\sqrt{343}$ since the input average divides by 49). It checks the integer
Gram after rounding, allowing $50\cdot10^{-6}$ unnormalized error
by the same cubic bracket as Cycle extension (at most four factors
of absolute value at most two, derivatives bounded by ten). The
cycle replacement costs $e^{O(\log^2 n)}q^{-2}$ by testing against
$t(3)$ replicated over 4. This proves the mixed estimate.

The added term contributes
$100k(k)_4\|K^* f\|^2+o(k^2)$ uniformly by (1). It dominates the
squared mixed functional divided by the linear lower bound, with
room to spare, by $(a+b)^2\le 2a^2+2b^2$. The constant costs
$o(k^2)$ independently since $E S_t=0$. Completing squares proves
PSD, including all repeated indices. There is no uniform upper
estimate of order $k^2$ here, as required by [Pinned square](PINNED_SQUARE.md).

## A forced sign for this construction

Set $a=2e_1$, $b=2e_1+2e_2$. Test W on ordered pairs of
displacements a and b by averaging over independent starts x,y.
The change from $KK^*$ costs at most
$\operatorname{poly}(n)N/q^3$ since the test densities have norm
$\sqrt N$ each. The main average is exactly
$$
 H(a)H(b)\,h(2)^3\,\eta^{2n-3},\qquad h=g*g.
$$
Indeed averaging K in the start gives $H(a)\prod_i h(a_i)$
independent of z, and likewise for b. The checker gives $h(2)<-.032$,
$7/T^3<\eta^2$ and $T\eta^2>1$. Thus after multiplication by
$100k$ this average tends to minus infinity. The original density
is bounded, so some allowed four-word entry is negative. This
applies to **any** repair with error (1), regardless of how the
support and marginals were restored. A positive completion would
need additional covariance outside that error scale. This is
specific to the chosen triple and covariance, not a rate bound.
The pentagon comparison in Pinned square has $T\eta^2<1$.

## Making all small linear projections positive

We can repair this failure **simultaneously** for all displacements
and all linear projections of the difference between the starts of
the two pairs onto at most $n/250$ coordinates over the field of
seven elements. More precisely fix separated displacements a,b and
write the ordered quadruple as $(x,x+a,y,y+b)$. Average the new
density over uniform x,y conditioned on any nonempty affine fiber
of such a projection of $y-x$. The average is positive uniformly
for large n. This includes the preceding sign test.

Use $\tau=.546,\ \lambda=1.02$. For a single digit j let $r_j$
be the maximum absolute normalized Fourier coefficient of
$g(v)g(v-j)$ in v, including the constant. Set
$$
 b_j'=r_j^5/\tau^4,\qquad
 B(a)=\prod_i b'_{a_i},\qquad
 \mu=E_a H(a)B(a)/E_a H(a).
$$
The checker gives $\max b'<.77$, mean below .165 and mean square
below .087. The even pair function
$U(x,y)=H(x-y)(B(x-y)-\mu)$ has zero row sums.

Add to W a kernel V supported on separated quadruples with all
one-word averages zero and
$$
 \|V-\lambda^n U\otimes U\|_{12|34}
 \le \operatorname{poly}(n)q^{-3}.
$$
Indeed expand the centered product before multiplying by H on
both sides. Each term, up to bounded scalars, uses products of
one-site functions l and r chosen from $b'$ and the constant .165,
since $\mu=O(.165^n)$. On the 13 face extend the one-site term by
$\lambda l(x_1-x_2)g(x_1-x_3)r(x_3-x_4)$.
Its cut norm is at most $\lambda\|l\|_2\|r\|_2/T<T^{-3}$ by first
integrating 4, convolving, then taking the norm in 2. The same
formal extension on four faces and marginal restoration apply
since the target already has zero averages. Symmetrize as above.
The new main term is PSD so the previous proof still holds.

To check the affine averages, represent the condition by the finite
character sum for its normalized indicator. There are at most
$7^{n/250}<1.008^n$ terms of unit modulus coefficients. For each
character the errors in the two approximations cost at most
$\operatorname{poly}(n)N/q^3$ as before, since phases have modulus
one. Even multiplied by $100k$ their sum tends to zero. Centering
B changes the density by $O(k\lambda^n(.165\cdot .77)^n)=o(1)$
uniformly. Factor out $H(a)H(b)$ from both main terms.
Here F is only the star defined above, separate from the original
cycle density. For $P_a(v)=G(v)G(v+a)$ it is
$E_v P_a(v)P_b(v+y-x)$. Its Fourier coefficients are products of
one coefficient of each P up to conjugation, and each P factors
over sites. Thus each Fourier coefficient of F has magnitude
at most $R=\prod_i r_{a_i}r_{b_i}$ by convolution. If
$R\le\tau^{2n}$ the whole possible loss is
$O(k\,1.008^n\tau^{2n})=o(1)$. Otherwise
$B(a)B(b)=R^5/\tau^{8n}\ge R$, so the added constant
$\lambda^n B(a)B(b)$ dominates the entire character sum.
Finally the original cycle density has an absolute positive lower
bound on separated tuples. The conditional forbidden fraction is
at most $4\cdot1.008^n(3/7)^n=o(1)$ by the four cross pairs.
This proves the assertion, with all parameters checked rationally.

This result leaves pointwise signs and equality across the three
cuts open. It concerns linear observations of the starts for fixed
displacements, not arbitrary joint observations of all four words.

## A quarter of the coordinates defeats small-rank supplements

The repaired law still has negative entries. More generally replace
W by a correction of the form
$$
 KK^*+V+E,\quad V\succeq0,\quad
 \|V\|\le e^{o(n)}q^{-2},\quad \|E\|\le e^{o(n)}q^{-3}.
$$
V can depend on starts. Nonnegativity even after averaging on the
following fibers requires $\operatorname{rank} V\ge 1.16^n e^{-o(n)}$.
The envelope main term has rank one and meets the norm hypothesis
by $1.02\cdot .087<T^{-2}$ and the mean bound, with its support
correction included in E.

Reserve two coordinates. Let $l=\lfloor(n-2)/4\rfloor$. Choose any
l of the others and a sign on each. On those l sites give both
displacements that sign (digit 1 or minus 1) and impose $x_i=y_i$.
Give a,b the two reserved patterns $(2,0),(2,2)$ respectively and
set all other digits to zero. These are separated displacements.
Write $m_0=(.431\cdot .582^6)^{1/4}$. The average of $KK^*$ on
this fiber is negative with magnitude at least a constant times
$m_0^n$. Each fixed site contributes $E_j g(j)^2g(j-1)^2>.431$,
each free zero site contributes $\eta^2$, and the reserved sites
give the earlier negative sign. The error costs at most
$e^{o(n)}7^l N/q^3=o(m_0^n)$ by character expansion. Since
$T m_0>1$, the bounded original density cannot compensate.

At every pair of starts the V entry is at most the average of
its two diagonal entries by PSD. Both starts are individually
uniform on this fiber. Thus the sum of the mean diagonal entries
at the two displacements must be at least a constant times $m_0^n$.
All displacements across choices are distinct. In uniform pair
measure the operator trace is the average diagonal, so
$$
 \operatorname{tr}V\gtrsim
 \binom{n-2}{l}2^l m_0^n/N
 \ge .106^n e^{-o(n)}
$$
by Stirling and the checked fourth-power inequality. Divide by the
operator bound using $.106 T^2>1.16$. This leaves room for
exponentially many directions, a larger operator or a different
mixed covariance. It does not exclude unrestricted completions.
