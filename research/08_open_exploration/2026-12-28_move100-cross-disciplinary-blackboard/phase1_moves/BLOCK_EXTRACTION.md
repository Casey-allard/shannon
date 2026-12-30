# A separate survival test yields whole classical cosets

[G208](../G208.md#separate-tests-still-force-a-large-commuting-subgroup)
left blocks of possibly exponential dimension. We average the
**test** over approximate symmetries, including those which fail
to commute with each other. In contrast to [Move 98](../../2026-12-27_move98-quotient-fibers/FIBERS.md)
there is no initially prescribed quotient, common kernel or
unique lift. We derive a common period and count all lifts.
The phase calculation is related to the projective representations
used in [Klappenecker and Rötteler](https://arxiv.org/abs/quant-ph/0010082).
We need only elementary monomial matrix estimates.

## Statement

Let $G=\mathbb F_p^n$ for a fixed prime p, $N=p^n$, and B any
symmetric set of confusable differences including zero. Use
ordinary Hilbert–Schmidt norms throughout. In frequency basis
let P be a projection with diagonal $r/N$, rank r growing
exponentially, and $P_h=D_h P D_h^*$ for character modulations.
Suppose the Poincaré gap of $W_{ab}=(N/r)|P_{ab}|^2$ is
at least $r^{-\kappa}$ for a fixed $0\le\kappa<1/2$.
Assume a positive contraction F satisfies
$$
 \operatorname{Tr}F\le r^{1+o(1)},\quad
 b=\operatorname{Tr}PF\ge r^{1-o(1)},\quad
 \sum_h\|[P_h,F]\|^2+\sum_{h\in B}\|P_h F P_h\|^2
 \le r^{1+o(1)}. \tag{1}
$$
In particular $\sum_{h\in B}\|F P_h\|^2\le r^{1+o(1)}$
by splitting into diagonal and off-diagonal blocks. These
hypotheses include the [near-theta test](SURVIVAL.md#a-necessary-slow-component)
under G208 mixing. No restriction on $|B|$ is needed.

There is a classical separated set of size at least $r^{1-o(1)}$
which is a union of complete cosets of a subspace of codimension
$o(n)$ **inside** L defined below. L can be trivial. In particular
the conclusion transfers the block symmetry in addition to
the rate already obtainable by sequential sampling.

## Extract the central shifts

Put $\delta=1/2-\kappa$. As in G208, on displacement u write
$F^{(u)}=c_u U_u+E_u$ where $c_u=\|F^{(u)}\|/\sqrt N$,
and $U_u$ is the unitary shift retaining all entry phases.
Omit zero diagonals. [The magnitude and Parseval estimates](../G208.md#mixing-restores-phase-rigidity)
give
$$
 \sum\|E_u\|^2\le r^{\kappa+o(1)},\qquad
 \sum Nc_u^2\|[P,U_u]\|^2\le r^{1+\kappa+o(1)}.
$$
Indeed modulate F in (1) instead of P, and use flatness to
multiply the squared error by $r/N$ on either side by P.
Keep all shifts with $\|[P,U_u]\|^2\le\sqrt r$.
The omitted diagonals have total squared norm at most
$r^{1-\delta+o(1)}$. Choose a basis of the span H from the
kept shifts. For $u\in H$ write $V(u)$ for the ordered product
of the basis monomials with digits 0 through $p-1$.

Every product of polynomial word length in kept monomials and
inverses has commutator norm squared with P at most
$r^{1/2+o(1)}$ by telescoping. If its displacement is zero,
the diagonal Poincaré identity from G208 places it within
normalized squared distance $r^{-\delta+o(1)}$ of a scalar
unitary. In particular this applies to p-th powers, group
commutators, and ratios of different words of equal displacement.
Use normalized distance $\|X-Y\|/\sqrt N$ for this paragraph.
The scalar for each generator commutator is within
$r^{-\delta/2+o(1)}$ of a p-th root of unity by iterating
conjugation p times. Round to that unique root. With
$\zeta=\exp(2\pi i/p)$ write the resulting phases
$\zeta^{\omega_{ij}}$, taking alternating signs on reversal.
Bilinearly extend the matrix to H. Commuting the two ordered
words generator by generator now gives uniformly
$$
 \|V(v)V(u)V(v)^*-\zeta^{\omega(v,u)}V(u)\|/\sqrt N
 \le r^{-\delta/2+o(1)} .
$$
Only polynomially many errors are added. A kept $U_u$ can
replace $V(u)$ in this conjugation estimate, since the two
agree up to a scalar within the same error.

Let J be the radical of $\omega$ in H and $L=J^\perp\subseteq G$
in the point group. Use the ordered words for a basis of J.
Their pairwise commutators are near identity and their p-th
powers are near scalar. As in [G208](../G208.md#mixing-restores-phase-rigidity)
rephase the generators and use ordered paths from a starting
point in each J coset. Explicitly, the average squared error
of every generator step on those paths, averaged over all
starting points and path endpoints within their cosets, is
$r^{-\delta+o(1)}$ or smaller by reordering and reducing powers.
Choose the starting point minimizing the sum over generators
in each coset. The images of this starting vector under the
paths give a rephased coordinate basis. In it the exact shifts
$S_u$ for $u\in J$ agree with $V(u)$ up to a scalar within
normalized squared error $r^{-\delta+o(1)}$, by telescoping
and the equal-displacement estimate. Empty bases cause no problem.
Flatness and common displacement therefore give
$\|[P,S_u]\|^2\le r^{1-\delta+o(1)}$ uniformly.

## Two different averages

Average P under the exact $S_u$ and round eigenvalues at
one half to obtain a projection Q. As in G208
$\|Q-P\|^2\le r^{1-\delta+o(1)}$. In the rephased point basis
(Fourier transform after rephasing), Q is block diagonal on
cosets of L, the joint eigenspaces of those shifts. Rephasing
commutes with modulation, so $D_h$ translates these blocks by h
with a consistent Fourier sign convention.

Independently set $A=\mathbb E_{v\in H}V(v)F V(v)^*$.
This positive contraction preserves the trace of F. It lies
within squared error $r^{1-\delta+o(1)}$ of the span of $S_u$
for $u\in J$. Indeed averaging is contractive on the omitted
diagonals and the E terms. A kept monomial outside J averages
to zero up to the normalized error above by character orthogonality.
Inside J it averages to a scalar times the exact shift up to
that error. Distinct displacements remain orthogonal, so the
total squared error costs at most $r^{-\delta+o(1)}\sum Nc_u^2$
in addition to the omitted terms. That span is exactly the
block scalars by character inversion. Let R be the orthogonal
projection of A onto it, with block values $a_t$ the block means.
Also $\operatorname{Tr}AQ=b+O(r^{1-\delta/2+o(1)})$ by comparing
$V(v)^*QV(v)$ with P in Hilbert–Schmidt norm and using
$\|F\|^2\le\operatorname{Tr}F$. The same estimate holds for R.

## Pay the approximation error once per source

Put $m=|L|$, let $I_t$ be the projector onto block t in $G/L$,
and $q_t=\operatorname{Tr}QI_t$. Define
$$
 e_t=\|(A-R)I_t\|^2,\qquad
 f_t=\mathbb E_v\|(V(v)^*Q-PV(v)^*)I_t\|^2 .
$$
Both sums over t are bounded by $r^{1-\delta+o(1)}$.
Let $\rho=b/(16(\operatorname{Tr}F+\operatorname{Tr}Q))=r^{-o(1)}$.
Keep blocks satisfying
$$
 a_t\ge\rho,\qquad q_t\ge m\rho,\qquad
 e_t,f_t\le m\rho^3/16 .
$$
In $\sum_t a_t q_t$, low means and low ranks together lose at
most $b/16$. Bad errors lose at most
$16\rho^{-3}\sum_t(e_t+f_t)=o(b)$ since each term is at most m.
Thus the kept set Y has $m|Y|\ge b/2$ for large n.

For any $h\in B$ write $Q_h=D_h Q D_h^*$.
Whenever $t,t+h\in Y$,
$$
 \|A Q_h I_{t+h}\|
 \ge a_{t+h}\sqrt{q_t}-\sqrt{e_{t+h}}
 \ge 3\sqrt{m\rho^3}/4 .
$$
The rank of the translated block is exactly $q_t$.
Replace $A Q_h I_{t+h}$ by
$\mathbb E_v V(v) F P_h V(v)^* I_{t+h}$.
For $V=V(v)$ and $V^*D_h=cD_hV^*$ with $|c|=1$,
$$
 (V^*Q_h-P_h V^*)I_{t+h}
 =cD_h(V^*Q-P V^*)I_tD_h^*.
$$
Thus the error norm is at most $\sqrt{f_t}$ by contraction
by F and Jensen. This error
depends on the source, uniformly over all shifts. Consequently
$$
 \frac{m\rho^3}{4}\,|\{t\in Y:t+h\in Y\}|
 \le \sum_t\mathbb E_v\|V(v) F P_h V(v)^* I_{t+h}\|^2
 =\|F P_h\|^2 .
$$
Summing over B gives at most $r^{1+o(1)}$ ordered closed
conflicts in the union of the kept blocks, counting m points
per source and shift. A global approximation multiplied by
$|B|$ would not justify this step.

## Keep whole cosets

Each internal shift in $B\cap L$ counts $m|Y|$ times, so
$|B\cap L|\le r^{o(1)}$. Some linear map on L into
$\mathbb F_p^d$ with $d=\lceil\log_p |B\cap L|\rceil$
kills no nonzero such shift, by the union bound for a random
map. Take its kernel $L'$.
On Y join distinct quotient vertices whose difference belongs
to the image of B. Each ordered edge accounts for at least m
conflicts above. Thus the average degree is $r^{o(1)}$ or less.
Keeping vertices earliest in their closed neighborhoods in
random order gives an independent subset of size at least
$|Y|r^{-o(1)}$ by Cauchy–Schwarz. In each surviving block take
one full coset of $L'$. Internal and external differences are
both safe. This proves the claim.

## Converse and interpretation

Given a classical code S of exponential size r with period L,
use its point indicator projection for F and a random half
thinning for P as in [G208](../G208.md#rate-transfer-and-converse).
For some thinning the gap is at least one third, rank is comparable
to r, and (1) holds since the only contributing shift is zero.
Every nonzero shifted diagonal of F is a scalar times a pure
shift that commutes with P. Their displacements span exactly
the annihilator of the full period group by Fourier inversion.
The form is zero, and the construction recovers that full period
group if L was maximal. Hence the dimension of the period here
is a genuine classical parameter. Exponentially large blocks in
this regime require classical codes with linear-dimensional
periods at the same rate, and conversely. A trivial period still
permits the original unrestricted problem.

On the pentagon the product of the lines $(x,2x)$ has a period
of dimension n/2 at theta rate. On any nonlinear pentagon code
the same thinning converse works regardless of the period.
The argument uses no spectral point, universal tracial equality
or assertion about graphs outside this group setting.

## Exact rate test for a prescribed block family

Fix $L=L_n$ before constructing the test, with $m=|L|$.
Let $X_L$ be the simple Cayley graph on $G/L$ whose closed
differences are the image of B. At any exponential target
$R>1$, the following are equivalent along the given lengths.

* There are tests as in (1) with the stated mixing condition,
  $r\ge R^{n-o(n)}$, and the radical construction above
  yields exactly L.
* $|B\cap L|=e^{o(n)}$ and $m\alpha(X_L)\ge R^{n-o(n)}$.

The forward implication follows **before** passing to $L'$.
For the reverse take a maximum quotient code and make its
translation stabilizer trivial at loss at most a factor two.
For a singleton do nothing. For a nontrivial stabilizer
delete one point. The original size is divisible by p and
the new size is not, so it has no nonzero period. Let S be
the union of the corresponding full cosets. Its full period
is L. Again take F its indicator and P the mixing thinning.
The commutators vanish. Now the closed term equals exactly
$r|B\cap L|$, since only internal shifts contribute. This
proves the reverse implication even for blocks containing
some confusable pairs. In particular the zero-period case
still asks for the entire original packing.

The rate test descends to **every** $K\le L$. In the full union
S from a quotient code, each K coset conflicts with at most
$|B\cap L|$ K cosets including itself. Thus
$$
 |K|\alpha(X_K)\ge m\alpha(X_L)/|B\cap L|.
$$
This statement survives even if the linear check defining
$L'$ destroys all low-weight generators simultaneously.

## Consequences for the seven-cycle

Take K generated by disjoint three-site lines in L. Internal
counts multiply, so at most $o(n)$ of the chosen lines can
contain a nonzero ternary word. Discard those. For the remaining
lines the quotient is exactly a strong product of the line
quotients and the unoccupied coordinates. Use the [checked
four-orbit table](MELODY.md#the-missed-case-in-the-original-screen).
Each line of type $(1,0,2)$ or $(1,1,3)$ replaces $T^3$ in
the lifted theta bound by at most $7\max(T,5.05)<T^3$.
Consequently at theta rate there can be only $o(n)$ disjoint
such lines. Equivalently a set of $o(n)$ coordinates meets
every offending triple, by taking a maximal disjoint collection.

For prescribed products of the other two types the question is
exact. Write $Q_{22}, Q_{26}$ for the quotients of $(1,1,2)$
and $(1,2,3)$. Fix nonnegative integers a,b,c with
$d=3a+3b+c>0$. Theta rate with L the repeated direct sum of a
first lines, b second lines and c free positions (zero period
on these positions) is equivalent to
$$
 \Theta(Q_{22}^{\boxtimes a}\boxtimes Q_{26}^{\boxtimes b}
           \boxtimes C_7^{\boxtimes c})=T^d/7^{a+b}.
$$
Indeed internal counts are one and the quotient is exactly a
power of the displayed graph. The same equality is **necessary**
if L merely contains those repeated lines, by descent. This
does not assert multiplicativity of Shannon capacity. A strict
deficit for this product would rule out even larger periods
containing the pattern at those proportions, while equality
would solve the original problem by full coset lifting.

## Partial periods that need not contain any local line

Take k disjoint coordinate pairs and a line of slope 2 or 3
up to sign and exchange on each. Write U for their direct sum.
Suppose an actual code is invariant under a subspace of U
of codimension j in U. Unlike the [diamond bound](../../2026-12-27_move98-quotient-fibers/BOUNDARIES.md),
every pair of local quotient labels admits a lift, so the rank
argument below applies to the entire pair alphabet. With
$s=n-2k$ the code size is at most
$$
 7^{k-j}(7/2)^s {7k+6j\choose 6j}. \tag{2}
$$

Write the invariant subspace as the kernel of a surjective
$j\times k$ matrix M in the line parameters. Normalize local
coordinates to $(t_i,x_i+a_i t_i)$ with $a_i=2$ or 3.
A coset is specified by the k labels x, the syndrome $z=Mt$
and the remaining s letters. Choose for every label difference
d a value $u_i(d)$ such that both $u_i(d)$ and $d+a_i u_i(d)$
are ternary, taking $u_i(0)=0$. This exists because
$\{0,\pm1\}-a_i\{0,\pm1\}$ fills the field.

Restrict the remaining s letters to any product of adjacent pairs.
For two distinct occupied cosets there, the vector
$w=z'-z-Mu(x'-x)$ must be nonzero. Otherwise a representative
difference would be confusable on all sites. Thus over
$\mathbb F_7$ the matrix with entries $\prod_l(1-w_l^6)$ is
the identity on these cosets. For a fixed column, the entries
are polynomials of degree at most $6j$ in the $6k$ row indicators
of nonzero labels and the j row syndrome entries. Use one minus
the sum of the six local indicators for zero. There are at
most $7k$ variables since $j\le k$. Counting monomials bounds
the rank by $\binom{7k+6j}{6j}$. Average over the uniform
adjacent pairs and multiply by the coset size to get (2).

For $j=o(n)$ this costs $e^{o(n)}$ above $7^k(7/2)^s$.
Consequently the L extracted above, even before internal
cleaning, must satisfy
$$
 k/n\le \log(3.5/T)/\log(3.5^2/7)+o(1)
       =0.095603\ldots+o(1)
$$
at theta rate whenever $\operatorname{codim}_U(U\cap L)=o(n)$,
since passing to $L'$ adds only $o(n)$ checks.
In particular this applies to disjoint leaf pairs with those
slopes and arbitrary extra entries on a common set of $o(n)$
hubs in L. Cancel the hubs by at most that many equations.
The disjoint-triple test need not see even two such triples.
The $(7/2)^s$ spectator cost prevents this proof from
excluding all positive densities. The pentagon has no such
strict loss since $5=\vartheta(C_5)^2$.
