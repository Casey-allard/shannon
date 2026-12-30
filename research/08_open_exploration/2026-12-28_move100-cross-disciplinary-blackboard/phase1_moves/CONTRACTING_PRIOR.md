# A necessary family of priors at theta

Use W, t and the deficits of [Posterior returns](LABEL_RETURN.md).
Instead of extracting a label from every flat code, allow nonuniform
weights and a change of support. No Fourier flatness is required.

For $11/12<\alpha<1$ minimize the price
$$
 B(P)=\alpha\Delta_P-d_P
$$
over laws on separated sets of length n. A minimizer exists by
compactness. This maximizes $F(P)=\alpha H(P)-H(WP)$.
Writing $A_n$ for the independence number and U for a uniform optimal
code, [Edge survival](EDGE_SURVIVAL.md#improving-the-transfer-exponent)
gives
$$
 (\alpha-11/12)(nt-\log A_n)\le(\alpha-11/12)\Delta_P
 \le B(P)\le \alpha(nt-\log A_n)-d_U.
$$
For $\alpha=14/15$ this gives
$\Delta_P\le56(nt-\log A_n)-60d_U$.
The same comparison holds for optimization on a prescribed code
using its own size and uniform law.

## Exact conditions

For **every** Q supported on the positive support S of P,
$$
 D(WQ\Vert WP)\le\alpha D(Q\Vert P).                         \tag{1}
$$
Split $P=\epsilon Q+(1-\epsilon)R$ with epsilon sufficiently small.
The difference between F at P and its average on the components is
nonnegative by maximality. It equals alpha times the input mutual
information with the component index minus the corresponding output
mutual information. Divide by epsilon. The R divergences from P and
its output counterpart are $O(\epsilon^2)$ on fixed finite supports,
so the limit gives (1).

For $x\in S$ the first variation within S gives
$$
 D(W_x\Vert WP)-\alpha\log(1/P(x))= I_P(X;Y)-\alpha H(P).     \tag{2}
$$
Indeed the derivative along a mass transfer is the negative difference
of the left sides and their P-average is the right side.
Conversely (2) gives, by expanding entropies,
$F(P)-F(Q)=\alpha D(Q\Vert P)-D(WQ\Vert WP)$ on S.
Thus (1) and (2) characterize optimality **on S**. Both tensorize for
products of the reference laws by the chain rule and additivity
respectively. Correlated competitors on the product support are allowed.

Any x outside S that can be added while preserving separation satisfies
$$
 W_x((\operatorname{supp}WP)^c)\ge\alpha.                   \tag{3}
$$
Indeed for $(1-\epsilon)P+\epsilon\delta_x$ the coefficient of
$\epsilon\log(1/\epsilon)$ in the F increment is alpha minus this
unseen mass, with remainder $O(\epsilon)$. For optimization on a
prescribed code this only tests additions from that code.

Consequently $\Theta=T$ iff along unbounded lengths there are separated
priors with $\Delta_P=o(n)$ satisfying (1)–(3). One can even require
$\alpha_n\downarrow11/12$ from above, choosing the excess to decay
more slowly than $(nt-\log A_n)/n$ along the witnessing sequence.
The converse follows from $H(P)\le\log|S|$. There is no inference
that the uniform law on S satisfies (1). The entropy comparison
uses the seven-cycle channel specifically. The variational arguments
are finite-channel identities, including for keyed and product codes,
and impose no universal graph bound.

## Test for a strict upper bound

At fixed alpha a uniform positive lower bound on $\Delta_P/n$ for
all such priors at large n forces strictness by the first display of
bounds. Condition (3) alone is vacuous for maximal supports. Products
of the 367 seed already satisfy (1) under the uniform law at 11/12.
Thus an argument based only on a failure of mixing must account for
the actual rate. The open question is whether (2) and separation
force a positive entropy loss even with (1) for all reweightings.
