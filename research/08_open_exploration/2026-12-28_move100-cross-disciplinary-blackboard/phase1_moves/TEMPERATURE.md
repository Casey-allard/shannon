# What can temperature change?

[Interactive one-use experiment](../checks/pressure.html) · [Exchange check](../checks/exchange.py)

Keep the physical channel fixed. Separate the following ensembles.
The first counts configurations of messages. The second varies a
probability law on words. In particular a warm ensemble can include
conflicting states that cannot be sent as zero-error codes.

## Repulsion and pressure

For a subset S of the $N=7^n$ words write k for its size and e for
the number of unordered distinct confusable pairs. With Boltzmann
constant one set $E=Je-\mu k$, $Z=\sum_S\exp(-E/T)$ and use
$T\log Z/N$ as pressure per vertex. Here T denotes temperature,
not the theta value. The derivative with respect to chemical
potential is mean occupancy divided by N. Its next derivative is
the count variance divided by NT. These follow by differentiation
at positive T. For $0<\mu<J$, deleting one end of any conflict
strictly lowers E. Thus **every** ground state is a maximum
packing at every length. This does not supply a fast way to find it.

In the hard exclusion limit use only separated S with weights
$\lambda^k$, $\lambda=\exp(\mu/T)>0$. See the [occupancy method](https://arxiv.org/abs/1508.04675).
Let A be the maximum size, F the log partition function and m the
expected size. The [old dictionary](../../../../docs/notes/review_2026-12-16/PROBLEM_ANATOMY_PHYSICS.md#13-hard-core-thermodynamics-dictionary)
used F/n as if finite. It diverges since every subset of a maximum
packing contributes and $A\ge3^n$. The [S40(a) normalization](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen12/spectrum/gen12_proposal.md)
is correct. For the Gibbs law P,
$$
 A\log(1+\lambda)\le F=H(P)+m\log\lambda
 \le m\log(e\lambda N/m)\le m\log(e(1+\lambda)N).
$$
Use subadditivity on N inclusion bits, concavity of binary entropy,
and $m\ge\Pr(k>0)\ge\lambda/(1+\lambda)$. Thus both F and m
have nth root tending to capacity at fixed activity, since $m\le A$.
The occupied **fraction** instead has root tending to capacity
divided by seven. The equilibrium law averaged over translations
has uniform one-word marginal when sampling uniformly within a
nonempty packing. The within-packing law always has zero mismatches
under the soft conflict test. They cannot be interchanged.

Even finite positive repulsion has the same count exponent.
At fixed $b=J/T>0$, $h=\mu/T$, an induced k-vertex graph with e
edges has independent set size at least $k^2/(k+2e)$ by taking
vertices earlier than all their neighbors in a random order and
applying Cauchy. Thus $2E_P e\ge m^2/A-m$. The entropy upper
bound becomes
$$
 A\log(1+e^h)\le F\le
 m[\log(eN/m)+h+b/2-bm/(2A)].
$$
Here $m\ge e^h/(1+e^h)$ as before. Hence $m/A$ lies between
a constant divided by n and a constant times n. The same root
conclusion follows. This comparison uses no phase or mixing
assumption. It gives no numerical estimate without a bound on m.

## Temperature applied directly to the S1 experiment

Let $W_s=(I+sA(C_7))^{\otimes n}$, $u=1/(2\cos(\pi/7))$,
$\theta=7/(1+2u)$ and $M_s=\min_p p^\top W_s p$.
Instead of following one local branch, average over all ordered
$L=\lceil\theta^n\rceil$-tuples (repeats allowed) with empirical
law q. Under uniform tuples U, for inverse temperature $b>0$ put
$$
 F_s=-\frac1{bnL}\log E_U[(q^\top W_s q)^{-bL}].
$$
For the corresponding reweighted law $P_s$, differentiation gives
$dF_s/d\log s=E_{P_s}r_s(q)$ where r is the mean mismatched
fraction in the normalized weighted pair law. This accounts for
the entire ensemble, including changes of the best support.

Clearly $F_s\ge (\log M_s)/n$. For any minimizer p, Jensen after
changing measure to iid p gives
$$
 F_s\le \frac{\log M_s+\log2}{n}
         +\frac{\log7-H(p)/n}{b}.
$$
Indeed restrict the uniform sum to that support and apply Jensen
to the log of the importance weighted integrand. The expected
empirical energy is $M_s+(1-M_s)/L\le2M_s$ by $M_s\ge\theta^{-n}$.
This is the [G168 sampling loss](../G168.md), now charged explicitly.

At u choose the uniform minimizer, at one a uniform maximum packing
([endpoint argument](../../../../docs/RESEARCH_BOARD.md)). For
$I_b=\int_u^1 E_{P_s}r_s(q)\,ds/s$, $c_n=(\log A)/n$ this yields
$$
 I_b-\frac{\log(7/3)}b-\frac{\log2}n
 \le \log\theta-c_n
 \le I_b+\frac{\log2}n .
$$
The right side uses zero information cost at u. A uniform lower
bound above the displayed temperature penalty by a constant along
an unbounded sequence would prove strictness. A vanishing integral
would prove equality. We have neither estimate. An unaudited
annealing run cannot certify this integral. In particular local
stability against a few changes is inadequate.

## The smallest cooperative move for the soft quadratic energy

On $u<s\le1/\sqrt3$ write $q=p+d$ with total change zero.
For any stationary candidate satisfying the simplex first-order
conditions, $d^\top W_s p\ge0$. An actual improvement needs
$$d^\top W_s d < -2 d^\top W_s p.$$

**At least three words must lose mass**, even if arbitrarily many
receive mass. Drop positive entries outside the closed neighborhoods
of the negative words. Their omitted interactions are nonnegative.
One neighborhood is a product of three-vertex paths. For two that
intersect, the centers are at cyclic distance at most two per axis.
Their union lies in a product of induced paths on at most five
vertices. The matrices $I+sA(P_j)$ there are PSD since the smallest
eigenvalue is $1-2s\cos(\pi/(j+1))$. Tensoring and restricting
preserve PSD. For disjoint neighborhoods cross terms are nonnegative
since neither center meets the other neighborhood. Thus the
quadratic term cannot be negative.

Three suffice for negative curvature. On one line take
$d_j=-\cos(6\pi j/7)$, zero elsewhere. It sums to zero, is
negative at 0, 2, 5, and has eigenvalue $1-2s\cos(\pi/7)<0$
on that line. At the uniform law the linear term vanishes and a
small positive multiple is feasible, so the uniform law is stable
against every two-donor replacement but globally suboptimal.
This is a restricted stability statement. It does not assert
a local minimum in the full simplex. For an unknown minimizer
the required donors can be absent or exterior costs too large.
In particular an independent support need not contain such a triple.
On the pentagon the matrix remains PSD over this interval. No
pentagon gain is predicted. General graph controls need their own
neighborhood spectra. The pressure counting argument works for any
fixed finite graph and does not use theta equality.
