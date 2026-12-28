# Retain the mixed pairs and measure the resulting overlaps

**Status.** Open test for a sufficient condition. No change in the capacity bounds. This avoids the loss of deleting all mixed contacts proved in [the avoidance theorem](AVOIDANCE.md). It tracks sets of occupied cells after each expansion. The nonlinear full-line event depends on the evolving union and escapes B01’s fixed nonnegative volume test. The [Stage 26 entropy counterexample](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_pointed_flow/ENTROPY_AND_PRIVATE_PAIRS.md) rules out adding initial one-axis entropy gains. Here the measured set changes at each step. B51 does not provide these simultaneous sets.

## A precise test

For a code $C$ in $\mathbb Z_q^n$ with $q=7$ or $5$, let $U_\varnothing=C+\{0,1\}^n$. This is a disjoint packing, of size $2^n|C|$. For each selected coordinate, replace its offsets $\{0,1\}$ by $\{0,1,2\}$. Write $U_S$ for the resulting union, counting distinct points only. Thus $U_{S\cup\{i\}}=U_S\cup(U_S+e_i)$ when $i\notin S$.

Let $f(S,i)$ be the fraction of **occupied points** of $U_S$ lying on full cyclic lines along $i$. Each nonempty proper line has at most $q-1$ points and adds at least one. Along any permutation, with $S$ the preceding coordinates and $\bar f$ the mean over its $n$ steps,
$$\log\frac{q^n}{2^n|C|}\ \ge\ \sum_{(S,i)}\log\frac{|U_{S\cup\{i\}}|}{|U_S|}\ \ge\ \sum_{(S,i)}\log\left(1+\frac{1-f(S,i)}{q-1}\right)\ \ge\ n(1-\bar f)\log\frac q{q-1}.$$
The last inequality uses the chord of a concave function. At $q=7$, a uniform upper bound on the minimum $\bar f$ over orders strictly below
$$b=1-\log(7/(2\vartheta(C_7)))/\log(7/6)=0.65292997\ldots$$
for optimizers in all sufficiently large dimensions would prove strictness. The line estimate is only sufficient. Using exact total growth alone would restate the problem on maximal codes, whose full ternary union covers the ambient space.

**Falsifiable stronger probe.** Does the same uniform margin hold for all codes? A single finite example with minimum $\bar f\ge b$ disproves this extension in arbitrarily large dimensions. For a product, a step operates on one factor, and the other factor cancels from its mass fraction. Any global order induces local orders and any two local orders can be interleaved. Thus the minimum mean is exactly the dimension-weighted mean of the two minima. A finite counterexample need not refute the optimizer version.

## Checks

Run `python3 -B -W error checks/lines.py`. The recurrence stores the smallest cumulative cost to reach each subset, since the set reached is independent of the order. The bitset implementation verifies disjoint initial volume and equality of the sets reached from different parents. Exact fractions are printed before decimal conversion. Minima on the specific archived witnesses are shown below.

| Dimension | Size | Minimum mean, rounded |
|---|---:|---:|
| 2 | 10 | 0.372340 |
| 3 | 33 | 0.483536 |
| 4 | 108 | 0.530467 |
| 5 | 367 | 0.607842 |
| 7 | 3,686 | 0.556931 |
| 8 | 12,143 | 0.571615 |

At $q=5$ both the diagonal square and nonlinear keyed fourth power give exactly the pentagon threshold $1/2$. A strict universal odd-cycle margin fails. A separate set-based enumeration of all orders reproduced the minima through dimension five. The heptagon values only test the indicated sets. No trend, extremality of these scores, random comparison or universal graph invariant is claimed. The W32.3 and Haemers tests have the same limited scope as in [the avoidance proof](AVOIDANCE.md#controls-and-scope).
