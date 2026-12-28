# Retain the mixed pairs and measure the resulting overlaps

**Status.** The proposed all-code and near-capacity tests are [refuted below](#a-construction-that-defeats-the-proposed-margin). The optimizer-only variant remains open. No change in the capacity bounds. This avoids the loss of deleting all mixed contacts proved in [the avoidance theorem](AVOIDANCE.md). It tracks sets of occupied cells after each expansion. The nonlinear full-line event depends on the evolving union and escapes B01’s fixed nonnegative volume test. The [Stage 26 entropy counterexample](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_pointed_flow/ENTROPY_AND_PRIVATE_PAIRS.md) rules out adding initial one-axis entropy gains. Here the measured set changes at each step. B51 does not provide these simultaneous sets.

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

## A construction that defeats the proposed margin

**Result.** There are sequences approaching the actual capacity with minimum mean full-line fraction at least $3/4-o(1)$. This rules out a uniform margin below $b$ even on capacity-approaching sequences. It leaves an assertion restricted to exact optimizers unresolved. The construction uses [Stage 26 feedback concatenation](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_pointed_flow/ENTROPY_AND_PRIVATE_PAIRS.md#a-feedback-concatenation-separates-unweighted-and-thermally-weighted-contacts) with a separate rotation and simultaneous covering argument. The mechanism is that a small component of a code can dominate the volume of an expanded union without any requirement that most of the words participate. The [separate subcode argument](SUBCODES.md) also handles deleting an exceptional component.

**Bulk code.** Put $N=5m$ and use the [367-word code](../../../external/c7_proof_bundle/certificates/witness_k5_367.json) $B$ as a message alphabet of size $M$. Order the five-coordinate blocks. For every message prefix of length less than $m$, independently choose a uniform translation in $\mathbb Z_7^5$. At each step output the next symbol of $B$ shifted by the translation indexed by the preceding messages. First divergence occurs under a common translation, so any resulting set of $M^m$ words is a code.

Fix a bulk expansion set $S$ of at least $N/4$ axes. Let $s_j$ count selected axes in block $j$. Rotate the blocks cyclically to begin just after a minimum partial sum of $s_j-5/4$ among lengths $0,\ldots,m-1$. The nonnegative total ensures that every rotated prefix of length $l$ has at least $5l/4$ selected axes, including prefixes that wrap. Write
$$p_j=(2/7)^5(3/2)^{s_j},\qquad P_l=\prod_{j\le l} M p_j\ge\rho^l,\qquad \rho=M(2/7)^5(3/2)^{5/4}>1.$$

**Coverage.** For a fixed point $z$ in the bulk let $X$ count messages whose expanded box contains $z$. Its expectation is $P_m$. Pairs of different messages sharing exactly $l$ initial symbols number at most $M^{2m-l}$. Up to divergence they use identical translations, at the divergence they share one translation and the joint hit probability is at most $p_{l+1}$. All later nodes on the two paths are distinct, so the later hit probabilities multiply. After normalization by $P_m^2$ the contribution is at most $1/(p_{l+1}P_l)$. Using $p_j\ge(2/7)^5$ and including the diagonal,
$$\frac{\mathbb E X^2}{(\mathbb E X)^2}\le P_m^{-1}+\sum_{l=0}^{m-1}\frac{1}{p_{l+1}P_l}\le 1+(7/2)^5/(1-1/\rho)=:L.$$
Cauchy–Schwarz gives hit probability at least $1/L$.

**One family for every order.** Take $r=\lceil L(N\log14+1)\rceil$ independent trees for each of the $m$ cyclic rotations, using the rotation as the history order of its trees. For a particular $(S,z)$ the favorable rotation exists in this family and its failure probability is at most $e^{-r/L}$. There are at most $14^N$ pairs $(S,z)$. Thus one deterministic family covers the whole bulk after expanding *any* qualifying $S$. The rotation is chosen within the already fixed family. No code is selected after seeing the order.

**Preserving rate.** Assign distinct headers from $\{0,2,4\}^h$, $h=\lceil\log_3(mr+1)\rceil$, to the trees and one more header to a maximum $N$-code. The union is independent by separation in the header. Its size is between $A_N$ and $A_{N+h}$, hence it approaches capacity. This is an existence proof, with no need to compute that maximum.

In any order, by step $h+\lceil N/4\rceil$ at least $N/4$ bulk axes have expanded. Projection of the union onto the bulk is then surjective, so its volume is at least $7^N$. At most $h\log 7$ total log growth remains. The chord estimate bounds the sum of $1-f$ over subsequent steps by $h\log 7/\log(7/6)$. Earlier steps contribute at most one each. Dividing by $N+h$ gives the claimed lower bound on every order's mean. Finally $b<3/4$ follows from $t<10/3$ and $(21/20)^4>7/6$.

**Scope.** The perfect pentagon controls above are unchanged. For $q=5$, even a diagonal base grows in this argument once the marked fraction exceeds $\log(5/(2\sqrt5))/\log(3/2)$, which is below $1/2$. This is consistent with the distinction between exact and near optimizers. The argument supplies no universal graph functional. Verify the arithmetic and a two-level independent translation example with `python3 -B -W error checks/feedback.py`.
