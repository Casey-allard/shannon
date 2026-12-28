# Finite checks for Move 99

[Reproduction commands](../README.md#reproduction) use the Python standard library. The scripts check the recording procedure, quotient constants, directed slides on witnesses, guard compatibility, adaptive histories, [joint assignments](../MASKS.md) and [rational entropy estimates](../SPARSE.md). [Grid checks](grids.py) cover finite ingredients of the selector construction, the pentagon 0-1 test, small binary lists and local kernel rows. The asymptotic proofs are in the [journal](../README.md#evidence).

[Line and mask checks](lines.py) verify the square pattern chains, its best product of lists, the parity construction, physical switches, pentagon controls, the G06 checksum, fair mask contacts and rational comparisons in [COVERS](../COVERS.md) and [TRANSPORT](../TRANSPORT.md).

[Face checks](faces.py) cover the heptagon and pentagon kernels, binary polynomial interpolation, weighted deletion, affine planes, repeated switches and rational comparisons in M99.22–25. M99.26 is an asymptotic argument.

[Observer and clique checks](cliques.py) cover forced faces, the full sign cube, conditional type counts, individual replacements, binary energies and finite expansion in M99.27–30.

[Projection check](observer.py) verifies the G09 construction and exhausts four-axis states to exclude a 26th label in [M99.31](../G09-REVIEW.md).

[Sweep checks](sweeps.py) cover the pentagon construction, G10 collisions, matching recovery, adaptive prefixes, the numerical exponent example and one-axis pure-pair calculations. The stationary and weighted asymptotic proofs are in the [journal](../README.md#evidence).

[Heat and partner checks](heat.py) verify the seven-point supports, mask coefficients, positive flow transfer, eigenvalue range and both partner thresholds with rational bounds. See [PATH](../PATH.md) and [PARTNERS](../PARTNERS.md) for the proofs. The same script bounds the [G11 type example](../G11-REVIEW.md) and the growth factor in [B68](../BRIDGE.md).

[Fiber and profile checks](fiberstep.py) verify the two six-letter PSD certificates, full-alphabet bound, profile and disk margins, the G12 witness, coloring criteria and moment crossover. The asymptotic results are written proofs in the [journal](../README.md#evidence).

[Reset checks](reset.py) use the exact quadratic and cubic relations for the cycle constants, including every conditional slice of the pentagon square and nonlinear keyed fourth power. The sparse projective incidence check covers G13 at field size 37. The limiting laws are written proofs.

[Parity checks](parity.py) verify the 36-word construction and reduced matrix at rational parameters, the marked gap-three path matrix, the prefix mask identity and the heptagon constant margins by rational enclosures. The asymptotic proofs are in [Parity](../PARITY.md), [Response](../RESPONSE.md) and [Prefix](../PREFIX.md).

[Allocation checks](allocation.py) enclose the midpoint, occupancy, flow and weighted triple constants. They verify the one-letter reduction, pentagon controls, four heptagon witnesses and disjoint triple packings used in [the product test](../TRIANGLES.md). They use only the Python standard library.

[Ball checks](balls.py) verify the local gains, spectral margins, two-clique covers, odd-walk projection, rotation bound and binary step reduction from [M99.71–77](../README.md#evidence). The exhaustive graph check is on five labeled vertices. No external packages are required.

[Palette checks](palette.py) replay two physical assignments on all pairs of 160 words. [Pivot checks](pivot.py) verify the path counterexample, test the entropy identity numerically on both pentagon controls and the heptagon square, and enclose the prediction threshold by rational arithmetic. See [M99.78–81](../README.md#evidence).

[Terminal checks](terminal.py) enclose the entropy and posterior constants by rationals and replay the final-block law change numerically on a path code and its square. [Menu checks](menus.py) bound all nonempty blocks on two heptagon witnesses by integer arithmetic. The [theorems](../README.md#evidence) are written outside Lean.

[Flag checks](flags.py) verify G19, the clique and parity kernels and the one-site rational bounds. [Exponent checks](exponent.py) enumerate square signatures and verify each proposed Schur certificate by integer inequalities. See [the reduction](../EXPONENT.md).

[Product test checks](product_tests.py) verify rational inequalities for G20 and the exponent proof, then replay the paired-report moment numerically on regular incidence families with forced and noisy bits.

[Silence checks](silence.py) certify the clique cost and exterior discriminant with rational arithmetic, enumerate both G21 codes and replay the changed-channel pair identities numerically.

[Split checks](split.py) enclose exterior and path costs, certify the G22 sign, replay its projection mass and check the complementary measurement and thinning inversion.

[Gate checks](gates.py) certify the tilt and ambiguity margin, G23 rate comparisons and a sparse inversion replay. [Pair gate checks](pair_gates.py) verify the two larger rational PSD comparisons without an SDP solver.

[Hidden block checks](hidden.py) replay the G24 success and failure count laws, posterior eigenvalue, noise channel and ordered prefix coefficient at rational test probabilities.

[Success checks](success.py) verify the rational firing-count gap, rank transitions on small gates, heptagon cubic identities, G25 downset and certificate thresholds.

[Matching checks](matching.py) verify the heptagon margins, a matching partition derivative and error estimate, tuple repetition and load bounds, the two-list error allowance, and the silent projection and redraw costs with rational arithmetic.

[Walk checks](walk.py) cover the interpolation, repeated visits and class mask. [Hidden endpoint checks](hidden_endpoint.py) verify the signed heptagon identity, parity likelihood moments, contraction margins, entropy identities and endpoint information constants.

[Tag checks](tags.py) verify the positive split, tag posterior and singleton redraw by direct enumeration, rational exponential margins and a finite change of law.

[Flip checks](flips.py) verify the change-set entropy identities on a correlated example, the pair-orientation margin and random-pivot thresholds. The independent triple calculation is in [terminal](terminal.py).

[Contact controls](contact_control.py) check all centers and masks, hit entropy lower estimates, the retained slope margins, four witness sums and the shifted triples. Use --full for optional floating entropy estimates.

[Cross pairs](cross.py) certify the B89 type weights, ambient margins and G30 example. [Radius](radius.py) verifies numerical brackets and finite identities for tiles, arbitrary lists, sequential weights and their binomial average.

[Posterior checks](posterior.py) verify the B90 ideal sums, rational noise thresholds and full versus omitted list identities for uniform and nonuniform priors. They do not certify an all-length gap.
