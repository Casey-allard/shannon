# Can the archived four-dimensional triple moments extend to fourth moments?

The exact Stage 22 triple witness passes every individual row of a necessary test for a cardinality-consistent four-point extension. Across 3,130 inequivalent triples, the smallest ratio of available mass to required mass lies in **[2.72786793797, 2.72786793855]**. Whether one allocation satisfies all rows simultaneously remains open in this test.

## Which pair and which relaxation

Gen 13 W21.3 constructs translation-invariant **pair** correlations at the Lovász objective in dimensions four to seven, then tensors them. Its four-dimensional max-slack LP, replayed in floating point, gives slack 0.02669093 and maximum off-diagonal conditional pair probability 0.11177447. Its pair vector differs by about 0.06036 in sup norm from the exact pair used below. Gen 14 W22.3′ studies a quadratic expression in triple moments on actual codes before and after signed coordinate symmetrization. Its examples show that this nonlinear identity can fail after averaging. They do not decide extendibility of either fixed pair. [Gen 13, §3](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen13/wild/gen13_phase_d.md) · [Gen 14, §2.2](../../../01_spectral_and_upper_atlas/upper_attack_v6/gen14/wild/gen14_phase_d.md)

The exact Stage 22 four-dimensional pair and triples admit the SA₃ inequalities, the three-point box-clique bounds, and the fixed-cardinality triple-to-pair sums. Stage 23 added analogous certificates in dimensions five to seven and used products to cover all dimensions at least four. Stage 23 also rejected the **fixed** four- and five-dimensional pair witnesses under a **conditioned PSD** constraint. The local four-point Boolean inequalities studied here contain no such PSD constraint. Any extension satisfying them would still face that independent obstruction. [Stage 23 triple certificates](../../../02_discovery_stages/stage23/cycle1/wedge_c_c1.md) · [Conditioned PSD results](../../../02_discovery_stages/stage23/cycle1/wedge_d_c1.md)

## Exact reduction to one allocation problem

Put $M=\vartheta(C_7)^4$, $V=\mathbb F_7^4$, and $p=M/|V|$. Here $M$ is the relaxation objective and can be nonintegral. Write $q_{ij}=\Pr(i,j\text{ occupied})/p$ and $t_{ijk}=\Pr(i,j,k\text{ occupied})/p$ for distinct sites, interpreting these as formal moments; set $t=0$ on triples that contain an edge. The pinned integers and algebraic-number enclosures verify $M<122$, $q_{ij}<0.087$, and $0\le t_{ijk}\le0.251\min(q_{ij},q_{ik},q_{jk})$. For each four-element set $U$, write $h_U$ for its fourth moment divided by $p$. All 16 Boolean atom probabilities on $U$ are nonnegative exactly when
$$
0\le h_U\le c_U=\min_{T\subset U,\ |T|=3} t_T .
$$

Indeed, the all-occupied and three-occupied atoms give precisely this interval. In units of $p$, each two-occupied atom is at least $(1-2\cdot0.251)q_{ij}$. Each one-occupied atom is at least $1-3(0.087)-0.251(0.087)>0$. The empty atom is at least $1-p[4+4(0.251)(0.087)]>0$. Moment agreement on intersections holds since the same pair and triple values are used throughout. In particular, choosing $h_U=0$ gives a simultaneously consistent collection of four-site distributions **before** the next cardinality sum is imposed.

Cardinality consistency adds, for each triple $T$ of distinct sites,
$$
\sum_{w\in V\setminus T} h_{T\cup\{w\}}=(M-3)t_T .
$$
Thus all these conditions together are equivalent to one fractional incidence problem. A quadruple has a capacity $c_U$, and assigning mass to it serves each of its four triple rows equally. Translation and signed-coordinate averaging preserve the system, so one may use orbit variables when testing feasibility.

The cheapest necessary inequality is $\sum_{w\notin T}c_{T\cup\{w\}}\ge(M-3)t_T$. Every triple with positive moment passed. At the smallest lower endpoint the representative is $T=\{0,(1,1,2,3),(0,3,3,2)\}$. A logical next discriminator is a signed linear combination of the row inequalities. For row weights $a_T\in\mathbb R$ feasibility implies
$$
\sum_T a_T(M-3)t_T\ \le\ \sum_U c_U\max\left(0,\sum_{T\subset U,\ |T|=3}a_T\right).
$$
This follows by summing the cardinality equations. It permits cancellation between neighboring triples. In finite dimensions, separation of the image of the capacity box shows that the inequalities for *all* real $a_T$ characterize feasibility. The one-row computation neither constructs a joint solution nor improves a capacity bound.

## Reproduction

Run the checker from the repository root. It requires Python and NumPy. All tests of signs, capacities and reported ratio endpoints use integer arithmetic and rational enclosures, with no optimization solver.

```sh
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python research/05_exact_theta_stages/stage26_theta_c7/dual/verify_four_point_cofaces.py
```

The SHA-256 of the pair input is `c721e9e2c9d511cb69c4ba6c3ef7303e7610e2124e91366bd506ae7edf4702e8`. The triple input is `b590c99ce2db0e832b119843e5c7fb55aea3b7e159f26c25306a213daadc88a7`. [Pair data](../../../02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json) · [Triple data](../../../02_discovery_stages/stage22/cycle2/wedge_c/wc_c2_p3_q4_exact_cert.json) · [Reproduction](verify_four_point_cofaces.py)
