# A cardinality-consistent four-point lift survives at Lovász theta

For $G=C_7^{\boxtimes4}$ there is a translation- and signed-coordinate-permutation-invariant family of jointly consistent Boolean marginals on **all subsets of at most four sites**, with zero mass on edges and the fixed-cardinality sums at the real objective $M=\vartheta(C_7)^4$. Its pair and triple marginals are the exact Stage 22 witnesses. Taking products gives such witnesses at $\vartheta(C_7)^{4t}$ for every $t\ge1$. Thus these local Boolean and cardinality constraints permit the Lovász asymptotic rate. This is a statement about a relaxation. Constructing an independent code and satisfying the additional conditioned PSD or Fourier constraints are separate questions.

## Definitions and inputs

Let $N=7^4=2401$, $p=M/N$, and let $y_S$ be the formal probability that every bit of $S$ is one. Set $y_\varnothing=1$, $y_{\{i\}}=p$, $y_{\{i,j\}}=p q_{ij}$, and $y_T=p t_T$ for three distinct sites. Repeated arguments refer to the set of their distinct sites. The archive's $q,t$ vanish on edges, and the $t_T$ are strictly positive on all independent triples. For each four-element set $U$ write $y_U=p h_U$ and $c_U=\min_{T\subset U,|T|=3}t_T$. Here $c_U=0$ if $U$ contains an edge. The four-site conditions from the preceding checkpoint are
$$
0\le h_U\le c_U,\qquad
\sum_{w\notin T}h_{T\cup\{w\}}=(M-3)t_T.
$$
The upper and lower bounds suffice for all 16 assignment probabilities by inclusion–exclusion using $q_{ij}<0.087$, $t_{ijk}\le 0.251\min(q_{ij},q_{ik},q_{jk})$, and $p<122/2401$. Agreement on overlaps follows from the common lower-order moments. The exact lower-order cardinality sums hold. The checker also reconstructs $\sum_{j}q_{ij}=M$ (using $q_{ii}=1$) and all 30 independent triple-to-pair equations in $\mathbb Q(\cos(\pi/7))$. [Four-site reduction](../CYCLE2_FOUR_POINT_COFACES.md) · [Archived triple and conditioned PSD results](../../../../02_discovery_stages/stage23/cycle1/wedge_d_c1.md)

## Trial allocation

Each triple has one of 3,130 independent orbit IDs or a zero sentinel. Associate its integer weight $w_T$ from the certificate file. The trial $h^0_U$ is symmetric in the four faces, so it is invariant under translations and the signed permutation group. The following integer recipe removes any dependence on the numerical solver used to discover these weights.

For each $T$ let $L_T$ be the floor of $10^{11}$ times the rational *lower* enclosure of $t_T$ produced by the verifier; $L_T=0$ for a nonindependent triple. For each independent $U$ let $z=\sum_{T\subset U,|T|=3}w_T$, and define
$$
 f=5\cdot10^8+\left\lfloor\frac{495000000z}{10^8+|z|}\right\rfloor,\qquad
 h_U^0=10^{-11}\left\lfloor\frac{f\min_{T\subset U,|T|=3}L_T}{10^9}\right\rfloor.
$$
Set $h_U^0=0$ on every dependent quadruple (one containing an edge). Put $r_T=(M-3)t_T-\sum_{w\notin T}h^0_{T+w}$. Checking the 3,130 triple orbits against all 2,401 fourth-site positions with integer arithmetic and outward rational bounds gives
$$
 \|r\|_\infty<1.964\cdot10^{-8},\qquad
 \min_{U\text{ independent}}\min(h^0_U,c_U-h^0_U)\ge2.930\cdot10^{-8}.
$$
The second inequality uses the smaller floor-based capacity, so it also holds for the exact capacity. All quantities other than the supplied integers are determined by the archived exact inputs. For discovery, a seven-step Newton iteration balanced a smooth capped function of the sum of four trial weights. No numerical iteration is used in verification. [Integer weights](triple_weights.json) · [Exact verifier](verify_joint.py)

## An exact simultaneous correction

For each independent triple $T$, adjoin four additional vertices successively, uniformly among those keeping the set independent. Write $Y_T$ for the resulting seven-element set. Every step has at least $K=N-6\cdot 3^4=1915$ choices, since each previously chosen site excludes at most $3^4$ vertices in its closed neighborhood.

For a four-set $U\subset Y_T$, define a signed coefficient $g_{|U\cap T|}$ with
$$
 (g_0,g_1,g_2,g_3)=(-1/4,\ 1/12,\ -1/12,\ 1/4);
$$
use zero if $U\not\subset Y_T$. For any triple $R\subset Y_T$ write $j=|R\cap T|$. Among the four extensions of $R$ inside $Y_T$, exactly $3-j$ add a vertex of $T\setminus R$ and $1+j$ add a vertex outside $T\cup R$. Their coefficients sum to $(3-j)g_{j+1}+(1+j)g_j=\mathbf1_{R=T}$, with the first term absent when $j=3$. Rows outside $Y_T$ have zero sum. Thus the signed array changes just one triple row by one unit. Define the corrected allocation
$$
 h_U=h^0_U+\sum_{T\text{ independent}}r_T\,g_{|T\cap U|}\Pr(U\subset Y_T).
$$
This is a finite, exact expression over the same real algebraic field as the inputs. It corrects every row, keeps dependent quadruples zero, and respects the orbit symmetries by equivariance of sampling. The probabilistic notation denotes an explicit average on finite sets and requires no probabilistic premise about the code.

For fixed $U$ and $|U\cap T|=j$, its remaining $4-j$ specified vertices can occupy at most $(4)_{4-j}$ ordered choices of the four new slots. Conditional on the preceding choices, a prescribed vertex has selection probability at most $1/K$ at its assigned step. At most $\binom4j\binom{N-4}{3-j}$ triples have this intersection, including any inadmissible ones. Thus the absolute coefficient load on $U$ is at most
$$
 C=\sum_{j=0}^3\binom4j\binom{N-4}{3-j}|g_j|\,(4)_{4-j}/K^{4-j}
 < 0.010305 .
$$
Here $(4)_k=4!/(4-k)!$. The correction has magnitude less than $2.024\cdot10^{-10}$ everywhere, below the trial's two-sided slack. This proves joint feasibility.

## Strong-product consequence and scope

For two feasible factors with unconditional moment systems $y^A,y^B$ and masses $M_A,M_B$, set
$$
 y_S=y^A_{\pi_A S} y^B_{\pi_B S}\qquad (|S|\le4).
$$
For any four-site set, draw the two local Boolean assignments on their **distinct** projected sites independently, and give a product site the AND of its two bits. Duplicate projections use the same bit. These local distributions realize the displayed moments and agree on intersections. Two different adjacent product vertices have at least one projected edge and the other projection is either equal or adjacent. The corresponding pair moment vanishes. For $|S|\le3$, summing over all product vertices, including repetitions of sites in $S$, factors exactly:
$$
 \sum_{a,b} y_{S\cup\{(a,b)\}}
 =\left(\sum_a y^A_{\pi_A S\cup\{a\}}\right)
  \left(\sum_b y^B_{\pi_B S\cup\{b\}}\right)
 =M_A M_B y_S.
$$
The empty-set equation yields the claimed product objective. Full translation symmetry is preserved. If symmetry under all signed permutations of the $4t$ coordinates is desired, average over that larger finite group. Local distributions, edge zeros, cardinality equations and the objective are preserved by averaging. The feasible objective is real and need not be the size of an actual set. The claimed subsequence suffices to rule out a uniform asymptotic improvement from these constraints. A localized PSD requirement, a cardinality condition multiplied by a higher-degree monomial, or a weighted fourth-site convolution is an additional condition. The original four-dimensional pair already fails the archived conditioned PSD test.

## Reproduction

From the repository root run
```sh
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_incidence/verify_joint.py
```

Python and NumPy are required. The checker reconstructs all orbit IDs, verifies the two archived input SHA-256 hashes and the supplied weight hash, checks the lower moments, checks integer overflow bounds, certifies the trial error, and verifies the correction coefficients and margin. The initial four-site row test is pinned in the accompanying code on the same repository checkout. [Pair input](../../../../02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json) · [Triple input](../../../../02_discovery_stages/stage22/cycle2/wedge_c/wc_c2_p3_q4_exact_cert.json) · [Orbit enumeration](../verify_four_point_cofaces.py)
