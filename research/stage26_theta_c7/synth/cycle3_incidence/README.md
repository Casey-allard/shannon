# Independent review of the simultaneous four-point lift

The archived four-dimensional triple moments extend simultaneously to local four-site Boolean laws satisfying all of the fixed-cardinality row equations at the Lovász objective. The proof uses the exact integer score table supplied by the construction desk and the Stage 22 triple certificate. The reviewer rebuilt its orbit table without importing the search code. Signed coordinate permutations, all six orders of three anchors and translations give 3,130 triple orbits. For each orbit the script recomputes all 2,401 extensions and compares its row sum to outward algebraic-number bounds. [Independent program](review.py) · [Checked output](result.json) · [Score table](../../dual/cycle3_incidence/triple_weights.json)

Write $t_T$ for the normalized moment of a triple and $h_U$ for that of a four-set. Each independent four-set permits $0\le h_U\le\min_{T\subset U}t_T$. An edge in the four-set forces zero. The preliminary rational assignment has uniform absolute residual below $1.96332\cdot10^{-8}$ in the equations $\sum_{w\notin T}h_{T\cup\{w\}}=(M-3)t_T$ and slack at least $2.93\cdot10^{-8}$ on both sides of each nonzero interval. Here $M=\vartheta(C_7)^4$. The exact residuals live in the same cubic field as the archived triples. [Earlier reduction of the atom inequalities](../../dual/CYCLE2_FOUR_POINT_COFACES.md)

**Correcting one row.** Extend any fixed independent triple $T$ to an independent seven-set $Y$ by choosing four new sites successively and uniformly among admissible sites. Each step has at least $K_i=2401-81(3+i)$ choices, $i=0,1,2,3$. On four-subsets $U$ of $Y$ put weights $c_j$, where $j=|T\cap U|$ and $(c_0,c_1,c_2,c_3)=(-1/4,1/12,-1/12,1/4)$. Use zero elsewhere. An arbitrary triple in $Y$ meeting $T$ in $t$ sites receives $(1+t)c_t+(3-t)c_{t+1}$. This equals 1 for $T$ and 0 for every other row (omit the second term at $t=3$). Averaging preserves these exact row sums.

For a given $U$ and $T$ intersecting it in $j$ elements, the other $4-j$ elements must be drawn at distinct steps. Sum over their choices of slots and permutations to bound the average absolute coefficient. The total over all possible independent triples at fixed $U$ is at most

$$C=\sum_{j=0}^3{4\choose j}{2397\choose3-j}|c_j|
  (4-j)!\sum_{|S|=4-j}\prod_{i\in S}K_i^{-1}
  =\frac{30772834889}{3426472477688}.$$

Add the averaged unit-row correction multiplied by each signed row residual. All equations are now exact. The largest possible entrywise change is less than $1.764\cdot10^{-10}$, within the available slack. Corrections touch only independent four-sets, so forbidden entries keep their enforced zero value.

**Tensoring, including repeated projections.** Let $y_b(A)$ be the unnormalized moments of a block witness, with $y_b(\varnothing)=1$. For at most four distinct product sites $A$, define $y(A)=\prod_b y_b(\pi_b A)$, with $\pi_b A$ interpreted as a set. On these sites draw the local occupancy labels in the different blocks independently from their respective Boolean laws and take their coordinatewise AND. This gives the claimed product moments and proves the nonnegativity of all atoms. It also preserves vanishing on forbidden pairs. The fixed-cardinality identities of orders zero through three may be written in the form

$$\sum_{u_b}y_b(S\cup\{u_b\})=M_b y_b(S).$$

The terms for $u_b\in S$ each equal $y_b(S)$. This form handles repeated local projections exactly. For three distinct product sites $A$, the sum over all product sites $u$ factors into the product of these block sums, giving $(\prod_b M_b)y(A)$. Subtracting the three terms indexed by $A$ recovers the fourth-to-third row constraint in the product. The included finite test checks all four-site subsets and all three-site cardinality rows in the nine-point product of two uniform two-out-of-three models. Tensor powers of this witness address these local Boolean and cardinality constraints in dimensions divisible by four. Kernel-weighted localizing and conditioned PSD constraints require separate witnesses or obstructions.

To replay with Python and NumPy, run `OPENBLAS_NUM_THREADS=1 python3 review.py` in this directory. The digest in the output covers the other three faces for every extension, stored in row-major order as little-endian unsigned 16-bit integers.
