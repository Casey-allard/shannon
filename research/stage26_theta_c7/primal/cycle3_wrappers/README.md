# How much information fits in six centered trits and a seventh check?

Consider the proposed repeating blocks with positions 1–6 wrapped by 7, then 8–13 wrapped by 14. We interpret a wrapper as one heptagon letter determined by the preceding payload. We allow the encoder to select its payload set and its check function. In the local model each payload coordinate takes the centered values $-1,0,+1$ on the heptagon. Opposite signs are distinguishable, and zero is confusable with either sign. This specifies the observation rule the count depends on.

## Exact local theorem

For every $m\ge2$, the largest such systematic block with $m$ centered payload coordinates and one heptagon check contains exactly $2^{m+1}$ messages.

Fix a sign string $s\in\{-1,+1\}^m$. Every partial sign string whose coordinate is either zero or $s_i$ belongs to one mutually confusable payload clique. The checks of the retained strings in this clique must therefore be pairwise distinguishable. At most three check letters can do this on a seven-cycle. A partial string $x$ with $z(x)$ zeros belongs to $2^{z(x)}$ of the sign cliques. Summing their budgets gives

$$\sum_{x\ \mathrm{retained}}2^{z(x)}\le 3\cdot2^m.$$

Let $M$ count the retained payloads and $A$ the retained zero-free strings. Each of the latter costs one incidence and every other string costs at least two. Therefore $2M-A\le3\cdot2^m$. There are at most $2^m$ zero-free payloads, so $M\le2^{m+1}$.

Three cohorts attain equality. Give check 0 to all zero-free strings, check 2 to all strings with their only zero in position 1, and check 4 to all strings with their only zero in position 2. Different cohorts are separated by their checks. Within one cohort, any distinct pair has opposite signs in some position. The three sizes are $2^m,2^{m-1},2^{m-1}$.

| Payload + check | Legal messages | Binary information per block | Geometric rate $M^{1/(m+1)}$ |
|---|---:|---:|---:|
| $3+1$ | 16 | 4 bits | 2 |
| $6+1$ | 128 | 7 bits | 2 |

Independent repetitions multiply these message counts. The same corner budget classifies optimal supports and extends to unrestricted auxiliary coordinates and several check letters. [Fusion theorem](TRIT_FUSION.md) A fixed block using all six arbitrary ternary digits would demand $3^6=729$ distinct payloads. The theorem allows any deterministic nonlinear wrapper and proves exactly how many can be retained for this centered physical alphabet. A ternary alphabet placed instead at the mutually separated letters $\{0,2,4\}$ can use all $3^6$ payloads with a constant check. Digit count alone therefore does not specify the channel.

## Where the cube loses one bit of information

Project the eight corners $b\in\{0,1\}^3$ onto the plane perpendicular to $(1,1,1)$. The projection is $b-\tfrac13(b_1+b_2+b_3)(1,1,1)$. The six nonconstant strings give the vertices of a regular hexagon. Both $000$ and $111$ give its center. The observation identifies a unique bit string on the hexagon, and leaves exactly two possibilities at the central hit. Assigning probabilities $1/8$ to the cube corners gives the center probability $1/4$ and each outer point probability $1/8$. The conditional entropy of the three input bits given this projection is exactly $1/4$ bit. This is an exact model of the view along the diagonal. To transport it to the Shannon problem, one must also specify which different positions can produce a common channel observation. [Sphere tangencies and the seven marked words](../../dual/cycle3_energy/BUBBLE_GEOMETRY.md)

The twelve edges of the binary cube project to the six rim edges and six spokes of a wheel. If those edges are declared to be confusable pairs, the resulting channel has **exact capacity three**. The six-cycle rim contains an independent alternating triple, and three disjoint adjacent rim pairs cover its vertices by cliques. In any power, changing every central symbol to a fixed rim symbol preserves the coordinate separating each pair of codewords, since an original separation could only have involved two rim symbols. This sends every independent code injectively into the rim power. The product lower and clique-partition upper on the rim both equal $3^n$. The physical heptagon has degree two at every letter and a different incidence structure. [Projection figure](cube_projection.png) · [Figure source](plot_projection.py)

## A sum on all seven

With unrestricted heptagon letters, imposing $x_1+\cdots+x_7=0\bmod7$ permits both $(0,0,0,0,0,0,0)$ and $(1,-1,0,0,0,0,0)$. These are confusable in every coordinate. The entire fixed-sum layer admits at most **3097 independent messages**, by a weighted count of the physical cubes. Mixtures of two offsets at circular distance one or two also fall below the 3904-word threshold. [Sum-layer upper bounds](SUM_LAYERS.md)

More generally, the $64$ binary payload strings in $\{0,1\}^6$ form one clique, so at most three of them can be retained with any single computed check.

If every binary payload is required and these adjacent physical labels are fixed, six bits need exactly four extra heptagon letters. The checks alone must distinguish all 64 messages. Three physical uses hold at most 33, whereas four have the product of two ten-word square codes and hence can distinguish 100. Likewise three adjacent binary payload bits require two extra heptagon letters, since one holds three messages and two hold ten. This comparison depends on placing the two bit labels at adjacent letters in every payload coordinate.

If a packet already consists of $d$ channel uses and has $L$ pairwise distinguishable labels, a sum on seven **packets** works differently. Index the labels modulo $L$. Choose six freely and use the seventh packet to cancel their sum. This preserves all $L^6$ payloads. Any two transmitted words differ in at least two independently decodable packets. In the physical cube model their occupied regions share zero positive-area facets. Seven-packet blocks have rate $L^{6/(7d)}$. With a growing packet count $t$ per group and one check, the factor $(t-1)/t$ in the logarithmic rate tends to one. This proves that forbidding every positive-area contact still permits the full Shannon capacity. [Shared-interface theorem](../../dual/cycle3_energy/COATING.md)

For a general physical payload set $D\subseteq\mathbb Z_7^6$, the wrap condition is exact. Join distinct $u,v\in D$ if every coordinate difference is $0,\pm1$. A working wrapper is precisely a graph homomorphism from this induced graph to $\overline{C_7}$. This formulation gives the lab a way to check nonlinear encoders outside the centered-trit family, including restricted payload sets drawn from archived seven-coordinate packings.

On the balanced seven-letter permutation shell, the heptagon admits 29 zero-winding rearrangements and two directed circuits. Its local rearrangement count has the exact Fibonacci transfer matrix. [Winding sectors and physical transport](WINDING.md)

Run the finite checker to verify the cube projection, clique multiplicities and all pair separations for widths two through six. The upper proof applies to every width at least two. [Replay](check_centered.py)
