# Minimum bits for an exact heptagon adjacency test

Each row encodes the seven physical letters by distinct binary vectors. These widths concern the test on a **single** letter. In several channel uses, confusability requires the letter test to pass in every coordinate.

| Permitted test on two distinct labels | Minimum bits | One realization |
|---|---:|---|
| Lookup on the full XOR word | 4 | Accept five XOR masks |
| Neighbor when XOR popcount is small | 6 | Accept popcount at most two |
| Neighbor when XOR popcount is large | 5 | Accept popcount at least four |
| Exact, cyclically invariant popcount distances | 7 | Two consecutive footprint bits |

Identical physical letters are also confusable. The small-distance test includes equality directly. The large-distance test needs an additional equality test, and the full lookup includes XOR zero.

## Arbitrary XOR lookup

In three bits the seven labels would occupy all but one vertex of the eight-word binary cube. Each nonzero XOR difference defines four unordered pairs on the full cube and exactly three among the surviving labels. Every difference-based graph on them must have an edge count divisible by three. The heptagon has seven edges. Four bits suffice. In cyclic order take the integer labels $(0,1,5,7,15,12,8)$ and accept the nonzero XOR values $1,2,3,4,8$. The checker verifies all 21 unordered pairs.

## Neighbors have small popcount

Start with the seven cyclic footprints $\{i,i+1\}$ as seven-bit masks. Neighbors differ in two bits, and distinguishable letters in four. Delete any fixed bit. Neighbors now differ in one or two bits, while distinguishable letters differ in three or four. This gives the six-bit realization.

For the lower bound, any shorter code can be padded to length five. Threshold one gives a bipartite graph, so it cannot contain the odd cycle. At threshold at least three, the three physically independent letters $0,2,4$ would have pairwise distances at least four. Three binary vectors of length five have sum of pairwise distances at most ten, because a bit contributes either zero or two.

Suppose the threshold is two. Append a parity bit to each binary label. Distances one and two become two, while distances three and four become four and distance five becomes six. Distance six is impossible. Any two physical vertices have a third vertex outside both closed heptagon neighborhoods since their union has at most six elements. This third label would have distance at least four from both, whereas its distances to two antipodal six-bit vectors sum to six. Thus the seven extended labels have distance two on edges and four on nonedges.

Pass to sign vectors with entries $\pm1$. If $A$ is the cycle's adjacency matrix, their Gram matrix would be $8I+4A-2J$, with diagonal six, edge entry two and nonedge entry minus two. Its constant eigenvalue is two and its other eigenvalues $8+8\cos(2\pi k/7)$ are strictly positive. The matrix has rank seven, impossible in six sign coordinates.

## Neighbors have large popcount

If adjacency among **distinct** labels is allowed at the high end of the scale, five bits suffice. In cyclic order take $(0,15,16,7,25,2,29)$ and use threshold at least four. Four bits do not suffice. At threshold one all distinct labels are adjacent. At threshold two an independent triple in the heptagon would give three binary vectors mutually at distance one. At threshold four the only possible edges are the antipodal matching. Thresholds outside this range are constant tests.

At threshold three, append a parity bit to the hypothetical four-bit vectors. Physical neighbors would be at distance four, and all distinct nonneighbors at distance two. The resulting sign Gram matrix would be $4I-4A+J$. Its eigenvalue on the first nonconstant cycle frequency is $4-8\cos(2\pi/7)<0$, contradicting positivity.

## Every cyclically invariant popcount signature needs seven bits

Suppose the actual Hamming distances, before applying any threshold, depend only on the cyclic difference of the physical labels. In dimension $b$, the seven sign vectors then have a circulant integer Gram matrix whose first-row polynomial has degree at most six. If an eigenvalue at a nontrivial seventh root vanishes, its minimal polynomial $1+x+\cdots+x^6$ divides the row polynomial over the rationals. All row entries would have to equal its diagonal entry $b$, forcing identical labels. The constant eigenvalue is positive as well, since the sum of seven sign vectors has an odd, nonzero entry in every coordinate. Hence the Gram matrix has rank seven. The seven-bit footprint representation attains this bound with popcounts $0,2,4$.

An exact integer replay checks the three label constructions and verifies the decisive Gram determinants. [Checker](check_xor_embeddings.py) · [Seven-bit footprints and multiword check](README.md)
