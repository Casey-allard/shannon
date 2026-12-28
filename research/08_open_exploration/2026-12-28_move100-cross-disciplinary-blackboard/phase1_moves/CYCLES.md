# What survives conversion to common checks?

[Component construction](LOCAL_CHECKS.md) · [First council](../phase3_audit/COUNCIL.md) · [Gemini brief](../G50.md)

B56 charges independent repetitions. Here we permit a single linear map mixing all blocks and restrict repetitions to a common type. Even then, keeping every internal product can cost linear rank. The useful currency is the number of words left after extraction.

## B105. Exact types can still cost linear rank

The computer science reviewer proposed the following test. Write $p=\pi(1,0,0)$. Opposite signs of $p$ separate since $2p$ is nonconfusable. Use outer binary tags of length $3m$ over $0,(3,6)$ to distinguish all $q=7^m-1$ nonzero functionals $b$ on $\mathbb F_7^m$. For each $b$ make one component with that tag. The remaining fields are a marker, an inner tag of length $2m$ and a tail of length $m$. Include a hub with all three fields zero.

For each pair $\{\pm z\}$ of ternary vectors with $b(z)\ne0$, orient so $b(z)\ne-1$. Assign a distinct inner tag over $\{\pm p\}$, possible since $4^m>3^m$. Include two words with marker $p$, this same inner tag and tails $0,pz$. Different pairs have no crossing. The hub sees both endpoints. The first check reads the first outer coordinate. The second reads marker plus $b$ on the tail, giving $1,1+b(z),b(z)$ on the three edges with suitable orientations. Thus all components work, even with triangles. These triangles have zero shift sum and taking one endpoint per pair or the hub color gives a three-coloring.

Batch $k$ blocks with $q\mid k$, keeping every order with $k/q$ copies of each label and all internal products. This has no exponential type cost in $k$ relative to the geometric mean benchmark $q(\prod_b |D_b|)^{1/q}$ since the equal multinomial is maximal among at most $(k+1)^q$ types. Relative to the entire support the extra loss per original coordinate is $O(1/m)$ since at least $2\cdot3^{m-1}$ ternary vectors are detected by each $b$ by varying one active coordinate. Take $k$ sufficiently large for each $m$, then let $m$ grow.

Every nonzero ternary tail shift is eligible at $6\cdot7^{m-1}$ labels. Prescribe an arbitrary ternary array on the first $\ell=\lfloor6k/7\rfloor$ tails. At each position choose a detecting label slot greedily, since more than $6k/7$ slots were eligible initially. Zero shifts allow every slot. Fill the remaining slots to type and use identical endpoints there. Every nonzero array now occurs on an edge, extended by zeros outside the prescribed tails. Any common linear map separating these edges must distinguish all $2^{m\ell}$ binary arrays and has rank at least $m\ell\log_7 2$. The total quotient length is $(6m+1)k$.

This is a counterexample only to conversion retaining **all** those products. Coloring blockwise costs at most $3^k$, negligible on the same scale. The example is far below the target rate.

## A local version of the Move 98 cycle argument

Fix a support of size $N$ with [first check and component checks](LOCAL_CHECKS.md). Add any shared linear map $L$ of rank $r$. Keep only edges where both $h(s)=0$ and $Ls=0$. On this residual graph write $g(x,y)=b_D(s_{xy})$ in the original component. It is antisymmetric and nonzero.

**Extraction lemma.** If every simple cycle of length at most $2a+1$ in this graph has zero sum of $g$, for an integer $a\ge1$, at least
$$
 N^{1-1/a}/7
$$
words work with just $h,L$. Consequently if for every fixed $a$ one can arrange this with $r=o(n)$, the original exponential rate is achievable by shared sublinear rank on subsets. Use a diagonal choice of slowly increasing $a$.

Indeed in every remaining induced subgraph pick any root. Its closed balls satisfy $|B_{j+1}|\le N^{1/a}|B_j|$ for some $0\le j<a$ by telescoping. Color $B_j$ by path sums on a breadth-first tree. Each extra edge closes a simple cycle of length at most $2j+1$ so the endpoint difference equals its nonzero label. Take a largest color class and discard the whole $B_{j+1}$ from further consideration. Future choices cannot conflict with it. Summing the charge over disjoint discarded sets proves the claim. The same proof allows a different scalar check on each ball if it detects every internal edge and vanishes on its cycle sums.

## Which cycles matter?

For fixed $a$ collect in each original component the distinct vectors
$$
 U_D=\{\textstyle\sum_{xy\in C}s_{xy}: |C|\le2a+1,\ b_D(\sum_C s_{xy})\ne0\}
$$
from oriented simple cycles. It suffices that $|U_D|\le e^{o(n)}$ uniformly on components carrying $Ne^{-o(n)}$ vertices. Choose a single random matrix with $\lceil\log_7(2+2\max_D|U_D|)\rceil$ independent uniform rows. Each nonzero vector survives with probability $7^{-\#\mathrm{rows}}$. On average at least half the chosen vertex mass lies in components where none survives. Keep those components. Every surviving cycle would have sum in the kernel, so the lemma applies. No union bound over the number of components is needed.

This handles sums supported on $o(n)$ sites by counting sparse vectors, even if individual edges are dense. It also handles sums in component-specific spaces of dimension $o(n)$. More generally cover the bad cycles in each component by a list of nonzero vectors, one in the **span of the edge shifts** of each cycle. A subexponential list works by the same proof. It need not contain the actual sums.

**Limitation.** Even a single site permits nonzero sums. On $0,v,2v$ with $v=(1,2)$ the forward shifts are $-1,-1,+1$ around the triangle. Repeating the site gives dense sums but just two orientations. This example too admits extraction. A true exponential advantage over all shared sublinear ranks would need short cycles resistant to the list argument after thinning. Such resistance alone supplies no construction. In particular there is no reason to demand it of a candidate already meeting the rate by shared checks.

The proof uses only shifted edges. It asserts no universal capacity inequality for other graphs. [Finite checks](../checks/council.py) verify the letter table and the small component controls.
