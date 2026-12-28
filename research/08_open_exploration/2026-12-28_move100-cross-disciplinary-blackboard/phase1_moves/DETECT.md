# Both output tests can fire together

[B94](CEILING.md) led to two necessary conditions for a strict failure of the discrete five-word estimate in [ROLES](ROLES.md). The hidden assumption in comparing the conditions directly is that any successful detector is evidence of too few tuples. It may only be detecting a repeated correlation unrelated to the deficit. The following controls include every subcode losing $o(n)$ log size.

## Separated heptagon codes below capacity

For **every** $3.25\le R<\Theta(C_7)$ both conditions can hold while the far root is strictly **above** the discrete benchmark. Choose $0<\alpha<1/4000$ small enough that
$$
 R=R_h^{1-\alpha}(\sqrt7)^\alpha,\qquad R_h<\Theta(C_7).
$$
On a fraction $1-\alpha+o(1)$ of the sites take [translated trees](CEILING.md) at rate tending to $R_h$, chosen simultaneously good for the pinned and augmented role channels. Such base block rates exist by taking subsets. For PINNING the entropy is above $0.90$ and for the revealed role channel the conditional entropy is above $0.98\cdot0.838$, both above $\log(7/3.25)$. On the remaining sites take products of
$$
 A=\{(x,2x): x\in\mathbb Z_7\}.
$$
Differences of size one become twos on doubling, and all other nonzero differences already separate. Both sites are essential and uniform in the full product.

* **Small pinned divergence.** On the tree positions it is $o(n)$ even after restriction to any subcode of relative size $e^{-o(n)}$. Indeed each new output density is at most $e^{o(n)}$ times the original, preserving the sublinear log fractional moment. Given the tree output, the remaining divergence costs at most $\alpha n\log7+o(n)$ since orientations are uniform. Thus the total per site is below $0.000759$.
* **Exponential role detector.** Use just the pairs where both assigned templates are the first row of [ROLES](ROLES.md). This event has probability above $0.0038^2$. Guess each letter using the assigned modal offset and check whether the guessed pair lies in $A$. Under the reference this succeeds with conditional probability $1/7$. On every transmitted pair the probability is at least $0.998^2$. The test variables including the row selection are independent given the input. The gap is uniform, so thresholding their sum has exponentially small error in both directions by bounded differences. No auxiliary reveals are required. This works for every subcode.
* **Excess in the count.** Use [the adapted test](ADAPT.md) with singleton uniform blocks on the trees and $q$ uniform on $A$ on the other blocks. Translation by $A$ preserves the tilted law and acts transitively on its support in each marginal, so $p=q$. On these blocks the actual full product input is exactly the new input reference. Thus the augmented likelihood on the full product is just the tree likelihood and has sublinear log fractional moment. The same domination argument covers every large subcode. Uniform sites supply the twos. Retaining just the all-equal terms in the definition of $Z_s$ gives
$$
 Z_s\ \ge\ \big[b^{10}/L_*(\sqrt7)\big]^2,\qquad
 \liminf Z_{\rm far}^{1/n}\ \ge\ L_*(R)e^{1.22\alpha}.
$$
The [finite check](../checks/five.py) verifies the margin. The adapted test has absorbed the entire repeated correlation which made the original reference distinguishable.

This product cannot reach capacity for a fixed positive $\alpha$. Fixing the low labels and deleting their coordinates recovers a strictly higher rate. More generally, at a limiting capacity $\Theta$ every prescribed projection onto $l$ sites has all fibers of size at most $\Theta^{n-l}$ by deletion. Hence its min-entropy on a uniform codeword is at least $l\log\Theta-o(n)$. The control explains why extremality matters, without assuming that projection min-entropy by itself settles the case.

## Pentagon calibration at exact capacity

Use the same noise vectors, template weights and oriented three-letter windows on the pentagon. This only compares **output tests**. The heptagon five-letter identity is not asserted on a different alphabet. Use a fraction $1/4000+o(1)$ of the positions for products of the pentagon square $(x,2x)$ and the rest for translated trees of products of that same square. These are separated and attain $\sqrt5$ exactly at whole square lengths. The pinned noise entropy exceeds $\log\sqrt5$, so the tree argument gives pinned divergence per site at most $\log5/4000+o(1)$ even on large subcodes. The detector above works with reference probability $1/5$. Thus theta equality plus the small pinned divergence cannot by themselves imply role overlap across graphs.

## Even optimal heptagon matrices admit the two tests

Use the [cycle 4 theta face](../../../05_exact_theta_stages/stage26_theta_c7/dual/cycle4_theta_face/README.md). For sufficiently small fixed $\tau>0$, the two-letter law
$$
 p(x,y)=7^{-2}\big(1+\tau\cos(2\pi(3x+y)/7)\big)
$$
is the diagonal of an optimal theta matrix. The matrix may even be taken entrywise nonnegative. Indeed in the construction there, for a fixed ordering the physical matrix entry at displacement $d\ne0$ is proportional to $\mu(0)^{j-1}\widehat\mu(d_j)$ where $j$ is the last nonzero coordinate in that order. Any earlier nonzero frequency draw uniformizes the last active draw. Here $\mu$ is the stated single-site law on $0,\pm3$, with characteristic function positive off adjacent displacements and zero there. Averaging over orders makes every nonedge entry positive, so sufficiently small edge-preserving perturbations retain nonnegativity.

Tensor this matrix on disjoint pairs. Its diagonal law has divergence per site at most $\log(1+\tau)/2$ from uniform. Choose $\tau$ so this is strictly below $0.000759$. The same upper bound up to $o(1)$ holds after conditioning on any event of probability $e^{-o(n)}$ by the pointwise density bound, and then after passing through PINNING by data processing. For each fixed positive reveal probability the role detector can use the empirical cosine on fully revealed pairs. Its conditional mean given both reveals is $\tau/2$ under the product diagonal and zero under uniform. Exponential concentration survives the same conditioning. This is a control on the optimal relaxation, not a code. It rules out a direct contradiction using only these two inequalities on optimal diagonals, including the nonnegative relaxation.
