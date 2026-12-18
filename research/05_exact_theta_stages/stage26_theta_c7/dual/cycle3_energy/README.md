# What least energy means for the heptagon

The user suggested least-energy routing, with two soap bubbles sharing a film as the model. In the classical double-bubble problem one minimizes total interface area at prescribed volumes. The interface between the bubbles counts once. Equal pressures give a planar separating film in the standard symmetric double bubble by the Young–Laplace law. Heptagon words have fixed cubical footprints, and the objective counts distinguishable messages. There are two energies here with different mathematical consequences. [Hutchings, Morgan, Ritoré and Ros](https://annals.math.princeton.edu/2002/155-2/p04)

The proposed six-around-one cluster realizes the exact contact pattern of the seven signed axis words in three dimensions. The radius, the eight tetrahedral interstices, the central Voronoi cube and the different planar answer are illustrated with explicit center coordinates. [Seventh bubble in the middle](BUBBLE_GEOMETRY.md)

## The energy whose minimum gives the channel capacity

Choose any distribution $\mu$ on $\mathbb Z_7^n$ and draw two independent words from it. Charge one whenever their cubes intersect, including a draw of the same word twice. The mean collision energy is

$$E_n(\mu)=\sum_{x,y}\mu(x)\mu(y)\prod_{i=1}^n {\bf1}\{d_7(x_i,y_i)\le1\}.$$

Its exact minimum over all probability distributions is $1/A_n$, where $A_n=\alpha(C_7^{\boxtimes n})$. This is the Motzkin–Straus theorem for the complementary distinguishability graph. There is a short direct proof. Take two different intersecting cubes with positive masses $u,v$. Their self-pairs and mutual pair contribute $(u+v)^2$. Holding their sum fixed, the interactions with all other words depend linearly on how that mass is split. Move the entire mass to whichever of the two positions has the smaller external interaction cost. The energy cannot increase and one occupied position disappears. Repetition gives a distribution supported on an independent set, where the energy is $\sum_x\mu(x)^2\ge1/A_n$. Uniform mass on a maximum code attains equality. The positive self-pair is essential in this argument. [Motzkin and Straus](https://doi.org/10.4153/CJM-1965-053-6) · [Earlier lab's interpolation between collision kernels](../../../../02_discovery_stages/stage19/cycle1/wedge_b_c1.md)

Independent concatenation multiplies collision energies. The global minimum permits correlations between coordinates, which can improve the rate. In one coordinate the minimum is $1/3$, repeating independently twice gives $1/9$, and the two-coordinate minimum is $1/10$. In three coordinates the minimum is $1/33$. The unrestricted capacity is exactly

$$\Theta(C_7)=\lim_{n\to\infty}\left(\min_\mu E_n(\mu)\right)^{-1/n}.$$

This identifies the right energy but leaves its asymptotic minimum to be evaluated. Local fusion only removes support. For example a uniform distribution on the maximal nine-square product packing has no intersecting pair of distinct support points to fuse, while the optimum uses ten.

There is an instructive variation. Charge the *amount of overlap*, measured in unit cells and divided by the volume $2^n$ of one cube. With $h(z)=\sum_x\mu(x){\bf1}_{z\in x+\{0,1\}^n}$ the mean charge is $2^{-n}\sum_z h(z)^2$. Since $\sum_z h(z)=2^n$, Cauchy–Schwarz gives its minimum $(2/7)^n$, attained by uniform mass over the whole torus. The inverse-root bound is then just $7/2$. Distinguishing the existence of an overlap from its area changes the optimization problem.

## Routes between least-energy configurations

Write $W_{xy}=1$ when the two words are confusable, including self-pairs. For a minimizing distribution $p$, restrict $W$ to the positive support of $p$. Its quadratic form is nonnegative on the zero-sum tangent space, since both signs of any sufficiently small perturbation inside that support are feasible. For two confusable supported words $u,v$, the vector $d=e_u-e_v$ has $d^TWd=0$. Positive semidefiniteness on the tangent space implies $z^TWd=0$ for every tangent vector $z$. Thus $Wd$ is constant on the support. Its component at $u$ is zero, so the two rows are identical there. Confusability on the support is therefore an equivalence relation. Each class consists of mutually confusable words, and different classes are distinguishable. If there are $k$ classes of masses $s_j$, then $k\le A_n$ and $E(p)=\sum_j s_j^2\ge1/k$. Equality at the minimum forces exactly $A_n$ classes of equal mass $1/A_n$.

Conversely these conditions are sufficient. The minimizing distributions therefore form a finite family of products of simplices, one simplex of fixed mass per class. Each vertex chooses one word from every class, yielding a uniform maximum code. The intersection of two such cells, when nonempty, is their common face on the overlapping support: a common minimizing distribution still has all $A_n$ classes represented, so the remaining class assignments agree up to permutation. Connectivity of the entire minimum set is exactly connectivity of the graph of maximum codes differing in one word. Indeed those codes lie on a common minimum edge because their two alternative words must be mutually confusable; otherwise their union would already be larger than $A_n$.

For the square this graph has 2,156 edges and two 490-vertex components exchanged by reflection. They coincide with the two handedness classes of continuous cube packings: opposite classes share at most six positions, while an edge of this graph shares nine. In particular the true collision energy itself has two separate families of ground states.

There is a concrete routing advantage. For uniform ten-word codes of opposite handedness, the smallest number of ordered cross collisions is 14, attained by 784 pairs among the $490^2$ possibilities. All other minimizing distributions are convex combinations of the uniform transversals within their own component, so their cross energy is also at least $14/100$. Straight interpolation between the two minimizing distributions must reach at least $(10+14)/200=3/25$ at its midpoint, and the best such straight route attains this peak. The one-vacancy physical route gives a nonlinear route with energy at most $1/9$. First change the weights on the initial ten words to be uniform on the remaining nine. During each of the three vacancy slides, transfer the moving word's mass between its old and new positions, with the other eight fixed. That transition has constant energy $1/9$. Finish by restoring the ten-word uniform weights on the opposite packing. The vacancy route is optimal even among arbitrary continuous paths in the full 49-word probability simplex. Every face containing both hands has a negative-definite plane for the collision energy. Below $1/9$ any path can therefore avoid all those faces, while its remaining support must contain a ten-code of a unique hand. The exact peak is $1/9$, a rise of $1/90$ above the ground energy. [Exact nonlinear barrier](EXACT_BARRIER.md) · [Energy enumeration](check_energy.py) · [Vacancy path and orientation proof](../cycle3_deformation/README.md)

## The shared-film experiment

For an independent packing $C$ of $M$ cubes, write $U$ for its union of $M2^n$ unit cells. Let $P(U)$ count exposed unit facets and $F(C)$ count unit facets shared by two different cubes. Summing the faces of individual cubes gives

$$P(U)=nM2^n-2F(C),\qquad P(U)+F(C)=\tfrac12(nM2^n+P(U)).$$

The second expression counts each exterior or shared film once. Each pair of cubes contributing to $F$ differs by exactly two in a unique separating coordinate, with differences of at most one elsewhere. If $h$ of those other coordinates differ, the shared facet area is $2^{n-1-h}$. This is the geometric meaning of weighting private distinguishing pairs by $2^{-h}$ in a marked section.

The surface has a basepoint heat interpretation. Choose a uniformly random occupied cell of $U$ and take one uniformly random signed coordinate step. The probability of exiting the packing is exactly $P(U)/(2n|U|)$, because every exposed unit facet contributes one directed step. Equivalently this is the initial leakage rate for the continuous-time walk with total jump rate one. This connects the bubble analogy to a measurable heat quantity before asking whether that quantity controls capacity. [Pointed heat calculation](../cycle3_pointed_flow/README.md)

| Physical code | Words | Occupied cells | Exterior facets | Exterior and shared facets, each counted once |
|---|---:|---:|---:|---:|
| $\{0,2,4\}^2$ | 9 | 36 | 24 | 48 |
| 784 optimal square packings | 10 | 40 | 28 | 54 |
| 196 optimal square packings | 10 | 40 | 30 | 55 |

The nine-word code occupies a single $6\times6$ patch. Its exposed area per occupied cell is $24/36$, below $28/40$ for the most tightly joined ten-word optimum. Every maximum square packing was checked. Product sets satisfy $P(U\times V)=P(U)|V|+|U|P(V)$ because each exterior facet changes only one coordinate. Hence repeating these examples preserves their ordering in exterior area per occupied cell per dimension, even though the ten-square products have a higher message rate. [Exact shared-facet audit](check_energy.py) · [Rearrangements and handedness](../cycle3_deformation/README.md)

The channel keeps its full asymptotic capacity even if **every shared facet is forbidden**. Label any independent $M$-word code in $d$ coordinates by the residues modulo $M$. Concatenate $t$ such blocks, keeping the $M^{t-1}$ lists whose labels sum to zero. Two different retained lists must differ in at least two blocks. Each differing block supplies a separating coordinate, so the corresponding cubes can share at most a face of codimension two. Their root rate tends to $M^{1/d}$ as $t$ increases. Taking the supremum over the starting codes proves the claim. This is a single-check-symbol outer code.

Forbidding **all** boundary contact between the closed cubes is a different physical specification. For the original integer word centers it requires a coordinate at circular distance three. One letter is now confusable at distances zero, one and two. The five-point closed neighborhood is that of the complement of a seven-cycle after relabeling, since the remaining distance-three edges themselves form a seven-cycle. This stricter contact-free capacity is exactly $\Theta(\overline{C_7})$, at most $1+1/\cos(\pi/7)\approx2.1099163$. Removing films of positive area is free in the asymptotic rate. Forbidding even corner contact lowers it strictly at the integer word centers. [Complement capacity bounds](../../../../../ShannonC7/LovaszC7.lean)

The sharp result holds in every dimension. At most two thirds of the surface of the individual message cubes can be shared with other messages, and the rate-three box construction attains that maximum. At the opposite extreme, forbidding every positive-area shared film leaves the full Shannon capacity unchanged. [Sharp surface bound and parity construction](COATING.md)

## Research consequence

A useful routing criterion needs to control the exact collision energy over *all* distributions in increasing dimension. A uniform lower bound $E_n(\mu)\ge r^{-n}$ for all sufficiently large $n$, with $r<\vartheta(C_7)$, would strictly improve the unrestricted upper bound. The shared geometry already detects finite defects. In a cube, adjacent full square sections of opposite handedness reduce the maximum from 33 to exactly 32. The open routing problem is to charge vacancies and matching defects across a growing number of coordinates without charging the same loss twice, or to construct correlated distributions that evade the proposed charge. [Exact conditional cube optimum](../cycle3_gluing_census/README.md) · [Unrestricted gluing and odd-cycle losses](../cycle3_box_gluing/SLACK_HOLONOMY.md)

An independent quantitative test uses unbiased rounding and measured cross-confusion counts. Whenever the signed chirality statistic vanishes, the energy exceeds $1001/10000$. The exact path theorem gives the stronger minimax value $1/9$. [Chirality statistic and rounding](CHIRAL_BARRIER.md) · [Sharp path theorem](EXACT_BARRIER.md)
