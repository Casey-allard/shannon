# Packing suffix fibers jointly across repeated physical blocks

The lower-bound question here is whether the same physical gluing data yield more words when multiple copies choose their prefix placements together. The construction allows independent sets of growing dimension in the prefix graphs. Its finite discriminator is whether the physical prefix fibers have a gap between independence number and asymptotic capacity, individually or when combined. It does not assume that the optimum in a finite dimension is multiplicative.

## The induced union theorem

Let \(C=C_7\). Use \(p\) prefix coordinates and \(d\) suffix coordinates. For each prefix cell \(z\in\mathbb Z_7^p\), choose an independent set \(Y_z\subset C^{\boxtimes d}\). For a physical suffix \(s\), define the allowed prefix graph
\[
 P_s=\{a:s\in Y_z\text{ for all }z\in a-\{0,1\}^p\},\qquad
 G_s=C^{\boxtimes p}[P_s].
\]
On all vertices \((a,s)\) with \(a\in P_s\), the physical graph induces exactly \(W=\bigsqcup_s G_s\). For distinct suffixes that are not confusable, the suffixes themselves separate the words. For distinct confusable suffixes, their sets of occupied cells are disjoint by independence of each \(Y_z\). Two equal or confusable prefix centers share a cell in every coordinate, hence share a cell in the product. Such prefix centers cannot both be allowed for those two suffixes. Within a fixed suffix the adjacencies are exactly those of \(G_s\).

Writing \(x=\Theta(C)\), this proves
\[
 x^{d+p}\ge \Theta(W)\ge\sum_s\Theta(G_s).
\]
For the second inequality, split words in \(W^{\boxtimes n}\) by their ordered suffix labels. Distinct label sequences are separated. For a fixed sequence with \(n_s\) copies of each label, choose at least \(\prod_s\alpha(G_s^{\boxtimes n_s})\) independent vertices. For every nonempty fiber and \(0<\epsilon<1\), supermultiplicativity gives \(\alpha(G_s^{\boxtimes k})\ge c_s(\Theta(G_s)-\epsilon)^k\) for all \(k\ge 0\), with a positive constant absorbing bounded initial lengths. The multinomial theorem and then \(n\to\infty,\epsilon\downarrow0\) give the result. Empty fibers contribute zero. This leaves room for gains from combining different fiber types whose capacities are not multiplicative under strong products.

**One prefix coordinate.** Every proper induced subgraph of the cycle is a union of paths. It has a clique partition of size \(\alpha\), including isolated vertices. Write \(A\) for the sum of those independence numbers and \(t=|\bigcap_zY_z|\) for the number of whole-cycle fibers. Then
\[
 \Theta(W)=A+t x,\qquad x^{d+1}\ge A+t x.
\]
In any product, a clique partition bounds the contribution of a proper fiber by \(\alpha\) times the independence number of the other factors. Choosing independent representatives attains this value. The powers of the remaining cycle fibers give the claimed limit. More generally, whenever *every* fiber admits a clique partition of size its independence number, the union itself has such a partition. All joint choices on all copies then have capacity exactly the single-copy sum.

**Paired catalysts.** Suppose the physical union contains \(A\) pairwise isolated words, \(t\) induced heptagons and \(u\) induced complement heptagons, all mutually separated. Then
\[
 x^{d+p}\ge A+t x+7u/x.
\]
Take \(r\) copies of the union and adjoin \(r\) ordinary physical heptagons. In a label sequence with \(k\) complementary and \(l\) ordinary fibers, pair each complement with one of the adjoined heptagons. Their diagonal has seven independent words. Use an independent set in the \(r-k+l\) remaining ordinary heptagons. The multinomial sum with the same uniform lower estimate for powers of \(C\), followed by \(r\)th roots, gives \(x^{d+p+1}\ge Ax+tx^2+7u\). Prefix width three first admits an induced pentagon, and width four first admits a complementary heptagon. [Physical dimension criterion and archive antecedent W9.2](../../dual/cycle3_box_gluing/CATALYST_DIMENSION.md)

## A finite positive test and a physical obstruction

For an explicit gain from joint packing, use three prefix coordinates. The three-coordinate star representation of the pentagon from W9.2 has exactly the pentagon's adjacencies, up to relabeling. A single copy holds two independent vertices, while two copies hold five (the code \((i,2i)\) over \(\mathbb Z_5\)). One can reserve a single suffix in each incident cell, so these five prefix vertices are physically allowed there. Taking just this induced subgraph makes the single versus joint distinction exact. This verifies the mechanism on a small physical instance. It has insufficient density to improve the heptagon bound by itself.

For the archived 367-word code in five coordinates, first fix the prefix axes. Put each seed suffix into every incident cell, then complete every cell to a maximal suffix independent set using the reported deterministic shuffled order. Across all **five** one-prefix cuts the common intersection is empty. The sums of odd path-component defects are 0, 0, 5, 5 and 2, in axis order. Across all **ten** two-prefix cuts, every physical fiber also has a verified clique cover of size \(\alpha(G_s)\), checked by branching on the clique containing a remaining vertex. Every single-copy sum was exactly 367. Thus the capacity of each of these fifteen specific embedded unions is exactly 367. This conclusion covers arbitrary joint repetition, including all mixed products of their fiber types within each fixed atlas. Other choices of suffix completions can give different fibers. [Definitions and exact checker](check_fibers.py) · [Histograms, seeds and results](passive_fibers.json) · [Physical 367-word seed](../../../../02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt)

**Active test.** Plant an induced pentagon at one suffix and delete every seed word confusable with any of its five prefix placements. If this costs \(D\) seed words, the resulting disjoint union has capacity \(367-D+\sqrt5\). Across all ten choices of three prefix coordinates, all 49 suffixes and the complete 8,232-element translation, reflection and coordinate-permutation orbit of the specified star representation, the minimum damage was five. These 4,033,680 placements test one specific orbit on one seed. For three mutually separated pentagons to improve the current lower endpoint, their **union** of deleted words must have size at most six. Only 38 individual placements have damage at most six. No two of those can be simultaneously planted within that union-damage budget, even when their prefix axes differ. This rules out this orbit's one-, two- and three-pentagon schemes on this fixed seed. It leaves open other physical embeddings, a larger number of coupled patches, rebuilding the remainder of the code, and other seeds.

The earlier Stage 18 report tested a different pocket-deletion template on 45 historical 367-word crystals. Here the variable is the translated physical pentagon, and the cost counts the complete union of displaced original words. [Earlier pocket experiment](../../../../02_discovery_stages/stage18/round1/trellis_r1.md) · [Single-placement checker](plant_pentagon.py) · [Representative minima](pentagon_costs.json) · [Joint-damage checker](check_pentagon_clusters.py)

The next discriminating mathematical target is a family of designated imperfect fibers with a common, reoptimizable boundary. For \(r\) induced pentagons and an independently packed remainder of size \(B\) separated from every designated fiber, the precise five-dimensional pass condition is \(B+r\sqrt5>x_0^5\) for the current explicit lower benchmark \(x_0\). Any proposed upper bound based on fiber entropy must survive the physical clique-cover equalities on the passive atlases and the strict tensor gain on the pentagon toy.

Run each Python checker from the repository root with `CUDA_VISIBLE_DEVICES=''`, `PYTHONDONTWRITEBYTECODE=1` and `python3 -B`. The finite tests use standard Python and the pinned seed. This note records mathematical derivations and finite tests. It supplies no improved numerical lower or upper bound.
