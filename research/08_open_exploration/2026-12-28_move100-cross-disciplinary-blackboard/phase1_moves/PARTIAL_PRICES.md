# An occupied column can be priced at the disjunctive rate

[Common Factor](COMMON_FACTOR.md) tested whole blocks of strengthened letters. [B163](STARS.md) allowed incompatible decisions at different lost words. Here a single graph on the actual residual words enforces all decisions together. We can charge a marked column only when it is occupied, even for unequal support sizes.

Let $G=C_7$, $H=\overline G$, $c=\Theta(G)$ and $u=7/h_+$ in Common Factor notation. For a finite separated partial code $C$ let $d(w)$ count its fixed letters. At **every** column $j$,
$$
 \boxed{\sum_{w\in C}c^{-d(w)}(c/u)^{1_{w_j\ne *}}\le1.}
$$
Any two distinct words which fail to separate off $j$ both occupy $j$ and separate there. This synchronizes the marked letters even when their positions among repeated words depend on the message.

## Direct construction

Fix a rational law $p$ on $C$ and take all ordered $k$-tuples of this type at admissible $k$. Write $m$ for the number of unmarked columns, $D$ for the expected number of occupied unmarked columns, and $z$ for the probability of occupying $j$. Retain the $km$ ordinary positions in place, and for each tuple fill **all** ordinary blanks jointly with a largest ordinary code of length $k(m-D)$. Concatenate the marked symbols, skipping blanks, into $kz$ positions.

These are independent in $G^{km} G^{\vee kz}$. For identical source tuples distinct fillings separate. For different tuples whose filled ordinary words are confusable, each changed constituent has two occupied, separating marked letters. The marked lengths therefore align at every boundary. Some marked letter separates and none are adjacent, as needed in the disjunctive product.

The size is at least $\exp(kH(p)-o(k))c^{k(m-D)}$ by types and Fekete (constant zero blank count is allowed). The upper bound is $c^{km}u^{kz}$ by the transitive finite comparison in Common Factor with numerator $G^{km}$ and denominator $H^{kz}$, evaluated at a comparison-preserving point attaining $h_+$. Consequently $H(p)\le D\log c+z\log u$. Extend by continuity and take probabilities proportional to the displayed summands.

## A weighted graph proof and adaptive lists

Take **any** finite list of partial ordinary words on $m$ columns, repetitions allowed. Join distinct indices in $F$ if they have no separation. Write $d_i$ for the occupied count. For every comparison-preserving spectral point $f$ with $f(G)=c$,
$$
 f(F[c^{-d_i}])\le1.
$$
Here weights mean independent vertex clones. For rational weights clear a common denominator and divide the value by it. Constant independent blowups multiply $f$ by their size. Indeed they are bounded above by disjoint copies in separation order, and in every product their independence number is at least the number of clones times the original independence number. This proves homogeneity and consistency. For real positive weights take increasing rational approximation.

To prove the inequality, take positive rational $q_i\le c^{-d_i}$ with denominator $L$. In the $k$th power of the integer blowup, restrict to one base type $p$. This gives the induced type graph of $F^k$ with constant multiplicity $L^k\prod q_i^{kp_i}$. At each base tuple insert a largest joint ordinary code into its $l=k(m-\sum p_i d_i)$ blanks. This maps the type graph with $\alpha(G^l)$ independent clones per tuple into $G^{km}$ preserving separation. Thus the normalized type contribution after division by $L^k$ is at most
$$
 c^{km}\prod_i q_i^{kp_i}/\alpha(G^l)\le c^l/\alpha(G^l)=\exp(o(k))
$$
uniformly for $0\le l\le km$ by Fekete. Sum over polynomially many types by deleting edges between types, then take roots.

Independent review proposed the following list form. In each connected component $B$ of $F$ choose a nonempty vertex-transitive graph $K_B$. Give each index $i$ a nonempty clique $S_i$ there. Require adjacent indices to have disjoint lists whose union is a clique. Then
$$
 \sum_B\frac{f(K_B)}{|K_B|}\sum_{i\in B} c^{-d_i}|S_i|\le1 .
$$
Indeed on any integer blowup of $B$ with multiplicities $n_i$ use the lists as labels of an independent set in $B[n_i]\overline{K_B}$, repeating each list at each clone. Its size is $\sum n_i |S_i|$. The finite transitive comparison bounds this by $|K_B| f(B[n_i])/f(K_B)$. Normalize and sum. At a single marked site, use $H$ with singleton labels on occupied components and the unit graph on isolates. This can discard redundant marks.

For $t$ marked columns use $K=\overline{G^t}$. If source $i$ has $l_i$ marked blanks, fill them by an ordinary code of size $a_{l_i}=\alpha(G^{l_i})$. Its list is a clique in $K$, and an original separation on the marked block persists for every pair of fillings. Hence
$$
 \sum_i c^{-d_i} a_{l_i}\frac{f(\overline{G^t})}{7^t}\le1
$$
where $d_i$ counts only ordinary letters. No simultaneous adjacency restriction on the original marked block is needed.

## A consequence for limiting codes

Write $Z=\sum c^{-d(w)}$ and $p_w=c^{-d(w)}/Z$ for a nonempty code without the empty word. If $u<c$, each column has occupancy at most $(1/Z-1)/(c/u-1)$. For any fixed word $w$ every word intersects its support, so the sum of occupancies there is at least one. In particular
$$
 Z\le\left(1+\frac{c/u-1}{\min_w d(w)}\right)^{-1}.
$$
All bounds extend to countable families by finite subsums. Thus a tight countable family at the **actual** capacity forces $u=c$ and $s=7$, as does a sequence with $Z\to1$ and bounded minimum cost. This extends the full-word test in [G87](../G87.md#adjudication) to the variable supports of [Limit](LIMIT.md). A root rate tending to capacity does not ensure such total weight.

The pentagon has $u=c$ by the square construction, including for nonlinear keyed controls. The comparison uses arbitrary codes and makes no assumption of theta equality on Haemers graphs. The coefficient $c/u$ explicitly retains the possible W32.3 complement cost. No strict numerical gap for the heptagon is assumed or deduced.
