# Which parity supports admit extraction?

[The shift criterion](FIBERS.md) allows a support $S\subseteq Q^n$ if every distinct confusable pair has nonzero total shift under the chosen linear checks. Confusability includes equality locally. Put $G=Q^{\boxtimes n}[S]$. We ask whether $\log(|S|/\alpha(G))=o(n)$ uniformly for one check. This would allow passage from partial cosets to whole cosets at the same asymptotic rate. B48 addressed a numerical upper estimate on $Q$. Here we ask for an independent subset of an actual support.

## Products and cuts

Allow $r$ checks. Write $v_i(x_i,y_i)\in\mathbb F_7^r$ for the contribution at position $i$. It is antisymmetric and zero on the diagonal. The proof needs only these properties and the nonzero total on edges.

**Product lemma.** Take any product $\prod_j A_j\subseteq S$ on disjoint blocks partitioning the coordinates. At most $k=\lfloor r\log_2 7\rfloor$ of the nonempty factors can have a pair of distinct confusable words, provided the product is nonempty. Indeed, choose such a pair in every conflicting factor. Its contribution vector is the sum on that block. All subset sums of these vectors are distinct. A collision would give two distinct confusable product words with equal sums relative to the common base word, hence zero total shift between them by antisymmetry. Thus $2^{\#\text{conflicting factors}}\le 7^r$.

The vectors form the signed zero-sum problem in [Step 19](../../06_socratic_steps/socratic_step19_blackboard/blackboard/L1_linear_state.md#L14). Here they come from arbitrary nonlinear support factors. For one parity the bound **two** is attained by $\{0,a\}^2$ with $a=(1,2)$ and coefficients $(1,2)$. All four subset sums are distinct.

**Trellis theorem.** Suppose a layered directed graph with a fixed source and sink emits one quotient letter per edge along paths of length $n$. Let $S$ be the set of distinct emitted words. At each internal layer allow at most $W$ states. The encoder may be time-dependent, nondeterministic and ambiguous. For $0\le h\le\lceil\log_2 n\rceil$,
$$
\chi(G)\ \le\ W^{\sum_{j=0}^{h-1}\min(2^j,k)}\,
49^{k\lceil n/2^h\rceil}.
$$

Start with the entire language. Bisect a conflicting interval of length at least two and condition on its middle state, branching over all states giving nonempty languages. In each child the left and right languages with fixed endpoints vary independently. Concatenating arbitrary witnessing paths remains valid. Nonconflicting factors need no splitting. At depth $j$ in any branch at most $\min(2^j,k)$ factors need splitting by the product lemma. A singleton interval can wait unchanged. Each depth therefore multiplies the number of products needed for a cover by at most $W^{\min(2^j,k)}$. At depth $h$ every remaining conflicting interval has length at most $\lceil n/2^h\rceil$. Fix its word, using at most the stated power of 49 choices across all such factors. Every resulting product is independent. Assign each word to any set covering it. Overlapping path languages do not invalidate the coloring.

For fixed $r,W$ this costs a polynomial. More generally if $r(1+\log W)=o(n)$ then $\log\chi(G)=o(n)$. For $k>0$ put $b=1+\log W$ and $h=\lceil\log_2(n/b)\rceil$ for sufficiently large $n$. The sum is $O(k(1+\log(n/(kb))))$ by splitting at $\log_2 k$. The exponent cost is $O(kb(1+\log(n/(kb))))=o(n)$. For zero checks the support is independent. In particular a one-parity counterexample with exponential loss requires exponentially many states **in every coordinate order**. The proof also works with any recursive decomposition where each conflicting set is covered by at most $W$ products of two balanced halves contained in the set.

The [Stage 26 finite-state test](../../05_exact_theta_stages/stage26_theta_c7/primal/cycle3_feedback/README.md#the-finite-state-construction-it-excludes) counts physical transitions with specified state confusability. [Its low-cut analysis](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle10_endgame/CYCLE10_REPORT.md#L93) concerns linear matrix restrictions. Here the assumption is exact recombination of paths at a cut, and the number of active cuts follows from the checked shifts. The result leaves arbitrary supports open.

## Exact reformulation for unrestricted supports

For a finite simple graph $G$ define

- $b(G)$ as the minimum number of complete bipartite subgraphs covering all edges of $\overline G$, with no restriction inside either side.
- $s(G)$ as the least rank over $\mathbb F_7$ of an alternating matrix on the vertices that is nonzero on every edge of $G$. Entries on nonedges are free.

The old [fractional rectangle test](../2026-12-20_2026-12-20_curvature-asymmetry/notes/theory_combinatorial.md#L173) covered a closed confusability matrix. Here the cover is integral on **nonedges**, coupled with an alternating matrix on edges. B11's ambient polynomial fitting obstruction does not require this pair of representations.

**Representation theorem.** Let $m(G)$ be the shortest length of a one-parity support inducing $G$, allowing zero coefficients. Then
$$
\max\{b(G)/539,s(G)/49\}\le m(G)\le b(G)+54s(G).
$$
Allow the empty word for the one-vertex graph.

*Forward.* In each coordinate every unordered pair of nonconfusable letters gives a biclique of nonedges between its two preimages. There are $49(49-27)/2=539$ pairs. Extend the local shift by zero off confusable pairs. The weighted sum of its pullbacks is alternating, has rank at most $49n$, and is nonzero on the edges.

*Reverse.* Use the line generated by $a=(1,2)$ in $Q$. The differences $a,2a$ both have shift $-1$, while $3a$ is nonconfusable. Encode each biclique with letters $0,3a$ on its two sides and $a$ elsewhere. Give the coordinate coefficient zero. These coordinates realize exactly the required nonedges.

For the remaining coordinates use only the clique $\{0,a,2a\}$. Write $f\wedge g$ for the matrix $f(x)g(y)-g(x)f(y)$. For disjoint sets $A,B$, let $U$ send them to $a,2a$ respectively and the rest to $0$. Let $V$ send their union to $a$ and the rest to $0$. Then
$$
\nu(V(y)-V(x))-\nu(U(y)-U(x))=(1_A\wedge 1_B)(x,y).
$$
This uses two coordinates. For arbitrary binary $f,g$ partition their joint types into $D=10,E=01,F=11$ and the remaining type $00$. Expand $(1_D+1_F)\wedge(1_E+1_F)$ into three disjoint-set terms. For field-valued functions expand the representatives $0,\ldots,6$ in three bits each and incorporate the powers of two into the coefficients. This realizes one wedge in at most $2\cdot3\cdot9=54$ coordinates.

Factor a witnessing matrix of rank $s$ as $M=\sum_{j=1}^s f_jg_j^T$. Since $M=(M-M^T)/2$, sum the wedges with coefficient $1/2$ in the field. Edges now have nonzero shift. Nonedges already have a forbidden coordinate. The encoding is injective since neither outcome is possible for equal words. This proves the bound.

Thus uniform extraction for one parity is equivalent to $\log(|V|/\alpha(G))=o(b(G)+s(G))$ as the sum diverges. A family with exponential loss is equivalently a graph family with both costs $O(\log|V|)$ and $\alpha(G)\le |V|^{1-\epsilon}$ for fixed $\epsilon>0$. For the reverse direction use the constructed length and $|V|\le49^{m(G)}$. In the forward direction any bounded-cost family has bounded order. A representation obtained this way can have low absolute root rate. It addresses the extraction question alone.

**Checks and limits.** [The local verifier](checks/representation.py) uses the actual ternary lifts. It covers every ordered pair of field-valued labels and both orientations of the binary edges. The global claims use the written arguments above. These are representation and extraction results. They give no graph functional or complement bound for W32.3. Independent supports always pass, including the independent-set controls of the pentagon and Haemers graphs when the theorem is applied abstractly with zero labels. No statement depends on empirical optimal-code statistics.

## A necessary overlap condition on nonedges

Fix any cover by $b$ bicliques and a matrix $M$ of rank $s$ as above. Let $m(x,y)$ count the bicliques separating the two vertices. Write $P_{xy}=1-M_{xy}^6$ over the field. The [earlier polynomial](FIBERS.md#one-parity-and-the-remaining-extraction-problem) applies with arbitrary alternating labels. Expanding the sixth power of a rank factorization gives $\mathrm{rank}(P)\le 1+s^6$.

**Claim.** Fix $p=7^a$ for a positive integer $a$. Every set of more than
$$
(1+s^6)\sum_{j=0}^{\min(b,p-1)}\binom bj2^j
$$
vertices contains a pair with $M_{xy}=0$ and *positive* multiplicity divisible by $p$. This works for every choice of cover.

Indeed each biclique contributes a matrix of rank at most two, the sum of its two oriented rectangle indicators. In $\mathbb F_7[z]$ multiply one factor per biclique at each entry. For biclique $i$ use $1+z[\text{biclique }i\text{ separates }x,y]$. At each entry the product is $(1+z)^{m(x,y)}$. Its degree-$j$ coefficient matrix has rank at most $\binom bj2^j$ by expanding products of rank-one terms. Modulo $z^p$ the polynomial reduces to $(1+z)^{m(x,y)\bmod p}$ because $(1+z)^p=1+z^p$. Evaluating the degree-below-$p$ representative at $-1$ therefore gives $[p\mid m(x,y)]$. Multiply entrywise by $P$. The resulting matrix has rank at most the displayed bound and diagonal one. On a set with no claimed pair it restricts to an identity, since $M_{xy}=0$ for distinct vertices forces a nonedge and hence positive multiplicity.

If $b,s=O(n)$ and $p=o(n)$ the bound is subexponential. In particular every exponentially large subset of a purported counterexample must have heavy overlap among nonedge witnesses, even on zero entries of $M$. For a linear multiplicity lower bound choose the largest power of seven below $c n$ with $c$ sufficiently small relative to the subset exponent and the cover cost. The binomial sum then has exponent at most $O(c\log(1/c))$ per coordinate. The conclusion concerns some pair in each large subset. It does not give a common independent subset of comparable size.
