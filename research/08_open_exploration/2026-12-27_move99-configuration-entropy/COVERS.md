# Many products of lists can be needed even at the correct entropy

In [M99.17](LOCAL.md#a-direct-ceiling-for-independently-compatible-lists), a product of lists allows choices independently at every label. A tempting strategy would cover the legal arrays on a power by a small number of such products, all themselves legal. This fails even with two options. The [line theorem](LINES.md) avoids the cover assumption by estimating how many arrays there are, rather than encoding every array by a valid product of per-label lists.

## Two interfering switches

Use a base transversal and suppose that two distinct labels $a,b$ have alternative outputs such that each change separately is valid but doing both creates a conflict. Use only the default outputs elsewhere. For two different base labels the only possible conflict is now between the two changed outputs. On those two labels alone the induced graph is the path $P_4$ with the two changed outputs as inner vertices. The two allowed choices at each end can be named oppositely to make the two constant assignments legal.

On label strings in $[q]^k$ consider every line in direction $i$. It has an edge joining its $a$ and $b$ labels. Declare that edge eligible when the number of occurrences of $b$ strictly before $i$ in the common prefix is even. For each eligible edge choose **one** endpoint independently and give that endpoint the changed output in coordinate $i$. All other incidences keep their defaults.

A pair of strings with a difference other than $a$ versus $b$ is automatically separated there. With exactly one difference of type $a,b$ they cannot both change on the same edge. If at least two positions differ, all of type $a,b$, the prefix parities disagree at the second such position. At least one endpoint must keep its default. Thus every array obtained is legal.

Two different choices of orientations disagree on an eligible edge. A product containing both arrays would also contain the assignment taking the two changed endpoints on this edge from the respective arrays. These two labels agree everywhere else, so their other outputs are in common cliques. They conflict. Thus **each valid product covers at most one** of the arrays.

The required number of products is at least $2^{E_k}$, where
$$
E_k=\frac{q^{k-1}}2\sum_{i=1}^k\big[1+(1-2/q)^{i-1}\big]\ \ge\ \frac{kq^{k-1}}2 .
$$
For two labels this is $(k+1)2^{k-2}$ eligible edges. The lower bound on normalized log cover size is $\log2/(2q)$ even if each label's list can correlate **all** its own coordinates.

This does not force the total count above the best single-product exponent. For the restricted two-switch alphabet the labels other than $a,b$ are fixed, and on each subcube of positions varying over $a,b$ the binary theorem applies. More explicitly, fix the positions and values of all letters outside $\{a,b\}$. Different such subcubes never interact. An $s$-cube has exactly the binary problem in [G07](G07.md). A uniform string belongs to a cube of dimension $s\sim\operatorname{Bin}(k,2/q)$. Its normalized contribution is $(s/k)$ times the binary normalized entropy, with zero for $s=0$. By boundedness and the binary limit, the total limit is $\log2/q$. A product freeing only label $a$ at each coordinate already attains that exponent.

## Physical witnesses

The [checker](checks/lines.py) tests each complete assignment directly without a completeness assumption on any catalog.

* In the [ten-word maximum square](../../../external/c7_proof_bundle/certificates/witness_k2_10.json), use second-coordinate bits in file order, starting at zero. Put a 1 only at position 5. The two changes are clearing bit 5 and setting bit 6. Either works. Doing both leaves $(3,5)$ and $(4,4)$ confusable. For the **entire** one-axis alphabet on the square the [line theorem](LINES.md#exact-answer-for-two-alternatives) still gives exactly $\log2/10$.
* For [cube orbit 467](MASKS.md#failure-of-simultaneous-separation-in-three-coordinates) take the same displayed digit string, change position 4 to digit 4 or position 12 to digit 3. Here 3 differs from the earlier compatible choice 7. For orbit 928 use `000404050060031235160131210460400` and switch 14 to 3 or 15 to 0. All indices are zero based.

These examples preclude a general small-cover argument based on a maximum base alone. The statement does not establish an obstruction restricted to exact optimizers in all growing dimensions.

## A physical projection bound for the whole count

Fix an arbitrary length-$n$ code $B$ of size $q$ and a displacement block $J$ of size $r$. Use the alphabet of all its binary mask options. Let $Y$ be the confusability graph of the actual exterior projections. Write $C_{\rm full}$ for the limit in [the line theorem](LINES.md) per word per base block. With $\beta=\log(3/2)/\log2$,
$$
\boxed{\beta C_{\rm full}\ \le\
\log\left(\frac{(7/2)^r\Theta(Y)}q\right).}
$$

For each observer $z\in\mathbb Z_7^r$, mark the options whose inside output plus $\{0,1\}^r$ contains $z$. Use the graph $G$ on labels joining distinct labels with near exterior projections, including identical projections. On each edge all marked options conflict because their inside outputs are in a common clique. The [observer inequality](LINES.md#an-observer-bound-on-menu-projections) applies. Moreover $\alpha(G^{\boxtimes l})=\alpha(Y^{\boxtimes l})$ by projection and choosing representatives.

For each line $L$ and base label $a$, let $D_{L,a}$ be the possible masks at that position. The [binary expansion lemma](LOCAL.md#a-direct-ceiling-for-independently-compatible-lists) shows that at least $2^r |D_{L,a}|^\beta$ observers see that label in the menu. Sum the observer inequality over $z$, using fixed $r$ while the number of copies grows. The limsup of the average of $\sum_a |D_{L,a}|^\beta$ over lines is at most $(7/2)^r\Theta(Y)$. Jensen and $|A_L|\le\prod_a |D_{L,a}|$ give the result. No simultaneous choice of a different mask for every observer is required.

For the full heptagon square $Y$ has one vertex. Each of the ten projected mask sets of sizes $1,2,3,4$ occupies at least $4,6,8,9$ cells respectively, hence at least $4+2\log_2 |D_{L,a}|$. Summing over the 49 observers gives a mean of at most $4.5$ bits per line before using the threshold structure. The compatible list product of size four gives two bits per line. We can improve this. For each menu write $u,v$ for the numbers of label positions with variable first and second bit respectively, and $d$ for the number having just two diagonally opposite options. Its summed observer count is at least $40+2(u+v)-d$ by the four local cases. The [exact check](checks/lines.py) verifies that both bit projections of the 121 patterns are chains under coordinatewise order. Thus the first bit column has at most $1+u$ possibilities. Given this column, the second bits at the $d$ diagonal positions are fixed, so there are at most $1+v-d$ choices for the other column. Put $s=u+v-d$. The mean of $s$ is at most $9/2$ in the limit. The maximum of $(1+u)(1+s-u)$ over integral $u$ is $(1+\lfloor s/2\rfloor)(1+\lceil s/2\rceil)$. Its logarithm has decreasing successive differences since each factor increases in turn. Linear interpolation at $4.5$ therefore bounds mean log menu size by $(\log 9+\log12)/2$.

Consequently the full-mask limiting entropy is between **0.2 and 0.338 bits per word per square**, since $9\cdot12=108$ and $\log_2(108)/20<0.338$. The one-copy upper bound was $\log_2(121)/10$. This two-axis interval and the exact one-axis answer refer to different alphabets.

The observer argument concerns strong powers of a fixed physical alphabet. Its input $\Theta(Y)$ may itself be unknown. It neither assumes multiplicativity on different graphs nor gives a new bound in the complement window. The pentagon's physical separating matrix forces zero full entropy on the optimal diagonal and the nonlinear keyed fourth power. No claim about the Haemers graph is used.

## A sharper square estimate from the physical kernel

Independent review sharpened the two-axis interval to **at least 0.2 and strictly below 0.289 bits per word per square**. Keep the chains just verified, and replace the observer budget by the [reciprocal-energy inequality](LINES.md#a-test-for-the-actual-heptagon). Write $a=(1-u)/(1+u)$ and $s_D$ for the number of variable bits of a projected list minus one if it is a diagonal pair. Then
$$
 R(D)\ge 1+a s_D .
$$
For a singleton this is exact. Uniform weights give at least $2/(1+u)=1+a$ for pairs and $(1+a)^2$ for all four options. In a triple give the two endpoints at distance two weight one each and their common neighbor weight $1-u$, then normalize. The kernel times the unnormalized vector is constant $1+u$, so the reciprocal is $(3-u)/(1+u)=1+2a$.

Summing over the ten positions bounds the limiting upper mean of $s$ by $(T^2-10)/a<88/25$. The same concave interpolation, now between 3 and 4, bounds the entropy in bits per word per square by
$$
 (12\log_2 6+13\log_2 9)/250 < 0.289.
$$
The [checks](checks/lines.py) certify both strict comparisons rationally. This estimate uses the projection inequality on powers, not a numerical fit to the one-copy count.
