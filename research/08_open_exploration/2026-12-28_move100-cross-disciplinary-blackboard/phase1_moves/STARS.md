# Where selective erasure needs global consistency

[Question](../phase3_audit/RESET.md) · [Union inequality](RECORD.md#selective-erasure-gives-a-local-constraint) · [Four-word control](RECYCLE.md) · [Exact check](../checks/erasure_stars.py)

**B163.** The four-word saving in RECYCLE need not occur even in arbitrarily long full codes. Conversely one cannot certify failure of all erasures by distributing demand separately at each lost word, even with the exact list of compatible local subsets.

## Exact local constraints can disagree globally

For each proposed move $a$ (one word with a specified nonempty erasure mask) let $N_a$ consist of the original words confusable with the shortened word, including its source. A compatible selection requires pairwise separation after erasure. At each original word $y$, consider all moves with $y\in N_a$. Allow the exact convex hull of compatible selections among those moves, recording also whether any is selected, so a loss is paid once. Require the same marginal for each move across its appearances.

For **every** separated partial family with a fixed occurrence, this relaxation gives a strict saving when $r>3$. Choose a single occupied site $i$. Give each move erasing just $i$ marginal $1/3$, all others zero. A victim blank at $i$ sees no active moves. For fixed $y_i=b$, active sources in its closed neighborhood have labels in
$$\{b\},\quad\{b+2,b+3\},\quad\{b-2,b-3\}.$$
Indeed distinct sources must have separated from $y$ there. Within each group the sources were already separated elsewhere. Select one group uniformly, allowing the empty selection. This realizes the prescribed marginals at each victim. The expected replacement demand is $r/3$ times the weight fixed at $i$ while union cost is at most that weight. Equivalently even charges depending on the source and victim cannot pay every move's full replacement from its neighborhood if each victim must respect its budget on every compatible local selection. Sum the expected budget inequalities to see this.

The distributions need not agree on joint events. The argument is specific to the heptagon threshold. On a pentagon the two outside labels form one adjacent pair, giving only the analogous two-group test at its own threshold. This supplies no assertion about graph parameters or G27.

## Four selected words never suffice on the 367 witness

Use the repository's [five-letter witness](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json). In equal original weight units a move erasing $t=1,2$ sites demands $r^t$. Even at $r=T$ the respective demands are below 3.318 and 11.01. The minimum neighborhood sizes are 6 and 23. Compatible pairs of types 11, 12 and 22 have minimum union sizes 12, 28 and 42. These exclude all pairs, triples and mixed quartets by taking the strongest applicable pair. For homogeneous quartets a successful union would have size at most 13 or 44. Join compatible pairs costing at most that threshold and check every four-clique by intersecting earlier-neighbor lists. None has small enough union. The checker recomputes all separators directly from the letters.

## Tensor powers

Neighborhoods are products with singleton factors on untouched blocks. Compatible moves with disjoint sets of affected blocks have disjoint neighborhoods. Otherwise a common victim would agree with one source on each block where the other is changed, making the shortened words confusable everywhere.

First suppose each move affects one block. Group by block and fixed exterior. Distinct groups have disjoint neighborhoods by the preceding observation or by different exteriors. Within each group the base check applies.

A move spanning two blocks costs at least $6^2=36$, already enough unless a quartet has at least three double erasures. In those cases compare this move with another double erasure. If their affected block sets differ, a block of the first untouched by the second gives at least $5\cdot6=30$ victims outside the second neighborhood. The second costs at least 23. If the affected sets coincide, distinct fixed exteriors give disjoint neighborhoods. Otherwise in at least one of the two blocks the shortened pair is separated. Its projected union there has size at least 12, and every fiber in the other block has at least six words. All cases exceed 44.

For arbitrary selection size the disjointness argument still reduces moves confined individually to one block to the base problem. A new saving in a power when the base has none requires a move spanning blocks. Neither the four-word bound nor the local relaxation decides the unrestricted erasure test. The witness has weight below one at the target rate.

## Why an orthogonal certificate also fails near the endpoint

A different proposed certificate would assign a unit vector $v_x$ to each word shortened at the first position, orthogonal for pairs still separated, with a common unit handle $h$ satisfying $|\langle h,v_x\rangle|^2\ge r/367$. Bessel would then bound the size of any compatible selection by $367/r$ even before charging survivors. A full orthogonal certificate also pricing the original words at one unit each would have to meet this necessary condition.

Take the usual heptagon vectors $u_a$ of Gram $G=I+sA(C_7)$ with $s=1/(2\cos(\pi/7))$. The tensors $v_x\otimes u_{x_1}$ are orthonormal by original separation. Write $p$ for the empirical first-letter law and $z=\sum p_a u_a$. Apply Bessel to $h\otimes z/\|z\|$ and use mean square at least squared mean. This forces
$$1\ge r\sum_a p_a|\langle u_a,z/\|z\|\rangle|^2\ge r\,p^\top Gp.$$
Uniform labels give $1/T$ for the quadratic form. Any nonuniform rational law gives strictly more since a nonzero rational vector cannot be in the kernel of $I+sA$ with irrational $s$. Here the first column gives $(19267+38464s)/367^2$, excluding even $r=3.317$ and higher. The same column in a tensor power has the same obstruction after normalization. This does not produce a compatible selection realizing the vector bound.
