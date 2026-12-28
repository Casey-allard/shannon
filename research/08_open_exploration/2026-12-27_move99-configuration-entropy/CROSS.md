# B89. A regular counterexample to the retained pair ceiling

The [proposed upper test](CONTACT_CONTROL.md) would require a universal exponent below 0.2713 for $Z_*$. We construct actual codes with exponent above **0.27144**. Both the slope and one-step cap hold on the contributing pairs. Even every codeword has the same retained row sum. The code rate is at most $367^{1/5}$ in the limit, so the construction leaves the capacity interval unchanged.

## Two five-letter laws

Use precisely the [stored 367-word code](../../../external/c7_proof_bundle/certificates/witness_k5_367.json) $B$. With frequencies 37% and 63%, respectively, use shifts $s=0$ and $(1,1,0,1,-1)$. For $x\in B$, $y\in B+s$ let $K_{xy}=0.6934^i 0.1942^j$ for $i$ ones and $j$ twos with no three, zero otherwise. Start $l$ at all ones. Twice set $r=K^\top l$ then $l=Kr$. Normalizations cancel. Define the joint law $P_{xy}=l_x K_{xy} r_y/M$ with $M=l^\top K r$ and marginals $p,q$.

Bars below average the two shifts. Let $I=\overline{\mathbb E i}/5$, $J=\overline{\mathbb E j}/5$. For the constants $h,dt$ in CONTACT_CONTROL, the [integer certificate](checks/cross.py) verifies
$$
 0.498<I<0.4995,\qquad |J+hI-dt|<0.00005,
$$
$$
 \frac15\overline{\log\frac M{\|l\|_2\|r\|_2}}
 +I\log(0.723/0.6934)+J\log(0.185/0.1942)>0.27144 .
$$
The shift and weights were located numerically. Only these directed inequalities are used. No assertion of optimality or singular-vector convergence is needed.

## Removing the weights

Take $m$ blocks with the stated proportions, along multiples clearing all rational denominators. Let $A,D$ be the two marginal type classes and $E\subset A\times D$ the joint type class, separately in each shift group. Form
$$
 C=(\{0\}\times A\times D)\ \cup\ (\{2\}\times D\times A).
$$
The first position separates the halves. Within either half distinct words are separated in a block because both translates are codes. The length is $10m+1$. The selected cross pairs use $E$ on one side and $E^\top$ on the other. The header adds one two, so all selected pairs satisfy the retained restrictions eventually.

Each center has $|E|^2/(|A||D|)$ selected partners by permutation symmetry. Indeed the whole code is transitive under permutations of blocks within each group and half, followed if needed by swapping the two long parts and reflecting the header about 1. Thus even the full retained row is constant, as pointed out in the [G31 audit](G31.md).

By multinomial counting the selected pairs contribute log rate at least
$$
 \frac15\overline{H(P)-\tfrac12 H(p)-\tfrac12 H(q)}
 +I\log 0.723+J\log 0.185+o(1).
$$
Expand $\log P$ to see that this equals the certified expression above plus
$$
 \frac1{10}\overline{D(p\Vert l^2/\|l\|_2^2)+D(q\Vert r^2/\|r\|_2^2)}+o(1).
$$
The squares in the divergences are entrywise. This proves the refutation. It does not prove the unweighted $1.949^n$ count or fulfill the near-theta hypothesis. G31 independently audited the type argument conditional on the margins. Codex checked those margins on the specific witness.

## G30 review and change of question

[Gemini's preceding assignment](G30.md) gave a smaller control for B88. [Checks](checks/cross.py) specify its ten words. For masks $10,01,11$ on each two-letter factor, use weights $z^j$ for $z=0.27,0.25,0.5$ with twos only in the mask and no threes. Averaged over centers per marked site, the entropy exceeds 0.81, mean twos lie in $(0.34,0.36)$ and mean ones exceed 0.24. Apply bounded independent concentration first to center statistics and then to partners as in B88. Every prescribed large mask has at least $2.18^k$ qualifying partners per typical center, with exponentially small exceptions depending on the mask. The exact hit entropy exceeds 0.1 per site. G30 also split the Bessel deficit into report divergence and successive projection losses. Telescoping alone gives no positive lower bound per site for their sum, so there is no new capacity estimate from that identity.

B88 loses the joint profile. B89 shows that even the retained profile and uniform row sums can coexist above the proposed threshold. [The covering argument](RADIUS.md) changes the quantifier from rows at codewords to every ambient query and gives a formula in both directions.
