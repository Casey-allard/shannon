# B87 · A predicted silence and a balanced list of locations

[The location test](ADDRESS_LIST.md) defeats guards invariant under permutations inside ordinary groups. Its premise can fail even under **exact** thinning on those groups. Here is a pre-channel experiment meeting the address test simultaneously at every replacement probability. This construction concerns a single random bit and its stable comparisons. It does not give small physical loss. [A separate tilt](TAG_COST.md) detects the particular tags constructed here.

## Predicting a singleton silence

Use the [B86](HIDDEN_ENDPOINT.md) notation $p=1/T$, $s=T-1$, $v=1-u$. Work with the unnormalized free measure $P=\Pi^{\otimes m}-\delta^{\otimes m}$. Define
$$
 \eta=\Pi-\delta,\qquad
 R=(1,1,0,u,u,0,1)/7,\qquad d=\|R\|_1=(3+2u)/7.
$$
The positive measure $\eta$ produces only silence, with the reference mark distribution. The subprobability $R$ produces report mass $p$ and silence mass $2/7$. Its central marked mass is $2u/7$ and either pivot has marked mass $u(1+u)/7$, as required by [THINNING](THINNING.md).

At position $j$ put $B_j=\eta_j\otimes R_{-j}^{\otimes(m-1)}$, meaning one $\eta$ and $R$ at every other site. Then
$$
 \sum_j B_j\le P . \tag{1}
$$
For a word with $l$ low interiors (2 or 5) and $a$ high interiors (3 or 4), multiply its mass by $7^m$. Write $c=1-u^2$, $b_*=uv$. The right side is $1-(-c)^l b_*^a$. For $l\ge2$ the left side vanishes. For $l=1$ it is $(1+c)u^a$, equal to the right side at $a=0$ and below one for $a\ge1$. For $l=0,a\ge1$ it is $a(1-b_*)u^{a-1}$, equal at $a=1$, smaller at $a=2$ since $2u<1+b_*$ and decreasing thereafter. With no interior both vanish.

Sample a tag $L$ when drawing a free input by splitting its measure into $m$ parts
$$
 P_j=B_j+(P-\textstyle\sum_i B_i)/m .
$$
Use the part index as tag. Equivalently, given the actual word sample in proportion to these masses. Tags are uniform by symmetry. All parts preserve exact reference marks given the reports, since that property is linear in the joint measure for fixed thinning kernel. At an ordinary singleton silence the word has exactly one interior, at the silent site. Equality in (1) then forces the tag to name it. This works *before* the report randomness. For a forced group give an independent uniform tag. For the exceptional group tag its actual endpoint site. Thus at every singleton silence the announced position is correct, irrespective of its origin.

## Controlling the other conditional entropy

Use $n=\lfloor T^m/\sqrt m\rfloor$ groups and the B86 random bit with exceptional address $A=(I,J)$. Partition the indices into buckets with sizes uniformly asymptotic to
$$
 L_m=(v/u) n m p^m/(1-p^m).
$$
For instance use $\lceil n/L_m\rceil$ buckets as equal as possible. Give the buckets distinct residues $c_i$ modulo the number of buckets, constant within a bucket. In addition to all tags reveal the sum of the residues of the ordinary forced groups, modulo that number. Call the entire observation $W$. It is generated before any channels. Let $Y$ denote the body reports.

On $b=0$, the sum can be computed from $Y$, and the posterior is uniform over the singleton silences. Indeed each singleton group with its tag has the same likelihood ratio under the exception against a free group, and all choices obey the same parity and sum. On $b=1$ subtract the announced sum from the sum on all reporting groups (those with all bits one). This identifies the exceptional bucket. Every reporting group inside it has the same likelihood, as its tag is uniform. The site is given by the tag. Thus $H_a=H(A\mid Y,W,b=a)$ satisfies
$$
 H_0=\log\frac{nm s p^m}{2(1-p^m)}+o(1),\qquad
 H_1=\log(L_m/2)+o(1).
$$
Indeed each count is one plus a sum of pairwise independent indicators given the exceptional index. The means grow as positive constants times $\sqrt m$, with variances at most those means. Jensen gives the upper estimates and Chebyshev with relative tolerance equal to the inverse fourth root of the mean gives the matching lower estimates since each count is at least one.

Consequently
$$
 H(A\mid Y_q,W)-H(A\mid Y,W)
 =(q-u)\log(v/(su))+o(1)
$$
uniformly on $[0,1]$. This is exactly the tangent at $u$ of the partial-change coefficient in [REPORT_GAIN](REPORT_GAIN.md). The difference between the coefficient and the tangent is $D_{\rm bin}(q\Vert u)$. In particular the entropy test for this address holds with vanishing allowance, even though the full guard carries enough information to defeat the original count. No claim about all other selectors follows.

## Marks and a stable comparison

The true marks $V$ and $W$ together are independent of $b$ since its channel probability is constant before the draw. Conditional on $Y,W,b=1$ the marks are exact. At $b=0$ one uniform singleton silence out of $N$ candidates is left unmarked, with all other marks from the reference. The density against reference marks is the average of $N$ independent mean-one factors bounded by $1/v$ for any fixed allocation. Hence conditional divergence is $O(1/N)$, vanishing in expectation.

For the stable comparison draw all ordinary groups conditioned on parity $b$ and attach the same ordinary tags. For $b=0$ give the actual sum of forced residues. For $b=1$ subtract the residue of a uniformly sampled forced group from that sum. These are pre-channel rules on stable inputs. Before the sum and marks, the random implementation given $b$ has density against the stable one proportional to the number of singleton groups for $b=0$, or the number of forced groups for $b=1$. This follows by summing the possible exceptional indices, as in B86, with tags included. The relative variances vanish by pairwise independence. Given the reports and tags the sum has exactly the same conditional law in each comparison, and marks cost $o(1)$ by the preceding paragraph. Thus the joint comparison holds in KL from random to stable. In particular the stable choices also hide the bit from $(V,W)$ in variation.

The construction is an abstract extra observation. A guard with deterministic reports encoding these tags would itself incur loss. Even ignoring that cost there is a [conditional input imbalance](TAG_COST.md) on the body.
