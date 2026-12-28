# Charging forced empty pairs to the physical projection

[B79](PARITY_FLAGS.md) and [G23](G23-REVIEW.md) hide parity by making most of the small tests deterministic at each word. B81 shows why passing posterior tests can miss the original projection. We retain that projection here. The choice of which pair is responsible for a deterministic test may depend on the word.

## Setting

Write $Y$ for all observed reports of the original pivot channel on a physical heptagon code of length $n$ with any input law on $X$. Fix the pivots. Unobserved positions are allowed. Put $G=n\log T-H(X)-D(P_Y\Vert\mu)$ as in [SILENCE](SILENCE.md) at $K=0$. All logs are natural.

A pair is empty if both its reports are silent. A gate on four sites fires when **at least one** of its two disjoint pairs is empty. A single-pair gate just tests emptiness. A one-site gate tests silence, forced exactly on interiors. A gate is forced on a word when it fires with probability one, equivalently some pair consists entirely of interiors $2,3,4,5$. This uses independent reports and disjoint pairs. A variable gate can give either result at the word.

Let $J=J(X)$ be any finite side variable. For each value choose a family of disjoint gates. Write $N$ and $M$ for the expected numbers of forced and variable gates. Then
$$
 \boxed{0.0004\,N\le G+H(J)+\Phi(N,M),\qquad
 \Phi(a,b)=(a+b)h_2(b/(a+b)).} \tag{1}
$$
Use $\Phi(0,0)=0$. The perspective $\Phi$ is increasing in both arguments, concave, homogeneous and superadditive. Thus $G+H(J)=O(k)$ and $M=O(k)$ imply $N=O(k)$ regardless of the total number of gates, since $\Phi(N,M)/N\to0$ when $M/N\to0$.

## A two-letter cost inside four sites

Given a label $L$ sampled from $X$ alone, the channel is unchanged at each label. The divergence and entropy chain rules give
$$
 \mathbb E G_L=G+I(X;L\mid Y).
$$
Take $L$ to contain $J$, the set of forced gates, and one forced pair at each such gate, with independent fair choices on ties. At a fixed label all chosen pairs use only interiors. Each such position admits a representation with its silent projection multiplied by $\sqrt{s/2}$, where $s=T-1$. Use a common unit vector for 2 and 3 and an orthogonal one for 4 and 5, with their normalized sum as silence direction and a separate report direction. This preserves all required separations.

At the other pair of a forced four-site gate use the following representation. Each projected letter row $(w,(1-w)/\sqrt s)$ is multiplied by $d_a$, where $w$ is its report probability and
$$
 d_0=1,\qquad d_1=d_6=1.02,\qquad d_2=d_3=d_4=d_5=0.98735.
$$
For the six path letters take unit diagonal and only the five successive edge entries
$$
 (0.556295,0.479376,0.666976,0.479376,0.556295).
$$
Subtract the Gram of the scaled projected rows. The residual is positive definite by the [rational certificate](checks/gates.py). Realize it in perpendicular directions and adjoin zero as the unit report vector. Its required orthogonalities hold since the interior rows have no report component.

All other positions use the original vectors. Tensor products are orthonormal on each conditioned code. Bessel and Jensen as in [JOINT_TILT](JOINT_TILT.md) lower-bound $G_L$ by the expected sum of twice the log overlap multipliers. Each chosen pair contributes $2\log(s/2)$. The opposite pair, if present, contributes $2\log(d_a d_b)$.

## What it costs to specify the pair

The forced set is contained in the fired set known given $J,Y$. At fixed $J,Y$ apply entropy subadditivity to the $b$ indicators of being forced among observed firings. Concavity gives a bound of $b h_2(a/b)$ for conditional mean forced count $a$, with zero cost if $b=0$. Average and use perspective concavity. The expected excess firings are at most $M$. Thus the set costs at most $\Phi(N,M)$.

If just one pair of a forced gate is empty in the reports the choice is known. Otherwise the entropy is at most $\log2$. If both pairs are forced the same $\log2$ is subtracted in the entropy given the word. Thus the remaining mutual information is at most the sum over forced four-site gates of expected charges $c(a,b)$ for the opposite pair:
- zero if it includes the zero letter, or both letters are interiors,
- $v^l\log2$ if there are $l\ge1$ endpoints and all other letters are interiors, with $v=1-u$.

This uses the original channel given the word. The label and tie coins never inspect the reports. The rational check gives
$$
 2\log(s/2)+2\log(d_a d_b)-c(a,b)>0.00049
$$
for every opposite pair. The tightest case is an endpoint and an interior. Without the tilt its margin would be negative. A single-pair or one-site gate has no choice cost or opposite pair. A forced one-site gate gains $\log(s/2)>0.14$. Subtracting the information cost and paying $H(J)$ proves (1). The constants and representations are heptagon-specific.
