# A physical code approaching both conditional flag laws

[Gemini's eight-word example](G19-REVIEW.md) misses the resampling law. This construction from independent Codex review realizes the stronger [product experiment](PRODUCT_FLAGS.md) in the limit. It has a large gap. It rules out disproving that experiment from channel support and separation alone.

## One path coordinate

Use $N$ exterior blocks of two bits and $N$ of four. A two-bit test accepts $00$. A four-bit test accepts if both consecutive pairs are nonempty. Let $F$ be the parity of the $2N$ tests. For independent Bernoulli $u$ noise their acceptance probabilities are
$$
 (1-u)^2=1-r,\qquad (1-(1-u)^2)^2=1-b.
$$
These follow from $u^3-2u^2-u+1=0$ and $r=1/u-1$. Choose the path letter uniformly, and use these exterior inputs.

* For class 2 choose one of the two-bit blocks uniformly. For class 3 choose one of the four-bit blocks uniformly. Set its symbols to 1 so the reports are noisy. Fill all remaining bits uniformly among assignments with even parity of the remaining tests. Implement a fixed report one by symbol 0 and a fixed report zero by symbol 2.
* For endpoints use uniform fixed assignments with odd parity.

All choices before channel noise have rational probabilities. Duplicate them to common multiplicities to obtain $M$ equally likely labels. Append a distinct string of $g=\lceil\log_2 M\rceil$ guard symbols in $\{2,4\}$ to each label. All guards are silent and every pair is separated there. Thus we have a genuine uniform code. At **each fixed word** the parity has probability $\pi_c$ of being one, since only the chosen block is random.

## What the full observation reveals

Conditional on class $c$ and a possible parity $f$, the report string apart from guards approaches uniform on that parity in total variation. This is exact for endpoints. For either interior class and a fixed choice of noisy block $i$, the probability at a string of parity $f$ is proportional to $w_f(y_i)$, the probability of its block pattern under the noisy law conditioned on local test result $f$ (zero if the test fails to equal $f$). The remaining assignment then automatically has even parity. All indices of that type have the same normalizer. Averaging, the density relative to uniform on parity $f$ is proportional to
$$
 N^{-1}\sum_{i=1}^N w_f(y_i).
$$
Under unrestricted uniform bits this tends in mean square to $2^{-l}$ for block width $l$. The parity event has probability tending to $1/2$ because the expectation of its sign factors into powers of numbers of modulus less than one. The same convergence thus holds under the conditioned uniform law. Normalizing proves the claim.

Consequently the posterior class vector given the full exterior tends in mean to $q^F$. In particular the posterior endpoint probability approaches zero or $p/u$, since $q^1_1=1/(3\rho)=p/u$. Thresholding therefore disagrees with parity with vanishing probability. Independent products as $N\to\infty$ preserve the per-site conclusions including the conditional divergences after correcting inactive endpoints. Indeed the corrected laws have finite reference support bounded away from zero there, and both the channel and the posterior factor across copies. Other path reports add no information. This example produces nontrivial resampling even when all path reports stay fixed.

## The price

Every silent guard incurs a cost $\log s$ after the divergence credit. Each other coordinate has nonnegative cost before subtracting input entropy, since every reference bit has probability at least $1/T$. Thus
$$
 g_+\ge g\log s-\log M\ge g\log(s/2).
$$
The guards alone make the gap grow per path position. The exterior projection is itself independent, so [G19's obstruction](G19-REVIEW.md) also applies. Nothing here gives a small-gap code.
