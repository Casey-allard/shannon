# The cost of the announced tags

The extra observations of [B87](TAGGED_GROUPS.md) can pass the endpoint entropy comparison. A different test detects the input imbalance they introduce if the announcements are common to the word and the observer. This is a statement about a **physical** realization with the specified joint law, including the announced information. The abstract kernel alone need not be a report channel.

Let $L$ be any label, and $X,Y$ the complete input and observations. By [SELECTORS](SELECTORS.md) and [JOINT_TILT](JOINT_TILT.md) the slack available after conditioning is
$$
 g+I(X;L\mid Y)+I(Y;L\mid X)\le g+H(L\mid Y)+H(L\mid X).
$$
For any announced selection of one site per group based on $L$, this budget is at least a fixed positive constant times
$$
 \frac{1}{n}\left(\mathbb E\sum_i f(X_{i,L_i})\right)^2,\qquad
 f(x)=\mathbf1_{\rm endpoint}(x)-\tfrac13\mathbf1_{x\ne0}. \tag{1}
$$
To see this, at every conditional label and selected site the nonzero mass times the divergence from the uniform path controls the square of the conditional mean of $f$ by Pinsker. Sum and apply Cauchy–Schwarz. Selection may include an independent random choice given the label, by averaging the per-site bounds. Both conditional information costs vanish when the label is known to both sides. Auxiliary input randomness is allowed when it is encoded by the full word.

For the uniform tags of TAGGED_GROUPS let $D=(1-p)d^{m-1}$ be the mass of $B_j$, where $d=(3+2u)/7$. Write $f_M$ for the expectation of $f$ under a normalized measure $M$. At the announced site in an ordinary free group,
$$
 \mathbb E f(X_L)=O(p^{m-1})+
 \frac{(m-1)D}{1-p^m}(f_\eta-f_R).
$$
Indeed the uniform-tag part gives the unconditioned marginal up to subtraction of the average $B_i$. Add back the selected $B_j$. Here $f_\eta=-1/3$, $f_R>0$. Forced groups contribute zero and the single exception contributes at most one. The total expectation is negative of order $nm d^{m-1}$. Hence
$$
 g+H(L\mid Y)+H(L\mid X)\ \ge\ \Omega(nm^2 d^{2m})
$$
for the tag vector, diverging exponentially since $Td^2>1$. This also applies with arbitrarily informative additional reports preserving these common tags.

For [G28](G28-REVIEW.md) select a uniformly random site from the indicated bucket of each non-null ordinary tag, skipping the nulls and forced groups. At the selected site the expectation given a non-null free tag is $f_R+(f_\eta-f_R)/|\text{bucket}|$, bounded away from zero in the positive direction. Expected non-null free count is of order $nm d^{m-1}$. One exceptional group changes the expectation by at most one, and Cauchy–Schwarz with $n$ slots still applies. Thus this version also has an exponential bill for common announcements.

For multiple copies the estimate adds by applying the same inequality to all sites with disjoint selections. It does not exclude a guard that is noisy at the word, and [balancing the tags](BALANCED_TAGS.md) defeats even this test for a common label.
