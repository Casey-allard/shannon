# A path code realizing the original prediction tests

[Gemini G18](G18.md) returned via agy with a counterexample to using just the three necessary conditions from [PREDICTION](PREDICTION.md). They coexist on physical words of lower rate. We give the argument with a direct sampling proof in place of a general channel resolvability theorem. The [terminal block theorem](TERMINAL.md), derived independently, resolves the gap question left open in the response.

Put $q=1/(1+u)$ and $\lambda=(1+u)/3$. Use symmetric probability laws $\nu_0,\nu_1$ on the path whose pair masses on $(16,25,34)$, splitting each mass equally between its two letters, are
$$
 (0,1-u^2,u^2),\qquad(q,0,1-q).
$$
Both lie in the span of the constant and $\cos(6\pi j/7)$, by substitution using $u^3-2u^2-u+1=0$. Their mixture with weights $1-\lambda,\lambda$ is uniform.

Use one marker 1 or 6 to distinguish the branches, followed by a seed in $\{2,5\}^r$ with $r=\lfloor\sqrt m\rfloor$, and then $m$ payload letters. Different branches and different seeds are always separated. Neither the marker report nor the seed reports convey any information about the branch or seed.

* Branch zero uses all binary strings on one of the pairs $24,35,25$ chosen by the seed. Allocate the $2^r$ seeds in proportions tending to $u^2,u^2,1-2u^2$. Every payload report is zero and the marginal letter law tends to $\nu_0$.
* Branch one uses the same payload code for each seed. Draw $\lfloor2^m\lambda/(1-\lambda)\rfloor$ independent strings from $\nu_1^{\otimes m}$. Discard collisions of their signatures using the three classes $1,34,6$. Distinct signatures imply separation on this support. The expected discarded fraction is at most the sample count times $(q^2/2+(1-q)^2)^m$, exponentially small since the base is below $1/2$.

For each $i$ consider the distribution of $(X_i,Z_{-i})$ on payload letters and reports when using a uniform sample index before discards. Its mean is the product of $\nu_1$ and independent Bernoulli $u q$ on the remaining positions. For each outcome of mean probability $a$ the variance of its empirical probability is at most $a/N$, $N$ the sample count, since the individual probabilities lie in $[0,1]$. The mean distribution has a typical set of size at most $4\exp((m-1)(h(uq)+\epsilon))$ with exponentially small tail, by binomial concentration. Choose $h(uq)+\epsilon<\log2$. By Cauchy–Schwarz the expected sum of absolute errors on that set is at most the square root of its size divided by $\sqrt N$. Outside it the expected sum is at most twice the tail. Sum over $i$ and add the discarded fraction. There is a sample with all these errors exponentially small. Removing the colliding indices changes total variation by at most the discarded fraction.

Thus in branch one, conditioning a payload letter on **any subset** of the other reports leaves its law close to $\nu_1$ in mean total variation. In branch zero the analogous assertion is immediate. The combined conditional law is therefore close in mean to a history-dependent mixture in the required span for every fixed reveal order. The unconditional branch-one proportion tends to $\lambda$, giving uniform marginals on the payload. Overhead is sublinear.

With length $M=m+r+1$, the output entropy rate tends to $\lambda h(uq)$ by the product approximation and the one-bit branch cost. The normalized sum of predictive informations tends to $h(u/3)-\lambda h(uq)\simeq0.141128$ nats, above the threshold. But $\log |B|/M\to\log2$ and
$$
 g(B)/M\to(1-u/3)\log(T-1)+\lambda h(uq)-\log2\simeq0.329665 .
$$
This is consistent with a uniform gap. It explains why conditioning on a whole block and using the simultaneous code-size constraint mattered. A conditional cosine calculation alone allows the mixture.
