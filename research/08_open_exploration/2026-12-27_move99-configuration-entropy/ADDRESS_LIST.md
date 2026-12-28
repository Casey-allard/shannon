# A necessary prediction test for extra observations

Consider the single random bit in [B86](HIDDEN_ENDPOINT.md). Let $I$ be the exceptional group, $J$ the exceptional site in it, $A=(I,J)$ and $b$ its report. Use $Y$ for the body reports and $W$ for all other observations. Given the input, these others are independent of the body channel. The XOR of group ANDs equals $b$. Any physical realization may have extra unobserved positions. All logarithms are natural.

[REPORT_GAIN](REPORT_GAIN.md) requires a decrease in address entropy when increasing the report probability. B86 illustrates why counting the length or entropy of the extra observations is insufficient. Here we test their ability to name the missing site **without seeing it**.

For each group $i$ form a distribution
$$
 f_i(j)=P(J=j\mid I=i,Y_{-i},W).
$$
This can be the full observer's posterior for the site if $i$ is the exceptional group and it reports. The conditional probability of $b$ is constant at every word, so the distribution uses neither $b$ nor group $i$'s reports. At null arguments use any distribution. On $b=0$ let $\mathcal S$ be the groups with exactly one silence and $j_i$ that silent site. Set
$$
 D_*=\sum_{i\in\mathcal S\setminus\{I\}} f_i(j_i),\qquad
 H_a=H(A\mid Y,W,b=a).
$$
Then
$$
 H_0-H_1\le \mathbb E[\log(f_I(J)+D_*)\mid b=0]
             -H(I\mid Y,W,b=1). \tag{1}
$$
Indeed use the probability vector proportional to $f_i(j_i)$ on the singleton silences as a code for $I$ on $b=0$. The actual address has positive weight almost surely. Its expected negative log weight before normalization is exactly $H(J\mid I,Y_{-I},W)$ (with the missing index specified). This same term occurs in $H_1$ and $H_0$ needs no further site entropy. Subtract.

Under a replacement probability $q$ the conditional address entropy is $(1-q)H_0+qH_1$. Thus for any $q>u$, (1) and the partial change in REPORT_GAIN give
$$
 g\ge (q-u)\big[H(I\mid Y,W,b=1)-\mathbb E(\log(1+D_*)\mid b=0)\big]
       +\lambda-D_{\rm bin}(q\Vert\beta).
$$
In particular at negligible loss the expected log term must exceed the group entropy on a report by at least $\lambda/(\beta-u)-o(1)>0.56-o(1)$.

## Uniform decoys fail

Suppose that for each ordinary group, conditional on its being a singleton silence, the other reports and $W$ (and $b=0$), the silent position has maximum probability at most $a_m/m$, with $a_m=o(\sqrt m)$. The condition allows additional conditioning on the exceptional address and masks if the bound still holds. It is automatic with $a_m=1$ when $W$ uses only the masks, the exceptional address and permutation-invariant summaries of ordinary inputs, with independent randomness. Even revealing all other groups' internal details in a separate prediction for each omitted group does not affect that group's symmetry.

The ordinary count of singleton silences has mean
$$
 (n-1)\frac{m s p^m}{2(1-p^m)}\sim s\sqrt m/2.
$$
Consequently $\mathbb E(D_*\mid b=0)=O(a_m/\sqrt m)=o(1)$ by conditioning before evaluating the scores. This forces $g\ge\lambda-o(1)$, regardless of the size of the extra alphabet.

## Several addresses, with correlated side information

Take $k$ separate bodies of this form, possibly dependent, and change all $k$ exception probabilities from $u$ to $q$. Telescope the **joint address entropy** one body at a time. In each step include all other bodies' reports, at their current settings, in $W$. Given the current address $A$, that body's exceptional group reports are deterministic given $b$, and the joint law of all addresses, $Y_{-I}$ and $W$ is independent of $b$. Hence the entropy of the other addresses conditional on $A,Y,W,b$ is identical at $b=0,1$. By the chain rule the joint entropy difference in this step is precisely $(q-u)(H_1-H_0)$ for the current body. No other addresses need to be supplied to the predictor.

Use REPORT_GAIN once on the whole set of selected endpoints, so the initial loss is paid just once. If the decoy condition holds in each step in the corresponding mixed observation law, the result at $q=\beta$ is $g\ge (\lambda-o(1))k$. The uniform case holds for independent bodies and extra observations depending jointly on masks, exceptional addresses and permutation-invariant summaries within ordinary groups. The argument also permits unequal bounds whose resulting expected log terms sum to $o(k)$.

[Tagged groups](TAGGED_GROUPS.md) show exactly where the uniform-decoy premise can break.
