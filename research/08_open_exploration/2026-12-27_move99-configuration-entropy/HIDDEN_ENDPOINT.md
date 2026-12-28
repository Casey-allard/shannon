# B86 · A persistent decision with changing silent positions

[B85](G25-REVIEW.md) hides an address on failure but gives away stable interiors on success. [G27](G27-REVIEW.md) freezes the report in class 1. Here even in class 1 fresh observations can keep changing the silent sites. A signed correction from independent review makes decoding exact.

These uniform separated codes satisfy the [five distribution tests](G23.md) on designated rows. The [conditional walk and fixed block tests](HIDDEN_TESTS.md) hold on the body as specified there. The appended guards are outside the scope of those site tests. The projection loss is large. [Forcing reports](REPORT_GAIN.md) also exposes a cost within the body when the guards are silent.

## A free group that always has some silence

Write $p=1/T=(1+2u)/7$, $v=1-u$, and let $\Pi$ be uniform on the seven letters in order from zero. Define
$$
 \delta=\tfrac17(1,1,-v(1+u),uv,uv,-v(1+u),1),\qquad
 P_0=\frac{\Pi^{\otimes m}-\delta^{\otimes m}}{1-p^m}.
$$
Here $m$ is the group width. The signed mass has total $p$ and absolute entries bounded by $\Pi$. Thus $P_0$ is a probability, vanishing on words with no interior. Put $P_1$ on the single all-zero word.

For each of the three [mark choices](THINNING.md), $\delta$ maps under the joint report and mark channel to mass $p$ on a report alone. The marked contribution cancels since $-v(1+u)u/(1+u)+uv=0$ for the central choice and $-v(1+u)u+uv(1+u)=0$ for either pivot. The uniform law gives report probability $p$ and the reference mark law on silence. Thus $P_0$ gives precisely the uniform-input output law conditioned on at least one silence. The AND of the reports always equals the group type. This holds for every fixed allocation of mark types.

## Two implementations of a bit

Take $n=\lfloor T^m/\sqrt m\rfloor$ groups. Decode a bit by XOR of the $n$ ANDs.

* For a stable bit $b$, draw a fair mask $Z$ conditioned on XOR $b$ and use independent $P_{Z_i}$ inputs.
* For a random bit, choose a uniform exceptional index $i$ and use fair mask bits on the others conditioned on even parity. At $i$ use zeros except one equiprobable endpoint at a uniform site. Its report is the decoded $b$, Bernoulli $u$ at every fixed input. Set the virtual $Z_i=b$.

Compare the random implementation given $b$ with the stable implementation of $b$, considering $(Z,U,V)$ after integrating out the exceptional index. Under the stable law, the density ratio is
$$
 \frac1n\sum_{i=1}^n 2\,\mathbf1_{\{Z_i=b\}}\frac{dQ_{i,b}}{dR_{i,b}}(U_i,V_i),
$$
where $R$ denotes ordinary group outputs of that type and $Q$ the exceptional output given $b$. The summands have mean one and are pairwise independent for $n\ge3$. At $b=1$ the derivative inside the sum is one. At $b=0$ the exceptional group has one uniform silence and no marks. Each possible string has ordinary probability at least $p^{m-1}(1-p)v/(1-p^m)$. Consequently the chi-squared divergence is $O(1/n+T^m/(mn))=O(m^{-1/2})$. This is where the unknown position within the group matters.

Marks alone hide a stable bit. For any group the probability of no marks under $P_0$ is at least
$$
 a_m=\frac{[1-u(1-p)]^m-p^m}{1-p^m}.
$$
The mark law under $P_1$ is a point mass there. The difference between the two parity-conditioned product mixtures is $2^{1-n}$ times the tensor of the single-group differences, up to sign. The total variation distance is at most $(1-a_m)^n$, tending to zero faster than any inverse power of $m$ since $1-u(1-p)>p$.

## Wiring the bits

Use $h=2\lceil\log m\rceil$ four-bit blocks. The path letter is uniform on the six nonzeros with reflected class $C$. As in [G23](G23-REVIEW.md), $t=1$ if each of the two consecutive pairs of bits is nonempty. A background block picks $t$ fairly, then its string uniformly given $t$, using stable bits. The flag $F$ is the XOR of all $t$.

1. Class 1 uses backgrounds conditioned on odd parity.
2. Class 2 chooses a uniform block with two random bits followed by stable 1 and 0. The remaining backgrounds have odd parity.
3. Class 3 chooses a uniform block with four random bits. The remaining backgrounds have even parity.

All random bits use independent channels. At every fixed input the success probabilities are exactly $\pi=(1,v^2,(1-v^2)^2)$. Conditional on $C,F$, the decoded block law has divergence $O(1/h)$ from backgrounds conditioned on $F$, by the pairwise independent likelihood average of G23. For the outputs given the decoded bits compare with stable implementations everywhere. Even revealing the outer exceptional block for this comparison costs at most $O(m^{-1/2})$ in conditional divergence by the preceding calculation on at most four bits. The exceptional **group** remains hidden. By the chain rule the total divergence given $C,F$ against the common background reference conditioned on $F$ is $o(1)$.

Thus $I(C;U\mid F)=o(1)$ and $\mathbb E D(P_{V\mid U,C}\Vert R_U)=o(1)$ since reference marks given reports are exact. The stable-bit mark estimate and a product coupling over $4h$ bits show that the reference marks hide $F$. By Pinsker and conditional entropy continuity on the finite $(C,F)$ alphabet, $I(C,F;V)=o(1)$. These estimates include the class-side divergence by the exact pair law. The actual posterior $P(C=1\mid U)$ differs from $F/\sum_c\pi_c$ by $o(1)$ in mean. Thresholding at half that positive level changes the flag with probability $o(1)$. For this threshold use the [corrected laws](PRODUCT_FLAGS.md) by finite alphabet continuity on their allowed supports. Exact word-side probabilities apply to the circuit flag.

## Uniform separated inputs

Round $P_0$ on its support to rational probabilities with common denominator $\exp(O(m))$ and uniform relative error at most $e^{-10m}$. This is possible by rounding counts and distributing the remainder since every positive atom is at least $(1-v(1+u))7^{-m}$. The whole row density changes by a factor $1+O(hn e^{-10m})$. This preserves the estimates by continuity on $O(hnm)$ bits with reference log costs $O(hnm)$ on the support. No support or decoded bit changes.

Use uniform labels realizing all pre-channel choices, including dummy draws even in unused groups. Then $\log N=\Theta(hnm)$ per row. Attach the equal bins of silent interior guards of [G23](G23-REVIEW.md) of length $L=\lceil\log N/\log1.08\rceil$. They give separation, identify the label and add exponentially little conditional mark divergence. Repeat independently for $k$ rows. All five tests now hold with $o(k)$ errors. The guard loss alone gives the lower bound $L\log(s/1.6)-\log N-o(1)$ per row on the full gap since the cross entropy budget off the guards is nonnegative. Hence the loss is linear in the total length. These codes challenge a specific implication about observations. They do not approach the theta rate.
