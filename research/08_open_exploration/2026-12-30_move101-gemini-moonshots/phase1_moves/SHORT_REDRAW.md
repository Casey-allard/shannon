# What it costs to remove long conflicts

The [quadratic corner score](CORNER_DECODER.md#uniform-pools-suffice-even-at-fixed-exponent)
charged a length-dependent factor at every fixed exponent.
[Far-pair mass](ADAPTIVE_GAIN.md#a-test-using-only-far-pairs)
charged the full volume of a short ball. Here we charge only
the entropy actually attainable on short pairs in the given pool.
The key is to redraw a rival given **both** the input word and
the shared corner. This changes the coupling whose displacement
we measure.

## Unrestricted short-range transfer without additive error

Let $A \subseteq \mathbb{Z}_7^n$ be nonempty, let $p$ be the uniform distribution on $A$, and let $C(A) = N_4(1_A)/|A|$. Write $J$ for the maximum of $H(Y \mid X)$ over couplings of $p$ with itself supported on closed confusable pairs $x - y \in \{-1, 0, 1\}^n$, and write $J_{\mathrm{short}}$ for the corresponding maximum restricted to pairs with $d_H(X, Y) < \delta n$, which includes the diagonal. For every $\delta \in (0, 1]$, every $n \ge 1$, and every nonempty $A \subseteq \mathbb{Z}_7^n$,
$$
 J - J_{\mathrm{short}} \le K_\delta \log C(A),
 \qquad
 K_\delta = 3 + \frac{4\log 42}{\delta\log 2},
$$
and consequently
$$
 |A| \le \alpha(A) \exp(J_{\mathrm{short}})\, C(A)^{K_\delta},
$$
where $\alpha(A)$ is the independence number of the confusability graph induced on $A$.

### Proof

If $A$ contains no confusable pair of distinct words, then every confusable coupling of $p$ with itself is supported on the diagonal, so $J = J_{\mathrm{short}} = 0$ and the claim holds trivially since $C(A) \ge 1$. Assume therefore that $A$ contains at least one confusable pair of distinct words.

Choose an optimal coupling $(X, Y)$ of $p$ with itself on closed confusable pairs achieving $H(Y \mid X) = J$. By concavity of $Q \mapsto H_Q(Y \mid X)$ and symmetry of the confusability relation, we may take $(X, Y)$ to be symmetric. Conditional on $(X, Y)$, draw $E$ uniformly from the nonempty box intersection $(X + \{0, 1\}^n) \cap (Y + \{0, 1\}^n)$, and set $I = I(Y; E \mid X)$. Applying the nested entropy variational bound for $N_4(1_A)$ with $r(e) = \mathbb{P}(E = e)$ and $q_e(u, w) = \mathbb{P}(E - X = u,\, E - Y = w \mid E = e)$ yields
$$
 \log N_4(1_A)
 \ge \frac{1}{2} H(E) + \frac{1}{2} H(X, Y, E) - n\log 2 + (\log 2)\mathbb{E} d_H(X, Y).
$$
Here $H(X, Y, E) = \log |A| + J + (n - \mathbb{E} d_H(X, Y))\log 2$ and $H(E \mid X) = (n - \mathbb{E} d_H(X, Y))\log 2 + I$. An independent redraw of $X$ given $E$ forms a confusable coupling of $p$ with itself, so $H(X \mid E) \le J$, and therefore $H(E) \ge \log |A| + (n - \mathbb{E} d_H(X, Y))\log 2 + I - J$. Averaging the two expressions gives $\log N_4(1_A) \ge \log |A| + I/2$, which rearranges to
$$
 I \le 2\log C(A).
$$

Conditional on $(X, E)$, draw $Y'$ independently from the conditional law of $Y$ given $(X, E)$. Then $(X, E, Y')$ has the same law as $(X, E, Y)$, and $R = (Y, Y')$ is a symmetric coupling of $p$ with itself supported on closed confusable pairs since $Y - Y' = (E - Y') - (E - Y) \in \{-1, 0, 1\}^n$. Conditional independence of $Y$ and $Y'$ given $(X, E)$ gives $H(Y' \mid X, Y, E) = H(Y' \mid X, E) = H(Y \mid X, E) = J - I$, so
$$
 J - I + I(Y'; E \mid X, Y)
 = H(Y' \mid X, Y)
 \le H(Y' \mid Y)
 \le J,
$$
where the final inequality holds because $R$ is a valid confusable coupling. In particular, $I(Y'; E \mid X, Y) \le I$.

To lower-bound $I(Y'; E \mid X, Y)$, observe that conditional on $(X, Y, Y')$, the corner $E$ lies in the triple box intersection $(X + \{0, 1\}^n) \cap (Y + \{0, 1\}^n) \cap (Y' + \{0, 1\}^n)$. In each coordinate $i \in [n]$, the three symbols $X_i, Y_i, Y'_i$ are either all equal, in which case the coordinate intersection has size $2$ and $1_{X_i \ne Y_i} + 1_{X_i \ne Y'_i} + 1_{Y_i \ne Y'_i} = 0$, or they take two adjacent values in $\mathbb{Z}_7$, in which case the coordinate intersection has size $1$ and $1_{X_i \ne Y_i} + 1_{X_i \ne Y'_i} + 1_{Y_i \ne Y'_i} = 2$. Multiplying over coordinates shows that the triple box intersection has cardinality $2^{n - \frac{1}{2}(d_H(X, Y) + d_H(X, Y') + d_H(Y, Y'))}$, so
$$
 H(E \mid X, Y, Y')
 \le \left(n - \frac{1}{2}\mathbb{E}\bigl[d_H(X, Y) + d_H(X, Y') + d_H(Y, Y')\bigr]\right)\log 2.
$$
Since $\mathbb{E} d_H(X, Y') = \mathbb{E} d_H(X, Y)$ and $H(E \mid X, Y) = (n - \mathbb{E} d_H(X, Y))\log 2$, subtracting yields
$$
 \frac{\log 2}{2}\,\mathbb{E} d_H(Y, Y')
 \le I(Y'; E \mid X, Y)
 \le I.
$$
Let $F = 1_{\{d_H(Y, Y') \ge \delta n\}}$ and $q = \mathbb{P}(F = 1)$. By Markov's inequality,
$$
 q \le \frac{\mathbb{E} d_H(Y, Y')}{\delta n} \le \frac{2I}{\delta n\log 2}.
$$

Define $(\tilde{Y}, \tilde{Y}')$ to equal $(Y, Y')$ when $F = 0$ and $(Y, Y)$ when $F = 1$. Clearly $\tilde{Y} = Y \sim p$, and symmetry of $R$ implies that for every $z \in A$,
$$
 \mathbb{P}(\tilde{Y}' = z)
 = \mathbb{P}(Y' = z,\, F = 0) + \mathbb{P}(Y = z,\, F = 1)
 = \mathbb{P}(Y' = z,\, F = 0) + \mathbb{P}(Y' = z,\, F = 1)
 = p(z).
$$
Thus $(\tilde{Y}, \tilde{Y}')$ is a coupling of $p$ with itself supported on closed confusable pairs with $d_H(\tilde{Y}, \tilde{Y}') < \delta n$, so $H(\tilde{Y}' \mid \tilde{Y}) \le J_{\mathrm{short}}$. Because $\tilde{Y}' = Y'$ on $\{F = 0\}$, $\tilde{Y}' = Y$ on $\{F = 1\}$, and every word has at most $3^n$ confusable neighbors,
$$
 H(Y' \mid Y)
 \le H(F \mid Y) + (1 - q) H(Y' \mid Y, F = 0) + q H(Y' \mid Y, F = 1)
 \le h(q) + H(\tilde{Y}' \mid \tilde{Y}) + q n \log 3
 \le J_{\mathrm{short}} + h(q) + q n \log 3,
$$
where $h(q) = -q\log q - (1 - q)\log(1 - q)$. Combining this with $J - I \le H(Y' \mid Y)$ gives
$$
 J - J_{\mathrm{short}} \le I + h(q) + q n \log 3.
$$

To absorb $h(q)$ without an additive error, pick a confusable pair of distinct words in $A$ and a common corner $e \in \mathbb{Z}_7^n$ of their boxes. Its list size $k = \sum_{u \in \{0, 1\}^n} 1_A(e - u)$ satisfies $k \ge 2$, and every off-diagonal pair in $S_e(1_A)$ has $4^{d_H(u, w)} \ge 4$, so $S_e(1_A) \ge k + 4k(k - 1) = 4k^2 - 3k \ge (k + 1)^2$. Thus $\sqrt{S_e(1_A)} - k \ge 1$, while every other corner satisfies $\sqrt{S_{e'}(1_A)} \ge \sum_u 1_A(e' - u)$. Summing over $e' \in \mathbb{Z}_7^n$ yields $N_4(1_A) \ge |A| + 2^{-n}$, and since $|A| \le 7^n$,
$$
 C(A) \ge 1 + \frac{2^{-n}}{|A|} \ge 1 + 14^{-n},
 \qquad
 \log C(A) \ge 14^{-n}\log 2.
$$

The binary Gibbs inequality with weights $1,14^{-n}$ gives
$$
 h(q)\le qn\log14+\log(1+14^{-n})\le qn\log14+\log C(A).
$$
Consequently $J-J_{\mathrm{short}}\le 3\log C(A)+qn\log42$.
Apply the bound on q to finish.

Finally, the [hard-scaling dual](ADAPTIVE_GAIN.md#a-test-using-only-far-pairs) applied to the uniform distribution $p$ on $A$ gives $\log |A| - J = H(p) - J \le \log \alpha(A)$. Adding the transfer bound yields $\log |A| \le \log \alpha(A) + J_{\mathrm{short}} + K_\delta \log C(A)$, and exponentiating completes the proof.

## Exact rate test and the short-edge term

If all distinct confusable pairs have distance at least $\delta n$,
then $J_{\mathrm{short}}=0$. More generally it is at most the
mean log number of short closed neighbors, by conditioning on X.
For each fixed $0<\delta\le1$ the maximum over pools of
$$
 |A|\exp(-J_{\mathrm{short}})C(A)^{-K_\delta}
$$
equals $\alpha_n$ at **each length**. The inequality gives one
direction and a largest code attains it. Thus any pool gives a
certified lower bound without recovering a decoder. An upper
bound on this expression by $U^n$ for all pools and lengths gives
$\Theta(C_7)\le U$. Optimizing the expression remains open.

A short correction is necessary for the induced bound. In the binary
radius-one ball of length m, all $m+1$ words are mutually confusable,
yet every list has diameter at most two. Thus its cost is at most
four by bounding each summand under the root by 16. Products of r
copies have size $(m+1)^r$, independence number one, and cost at
most $4^r$. For any fixed power K take $m+1>4^K$.
This example has no implication against a bound with the ambient
independence number. It explains why high degree alone does not give
a universal power saving.

At the opposite extreme, if the closed graph is D-regular, uniform
neighbor choice attains $J=\log D$. Consequently a fixed exponential
degree and subexponential short neighborhoods imply exponential cost.
Neither conclusion requires a typical-list assumption.
