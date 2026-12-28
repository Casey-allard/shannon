# G19 review and corrections

[Gemini's assignment](G19.md) returned via agy. The gap claims below have been recomputed. [Replay](checks/flags.py).

## An exterior projection that cannot help

Let $E$ be the actual exterior word. Since $Z,E,V$ form a Markov chain in that order, the entropy chain rule gives
$$
 g_+=d\log T-H(E)-D(P_V\Vert\mu_d)
 +\mathbb E_E g(B_E)+I(Z;E\mid V)
$$
where $B_E$ is the path fiber at that exterior. Each fiber costs at least $\gamma m$ by [TERMINAL](TERMINAL.md). When the exterior projection itself is independent, its term is nonnegative by the arbitrary-prior exterior projection inequality in [RANDOM_PIVOT](RANDOM_PIVOT.md). Escape thus requires confusable distinct exterior words.

More quantitatively, let $L$ be any randomized independent-set label containing $E$, generated from $E$ alone. Conditioning on it in the exterior term costs $I(E;L\mid V)$. Thus
$$
 g_+\ge\gamma m+I(Z;E\mid V)-I(E;L\mid V).
$$
This extends Gemini's observation to covers. In particular an exterior projection colorable with $e^{o(m)}$ colors cannot suffice.

## A small physical adversary

Gemini supplied this independent set on one path and one ordinary site.
$$
 10,\ 60,\ 31,\ 46,\ 52,\ 23,\ 54,\ 25.
$$
For uniform input the nonzero probabilities of $(Z,V)$ at $11,01,00$ are $u/4,1/4,(3-u)/4$. Hence $g_+\approx0.07979035$ per copy. In independent products the active flag is $V$ for any admissible outside subset, with conditional entropy $h_2(u)/4$ per copy given the word and path reports. The active posterior endpoint probability is $1/(1+u)$, different from $p/u$.

For the stronger example give the first two words combined mass $\alpha=p^2/u$, the next two $\beta=p(u-p)/u^2$, and the last four $\xi=1-\alpha-\beta$, uniform within groups. Gemini wrote $1-p/u$ for the last expression, which is incorrect. This gives $P(V=1)=p$ and the target endpoint posterior $p/u$ at a report and zero otherwise.

Use uniform words in a type class approaching these probabilities with bounded rounding errors. The posterior assertion here is asymptotic, since observing other positions can shift a finite-type posterior. To verify it, the type-class input has divergence $O(\log m)$ from the iid input with these masses by the multinomial formula. The same bound holds for all observations by data processing, giving
$$
 g_+/m\to 2\log T-H(\text{eight masses})+(1-p)\log(1-p)=0.09283837\ldots .
$$
For a random omitted block $J$ with $j\gg\log m$, pass the same divergence bound to $(X_J,V,Z_{J^c})$. The iid comparison law given the reports has product posterior on $J$ depending only on the corresponding $V_i$. By the divergence chain rule the sum of conditional marginal divergences there is $O(\log m)$ in expectation. Thus on average the actual threshold flag differs from $V_i$ with probability $o(1)$. Use these outside sets separately for each tested position and fix choices attaining vanishing mean error. Error-pattern entropy gives $H(F\mid X,Z)/m\to\beta h_2(u)=0.170495\ldots$.

So variance, linear entropy and the two posterior values are compatible with a positive cost. These examples fail the newer [wordwise law](RESAMPLING.md). The proposed scalar feasibility window for clique sizes does not prove any need for near-full $T^d$ exterior codes. In particular the divergence term can compensate for deterministic exterior zeros. No such necessity is used here.
