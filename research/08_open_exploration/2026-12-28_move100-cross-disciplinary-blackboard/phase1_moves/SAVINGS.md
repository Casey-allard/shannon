# What a missed 1% pair costs in the five-word count

[ENDPOINTS](ENDPOINTS.md) gives four thresholds on one ordered tuple. Merely averaging them would leave open whether the entire contribution hides on the three weakest pairs at theta. A short distance on one of these pairs forces a larger contribution per unit sampling probability. We prove this on the **same** samples by combining a surprise bound with a likelihood bound.

## Weighted lower bound

Let $E$ require at least 1% twos on each pair, and let $A$ be the applicable row of ENDPOINTS. Write $Z(B)$ for the [five-clique count](CLOSURE.md) restricted to an event $B$ on ordered codewords. Define
$$
 g_j=\max\left(\{0\}\cup\{\gamma_i:i<j,\ D_{ij}<.01 n\}\right),
 \qquad G=\sum_{j=2}^5 g_j.
$$
Use these prices in nats per coordinate. Dashes are zero prices for pairs that already pass on $A$.

| Profile | $\gamma_1$ | $\gamma_2$ | $\gamma_3$ | $\gamma_4$ |
|---|---:|---:|---:|---:|
| $R\ge3.25$ | — | .0178 | .0088 | .0069 |
| $R=\vartheta(C_7)$ | — | — | .0228 | .0161 |

For $R_n=|C|^{1/n}\to R$,
$$
 \boxed{\displaystyle
 \frac1{|C|}\sum_{\mathbf x\in A}e^{-nG(\mathbf x)}
 \prod_{s=1}^n W(\mathbf x_s)
 \ge L_*(R_n)^n e^{-o(n)}.} \tag{1}
$$
Thus with $\gamma$ the smallest positive price in the row,
$$
 Z(E)+e^{-n\gamma} Z(A\setminus E)
 \ge L_*(R_n)^n e^{-o(n)}. \tag{2}
$$
Indeed the part inside $E$ has weight one and the rest weight at most $e^{-n\gamma}$. If the 1% count is exponentially below the benchmark along a subsequence, the lower root on $A\setminus E$ there is at least $L_*(R)e^\gamma$. At theta this exceeds $0.0090874$ using $0.0089423476(1+.0161+.0161^2/2)$. This conditional alternative alone does not establish the benchmark at 1%. Nor does it contradict the [typical tree](SPLITS.md) calculation.

## Combining two tests on a single draw

Use [HISTORY](HISTORY.md). At target stage $i$ the history $H$ has $i-1$ words. Write $A_f,B_f$ for the two likelihood ratios called $A,B$ in equation (2) there. Let $a_n=\log(7/R_n)$ and take $a$ to be its limiting upper bound from the chosen profile. With $S=na_n-\ell_{HX}(Y)$ and $J=-\log Q(Y\mid H,F,U)$, the exact identity is
$$
\begin{aligned}
 (1-\beta)S+\beta J
 &= na_n-\ell_H(Y)+\log A_f+(1-\beta)\log B_f\\
 &\quad+\beta\Big(\sum_s -\log v_{h_s f_s}(y_s)-na_n\Big)
       +\log Q(U\mid H,F).
\end{aligned}
$$
The pin term is $o(n)$ with high probability. Take $0<\beta<1$. At the last node test $\log A_f$ with $r$ as before and test $\log B_f$ with a function $t$ satisfying for each possible pair
$$
 \sum_f b_h(f\mid x,y)\exp[(t_h(x,f)+t_h(y,f))/2]
 \le\exp[\zeta\mathbf1_{\rm two}(x,y)],\qquad \zeta\ge0 .
$$
By the same likelihood and swap argument $\log B_f\ge\sum_s t_{h_s}(y_s,f_s)-\zeta D-o(n)$ with high probability. On the left use (2) of ENDPOINTS to **upper** bound $J$ by $\lambda D+c C_0+dT+o(n)$. Move the center and full-site terms to the right. Consequently the last node uses the score $V_h(r_h+g_h)$, meaning expectation under the frame channel conditional on $y$, with
$$
 g_h(y,f)=(1-\beta)t_h(y,f)
 +\beta[-\log v_{hf}(y)-c\,\mathbf1_{\rm full\ center}-d\,\mathbf1_{\rm full}-a].
$$
Apply the earlier backwards inequalities with the prices $\mu_k$ of ENDPOINTS, using a fresh certificate for this test. If the minimum root value is $B_0$, this gives
$$
 (1-\beta)S+\big[(1-\beta)\zeta+\beta\lambda\big]D
 \ \ge\ n\Big(B_0+\sum_{k<i}\mu_k\rho_k\Big)-o(n).
$$
For $D<.01n$ subtract $.01n[(1-\beta)\zeta+\beta\lambda]$ and divide by $1-\beta$. The result is at least $n\gamma_i-o(n)$ by [interval replay](../checks/history.py). In [savings_dual.txt](../checks/savings_dual.txt) each prices row gives $\lambda,\beta$ in ordinary units, then $\zeta$ and the earlier $\mu_k$ in units $10^{-8}$. Final nodes store $r,t$ and internal nodes $r,g$ in the same order as HISTORY. The verifier charges $a$ once inside the final score and corrects every local log normalization before using the next node.

## Charging each later word only once

Fix $i<j$. Start with the first $j$ words of $Q_5$ and repeatedly remove the penultimate word until only the prefix through $i$ and word $j$ remain. At each removal the resulting tuple has the requisite earlier law. Equation (2) of HISTORY and the reciprocal likelihood bounds give, with high probability,
$$
 \ell_{X_{<j}}(X_j)\le\ell_{X_{\le i}}(X_j)+o(n).
$$
This comparison uses the actual and reference conditionals of the appropriate shorter law. The conditional log ratios are functions of the retained words, so the high-probability inequalities hold after forgetting the auxiliary frames. The last expression is at most $na_n-n\gamma_i+o(n)$ whenever this pair misses and has a positive price. Every conditional is also at most $na_n+o(n)$. Take the strongest inequality for each $j$ and sum the five conditional log ratios. This gives $\log(Q_5/P)\le5na_n-nG+o(n)$ simultaneously on a set of $Q_5$ probability tending to one inside $A$. Change measure to $P$ as in HISTORY to obtain (1).
