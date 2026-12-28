# G21 · A product construction with two report frequencies

Gemini returned a genuine adversary to the [pair-only comparison](G21.md) via agy. The following verification uses the shorter tags of [PHASES](PHASES.md) and avoids the proposed Laplace estimates. Only the logarithmic upper bound on the log moment is used.

Take two base codes.

1. The six cyclic shifts of $124$ and $653$ together, on three sites.
2. The 24 even permutations of $0124$ and $0635$ together, on four sites.

Every word has one endpoint and respectively zero or one zero. [Direct enumeration](checks/silence.py) verifies every separation, uniformity conditional on a nonzero letter, and the following counts. For the first code the available reports have sizes zero and one, with degrees 6 and 2. For the second they have sizes one and two, with degrees 6 and 4. Every set of each indicated size occurs. Call the larger size a success.

The total squared masses of the base codes are
$$
 \eta_1=6v^2/s^3+2u^2/s^2,\qquad
 \eta_2=6v^2/s^3+4u^2/s^2,\qquad v=1-u.
$$
Indeed, for instance, the six doubletons in the second code contribute $6(4u)^2/(24s^2)$. Both masses are below $0.33$. Dividing each second term by the corresponding total gives
$$
 p_1=\beta/(3-2\beta)<u<p_2=2\beta/(3-\beta).
$$

Take $k_2=\operatorname{round}(b(u-p_1)/(p_2-p_1))$ copies of the second code and $k_1=b-k_2$ of the first. Use the Cartesian product and select all reports with $t_i=\operatorname{round}(p_i k_i)$ successes in each group. Add all $J=3b+k_2$ cyclic shifts of the main coordinates with $q=\lceil\log_2 J\rceil$ digit pairs as in PHASES. Then $a=k_2+q$, $D-a=3b+q$, $t=t_1+t_2=ub+O(1)$. Every main site has a uniform letter conditional on nonzero, and either endpoint reports at rate $t/b$. The summed joint marginal divergence is $O(\log b)$.

All compatible edges are present, with
$$
 |E|=J6^{k_1}24^{k_2},\qquad
 |B|=J\binom{k_1}{t_1}3^{t_1}\binom{k_2}{t_2}6^{t_2}4^{k_2-t_2},
$$
$$
 r=\binom{k_1}{t_1}\binom{k_2}{t_2},\qquad
 l=2^{t_1}6^{k_1-t_1}4^{t_2}6^{k_2-t_2}.
$$
For neighboring words of a selected report, the output on a base block is forced unless the endpoint position agrees. When it agrees, the zero sets must agree too by compatibility. Thus $n=\binom{h_1}{j_1}\binom{h_2}{j_2}$, using the shared endpoint and reporting counts within each group.

The channel cost is $A=\sum_i k_iD_{\rm bin}(t_i/k_i\Vert u)+O(\log b)$, linear in $b$ with positive limiting rate. The exact unselected projection mass is $\rho=s^{-q}\eta_1^{k_1}\eta_2^{k_2}$. Conditional on the tag under the normalized mass, successes are independent with parameters $p_i$ in their respective groups. Thus
$$
 G+\log\rho=-\sum_i\log\Pr(\operatorname{Bin}(k_i,p_i)=t_i)
 =\log b+O(1).
$$
By PHASES this bounds the log moment and the mean pair cost. The linear loss is in the original projection. This also exhibits the obstruction with moving zeros in the main coordinates. It does not approach $G=o(A)$.
