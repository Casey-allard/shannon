# G12 review and strengthening of the fractional coloring test

Gemini via agy completed [G12](G12.md) from 58266ad2e. It did not find a code with ratio at least one or a uniform contraction. Such a contraction would decide strictness through iteration. There is no proof here that the proposed local inequality is necessary for strictness. Two useful parts of Gemini's answer follow with a correction to the Fourier interpretation.

## Failure of the sharp one-letter constant

For $Q=P^2/w=aI+cA+tB$ the sharp norm on a one-letter code is $r_0=a+\sqrt2t$, by the three-letter path. Gemini gave the following square code in order of its first-letter slices
$$
 \{0,2\},\{4\},\{6,1\},\{3\},\{5,0\},\{2\},\{4\}.
$$
Consecutive slices have disjoint independent unions, and the projection is all seven letters. The uniform Rayleigh quotient is $a^2+at+(16/5)ct+t^2/5>0.9483$, exceeding $r_0^2$. A [rational test vector](checks/fiberstep.py) strengthens the ratio bound to $>0.981$. Thus $r_0$ does not iterate. This is compatible with a larger constant below one.

## Fractional coloring with repetitions retained

Use [FIBERSTEP](FIBERSTEP.md) notation. Build the graph $G$ on the actual words by joining those with equal or confusable tails. Let $\chi=\chi_f(G)$. Gemini treated disjoint slices. Keeping **copies** of a repeated tail makes the following estimate valid without that hypothesis.

Write $x_i=F_m^{1/2}f_i$ for the vectors of the seven slices of a unit test function. Since each adjacent union projects to a code,
$$
 \sum_i\|x_i\|^2+\sum_i\langle x_i,x_{i+1}\rangle\le L(U)
$$
by summing the bounds for $f_i+f_{i+1}$ and dividing by two. In a fractional coloring with weights $\alpha_D$ on independent sets, make the coverage at every vertex exactly one by deleting vertices from fractions of color classes. Each class projects injectively to a code. Splitting the sum of the seven vectors using this coloring and applying weighted Cauchy–Schwarz gives
$$
 \big\|\sum_i x_i\big\|^2\le\chi\sum_D\alpha_D L(U)\|f|_D\|^2=\chi L(U).
$$
Use the unitary seven-point Fourier transform $\widehat x_j$. The first inequality is $\sum_j(1+\cos(2\pi j/7))\|\widehat x_j\|^2\le L(U)$ and the second bounds $\|\widehat x_0\|^2$ by $\chi L(U)/7$. For the two choices of $Q$ define $\eta=\max_{j\ne0}\lambda_j(Q)/(1+\cos(2\pi j/7))$. Consequently
$$
 \lambda(C)\le\left(\eta+(w-2\eta)\chi/7\right)L(U).
$$
The ratio is below one for $\chi\le2.622$ with the original $Q$, or $\chi\le2.923$ with $Q=P-0.2269D$. The exact criterion is $\chi<7(1-\eta)/(w-2\eta)$. Gemini's suggestion that a counterexample must have $\|\widehat x_0\|^2>L(U)/w$ is stronger than this argument proves. The nonconstant contributions can be positive, so the necessary bound from the display before using $\chi$ is $\|\widehat x_0\|^2\ge(1-\eta)L(U)/(w-2\eta)$.

Every adjacent union supplies a color class, giving the universal upper bound $7/2$ on $\chi$. The resulting ratio estimate returns to $w/2$. [PERRON](PERRON.md) replaces this worst-case calculation by exact maximizing weights and a stronger condition under the equality hypothesis.
