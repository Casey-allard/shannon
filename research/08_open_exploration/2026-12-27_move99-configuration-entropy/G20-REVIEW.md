# Review of Gemini's exponent attack

[G20](G20.md) returned via agy from the brief at `a0cac5114`. Gemini supplied a stronger scalar obstruction and the uniform-input dual test. No counterexample near exponent two was supplied. The following are the parts used, with corrections.

## Small obstructions and a support calculation

For $E=\{1,3,5\}$ and $a(0)=1,a(1)=t$, the test ratio is
$$
 \frac{2+(1-u+ut)^c}{s+t^c}.
$$
Maximizing $(1-u+ut)^c-t^c$ gives $t=(1-u)/(u^{-1/(c-1)}-u)$ and maximum $(1-u)^c/(1-u^{c/(c-1)})^{c-1}$. At $c=1.57$ already $t=1/5$ violates the bound by [integer comparison](checks/product_tests.py). Thus no common exponent at or below 1.57 can work, by interpolation with the elementary infinity bound (or Jensen applied to powers of a test). The crossing for this particular code is between 1.57 and 1.58. The rough value 1.576 in the return should not be used as a threshold.

For an indicator of a single bit string with $k$ reports and $m$ silences, the maximum left side on a physical code is exactly
$$
 \max(1,2u^c)^k\left(2+(1-u)^c\right)^m .
$$
A report allows the three-letter path through zero with weights $(u^c,1,u^c)$. Its two edges can cover those weights with total mass $\max(1,2u^c)$, splitting the central mass as necessary. For silence use path weights $(v,1,1,1,1,v)$ where $v=(1-u)^c$. Use edges $12,34,56$ with weight $v$ and $23,45$ with weight $1-v$. Products of cliques contain at most one codeword. Independent products attain both bounds, proving the formula directly. Unrestricted test coordinates can be appended with factor $T$ each for an upper bound, by applying theta on the remaining words in each clique. This last observation covers the partially specified reports in [GRAM_MENU](GRAM_MENU.md).

## Product tests

Gemini independently found the seven-letter strictness argument for fixed finite $t\ne1$ at exponent two using the three reflection-symmetric edge equations. The claimed surjectivity of the symmetric edge perturbation onto all reflection-invariant forms in the three-dimensional kernel is incorrect. Pairing with the complementary matrix $R$ from GRAM_MENU annihilates every such edge perturbation but does not annihilate the identity on that kernel. Compactness alone also cannot give a uniform exponent near a tight endpoint. [PRODUCT_TESTS](PRODUCT_TESTS.md) gives a direct stability estimate including both endpoint limits.

## Duality and a quantifier correction

For $q=c/(c-1)$ the adjoint on nonnegative word weights $v$ has coordinates $f(y)=\sum_x v_x W(y\mid x)/s^{D-|y|}$. For uniform weights, writing $P_E$ for the observed law of a uniform word, the ratio of the $q$th powers of adjoint and input norms is
$$
 \exp\big((q-1)[D_q(P_E\Vert\mu_D)-\log(T^D/|E|)]\big).
$$
Here $D_q(P\Vert Q)=\log(\sum P^q Q^{1-q})/(q-1)$. This identity checks. The [rectangle reduction](RECTANGLES.md) shows why testing uniform physical codes **in all powers** is actually sufficient.

The suggested necessity of vanishing absolute squared projection loss as $q\downarrow2$ does not follow by differentiating at two. Dimension and weights may change. Indeed, given any violating sequence, tensor each witness enough times to make its ratio arbitrarily large, then append many independent copies of a fixed one-letter singleton at 2, whose squared norm ratio at two is $1/s<1$. Take enough initial powers to retain violation after this padding. The resulting squared projection loss tends to one. Likewise $D_2=o(D)$ allows $\chi^2=\exp(o(D))-1$ to grow without bound. These corrections are why the next question uses incidence counts at the chosen exponent rather than first-order extrapolation.
