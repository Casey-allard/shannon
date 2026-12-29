# The strict complement price and the product endpoint

The [Step 21 filter, F4](../../../06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md#12-necessary-conditions-the-filter) and [Step 23 summary](../../../06_socratic_steps/socratic_step23_convocation/conjecturer/README.md) infer a strict product surplus from the diagonal. The [screen](../../../06_socratic_steps/socratic_step21_breakthrough/spectral_synth/screen_candidates.py#L89-L101) checks the lower endpoint against complementary theta. Its stronger output string is unsupported by that check.

Let $G=C_7,H=\overline G,P=C_5,A=GH,T=\vartheta(G)$ and $x=f(G),y=f(H),z=f(P)$ for a spectral point. If $x<T$ the inference is
$$
 y\ \mathbf{\ge}\ 7/x\ >\ 7/T,\qquad y\le\min(z,7/3).
$$
The right bound uses the cycle homomorphism $C_7\to C_5$ (six forward steps and one backward), pentagon self-complementarity and fractional clique cover. The lower end is closed at $7/x$. The W32.3 strict increase above complementary theta survives. For example $x=33/10,y=70/33,z=\sqrt5$ satisfies these scalar tests with $xy=7$. This is not a spectral construction. [G89](../G89.md#adjudication) provides a transitive graph with an actual strict improvement and tight product, so the general diagonal argument cannot suffice.

## The precise missing statement

For the heptagon, ruling out the endpoint for all points is equivalent to $R_G=T$ in [G82](../G82.md#mixed-capacity-and-the-diagonal). With the additional pentagon calibration $z=\sqrt5$, use instead
$$
 R_{G,P}=\sup_{k\ge1,\ b,d\ge0}
 \left(\frac{\alpha(G^k A^b P^{2d})}{7^b5^d}\right)^{1/k}
 =\min_{f(A)=7,\ f(P)=\sqrt5} f(G).
$$
The minimum bounds all terms. Conversely $\Theta(G(A P^2)^n)/35^n$ lies below the supremum by taking powers. By spectral duality its limit is the minimum since $f(A)f(P)^2\ge35$, with equality exactly at both constraints. Compactness and the feasible theta point justify the limit as in G82. In particular $c\le R_G\le R_{G,P}\le T$. Ordinary or nonlinear optimal pentagon codes supply the pentagon price but do not impose it on every spectral point.

These statements can be tested at minimal points without changing either threshold. Any point has a minimal point below it by successive minimization within its compact lower set. Decreasing either coordinate of a tight product is impossible by the diagonal, and the pentagon cannot decrease from $\sqrt5$. Conversely interpolation with theta realizes every first coordinate between the relevant threshold and $T$ with product seven, retaining the pentagon price when imposed.

For $c\le r<T$, a **finite** mixed code beating the displayed price at $r$ rules out calibrated equality at every $x\le r$. It even forces
$$
 (xy/7)^b (z^2/5)^d \ge \alpha(G^k A^b P^{2d})/(7^b5^d r^k)>1
$$
on all points with $x\le r$. Conversely absence of any witness implies a calibrated product-tight point at or below $r$. The analogous uncalibrated test sets $d=0$. A witness at a single $r<T$ does not remove the whole endpoint interval. And even removing it entirely would still leave conversion to ordinary capacity to prove.
