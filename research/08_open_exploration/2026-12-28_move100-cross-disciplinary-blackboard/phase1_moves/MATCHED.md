# B148 · An exceptional point with the correct one-pool law

[Joint law](ROOT_LAW.md) · [First plateau](PLATEAU.md) · [Interval checks](../checks/root_law.py)

B145 placed no active inputs over zero outputs. Here we use the actual conditional board distribution even over zero and change the two outside values of the Fourier plateau to recover B147 activity. We test the full **one-pool** marginal only.

Absorb signs into the three boards. Write $h=22$, $S=\sum h(d_i)$ on one triple, and
$$
 G=T\kappa^{\otimes3},\qquad
 b_j=\sum_{S=j}G=\frac T7(1+2a^3\cos(6\pi j/7)),\qquad
 a=W(1)W(2).
$$
The port transform under $\kappa$ equals one at zero, vanishes at $\pm1,\pm2$ and equals $a$ at $\pm3$. Thus $G L(S)$ is exactly the B147 single-triple probability and $\beta=1-b_0=2ub_1$.

Let $p$ equal one at $0,\pm1,\pm2$ and $1-7\beta/2$ at $\pm3$. Its inverse coefficients are
$$
 d_0=b_0,\qquad d_j=-\beta\cos(6\pi j/7)\quad(j\ne0).
$$
Thus $d_{\pm1}=b_{\pm1}$ and $|d_j|\le b_j$ everywhere by the checker. Put $D=G\,d_S/b_S$. Its transform on the span of the row is $p$, bounded by one in absolute value. Elsewhere, with $q$ the normalized Fourier coefficients of $d/b$ and $U(x,y)=W(y)W(x+y)W(x-y)$,
$$
 |\widehat D(\xi)|\le T\sum_{i=0}^6 |q_i|\prod_{j=1}^3 U(\xi_j+i h)<.8 .
$$
The checker uses upward integer rounding and all unordered triples of the 49 frequencies except three identical multiples of $h$.

For $r=m/3$ rows with output string $v$ and $s=(3,\ldots,3)$ use the core
$$
 F_*=\delta_0+6G^{\otimes r}-.8\cos(2\pi s\cdot v/7)D^{\otimes r}.
$$
The transform is at least $.2$ since $G$ has nonnegative transform and the two translated products each have modulus at most one. The correction to $\delta_0$ lies between $5.2G^{\otimes r}$ and $6.8G^{\otimes r}$. Erase it whenever $\mathrm{wt}(v)\le .01r$, calling the result $F$. The erased mass is exponentially small by $b_j<.497$ and the seven-letter ball bound of B142. Thus $F$ retains positive spectrum and unit origin. The envelope follows from $G/K^{\otimes3}=T(T/7)^9<.01$ on the support.

The projected core has mass $A\sim6T^r$ and off-zero entries at most $6.8(.497)^r$. Its squared sum divided by $A$ is $O(T^{-r}+.53^r)$ by the checker. As in B142 this gives both B141 low-support estimates for this pool, with the ball cost still leaving the cutoff $.005m$.

Restoring the pool multiplies by $\prod L(v_i)$, so $D$ and $G$ then coincide. The off-diagonal measure is bounded above by $6.8$ times the product of the true one-pool triple laws. Consequently every fixed empirical single-pool deviation for the board values and signed inputs has exponentially small mass for typical independent incidence signs, by product concentration jointly in signs and boards followed by Markov. This includes occupied zero outputs. It also gives line escape for prescribed templates since each board marginal is $\kappa$ and the triples are independent under the majorant.

Nevertheless at $H^\top s$ the full spectrum tends to $.6$. Write $R(x)=1-\beta+\beta\cos(2\pi x/7)$. On the row span the spectrum is, up to exponentially small error,
$$
 1+6R^{\otimes r}(x)-.4[R^{\otimes r}(x-s)+R^{\otimes r}(x+s)] .
$$
Here $|R(x)|<1$ away from zero, so $Z\to7$ as well. Even the correct entire local one-pool law leaves room for a coherent modulation across rows. This kernel has no second-pool constraint and cannot serve as an actual B131 counterexample.
