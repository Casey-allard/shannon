# One common setting for all optimal second-moment inputs

The removable component in [Mask tilts](MASK_TILTS.md) defeats comparisons on arbitrary inputs. Instead of charging the worst permutation cost to every law, pay for its actual loss and combine laws before choosing a scalar test.

Write $C=\log\Theta(C_7)$, $R=\log U_2$, $u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$, $h(t)^2=t^2/u+(1-t)^2/(1-u)$. For a probability P on n-letter words put
$$
 B=-n^{-1}\log\|Z(P)\|_{2,\mu},\qquad
 A_t=\log h(t)-n^{-1}\log E_t(P),\qquad A=\min_{u\le t\le1} A_t.
$$
Here $E_t$ averages the masked collision probability under iid Bernoulli t, and $\mu$ uses u. Smaller t than u cannot improve the minimum by monotonicity. Cauchy–Schwarz gives $B\le A$. The layer argument and repetition give $\sup A=\log V$, since the polynomial factor disappears on repeating any fixed law. Likewise $\sup B=R$. Both B and each fixed $A_t$ average exactly under products, weighted by lengths.

## Adaptive cost

For every P,
$$
 (1-k)A+kB\le R,\qquad k=2(R/C-1)\in[0,0.031).
$$
The range uses $3.2588<\Theta(C_7)\le U_2\le T$. Repeat P to length L, a multiple of n. Average the responses of $N=\lceil\exp(2L(A-B))\rceil$ independent random permutations. The expected squared norm is at most
$$
 (L+1)^2 e^{-2LA}+N^{-1}e^{-2LB}
$$
by the layer estimate on the mean and the diagonal terms. Take a realization at most this large. Choose a uniform index with a distinct independent-code guard for each branch and use its permuted input. Only equal indices collide, so the new response equals the average divided by N. Shortest guard length divided by L tends to $2(A-B)/C$ by convergence of the hard code rate, including empty guards for zero loss. Hence $R\ge (A+2(A-B))/(1+2(A-B)/C)$, proving the assertion. In particular every sequence with $B\to R$ satisfies $A\to R$, even if $\log V>R$.

## A common probability measure

There exists one probability measure $\nu$ on $[u,1]$ such that simultaneously for all lengths and laws
$$
 (1-k)\int A_t\,d\nu(t)+kB\le R.
$$
For a finite list of laws take the compact convex hull of their vectors of left integrands $(1-k)A_t+kB$ as t varies. If it misses the closed box with all coordinates at most R, strict separation gives nonnegative weights summing to one with weighted minimum strictly above R. Approximate those weights by length shares of repeated blocks. Uniform continuity in the weights for this finite list contradicts the adaptive inequality on the product. Compactness of probability measures on the interval now gives simultaneous feasibility by finite intersection.

Since $A_t-B\ge0$, its integral is at most $(R-B)/(1-k)$. The functions are uniformly Lipschitz in t after grouping confusable pairs by change count as $E_t=\sum_d p_d t^d$ with $p_d\ge0$, so $0\le E'_t/E_t\le n/u$. Thus **uniformly on the support** $A_t\to R$ for every sequence with $B\to R$. Otherwise a subsequence of offending points converges to a support point with a fixed neighborhood of positive mass and positive excess. This does not assert that one t realizes the integral inequality for all laws.

Testing hard codes gives $(1-k)\int\log h\,d\nu\le R-C$. In particular the pentagon with its diagonal codes forces only the original setting u, consistent with nonlinear keyed codes. This argument assumes no multiplicativity for arbitrary graphs such as W32.3 or Haemers.

## Excluding an atom at one

Take a B-optimal sequence of growing lengths. Apply [pinning](PIN_TILT.md) with $l=\lfloor fn\rfloor$ for small fixed positive f, keeping all n positions. The selected law Q has $B(Q)\ge B(P)-2f\log7-o(1)$ by the pointwise restriction cost $4\cdot7^{2l}$. Put $s=1-\sqrt f$. The same shell estimate, with this s, gives
$$
 E_1(Q)/h(1)^n\le 8(n+1)7^l\|Z(P)\|_2
 [h(s)/(s h(1))]^n\max_{0\le y\le1}s^{ny}y^l .
$$
The bracket has log $O(f)$ by squaring. The maximum is at most $(l/(en\sqrt f))^l$. Thus $A_1(Q)\ge B(P)+(f/2)\log(1/f)-O(f)-o(1)$. Elsewhere use $A_t(Q)\ge B(Q)$. In the integral inequality first let n grow, then f decrease to zero. Necessarily $\nu(\{1\})=0$.

If $U_2=F(\sqrt u)$, scalar optimizers at $s=\sqrt u$ are B-optimal by $\|Z\|_2\le E_s$ (triangle inequality on change sets). They have $A_t\ge R+\log h(t)-\max(0,\log(t/s))-o(1)$, strictly above R in the limit for each interior t. Hence only $\delta_u$ is possible.
