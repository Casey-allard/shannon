# B143 · Full spectral support on the four-level wiring

[Wiring](POOLS.md) · [G65 audit](../G65.md#audit) · [Local coefficient and interval checks](../checks/grid.py)

B142 allowed an arbitrary core under a pointwise envelope. Here we require the actual signed row product. The issue raised by G65 is whether every frequency representation could vanish because each possible choice of the other labels misses the allowed five symbols on some triple.

**Theorem.** For every B131 wiring and every prescription of incidence signs on ports 3, 4, 5, some choice of the signs on ports 1 and 2 has the following simultaneous property. For every input frequency $\xi$, even after prescribing all terminal pair labels in $S=\{0,\pm1,\pm2\}$ and removing any one candidate from $S$ on each global triple, there exists a representation
$$
 \xi=x+H^\top j,\qquad j\in S^k,\qquad U(x_i)>0\quad(1\le i\le m).
$$
Here $H$ is the entire encoder, $U(a,b)=W(b)W(a+b)W(a-b)$ as in B133. The terminal pairs are the $p-t$ short V pairs and the $t$ W pairs. The full spectrum satisfies $\lambda(\xi)>.015^m$ everywhere. The same estimate holds for the spectrum with all terminal pairs removed, without label deletions on the remaining rows.

This certifies the absence of exact holes on these signings. It does not bound the spectrum close to one. The signing assertion is existential. The proof does not establish intersection with the subexponential mass event of B131.

## A coefficient independent of the syndrome

Work over $\mathbb F_7$. Write $(X_i,Y_i)=(H^\top j-\xi)_i$. Form
$$
 P_\xi=\prod_i (Y_i^2-9)((X_i+Y_i)^2-9)((X_i-Y_i)^2-9).
$$
It is nonzero precisely at assignments satisfying the board conditions. Fix the terminal labels arbitrarily. In the part of degree $6m$ consider the coefficient of the monomial with degree three on every global triple and four on each row containing port 3. There are $2m/3$ triples and exactly $m$ such port-3 rows. No constant translations or fixed terminal values affect this coefficient.

View the coefficient as a function of the $2m$ incidence signs on the two global pools. Average it times the product of those signs, over the field (two is invertible). This retains precisely the terms with odd incidence powers on those ports. Since each global triple has degree three, each such incidence has power one.

Every board now has four powers remaining. All root pair rows together require four times the number of roots, and only roots supply them. Thus no root spends a power at port 5. Each U3 row must get all four powers from U3, so no U board spends powers at ports 4 or 5. The same reasoning forces V3 and then W3. The local coefficient of powers $(1,1,4,0,0)$ in the unsigned board is one, verified by expanding the six factors. The port-3 signs disappear at power four.

At a root the coefficients for $(1,1,d,4-d,0)$ in order $d=0,\ldots,4$ are $(1,3,5,3,1)$. Along a root permutation cycle $d$ must be constant by the pair row total. If the cycle length is $l$ and the product of its incidence signs on the cycle is $\theta$, its contribution is
$$
 2+5^l+2\theta\,3^l\pmod7.
$$
For $l=1,\ldots,6$ the two residues are $(6,1),(3,2),(6,3),(5,3),(1,2),(5,1)$. These repeat with period six. The signed average is a product of nonzero factors, so there exists a single signing with the required nonzero coefficient.

To finish, let $d_e$ be the prescribed degree on each free label and take any permitted sets $S_e$ of size $d_e+1$. Apply to each variable the functional
$$
 f\longmapsto\sum_{z\in S_e}\frac{f(z)}{\prod_{w\in S_e\setminus\{z\}}(z-w)} .
$$
By interpolation this kills smaller powers and gives one on the specified power. Any other monomial of total degree at most $6m$ is smaller in some variable. Thus the product functional returns the nonzero coefficient. Some grid point must work. This proof is uniform over all choices of sets and translations.

## Weighted lower bound

On the full grid $S^n$, any polynomial of total degree at most $6m$ that is not identically zero there has nonzero-set weight at least
$$
 T^n(W(2)/T)^{6m/4}
$$
under product weights $W$ with $\sum W=T$. First reduce modulo the monic degree-five vanishing polynomial in each variable. Total degree cannot increase. If the last variable has degree $d\le4$, each assignment where the leading coefficient survives admits all but at most $d$ of its five values. The sum of the $5-d$ smallest weights is at least $T(W(2)/T)^{d/4}$ by the checker. Induct on the leading coefficient, of total degree at most $6m-d$.

Apply this with $n=k$ or $n=k-p$ for the encoder without terminal pairs. Each surviving assignment supplies a board product at least $u_*^m$, where $u_*=\min_{U>0}U$. The spectral prefactor is $T^{\rho m-n}$. Therefore
$$
 \lambda(\xi)\ge [u_* T^{\rho-3/2} W(2)^{3/2}]^m > .015^m .
$$
All numerical comparisons are bracketed in the checker. This uses the full grid for the weight estimate.

## A cutoff guaranteed to preserve positivity

Split off the terminal pairs instead of a global pool. Let $\lambda_0$ be the spectrum before restoring these pairs and $A_0=\lambda_0(0)$. Write $a=\rho-5/3$. Then $A_0\ge T^{am}>e^{.24m}$. For $j$ on the terminal pairs with law $(W/T)^{\otimes p}$,
$$
 \mathbb E_j \lambda_0(\xi-H_{\rm term}^\top j)=\lambda(\xi)\le Z .
$$
Either $Z\ge e^{.1m}$, already giving independent density $\le e^{-.1m}$ by the product bound, or the probability that the integrand exceeds $A_0 e^{-.1m}$ is at most $e^{-.04m}$ by Markov. In the latter case setting those large contributions to zero leaves at least $(1-e^{-.04m}).015^m$ at every frequency. The switch of pool matters. We have no corresponding guarantee for every prescribed global label.

The argument certifies existence of a choice of global signs for any prescribed other signs. Whole-row reversals give at least a $2^{-4m/3}$ fraction of global signings. This lower bound alone is too small to combine with B131 by a union bound. The distance and bounded-list properties that hold for all signs on the selected wirings survive the choice.
