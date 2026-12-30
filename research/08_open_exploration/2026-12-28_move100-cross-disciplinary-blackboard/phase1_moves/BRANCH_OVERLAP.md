# What can unused words buy when later choices depend on history?

[Product obstruction and notation](PRODUCT_TRAP.md) · [integer and rational checks](../checks/branch_overlap.py) · [G184](../G184.md) · [G185](../G185.md)

A product can be locally stable even though a code with correlated coordinates beats it. Here unused words have unequal weights based on **all** their contacts. The lower witness removes prices through $28/113$ from the previous test. The upper argument breaks the two-function zero obstruction only for pairs sharing enough positions. It permits arbitrary time dependence under a stated hypothesis. Neither part changes the capacity interval.

## A five-site witness

Write $K=K_5$ for closed adjacency on five C7 uses, $C$ for the [367-word code](../../../../external/c7_proof_bundle/certificates/witness_k5_367.json), $M=367$, and $D=K1_C$. The check finds $D=1$ on C, $D\ge1$ everywhere, and eight unused words with just one core neighbor. Start v at the coordinatewise solution of $z^3(z+D_i-1_C(i))^{20}=1$. Twenty times, replace it by 90 percent of itself plus 10 percent of the analogous solution with $D_i-1_C(i)$ replaced by $(Kv)_i-v_i$. Round roots and updates down on the $10^{-10}$ grid. This is an explicit vector recipe. No convergence is required.

Write $S=\sum v_i^p$, $q=v^\top Kv$. At $p=85/99$, $t=28/113$, the block score $(S^{2/p}/q)^{1-t}$ exceeds $369.3>(3\exp(tf))^5$ for $f=0.337748$. At $p=17/20$, $t=6/23$, it lies between 370.39 and 371, short of the target above 377.5. All comparisons use the full quadratic form by successive cyclic three-term sums. The checker bounds powers by integer comparisons and logarithms by the previous rational series.

The first comparison removes **all** smaller prices as well. Use $\nu_i=v_i^p/S$ at the first exponent. Relative entropy of any closed self-coupling to $v_iK_{ij}v_j/q$ gives
$$
 J(\nu)\ge 2H(\nu)+2\mathbb E_\nu\log v-\log q,\qquad
 (1-t)J(\nu)+tH(\nu)\ge\log(369.3).
$$
The exterior has mass below 1/20. Splitting entropy by membership in C gives $H(\nu)\le h(1/20)+\log M+\log((7^5-M)/M)/20$. Hence $J(\nu)>5\log3$. The same affine score beats the required line at both ends. The remaining interval in (2) of the previous note is therefore
$$
 \boxed{28/113<t<0.293.}
$$

**A consequence for the count itself.** $F(3)>0.3141$. Repeat the same marginal argument at $p=17/20$. Again $J>5\log3$. Since $H\ge J$, the affine score is nondecreasing, and at $t=6/23$ is above $\log(370.39)$. This last number exceeds $5(\log3+0.26834\cdot0.3141)$. Thus the line per site beats $\log3+0.3141t$ from 0 to 0.26834 by interpolation on the first segment and monotonicity on the second. The [one-letter pair law](FLAT_PROFILE.md#stronger-test-from-a-confusable-pair-law) beats it at 0.26834 and 1, hence throughout the rest. Strict inequalities on compact intervals give positive slack. By separation as in (2), the convex hull reaches normalized J at least $\log3$ and H strictly above $\log3+0.3141$. The flat-count cap exceeds 0.3141. This does not establish any improvement in the message rate.

## Arbitrary histories, with overlap

Fix $p=17/20$, $t=6/23$, $r=1/p-1=3/17$, $\alpha=1/r$. Consider a nonnegative array of weights on m consecutive five-use blocks. For each positive prefix h (positive descendant mass), let $s_h$ be the p-quasi-norm of all descendant weights. Its branch vector $u_h(i)=M^{1/p}s_{hi}/s_h$ has p-mass M. At depth j put
$$
 Q_j=\sum_{h\sim k,\ |h|=|k|=j}s_hs_k ,
$$
where length counts blocks. Sample ordered closed prefix pairs in proportion to these summands. Then
$$
 Q_{j+1}/Q_j=M^{-2/p}\mathbb E_j[u_h^\top K u_k].
$$
The initial value is the squared quasi-norm and the final value the entire conflict energy. Thus if at **each** depth the mean cross energy is at least 355, the per-use score is at most
$$
 (M^{40}/355^{17})^{1/115}<3.274<3\exp(tf).
$$
A geometric mean of at least 355 across depths also suffices. No independence or fixed reuse of a plan is assumed. If proved for all arrays this would suffice for strictness by (2) and padding or repetition. The hypothesis remains open in geometric mean and is false for individual depths.

Here are two sufficient conditions for a pair to contribute at least 355. The core can be moved by a common graph automorphism **chosen for each pair**. Either condition may be used. All remaining entries are free subject to normalization.

1. Both vectors are at least 0.95 on C.
2. On the 375 words with $D_i=1$, both agree within 0.3 percent in each coordinate with the v above rescaled to p-mass M. This includes the witness itself, whose smallest normalized entry on C is below 0.95.

**Proof.** For any candidate core A write $U,V$ for restrictions of the two branch vectors to A extended by zero. Drop only cross terms between two exterior entries. For $b>0$, $z\ge0$ use $bz\ge z^p/p-rb^{-\alpha}$ by scalar minimization. Consequently a lower bound on the pair contribution is
$$
 U^\top KV+\frac{2M-\sum U_i^p-\sum V_i^p}{p}
 -r\sum_{i\notin A}\big((KU)_i^{-\alpha}+(KV)_i^{-\alpha}\big).
$$
Use zero as a fallback if a required potential vanishes. For condition 2 the two lower endpoints bound the energy and potentials from below and the upper endpoints bound p-masses from above. The certified bound exceeds 357.

For condition 1, $K$ restricted to C is the identity. For $x,y\ge a=0.95$,
$$
 xy-(x^p+y^p)/p\ge-a^p/p-ra^{-\alpha}.
$$
Indeed minimize first at $y=\max(a,x^{-1/(1-p)})$. On the free part the derivative with respect to x changes from positive to negative at one, so the minimum is at an endpoint. On the other part the minimum is at the joining point, which by symmetry gives the same value as the left endpoint. The exterior potentials are at least $aD_i$. The checker proves $\sum_{i\notin C} D_i^{-\alpha}<17.768$ and the resulting lower bound exceeds 355.

## The missing comparison

A high score forces a deficit in the geometric mean over **surviving** prefix pairs. Distinct histories need not share their heavy positions. Even two point masses can have zero cross energy. The pentagon square code has five first symbols with three ordered closed neighbors per symbol and only five surviving diagonal pairs after the second step. The ratio drops from 15 prefix pairs to 5 at known exact equality. The telescoping formula includes keyed choices and nonlinear codes. The numerical bounds are specific to C7.

## Exponentially small last step even at optimal limiting score

An arbitrary weighted array approaching $b(6/23)$ can be modified to have an exponentially small final ratio without changing its limiting rate. This defeats a per-depth argument even with near optimality. It does not assert the same about exact finite maximizers or uniformly weighted codes.

Take lengths $n=2k$ divisible by ten, normalize the p-mass to one, and write E for the energy. Such lengths suffice by products. Use arrays at least as good as the ordinary $3^n$ code so $E\le 3^{-n(2/p-1)}$. Append a five-use guard beginning with 0 and otherwise zero. Add two sets of $R=2^k$ prefixes
$$
 \{-1,1\}^k\times\{0\}^k,\qquad \{0\}^k\times\{-1,1\}^k,
$$
with respective guard initials 2 and 4. Each set is internally independent and every cross pair conflicts before the guard. Give each added word weight w with $2Rw^2=E/\sqrt R$. Their p-mass is $2Rw^p=2^{1-p/2}R^{1-3p/4} E^{p/2}$, exponentially small by the bound on E. The final energy is $E(1+R^{-1/2})$. The preceding energy is at least $2R^2 w^2=E\sqrt R$, since every added prefix has quasi-norm at least w even when already present. Hence the last ratio is exponentially small. The added constant length does not affect the limiting score.

The right quantity to control is the product of ratios or an amortized inequality with a compensating term. Even exponentially small changes of p-mass can spoil a pointwise lower bound. This example also shows why discarding rare histories requires controlling the effect on the final energy.
