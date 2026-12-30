# Two coordinated notes escape every single-coordinate repair

Use [fixed marginals](FIXED_MARGINAL.md) notation, $K_t=I+tA(C_7)$ on one letter, $m_n(t)=\min_p p^\top K_t^{\otimes n}p$, $T=7/(1+2u)$, $u=1/(2\cos(\pi/7))$. Write $M_n=1/m_n$. [G174](../G174.md) and Codex independently found the same counterexample. The failed assumption after [rare conflicts](RARE_SPECTRUM.md) was that enforcing all exterior inequalities could fix the problem. Even global optimization on each of a collection of large overlapping alphabets fails. Unlike the [universal kernel comparison](../G118.md), use complete positivity only on the remaining projections of a specific support.

## One coordinate

For $u<t<1/\sqrt3$,
$$
 M_1(t)=M(t)=1+2(2-t)/(1+t-t^2).
$$
Write $a=1/(1+t-t^2)$, $b=(1-t)a$. Give letters 0 through 6 weights $(a,b,b,a,0,1,0)$. Call this vector v and its support S. Then $K_t v=1$ on S and equals $t(1+a)>1$ off S since $f=t^3-2t^2-t+1$ decreases through zero at u. The identity for u follows by pairing conjugate terms in the alternating sum of powers of $e^{i\pi/7}$ from 0 through 6. Direct subtraction gives $M-7/(1+2t)=-2f/((1+2t)(1+t-t^2))>0$.

For optimality, a simplex minimizer scaled by its energy solves the support equations. Six consecutive positive letters admit a zero-sum negative direction, the alternating sine vector $((-1)^j\sin(j\pi/7))_{j=1}^6$ on that path. Hence the support has at most five letters. Components are paths. On three or five vertices the second weight would be $(1-2t)/(1-2t^2)$ or $(1-2t)/(1-3t^2)$ respectively, both negative. Four consecutive letters admit at most one more isolated letter, giving at most M. With only singletons and pairs there are at most three components, at most two pairs by counting intervening gaps, and three singletons alone have mass three. With a pair the mass is at most $2+2/(1+t)$ (two pairs cannot have an additional singleton). This falls short of M by $(1-2t+t^3)/((1+t)(1+t-t^2))>0$.

The tensor weights $v^{\otimes n}$ satisfy strict exterior inequalities, positive definite restricted kernel and exact support equations. Thus their normalization is a strict local minimum even on the full simplex. Indeed the linear cost of moving mass outside dominates the quadratic cross term near the point, and the inside quadratic form is positive definite. Yet $D=n(g_1-g_t)$ for the one-site law $v/M$ by conditional entropy subadditivity and independent maximizing couplings. Each term is positive by testing the t-coupling at 1, since it changes a letter with positive probability.

## A whole coordinate may be reopened

A completely positive matrix is a sum of outer products of entrywise nonnegative vectors. On any set of at most five letters $K_t$ is completely positive in this interval. The path components are positive definite by their sine spectrum and have nonnegative bidiagonal Cholesky factors. For a joint law P with first letter on this set, write $K_t=\sum h h^\top$ there. Each contracted vector $h^\top P$ is nonnegative. Bounding its suffix energy by $m_{n-1}$ times its squared mass and summing gives
$$
 E_t(P)\ge m_{n-1}(t) E_t(P_{\rm first})\ge m_{n-1}(t)m_1(t).
$$
The same calculation works with any restricted suffix minimum. Thus with at most one unrestricted site and arbitrary five-letter lists on all others, even fully correlated laws cannot beat $m_1^n$. In particular reopening one coordinate of $S^n$ while reoptimizing **all weights** cannot improve the product. This does not allow a different reopened coordinate for each word.

## Two coordinates suffice

Use the following weights w on rotation orbits $(i,j)\mapsto(j,6-i)$. Each entry is evaluated at u. The last column is an auxiliary positive vector h for the entropy comparison.

| Representative | Weight | h |
|---|---|---:|
| 00 | $20u^2-56u+25$ | 40730 |
| 03 | $-19u^2+53u-23$ | 463934 |
| 05 | $3u^2-9u+5$ | 924139 |
| 12 | $6u^2-17u+8$ | 281762 |
| 22 | $-8u^2+22u-9$ | 722146 |
| 33 | $20u^2-56u+25$ | 28085 |

The center is a singleton. The [exact checker](../checks/quarter_turn.py) reduces modulo $f(u)=0$ and brackets u by rational endpoints. All 21 weights are positive, sum to $T^2$, and $K_u^{\otimes2}w=1$ on **all 49** positions. For fixed $p=w/T^2$ the energy and $m_1(t)^2$ coincide at u. Their right derivatives multiplied by $T^4$ are respectively
$$
 19832u^2-55572u+24740 < 7.697 < 9.286
 < -392u^2+1092u-476=-2TM'(u).
$$
Hence $m_2(t)<m_1(t)^2$ throughout some right neighborhood of u. This is a strict asymptotic separation of the soft rates by repeating pairs. The witness need not minimize the two-site energy.

## The integrated cost improves too

Consider **any** endpoint minimizing law P on n letters. For site i let B be the seven by seven matrix $P K_u^{\otimes(n-1)}P^\top$ with P unfolded along i. Then $\langle B,K_u\rangle=T^{-n}$ and $\langle B,J\rangle\ge T^{1-n}$ for J all ones. Since $K_u-J/T$ is positive semidefinite, the latter is equality. Whenever B is completely positive,
$$
 \langle B,K_t\rangle\ge m_1(t)\langle B,J\rangle .
$$
Subtract equality at u and take right derivatives. The probability of a change at i under the endpoint coupling is $u T^n\langle B,A\rangle\ge -u M'(u)/T$. Thus if all B are completely positive,
$$
 (g_1-g_u)/n\ge\log(1/u)(-u M'(u)/T)>0.275/2 .
$$
This includes any law achieving the endpoint minimum with at least one missing letter per coordinate. Each restricted path on at most six vertices has completely positive kernel at u by taking Cholesky limits. The product of these decompositions factors the suffix kernel, and multiplication by P preserves complete positivity.

For the 21-position law the total is below 0.272. Indeed put $C=K_1^{\otimes2}$. Compare conditional rows of the hard maximizing coupling to $C_{xy}h_y/(Ch)_x$ on support. Relative entropy and equal marginals give
$$
 g_1-g_u\le\sum_x p_x\log(w_x(Ch)_x/h_x)<0.272 .
$$
The checker bounds logarithms by the odd series for twice the inverse hyperbolic tangent with geometric remainder. Thus the improvement persists after integration, even against arbitrary block lengths with the stated factorization. This uses the endpoint, not the claim that the same w remains optimal for $t>u$.

## Hard obstruction

The same 21 positions partition into four cliques, one seven-cycle and the six remaining vertices of a second seven-cycle sharing its center. The checker supplies these sets. Pair off the six vertices along the path. On repeated pairs, choose one of seven cliques or the cycle at each block. Within such a pattern with j cycles, only cycle coordinates can separate words, giving at most $T^j$ by Lovász. Summing over patterns bounds the per-letter rate by $\sqrt{7+T}<3.213$, below the established lower bound. Even a union of subexponentially many translated or coordinate-permuted copies cannot fix this. Coordinated changes of the support itself are required.

## What genuine global optimizers must do on every cut

[Strict records](RECORD.md) previously tested actual codes. Here we test all soft couplings induced by **the same optimizing law**. Fix $u<t\le1$ and set $L=\lim M_n(t)^{1/n}$, which exists by products. For any $1<r<L$ take the unbounded strict records of $M_n/r^n$ starting at $M_0=1$. For every global optimizer P at such a record and every nonempty set I of k coordinates put
$$
 B_I=P K_t^{\otimes(n-k)}P^\top,\qquad Q_I=B_I/\langle B_I,J\rangle ,
$$
unfolding at I. No positive semidefinite assumption is made on these nonnegative matrices. The denominator is the energy of the remaining marginal, so
$$
 \langle K_t^{\otimes k},Q_I\rangle
 \le M_{n-k}/M_n<r^{-k}.
$$
If $M_k^{1/k}<r$, every one of the matrices $Q_I$ is separated from all completely positive probability matrices by at least $m_k-r^{-k}$ in total variation. Indeed those are mixtures of iid pairs and every kernel entry is in $[0,1]$. The two-coordinate improvement makes this unconditional for k=1 just above u. Every coordinate at these records uses at least six letters by peeling. Laws factored into independent two-coordinate blocks cannot account for all cuts as soon as the two-letter rate also falls below r.

Under capacity equality $L=T$ for every such t by entrywise comparison and the code lower bound. For each finite k, $M_k<T^k$. Equality would force no off-diagonal confusable pairs in the optimizer by strict entrywise increase on those pairs from u to t, hence an independent set of size at least $T^k$ and therefore exactly $T^k$. This is impossible since $T^k$ is irrational. The cubic f has no rational root and its negative root in $(-1,-1/2)$ sends T to a conjugate of strictly greater absolute value. Thus under equality the separation is simultaneous for **every cut of every fixed size** along a diagonal sequence of record lengths with r tending to T. On the pentagon this last step fails already at k=2, as it must. Neither W32.3 nor Haemers is assigned any strict bound by this argument.

There is a further common-law constraint. For the optimizer with $w=M_n P$ let Y have masses $w_x w_y K_t^{\otimes n}(x,y)/M_n$ on word pairs. Its I-marginal is exactly the entrywise product $K_t^{\otimes k}\circ Q_I$ divided by its sum. The entries killed by that product still occur in Q and correspond to pairs separable only inside I. For any stochastic relabeling R of the k letters as a block, global optimality gives
$$
 \langle R K_t^{\otimes k}R^\top,Q_I\rangle\ge\langle K_t^{\otimes k},Q_I\rangle
$$
by applying R to P. Neither independent tests of the separate Q nor the projected Gibbs marginals impose the full requirement. The open question is whether a **common** law can maintain these deficits across overlapping cuts as r tends to T. To exclude equality it suffices to bound some cut score from below by $r^{-k}$ at every sufficiently large optimizing length for a fixed $r<T$ and t. To prove equality, a construction still needs actual code extraction, for example via [fixed marginals](FIXED_MARGINAL.md).

## Even consistent overlapping pair tables can be fictitious

For nonempty $I\subset J'$ one obtains $Q_I$ by weighting $Q_{J'}$ by the product kernel on $J'\setminus I$, summing those coordinates out and renormalizing. This follows by doing the contractions in either order. Even imposing that consistency along **every** inclusion leaves a counterexample to using the preceding necessary tests alone.

Take the same one-letter table everywhere,
$$
 Q_{ab}=\big(1+2u\cos(6\pi(a-b)/7)\big)/49,
 \qquad Q_I=Q^{\otimes |I|}.
$$
It is a nonnegative probability matrix with uniform marginals, PSD of rank three by the Fourier expansion. Neighbor entries vanish and its trace is $1/T$. Consequently every score is $T^{-k}$, every overlap contraction works, and the tilted pair laws are consistent uniform diagonal laws. Every stochastic relabeling also passes. The transformed probability table $R^\top Q_I R$ is PSD and nonnegative, so its pairing with the product kernel is at least its pairing at u, at least $T^{-k}$ by the constant Fourier mode. Thus all the strict-record score inequalities for $r<T$ and all the relabeling inequalities hold simultaneously.

A physical law P imposes much more. At $k=n$ the table must be $P P^\top$ of rank one. Even before that, its rank is at most $7^{n-k}$ by the unfolding, excluding the displayed family whenever $3^k>7^{n-k}$. This rank obstruction excludes only the exact example. A different table may have the same score with lower rank. The missing constraint concerns one nonnegative word law realizing the tables on **linear-sized cuts**, not consistency of a list of pair probabilities.
