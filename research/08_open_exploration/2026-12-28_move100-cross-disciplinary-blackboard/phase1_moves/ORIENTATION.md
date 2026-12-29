# Same kernel, almost every output basis loses exponentially

[Physical moment proof](PHYSICAL.md) · [B131](POOLS.md) · [Port forms](FEED.md)

**Written theorem.** Fix any sequence satisfying the B131 wiring, growing girth and $Z=e^{o(m)}$. For each $m$ let $C$ denote its entire linear suffix map from $3m$ physical letters to $k$ outputs. There is a constant $c>0$ such that for uniform $R\in GL(k,7)$
$$
 \Pr\{\alpha(\text{physical conflict graph of }RC)>343^m e^{-cm}\}\le e^{-cm}
$$
eventually. In particular a successful output basis would belong to an exponentially small fraction, even allowing new partial fibers for every basis. This preserves the complete kernel and row space. It does not preserve ternary output constraints, incidence girth or B131 membership. The given basis could be exceptional.

B137 randomized coefficient pairs independently across boards. Here **no new row direction outside the original span is allowed**. B156's binary-family statistic is replaced by an independent-density conclusion, with randomness after the map has been fixed.

## Why enough independent measurements survive

Write $b=\operatorname{rank} C$. Delete both global triple pools. In any dependency the three signed coefficients at ports 3,4,5 of one board lie on a line with all three entries nonzero for any nonzero vector, since the forms $(3,1),(3,6),(1,3)$ are pairwise independent. The board projection is surjective. The R3–R4 pair rows form cycles on roots, so one coefficient per cycle determines every root coefficient, including R5. This fixes the U3 rows, then all U coefficients, then V via V3, then W via W3. Inconsistencies can only reduce freedom. Growing girth gives $o(m)$ cycles. Thus
$$
 b\ge k-2m/3-o(m),\qquad b\log7-k\log T=\Omega(m).
$$
Indeed $1.86<\rho<1.88$, $\log7>1.94$, $\log T<1.20$ and $(1.86-2/3)1.94>1.88(1.20)$. The ratio bounds follow by comparing $3.318^{486}<7^{300}<3.317^{488}$.

## The old output as observed variable

Take independent rows $A$ spanning $C$, so $C=DA$ with $D$ injective. Split physical inputs into $d=Ax$ and complementary hidden coordinates. In [the slice proof](PHYSICAL.md) use $N=7^b,M=343^m/N,r=k$. First draw $R$ with independent uniform entries. Then $RD$ is iid uniform. The input kernel is
$$
 f(x)=T^k L^{\otimes3m}(x)/B^{3m},\qquad B=7/T.
$$
In the split coordinates every normalized transform slice is nonnegative since the linear change of basis just permutes the entries of $W^{\otimes3m}$. Let $F$ be its marginal on $d$. Since $B^{3m}=T^{\rho m}$, the origin and the B131 mass $Z$ bound $F(0)$ below and above by $T^{k-\rho m}$ and $T^{k-\rho m}Z$ respectively. Thus $F(0)=e^{o(m)}$. Only this upper estimate on the zero fiber and the rank surplus are needed.

For $u(a)=W^{\otimes3m}(A^\top a)$ we have $u=\widehat F/T^k\ge0$. Hence
$$
 \sum_a u(a)=NF(0)/T^k=e^{\Omega(m)},\qquad
 \sum_d F(d)^2/T^k=F(0)\frac{\sum u^2}{\sum u}.
$$
By injectivity, frequencies of physical weight below $\delta m$ number at most $\sum_{i\le\delta m}\binom{3m}i6^i$, exponentially smaller than the first sum for sufficiently small fixed $\delta$. Elsewhere $u\le W(1)^{\delta m}$ with $W(1)<1$. Thus the second expression is at most $e^{-am}$ for some $a>0$.

## Applying the moment proof

This marginal need not decay pointwise with observed weight. Delete $d=0$ and every fiber with $F(d)>e^{-am/2}$. Their total mass divided by $T^k$ is at most $F(0)/T^k+e^{-am/2}$ by the square estimate. This symmetric cut replaces the small ball. The uncut $D_2$ is at most $e^{-am}$ since $T\sum L^2/7<1$. The truncated $D'_v$ gains the additional factor $e^{-(v-2)am/2}$ for $v\ge2$. Use $d_*=a/3$ in B137. Choose the fixed even order in the slice proof large enough that $\log343/(q-2)<\min(a/4,\rho\log T/2)$ as well. Then the discarded fraction times $Y_{q-1}/Y_q$ is exponentially small.

For clarity, the following are all uses of observed geometry in the remaining [B137 argument](CORE.md).

* Use the exact span of the observed scalar columns in each loop. No coordinate projection vanishes after the cut. Outputs per row are exactly uniform on the span. No short right sides need counting. The hidden sum and dual pieces are unchanged.
* For any nonzero output frequency difference the folded shift is uniform, so the overlap estimate needs just the singleton $d=0$ after summing hidden letters.
* A retained observed input has uniform output. Two have independent outputs unless proportional, with just six scalar choices in the exceptional second moment. The physical marginal bound there is unchanged.

All errors are exponentially small in $m$. In the last step of B137 the relative variance of $X$ and expected relative excess of $D$ (the folded norm there) are exponentially small, as is the expected relative negative moment. Chebyshev and Markov therefore give exponentially small failure probability at a sufficiently small positive exponent. Finally a union bound over projective lines gives singular probability at most $(7^k-1)7^{-k}/6$. Condition on invertibility only now.

**Consequence.** An argument for repair based solely on this row space or on exact equality of outputs cannot suffice. Signed permutations preserve the ternary cube, so this proof gives no loss for that orbit. A next test is to find which translated spectral correlations distinguish the given sparse basis from almost all bases, while retaining the physical sum constraint.

## A sharp warning from the pentagon

The same conclusion holds for mixing the **optimal** pentagon diagonal on $m$ inputs. Substitute prime 5, $T=B=\sqrt5$, $r=k=b=m$, $N=5^m$, $M=1$ and $C=2I$. The input normalization is one, $F(0)=1$, rank surplus is $m\log(5)/2$, and $L(1)=1/(2\cos(\pi/5))$ lies strictly between zero and one. The normalized transform has maximum one only at zero and is nonnegative. Thus all strict estimates above hold, replacing six nonzero scalars by four and $\log343$ by $\log5$. Almost every invertible output change loses exponentially despite exact equality at the original basis.

Indeed every unit lower triangular output change succeeds. More generally $y_i=2x_i+g_i(x_{<i})$ works by the first differing input. The [keyed calibration](../../../../scripts/calibration_suite.py) is exactly this construction in systematic order with $x=(u,v+u^2)$ and $g_2=-2u^2$. Thus generic failure can coexist with a large family of exceptional successes, including nonlinear ones. No statement about G27 or a complementary graph functional follows.
