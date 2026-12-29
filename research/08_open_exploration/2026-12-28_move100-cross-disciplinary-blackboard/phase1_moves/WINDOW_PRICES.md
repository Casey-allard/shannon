# Simultaneous prices for consecutive lengths

The single auxiliary graph in [Diagonal](DIAGONAL.md) tests a single ratio. Taking separate minimizers loses the common denominator constraints. Here one weighted graph attains the full consecutive profile. Use [Advance](ADVANCE.md) notation and $L=7/2$.

For a finite nonempty set of lengths $I$, let $J_I(r)$ be the join of $\overline{G^i}$ for $i\in I$, with each vertex in component $i$ weighted $(r/7)^i$. Products multiply weights. Rational weights can be cleared by a common denominator and represented by independent clones with identical external neighborhoods. Real weights follow by continuity of each finite maximum. Then
$$
 r^{-j}\alpha(G^j J_I(r))=\max F(r)
$$
over rules using those lengths. In particular, the weighted maximum counts all lengths simultaneously.

## Finite common minimizer

For $j\ge D\ge1$ write $t_{j,D}$ for the largest root over positive rules with advances at most $D$ at output length $j$. These maxima increase weakly to $C_D$ by lifting. Then
$$
 t_{j,D}=\inf_{W\ne\varnothing}\max_{1\le d\le D}
 \left(\frac{\alpha(G^j W)}{\alpha(G^{j-d}W)}\right)^{1/d}.
$$
Indeed, every rule satisfies $\alpha(G^jW)\ge\sum_d h_d\alpha(G^{j-d}W)$ by the [translated join](BINOMIAL.md). At the maximizing root $t=t_{j,D}$ the numbers $h_dt^{-d}$ sum to one, ruling out strict improvement of all ratios.

For the reverse take $b=j-D$ and $W=J_{[b,j-1]}(t)$. Its exact profile is
$$
 \alpha(G^i W)=
 \begin{cases}
 t^b L^{i-b}&0\le i<b,\\
 t^i& b\le i\le j.
 \end{cases}
$$
At $j$ this follows by the maximum root, and at intermediate lengths the diagonal gives the lower bound. Any strict excess at $i$ would yield a positive rule by first passage, then lift to contradict maximality at $j$. Below $b$, each output edge cube sees at most one length $a$, contributing at most $2^a(t/7)^a\le(t/L)^b$. Count cubes as in Diagonal and use its construction at $a=b$. Rational approximation proves the infimum statement for ordinary graphs.

## A fixed window recovers the full price

Now put $t=C_D$ and $W_m=J_{[m,m+D-1]}(t)$. Define
$$
 P_k=\lim_{m\to\infty}\alpha(G^{m+k}W_m)/t^{m+k}
$$
for each integer $k$. Lifting makes this increasing weakly in $m$. For $k\le0$ the cube calculation gives $(t/L)^{-k}$. For $k\ge0$,
$$
 P_k=\sup_{d\le k\ \text{on the rule}}F(t),\qquad
 \frac{\alpha(G^k)}{t^k}\le P_k\le(c/t)^k .
$$
The supremum allows arbitrary absolute lengths. The upper estimate follows termwise from $F(c)\le1$, and copying $m$ letters gives the lower estimate.

To prove the equality, first $P_k=1$ for $0\le k<D$ by identity and first passage. For any fixed rule lift its output to $m+k$, apply the translated join with $W_m$, divide and take limits. Thus
$$
 P_k\ge\sum_d h_dt^{-d}P_{k-d}.
$$
There is a limiting positive rule vector on $1,\ldots,D$ with $\sum h_dt^{-d}=1$ by compactness (each coefficient is bounded by $c^d$). Apply the inequality to this vector by continuity. Induction gives $P_k\ge1$ for all $k\ge0$. Hence every rule with $d\le k$ gives $P_k\ge F(t)$. The converse holds by the definition of the window.

For $k\ge D$ the window already uses only positive advances $k-D+1,\ldots,k$. Thus $P_k\le(C_k/t)^k$ and $P_k=1$ iff $C_k=t$. Also $P_k^{1/k}\to c/t$. In particular $C_D=c$ iff all nonnegative limiting prices equal one. This reduction gives no uniform convergence estimate in $m$.

## Overshoot and the two-letter constraint

Write $\rho_k=\lim_m M(m+k,m)/7^m$, so $\rho_k=L^k$ for $k\le0$. The same translated join with $\overline{G^m}$ yields $\rho_k\ge\sum h_d\rho_{k-d}$. For the limiting vector above, subtract independent steps with law $p_d=h_dt^{-d}$ starting at $k>0$ until the location is $-O\le0$. Iterating the normalized inequality at most $k$ times gives
$$
 \rho_k/t^k\ge\mathbb E[(t/L)^O]\ge(t/L)^{D-1}.
$$
For $D=2$, let $A=\rho_1,B=\rho_2,x=h_1$, so $h_2=t^2-tx$. The inequalities at one and two give, when $t>A$,
$$
 (t^2-B)/(t-A)\le x\le (A-t^2/L)/(1-t/L).
$$
Even without strictness, $C_2=c$ requires $\rho_1\ge c^2/L>3.03432952$ by the audited lower bound. This constrains a limit, with no finite witness size implied.

No finite positive rule has root $T$. Its monic polynomial has rational coefficients after multiplication of $1-F$ by the highest power used. Every conjugate has modulus at most the root by the triangle inequality. The cyclotomic substitution $\zeta_{14}\mapsto\zeta_{14}^5$ sends $7\cos(\pi/7)/(1+\cos(\pi/7))$ to a value of modulus above seven since $\cos(5\pi/7)<-1/2$. This leaves unbounded lengths open.
