# Counting the last surviving messages

[Sequential rounding](SEQUENTIAL_ROUNDING.md) charged every
commutator against the same projection that generates an outcome.
We separate measurement from survival testing. Unlike the
[stationary entropy proposal](../../../07_mechanism_campaigns/operation_c7_crash/phase0/fresh-eyes-generalist/PHASE_A_DIVERGENCE.md),
we allow collisions and delete them explicitly. Superoperators
also appear in [Krovi and Brun's hitting time calculation](https://arxiv.org/abs/quant-ph/0510136).
The proof below is self-contained.

## Last occurrence bound

On any finite simple graph with N vertices take projections $P_x$
on a common finite space. Write $\tau$ for normalized trace and
$B_x$ for the **closed** neighborhood. On Hermitian matrices with
normalized trace inner product set
$$
 L_x Z=\sum_y[Z-(I-P_y)Z(I-P_y)
                  -{\bf1}_{y\notin B_x}P_y Z P_y].
$$
Each summand is an orthogonal projection. In particular
$$
 \langle F,L_x F\rangle=
 \sum_y\|[P_y,F]\|_2^2+\sum_{y\in B_x}\|P_y F P_y\|_2^2 .
$$
With $A_x=L_x^+(P_x)$ using the Moore–Penrose inverse,
$0\le A_x\le I$ and for arbitrary Hermitian tests $F_x$
$$
 \alpha\ge\sum_x\tau(A_x)\ge\sum_x\tau(P_x A_x)
 \ge\sum_x\frac{\tau(P_x F_x)^2}{\langle F_x,L_x F_x\rangle}.
 \tag{1}
$$
Zero denominators give zero terms. All inequalities are tight
simultaneously on scalar indicators of a maximum independent set.
This applies equally to nonlinear pentagon codes and Haemers
controls. No new spectral point or upper bound is asserted.

Start at I in normalized trace. At every step choose a uniform
independent vertex y and measure $P_y$ versus $I-P_y$. Sum over
earlier outcomes to retain I. Keep a yes at x iff no later yes
belongs to $B_x$. This discards all but the last occurrence at
each vertex and gives an independent set on every path. Over m
steps the expected contribution of x is the normalized trace of
$$
 A_{x,m}=N^{-1}\sum_{j=0}^{m-1}(I-L_x/N)^j(P_x).
$$
Indeed a yes with j later steps starts with unnormalized density
$P_x/N$. Summing surviving histories applies exactly the averaged
map in parentheses j times. Add by linearity over times and x.
This map preserves positivity. Since
$L_x(I)=\sum_{y\in B_x}P_y\ge P_x$, telescoping gives
$0\le A_{x,m}\le I$. The term for y=x in $L_x$ fixes $P_x$,
so $P_x$ is orthogonal to the kernel. The spectrum of $L_x$
lies in $[0,N]$, giving convergence to $A_x$. This proves the
first inequality. Positivity gives the second. Cauchy–Schwarz
on the range gives the third with equality there at $F_x=A_x$.

## A necessary slow component

Use the translation orbit of P on the regular representation
of the word group. Translate F the same way. With ordinary
trace and $B=\{0,\pm1\}^n$, put
$$
 D(F)=\sum_h\operatorname{Tr}|[P_h,F]|^2+
            \sum_{h\in B}\operatorname{Tr}((P_h F P_h)^2).
$$
Then $\alpha\ge(\operatorname{Tr}PF)^2/D(F)$, since N cancels
the trace normalization. The maximum is exactly $\alpha$ by
projecting onto a code in point basis and taking F=P.
At F=P this gives $r^2/(r+C+H)$ in the previous notation.
For fixed P the optimized value is $\operatorname{Tr}PA$
where $A=L_0^+P$. It cannot exceed r.

To reach theta T along unbounded lengths with prescribed
projections of rank $r=T^{n+o(n)}$ using this optimized quotient,
it is necessary and sufficient to have positive contractions F with
$$
 \operatorname{Tr}F\le T^n,\quad
 \operatorname{Tr}PF\ge r e^{-o(n)},\quad D(F)\le r e^{o(n)} .
$$
Sufficiency follows by substitution. For necessity take F=A,
since $\operatorname{Tr}A\le\alpha\le T^n$ and
$D(A)=\operatorname{Tr}PA$.

For flat Fourier diagonal $r/N$, $\sum_h P_h=rI$.
The positive Hilbert space contraction
$K(Z)=r^{-1}\sum_h P_h Z P_h$ satisfies
$$
 D(F)=2r\langle F,(I-K)F\rangle_{\rm Tr}
          +\sum_{h\in B}\operatorname{Tr}((P_h F P_h)^2).
$$
Thus for every fixed $\epsilon>0$ a necessary condition is
$$
 \|\Pi_{[1-e^{\epsilon n}/r,1]}(K) P\|_{\rm HS}^2
 \ge r e^{-o(n)} .
$$
Indeed outside the window F has squared Hilbert–Schmidt norm
at most $r e^{-\epsilon n+o(n)}$. Its contribution to the
pairing with P is negligible. Inside, use Cauchy–Schwarz and
$\operatorname{Tr}F^2\le T^n$. The scalar identity accounts
for only $r^2/N$. The closed-neighborhood term must also be
small on the same test.

## Exponential separation on a flat orbit

Take any code S of size k in n positions. Split it into two
parts of sizes differing by at most one. In an extra seven-state
register use $Q_s$ projecting onto the point 0 for the first part,
and onto the unit vector $7^{-1/2}(\exp(2\pi i j^2/7))_j$ for
the second. The seven cyclic shifts of either vector form an
orthonormal basis by the geometric sum. Cross-basis squared
overlaps are all $1/7$. In point basis take
$$
 P=\sum_{s\in S}|s\rangle\langle s|\otimes Q_s,\qquad
 F=\sum_{s\in S}|s\rangle\langle s|\otimes I_7 .
$$
P has flat Fourier diagonal by orthogonality of the shifts.
Forbidden nonidentity translates have zero overlap. Summing
over all shifts counts each ordered pair of opposite types once
per register shift. Each such rank-one commutator has squared
norm $2(1/7)(6/7)$. Consequently
$$
 H=0,\qquad C=(24/7)\lfloor k/2\rfloor\lceil k/2\rceil.
$$
The old certificate stays bounded even as k grows exponentially.
But F commutes with every translate, and only the three register
shifts with zero base displacement contribute to the closed term,
so $D(F)=3k$ and $\operatorname{Tr}PF=k$. This gives $k/3$
and transfers the entire root rate. The example tests the
estimator and requires S as input. Five in place of seven works
on the pentagon with the corresponding constants.
