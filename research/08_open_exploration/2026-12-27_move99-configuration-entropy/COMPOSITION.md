# Two successive contacts and a single ambient comparison

The [B71 model](SHADOW.md) lacks the exact orthogonality needed here. [B70](WALKS.md) deals with fixed walks but does not compare their endpoints with a second kernel on the same code at a vanishing reset probability.

For [LOCALIZED](LOCALIZED.md) let $U=P-zA$ and $D=P-Q$, so $B=U-pD$. Take $p$ small and $z=o(p)$ nonnegative, including zero. Define $V=D U^\dagger D$ using the spectral pseudoinverse and
$$
 G=U-2pD+p^2 V .
$$
For any actual code $C$, with $F=B^{\otimes n}[C,C]$,
$$
 F^2\preceq G^{\otimes n}[C,C]\preceq F .
$$
Indeed $0\preceq B\preceq U$ and all factors commute. Put $K=U^{\dagger/2} B U^{\dagger/2}$, a positive contraction. The columns of $E=(U^{1/2})^{\otimes n}[:,C]$ are orthonormal. Then $F=E^\top K^{\otimes n} E$, and replacing the intervening $EE^\top$ by the identity in the square gives the first inequality because $BU^\dagger B=G$. The second follows from $K^2\preceq K$.

As $z\to0$, $V\to P-2Q+P^3/w^2$ since $D$ vanishes on the two zero modes of $P$. Consequently the gap-three entry of $G$ is $(u^3/w^2+o(1))p^2$ and the gap-two entry is $2pt+O(p^2)$. Both are positive eventually. At gaps zero and one the entries converge to $1,u$. For a unit Perron vector $f$ of $F$, the ambient form is between $\lambda^2$ and $\lambda$. Under case B the logarithmic loss between the two is $o(k)$.

Under the direct probability law proportional to $f_x f_y G^{\otimes n}(x,y)$ the expected count of threes is $O(np^2)$. At any designated site, the distance-three contribution is bounded entrywise by replacing its factor by $G_{03}J$, which costs at most $7G_{03}/\lambda_0(G)$ in the quadratic form, where $\lambda_0$ denotes the constant eigenvalue. The same argument at every specified set of sites bounds all inclusion probabilities by powers of this cost.

On the other hand, under the law of two independent partners conditional on the same stationary start, the endpoints have weights $f_x f_y (F^2)_{xy}/\lambda^2$. In case B the [adaptive estimate](LAYERS.md#avoidance-of-adaptive-small-sets) gives $o(k)$ mutual threes in probability. This leaves a scale difference. Opposite ones can also give extra mutual twos beyond the $(2\mu-o(1))k$ from private positions.

**First missing implication.** PSD comparison alone does not order the entries on gap-three pairs. Even $\begin{pmatrix}1&1\\1&1\end{pmatrix}\preceq2I$ loses all off-diagonal mass on the right. Nor does an $o(k)$ log loss imply a bounded ratio. The open question is whether physical code geometry forces the same $O(np^2)$ expected count of threes for the two-step endpoints under the sparse-contact hypotheses. A proof would constrain how adjacent moves coexist with separations at the same starting words. A counterexample should track the gap between the two quadratic forms and the exact cost of conditioning on an intermediate codeword. No assumption $k\ll\sqrt n$ is justified by the rate hypothesis.

## Quantitative range for the two-step expectation

Let $m$ be the expected number of ones in a single step. At a uniform site and stationary start, write $h_d$ for the conditional vector of LOCALIZED indexed relative to the starting letter, and $b=B_{01}$. Put $s_1=h_{-1}+h_1$, $s_2=h_{-2}+h_2$. Then $bs_1\le1$, $\mathbb E bs_1=m/n$ and the expected number $N$ of mutual threes is exactly
$$
 N=2n\mathbb E\big[bpt(h_1 h_{-2}+h_{-1} h_2)+(pt)^2 h_2 h_{-2}\big].
$$
In B, mean-square convergence gives the lower bound $(2t^2R_{02}^2+o(1))np^2$ from the last term alone. In particular any upper estimate of that order would be sharp in scale.

For the upper estimate put $Y=\|Bh-\mathbf1\|_\infty$, with the starting letter translated to zero. The translation argument in RESET gives $\mathbb E Y^2=O((\log(1/\lambda)+nz)/(np))$ by the Fourier product ratio bound. Since $s_2\le 7(1+Y)/(w-2z)$, the expected product $\mathbb E bs_1 s_2$ is $O(m/n+\mathbb E Y^2)$ by splitting at $Y=1$. Also $\mathbb E s_2^2=O(1)$ in B. Thus
$$
 N=O(np^2+pm+\log(1/\lambda)+nz)=o(k).
$$
This strengthens the probability conclusion to an expectation. The uncontrolled terms can still dominate $np^2$. A bound on the log deficit alone does not control $m$ at order $k$.
