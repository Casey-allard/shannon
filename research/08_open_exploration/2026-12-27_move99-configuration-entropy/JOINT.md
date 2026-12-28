# A joint law criterion for sparse lists

[B63](G08-REVIEW.md) shows why conditioning independent draws on conflict can sample an exceptional part of the law. Here both endpoints have specified marginals, and we require high information for **each of two separate self-coupling problems**. The incidence between the two marginals only has to be a binary move. In particular the input marginal need not sit on an independent set. This removes a combinatorial restriction from the search in [M99.26](DISTANCE.md).

## Statement

Write $P=\log\Theta(C_7)$ in nats and $A_n=\alpha(C_7^{\boxtimes n})$. For a law of a length-$d$ word $W$ put
$$
 J(W)=\min\{I(W_1;W_2):\ W_i\stackrel{\rm law}=W,\ W_1\sim W_2\ {\rm a.s.}\},
$$
where $\sim$ includes equality. This is $I_*$ in [M99.24](HILBERT.md). It is at most $\log A_d$ by the scaling and energy argument there at $s=1$ (merge adjacent masses onto the endpoint of smaller outside potential until the support is independent). It adds on independent products, by subadditivity of the entropy of the paired blocks and the feasible product coupling.

Let $\mathcal L$ denote the supremal limsup of $\log L/n$ along lengths tending to infinity for independent labels of size $\ell=A_n e^{-o(n)}$, each with $L$ distinct options in its binary box $x+\{0,1\}^n$. Count all closed conflicts among outputs, including the entire own list. Require maximum degree at most $L e^{o(n)}$. The labels can be **any** codes of this rate. For the more restrictive question on subsets of particular optimizers only the necessary direction follows automatically.

For any joint law of $(X,Z)$ with $Z-X\in\{0,1\}^d$ a.s. write $a=\min(J(X),J(Z))$. Then
$$
 \boxed{\mathcal L=\lim_{r\uparrow P}\sup_{d,(X,Z):\,a>dr}\frac{H(Z\mid X)}d.}
$$
The limit exists by monotonicity and the diagonal law on independent labels. The same value is possible with maximum **other-label** degree $o(L)$. Positive $\mathcal L$ would imply strictness by [M99.26](DISTANCE.md). No positivity assumption enters the formula.

## From lists to laws

Choose a uniform label and uniform option. Label boxes are disjoint by independence. Thus $J(X)=\log\ell$, $H(Z)=\log(\ell L)$ and $H(Z\mid X)=\log L$. Any confusable copy of $Z$ given $Z$ has entropy at most the log maximum degree, so $J(Z)\ge\log\ell-o(n)$. This proves the upper bound.

## From laws to lists

Fix a block, a rational joint law and $0<dr<a$. On $N$ copies with all counts integral take $m=\lfloor e^{Ndr}\rfloor$ independent label draws uniform on the class with empirical law $X$. For each occurrence take the entire list of output sequences with the given joint counts against that label. By multinomial counting its size is
$$
 L_N=\exp(NH(Z\mid X)+O(\log N)).
$$
Constants may depend on the fixed block. Every associated label and option form a legal move. A uniform draw on this list averaged over the label is uniform on the output class, by permutation symmetry. Two different occurrences with independently sampled options give independent such draws, even though options within one list are highly dependent.

For either marginal $W$, two independent uniform draws of this type conflict with probability at most
$$
 \exp(-NJ(W)+O(\log N)).
$$
Indeed each allowed joint type has entropy at most $2H(W)-J(W)$ and the number of types is polynomial in $N$. This includes repeats. Consequently the expectations of

* the number of ordered conflicting pairs of distinct label occurrences divided by $m$, and
* the number of ordered conflicts of options from distinct occurrences divided by $mL_N^2$

are both at most $\exp(-N(a-dr)+O(\log N))$. Choose $0<2\eta<a-dr$. Some realization makes the sum at most $e^{-2\eta N}$ for all sufficiently large admissible $N$.

Discard every label in a label conflict. Remove options of other-label degree above $L_N e^{-\eta N}$, losing at most $m L_N e^{-\eta N}$ options in this step. Discard labels losing over half their list and equalize the rest at $\lceil L_N/2\rceil$. There remain $(1-o(1))m$ independent labels with other-label degree at most $2e^{-\eta N}$ times the retained list size. No independence assumption on the conflict indicators was used.

Approximate a real law by rational laws on the same support. For either marginal the liminf of $J$ is at least the original value by compactness of minimizing couplings and continuity of information. Thus the strict slack persists and the entropy loss tends to zero. Now take $r\uparrow P$, choosing a near-supremizing block and then $N$ sufficiently large at each step. The resulting dimensions have label rate tending to $P$ and hence $\log(A_{dN}/\ell)=o(dN)$. This proves the reverse bound.

## Finite obstruction without independent labels

For every such block law, $p\ge1$, $T=\vartheta(C_7)$ and $u=1/(2\cos(\pi/7))$,
$$
 H(Z\mid X)\le p(d\log T-a)+d\log(1+u^p).
$$
Apply [M99.24](HILBERT.md) to the retained uniform lists. Their excess $D=\log\ell-J(\text{output})$ is at most $\log(1+2e^{-\eta N})$. Divide by $N$, then let $dr\uparrow a$. When $a=0$ use $H(Z\mid X)\le d\log2$. The reflected move $-Z\to-X$ gives the same bound for $H(X\mid Z)$. This also holds for the pentagon with its own constants, excluding positive endpoint entropy even on nonlinear keyed controls. No claim uses a complement identity or extends the cycle kernel to the Haemers graph.

The criterion demands simultaneous near-maximal $J$ and positive conditional entropy per axis. A mere coupling with large distance can be deterministic, and a high entropy marginal alone does not guarantee directed moves. These are separate failure modes.
