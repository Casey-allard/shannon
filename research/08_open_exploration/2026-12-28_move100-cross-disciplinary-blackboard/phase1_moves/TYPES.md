# Complementary types at one minimizing point

[Transfer](TRANSFER.md) establishes a regularized identity for every vertex-transitive graph at the same successively minimizing spectral point $f$. Here the base graph may be irregular. The [curvature audit](../../2026-12-20_2026-12-20_curvature-asymmetry/notes/theory_audit.md) warned that the entropy difference $H-F$ cannot simply be used as a spectral point. Instead realize it as a limit on **complements after taking the power and restricting to one type**.

For a nonempty finite graph $Y$ and rational distribution $P$ on its vertices, write $T_n$ for the induced graph on words of exact type $P$ in $Y^n$, using admissible lengths. Denote the logarithmic probabilistic refinement by $F_f(Y,P)=\lim n^{-1}\log f(T_n)$ in nats, as in [Vrana](https://arxiv.org/abs/1903.01857). Then
$$
 \lim_n\frac{\log f(\overline{T_n})}{n}=H(P)-F_f(Y,P).
$$
This also holds at theta by vertex transitivity of the types and theta complement equality.

### Proof with the finite cost

For vertex-transitive $B$ and nonempty induced $D$, one has $f(B)\le |B| f(D)/|D|$. Indeed cover $B^j$ with at most $\lceil(1+j\log |B|)(|B|/|D|)^j\rceil$ translates of $D^j$ by independent random automorphisms and a union bound. Assign each vertex to one covering copy. This preserves separation into the disjoint union. Take roots. The reviewer supplied this exact averaging bound.

Consequently $L_n=|T_n|/f(\overline{T_n})$ is supermultiplicative. Use the induced subset $T_n T_m$ of $T_{n+m}$ and the fact that $\overline{T_n T_m}$ contains the strong product of the complements as a spanning subgraph. The diagonal gives $L_n\le f(T_n)$. Conversely $L_{mk}\ge |T_m|^k/f(\overline{T_m^k})$. Taking $k$-th roots and applying Transfer to the fixed transitive graph $T_m$ gives limit inferior at least $f(T_m)$. Hence
$$
 \sup_n\frac1n\log L_n=F_f(Y,P).
$$
Supermultiplicativity gives convergence. The same averaging argument on $T_{mk}$ gives
$$
 0\le F_f(Y,P)-m^{-1}\log f(T_m)
 \le H(P)-m^{-1}\log|T_m|\le |V(Y)|\log(m+1)/m.
$$
This last estimate concerns the ordinary type value. It supplies no such speed of convergence for $L_m$.

### Uniformity and the complementary function

Allow varying types $P_n\to P$. Still $n^{-1}\log L_n(P_n)\to F_f(Y,P)$. The upper bound follows from the finite inequality and continuity. For the lower bound choose a rational $Q$ on the support of $P$ with $P_i>(1-\epsilon)Q_i$ there. Take an admissible $m$ with $m^{-1}\log L_m(Q)\ge F_f(Y,Q)-\epsilon$. For large $n$ one can fit $\lfloor(1-\epsilon)n/m\rfloor$ such blocks inside the counts of $P_n$, filling the remaining positions by a fixed word. The induced-subset argument gives at least the product of their $L_m$ values since a singleton contributes one. Send $\epsilon$ down to zero with $Q\to P$. By compactness this is uniform over types on a fixed alphabet. There is no dimension-free claim.

Partitioning into polynomially many types, the whole graph value lies between their maximum and their sum. Therefore
$$
 \lim_n f(\overline{Y^n})^{1/n}
 =\exp\max_P\big(H(P)-F_f(Y,P)\big).
$$
This realizes the complementary function of Vrana, Section 4, for these selected points.

### Fixed frequencies and the weighted gap

Write $C(Y,P)=\lim_n n^{-1}\log\alpha(T_n)$ on admissible lengths. Concatenation gives the limit. Let $\mathcal L$ range over points obtained by all orders of successive minimization. For each rational $P$,
$$
 F_\vartheta(Y,P)-C(Y,P)
 =\sup_{f\in\mathcal L}\lim_n\frac1n\log
 \frac{f(\overline{T_n})}{\vartheta(\overline{T_n})}.
$$
Indeed $F_f\ge C$ and the complementary identity converts each limit to $F_\vartheta-F_f$. To approach equality, order $T_m$ first. Then $f(T_m)=\Theta(T_m)\le\exp(m C(Y,P))$ by concatenation. The finite cost above tends to zero. This argument need not select the same point for all $m$.

For integer weights $q_i\ge1$ let $Y[q]$ replace each vertex by $q_i$ independent clones, joining all pairs of clones on base edges. Then
$$
 \sup_q\log\frac{\vartheta(Y[q])}{\Theta(Y[q])}
 =\sup_{P\text{ rational}}\big(F_\vartheta(Y,P)-C(Y,P)\big).
$$
For the upper bound, partition the power of the blowup by base type. A type becomes $T_n$ with a constant independent multiplicity $\exp(nP\cdot\log q)$. Independence scales exactly with that multiplicity, and theta does too by the diagonal lift of an optimal trace-one Gram and the disjoint-copy upper bound. Thus the weighted theta exponent maximizes $F_\vartheta+P\cdot\log q$ by continuity, and weighted capacity dominates $C+P\cdot\log q$ at every rational type. For the reverse, fix $f\in\mathcal L$ and an interior law $P$. Choose real log weights $w$ so $P$ maximizes $F_f(Y,Q)+Q\cdot w$ by a supporting plane. Approximate $w$ up to additive constants by logs of positive integer weights. The disjoint-copy upper bound shows $\log f(Y[q])\le\max_Q(F_f(Y,Q)+Q\cdot\log q)$. Evaluating weighted theta at $P$ gives a log gap at least $F_\vartheta(Y,P)-F_f(Y,P)$ in the limit. Approximate boundary laws by interior ones and use the fixed-type result. Independent review suggested this supporting-plane argument.

### Implication for the heptagon

At uniform $P$ on $C_7$, transitivity and concavity give $F_f=\log f(C_7)$. Ordering $C_7$ first therefore achieves the supremum above for this type. In particular $C(C_7,P)=\log c$ by averaging translates or by the fixed-type formula. For this one point the complementary-type log ratio is exactly $\log(T/c)$ at uniform and at least $F_\vartheta(C_7,Q)-\log c$ at **every** law $Q$, using converging types. A strict gap would persist on an entire neighborhood of uniform.

The [Step 19 pentagon](../../../06_socratic_steps/socratic_step19_blackboard/blackboard/r3_pentagon_reduction_digest.md) supplies another test at the same point. For $q=(359,19,8,8,348)$ its separation-preserving map into $G^5$ implies $f(C_5[q])\le c^5$. Constant independent blowups scale exactly at $f$ by [multiplicative substitution](TRANSFER.md#substitution-is-multiplicative-at-the-selected-point). Thus at **each** law maximizing weighted pentagon theta the complementary-type log ratio at this point is at least
$$
 \log\vartheta(C_5[q])-5\log c.
$$
Indeed restricting to any base type gives $F_f(C_5,Q)+Q\cdot\log q\le5\log c$. This has the lower-bound direction from Step 19. Showing the ratio has nonpositive exponent there would give $c\ge\vartheta(C_5[q])^{1/5}$, still below $T$. The uniform pentagon alone has zero fixed-type gap by its five-word square. None of the identities determines the sign at the nonuniform test.
