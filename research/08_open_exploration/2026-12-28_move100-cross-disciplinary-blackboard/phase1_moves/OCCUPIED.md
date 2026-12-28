# Continuation width charged to occupied coordinates

**Theorem.** Take separated partial words on $n$ sites of $C_7$ with $d(w)\ge1$ fixed letters. Give the words **any** probability law $p$. Write $D=\mathbb E_p d$ and $T=\vartheta(C_7)$. Choose any site order and mark the cuts with at most $W$ distinct nonempty suffix languages. For fixed $W,\delta>0$, suppose
$$
 \sum_{i:\,\text{cut before }i\text{ marked}}\Pr_p(w_i\ne *)\ \ge\ \delta n.
$$
Then $H(p)\le D\log T-\epsilon(W,\delta)n$ for some $\epsilon>0$ independent of $n$. In particular if $\sum_w r^{-d(w)}=1$ and $p_w=r^{-d(w)}$, then $r\le T\exp(-\epsilon)$. Positions here are individual letters. A free five-block contributes five stars. This need not put a useful bound on a recursion with very sparse occupancy.

[SWITCH](SWITCH.md) prices every letter equally. Simply ignoring stars in its proof fails because a trajectory supported only on free letters can carry weight one with no arithmetic contradiction. In contrast to a stationary Markov ansatz on letters ([FE-10](../../../07_mechanism_campaigns/operation_c7_crash/phase0/fresh-eyes-generalist/PHASE_A_DIVERGENCE.md)), use the **actual flow** across cuts. Entropy forces positive-cost edges to survive selection of a recurrent component.

## Entropy balance on each transition

Keep marked cuts and endpoints. Use the continuation graphs and positive norm balls of SWITCH. A transition $e:i\to j$ emits an intervening partial block, of cost $k_e$ fixed letters. Put $M_{ji}=\sum_{e:i\to j} T^{-k_e}$. This contracts the norms exactly as in SWITCH using the handle at stars. Full transitions from one state are deterministic given the emitted block. The same prefix argument uses absence of a separating letter in place of confusability.

At a cut let $\pi$ be the state marginal. Maximize
$$
 F(\pi)=\sum_i\pi_i\log x_i
$$
over the positive norm ball, choosing zero on unused states. The simplex is feasible so the maximum is finite. On the support the maximizer is unique by strict concavity. Its dual norming vector is $y_i=\pi_i/x_i$ there, zero elsewhere, by the supporting derivative. In particular $0\le x_i,y_i\le1$. Use primes for the next cut. Let $p_e$ be the edge flows and $q_e=p_e/\pi'_j$ for a positive target. Define the loss
$$
 L=F(\pi')-F(\pi)+\mathbb E k_e\log T-H(e\mid j).
$$
It is the sum of two nonnegative terms
$$
 F(\pi')-\sum_{j:\pi'_j>0}\pi'_j\log(Mx)_j
 \quad+\quad
 \sum_{j:\pi'_j>0}\pi'_j
 D_{\rm KL}\left(q_{\cdot\mid j}\ \middle\|
 \left(\frac{x_i T^{-k_e}}{(Mx)_j}\right)_{e:i\to j}\right).
$$
The first uses contraction, the second compares the incoming edge law with the normalized incoming weights. Endpoint potentials vanish. The word determines its edge sequence and conversely. Reading backwards gives $H(p)\le\sum H(e\mid j)$ since the future determines the next state. Thus $\sum L\le D\log T-H(p)$.

## A positive-cost recurrent component

If the claim fails, take an unbounded length sequence with right-hand deficit $o(n)$. Bounded lengths cannot yield zero deficit. Indeed Bessel gives $\sum T^{-d}\le1$ and equality is impossible by evaluating the purported equation at a conjugate of larger modulus. Relative entropy then gives strictness for each fixed family.

Root uniformly among steps as in SWITCH. There are at least $\delta n$ steps and average length at most $1/\delta$. Local labels are tight and countable. Include both optimizing vectors, flows and state probabilities in the compact coordinates. The limiting stationary path has probability at least $\delta$ of a fixed first letter of a step under its edge flow, since this is a bounded local statistic. Also $L=0$ almost surely. For continuity of $F$, feasible vectors may be mixed by a fixed arbitrarily small amount with a strictly positive vector in the ball, at most losing minus the log of the retained fraction. The resulting truncated maximum is continuous uniformly in the marginal.

On positive states of the limit, the primal vectors still maximize the objective by this continuity and upper semicontinuity of the log objective (including at zero). Delete zero-probability states on both sides of each transition. The two loss terms still vanish by applying the decomposition to the reduced vectors with zero entries outside the supports. Hence
$$
 x'=Mx,\qquad p_e=x_i T^{-k_e}y'_j,\qquad y=M^\top y'
$$
on the retained states. The first identity uses uniqueness there and the last follows from summing the second. Every retained edge has positive flow.

Use the common-descendant components of SWITCH section 3. Every component has a predecessor and successor and their correspondence is bijective by stationarity. Choose one uniformly and propagate it, a stationary lift since the number is constant along a path. The chance of retaining a positive-cost edge at the origin is positive since the number of components is at most $W$. On that component the primal norm is nonincreasing along the path by contraction, hence constant almost surely. Normalize it to one and rescale the dual so its pairing is one (the component's flow mass is constant). The rank-one limit in SWITCH section 3 uses only the positive transport identities, boundedly many states and eventual common-descendant connectivity on this component.

## Return with a nonzero charge

Restrict the positive-probability event in SWITCH section 4 further to starts with a positive-cost edge on the chosen component, **before** selecting a minimal algebraic set. The possible finite return words are still countable. The argument there gives a strictly positive square return matrix $P(T)$ with spectral radius one. At least one entry contains a positive-cost path since every retained edge continues. Entries of $P(t)$ are polynomials in $t^{-1}$ with nonnegative integer coefficients.

For the conjugate $T'$ with $|T'|>T$, the identity $\det(I-P(T))=0$ implies $\det(I-P(T'))=0$. But
$$
 1\le\rho(P(T'))\le\rho(P(|T'|))<\rho(P(T))=1.
$$
The middle comparison follows by absolute values of powers. The strict comparison uses positivity and a strict decrease in at least one entry. This contradiction proves the theorem. The pentagon has equal conjugate modulus and escapes. No graph-spectrum functional or claim about the Haemers graph is needed.

## Scope

For ordinary words, even approximate concentration on a fixed number of continuation sets at many cuts is excluded. If at least $\delta n$ cuts each have a selection of at most $W$ states whose omitted probabilities under the uniform law sum across those cuts to $o(n)$, at least half the words miss the selected states on $o(n)$ cuts by Markov. Fix the pattern of missed cuts at subexponential cost. At every remaining selected cut the retained subcode has at most $W$ residual languages. Restrictions at earlier cuts are determined by the prefix, and all later restrictions depend only on the current original state and suffix. This contradicts SWITCH at theta rate.

The threshold cannot be extended by compactness to arbitrary diverging widths. For any $b(n)\to\infty$, repeat maximum codes of length $k\to\infty$ with $k=o(n)$ and $7^k\le b(n)$, padding the remainder. Width never exceeds $b(n)$ in the block order, while the root tends to the actual capacity. The unanswered case is how the loss scales on growing supports.
