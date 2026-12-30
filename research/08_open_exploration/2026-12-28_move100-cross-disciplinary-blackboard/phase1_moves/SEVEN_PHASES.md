# All seven relative phases are necessary at the Lovász rate

[Rotation and the complementary path](ROTATING_PHASE.md) · [G180](../G180.md#adjudication) · [exact integer certificate](../checks/six_phase.py)

[G180](../G180.md) defeats counting folded contacts in a relaxed pair table. [FOCUS](FOCUS.md) uses first separation with the given physical labels. Instead assign each **actual** pair of messages to any one place that distinguishes them, then allow arbitrary new labels independently per message and place. A strict ceiling on even one omitted relative phase gives a test against these redesigns.

## The last missing residue

Group the positions of a length $2m$ code into ordered pairs in any way. A label $(a,b)$ has residue $b-3a$ modulo seven. Let H be the induced confusability graph retaining residues 0 through 5. Put $B=11.0051$, $Q=T^2$.

**Certified bound.** $\vartheta(H)\le B<Q$. By translating, reflecting and interchanging the letters, this applies to omission of any one residue for slopes $\pm3,\pm2$. This is stronger in scope than the cycle ceiling for five residues. It supplies no lower bound for six.

The checker specifies a symmetric Y in millionths supported on edges, with zero diagonal, and proves
$$
 BI+Y-\mathbf1\mathbf1^t\succ0
$$
by exact fraction-free elimination on 42 indices. The entries were suggested by a floating-point SDP and every leading minor is positive after rounding. The cubic for $c=\cos(\pi/7)$ follows from the seventh roots of unity. It is increasing for $c\ge4/5$ and the cosine exceeds $4/5$ by the elementary quadratic lower bound. The check brackets c from below there. Thus $B<(7c/(1+c))^2$. Adjoin a first coordinate one to a Gram factor of the displayed residual and divide vectors by $\sqrt B$. Distinguishable labels are orthogonal with squared overlap $1/B$ on the common first axis. Apply [Lovász's tensor argument](https://www.sfu.ca/~mdevos/notes/semidef/lovasz-theta.pdf). At unrestricted sites use the ordinary pair representation of cost Q.

## How costly is changing both paths?

For each pair of different messages pick one distinguishing site among the m pairs. Let $E_i$ be the set assigned to site i. This partitions the complete graph. Choose any k sites. On each, independently give every message a new label from H. One can also use eleven noiseless labels at a site, with cost 11 instead of B. Labels may depend on the entire message, including all future choices. Let R consist of assigned edges at changed sites where the new labels fail to separate. Then
$$
 \alpha(R)\le Q^{m-k}B^k,\qquad
 1+\bar d(R)\ge \frac{M}{Q^m}(Q/B)^k.
$$
Any independent set still separates using the chosen witnesses. Apply the tensor bound, then the random-order independent set bound. If assignments are chosen **after** redesign to avoid lost edges, the best R consists precisely of old pairs with no surviving original witness. Even if newly created witnesses are allowed, the actual confusability graph after redesign obeys the same inequalities directly by the tensor bound.

For $M=Q^m e^{-o(m)}$, changing any positive fraction of sites forces exponential average degree. Concretely, fix $0<\delta<1$ and $0<c<\delta\log(Q/B)$. Fewer than $\lceil\delta m\rceil$ sites can individually admit redesigns with mean failed degree at most $e^{cm}$ on their own assigned edges. Otherwise combine those redesigns and sum the degrees. This holds for **every** assignment. For any fixed such threshold below the stated exponent, this rules out a positive fraction $\delta$ of easy sites. For a subexponential threshold the easy fraction tends to zero. The conclusion persists after thinning by $e^{-o(m)}$ or adding $o(m)$ pairs of padding.

## A local matrix test on the same messages

This refines the mean-degree test. It can detect incompatibility even when a few dense groups absorb many failures. Use [prefix prices](PREDICTION.md) on a chain of graphs on the M messages. Start with the complete graph $G_0$. At step i remove $E_i$ to get $G_i$. For each graph maximize
$$
 F_i=\sum_x p_x\log z_i(x)
$$
using $p_x=1/M$ and squared overlaps z of a unit handle with unit vectors orthogonal at nonedges. Then $F_0=0$, $F_m=-\log M$. Positive maxima coordinates exist by compactness and feasibility of orthogonal vectors.

Write $a_x$ for these vectors before step i. After that step take vectors $b_x$ orthogonal at edges of $G_i$ with squared overlaps $p_x/z_i(x)$. These exist by [theta body antiblocking](https://arxiv.org/pdf/math/9312214#page=35). Indeed squared overlaps form a convex set by direct sums, so the supporting derivative at the optimum gives $\sum p_x z(x)/z_i(x)\le1$ for every feasible z. Choose signs to make overlaps nonnegative.

Let $D_i$ be the Gram matrix of $\sqrt{p_x}\,a_x\otimes b_x$. Its diagonal is p and its only possible off-diagonal entries lie in $E_i$. Projection onto the two handles and Jensen give
$$
 \mathbf1^t D_i\mathbf1\ge
 \left(\sum_x p_x\sqrt{z_{i-1}(x)/z_i(x)}\right)^2
 \ge e^{F_{i-1}-F_i}.
$$

Split $D_i$ in **any exact sum** of PSD matrices respecting the same off-diagonal zeros. In each summand consider the graph of nonzero off-diagonal entries. If it can be labeled by H with every edge distinguished, call its trace cheap. This includes any component whose physical labels omit a phase. The labels and missing phases may vary across summands. Let $w_i$ be total cheap trace. For any summand L with Gram vectors $v_x$, tensor each with the label representation of cost B if cheap and Q otherwise. The tensors are pairwise orthogonal. Project their sum onto the handle in the label factor to get $\mathbf1^t L\mathbf1\le B\operatorname{tr}L$ or the corresponding Q bound. Hence
$$
 \boxed{\log(Q^m/M)\ \ge\ \sum_i -\log(1-(1-B/Q)w_i)\ \ge\ (1-B/Q)\sum_i w_i.}
$$
The test also allows eleven colors as cheap labels. Counting diagonal entries once without reproducing the off-diagonal matrix is insufficient. At a near-theta rate the total cheap trace is sublinear for every chain and split. Conversely a uniform positive fraction for some choice on every sufficiently large candidate would prove strictness. No such lower bound has been proved. An independent reviewer checked the contraction for prefix order. The arbitrary edge order follows here by using the nested graphs on the same vertex set.

## What could force a loss?

The tempting one-pair induction would always puncture two coordinates retaining at least $M/11$ separated messages. It already fails at [367 words in five letters and the exact cube bound 33](../../../../RESULTS.md). No two positions of that code can be replaced by eleven noiseless colors preserving separation, since $11\cdot33=363$. [G181](../G181.md#adjudication) corrects the earlier extension to H. The theta bound B cannot simply multiply the independence number 33. Repeated copies give the same obstacle to recoding within one factor while preserving all messages. This says nothing against joint changes on a positive fraction of sites. For the C5 diagonal the full pair costs five and already fits one slope-two residue, so no analogous strict six-phase input is available. The matrix argument uses no assumption of theta equality for W32.3, the nonlinear pentagon or Haemers.

A different sufficient target uses whole batches of punctures. For every sufficiently large m and every code of size at least $Q^m e^{-\eta m}$, seek some $\delta m\le k\le m/2$ pairs whose deletion retains a separated subcode of size at least $M e^{-\gamma k}/11^k$, with fixed $\eta,\delta>0$ and $\gamma<\log(Q/11)$. Then the residual bound $Q^{m-k}$ immediately forces a uniform gap. Conversely equality requires failing this for every fixed positive fraction even when the removed pairs are chosen adaptively. The single-block counterexample requires testing correlated batches before arguing from local losses.


## First batch control and the remaining choice

The eleven-color obstruction genuinely disappears under a coordinated change. In the product of $2h$ copies of the 367 code, take h even and puncture **all** positions in h factors, i.e. $k=5h/2$ pairs. Retain one message on each removed factor and all messages on each untouched factor. The cost $367^h$ is strictly less than $11^k$ since $367^2=134689<161051=11^5$. Equivalently the removed messages fit injectively into k eleven-valued symbols. This contrasts with any single pair taken inside a factor. Factor mixing is a real change of premise, not a consequence for arbitrary codes.

More generally let c be the unknown capacity and consider any $c^{2m}e^{-o(m)}$ family. The best retained size after any k punctured pairs is bounded by $c^{2(m-k)}$. Thus even the very best choice must lose a factor at least $c^{2k}e^{-o(m)}$. A bound uniform over all actual codes giving a factor strictly below $Q^k$ for some macroscopic batch would be substantive. Replacing M itself by $Q^m$ in a proposed selection estimate is circular. The remaining local alternative is to find a positive trace fraction in the matrix test using the fact that the same messages are present at every cut.
