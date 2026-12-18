# A three-word obstruction to a theta-flat four-point lift

Base revision `af36157bcd19253691ae7ccd0d87d389b6ccf6d6`. The Stage 22 triple witness assigns positive mass to a configuration whose neighborhood forces the Lovász smoothing field to be less than one-third of its proposed flat value. This gives an exact local obstruction to extending that particular triple to full order-two Boolean moment PSD. Stage 23 had already rejected its fixed pair by a conditioned PSD computation. The contribution here is the explicit three-word reason for the triple, its quantitative defect, and a comparison with the simultaneous feasible lift under SA4 and fixed cardinality. [Stage 23 conditioned PSD](../../../02_discovery_stages/stage23/cycle1/wedge_d_c1.md) · [Stage 26 marginal test](CYCLE2_FOUR_POINT_COFACES.md) · [Cycle 3 incidence certificates](cycle3_incidence/)

## The neighborhood

In two coordinates take the three codewords $T=\{(0,0),(2,3),(3,0)\}$ and center $x=(2,1)$. In the $3$ by $3$ box about $x$ the only point that can coexist with all three anchors, with repeats allowed, is $(3,0)$ itself. Indeed the candidates in row 1 confined to columns $0,1$ conflict with $(0,0)$, and column 2 there conflicts with $(2,3)$. In rows 2 and 3, columns $0,1$ conflict with $(3,0)$ except for that anchor itself, and column 2 conflicts with $(2,3)$. The sole occupant differs from $x$ in both coordinates. Append the same symbols to every anchor and the center in any other coordinates. Every point in the larger center box is still confusable there with each anchor in these additional coordinates. A point whose first two symbols are $(3,0)$ survives only if its suffix agrees exactly with that anchor.

Write $a=1/(2\cos(\pi/7))$, $z=1+2a$, $\vartheta=7/z$, and $\mu(0)=1/z$, $\mu(\pm1)=a/z$. For $I\subseteq C_7^{\boxtimes n}$ independent, $f=\mathbf 1_I$, $K=\mu^{\otimes n}$ and $X=K*f$, the geometry proves

$$ T\subset I \quad\Longrightarrow\quad X(x)=a^2 z^{-n}. $$

All translates, independent coordinate sign changes and coordinate permutations obey the same implication.

## Anchored annihilation and its assumptions

Use a uniformly random translate of $I$, set $M=|I|$ and $p=M/7^n$, and denote the occupancy indicators by $F_v$. At $M=\vartheta^n$, theta saturation would require $X(x)=p$ almost surely. Indeed the Fourier eigenvalues of $K$ belong to $[0,1]$, and $\sum fX=M/z^n$ since $X=z^{-n}$ on $I$. Therefore $\mathbb E(X-p)^2\le p^2(\vartheta^n/M-1)$. A real indicator at saturation would obey $\mathbb E[(X-p)F_iF_jF_k]=0$ for every triple. This necessary implication is used as a test of a relaxed moment witness. The heptagon has no finite indicator with $M=\vartheta^n$.

For a pseudoexpectation the same implication follows with the following hypotheses. Moments exist through degree four, reduce modulo $F_v^2=F_v$ and vanish on edge monomials. The moment matrix on all monomials of degree at most two is positive semidefinite. Its first and second moments give $\widetilde{\mathbb E}\,q^2=0$ for $q=X(x)-p$. The latter holds for a translation-invariant theta-saturating pair at fixed cardinality by its active-cone Fourier vanishing. In the Boolean quotient

$$q^2=(qF_i)^2+(q(1-F_i))^2.$$

The two norms on the right are nonnegative and thus both zero. Cauchy–Schwarz in the moment matrix, pairing $qF_i$ with $F_jF_k$, gives $\widetilde{\mathbb E}[qF_iF_jF_k]=0$. This uses the complete degree-two PSD matrix. Local four-point Boolean probabilities and cardinality marginals alone need not force it.

For the four-dimensional anchored configuration use $(0,0,0,0),(0,0,2,3),(0,0,3,0)$ and $x=(0,0,2,1)$. This is orbit 3106 in the [exact Stage 22 triple file](../../../02_discovery_stages/stage22/cycle2/wedge_c/wc_c2_p3_q4_exact_cert.json), with rooted triple mass $913/10^6$. Translation-invariant unrooted mass is $p(913/10^6)>0$. In the equation $\sum_w K(x-w)m_4(w,T)=p\,m_3(T)$ every term vanishes by edge incompatibility except the repeated anchor. Hence the left side equals $a^2 z^{-4}m_3(T)$. The required right side is $z^{-4}m_3(T)$ at saturation. Their ratio is exactly $a^2=0.3079785\ldots$. This calculation is independent of the choice of feasible unweighted fourth moments. Alternatively imposing the displayed annihilation as an extra linear condition already yields the contradiction. It leaves other triple assignments open.

## Rate and density

Define $D=\vartheta^n/M-1\ge0$ and $c=a^2$. If a fraction $v$ of ambient centers is forced by one or more occurrences of the motif, the normalized field on that entire union is $(1+D)c$. Thus

$$D\ \ge\ \mathbb E[(X/p-1)^2]\ \ge\ v(1-c-cD)^2,\qquad
D\ \ge\ \frac{v(1-c)^2}{1+2vc(1-c)}.$$

The second inequality follows by dropping the nonnegative $v c^2D^2$ after expansion. For $v>0$ the first inequality also yields $D\le [1+2vc(1-c)+\sqrt{1+4vc(1-c)}]/(2vc^2)$. At the archived saturation the probability of the single anchored event is $p(913/10^6)=0.0000460691\ldots$ and the corresponding zero-defect variance discrepancy is $0.0000220622\ldots$. Both numbers refer to that particular pseudoassignment.

For a formal $t$-fold product of the fixed pair and candidate fourth-moment data, conditioned on the three diagonal product anchors, the moving-point field and the moments factor. Its ratio to the required flat conditional value is $c^t$, while the mass of the anchor event is $[p(913/10^6)]^t$. An arbitrary long code need not have this product structure. Even allowing all choices of two coordinates and all symmetries, each witnessed center is at Hamming distance two from a word. Therefore $v\le M\binom n2 6^2/7^n$. If centers are within Hamming distance $s=o(n)$ instead, the bound is $M7^{-n}\sum_{j\le s}\binom nj6^j=(M/7^n)\exp(o(n))$. At putative theta rate this is exponentially small. One cannot sum overlapping event probabilities as though they were disjoint.

There is also a geometric reason for this locality. The fraction of a ternary center box covered by a single confusability box at Hamming distance $h$ is at most $(2/3)^h$. A family of $s$ anchors covering all but $u$ of its $3^n$ points must therefore have an anchor at distance at most $\log[s/(1-u/3^n)]/\log(3/2)$. Thus bounded-size, nearly complete hard covers cannot force every contributing anchor to be at extensive Hamming distance. For kernels $\mu$ replace $2/3$ by $(1+a)/z$ for the corresponding bound on covered product probability.

The [exact checker](verify_cycle3_anchored_motif.py) finds 392 out of 980 labeled maximum square codes with an occurrence, and 588 with none. The individual bundled 33-word, 108-word and 367-word codes also avoid it. Thus even among true record-square maximizers this particular motif is not forced.

## A maximality test and its limitation

For a maximum independent code $I$ and any independent $J$ in the same graph, the bipartite confusability graph between them has a matching saturating $J$. Indeed if $A\subseteq J$ had fewer than $|A|$ neighbors in $I$ (counting equality), replacing those neighbors by $A$ would enlarge $I$. Hall's theorem gives the claim. Taking translates of $I$ gives a perfect matching for each translation. Averaging these matchings yields a coupling between the uniform codeword and the uniform ambient point with coordinatewise-confusable displacement.

As a projected condition, let $H=C_7^{\boxtimes b}$, let $S\subseteq V(H)$, and let $\alpha_j=\alpha(C_7^{\boxtimes j})$. Taking a maximum independent subset of $H[S]$ times a maximum suffix code for $J$, the prefix marginal of a uniform maximum codeword satisfies $p_B(N_H[S])\ge\alpha(H[S])\alpha_{n-b}/M$, where $N_H[S]$ includes $S$. This supplements the clique upper bounds with local lower bounds.

The uniform marginal satisfies this entire family of projected inequalities. To see why, fix a maximum code of $H$, apply Hall to each translate of a maximum independent $A\subseteq S$, and average the number of neighbors in that code. This gives $|N_H[S]|\ge|N_H[A]|\ge7^b|A|/\alpha_b$. Now $M=\alpha_n\ge\alpha_b\alpha_{n-b}$. In the opposite direction, uniform marginals satisfy the upper bound $p_B(K)\le\alpha_{n-b}/M$ on cliques $K$ because all translates of $K$ obey that inequality for a true maximizing code. Thus even the two-sided single-marginal conditions leave the translation-averaged uniform candidate feasible. A rate argument using these conditions must couple marginals, or use conditional or higher-point information.

To use anchored equalities for an unrestricted rate converse, one needs a family with quantitative control at $\log(1+D)=o(n)$, for example a demonstrated extensive conditional loss. The uncovered problem is to derive such a loss for one valid choice of maximizers in every putative theta-rate family, including whichever energy branch they occupy.

Run `python3 -B research/05_exact_theta_stages/stage26_theta_c7/dual/verify_cycle3_anchored_motif.py` from the repository root. The geometric, orbit, mass and finite incidence conclusions use exact arithmetic.
