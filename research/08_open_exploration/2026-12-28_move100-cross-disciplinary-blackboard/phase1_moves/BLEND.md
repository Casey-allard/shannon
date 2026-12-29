# Combining output prices with harmonics

[Neutral contacts](NEUTRAL.md) used a single nonnegative output measure. [Band](BAND.md) used a low-frequency majorant. Here neither part has to dominate the indicator alone. In particular the wave can be **negative** where the output measure is expensive. This gives a test on unrestricted separated codes. The numerical bounds below use fixed groupings.

## Why change the measure?

Consider the independent product code on $\{0,2,4\}$. The first [neutral cover](../data/neutral367.txt) misses at least 93 of its 243 five-pitch choices in every translated or reflected frame. In fact each reflection of the triple is a translation, and the checker sums the membership indicator over all $7^5$ translated products, obtaining maximum 150. Each next group remains an independent uniform product conditional on previously consumed outputs, even in the message-conditioned process of NEUTRAL. Thus this rate-three code easily clears the one-in-44 necessary test under every such adaptive rule.

Even keeping the exact weights fails for this control. The maximum **sum of charges** on these product inputs is $413/2$. Under the normalized measure the chance of an output belonging to any product box is therefore at most $413/734$. The boxes are disjoint. The uniform output measure does worse, with probability $(6/7)^5$. For any adaptive grouping, rotations and mixtures of these two measures the probability of accepting any word of the product code is at most $(413/734)^m$ in $5m$ positions, by conditioning on successive outputs. Using only disjointness and the mean acceptance probability to price that code would cost at least $243\cdot734/413>402$ per block. This diagnoses a poor choice of measure even on a low-rate example.

A [different rational measure](../data/free367.txt) of mass 367 covers **all 1,743 low-contact inputs** as before, plus the product of an arbitrary first pitch and four pitches in $\{0,2,4\}$, least significant pitch first. In total 6,361 inputs are covered. The seed is still present, so that alphabet has capacity exactly 367. The second measure fixes the control. The two covered alphabets have separate certificates. Their union has no such proof here.

## Unrestricted consequences

Let $T=7\cos(\pi/7)/(1+\cos(\pi/7))$ and $A=T^5$. Fix disjoint ordered groups of five coordinates, allowing a separate permutation, translation and reflections in each. For any of the following dictionaries let $b(x)$ count how many of the $m$ groups of a word $x$ belong after transformation. For every separated full code $C$ of length $n$ and every $\epsilon>0$,

$$
 \sum_{x\in C}(1+\epsilon)^{b(x)}
 \le T^n(1+\epsilon\beta+\epsilon^2 H/4)^m.
$$

| Dictionary | Size | $\beta$ | $H$ |
|---|---:|---:|---:|
| First neutral covered set $P$ | 8612 | .8702 | 1.16 |
| At most two contacts with neutral $N$ | 1743 | .6013 | 6.28 |
| [Ocean library](OCEAN_AUDIT.md) | 1352 | .5558 | 14.63 |
| [All five cyclic orientations](OCEAN_PHASES.md) | 5495 | .9597 | 10.33 |

At length $5m$ and rate at least **3.317**, more than **31.5 percent** of groups on average touch at least three members of $N$. Indeed take $\epsilon=.0245$ in row two. The checker verifies
$$
 ((T/3.317)^5(1+\epsilon\beta+\epsilon^2H/4))^{200}
 < (1+\epsilon)^{137}.
$$
Use Jensen on a uniform message. Even the fraction with $b(x)\ge137m/200$ is exponentially small as $m$ grows.

For $|C|=T^n\exp(-o(n))$ and $m=\Omega(n)$, any fixed excess over $\beta$ has exponentially small probability. Take a sufficiently small fixed positive $\epsilon$ and use the derivative at zero. The costs certified below are strictly less than the displayed $\beta$, so even the displayed thresholds work. In particular over **39.87 percent** of groups must have three or more neutral contacts for all but an exponentially small fraction of messages. The final row improves the earlier 2.633 percent escape guarantee to **4.03 percent** for cyclic orientations. Apply each test in the five disjoint residue classes of starting positions to obtain the same thresholds for sliding windows, and use a union bound for any specified subexponential list of orders. This does not give arbitrary output-dependent grouping. The estimates alone give no contradiction at theta.

## Proof

Use the product Gram matrix $K=(I+u A_1)^{\otimes5}$ of the Lovász vectors $v_x$, with $A_1$ the seven-cycle adjacency and $u=1/(2\cos(\pi/7))$. Its eigenvalues vanish exactly on frequencies having a component $\pm3$. The unit constant handle $h$ has overlap $1/\sqrt A$ with each $v_x$. The argument uses the usual orthonormal representation bound and a specific perturbation. For general context on distribution-dependent spectral bounds see [Vrana](https://arxiv.org/abs/1903.01857).

For each target $D$ the [witness](../artifacts/blend.json.xz) supplies output weights $w_y\ge0$ and a real wave $f$ in the range of $K$. Write $Q(x)=x+\{0,1\}^5$, $c(x)=\sum_{y\in Q(x)} w_y$. We check

$$
 f+c\ge 1_D,\qquad \overline f+\sum_y w_y/A<\beta,\qquad
 f^\top K^+ f/A < H.
$$

Here the bar means uniform mean and the plus denotes the spectral pseudoinverse. Choose $z$ in the span with overlaps $f(x)/\sqrt A$, so $\|z\|^2=f^\top K^+ f/A$ and $\langle z,h\rangle=\overline f$. At each group use the nonnegative score
$$
 g(x)=A|\langle h+\epsilon z/2,v_x\rangle|^2+\epsilon c(x)
 \ge 1+\epsilon 1_D(x).
$$
Expand the product of these scores, choosing a subset of groups to contribute the output terms and fixing one output in each. All words surviving these outputs are pairwise confusable on those groups. Deleting the groups is injective on the survivors and leaves a separated code. Apply Bessel on the remaining groups using their perturbed handles and ordinary handles on unused positions. For a subset of size $j$ this bounds its contribution, summed over outputs, by
$$
 T^{n-5j}(\epsilon\sum_y w_y)^j
 (1+\epsilon\overline f+\epsilon^2\|z\|^2/4)^{m-j}.
$$
Sum over subsets to get the claim. No inference about simultaneous classical observation of all pitches and a wave measurement is required.

## Integer checks

The search used projected primal and dual updates for the linear majorization cost. The rounded data suffice. Divide the stored output integers by $32\cdot10^6$. Project the other integers, divided by $10^6$, off the forbidden frequencies using the exact orthogonal projector of BAND. Add the constant called gap in the checker divided by $32\cdot10^6$. The integer error enclosure in BAND ensures pointwise majorization. Projection preserves the mean.

To verify the norm without numerical eigenvectors, the one-pitch matrix
$$
 J=(107060 I-52743 A_1+11456 A_1^2)/100000
$$
is positive and dominates $(I+u A_1)^+$ eigenvalue by eigenvalue. The three nontrivial adjacency eigenvalues solve $x^3+x^2-2x-1=0$ by the seventh root sum. Rational intervals isolate all three and $u$ is minus the reciprocal of the smallest. The checker bounds each product of eigenvalues from below on the nonzero modes. On the other modes only positivity is needed. Thus the unprojected vector with constant adjustment tested against $J^{\otimes5}$ gives an upper bound. All inequalities use integers or rational numbers, with decimals printed for inspection only.

Run from the pinned Ocean source as in the audit, with NumPy installed.

~~~bash
python3 -B -W error "$checks/blend.py" "$tmp/atoms.json"
~~~

The two kinds of terms in the expansion work on general graphs with valid orthogonal representations and cliques. The witnesses, numerical thresholds and frequency intervals are specific to the heptagon. The checker repeats the pentagon and nonlinear keyed controls. It assigns no heptagon threshold to W32.3 or the Haemers graph.
