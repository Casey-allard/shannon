# Exact capacity from the Hamming covering radius of a packing

**Written reduction. Neither numerical bound changes.** In $\mathbb Z_7^n$ pack disjoint translates of $\{0,1\}^n$. For a nonempty packing take the maximum, over **all** points, of Hamming distance to the union. Minimize that integer over packings and call it $R_n$. The following formula recovers the exact value if one can determine $\rho=\inf_{n\ge1}R_n/n$.

$$
 \boxed{\quad \Theta(C_7)=\frac72\exp[-F_7(\rho)],\qquad
 F_q(r)=h(r)+r\log((q-2)/2).\quad}
$$

Here $h$ is binary entropy in nats. The inverse uses the increasing branch up to $1-2/q$. The same proof works for $q\ge4$. A stronger version allows an adversary to choose **any two distinct letters per coordinate**. Minimize the worst number of misses of the best codeword. Its normalized limit is exactly the same $\rho$.

[Move 97](../2026-12-27_move97-localized-extraction/EXPANSION.md) used translated children to cover a large portion after specified enlargements. That defeated an attempted upper bound (B54). Here we require all queries to succeed and budget the **total** misses. Independent continuations turn a mean above one into simultaneous coverage. [B89](CROSS.md) concerns a pair average over codewords. A regular set of good cross pairs need not cover all ambient queries. The [earlier Fourier test](../../01_spectral_and_upper_atlas/upper_attack_v6/gen23/fourier/gen23_fourier_report.md) concerns linear subspaces and their cosets. This argument allows arbitrary codes.

## Volume gives one direction

Write $A_n=\alpha(C_q^{\boxtimes n})$. The translates with origins in $C$ are disjoint exactly when $C$ is a code. A query $x$ asks for a word whose $i$th letter lies in $\{x_i-1,x_i\}$ at as many positions as possible. Its minimum misses equal its distance to the packed union. Call the analogous optimum with arbitrary two-letter lists $R'_n\ge R_n$. Both sequences are subadditive by Cartesian products, so their normalized limits are their infima.

The number of queries within $k$ misses of one tile is
$$
 V_q(n,k)=\sum_{j=0}^k \binom nj 2^{n-j}(q-2)^j.
$$
Overlaps can only reduce coverage, so $q^n\le A_n V_q(n,R_n)$. For $0\le r\le1-2/q$ the normalized log volume at $\lfloor rn\rfloor$ tends to $\log2+F_q(r)$ by the largest term and Stirling's formula. Thus $\lim R_n/n\ge r_*$, the unique root of $F_q(r_*)=\log(q/(2\Theta(C_q)))$ on that branch. Disjointness gives $\Theta\le q/2$ and a two-letter code gives $\Theta\ge2$.

## A tree covers every sequence of lists

Take $r_*<s<r<1-2/q$. Choose a fixed dimension $d$ and a code $B$ of size $M=A_d$ with
$$
 \mu=M V_q(d,\lfloor sd\rfloor)/q^d>1 .
$$
Such a $d$ exists by the root limit and the strict inequality at $s$. For any fixed sequence of $d$ two-letter lists, a uniform translate of $B$ has an expected $\mu$ children meeting these lists with at most $\lfloor sd\rfloor$ misses. This follows word by word from the binomial law. Independence of children within a translate is unnecessary.

Start with the code $\{0,2\}^b$ as a header and allow all $b$ misses there. Below each prefix append a fresh translate of $B$. Distinct leaves separate at their first differing block (or in the header). Call a prefix successful if every complete block after the header obeys its own miss budget. Fix $1<g<\mu$. We can choose translates so that **every** sequence of lists on the first $k$ blocks has at least $2^b g^k$ successful prefixes for every $k$.

Indeed suppose the property holds at depth $k$. For fixed lists through block $k+1$, the $L\ge2^b g^k$ surviving prefixes each draw an independent translate. Their counts are in $[0,M]$ with mean $\mu$. By Hoeffding the probability of fewer than $gL$ children in total is at most $\exp(-c L)$ with $c=2(\mu-g)^2/M^2>0$. Some choice works for all lists if
$$
 \binom q2^{d(k+1)}\exp(-c2^b g^k)<1.
$$
One fixed $b$ suffices for every $k$ because $(k+1)/g^k$ is bounded. No union bound over infinitely many depths is needed. Choose the next level by induction. Lists on the header are immaterial.

At depth $k$, every query incurs at most $b+k\lfloor sd\rfloor$ misses in length $b+kd$. This is below $r(b+kd)$ eventually. Subadditivity or padding fewer than $d$ final symbols gives $\lim R'_n/n\le r_*$. This proves both equalities.

## The number of simultaneous answers

There is a useful refinement. For $r_*<r<1-2/q$, maximize over codes the **minimum** number of codewords within $\lfloor rn\rfloor$ misses over all sequences of two-letter lists. Its normalized log converges to
$$
 F_q(r)-F_q(r_*).
$$
Averaging over adjacent lists gives the upper bound. In the tree take $g=\mu/2$ for sufficiently large $d$. The minimum count is at least $2^b g^k$ with slack for padding, hence the lower exponent is at least $\log g/d$. Send $d$ to infinity and $s$ up to $r$. This also holds if only adjacent lists are tested.

## How this changes the partner test

The same argument applies with each block test replaced by any translation of a fixed set of difference words. For [B89](CROSS.md) take signed differences with frequencies $(a,c,c,t,t)/w$ on $0,1,-1,2,-2$ using [TILT](TILT.md). Round the five frequencies to integer counts summing to $d$. The fractions $I=2c/w$, $J=2t/w$ satisfy $I<0.499$ and $J+hI=dt$ in TILT notation (here $d$ in $dt$ is the TILT coefficient). Use $\{0,2,4\}^b$ as header. For any ambient query retain only headers at Lee distance at most two everywhere, leaving at least $2^b$ choices. Include a factor $7^b$ in the union bound, still dominated by the exponential in $2^b$. Pad by independent triples if needed. Hence all counted pairs have no three, and the slope and cap hold for large block length and sufficiently many blocks.

At hypothetical theta rate the mean children exponent tends to
$$
 \log(T/7)+H((a,c,c,t,t)/w)=-\log a+I\log(a/c)+J\log(a/t)>0.68339 .
$$
With the retained weights it exceeds $0.28818$ by [exact margins](checks/cross.py). Thus equality would supply a sequence meeting this stronger exponent at **every ambient center**. This construction can change the code. It does not strengthen the per-code theorem for an arbitrary given sequence. The distinction matters because an internal pair average above 0.2713 is already possible by B89.

## Direct numerical consequences

The [rational checks](checks/radius.py) put the theta endpoint at $0.007926205<r_T<0.007926207$. The verified lower rate gives $\rho<0.011141349$. At equality, for **every** sufficiently large $n$ some genuine code would answer every sequence of two-letter lists within $\lfloor n/125\rfloor$ misses with exponentially many words. The required exponent is $F_7(1/125)-F_7(r_T)>0.00042$.

* Proving that every code has some list sequence with subexponentially many answers at that radius would give $\rho\ge1/125$ and $\Theta(C_7)\le(7/2)\exp[-F_7(1/125)]<3.316262$. Even a subsequence of dimensions suffices if the estimate is uniform over codes.
* Conversely, any packing of radius $R$ in dimension $n$ with $R/n\le5/7$ gives $\Theta\ge(7/2)\exp[-F_7(R/n)]$. This follows already from volume. A sequence approaching $r_T$ would settle equality.
* A first-moment count alone recovers the sphere estimate. Without independence, a uniformly sampled subset of size $\lfloor T^n\rfloor$ meets all list queries at radius $1/125$ by hypergeometric concentration and a union bound over $21^n$ queries. An upper argument needs actual disjointness across coordinates.

For $C_5$, the known value $\sqrt5$ yields $0.021271446<\rho_5<0.021271448$. The finite checks use the diagonal and the nonlinear keyed pentagon. The argument is a packing identity for cycles. It makes no multiplicativity assumption on graph parameters, changes no complement value in W32.3 and has no packing hypothesis for the Haemers graph.

## An equivalent sequential test with an exact exponent

The volume threshold gives a test using partial observations. For $0<z<1$ let $b=(2+(q-2)z)/q$, $p=(q-2)z/(qb)$, and let $m(x,L)$ count the misses of a word on a list sequence. Set
$$
 W(C,L)=\frac{\sum_{x\in C}z^{m(x,L)}}{|C| b^n},
 \qquad D_n(z)=\min_{C\ne\varnothing\ \mathrm{code}}\max_L -\log W(C,L).
$$
Then, writing $D$ for binary relative entropy,
$$
 \boxed{\lim_n D_n(z)/n=D(\max(\rho,p)\Vert p).}
$$
The result holds for adjacent lists alone or for all two-letter lists. Normalizing by actual size matters.

For the lower estimate average over independent uniform adjacent lists. The expected weight $W$ is one. The expected contribution at exactly $j$ misses equals $\Pr(\mathrm{Bin}(n,p)=j)$ by the binomial theorem. If $p< s<\rho$, the probability any word has at most $sn$ misses is exponentially small uniformly in the code, by $|C|\le\Theta^n$ and the sphere estimate. On its complement, some list has $W$ at most the binomial upper tail divided by the probability of that complement. Chernoff gives loss at least $nD(s\Vert p)-o(n)$. Take $s$ up to $\rho$. When $p\ge\rho$ use nonnegativity of the maximum loss.

For the reverse direction take $s>\rho$ below $1-2/q$. Use the simultaneous count theorem at $s$ and $|C|\le\Theta^n$. For the resulting code and **every** list,
$$
 n^{-1}\log W\ge F_q(s)-F_q(\rho)+s\log z-\log\Theta-\log b-o(1)
 =-D(s\Vert p)-o(1).
$$
Take $s$ approaching $\max(\rho,p)$. This proof does not exchange the order of choosing a code and a list.

**Concrete attack.** For $q=7$ take $z=1/310$ so $p=1/125$. Start with the uniform law on a code. At each unused coordinate choose a pair of letters, let $a$ be its current probability, multiply the weights outside that pair by $z$ and renormalize. The contribution to loss is
$$
 -\log[(a+(1-a)z)/b].
$$
The sum telescopes to $-\log W$. Choosing the two least probable letters always gives nonnegative loss. After any prefix one can finish that way. A proof that every code admits some sequence with total loss $\ge\epsilon n$ for fixed $\epsilon>0$ in arbitrarily large dimensions is **equivalent** to $\rho>1/125$, giving the strict bound above. For sufficiency, one can seek a positive mean deficit $2/7-a$ along a path with $a\le2/7$, since $-\log(1-x)\ge x$. The optimal path need not be greedy.

**Calibration.** The verified lower rate forces the minimax loss per site below 0.000554 in the limit by the divergence formula. At the pentagon control choose $z$ to match its own $p=\rho_5$. The limiting loss is zero there. A proof must exploit how code separation survives updates. A cost on one word, a fixed finite block, or an input law chosen without an actual code does not suffice.

## Scope of independent review

Gemini [G32](G32.md) checked the adjacent-list volume and translated-tree proof, including conditioning at each level and the fixed header. The arbitrary-list, simultaneous count and sequential extensions above are Codex arguments. Two limitations from the review follow directly.

1. Along a sequence attaining the radius infimum the mean number of tiles covering a query at the actual radius is at least one and at most $\exp(o(n))$ by the volume identity and $|C|\le\Theta^n$. There is no universal exponential overlap penalty at the optimum.
2. If membership vectors are replaced by a compact convex translation-invariant relaxation of maximum mass $M$, coverage of all adjacent queries at radius $k$ is feasible exactly when $M V_q(n,k)\ge q^n$. Sum the constraints for necessity, then average a maximizer over translations for sufficiency. A normalized uniform fractional input likewise has zero sequential loss on every path. A method using that relaxation has to improve its mass bound or impose a further constraint on actual words.
