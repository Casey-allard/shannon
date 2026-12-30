# Capacity from predicting one hidden note

[Rotation menus](ROTATION_MENU.md) share a label across deterministic readings. [Random masks](MASK.md) constrain second moments. Here the observer sees actual noisy outputs, and every posterior is normalized by its own list size. No capacity-rate assumption enters the prediction test. The construction proving sharpness uses the existence of good codes and gives no numerical improvement by itself.

## An equivalent question with no target code size

Choose any nonempty separated code C of length n, a uniform word X and a uniform hidden position i. At each other position independently with probability t, reveal $Y_j=X_j+B_j$ modulo seven for a fresh independent fair bit. The observer knows C, i, the observed set S and its readings. Let
$$
 p_a=\Pr(X_i=a\mid i,S,Y_S),\qquad
 B_C(t)=\mathbb E\sum_{a=0}^6(p_a-1/7)^2,\qquad b(t)=\inf_{n,C} B_C(t).
$$
The posterior is a plain histogram on all compatible words. Its score also equals the agreement probability of two independent draws from this list at the hidden note, minus $1/7$. It vanishes in the limit exactly when the best guess advantage vanishes, by equivalence of norms on the zero-sum subspace.

Write $c=\Theta(C_7)$ and $L=\log(7/2)$, using nats. Then
$$
 \boxed{\log c=L\sup\{t\in[0,1]:b(t)=0\}}. \tag{1}
$$
For every $0<t<\log c/L$ the infimum is zero. For $t>\log c/L$ it is at least $(L-\log c/t)/7$. No assertion about the endpoint is needed. Thus strictness below T is equivalent to **one** universal positive prediction advantage at some fixed $t<\log T/L$. For the reverse direction, $B_C(t)\le\epsilon$ already implies $|C|\ge\exp(nt(L-7\epsilon))$. A construction meeting vanishing bias for t tending to the Lovász threshold would settle equality.

## Direct inequality

Set $F_C(t)=\mathbb E_S I(X;Y_S)/n$ now sampling all n sites. Differentiate the multilinear subset average one coordinate at a time. The resulting derivative is the mean information gained from the hidden site:
$$
 F'_C(t)=\mathbb E[H(Ap)-\log2]=L-\mathbb E D(Ap\Vert U),
 \qquad (Ap)_a=(p_a+p_{a-1})/2
$$
with U uniform. This is the entropy derivative used in [erasure decoding](https://www.diva-portal.org/smash/get/diva2%3A576694/FULLTEXT01.pdf#page=39), here with a stochastic edge reading. Conditional entropy decreases under further observations, hence F is concave. The output boxes are disjoint at t=1, so $F_C(1)=\log |C|/n$. For all t,
$$
 \tfrac12\sin^2(\pi/14) B_C(t)\le L-F'_C(t)\le7 B_C(t).
$$
Indeed Pinsker and the least singular value of A give the lower bound (the Fourier multipliers have magnitudes $|\cos(\pi k/7)|$). The upper bound uses $D(q\Vert U)\le7\|q-U\|_2^2$ and contraction. Now $\log|C|/n\ge F_C(t)\ge tF'_C(t)$. This proves the finite implication and the positive side of (1).

## Sharpness via simultaneous noisy channels

There is a single sequence of heptagon codes approaching capacity on which
$$
 F_C(t)\longrightarrow\min(\log c,tL)
$$
at every t. Indeed use the theorem below for a growing finite menu of rational retention probabilities. Squeeze by monotonicity. At every interior point of either linear piece the derivatives converge by bounding them between two secant slopes. Below the threshold this proves vanishing score. Above it, even the posterior on the hidden letter concentrates on one symbol in probability: $H(Ap)-\log2$ is nonnegative and vanishes only for point masses by strict concavity and distinct columns. Compactness gives the claim. This last statement concerns the constructed sequence, not all codes. In particular codes above the threshold of observation for that sequence can predict nearly perfectly even though the universal lower bound in (1) is smaller.

## Simultaneous noisy channel theorem

Fix any finite menu of discrete memoryless channels W on the seven input letters, with finite outputs. Let $I_W=I(U;W)$ at uniform input. There are separated codes of asymptotic log rate $R=\log c$ such that for each W, for X uniform on the code,
$$
 I(X;W^n(X))/n\to\min(R,I_W).
$$
With a deterministic prefix of $(R-I_W)_+ n+o(n)$ nats one can recover X with vanishing maximal error on W. Prefixes can be nested, and no prefix is needed for $I_W\ge R$. The original zero-error code sees none of these prefixes. The proof also works at every $0<R\le\log c$.

Use the [Gargano–Körner–Vaccaro formula, Theorem 2.1](https://korandi.org/docs/rainbowsat2.pdf#page=2) on a finite family of distinguishability graphs. We need only its lower bound by the minimum individual rate at one common input law. We give the details because the theorem in that form does **not** impose the chosen type on the final code.

### Inner random schedules

Fix small $0<\eta<1/4$ and a large inner length l. For each W draw a book of K independent uniform words of length l with $\log K/l$ near $\max(0,\min(R,I_W)-\eta)$. Use K=1 at zero. The average decoding error is arbitrarily small for large l: accept an index uniquely exceeding information density $\log K+l\eta/2$ relative to the iid output marginal. The true index passes with high probability by the law of large numbers and each independent wrong index passes with probability at most $1/(K\exp(l\eta/2))$ by Markov. For K=1 use all outputs.

The decoding cells are disjoint. Mark indices of conditional error above $\eta$ bad, replacing their cells by the entire output space. The expected bad fraction can be made at most $\eta^2$. A uniform index in a random book specifies a uniform physical word and an annotation D, a set of possible W outputs of conditional probability at least $1-\eta$. Use this joint law for W.

A superletter consists of the physical word, one such annotation per W and an independent uniform binary label string long enough for all the prefixes. Sample annotations independently conditional on the physical word. Use only alphabet symbols of positive probability, so every annotation really is reliable for its physical word. Test W sees its first $\lfloor l(R-I_W)_+/\log2\rfloor$ label bits and its D. Two superletters pass this test if those prefixes differ or the two D sets are disjoint. The ordinary graph tests only heptagon separation of the physical words.

### Individual rates at the common law

For the ordinary graph independently translate each physical position of a good heptagon code, group into l-tuples, and fill the other fields conditionally. For each fixed message the resulting superletters are iid with the chosen law. Thus one realization keeps a fraction tending to one of messages of approximately that type. The rate per superletter approaches $l\log c$.

For a W test at each slot draw a book and a uniform seed index. If the seed is bad freeze that index. Otherwise allow **all good indices** in the book. Also allow all visible prefixes. Every two distinct choices are separated by this test. Conditional on the schedule choose uniformly from its options. Given just the book the resulting index is exactly uniform, since a good seed redistributes its probability uniformly over good indices and bad seeds stay fixed. Fill all other fields conditionally. Thus the expected proportion of typical messages tends to one over many independent slots. Also the empirical mean log option count approaches its expectation. Both properties hold together for some schedules. If f is the bad fraction in a book, its expected log index count over seeds is $(1-f)\log((1-f)K)$, interpreted as zero for f=1. This is at least $(1-f)\log K-1$. Consequently each individual rate per physical site is at least $R-O(\eta)-O(1/l)$, including the prefix.

These individual rates suffice for the graph family theorem. We first impose physical composition to obtain both sides of the mutual information claim.

### Physical composition and decoding

For the type restriction group m independent slots into a larger letter and retain only tuples whose aggregate physical frequencies are within $\eta$ of uniform. To justify use of a common law on this restricted alphabet, first take length-m individual codes from the preceding argument with all words close to the same full superletter law. Pass to the **same exact type** for each test: round the common law down at length m, then append a buffer of $o(m)$ slots to each word so all counts agree. More explicitly, with type tolerance $\epsilon_m\to0$ choose target counts $\lceil m(P(a)+\epsilon_m)\rceil$ on the fixed alphabet. Fill deficits separately. This preserves all separations, and the individual constructions above work at common lengths since one can concatenate ordinary codes and pad. Uniformly permute the enlarged slots. Each fixed word now has the same uniform distribution on this exact type class. Repeating the individual codes in independent permutations gives the common uniform law on that class in the restricted-rate formula by the same typical fraction argument. Apply the graph family theorem on this alphabet with an edge for a successful slot. Now **every** physical codeword has frequencies close to uniform regardless of the resulting compound type. Memorylessness and concavity give the desired upper bound $I(X;W^n(X))/n\le I_W+\omega_W(\eta)$ with $\omega_W(\eta)\to0$ as $\eta\downarrow0$.

Across N slots of length l, conditional on any word the misses of its W cells are independent with means at most $\eta$. The chance of more than $2\eta N$ misses vanishes exponentially. Given the prefix vector and observed outputs, list all messages with at most that many misses. Replacing the missed slots by compatible outputs yields at most one message per corrected vector by compound separation. Thus the log list size per site is at most
$$
 h_2(2\eta)/l+2\eta\log|\mathcal Y_W|+o(1)
$$
where binary entropy is in nats. A random uniform binning with log bin count slightly above the largest log list bound has vanishing expected collision error for the true message by a union bound, simultaneously over the fixed menu. Remove words of high total error by Markov, then retain the largest remaining bin. The bin is constant and need not be sent. The loss in rate tends to zero with $\eta$. This gives maximal error recovery with the prescribed prefixes, which can be read column by column across the slots. Fano gives the matching information lower bound. Take growing lengths and then $\eta\downarrow0$ by diagonalization. No unproved assertion about a noisy code automatically being zero-error is used.

The argument works on the pentagon with its own capacity and edge entropy. For W32.3 and the Haemers graph the individual noisy theorem extends to vertex-transitive physical graphs by random automorphisms. The invertible odd-cycle incidence matrix and the numerical thresholds are special to the cycle test.
