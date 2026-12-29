# Uncertainty after the whole true prefix

[Local law](WINDOW_LAWS.md) · [CLUES](CLUES.md) · [Bounded helpers](CAUSAL.md) · [Earlier flags](../../2026-12-27_move99-configuration-entropy/PARITY_FLAGS.md)

B86 allows expensive guards. Here every guard itself has to be predicted. Unlike CAUSAL this uses the whole true prefix on arbitrary families near the target.

Fix the order before sampling. At step $i$ guess $1_{X_i\ne Z_i}$ by any function of $(X_{<i},Z)$. The probability of at most $.004n$ mistakes is exponentially small under either of the following laws.

* $X$ uniform on any set of size $T^n\exp(o(n))$, with independent additive noise $W=(u,1,u)/s$ on $-1,0,1$.
* The squared CLUES law on any separated set with $g=o(n)$.

Use $u=1/(2\cos(\pi/7))$, $s=1+2u=7/T$, $t=2u/s$, $\phi=(1+\sqrt5)/2$. A subexponential list of strategies and orders chosen among in hindsight also fails by union bound. An arbitrary observation-dependent order is outside the claim.

## Proof

Otherwise condition along a subsequence on success of probability $\exp(-o(n))$. Under this conditioned law $Q$,
$$
 H(X)=n\log T+o(n),\qquad e=\mathbb E_X D(Q_{Z|X}\Vert W_n(\cdot-X))=o(n).
$$
Use the divergence chain rule for ordinary noise or the identity after (4) in CAUSAL for the squared law. Thus $H(Z|X)=nH(W)+o(n)$ by Pinsker and the reverse chain rule, so
$$
 H(X|Z)\ge n(H(W)-\log s)+o(n)=nt\log(1/u)+o(n).
$$

Write $L_i=(X_{<i},Z_{>i})$. Past outputs may leak information under conditioning. Expand them backwards and regroup true inputs forwards to get
$$
 \sum_i I(X_i;Z_{<i}\mid L_i,Z_i)
 =\sum_j I(X_{>j};Z_j\mid X_{\le j},Z_{>j})\le e.
$$
The remainder in $e$ is the sum of expected divergences of $Q_{Z_i|L_i,X_i}$ from the prescribed noise row. Using the optimal predictor given only $L_i,Z_i$ increases total error by at most $\sqrt{ne/2}$ by Pinsker on the posteriors. Now keep each $(L_i,X_i)$ law and replace the last channel to $Z_i$ by $W$. Total error and the sum of $H(X_i|L_i,Z_i)$ change by $o(n)$ by Pinsker and entropy continuity on the fixed pair alphabet after conditioning on $L_i$. This entropy sum upper bounds $H(X|Z)$ up to $o(n)$ by dropping past outputs.

Fix $i,L_i$. Let $S$ be the set of outputs at which the predictor guesses equality. Discard inputs outside $S$, costing mass at most $s$ times the error on those inputs. For proper $S$, discard the lighter alternating class of each nonsingleton path component. Every input there errs on at least one neighbor, so half its component's mass costs at most $s/(2u)<s$ times the component error. If $S$ is full discard everything since $2u/s>1/s$. This leaves an independent input set at discarded mass $\delta$ at most $s$ times conditional error.

Every independent input set lies in a translated or reflected triple $0,2,4$. At each shared output assign probability $1/\phi^2$ to the outer input and $1/\phi$ to the middle. Decode the unambiguous outputs exactly. Each input incurs expected log loss $t\log\phi$, bounding conditional entropy, with equality at prior proportional to $(1,\phi,1)$. The pentagon instead has just one shared output on its independent pair, giving $(u_5/s_5)\log 2$.

Disclose the discard indicator. At most three inputs per output remain possible in discarded cases. Average with binary entropy $h$ to obtain
$$
 t\log(1/u)\le (1-\bar\delta)t\log\phi+h(\bar\delta)+\bar\delta\log3+o(1),\qquad
 \bar\delta\le .004s+o(1).
$$
The left side exceeds .3097 while the right side is at most .3090 in the limit by monotonicity on this interval. Independent review supplied the lighter-class improvement and checked the past-output charge.

For ordinary observations, $o(n)$ errors with subexponential probability would bound log rate by $\log7-H(W)+t\log\phi+o(1)$. Any fixed positive symmetric ternary noise works here since one can discard every input with any possible error. Optimizing with probabilities proportional to $(1/\phi,1,1/\phi)$ gives root at most $7/(1+2/\phi)=7/\sqrt5$. A matching predictor for general separated codes is missing. Near-rate noncodes also obey the obstruction.
