# Which sparse predictions the flip test detects

[Pair orientation](PAIR_ORIENTATION.md) excludes the announced singleton positions in B87 with **any** further observed reports. Does revealing the prediction only rarely avoid the proof? Here is a relative test. It also covers mixing predictions with uniformly random answers without revealing when the predictor was used.

Keep $A,B,C,\rho_E$ of PAIR_ORIENTATION for the B86 bodies. For each group let $L$ be a list of positions of size at most $d_m=o(m)$ determined by extra observations outside the tested bodies. It may be empty. The observation may depend arbitrarily on the whole input, but is made through the unchanged channel. In particular a label supplied by the word alone is not automatically available. Let

* $\alpha$ be the fraction of ordinary singleton events with their silence in $L$,
* $\gamma$ the fraction of doubles with at least one of the silences in $L$,
* $\omega$ the expected number of reporting endpoints outside $L$ on a hit divided by $(m-1)\rho_E$.

Fractions are ratios of expected counts and the expectation for $\omega$ uses the same pooled law. Ignore the vacuous case of no hits. For $0<t<1$,
$$
 g\ge \frac{tB}{m}\,\alpha\omega
 \left(\log\frac{2\rho_E\alpha\omega}{\gamma}-\frac{2t}u\right). \tag{1}
$$
If $\alpha\omega=0$ use zero. To prove this, choose one uniform target per group and keep the rule of PAIR_ORIENTATION only when the target is outside $L$ and the other silence is listed. Membership is determined at the word and nontarget reports before target randomness. The eligible selected silences have mean count $B\alpha\omega/m$ by changing the endpoint into a report at ratio $u/v$. As an observable cover take doubles where just the other silence is listed. At most one target per double works, so $N\le C\gamma/m$. Apply [FLIP_ENTROPY (2)](FLIP_ENTROPY.md). In fact $\gamma$ can be reduced to the fraction with exactly one listed.

On the ordinary singleton law the total number of reporting endpoints is binomial $(m-1,\rho_E)$. Regardless of the correlation with the list, conditioning on any hit event of probability $\alpha=\exp(-o(m))$ still gives expected total $(m-1)(\rho_E+o(1))$ by the exponential binomial tails at each fixed deviation. Deleting $d_m$ positions has negligible relative cost. Thus $\omega=1+o(1)$ even for these rare hits. At $g=o(B\alpha/m)$ it is necessary that
$$
 \gamma\ge (2\rho_E-o(1))\alpha .
$$

## Two controls

1. Reveal an accurate singleton tag with independent probability $\epsilon_m$ and otherwise give the empty list. Then $\alpha=\epsilon_m$, $\gamma\le\epsilon_m$. Even replacing the empty list with a random independent list of size $d_m$ gives $\alpha\ge\epsilon_m$ and $\gamma\le\epsilon_m+2d_m/m$. In either case if $\epsilon_m\gg d_m/m$ and $\epsilon_m\sqrt m$ is bounded below, (1) forces a positive loss per body. For independent erasure to the empty list the $d_m/m$ comparison is unnecessary.
2. Suppose instead the extra layer preferentially names sites when **two** silences can occur. Formula (1) allows this if the double coverage is sufficiently higher. A rule sees only pre-channel data, so the two probabilities cannot be set freely. To evade (1) it must also pass it after every further observable restriction using the unchanged reports. This is the residual question. The list in this sparse version must be available when the eligible positions are chosen. Full posterior lists depending on other changed reports are still legal for the description in PAIR_ORIENTATION.
