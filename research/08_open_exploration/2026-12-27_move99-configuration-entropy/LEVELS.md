# The load range where one shared code matters

Keep $H,F,T,w$ from [BRIDGE](BRIDGE.md). For a code $C$ put $M=|C|$, $L_C(z)=\sum_{x\in C}H(x,z)$. With one independent middle set $D$ the normalized weight of the two-step walks is
$$
 S(C,D)=M^{-1}\sum_{z\in D} L_C(z)^2\le1 .
$$
B68 loses an exponential factor when it allows a different middle set at each first endpoint. We isolate the loads a common middle set would need to support.

**Upper tail.** For fixed $\epsilon>0$, the part from $L_C(z)>e^{\epsilon n}$ is exponentially small uniformly over all $C,D$. Indeed $S\le1$ implies this subset $D_+$ has size at most $Me^{-2\epsilon n}\le T^n e^{-2\epsilon n}$. The low-frequency estimate of BRIDGE then makes $\|F[D_+,D_+]\|$ exponentially small. The squared rectangular norm of $H[D_+,C]$ is at most $\|F[D_+,D_+]\|\cdot\|F[C,C]\|$ by entrywise domination and PSD Cauchy–Schwarz. Apply it to the normalized indicator of $C$.

**Lower tail.** If $M\ge T^n e^{-\epsilon n}$, the part with $L_C(z)<e^{-\epsilon n}$ contributes at most $T^n e^{-2\epsilon n}/M\le e^{-\epsilon n}$. For smaller $C$ the same Fourier estimate already makes all of $S$ exponentially small.

**Consequence.** Let $E_\epsilon(C)=\{z:e^{-\epsilon n}\le L_C(z)\le e^{\epsilon n}\}$. Under equality, for every theta-rate sequence $C$ and every fixed $\epsilon>0$,
$$
 |E_\epsilon(C)\cap C|\ge M e^{-o(n)} .
$$
Indeed the mean of $L_C$ on $C$ is at least $e^{-o(n)}$ by PARTNERS. Both tails in the mean are exponentially small by Cauchy–Schwarz. On the middle range the same inequality and $S(C,C)\le1$ prove the displayed bound.

**Density trap.** Even the ambient set $E_\epsilon(C)$ has size $7^n e^{-o(n)}$ at that rate. Its unrestricted load mean over the whole group is $(1-o(1))M/T^n$ by the row sum of $H$. Its unrestricted second moment is at most $M/T^n$ since $F^2\preceq w^n P^{\otimes n}$ and $0\le H\le F$ entrywise. Removing the lower tail costs $e^{-\epsilon n}$ in mean and the upper at most $e^{-\epsilon n}$ times the second moment. Cauchy–Schwarz gives the claim. Translating any maximum code uniformly therefore places $A_n e^{-o(n)}$ words in this set on average. Merely proving many sites have moderate load in a large group cannot yield a contradiction. The unresolved question is how an actual code can support its **own** loads.

A concrete sufficient test is an exponential bound for $|E_\epsilon(C)\cap C|/M$ on every code of size at least $T^n e^{-\delta n}$ for some fixed $\epsilon,\delta>0$. A failure measured on codes with a fixed rate deficit alone does not settle the test.
