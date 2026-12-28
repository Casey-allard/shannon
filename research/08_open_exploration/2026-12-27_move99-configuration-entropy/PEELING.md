# A short sequence that suppresses even newly activated moves

[B53](../2026-12-27_move97-localized-extraction/AVOIDANCE.md) forbids deleting all mixed contacts cheaply. [B59](ACTIVATION.md) warns that deleting or moving a label can activate many more contacts. Here every step recomputes the options from the full remaining code. We allow the new word to displace several competitors. The key is to encode **only the outputs already chosen**, even on an adaptive history. [SWEEPS](SWEEPS.md) treated a whole sweep with no loss of labels.

## Finite bound

Let $N_n(t)$ count unordered independent $t$-sets in a graph power, with closed neighborhoods $N(z)$. Start with a code $U$. Maintain untouched originals $R$ and frozen outputs $Y$, initially $U$ and the empty set. For $x\in R$ the options are
$$
 \mathcal A_K(x;R,Y)=\{z:x\in N(z),\ N(z)\cap Y=\varnothing,\ |N(z)\cap R|\le K\}.
$$
At each step use a deterministic rule depending on the previous choices to select a pivot $x$ and offer any subset of its options. Choose one offered $z$, remove **all** of $N(z)\cap R$ from $R$ and add $z$ to $Y$. The union stays independent. Stays are allowed and freeze that word.

For every positive integer $K$ and depth $t$, the number of distinct length-$t$ prefixes is at most
$$
                         K^t N_n(t).
$$
Record the unordered $t$-set of outputs. For each recorded $z$, look at the **first** step before a choice at which $|N(z)\cap R|\le K$. All future chosen words are already known to the decoder as an unordered set. Neighborhood counts only decrease, so $z$'s eventual pivot lies in the list at this first step. Record its ordinal there in fixed lexicographic order, using at most $K$ symbols per output.

To decode, at each step assign pivots to all as yet unassigned recorded words reaching the threshold, using their symbols. Keep those assignments even if the neighborhoods subsequently shrink. Compute the pivot selected by the deterministic rule. Exactly one assigned word has this pivot, since the true next word qualifies and two outputs in a valid history never have the same pivot. This recovers the next choice, hence the new state and the entire history by induction. No choice of the removed original subset or order of the outputs is charged. For $K=1$ even a partial sweep needs no auxiliary record.

If the rule offers at least $B$ choices whenever it proceeds, choosing uniformly each time gives
$$
 \Pr(\text{reach depth }t)\le N_n(t)(K/B)^t.
$$
Indeed each reaching prefix has probability at most $B^{-t}$. If $B^t>K^t N_n(t)$, some history terminates earlier. The statement applies to a deterministic strategy against an adversary as well, since a guarantee to depth $t$ requires at least $B^t$ histories.

## Consequence near the Lovász bound

Use nats, $T=\vartheta(C_7)$, $u=1/(2\cos(\pi/7))$. For $p>1$ put
$$
 F_p(\delta)=p\delta+\log(1+2u^p).
$$
For $t=\lceil T^n e^{-\delta n}\rceil$ and fixed $0<\delta<\log T$,
$$
 \log(1+N_n(t))/(nt)\le F_p(\delta)+o(1).
$$
When $\log T-\delta$ is below the actual rate this follows by [PROFILE](PROFILE.md) and Hölder as in [SPARSE](SPARSE.md), dropping the density improvement. Indeed for a uniform set $S$, $T^{-np}\le E_1^{p-1}(1+2u^p)^n/|S|$, where $E_1$ is the closed conflict fraction. Use the regular type classes in PROFILE. At the endpoint take the left limit. Above the rate there are eventually no such codes.

Fix $b>0$. Choose $p$ large, then $\delta>0$ small and $0\le\eta<\delta$ so that $F_p(\delta)+\eta<b$. Take $B=\lceil e^{bn}\rceil$, $K=\lfloor e^{\eta n}\rfloor$. Choose the first pivot with at least $B$ options and offer all its options, terminating only if none qualifies. For any initial code, the probability of reaching depth $t$ is at most
$$
 \exp\left[-nt\left(b-\eta-F_p(\delta)-o(1)\right)\right].
$$
In particular if $\log|U|=n\log T-o(n)$, there is a terminal state satisfying
$$
 |Y|<t,\quad |U\setminus R|\le K|Y|,\quad
 \frac{|U\setminus R|}{|U|}\le e^{-(\delta-\eta)n+o(n)},\qquad
 |\mathcal A_K(x;R,Y)|<B\quad\text{for every }x\in R.
$$
The same bound holds with the displayed high probability for the stated process. It is a statement about the number of large-menu updates **before termination**, not about a full sweep making arbitrary small-menu updates. The frozen outputs cannot be silently omitted. This includes options newly activated during the process that remain eligible at termination. At $K=1$ a maximum initial code stays maximum throughout.

For instance choose $b=0.1$, $p=10$, $\delta=0.008$, $\eta=0.003$. Then $F_p(\delta)+\eta<0.09$. These exponents distinguish the asymptotic equality hypothesis from the known lower bound. The [finite check](checks/sweeps.py) verifies this arithmetic. At the actual unknown rate $P$ the same qualitative conclusion with $t=\lceil e^{n(P-\delta)}\rceil$ for every $b>C(G)$ follows by left continuity in PROFILE, choosing $\delta,\eta$ sufficiently small.

## A geometric test for strictness

For fixed $b$ and $p,\delta,\eta$ as above, suppose along unbounded dimensions a code $U$ forces **every** independent $Y$ of size less than $t$ with $|U\cap N(Y)|\le K|Y|$ to leave some $x\in R=U\setminus N(Y)$ with $|\mathcal A_K(x;R,Y)|\ge B$. This is impossible by the finite bound, regardless of rate. The useful version compares the allowed budget to the **actual** maximum. If along unbounded dimensions for $|U|=A_n e^{-o(n)}$ the same persistence is guaranteed up to $|Y|<|U|e^{-\lambda n}$ with $\eta<\lambda<\delta-\eta$ (choose $\eta<\delta/2$), termination forces
$$
 \log\Theta(C_7)\le \log T-\delta+\lambda .
$$
For the numerical example take $\lambda=0.004$. Indeed $|U|e^{-\lambda n}\le t$ eventually along that sequence. It suffices to prove persistence for reachable states. The antecedent includes the empty frozen set. Neither availability at time zero alone nor a few exceptional frozen-set sizes suffice.

For $K=1$ and a maximum starting code the frozen set may be required to have a unique matching against the removed originals by [the sweep identity](SWEEPS.md). For $K>1$ no such matching is presumed. The pentagon analogue with its own constants is consistent with its optimal codes, including the [initially flexible example](PRIVATE.md). There is no new graph functional, complement or Haemers claim.
