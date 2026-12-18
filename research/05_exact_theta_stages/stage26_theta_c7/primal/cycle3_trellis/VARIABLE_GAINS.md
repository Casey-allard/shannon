# Eleven-letter encoders with changing gains

At time $i$, choose $a_i$ from an eleven-point alphabet $A_i$ in $\mathbb F_7^2$. Its ten-point core may be *any* maximum heptagon-square code and its eleventh point any other word. Transmit the physical state $x_i=L_i x_{i-1}+a_i$, starting at zero, with any $2\times2$ matrix $L_i$ over $\mathbb F_7$. Allow a separate, perfect terminal-state tag of bounded length. The alphabets and gains may vary with time according to an arbitrary fixed schedule. We tested all such schedules on two distinct criteria.

For two streams let $u=x_{i-1}-x'_{i-1}$ and $v=x_i-x'_i$. Confusable streams stay inside $D=\{-1,0,1\}^2$. Write $h_i(z)=|\{(a,b)\in A_i^2:a-b=z\}|$. The nine-state transition counts are $h_i(v-L_i u)$. Negation gives five sign classes, represented by $0,(0,1),(1,0),(1,1),(1,-1)$. The matrix $Q_i$ sums the transition counts over each target class from a single representative of the source class. This sum is independent of the chosen representative. Thus the number of ordered confusable stream pairs with a common endpoint is exactly $(Q_1\cdots Q_t)_{00}$.

## Uniform collision counting across all schedules

Propagate a live set $S$ of sign classes backwards, starting with the terminal set $\{0\}$. Put $T=\{u:\sum_{v\in S}Q_i(u,v)>0\}$. It always contains zero. Exact enumeration proves two properties for every permitted alphabet, gain and $S$ containing zero,

1. $|T|\ge |S|$.
2. Whenever $|T|=|S|$, each row indexed by $u\in T$ has $\sum_{v\in S}Q_i(u,v)\ge13$.

Start with one completion at state zero at time $t$. Each size-preserving step raises the minimum number of completions on the live states by a factor of at least thirteen. Every strict-growth step preserves at least the previous minimum. Since there are only five states, strict growth can occur at most four times. Hence $(Q_1\cdots Q_t)_{00}\ge13^{t-4}$. The usual independent-set lower estimate from the uniform ordered pair count, $11^{2t}/(Q_1\cdots Q_t)_{00}$, can certify an asymptotic rate of at most $11/\sqrt{13}\simeq3.050851$ per physical coordinate, even for varying schedules. Zero gain and an eleven-letter alphabet with a single conflicting unordered pair attain this value for that estimator. The independent seed alone has rate $\sqrt{10}$.

## A bound on physical subcodes of the encoder

Start a three-symbol window at a common physical state. Track the nonzero sign classes reachable by confusable input pairs that have already diverged, along with the coincident path. At any step an allowed transition from a nonzero reachable state to zero gives two distinct input histories with the same physical endpoint. Future identical symbols preserve this endpoint and confusability.

The exact forward mask calculation shows that the first step produces an ambiguity in at least one sign class. After a second step that avoids any return, all four nonzero sign classes are reachable. No third step can avoid a return from that set. This statement only uses differences, so the same conflicting input histories work from every possible common entry state in that window.

Of the $11^3=1331$ possible input triples, group that pair together and leave every other triple in a singleton. This partitions the alphabet of each three-symbol window into at most 1,330 classes. For a fixed sequence of such classes, all corresponding streams are confusable and end each window at the same state. Induct on windows, starting at zero. An independent subcode can therefore take at most one stream per class sequence. The at most two leftover symbols and the endpoint tag have no effect on the root limit. Its asymptotic rate is bounded by $1330^{1/6}<\sqrt{11}$ in this model. This second cap is above the best unrestricted lower endpoint. It permits other ways of extracting subcodes beyond average pair counting.

The [integer checker](verify_variable_gains.py) starts from all 980 maximum square packings, removes duplicate characterizations under translation and negation, restores the four signed orientations, and evaluates every one of the 2,401 matrices, including singular gains. Run it with Python and NumPy. These conclusions concern the specified eleven-letter additive encoder and fixed schedules. State-dependent alphabet choices, other eleven-point alphabets, and larger prefixes have different reachable sets. [Historical catalyst transfer mechanisms](../../../../02_discovery_stages/stage18/round4/trellis_r4b.md)
