# B155 · A switching law with all residual rows present

[Ensemble](POOLS.md) · [Empirical concentration](ROOT_LAW.md) · [Local gain](PORT_GAIN.md)

B154 used separation to leave the rest of the residual wiring absent. Here **every** row on ports 3–5 acts simultaneously. The cost is a quantifier change. We find counterexamples to a uniform completion over the ensemble. We do not control every wiring.

Write $N$ for the total number of rows, $m=3r$, $C=T^{\rho m-N}$ bounded above and away from one by B131. Fix one B153 rule before drawing the map. Test the core
$$
 F=\delta_0+C^{-1}E K^{\otimes m}\prod_{\text{ports 3–5 rows}} L
 \left[6-.8 c(d)\mathbb E(\mathcal R\mid d)\right].
$$
This is exactly the B153 off-origin term times $TL$ for every remaining row. There are B131 wirings and signs with growing girth and $Z=\exp(o(m))$ for which $F$ has a negative Fourier coefficient. The proof works for any fixed positive modulation amplitude in place of $.8$.

## Two probability laws

Fix an arbitrarily large constant girth threshold $g>20$ and an integer $t$ independent of $m$. Sample $t$ ordered root rows (R3,R4) uniformly with replacement and require pairwise distance above ten. Require girth above $g$. Mark the four global triples touching the two boards of each sampled row. Use the B131 random map law and counting measure on differences with weight
$$Z^{-\epsilon_m}E(d)K^{\otimes m}(d)\prod_{\rm all\ rows}L.$$
Call its mass $A$. For the second law omit the $4t$ marked factors, obtaining mass $D$. The cutoff $E$ means board weight above $.01r$. Normalize each law separately. In both, $Z$ is the uncut full partition including zero.

Choose $\epsilon_m,\eta_m\downarrow0$ with $\epsilon_m\eta_m m\gg 1+\log\mathbb E Z$ (ratio tending to infinity), possible by B131. Removing one row increases the uncut partition by at most $T$, since in restoring it all Fourier summands are nonnegative and the constant costs $1/T$. Thus the part of either mass with $Z>e^{\eta_m m}$ is at most $T^{4t}e^{-\epsilon_m\eta_m m}\mathbb E Z=o(1)$. Changing two rows changes the tilt by a factor $1+o(1)$ uniformly.

For fixed $g,t$, $D\ge A\ge c_g>0$ eventually. Indeed B131 gives positive probability of girth and linear distance, and the row sampling condition costs $O_{g,t}(1/m)$. On these maps B147's exponential expectation estimate removes, except for negligible mass, differences between the distance threshold and $.01r$ active boards. They are separated from both empirical endpoints by nonzero frequency. Thus the retained mass before tilting is at least $Z-1-o(1)$ on a positive fraction of maps. Since $Z\ge T^{3a}>1$, the assertion follows even after tilting.

## Empirical laws under both weights

The ordered unmarked global triples in either pool have limiting empirical law
$$T\kappa^{\otimes3} L(S),$$
including independent fair incidence signs before reweighting. The root pairs similarly have law $T\kappa^{\otimes2}L(S)$ and individual boards have law $\kappa$. Here $S$ is the signed row sum. Convergence is in probability. For a root pair each port is uniform under $\kappa$ since its three letter coefficients have magnitudes $1,2,3$ and every nonzero frequency encounters a zero of the letter transform. For a global row use B147's two vanishing frequencies.

For detail, in the B147 sampling proof take as one record a uniform board and an independently sampled ordered row of the specified class with its incident boards and signs. Sample pairs of records disjointly as there. First expose the distinguished root neighborhoods, including their marked triples. Their finitely many touched factors are bounded uniformly for fixed $t$, also for omitted rows. The remaining permutations are uniform on unused sockets before weighting. Girth and separation restrictions can be dropped for the positive upper estimate after requiring disjoint local shapes. Discard the tilt there since it is at most one. In the lower sampling estimate the forbidden neighborhoods cost only $O_{g,t}(1/m)$ additionally per record.

At the $P$ endpoint each touched test board has at least four remaining ports and hence must be zero. At the other endpoint each whole exposed row removes one unit of shares, yielding exactly the displayed law times the independent board law. The compactness and paired separation proof of B147 now applies, since both test row populations have linear size and bounded degree. The extra board in each record excludes the all-zero endpoint by the cutoff even for a row class missing most of the active boards. Division by the positive lower mass preserves concentration.

## Switching the leaves

Under the omission law, conditional in the limit on the central boards and root signs, the other eight boards per sampled row are independent with law $\kappa$. The marked signs are fair and independent since flipping them changes only the tilt by $1+o(1)$.

To prove the board assertion, fix all other recorded values and a marked leaf slot. Exchange its board $a$ with board $b$ at the first slot of a distant unmarked triple of the same pool. Keep signs at slots. In the graph with both edges deleted require all four endpoints pairwise at distance at least $g$. Require that root distances remain above ten in both completed graphs, without any further root restriction. Only boundedly many choices are lost. The original within-edge distances in the deleted graph are already at least $g$ by girth. Choosing the other edge far from all sampled roots gives the other distances and cannot shorten a root path to ten or less. A path using both new edges would need an intervening path of length at least $g$. The same distance test rules out new short cycles.

Fix the signs and other two values of the distant triple, and denote its row weights with first board $a,b$ by $L_a,L_b$. Count forward swaps weighted additionally by $L_a$ and reverse swaps by $L_b$. The masses agree up to the uniform tilt ratio. Dividing by the number of triples and taking any subsequential limit, empirical concentration gives
$$
 \Pr(a,\mathrm{rest})\kappa(b)L_b L_a
 =\Pr(b,\mathrm{rest})\kappa(a)L_a L_b .
$$
The common other-slot probabilities and sign probabilities cancel. When the port values agree or differ by one, the other slots can sum to the negative of the first signed value, so both weights are positive. Every port value occurs since $2i+4j$ covers the field. Chaining gives the ratio for all boards on support. Applying this to each leaf proves the assertion.

Reinsert the marked factors. Each has mean $1/T$ conditional on its center by B147, independently in the limiting leaf law. Thus $A/D\to T^{-4t}$ and central data have the same limiting law under both measures. Under the full law, uniform sampling from the empirical root pairs gives $t$ independent copies of their displayed law in the limit.

## Fourier consequence

Use the B154 test on these marked triples. Average over maps, root choices and frequencies with the girth and separation indicators and tilt. The unit atom costs at most one. The unmarked labels insert precisely the unmarked global factors. Both terms retaining a shift on the left tend to zero **relative to $D$**. Indeed flipping all signs in an unmarked row preserves the weight, tilt and ratio by reflection. The orientation average contributes an absolute cosine strictly below one for each active left row, and a positive fraction are active in probability by the empirical law.

The phase-free translate divided by $D$ before its scalar multiplier tends to $T^{-4t}G^t$, where $G\ge 1+(T-1)10^{-6}$ by B154 for a pair. Indeed draw the two centers with their root weight, eight independent leaves and fresh signs. Lift each board independently conditional on its value. The four marked messages are exactly those of B154 with the four factors $T$ removed. The ratio is fixed before sampling, so this is a bounded finite observation. Consequently the average is at most
$$1-\frac{.4}{C} A (G^t+o(1)).$$
The large-$Z$ tail costs $o(1)$ for fixed $t$. Choose $t$ large enough for the fixed $g$ using $c_g$, then take $m$ large. Diagonalize in $g$. This proves the claim.

This selects neither the distance nor the list properties of B131. It excludes the displayed replacement on some maps. The actual unmodified product remains Fourier positive. A lower bound at frequencies chosen **after** seeing a map still requires control of that choice.
