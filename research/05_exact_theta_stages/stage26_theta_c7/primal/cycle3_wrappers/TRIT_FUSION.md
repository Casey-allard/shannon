# Centered trits with an unrestricted payload block

Let $G$ be any finite nonempty confusability graph for the additional payload, and $H$ a finite nonempty graph for the deterministic check. Distinct messages must be distinguishable somewhere in the $m$ centered trits, the $G$-symbol, or the $H$-symbol. The check is a function of the trits and the $G$-symbol. Write $\pi_G A$ for the set of different payload symbols in $A\subseteq V(G)\times V(H)$, and put

$$\Omega(G,H)=\max_{A\text{ independent in }G\boxtimes H} (|A|+|\pi_G A|).$$

**The exact optimum is $2^{m-1}\Omega(G,H)$ whenever $m\ge\alpha(H)-1$.** It suffices that some maximizing $A$ have no fiber $A_g$ larger than $m+1$.

A partial sign string of trits labels the face of the binary sign cube obtained by filling its zeros arbitrarily. Two trit words are confusable exactly when their faces have a common corner. At a fixed corner $e$, the different messages incident there project injectively to an independent set $A_e$ of payload–check pairs. Indeed identical or confusable pairs would give physically confusable messages. Let $c_e$ be the number of these messages whose trit face is the singleton $e$. Determinism gives $c_e\le|\pi_G A_e|$. Charge each message equally to the corners of its trit face. Each singleton contributes one and every other incident message contributes at most one half to its corner. Consequently

$$|I|\le\tfrac12\sum_e (|A_e|+c_e)\le 2^{m-1}\Omega(G,H).$$

For the reverse inequality, take a maximizing $A$ and designate one check $h_g$ in each nonempty fiber $A_g$. Give the pair $(g,h_g)$ to every sign vertex. For each other check in that fiber, choose a distinct trit axis and give its payload–check pair to every binary edge parallel to that axis. At the same $g$ the singleton and edge payloads are all different, and different checks use different axes, so this is a deterministic function of the entire payload. A given pair $(g,h)$ labels disjoint faces. At a common corner all distinct labels are different rows of the independent set $A$. This verifies physical distinguishability even when two faces from different cohorts intersect. Counting the vertices and edges gives $2^m|\pi_G A|+2^{m-1}(|A|-|\pi_G A|)$ messages.

## Any wrapper width and any number of centered coordinates

The exact formula without a width assumption uses all face sizes. Let $f_m(r)$ be the sum of the $r$ largest entries of the multiset $\{2^{-|S|}:S\subseteq[m]\}$, where $0\le r\le2^m$. At one binary corner and a fixed $g$, each set $S$ of zero positions gives precisely one possible incident trit word. Different check values must use different such words by determinism. Hence the total charge at the corner is at most $\sum_g f_m(|(A_e)_g|)$. The resulting exact maximum is

$$2^m\max_{\substack{A\text{ independent in }G\boxtimes H\\ |A_g|\le2^m\ \forall g}}
                 \sum_g f_m(|A_g|).$$

To attain the bound, at each $g$ assign the checks in $A_g$ to different zero-sets in order of increasing cardinality. For each chosen pair include all partial strings with its assigned zero-set. Those faces partition the sign vertices for each label. Different labels at one sign vertex belong to $A$, so this construction has a single check for every retained payload and is physically independent. When $|A_g|\le m+1$, one has $f_m(|A_g|)=(1+|A_g|)/2$ for a nonempty fiber, recovering the first theorem.

For six centered trits without additional unrestricted payload, the exact optimum is $64 f_6(\min(\alpha(H),64))$. One zero-set is empty, six have size one and fifteen have size two. This gives the following exact message counts for successive heptagon checks.

| Check coordinates | Usable independent check values, capped at 64 | Retained centered payloads out of 729 |
|---|---:|---:|
| One | 3 | 128 |
| Two | 10 | 304 |
| Three | 33 | 584 |
| Four | 64 | 729 |

For four checks, the product of two ten-word square codes already supplies 100 distinguishable labels, of which 64 suffice. Three checks cannot distinguish the 64 words in a single sign clique, so four are necessary to retain every centered payload. The result concerns selected raw payloads and deterministic checks. [Exact multi-check constructions](check_fusion.py)

More generally, the minimum number of check coordinates to transmit **all** $3^m$ raw centered payloads is exactly

$$r(m)=\min\{r\ge0:\alpha(C_7^{\boxtimes r})\ge2^m\}.$$

Every sign clique has $2^m$ words and forces that many pairwise distinguishable check values. Conversely, assign distinct independent check values to the $2^m$ possible sets of zero positions. Two different raw words with the same zero-set have opposite nonzero signs somewhere, which are already distinguishable. This proves necessity and sufficiency for every $m$. It also gives the limiting check fraction

$$\lim_{m\to\infty}\frac{r(m)}m=\frac{\log 2}{\log\Theta(C_7)}.$$

Indeed $\alpha_r^{1/r}\to\Theta$ by supermultiplicativity, and $\alpha_r\le\Theta^r$ supplies the lower bound on $r(m)$. For every $1<c<\Theta$, all sufficiently large $r$ have $\alpha_r\ge c^r$. Taking $r=\lceil m\log 2/\log c\rceil$ and then $c\uparrow\Theta$ gives the matching upper limit. Thus the exact asymptotic redundancy of repeated full-payload wrapping is equivalent to the unrestricted Shannon capacity.

## Free heptagon coordinates

For a single heptagon check one has $\alpha(H)=3$, so two centered coordinates suffice regardless of the size of the extra payload. For $m\ge2$ the first three exact counts are

| Fully unrestricted payload coordinates | $\Omega$ | Number of wrapped messages |
|---|---:|---:|
| None | $4$ | $2^{m+1}$ |
| One | $17$ | $17\cdot2^{m-1}$ |
| Two | $66$ | $33\cdot2^m$ |

The first line recovers the centered-chart theorem. In that case every optimal support consists of all sign vertices together with a spanning two-regular graph of sign edges. Equality in the corner inequality forces all vertices and exactly two edges at each one, and excludes higher-dimensional faces. Conversely the sign cube is bipartite, so the cycles of every such graph can be colored alternately with checks $2$ and $4$, using check $0$ on vertices.

For one free coordinate take the ten-word square code $\{(\lfloor7j/10\rfloor,\lfloor21j/10\rfloor)\bmod7:0\le j<10\}$. It uses all seven payload letters, simultaneously attaining $|A|\le10$ and $|\pi_G A|\le7$. For two free coordinates, cube orbit representative 214 has 33 words and projects injectively when coordinate 1 is designated as the check, with coordinates numbered from zero. Both summands attain the known independence upper bound 33. The witness and the finite cube theorem suffice for this result. Ten of the 3,048 choices of archived representative and marked coordinate give such a projection, counting every representative once. [Cube orbit file](../../../../../search/upper/c7_cube_33_orbits.txt) · [Physical fusion checker](check_fusion.py)

This model retains the full rate question when the number of unrestricted payload coordinates grows. For a maximum independent set $A$ in $G\boxtimes H$, each fiber has at most $\alpha(H)$ words, so

$$ (1+1/\alpha(H))\,\alpha(G\boxtimes H)
 \le\Omega(G,H)\le2\alpha(G\boxtimes H).$$

With fixed $m\ge2$, $G=C_7^{\boxtimes s}$ and $H=C_7$, taking $(s+m+1)$-st roots shows that the fused model has limiting rate exactly $\Theta(C_7)$. The finite identity expresses the upper-bound goal as a projection-weighted independent-set bound. Computing its first three terms leaves the unrestricted interval unchanged.
