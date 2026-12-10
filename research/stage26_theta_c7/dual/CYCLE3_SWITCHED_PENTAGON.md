# An optimal pentagon code forces nonsolvable transport

For an independent code $C\subseteq\mathbb F_q^n$ and an ambient translation $t$, an allowed permutation $\pi_t$ sends every $x\in C$ to a word coordinatewise confusable with $x+t$. Maximum independent codes admit an allowed permutation for every $t$ by Hall exchange. Specifying how the permutations for different $t$ compose is an additional restriction. The example below refutes even the weaker requirement that a complete system generate a solvable group. It is a finite instance of the slope switching used in the archive. [Stage 26 switched pentagon construction](CYCLE2_REPORT.md)

## An explicit optimal code with low energy

In $\mathbb F_5^4$ take

$$C=\{(i,2i,j,s_i j):i,j\in\mathbb F_5\},\qquad s_0=2,\quad s_1=s_2=s_3=s_4=3.$$

Different $i$ are separated by the first pentagon line, and equal $i$ by the last line of slope $2$ or $-2$. Thus $|C|=25=(\sqrt5)^4$ attains the exact theta capacity bound. A physical translation stabilizing $C$ has first two entries $(a,2a)$ and must preserve the slope labels. The unique exceptional slope gives $a=0$. The last two entries $(b,c)$ must satisfy $c=2b=3b$, so the stabilizer is trivial.

The [exact checker](verify_cycle3_switched_pentagon.py) gives $E(C)=8425$ for ordered additive energy. Thus $E(C)/|C|^3=337/625$. Its $t$-fold product remains theta-optimal with trivial stabilizer and has normalized energy $(337/625)^t=5^{-0.0959447\ldots\, (4t)}$. The exponentially low-energy restriction does not rescue exact commutation.

In any regular rounded-character parametrization by an abelian group of order $25^t$, a nonzero element of order five has integer displacement in every circle coordinate modulo five. It would therefore induce a physical translation preserving the product. At least one displacement is nonzero by injectivity of the parametrization. This rules out every such parametrization.

## Why every complete matching system generates a nonsolvable group

Fix arbitrary allowed permutations for all physical translations of $C$. Consider only those with prefix $(a,2a)$. Every resulting permutation sends the five-word fiber above $i$ onto the fiber above $i+a$, because the prefix line consists of independent words. The group $G$ they generate acts on the five fibers by shifts. Denote the kernel by $N$ and its restriction to fiber $i$ by $N_i\le S_5$.

For the translation $(0,0,1,s_i)$ every word in fiber $i$ is translated to a codeword in that same fiber. The only codeword confusable with that target is itself, so the selected permutation restricts there to $j\mapsto j+1$. It fixes all fiber labels and belongs to $N$. Thus each $N_i$ contains the standard group of cyclic shifts.

Suppose $G$ were solvable. Each $N_i$ would be solvable, and its shift subgroup would be the unique Sylow-five subgroup. Indeed a subgroup of $S_5$ has either one or six Sylow-five subgroups. In the latter case it contains all 24 five-cycles and hence all of the nonsolvable group $A_5$, as the five-cycles generate $A_5$. Now a selected permutation with prefix shift $a$ conjugates $N_i$ onto $N_{i+a}$ on the two fibers, by normality of $N$. Its fiber bijection therefore conjugates the standard cyclic shifts onto themselves. It must be an affine map $j\mapsto kj+b$ for $k\ne0$.

Take a translation from a slope-2 fiber to a slope-3 fiber, for example $(1,2,0,0)$ on the fiber over zero. For an affine matching, the third-coordinate differences $(k-1)j+b$ must all lie in $\{0,\pm1\}$, forcing $k=1$. The last-coordinate differences then range over all five residues as $j$ varies, a contradiction. There are exactly two allowed zero-suffix-shift matchings between the two lines; neither is affine. Thus $G$ and the full group of selected transports are nonsolvable. The same conclusion holds for $C^t$, by restricting translations supported in the first block to a fiber with all other blocks fixed.

## Removing Cartesian decompositions

Let $B=C^t$, choose one $b_0\in B$, and append $(y,s(b)y)$ to each $b$ for every $y\in\mathbb F_5$, where $s(b)=2$ if $b=b_0$ and $3$ otherwise. The resulting $5|B|$ words in $4t+2$ coordinates are again theta-optimal. Any physical translation must preserve the unique slope-2 base fiber, hence fix the base and both fiber directions. Its stabilizer is trivial. For each additive quadruple in $B$, at most $5^3$ fiber choices give an additive quadruple in the new code; three choices determine the fourth. Thus the normalized energy is at most $(337/625)^t$.

There is no nontrivial Cartesian coordinate split. For a uniformly sampled codeword the two added coordinates vanish together and nontrivially, so they must lie on the same side of any putative product split. The positive-probability event $y\ne0$ and $s(b)y=2y$ forces *every* base coordinate to its $b_0$ value. Since all base coordinates vary, none can be independent of the added pair. This gives irreducible, low-energy optimal examples with no rounded labeling and no complete commuting action.

There is also a stability warning in the opposite energy regime. If $B$ is a product of additive pentagon lines, the same one-fiber switch differs from the additive code using slope three everywhere by four deletions and four insertions, however large $B$ is. Conjugating the additive commuting permutations by a bijection that fixes common words gives commuting permutations on the switched code for every translation. Each permutation can violate physical confusability on at most eight inputs, the four moved inputs and four preimages of moved outputs. The new optimum still has trivial stabilizer. Exact transport coherence can therefore fail under a vanishing fraction of word changes.

The results concern universal statements about all optimal codes. The additive pentagon line still supplies an optimal sequence with complete commuting transports. An existence-based selection or a quantitatively approximate coherence theorem could survive. For $C_7$ either one would need a proof deriving it at near-theta rate and an independent estimate relating the selected transports to a rate loss. No such estimate is supplied here.
