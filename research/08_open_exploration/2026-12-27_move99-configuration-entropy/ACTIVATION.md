# A short block can switch on a large set of contacts at once

B58 leaves simultaneous activation open. The [Stage 26 guard](../../05_exact_theta_stages/stage26_theta_c7/dual/cycle3_deformation/CHIRAL_DENSITY.md) can hide contacts. Here a shared set of guard coordinates hides **all** contacts on the data and then restores them together under the actual random legal process. One can even force persistent locking on an explicit base. The cost depends on the scale. The argument grew out of independent work by Codex and [Gemini G04](G04-REVIEW.md). The two constructions use different guard distributions.

## Construction

Let $B$ be a code of length $d$ and size $q\ge2$. Use $B^t$ on the data axes, numbering its block letters from $0$ to $q-1$. A data word $x$ has color $c(x)$ equal to the sum of its block labels modulo $q$. Each directed contact on a data axis changes exactly one block and thus changes color. Different blocks cannot each differ without each providing a separation.

Use $p$ guard positions and $q$ extra slots of $4p$ positions each. Assume $\log q=o(p)$ and take $p$ large. Replace each data word by $2^{4p}$ copies. A copy carries a distinct string in $\{0,2\}^{4p}$ on the slot of its color and all ones on the other slots. Two copies of different colors are automatically near on **every** slot. Copies of a single data word are separated in its slot.

Use a binary matrix $H$ with $p$ columns and $r=\lfloor p/4\rfloor$ independent rows. Give the colors distinct syndromes $s_c$ with their first $r-\lceil\log_2 q\rceil$ bits zero. For each data word assign the binary strings $g$ satisfying $Hg=s_c$ equally often among the copies. The guard letters are $2g$.

Require two properties of $H$.

1. Every nonzero vector annihilated by the **leading** $r-\lceil\log_2 q\rceil$ rows has weight greater than $p/100$. This includes differences between strings of different colors. Minimum distance within one coset alone would not suffice.
2. For a fair random subset $S$ of columns the probability that $H_S$ fails to span is $e^{-\Omega(p)}$ or smaller.

Such matrices exist. With iid fair entries the failure probability in (1) is bounded by $2^{p h_2(.01)-r+\lceil\log_2 q\rceil}$ where $h_2$ is binary entropy in bits. Conditional on $|S|\ge p/3$, the probability of rank failure over the matrix is at most $2^{r-p/3}$ by testing nonzero row combinations. Smaller $S$ are exponentially unlikely. Markov's inequality gives a deterministic choice with both properties, including full rank.

The length and size are
$$
n=dt+(1+4q)p,\qquad M=q^t 2^{4p}.
$$
All words are distinguished outside the guards. Initially **no data axis has any arc**. An arc between distinct data words would require a base contact, hence different colors and a guard separation. Copies of the same data word agree on all data positions.

## Random update and simultaneous activation

Keep each copy independently with probability $\rho\in[2^{-p},1]$, allowing $\rho=1$. Update all guards first, once each, by the uniform legal positive slides of [M99.5](SWITCHING.md). At these steps every assignment is legal, so the bits $b$ are iid fair across guards and retained copies. The final guard is $2g+b$. Put $S=\{j:g_j\ne b_j\}$. On $S$ its values are 1 or 2, and off $S$ they are 0 or 3. Call a copy good if $H_S$ spans. Fully free copies have $S=[p]$ and are good.

For the scalings below the following event has probability tending to one. For every data word and every allowed pair $(g,b)$ its cell contains
$$
(1\pm 1/p)\mu,\qquad \mu=\rho\,2^{2p+r}\ge2^{p+r}
$$
copies. Indeed each guard string occurs $2^{3p+r}$ times before thinning. Apply a binomial tail bound and take a union bound over at most $q^t 2^{2p}$ cells. It suffices that $t\log q+p=o(2^{p+r}/p^2)$. The fraction of bad copies is then exponentially small in $p$, uniformly per data word.

Fix any good copy over $x$ and any base contact neighbor $y$ in either direction. Change $g$ only inside $S$ to a string $g'$ with syndrome $s_{c(y)}$. Choose $b'=1-g'$. This fully free target agrees in original guard bits outside $S$, where the final distance is one, and on $S$ both final letters are 1 or 2. Thus there are at least $(1-1/p)\mu$ active partners **for every such neighbor at once**. Every new arc has needed more than $p/100$ two-step gaps to shrink in one history. The rare exceptions among source words matter. A source with $S=\varnothing$ cannot participate in a contact between different colors.

## Persistence for a locked base

Assume the directed graph of $B$ on each axis is strongly connected. This holds for the [external 367-word witness](checks/contacts.py) and the optimal pentagon square. The other 367-word seed has singleton slides and does not meet this hypothesis.

A fiber fixes all data blocks except one. For each axis of that block the fully free copies of the fiber form a strongly connected subgraph. Every base arc lifts to all pairs between the corresponding fully free copies, and paths returning to a base vertex allow changes of copy. Each good copy has both an incoming and an outgoing arc to this subgraph by the preceding construction. All good copies of that fiber must therefore make the same move.

This persists through **every** legal history on distinct data axes after the guard phase, keeping the slots fixed. Induct over the steps. Earlier moves within the same block translated the good copies of the fiber together. Earlier moves in other blocks changed originally identical letters by at most one step between the two words. Hence the original arcs used in the fiber proof still exist for the next untouched axis. Extra arcs can only add constraints. For $m$ retained words and $m_{\rm bad}$ bad ones there are at most $2^{q^{t-1}+m_{\rm bad}}$ legal masks per data step. The normalized log count per word vanishes. This is a dynamical obstruction even to changing the order of the data axes.

## Transfer for an arbitrary base

For every good $S$, fix one vector $v_c$ supported in $S$ solving $Hv_c=s_c$ per color. For each $a\in\ker H$, use $g=a+v_c$ and $b=g+\mathbf1_S$ over the binary field at each data word of color $c$. The guards of different colors are mutually near, by agreement of $g$ off $S$ and freedom on $S$. Take $\lfloor(1-1/p)\mu\rfloor$ disjoint groups, each selecting one copy from every data word in these cells. Over all good $S,a$ the groups are disjoint and cover $1-o(1)$ of the retained code.

Within a group, on a fixed one-block fiber the colors are all distinct. Consequently every legal data trajectory restricts to a legal $B$ trajectory there. Two words in that fiber cannot separate on any other block during the trajectory, since the other blocks started equal. One must use fibers here. A pair differing on several blocks can have equal colors and permanent separation on a slot.

Let $F_B(\pi)$ count histories on $B$ in a fixed order $\pi$ of its $d$ axes. A global order on the data induces $\pi_j$ on block $j$. For each group the number of data mask arrays is at most
$$
\prod_{j=1}^t F_B(\pi_j)^{q^{t-1}}.
$$
These projections determine all entries of the array. The leftover words cost at most $dt\log2$ each. If $q=T^{d+o(d)}$, then $\log F_B(\pi)=o(dq)$ uniformly, by the disjoint-box injection into [M99.1](COUNTING.md). Hence normalized data entropy vanishes in this case as well. The single-axis version bounds the normalized log number of initial data masks by the corresponding value on $B$ plus $o(1)$.

## Which quantifiers survive?

* **Fixed positive cost.** Fix $B$ and take $t=\lceil A p\rceil$ with a fixed large $A$. The root tends to $(q^A 2^4)^{1/(dA+1+4q)}$, arbitrarily close to $q^{1/d}$ from below for the bases above. Guard steps and required shrinks are linear in $n$, and partners exponential in $n$. For the locked 367 base one gets persistent locking on all data axes after this schedule. The guard steps themselves have full entropy and a positive limiting density.
* **Vanishing cost.** Take growing $d$, maximum $B$, $p=d^2$, $t=q^2p$. The root tends to $\Theta(C_7)$ and data axes have density tending to one. [M99.8](ANCHORS.md) permits choosing $B$ with a positive fraction of word-axis pairs having both signs, and almost all pairs under hypothetical Lovász equality. Those contacts activate together for almost all their copies. At equality one can also take the base state in [M99.5](SWITCHING.md#simultaneous-restriction-after-a-short-sequence) with small normalized log counts on every axis outside $o(d)$. The guaranteed multiplicity is exponential in $p=o(n)$. This does not give a fixed exponential base above one in $n$.
* **Selective thinning.** Retain a single checksum class of data words. The cost is exactly a factor $q$ before random thinning. No original data contact survives or can reappear through the guard phase, regardless of its masks. Later data moves may create new contacts. A random thinning theorem cannot exclude this choice. Even for fixed $B$, the selection costs only a constant factor.

The same slot and guard letters work modulo five, including the distances between 0 and 3. This construction does not distinguish the cycles. It does not supply a theta-rate family on the heptagon, force every history to be rigid, or rule out a contradiction via a carefully chosen subcode and schedule.
