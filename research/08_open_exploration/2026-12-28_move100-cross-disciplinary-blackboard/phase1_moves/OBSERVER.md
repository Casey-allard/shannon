# Mixed pairs when most positions can be blank

Write $d_x$ for the number of fixed sites of a partial word. Distances refer only to jointly fixed sites. A code separates each pair by a two or a three. A mixed pair has a one and a two but no three.

The exact [B53 full-word argument](../../2026-12-27_move97-localized-extraction/AVOIDANCE.md) uses a partition into exact letter fibers. With blanks the blank fiber can cover the entire observer neighborhood of a fixed fiber. Counting both contributions in that induction would be unjustified. We replace expansion by a decoding probability at **one common observation of all the coordinates**. The two-way blank escape in [EXCLUSIVE](EXCLUSIVE.md) is allowed.

## Avoidance with arbitrary supports

**Theorem.** On a separated partial code with no mixed pair,
$$
 \boxed{\sum_x (\sqrt5/7)^{d_x}\le 1.} \tag{1}
$$
The base $7/\sqrt5=3.130495\ldots$ is strictly below $T=\vartheta(C_7)$ and above three. Full words already satisfy the stronger base three. Every finite subfamily uses only finitely many sites, so (1) also covers countably many words of finite cost.

**Geometric mean proof.** An observer $z$ gives a letter on each site. Let $I_i(z_{-i})$ be all letters at $i$ on words compatible everywhere else, meaning that every other fixed letter is within one of its observation. This set is independent in the seven-cycle. If two adjacent letters occurred, their witnesses could have no three. They would need a two elsewhere, making the pair mixed.

Put $t=(\sqrt5-1)/2$. Given $z$, at site $i$ distribute unit mass on the letters of $I_i$ within one of $z_i$, arbitrarily on the alphabet when none qualify. A singleton gets mass one. A tie consists of the two endpoints $z_i\pm1$. When $|I_i|=3$, its step-two graph is a three-vertex path. Give its middle letter $t$ and the competing end $t^2=1-t$. For a two-letter set split any tie equally. For every $a\in I_i$,
$$
 p_i(a\mid z_i=a)=1,\qquad
 p_i(a\mid z_i=a-1)p_i(a\mid z_i=a+1)\ge t^2
$$
with $z_{-i}$ fixed.

The product of these distributions gives the cylinders of the words total mass at most one, by separation. For one word $x$, let $z$ be arbitrary on blanks and equal to $x$ on fixed sites except for a subset $B$ there, where $z_i=x_i\pm1$. Average the log cylinder mass over all signs. In the term for $i\in B$, pair its two signs holding every other sign fixed. The average is at least $\log t$. Thus the arithmetic mean cylinder mass is at least $t^{|B|}$ even though each decoder sees all observations. Averaging over uniform $z$ gives at least
$7^{-d_x}\sum_B(2t)^{|B|}=(\sqrt5/7)^{d_x}$.
Sum over words.

## Localization and deletion

Mark any block $J$. Count a pair only if it is mixed and **all** its twos lie in $J$. Put $k_x=|\operatorname{fix}(x)\cap J|$. On any family avoiding these pairs,
$$
 \sum_x (\sqrt5/7)^{k_x}(2/7)^{d_x-k_x}\le 1. \tag{2}
$$
Outside $J$ draw an independent uniform adjacent pair per site and keep every word matching these pairs wherever fixed. The retained projections on $J$ are separated, injective and mixed-free. Average (1). In fact (2) still holds if a counted pair must have a one **in** $J$ too.

Here is a quantitative version that needs neither minimality nor a lower bound on occupied density. Take $7/\sqrt5<r\le T$, $w_x=r^{-d_x}$ and
$$
 \gamma_r=\frac{\log(3.5/r)}{\log(\sqrt5/2)},\qquad
 \gamma_T=0.47952164\ldots .
$$
Fix $\beta>\gamma_r$. Within each equal-$d$ layer consider the graph of counted pairs with a one in $J$, on words with $k_x\ge\beta d$. By (2) its independence number is at most $r^d e^{-cd}$, where $c=(\beta-\gamma_r)\log(\sqrt5/2)$. The vertices of degree below $e^{cd/2}$ can be greedily colored in at most $1+e^{cd/2}$ colors. Thus the **absolute** exceptional weight in that layer is at most $2e^{-cd/2}$. Summing from $d=D$ gives $O(e^{-cD/2})$. This is not a conditional claim about a tiny subfamily.

The conclusion survives adaptive exclusions. Fix $\beta_0>\beta$ and require $k_x\ge\beta_0 d$ originally. Thin $J$ independently at rate $p$ with $p\beta_0>\beta$. For each such $x$ the probability of falling below $\beta d$ is at most $e^{-bd}$ for some $b>0$. If some set of at most $\epsilon d$ occupied sites of $x$ leaves fewer than $e^{cd/2}$ partners avoiding those sites as separators, choose that set before thinning. Missing it has probability at least $(1-p)^{\epsilon d}$. For $\epsilon$ small enough, subtracting $e^{-bd}$ leaves at least $\frac12(1-p)^{\epsilon d}$ for all sufficiently large $d$. On this event $x$ is an exceptional vertex of the thinned graph, since every resulting partner qualifies in the original graph. Average the absolute bound above, taking $\epsilon|\log(1-p)|<\min(b,c/2)$. The original failing vertices again have exponentially small total weight above $D$. Partners may depend on the exclusion.

For a random block of density above $\beta_0$ the occupancy threshold itself fails with exponentially small probability in $d$ for each word. For total weight at least one these estimates apply to a normalized random word with $d\ge D$ as a joint event. They give no lower bound on the probability of that event. In particular they do not dismiss the [countable alternative](LIMIT.md). And [private branching](SPARSE.md) still obstructs a claim of linearly many separators **per pair**.

## An independent entropy proof and a necessary visibility condition

Take any law of $X$ on any finite separated partial code, allowing mixed pairs. Write $D=\mathbb E d_X$. For $b>0$ draw $Z$ independently given $X$ at each site. At fixed sites give the true symbol probability $a=1/(1+2b)$ and each neighbor $p=ab$. Use the uniform law at blanks. The sets $I_i$ above now need not be independent.

For each $z$ use one binary random variable per site, allocating probability between the two endpoints $z_i\pm1$. For every compatible word impose only the bits corresponding to its **off-center fixed** sites. These cylinders are disjoint. Indeed two compatible words can separate only as opposite endpoints of an observation. The center and blanks cost nothing. If just one endpoint occurs in $I_i$, give it unit probability. When both occur we can choose any positive split based on $I_i$ and the competing pair.

For a fixed letter $v\in I_i$ let $L_i(v)$ be the inverse square root of the product of its two winning probabilities at $z_i=v\pm1$, holding $z_{-i}$ fixed. The entropy of $X$ given $Z=z$ is at most the average negative log cylinder probability by the log-sum inequality. Given $X,Z_{-i}$ the two signs each have probability $p$ at an occupied site. As $H(Z)\le n\log 7$, the chain rule gives
$$
 H(X)\le D[\log7-H(a,p,p)]+2p\,\mathbb E\sum_{i\in\operatorname{fix}(X)}\log L_i(X_i). \tag{3}
$$

Use the step-two graph of $I_i$. On a component which is a path of $h$ vertices, assign tie probabilities in proportion to
$q_j=\sin(j\theta)\sin((j+1)\theta)$, $1\le j\le h$, $\theta=\pi/(h+2)$.
At the right tie a letter wins with probability $\sin(j\theta)/(\lambda_h\sin((j+1)\theta))$, $\lambda_h=2\cos\theta$. At the left tie interchange the sine factors. The formula gives one for a missing competitor at an end. Hence $L_i=\lambda_h$. For the whole cycle split evenly, giving $L_i=2$. This is optimal for the maximum cost on a component. In the weighted mean of the log costs with weights $q_j$, each edge is minimized separately by precisely this split.

With no mixed pair all components have $h\le3$, so $L_i\le\varphi=(1+\sqrt5)/2$. Take $b=1/\varphi$ and use $H(a,p,p)=\log(1+2b)-2p\log b$. This yields $H(X)\le D\log(7/\sqrt5)$. Applying it to probabilities proportional to $(\sqrt5/7)^{d_x}$ proves (1) again.

For general codes set $\lambda=2\cos(\pi/7)$ and $b=1/\lambda$, so $7/(1+2b)=T$. Then (3) reads
$$
 H(X)\le D\log T+2p\,\mathbb E\sum_{i\in\operatorname{fix}(X)}\log(L_i(X_i)/\lambda). \tag{4}
$$
For $D>0$ sample words proportionally to $d_x\Pr(X=x)$, choose a uniform occupied site, then draw the observation given that word. When $H(X)/D\to\log T$, components of size at least five occur with probability at least $\log(\lambda/\sqrt3)/\log(2/\sqrt3)-o(1)=0.275001\ldots-o(1)$, since shorter paths cost at most $\sqrt3$.

### Force a one for the sampled word itself

Say a fixed site is visible for $x,z_{-i}$ if $I_i$ contains a letter adjacent to $x_i$. This witnesses a **true mixed pair from $x$**. The other word has no three and must separate elsewhere. A long path alone would only guarantee a pair somewhere among the observer's candidates.

Put $g=\sqrt{8/3}$. Change the decoder to ensure $L_i\le g$ on invisible letters and $L_i\le2$ everywhere. Number each component in step-two order.

* On paths of at most three vertices retain the sine rule.
* On four vertices give each end $1/4$ at its tie, splitting the middle tie evenly. The ends see one another at distance one. Each interior product is $3/8$.
* On five vertices give each end $1/4$, and the middle $2/3$ at each of its ties. The products are $1/4,1/4,4/9,1/4,1/4$. Only the middle can be invisible.
* From six vertices onward every letter has a neighbor at distance one. Split evenly.

Thus at theta rate the fraction of visible occupied observations is at least
$$
 \boxed{\log(\lambda/g)/\log(2/g)-o(1)=0.485605\ldots-o(1).} \tag{5}
$$
This also has a wordwise tail. Put $V_x=\sum_{i\in\operatorname{fix}(x)}\Pr(\text{visible at }i\mid x)$. Optimizing (4) over the input law with decoder and observer sets fixed gives
$$
 \sum_x T^{-d_x}\exp\{2p[d_x\log(\lambda/g)-V_x\log(2/g)]\}\le1.
$$
Indeed apply (4) to probabilities proportional to its summands. For any fixed deficit below (5) this bounds the exceptional $r^{-d_x}$ mass above $D_0$ exponentially in $D_0$ for $r$ sufficiently close to $T$.

For a particular mixed partner $y$ with a one at $i$, its probability of qualifying given $x$ is exactly
$$
 p^{s_2}(a+p)^{s_1-1}(3/7)^{|\operatorname{fix}(y)\setminus\operatorname{fix}(x)|},
$$
where $s_j$ counts jointly fixed differences of distance $j$. These are **union** probabilities in $V_x$. Adding partner probabilities only gives an upper bound. One cannot multiply the visibility conclusion by the number of partners from (2). Short contacts may account for much of the visibility and different sites can use different witnesses.

### Both signs and posterior mass

The constant in (5) is sharp for a relaxation allowing arbitrary one-site posterior laws in (4). On a four-vertex path give its letters probabilities $(1,3,3,1)/8$. Each tie is then optimal for the mean log cost, with visibility $1/4$. On the whole cycle use the uniform law, with visibility one. Their mean log costs straddle $\log\lambda$. Mixing contexts to reach $\log\lambda$ saturates (5). This does not construct a code. Any strengthening using the same inequality needs additional constraints on the laws or a stronger event.

Force **both** adjacent letters in the same $I_i$ by using $g'=(1+\sqrt{19/3})/2$ instead of $g$. We need $L_i\le g'$ unless both signs occur. On up to four vertices use the original sine rule. On five give the end $1/4$, the second vertex $1-1/g'$ toward the middle, and reflect. The ends see both signs. Each interior product equals $1/(g')^2$ since $(g')^2-g'=4/3$. On six use $1/4,1/3,1/2$ as the left winning probabilities from the outside to the center and reflect. The two central vertices have product $1/3$, all others see both signs. On the cycle split evenly. This gives at least
$\log(\lambda/g')/\log(2/g')-o(1)=0.190315\ldots-o(1)$
with **two different mixed partners** compatible with the same exterior observation.

For an input law as in (4) let $q$ be the conditional letter distribution given $Z_{-i}$ and occupancy at $i$. In the occupied sampling rule the factor $d_x$ cancels in the choice of site, so this is the relevant posterior. Discard all letters of $q$-mass below $10^{-4}$ before constructing either tilted decoder. On edges without retained endpoints use fair coins. Mix each binary decision with a fair coin of weight $\delta=0.0007$. Every retained letter pays at most $-\log(1-\delta)$ extra in $\log L_i$, and discarded letters of total mass at most $\delta$ pay at most $\log(2/\delta)$ each. Thus with $s=g$ or $g'$ the required visibility among retained letters is at least
$$
 \frac{\log(\lambda/s)+\log(1-\delta)-\delta\log(2/\delta)}{\log(2/s)}-o(1).
$$
This gives respectively more than **45.46%** with one sign and **14.16%** with both in the limit inferior. Each named letter, including the sampled one, carries at least $10^{-4}$ of the occupied posterior. The posterior refers to a group of words. It need not put comparable mass on a single partner.

The [finite replay](../checks/observer.py) checks each decision on all nonempty letter sets. For $C_5$ the avoidance proof uses paths of at most two vertices and $t=1/\sqrt2$. The pentagon diagonal itself is mixed. The heptagon component constants and two distinct separation distances cannot be imported into the pentagon or the Haemers control.
