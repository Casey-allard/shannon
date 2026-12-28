# Can a minimal witness hide in bounded occupied lengths?

A tight **finite** partial code at the Lovász rate is impossible by conjugation. The finite-state obstruction in [SWITCH](SWITCH.md) also needs a finite description. Here the number of sites and the number of different continuation languages can both diverge. We obtain an alternative to the [sparse layer](SPARSE.md) argument, and a local test that survives passage to the limit.

## Compactness alternative

Let $r_j\uparrow T=\vartheta(C_7)$ and suppose separated partial codes $C_j$ with no empty word satisfy $\sum_{x\in C_j}r_j^{-d(x)}>1$, where $d$ counts fixed letters. In particular these exist under equality. Pass to a subsequence. At least one of the following holds.

* There are occupied lengths $d_j\to\infty$ with $\log M_{j,d_j}=d_j\log T-o(d_j)$, where $M_{j,d}$ counts the words of cost $d$. These are the layers to which [SPARSE](SPARSE.md) applies with all sites marked. A prescribed proportion of the layout can also be marked by uniformly sampling a block, then keeping a common occupied count of order $d_j$ on it. Indeed the count per word is hypergeometric with variance at most $d_j$, so some block retains at least half the words at counts above half the mean for large $j$. Taking the largest such count class loses at most another factor $d_j+1$.
* There is a **countably infinite** separated code $C$ of finite nonempty partial words on countably many coordinates with
$$
 \sum_{x\in C}T^{-d(x)}=1,\qquad
 \sum_{x\in C}T^{-d(x)}e^{\epsilon d(x)}<\infty
$$
for some $\epsilon>0$.

Indeed Bessel with the cycle handle at blanks gives $M_{j,d}\le T^d$. If the first alternative fails there is a fixed $\delta>0$ and a cutoff beyond which $M_{j,d}\le (Te^{-\delta})^d$ uniformly for large $j$, by diagonal selection. This gives a summable tail even at $r_j$ for large $j$. For each fixed cost cutoff $D$ the number of occupied positions used by all words up to that cost is bounded by $\sum_{d\le D} d T^d$. Order positions by first cost of use, breaking ties arbitrarily. Diagonal extraction stabilizes the actual words up to each cutoff. All pairs still separate, and dominated convergence gives weight at least one at $T$. Bessel gives at most one. A finite sum equaling one would stay one under the conjugation $\cos(\pi/7)\mapsto\cos(3\pi/7)$ although all the terms strictly increase. This excludes a finite limit.

Conversely, a countable code of total weight one (even without the tail condition) proves $\Theta(C_7)=T$. For each $r<T$ some finite subset has weight above one at $r$. Use its finite union of sites and the [filling recurrence](EXTERNAL.md#why-the-verification-works). This argument does not assert that the first alternative implies the second.

## An exact equation in every exterior cylinder

Use $q=\cos(\pi/7)$, $u=1/(2q)$, $t=1/T$, $P=I+uA(C_7)$ and $R_2=2q-1$, $R_3=2q(1-R_2)$. For **any** countable code of weight one take a word $x$, its fixed set $D$, a site $i\in D$ and a letter $b$ at distance $s=2$ or $3$ from $x_i$. Prescribe arbitrary letters $z$ on any finite $F$ disjoint from $D$.

Sum over all words $y$ with $y_i=b$ separated from $x$ **only** at $i$, and confusable with $z$ wherever fixed on $F$. Let $a_y$ count adjacent fixed differences on $D\setminus\{i\}$ against $x$ and on $F$ against $z$. Let $l_y$ count fixed positions of $y$ outside $D\cup F$. Then
$$
 \boxed{\sum_y u^{a_y} t^{l_y}=R_s.} \tag{1}
$$
For $s=2$ the sum has infinitely many positive terms for **every** $F,z$. Their $l_y$ are unbounded.

Use unit vectors $v_a$ of Gram $P$ and unit handle $h$ with $\langle v_a,h\rangle=\sqrt t$. Take the inner product space of tensors equal to $h$ off a finite set, identified by adjoining $h$ factors, and complete it. The word tensors $V_y$ are orthonormal. By Bessel equality their weighted sum $\sum_y t^{d(y)/2} V_y$ equals the all-handle tensor in norm. Test against the tensor with $v_{x_j}$ on $D\setminus\{i\}$, $v_{z_j}$ on $F$ and the [dual vector](../../2026-12-27_move99-configuration-entropy/BALANCE_COMPONENTS.md) $d_{x_i b}$ at $i$. The dual is orthogonal to $v_{x_i}$ and the three other separating letters, pairs to one with $v_b$ and to $\sqrt t R_s$ with $h$. Any word failing to separate at $i$ must separate from $x$ elsewhere and contributes zero. Divide by $t^{(|D|+|F|)/2}$. Every unused site of $y$ within the test contributes a handle overlap, and every fixed site beyond it contributes $t$, yielding (1).

If there were only finitely many terms for $s=2$, conjugation as above would give a positive sum because both $u$ and $t$ have positive images, but $R_2$ maps to a negative number. Bounded $l_y$ would bound the number of terms by Bessel. This also forces a genuine physical one-step difference on each distance-two exclusive edge. In fact for any one neighbor take $F$ to be all its extra positions and set $z$ to match it. Then $u^{a_y}\le R_s$ with $a_y$ now counting only real adjacent differences against $x$. Thus $a_y\ge1$ for $s=2$ and $a_y\ge2$ for $s=3$, since $u>R_3$. Every word has at least three fixed letters.

A sharper consequence for a prescribed $x,i,b$ at distance two is that the outside projections of the neighbors **cannot** themselves be a separated family. Pin one projection to its own fixed letters. Infinitely many other neighbors survive and must separate from it somewhere on $D\setminus\{i\}$. Such a separation requires opposite one-step displacements about $x$. This conclusion applies even if the selected neighbor has arbitrarily large cost.

The outstanding issue is whether the infinitely many compatible terms in all these cylinders can coexist with pairwise separation and an exponentially decaying cost tail. Applying a field embedding to an infinite sum would be unjustified. The finite obstruction only rules out cylinders containing finitely many terms.

## An exponential requirement in every cylinder

For $s=2$ we have the stronger conclusion
$$
 \sum_{y\ \mathrm{in}\ (1)}(3/7)^{l_y}=\infty.
$$
In particular, writing $N_l$ for the number of such neighbors with $l_y=l$ gives $\limsup N_l^{1/l}\ge7/3$ for every finite prescription. Codex and the mathematics reviewer independently derived this extension.

Fill all remaining positions independently uniformly. In each term of (1), replace every remaining factor $t$ by $P$ evaluated at the random letter against the fixed letter of $y$. The mean is $t$. Every finite subsum of this random series is at most $R_2$ pointwise by (1) applied to the union of the finitely many additional supports. Nonnegativity and Tonelli give mean $R_2$ for the whole sum, hence equality almost surely. A finite number of surviving terms would give the forbidden finite representation by powers of $u$. The expected number of survivors must therefore be infinite, proving the claim. No independence between survival events is required.

For the exponential-tail branch we now have a genuine interval of possible growth rates, from $7/3$ up to a strict ceiling below $T$. The test uses the two positive conjugates of the heptagon parameter. On the pentagon diagonal a distance-two switch is paid for by one adjacent difference, with $R_2=u$, so the conjugation step cannot apply.
