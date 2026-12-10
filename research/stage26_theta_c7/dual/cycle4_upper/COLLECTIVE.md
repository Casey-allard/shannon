# A simultaneous obstruction for many distant marked words

A code can have a linear number of distinguishing positions in every pair and still fail the simultaneous positive completion $G_np=\mathbf1$, $p|_R=1$. This happens on families of rate exceeding any fixed number below the actual Shannon capacity. The relative-distance constant may depend on that number. For other well-separated families a single completion can accommodate exponentially many roots. Thus knowing the physical separation of all pairs does not decide this test for the whole code. [Definitions and two-root classification](README.md)

## One observer can rule out a common completion

Use the same $a=(2\cos(\pi/7))^{-1}$, $T=\vartheta(C_7)$ and product Gram matrix $G_n$. For a marked independent set $R$ and any physical location $y$, set

$$s_R(y)=\sum_{r\in R}G_n(y,r).$$

If $p$ is a nonnegative completion, then $1=(G_np)(y)\ge s_R(y)$. This constraint measures the combined contribution of all marked words that are confusable with $y$ even though those words are pairwise distinguishable from each other.

There is a quantitative consequence for the actual optimized upper $U(R)$. The residual handle $h_R=h_n-\sum_{r\in R}v_r$ responds with $1-s_R(y)$ at $y$ and with one at every residual vertex. If $D$ is any physical independent set of observer sites, the vectors $v_y$ for $y\in D$ are orthonormal. Add $\sum_{y\in D}(s_R(y)-1)_+v_y$ to $h_R$. The Gram entries are nonnegative, so every residual response is still at least one. Computing the squared norm gives

$$U(R)\le T^n-\sum_{y\in D}(s_R(y)-1)_+^2.$$

In particular an observer with $s_R(y)>1$ disproves **equality** of the optimized fixed-frame upper, as well as disproving completion. Averaging translates of any fixed independent $D$ gives another certificate with subtraction $(|D|/7^n)\sum_y(s_R(y)-1)_+^2$.

The largest possible reading at a single observer is $(2a)^n$. Translate the observer to zero. Each marked word contributing positively has ternary coordinates and fixes signs on its $h$ nonzero entries, determining a face of the sign cube $\{-1,+1\}^n$ of relative size $2^{-h}$. Distinct contributing roots are distinguishable only if they fix opposite signs somewhere, so these faces are disjoint. Hence $\sum 2^{-h}\le1$ and $\sum a^h\le(2a)^n$. The complete sign cube attains the latter value. If the marked words all have at least $d$ separating coordinates per pair, each of two or more roots touching the same observer has at least $d$ fixed signs: every separating position forces opposite signed offsets. An overflow at a single observer then needs more than $a^{-d}$ touching roots, since each contributes at most $a^d$.

## Explicit and asymptotic counterexamples

Use the binary Hamming code with parity-check columns the 63 distinct nonzero six-bit vectors. The matrix has rank six, includes no zero or repeated column, and contains columns $1,2,3$ (in binary) with sum zero. Its kernel has size $2^{57}$ and minimum Hamming distance exactly three. Map its bits to physical letters $-1,+1$. Every pair has at least three physically distinguishing coordinates, so **every pair separately** admits the positive completion of the two-word theorem. At the origin,

$$s_R(0)=2^{57}a^{63}>2^{57}(11/20)^{63}>6.$$

Here $1-a-2a^2+a^3=0$, and the cubic is positive at $11/20$ and decreasing up to $a$. Thus one observer excludes the collective completion and saves more than 25 in the real-valued handle bound. The code description and integer comparisons suffice to check this example without expanding its $2^{57}$ elements.

For linear separation in growing dimension $l$, greedily choose a binary code $R_l$ of minimum distance $\lfloor l/100\rfloor+1$. Its size is at least $2^l/V$, where $V=\sum_{j\le l/100}\binom lj$. Substituting $x=1/100$ in $(1+x)^l$ gives $V\le[(101/100)100^{1/100}]^l<(11/10)^l$, using $100\cdot101^{100}<110^{100}$. Consequently $s_{R_l}(0)=|R_l|a^l>1$ and grows exponentially. All pairwise Hamming differences again correspond to genuine physical separation.

To obtain high rate, fix $1<R_0<R_1<\Theta(C_7)$. There are arbitrarily long physical bulk codes $B$ of root rate above $R_1$ with at least $\beta m$ physically distinguishing positions per pair, for a constant $\beta>0$ and bulk length $m$. One proof starts with a higher-rate inner code and applies a small-relative-distance Gilbert code to its block symbols: each unequal block contributes a physical separator. Append the **independent** binary factor $R_l$ above, with $l/m$ a sufficiently small fixed positive ratio. Even ignoring the binary messages, $|B|^{1/(m+l)}>R_0$ for this choice. Any two distinct product words differ either in the bulk or the binary factor, so the minimum separator count is linear in $m+l$. Each $(b,0)$ with $b\in B$ has reading $|R_l|a^l$. All these observers are independent, giving the total subtraction $|B|(|R_l|a^l-1)^2$. Selecting $R_0\uparrow\Theta(C_7)$ and sufficiently large available lengths on each step makes the minimum separator count exceed any prescribed $b(n)=o(n)$ while the root rate tends to the true capacity. [Physical-distance selection](../cycle3_deformation/ROBUST_SECTIONS.md) · [Fixed-rate robust-code theorem](../cycle4_theta_face/ROBUST_CODES.md)

## A positive criterion with exponentially many roots

Suppose a prefix code $P$ has a single positive completion equal to one at all its words. Every subset of $P^t$ has such a completion, given by the tensor product. Further, any collection whose projections onto this prefix form distinct words of that subset retains a completion for arbitrary additional suffix symbols: multiply the prefix completion at $x$ by the one-word tail completion $F_{b(x)}(y)$ matching the specified suffix at each root. Convolving first in $y$ restores the prefix function. In particular the two-word physical alphabet $P=\{(0,0),(2,2)\}$ has a certified simultaneous completion. Take a positive-rate binary outer code of positive relative distance over the two letters, as in the preceding Gilbert calculation. This gives exponentially many jointly completable roots with a linear number of separating positions, even after arbitrary suffix assignments of comparable length.

The negative examples obstruct replacing collective feasibility by pairwise distance. Their savings in a restricted handle bound do not establish an unrestricted capacity improvement. For one observer even the largest possible subtraction grows only as $(2a)^{2n}$, with $(2a)^2<T$. Using many independent observers or coupling different geometric tests would require a new lower estimate valid on optimizing physical codes.
