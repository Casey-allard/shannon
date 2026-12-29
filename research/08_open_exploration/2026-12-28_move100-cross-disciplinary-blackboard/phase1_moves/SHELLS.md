# A many-coordinate comparison without a distance cutoff

[The one-input argument](../G81.md#closing-the-irregular-graph-gap) uses leaf deletion and stationarity. The [angular argument](HARDENING.md#paying-for-changes-around-a-walk) uses output geometry. Here allow arbitrarily many simultaneous changes and price them using a theta matrix on the occurrence graph. For a symmetric family this works for **all masses**, including those breaking every symmetry.

Let $G$ have one vertex per occurrence, distinct vertices adjacent for confusable output labels. Inputs $x_v\in\mathbb F_7^m$ must be confusable on edges. With $T=7/(1+2u)$ and $u=1/(2\cos(\pi/7))$, put $3\le r\le T$, $b=7/r-2$, $a=2-b$ and $D=aI+bA(C_7)$. As in [Profiles](PROFILES.md), the energy matrix is
$$
 K_{vw}=Q_G(v,w)D^{\otimes m}(x_v,x_w).
$$

### A sufficient condition

Suppose a real theta dual matrix $M$ has diagonal one, vanishes on separated pairs of $G$, dominates $J/\vartheta(G)$ in PSD order, and satisfies on every edge
$$
 M_{vw}\le u^{d_H(x_v,x_w)}.
$$
Then every unit probability law has energy at least $1/\vartheta(G)$, hence at least the reciprocal theta of the output graph by the label map.

Take $R_{ij}=1+(a-1)\cos(6\pi(i-j)/7)$. This dominates $J$ in PSD order and has diagonal $a$. On adjacent letters its value is positive and at most $b/u$, since $u-(a-1)/2\le b$ is equivalent to $b\ge 2u-1$. Pull back $R^{\otimes m}$ along the input map. Its entrywise product with $M$ dominates $M$ in PSD order by Schur multiplication, and is entrywise at most $K$. This suffices on nonnegative laws. Below $T$ the comparison continues to prove the same theta bound, with slack on changed edges. An independent output code sees no edge slack.

### Arbitrary families of coordinate supports

Take $G$ on all inputs with one vertex per input. Declare a pair adjacent if its difference is ternary, nonzero and its set of changed positions belongs to a prescribed family. No closure under subsets or coordinate permutations is assumed. The sufficient condition always holds.

Average an optimal theta dual matrix over translations and independent sign reversals. Its entries on ternary differences depend only on the support $S$, say $h_S$, including $h_\varnothing=1$ and zero for disallowed sets. Its character eigenvalues are
$$
 f(x)=\sum_S 2^{|S|} h_S\prod_{i\in S} x_i,\qquad x_i=\cos(2\pi k_i/7).
$$
In particular $f$ is nonnegative at every corner with $x_i\in\{1,-c\}$, $c=\cos(\pi/7)$. Give independent coordinates mean zero on those two values. Their second moments are $c$, and $\mathbb E f=1$. Orthogonality gives
$$
 (2c)^{|S|} h_S=\mathbb E[f(x)\prod_{i\in S}x_i].
$$
The absolute value is at most one, proving the required bound. This proves the comparison for the specified occurrence graph with its natural inputs. The supremum over other input assignments to its labels remains open.

### Why averaging signs needs a hypothesis

Allow just the two opposite steps $(1,1),(-1,-1)$ on the square. The graph is seven disjoint seven-cycles. A capped certificate would give row sums at most $1+2u^2$, while domination of $J/(7T)$ requires average row sum at least $7/T=1+2u$. The actual energy bound still holds since the diagonal $a^2$ alone exceeds $7/T$. Thus the entry cap cannot be required for general graphs. Adding the reflected edges changes the graph and need not preserve the target theta.

### A weaker estimate for individual directions

Drop sign invariance but keep translations. Write $B=7/T$, take $r=T$ and retain a symmetric subset $U$ of ternary steps including zero. Average a theta dual over translations. Let $h_d$ be its coefficient on step $d$, zero off $U$, and $f$ its nonnegative character polynomial on $\mathbb F_7^m$ with mean $h_0=1$. Put $\gamma=f(0)/B^m\ge T^m/\vartheta(G)$. Sample a ternary step $d$ independently with probabilities $(a,b,b)/B$ and set $Z=h_d/u^{|d|}$ where $|d|$ counts nonzero entries.

Then $\mathbb E Z\ge\gamma$. Indeed the sign-averaged polynomial gives the tilted probability law from the support argument above (density $f$ after averaging signs, relative to the mean-zero corner law). Its all-one atom is $\gamma$. Under it $\mathbb E Z$ is the mean of $\prod_i(1-p+p x_i)$ with $p=2b/B$. Every factor is nonnegative and the product equals one at that atom.

Also $\mathbb E|Z|^2\le1$. For $w=b/(au^2)<1/2$, prove by induction
$$
 \sum_d w^{|d|}|h_d|^2\le (1+2wu^2)^m.
$$
Split the last argument as $f(y,t)=f_0(y)+2\Re(\omega^t f_1(y))$. One of the seven rotations has real part at most $-c|f_1(y)|$, so $|f_1|\le u f_0$. The weighted squared norm on the other arguments is convolution pairing with the entrywise nonnegative kernel $\prod_i(1+2w\cos(2\pi(y_i-y_i')/7))$ under independent uniform arguments. Thus the $f_1$ norm squared is at most $u^2$ times that of $f_0$. This proves the recursion, and multiplying by $(a/B)^m$ gives the claim.

Cauchy now yields $\Pr(d\in U)\ge\gamma^2$. This is only a squared estimate for uniform mass. The desired linear estimate would require $\Pr(d\in U)\ge T^m/\vartheta(G)$. The independent reviewer reached the same squared estimate. The seven disjoint cycles above already permit coefficients larger than the individual bound $u^{|d|}$.
