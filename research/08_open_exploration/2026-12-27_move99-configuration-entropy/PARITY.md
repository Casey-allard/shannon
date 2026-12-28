# Sharp two-step bound on unrestricted physical codes

[COMPOSITION](COMPOSITION.md) gives $O(np^2)$ mutual threes under the ambient law. Here the two partners really do pass through a common codeword, and the stationary weights are exact. B68 allowed different middle codes. [B70](WALKS.md) used fixed kernels and prescribed events. The [older keyed construction](../../05_exact_theta_stages/stage26_theta_c7/dual/CYCLE3_KEYED_SELECTION.md) dispersed projections. We instead use parity to make one header change move an entire tail at once, keeping the cross Gram norm one at zero reset.

## Statement

Use $P,Q,u,w,t$ of [LOCALIZED](LOCALIZED.md), $B=(1-p)P+pQ-zA$, $0\le z\le p$, $p\to0$. Write $d=B_{00}=1-\mu p$, $\mu=1-Q_{00}$, $b=B_{01}$, $B_{02}=pt$, $B_{03}=0$. On any genuine code of length $n$, let $F=B^{\otimes n}[C,C]$, $\lambda=\|F\|$, $f$ a nonnegative unit Perron vector. Start at $x$ with probability $f_x^2$ and draw $y,v$ independently with probabilities $F_{xy} f_y/(\lambda f_x)$. Let $N$ be the expected number of mutual gap-three sites between $y,v$.

There are absolute positive constants bounding the supremum of $N$ over such codes above and below by constant multiples of
$$
 np\min\{1,np\}
$$
for all sufficiently large $n$ and sufficiently small $p$, uniformly in $z$. In particular the ratio $N/(np^2)$ can diverge even as $\lambda\to1$. The examples here are low rate. [PADDING](PADDING.md) addresses the precise conditional scope at high rate.

## Upper bound

For small $p$, $0\preceq B\preceq P-zA$ by the decomposition in LOCALIZED. Thus $d^n\le\lambda\le1$. At every positive start the probability of moving is the same, $1-d^n/\lambda\le\min(1,\mu np)$. The mean number of twos in one step is at most $npt\,7/(w-2z)$ by replacing a designated factor by $ptJ$ and using $J\preceq7B/(w-2z)$. A mutual three needs a two on at least one step and a move on the other. Conditional independence gives the claim with a factor of two.

## A parity header and two shifted triples

Take $m$ header positions in $\{0,2\}$ and $l$ tail positions. If the number of header twos is even use the ordered alphabet $(0,2,4)$ at every tail position. If odd use $(5,3,1)$. Allow all choices in the indicated triple. This is a code of length $n=m+l$. Index the tails by their **indices** in the chosen alphabet.

Let $H$ be adjacency on the three-vertex path. In these indices the within-parity one-site tail matrix is $T=dI+ptH$. The across-parity matrix $Y$ is symmetric by reflection. At $p=z=0$ it is
$$
 Y_0=u\begin{pmatrix}0&0&1\\0&1&1\\1&1&0\end{pmatrix}.
$$
Its top eigenvalue is one, simple with a positive unit vector $s$, and its remaining eigenvalues have absolute values bounded by $\rho<1$. Indeed joining the two triples by ordinary cycle edges gives the six-vertex path with largest eigenvalue $2\cos(\pi/7)$, and $Y_0$ is irreducible with a loop. In particular $Y_0^{\otimes l}$ has top vector $s^{\otimes l}$ with uniform spectral gap.

The full matrix is irreducible for $p>0$. Within a header the tail index graph is connected and a single header flip has positive cross entries. Translating header bits by XOR while keeping tail indices fixed preserves the matrix. Therefore the Perron vector is $2^{-m/2}g$ at each header for a nonnegative unit $g$ maximizing
$$
 M=E T^{\otimes l}+O Y^{\otimes l},\qquad
 E=\tfrac12[(d+pt)^m+(d-pt)^m],\qquad
 O=\tfrac12[(d+pt)^m-(d-pt)^m].
$$
Here $O$ denotes the positive odd-parity coefficient. It is at least $mpt\,d^{m-1}$.

For small $mp$ and $l\le m$, $g$ can be made uniformly as close as desired to $s^{\otimes l}$ by making $l/m$ sufficiently small. Indeed $T$ and $Y$ have norms at most one. For $T$ use the code bound, and for $Y$ Cauchy–Schwarz in $B$. Since $\|T-dI\|,\|Y-Y_0\|\le C p$, telescoping tensors gives
$$
 \left\|\frac{M-E d^l I}{O}-Y_0^{\otimes l}\right\|
 \le C' l/m
$$
uniformly for $mp\le1$, by the lower bound on $O$ and $E\le1$. The Rayleigh quotient at $s^{\otimes l}$ then gives $1-\langle g,s^{\otimes l}\rangle^2\le 2C'l/(m(1-\rho))$.

## Count actual two-step paths

Retain only paths from a center with header $h$ in which the first partner flips exactly one header bit and uses only gap-one entries of the cross triple, and the second keeps the header and moves one tail index by one path edge. For the second partner's changed site the summed matrix between partner indices, keeping only physical gap three between them, is
$$
 D=(Y_0 H)\circ\mathbf1_{\{\text{cross gap three}\}}
 =u\begin{pmatrix}0&1&0\\1&0&0\\0&0&1\end{pmatrix}.
$$
The other sites use $Y_0$ between partner indices since the second partner keeps the center's index. Let $Z_j$ be the tensor of $Y_0$ with $D$ instead at site $j$. Then $\|Z_j\|\le u$ and $\langle s^{\otimes l},Z_j s^{\otimes l}\rangle=s^\top D s>0$. Fix a sufficiently small constant $\alpha>0$ and use $l=\lfloor\alpha n\rfloor$, $m=n-l$, ensuring $g^\top Z_jg\ge s^\top D s/2$ for every $j$.

The stationary path weight is $f_y F_{yx} F_{xv}f_v/\lambda^2$. The two powers of $f_x$ cancel, with all starts positive. Summing the retained paths over the uniform header index, the flipped header bit and the changed tail site gives
$$
 N\ge \lambda^{-2} m (pt)^2 d^{2m+l-2}(b/u)^l \sum_{j=1}^l g^\top Z_j g .
$$
For $np\le1$ the powers are bounded below by constants, proving $N\gtrsim n^2p^2$. Also the first-step mean number of ones is at least $l\,mpt\,d^{m-1}(b/u)^l g^\top Y_0^{\otimes l}g\ /\lambda$, of order at least $n^2p$. Thus the mechanism really does create many simultaneous ones.

For $np\ge1$ take independent product blocks of length $\lfloor1/p\rfloor$ and pad any leftover positions with a fixed letter. The norm and Perron vectors tensor and the expected counts add. There are at least a constant times $np$ full blocks, each contributing at least a constant. For $np\to0$, the original example has $\lambda\ge d^n\to1$. This proves the stated bounds.
