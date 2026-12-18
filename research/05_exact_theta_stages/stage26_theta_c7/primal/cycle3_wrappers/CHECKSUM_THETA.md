# Exact Lovász number of a seven-letter checksum layer

Let $H=\{x\in\mathbb Z_7^7:\sum x_i=0\}$, and let $G$ be the physical confusability graph induced on $H$. Its Lovász number is exactly

$$\boxed{\vartheta(G)=\frac{7^6}{1+42a^2+210a^4+140a^6+2a^7}},\qquad a=(2\cos(\pi/7))^{-1}.$$

This value is approximately $3097.994$, giving $\alpha(G)\le3097$. The exact restricted capacity could be smaller. The number also bounds each block factor in a product of prescribed translated checksum layers by multiplicativity. [Application to wrapper constructions](SUM_LAYERS.md)

The trace-one semidefinite program for $\vartheta(\overline G)$ maximizes the sum of all entries of a positive semidefinite matrix supported on the diagonal and the edges of $G$. Average over translations by $H$, coordinate permutations and simultaneous negation, and normalize the diagonal to one. The objective becomes the row sum of a difference kernel, with one scalar $w_t$ on each orbit of nonzero ternary differences of weight $t=2,4,6,7$. The sizes are $N=(42,210,140,2)$. If $R_j(t)$ is the character sum on orbit $t$ for frequency $j$, positivity requires $1+\sum_t R_j(t)w_t\ge0$.

Only four characters are needed for the upper certificate. Set $u=2\cos(2\pi/7)$, which satisfies $u^3+u^2-2u-1=0$, and $d=2u^2+3u-1$. The following positive weights obey $\sum_j\lambda_j R_j(t)=-N_t$ for all four orbits.

| Character frequency | $d\,\lambda_j$ |
| --- | --- |
| $(0,0,0,2,2,3,5)$ | $1047-217u-404u^2$ |
| $(0,0,1,2,2,3,5)$ | $-1376+104u+811u^2$ |
| $(0,0,1,1,2,4,6)$ | $202-221u+63u^2$ |
| $(0,0,0,0,1,3,5)$ | $-411+86u+214u^2$ |

The [integer checker](check_checksum_theta.py) enumerates the 394 nonzero ternary differences, evaluates the four character sums using $2\cos(4\pi/7)=u^2-2$ and $2\cos(6\pi/7)=1-u-u^2$, and verifies all four identities in $\mathbb Z[u]$. It certifies positivity on $1246979/10^6<u<1246980/10^6$. Therefore the maximum row sum is at most $1+\sum_j\lambda_j$.

For attainment, restrict the product kernel with one-coordinate values $1,a,a$ on $0,+1,-1$ to $H$. Its ambient Fourier factors $1+2a\cos(2\pi k/7)$ are nonnegative and vanish at $k=3,4$. Restriction to $H$ averages these Fourier products over the seven simultaneous frequency shifts $j+s(1,\ldots,1)$. Each of the four displayed characters hits a zero factor at every such shift, as is also checked directly. Therefore all four constraints with positive weights are equalities at $w_t=a^t$, attaining the maximum row sum $1+\sum_t N_t a^t$. The vertex-transitive identity $\vartheta(G)\vartheta(\overline G)=|H|$ gives the formula above. [Lovász, *On the Shannon capacity of a graph*](https://doi.org/10.1109/TIT.1979.1055985)

An unrestricted consequence concerns how many different local sums a high-rate code must use. Partition $7m$ coordinates into $m$ seven-site groups, and optionally reflect any coordinates before taking their sums. Every fiber of the resulting checksum vector induces a graph isomorphic to $G^{\boxtimes m}$. With $B=\vartheta(G)$, at most $B^m$ words of any physical code can occupy a single fiber. For a uniform random word in a code $C$, the min-entropy of its checksum vector is therefore at least $\log|C|-m\log B$, in nats. For a family with root rate tending to $\vartheta(C_7)$ this would be at least $(0.3563231-o(1))m$ for **every** such grouping. A single checksum imposed over the entire growing word has a different rate cost. [Global-checksum reduction](SUM_LAYERS.md)
