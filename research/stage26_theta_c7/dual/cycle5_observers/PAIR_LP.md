# A two-word relaxation fills the rational target in every dimension up to a fixed factor

At $a=9/16$ an unrestricted upper improvement would follow from an exponential shortfall in integer packing relative to $(56/17)^n$. The usual positive two-word correlation array, even with the observer inequality enforced at **every** displacement, cannot prove that shortfall. Its optimum is at least

$$1+\frac{238}{243}\big[(56/17)^n-1\big]$$

in **every** dimension. These arrays are witnesses for the relaxation. Constructing physical codes of this rate remains open.

## The relaxation

Let $k(0)=1$, $k(\pm1)=a$, $k(\pm2)=k(\pm3)=0$, $K_n=k^{\otimes n}$, $\rho=1+2a$, $B=7/\rho$ and $T=\vartheta(C_7)$. For a nonempty physical code $C$ satisfying the observer inequalities define

$$p_C(d)=\frac{|C\cap(C-d)|}{|C|}.$$

Then $p_C(0)=1$, $p_C\ge0$, $\widehat p_C\ge0$, and $p_C(d)=0$ for every nonzero ternary displacement. We use unnormalized Fourier transform and unnormalized group convolution. Also $(K_n*p_C)(y)\le1$ for every $y$: it is the average of the true physical readings at $x+y$ over $x\in C$. The mass $\sum p_C$ equals $|C|$. Let $U_n(a)$ maximize this mass over all arrays with the stated constraints.

Summing the load inequalities gives $U_n(a)\le B^n$. Fourier positivity makes the translation-invariant matrix with entries $7^{-n}p(v-u)$ positive semidefinite. It has unit trace, vanishes on graph edges and has objective $\sum p$. Hence $U_n(a)\le T^n$. Nonnegativity of $K_n$ gives $(K_n*K_n*p)(d)\le\rho^n$ at every offset. For physical $p_C$, the left side at zero is $|C|^{-1}\sum_y L_C(y)^2$.

## A positive array whose first nonzero block is distinguished

For all $0<a<1$ there is a constant $e_a>0$ independent of $n$ such that

$$1+e_a[\min(T,B)^n-1]\ \le\ U_n(a)\ \le\ \min(T,B)^n.$$

To see this, set $c=\cos(\pi/7)$ and $f(x)=[c+\cos(6\pi x/7)]/(1+c)$. This function is nonnegative and positive definite, with $f(0)=1$, $f(\pm1)=0$ and $\sum f=T$. Mix $f$ with the point mass at zero, denoted by $\delta$, to give a one-letter array $p$ of mass $M=\min(T,B)$ and the same normalizations. In particular $p-\delta\ge0$ and $q=M\rho/7\le1$.

Starting with $P_0(0)=1$ on the trivial group, put

$$P_t(x_1,x')=\delta(x_1)P_{t-1}(x')+[p(x_1)-\delta(x_1)](M/7)^{t-1}.$$

The second term is constant across the remaining $t-1$ coordinates. These arrays are nonnegative and even, equal one at zero, vanish on every nonzero ternary displacement, and have mass $M^t$. If the tail frequency is nonzero, their unnormalized Fourier coefficient is $\widehat P_{t-1}$ at that tail. If the tail frequency is zero, it is $M^{t-1}\widehat p$ at the first frequency. This proves positivity in every dimension.

Set $r=k*(p-\delta)$, so $r\ge0$ and $r(0)=0$. Take $D=\max(1,\max_{y\ne0} r(y)/(1-k(y)))$. Let $H_t=K_t*P_t$. Direct convolution gives

$$H_t(y_1,y')=k(y_1)H_{t-1}(y')+r(y_1)q^{t-1}.$$

Since $r\le D(1-k)$ and $q\le1$, induction gives $H_t(y)\le K_t(y)+D[1-K_t(y)]$. Therefore the array $p_t'=(1-D^{-1})\delta_0+D^{-1}P_t$ satisfies all translated load inequalities, and its mass proves the lower estimate. Averaging coordinate permutations is possible if symmetry is desired. For $a\le1/(2c)$ one even has $U_n(a)=T^n$ in each dimension: $k*f\le1$ by comparison with the Lovász weight, at which $k*f=1$, and the tensor powers of $f$ suffice.

## The rational certificate at 9/16

The one-letter array

$$p(0)=1,\quad p(\pm1)=0,\quad p(\pm2)=27/34,\quad p(\pm3)=6/17$$

already has mass $M=56/17$. Its Fourier coefficients at the three conjugate pairs of nonzero frequencies are positive. For $u=27/34,v=6/17$, they are $1-2u\cos(3\pi/7)-2vc$, $1-2uc+2v\cos(2\pi/7)$ and $1+2u\cos(2\pi/7)-2v\cos(3\pi/7)$. Use $9/10<c<901/1000$, $\cos(3\pi/7)=4c^3-3c<9/40$, and $\cos(2\pi/7)=2c^2-1>31/50$. The nonzero-distance values of $r$ are $243/544,135/136,543/544$ in order. Hence $D=243/238$ and $q=1$, proving the explicit factor $238/243$. [Exact rational replay](check_pair_lp.py)

Even so, the upper endpoint $B^n$ cannot be attained exactly by this LP at $a=9/16$. Exact equality would force $K_n*p=1$ at every offset. All eigenvalues of $k$ are nonzero at this weight. Thus $p$ would have to be the constant $\rho^{-n}$, contrary to $p(0)=1$. Finite nonattainment and absence of an exponential gap hold simultaneously. The independent upper and archive desks checked the construction and the rational inequalities.

There are other genuine two-observer inequalities. For a quiet code of size $m$, the average of the product of the two nonnegative slacks at $y$ and $y+d$, summed over $y$ and divided by $m$, gives

$$7^n/m-2\rho^n+(K_n*K_n*p_C)(d)\ge0.$$

The displayed relaxation can violate this condition. At $n=1$ take $p(0)=1$, $p(\pm2)=1/2$, zero elsewhere. This is the normalized pair array of the physical pair $\{0,2\}$. It passes the translated pair-load rows at $a=9/16$, but the slack expression at $d=3$ is $7/2-2(17/8)+369/512=-15/512$. Even the explicit $238/243$ array at $n=1$ violates this slack inequality at $d=3$, giving $-107407/5453568$. The new inequalities still allow the fractional exponential rate. For instance, use the prefix array above with dilution $e=1/4$. Its mass $m=1+(B^n-1)/4$ is at most $B^n/2$ since $B^n\ge3$. Consequently $7^n/m\ge2\rho^n$, and the convolution term is nonnegative.

## Which additional tests does the construction survive?

The same construction handles the [directional templates](DIRECTIONAL.md) with neighbor weights at most $A<1$ and maximal row sum $\rho$. Here it even handles **all causal template rules**, without a bound on their number, as constraints on the pair array. Enforce the test by summing $P_t(d)$ times the chosen observer's product of weights, with each template allowed to see preceding letters of $d$. For any source code satisfying all such physical tests, the inequality for $p_C$ follows by averaging the corresponding translated physical tests. Take the same $M=\min(T,7/\rho)$ and $P_t$ as above.

In the contribution from a first nonzero letter at position $j$, the previous displacement history is all zero. Write $b_i$ for the weight of the zero input at the $i$th position along this zero history. The uniform tail of $P_t$ has test sum at most $(M\rho/7)^{t-j}\le1$ by summing its last letter backwards. At position $j$ the sum of $p-\delta$ weighted by that template is at most $M-1$. If the observer at this position is zero it vanishes, because the one-letter array is zero on $\pm1$. Otherwise $b_j\le A$. With $D=\max(1,(M-1)/(1-A))$, the contribution is thus bounded above by $(\prod_{i<j} b_i) D(1-b_j)$. Summing first-nonzero positions telescopes to $D(1-\prod b_i)$. Including the all-zero input and diluting with the point mass at zero by the same $1/D$ yields a feasible pair array for every one of these tests at once.

Thus a pair law can pass all the indicated tests at the fractional rate of the rational example. A strict exponential upper bound will need additional information about which arrays are realized by actual codewords. A global support inequality excludes an ordered array. Averaging coordinate orders makes the same family of cuts pass, and its support graph contains cliques at rates approaching the full unrestricted capacity. [Ordered and averaged support inequalities](PREFIX_SUPPORT.md) The next proposed test enforces compatibility of the *same three words* at several translated observations and conditions their counts on the size of a common code. The prefix arrays above supply a control to determine whether a proposed three-word test adds genuinely new constraints. [Local conditioning and first-order moment positivity](LOCAL_LIFTS.md) · [Physical rational question](../cycle5_collective/README.md) · [Three-use integer result](RATIONAL_TEST.md)
