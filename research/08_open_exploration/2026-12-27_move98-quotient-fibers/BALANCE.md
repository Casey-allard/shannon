# A biased optimizer must distinguish residual shifts

The [product construction](PRODUCT.md) settles the PSD diagonal question. Here is a necessary condition on the actual **entries**. It explains a problem with trying to make the construction nonnegative by treating all nonzero shifts alike. The condition does not assert that real codes have this symmetry.

## Local obstruction

Let $X$ be a physical cube optimum averaged by conjugation along $H$. Let $h_0=(1,2,3)$, and call the entries
$$
X_{x,x+d+s h_0},\quad d\in\{-1,0,1\}^3,\quad s\in\mathbb F_7^\times
$$
balanced if for each fixed $x,d$ they are independent of $s$. Include $d=0$. **If balanced, the quotient diagonal is uniform.** Under a single common parity, apply this result to any one-letter [compression](SECTORS.md#projection-theorem) after translation averaging. Consequently every letter with biased quotient marginal must have some unbalanced entries after compression.

**Proof.** Take a nontrivial possible quotient frequency $(a,b)\in B$ and let $h=(-2a-3b,a,b)$. At displacement $d+s h_0$ take the Fourier coefficient in $x$ at $h$. Using Fourier matrix entries $(k,k-h)$, the displacement characters have exponent $(h-k)\cdot(d+s h_0)$. Rename $h-k$ as $l$. The [slack kernel](FACE.md) for the physical cube is
$$
Z=\{0\}\cup\{l:\text{some component is }3\text{ or }-3\}.
$$
Both $l$ and $l-h$ must be in $Z$. Thus the coefficient is $\sum_t\omega^{st}v_t(d)$ with
$$
v_t\in V_t=\operatorname{span}\{(\omega^{l\cdot d})_d:l,l-h\in Z,\ l\cdot h_0=t\}.
$$
At $s=0$ it equals $m\mathbf 1_{d=0}$ by edge zeros, with $m$ the diagonal Fourier coefficient using the same normalization. Balance and Fourier inversion imply that all $v_t$ for $t\ne0$ coincide. Hence if $m\ne0$ then
$$
\mathbf 1_{d=0}\in V_0+\bigcap_{t\ne0}V_t.
$$

The [exact verifier](checks/balance.py) disproves this inclusion for each representative. For the following subsets $T$ it solves $M_0 u+M_t w_t=\mathbf 1_{d=0}$ simultaneously for all $t\in T$, with $M_t$ the character columns spanning $V_t$. Even allowing the intersection over just $T$ gives a contradiction.

| $(a,b)$ | $T$ | augmented rank | pivot in right side |
|---|---|---:|---|
| $(0,0)$ control | $1,2,3$ | 79 | no |
| $(0,1)$ | $1,4$ | 52 | yes |
| $(0,3)$ | $1,2$ | 52 | yes |
| $(1,3)$ | $1,2,3$ | 72 | yes |
| $(1,5)$ | $1,2,3$ | 73 | yes |
| $(2,2)$ | $1,2,3$ | 72 | yes |
| $(3,4)$ | $1,2,3$ | 72 | yes |

Elimination uses exact arithmetic in $\mathbb Q(\omega)$ and normalizes pivots by multiplying their other Galois conjugates. The signed coordinate permutation from [the orbit calculation](SECTORS.md#six-one-mode-tests-and-a-finite-length-trap) permutes the nonzero shifts. This covers every possible nonconstant quotient mode. No closeness to a finite-size numerical solution is used.

In particular the simple choice of all nonzero sectors contributing the same phase-corrected edge data in the local correction fails. The proof needs equality of those data. Nonnegativity by itself does not imply equality.

## What actual support matrices give

For a support $S$ satisfying the [common parity criterion](FIBERS.md#exact-constraint), let $F$ denote the normalized quotient dual in [the ordinary proof](FACE.md). Set
$$
W_s(x,y)=F^{\otimes n}(x,y)\mathbf 1_{\sum_i\nu(y_i-x_i)=s},\qquad x,y\in S.
$$
Then $W_0=I$, $W_s^T=W_{-s}$ and every $W_s$ is nonnegative with operator norm at most one.

Indeed on all physical words the PSD matrix $(I+uA_{C_7})^{\otimes3n}$ has nonzero entries only on confusable pairs. Compress to normalized indicators of the fibers at fixed total parameter $a$ over each $x\in S$. Between $(x,a)$ and $(y,b)$ the unique shift gives a perfect matching of weight $F^{\otimes n}(x,y)$ exactly when $b-a=\sum_i\nu(y_i-x_i)$ and the quotient pair is confusable. Thus the compressed PSD matrix has blocks $W_{b-a}$. Its two-by-two principal blocks with identity diagonal give the norm bound. Equivalently each Fourier sum $\sum_s\omega^{st} W_s$ is PSD by the block decomposition. In particular $\|\sum_s W_s\|\le7$.

This proof uses the sum check. For any nonzero coefficient vector $\lambda$, use $\sum_i\lambda_i\nu(y_i-x_i)$ in the indicator and partition the parameters by $\lambda\cdot a$ instead. Each fiber still has size $7^{n-1}$.

There is no general identity among the six $W_s$. For $n=1$ the pair $0,(1,2)$ has one shift $-1$ and its reverse $1$. It is an admissible support. For independent supports all six matrices vanish. These controls also separate a support condition from an optimality statement. A rate-level argument must account for $|S|/\vartheta(Q)^n$ tending to zero subexponentially. The local balance proof cannot be applied directly to such a code matrix.
