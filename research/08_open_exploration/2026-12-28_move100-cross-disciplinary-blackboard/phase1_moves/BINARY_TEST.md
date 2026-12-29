# B156 · Adaptive choice of a binary family in the actual spectrum

[Projection maximum](POOL_TAIL.md) · [Empirical activity](ROOT_LAW.md) · [Exact constants](../checks/root_law.py)

B141 used the uniform seven-symbol grid or measures with subexponential density relative to it. A binary grid has exponentially higher density. B144 averaged a signed shift on every **board** and controlled the first moment. Here we use a second moment on **rows** and allow arbitrary linear mixing after seeing the map.

On the simultaneous B141/B147 sequence let $H$ be either global pool with $r$ rows and $\lambda=1+\widehat a$ the actual uncut transform. Choose any base frequency $\xi$ and any matrix $M$ over the field with $r$ rows and rank at least $.732r$. For independent fair signs $\sigma$ indexed by its columns,
$$
 \mathbb E_\sigma|\lambda(\xi+H^\top M\sigma)-1|^2\le e^{-c r}
$$
for some uniform $c>0$. The choices may use the entire signed map. The signs in the test remain fresh.

## Proof

Project $a$ to $v=Hd$, giving mass $b(v)$ supported on the ternary grid with total at most $Z=e^{o(r)}$. B147 makes the mass below $.5038r$ nonzero coordinates exponentially small. Above this threshold B141 gives
$$b(v)\le (1+o(1))u^{.5038r}$$
since before restoring the pool the projected kernel is positive definite and its zero value is at most $1+e^{-\Omega(r)}$.

Keep independent columns spanning the image and condition on the other signs, absorbing them in $\xi$. Write $q$ for the rank. For any fixed $v$, at most
$$3^{r-q}\sum_{j\le\delta r}\binom qj 6^j$$
ternary $w$ have $M^\top(v-w)$ of weight at most $\delta r$ in the retained columns. Indeed each affine fiber projects injectively onto $r-q$ free coordinates. The total $b$ mass there is exponentially small for sufficiently small fixed $\delta>0$, since $3^{.268}(.555)^{.5038}<1$ and $u<.555$. The sum costs $e^{o_\delta(1)r+o(r)}$ by the binomial bound.

Expand the square and take absolute values **after** averaging the signs. The pair $v,w$ costs at most $b(v)b(w)$ times
$$\prod_i|\cos(2\pi[M^\top(v-w)]_i/7)|.$$
Outside the preceding fibers this is bounded by the mass product times $\cos(\pi/7)^{\delta r}$. Summing both regions proves the claim.

## Decision

For a specified full-pool phase with independent row orientations, absorb the orientations into the signs and take diagonal $M$ with entries 3. Flipping a whole row preserves the product kernel. Even a subexponential menu of such tests chosen before the fresh signs has exponentially small failure probability for any fixed error. Conversely a phase selected using all the signs can land on an exception. The estimate also excludes any **entire** binary family of this rank from the fixed-deficit set. It supplies no neighborhood of a single low point. The missing implication is a reason for low points to propagate or a construction that tolerates isolated ones.
