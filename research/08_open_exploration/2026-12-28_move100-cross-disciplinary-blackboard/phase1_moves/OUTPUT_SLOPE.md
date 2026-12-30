# Amplifying a small gain over three

Let p be **any** probability law on heptagon words of length n.
Let C denote closed confusability, $X\sim p$ and $Y=X+U$ with
independent uniform noise on $\{0,1\}^n$. Use natural logs and put
$$
 J=-\sum_{p_x>0}p_x\log(Cp)_x,\quad
 g=J-n\log3,\quad e=\sum_i(H(Y_i)-\log6).
$$
For a separated support $J=H(X)$, but there is no support restriction.
Set $T=\vartheta(C_7)$, $L=\log(7/6)$,
$\beta=\log(T/3)/L=0.65292997\ldots$ and $q=1/(1-\beta)$.

**Theorem.** Always $g\le\beta e$. Write $\Delta=\beta e-g$.
For some $0\le m\le n$ there is a separated code of length m
and size M with
$$
 e-540\Delta\le mL\le e+1200\Delta,\qquad
 \log M\ge m\log T-1900\Delta. \tag{1}
$$
Length zero permits one message. In particular
$$
 \Theta(C_7)=T\quad\Longleftrightarrow\quad
 \sup_{n,p:\ e>0}g/e=\beta .
$$
This allows arbitrarily small gain **per original site**. For
$\eta=\beta-g/e<1/540$ with $e>0$, (1) yields the physical rate
$$
 M^{1/m}\ge T\exp[-1900 L\eta/(1-540\eta)].
$$
A sequence with $\eta\to0$ suffices by repeating extracted codes.
Conversely for uniform maximum codes approaching T we have
$g/n\to\log(T/3)$ and $e\le nL$, proving necessity. We have
not determined the supremum.

## The local inequality

Take a unit handle h, unit rays orthogonal for adjacent symbols
and let $p_j'$ be the squared norm of the projection $w_j$ of h
onto ray j. These points form the Lovász theta body. Write
$c_j=p'_j+p'_{j-1}$ (indices modulo seven). We prove
$$
 \sum_j c_j^q\le6. \tag{2}
$$
Uniform $p'_j=T/7$ and a maximum independent triple both give
equality. The uniform point follows by averaging a theta optimizer,
or by the rays with common handle component $\sqrt{T/7}$ and
planar parts at angles $6\pi j/7$. The exponent cannot be lowered
for this local inequality. The [rational checker](../checks/output_slope.py)
certifies the constants below. It uses $u=1/(2\cos(\pi/7))$, the
unique root of $u^3-2u^2-u+1$ between one half and one.

For any seven nonzero vectors arranged cyclically, half the angles
between each and the negative of the preceding vector sum to at
least $\pi/2$. Alternate signs along the cycle and apply the
spherical triangle inequality between antipodes.

**Small coverage.** Let $t=\min c_j\le1/2$. The unit reflections
$h-2w_j$ give half-angles $\arccos\sqrt{c_j}$ by adjacent
orthogonality. The six angles other than one at t have sum at
least $\arcsin\sqrt t\ge\sqrt t$. Their total loss
$\sum(1-\cos^{2q}a_j)$ is at least $.38t$. Indeed if the loss
is at least .2 this holds. Otherwise every term is below .2.
Use $\cos a\le e^{-a^2/2}$ and $1-e^{-v}\ge ve^{-v}$ to bound
each loss below by $.8q a^2$, then use Cauchy and $q>2.87$.
As $t^q\le.28t$, we obtain
$$
 1-\sum_j c_j^q/6\ge t/60. \tag{3}
$$

**Large coverage.** Let $A=2T/7$, $b=1-A$, $d=1-2b$.
Use vectors $Ah-2w_j$. The cosine of the angle to the negative
predecessor is at least $(2Ac_j-A^2)/(A^2+2bc_j)$ by the
arithmetic-geometric mean on squared norms and positivity of the
numerator. Thus the numbers
$$
 a_j=\arccos\sqrt{c_j/(A^2+2bc_j)}
$$
are at most $\pi/4$ and sum to at least $\pi/2$.
Write $v=\pi/14$ and $G(a)=[A^2/(d+\tan^2 a)]^q$. Then
$c_j^q=G(a_j)$, $\tan^2 v=b$ and $G(v)=A^q=6/7$.
We use the tangent with a quadratic margin
$$
 G(a)\le G(v)+G'(v)(a-v)-.06(a-v)^2,\quad 0\le a\le\pi/4. \tag{4}
$$
Indeed with $x=\tan a$,
$$
 G''(a)=2q A^{2q}(1+x^2)(d+x^2)^{-q-2}
 [-d+(2q+1-3d)x^2+(2q-1)x^4].
$$
The bracket increases and the positive prefactor decreases.
While negative, the second derivative increases. At v the bracket
is below $-.65$ and the prefactor exceeds one. Hence
$G(a)+.06(a-v)^2$ is concave through v and can switch only once
to convexity. Its tangent at v majorizes it also at $\pi/4$,
since $|G'(v)|<1.265$ and
$G(\pi/4)<.12<6/7-1.265(5\pi/28)-.06(5\pi/28)^2$.
This proves (4) throughout. Also $|G'|\le3$ from
$G(0)<1.02$ and $x/(1+x^2)^2\le1/3$.
Summing (4) proves (2) and
$$
 1-\sum_j c_j^q/6\ge .01\sum_j(a_j-v)^2. \tag{5}
$$

## From the local bound to arbitrary input laws

For each output marginal y define
$$
 D(y)=\frac1q\min_c\sum_j y_j\log\frac{y_j}{c_j^q/6}.
$$
The minimum ranges over the above coverage vectors. Ignore zero
probabilities. This quantity is nonnegative by (2).
Write $D_i=D(\mathcal L(Y_i))$. We show
$$
 \sum_i D_i\le\Delta . \tag{6}
$$

For clarity the weighted theta fact used here is that for any
separated code S and nonnegative local weights $b_i$,
$$
 \sum_{x\in S}\prod_i b_i(x_i)\le
 \prod_i\max_{p'}\sum_j b_i(j)p'_j.
$$
Indeed the one-site maximum equals the SDP maximizing
$\sqrt b^\top Z\sqrt b$ on PSD matrices of trace one zero on
adjacent pairs. Factor Z into Gram vectors, optimize their lengths
by Cauchy against the maximizing handle, and conversely take lengths
proportional to $\sqrt{b_j}|\langle h,u_j\rangle|$ with signs
aligned for rays $u_j$. SDP duality gives a Gram matrix with
constant diagonal equal to this maximum, zeros at distinct
nonneighbors, dominating $\sqrt b\sqrt b^\top$. Strict primal
feasibility follows from the scaled identity. Tensor these matrices
and restrict to S to get the bound.

Run independent exponential clocks of rates $p_x$ on the support,
selecting local minima in closed neighborhoods. The selected words
separate and have inclusion probabilities $p_x/(Cp)_x$.
Apply the weighted bound with $b_i(j)=f_i(j)+f_i(j+1)$ for
positive f, average, take logs and apply Jensen over X and the
fair noise. This gives
$$
 J+n\log2\le\sum_i[\log\max_c c\cdot f_i-E\log f_i(Y_i)] .
$$
For each y choose coverage c maximizing $\sum y_j\log c_j$.
The coverage region is compact convex by orthogonal direct sums
of representations. The supporting derivative gives
$\max_{c'} c'\cdot(y/c)=1$, taking zero on absent coordinates.
Use $f_i=y/c$ by positive approximation. The bracket becomes
$H(y)+\sum y_j\log c_j=\log6+\beta(H(y)-\log6)-D(y)$.
This proves (6).

## Extracting the productive coordinates

Use the maximizing coverage c at each marginal y. Write
$w_j=c_j^q/6$, $D=D(y)$ and $d_y=H(y)-\log6$. With
$\ell(z,w)=z\log(z/w)-z+w$ and the usual limiting conventions,
$$
 qD=1-\sum w_j+\sum\ell(y_j,w_j),\qquad d_y\ge-qD
$$
by $c_j\le1$. Call sites with $\min c_j>1/2$ large and let m
be their number.

On a small site let j minimize coverage, $t=c_j$, $z=y_j$.
Then $qD\ge t/60+\ell(z,t^q/6)$. The binary entropy satisfies
$h_2(z)\le540D$. In fact when $t\ge z^{3/4}$ use
$h_2(z)\le z\log(1/z)+z\le3z^{3/4}$. Otherwise the scalar
divergence is at least
$z[(3q/4-1)\log(1/z)+\log6-1]\ge .75 h_2(z)$.
Consequently $d_y\le h_2(z)\le540D$.

On large sites extend y and w to probability vectors by adding a
zero and the missing mass respectively. Pinsker gives
$\sum(y_j-w_j)^2\le2qD$. By (5) and the derivative bound,
$\sum(w_j-1/7)^2\le25qD$. Hence
$$
 L-d_y\le7\sum(y_j-1/7)^2\le14(2+25)qD\le1200D .
$$
The first step uses $\log z\le z-1$. Summing both regimes with
(6) proves the bounds on m.

At every small site partition inputs into four cliques. Take the
pair $\{j-1,j\}$ producing output j, then cover the remaining
five consecutive inputs by two disjoint pairs and one singleton.
The first class has probability $2z$. The class label costs at most
$\log3+h_2(2z)\le\log3+1080D$, by subadditivity applied to two
disjoint events of probability z. Let W denote all these labels.

In each fixed label string the selected clock minima project
injectively to a separated code on the m large sites. Let M be
the largest possible count so obtained. For a label string w,
$\sum_{x:W(x)=w} p_x/(Cp)_x\le M$. Condition on each w of
positive probability and apply log Jensen to $1/(Cp)_x$. Averaging
gives $J\le H(W)+\log M$. Thus
$$
 \log M\ge m\log3+g-1080\Delta
 \ge m\log T-(1+1080+1200\beta)\Delta .
$$
This proves (1). No common position assumption, iid input model
or discarded subexponential factor enters the extraction.

## A product bound for the actual outputs

For every separated S and nonnegative one-site functions,
$$
 \sum_{y\in S+\{0,1\}^n}\prod_i f_i(y_i)
 \le 6^{n/q}\prod_i\|f_i\|_{1/\beta}.
$$
Use disjointness of output boxes, the weighted theta bound and (2)
with Hölder. Uniform products of independent triples attain it
with f indicating the six covered letters. If Q is a mixture of
N arbitrary product laws and U uniform on the displayed output set,
$$
 \sum_y\min(U(y),Q(y))\le(N3^n/|S|)^{1/q}.
$$
Indeed use $U^{1/q}Q^\beta$, subadditivity of the power $\beta$
and the product bound for the component densities raised to $\beta$.
The sum of mixture weights raised to $\beta$ is at most $N^{1/q}$.
Thus subexponential overlap at Lovász rate forces at least
$(T/3)^{n-o(n)}$ components. The entropy extraction used fair
noise. It is not asserted for arbitrary reweightings of outputs.

[Review, comparison and verification](../G271.md).
