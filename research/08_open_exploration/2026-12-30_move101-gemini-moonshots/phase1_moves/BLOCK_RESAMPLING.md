# Dependence hidden by complementary projections

The [adaptive inequality](ADAPTIVE_GAIN.md) compares a query with
a fixed Gram bound. Here the channel is the soft optimizer for
the **actual marginal**. Its Gram may violate that bound. Its
diagonal scaling instead pays for both marginal gains and the
dependence of all outputs. This replaces the single-edge tests in
[Degree](../../2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/DEGREE.md)
with a simultaneous condition. All entropies use nats.

## Any partition, with no cost per part

Use $P=I+uA$, $u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$,
$c=-\log u$, $K_b=(TP)^{\otimes b}$ and the soft gain G of
[Adaptive gain](ADAPTIVE_GAIN.md). For an arbitrary word law p
and a partition into disjoint blocks let $p_i$ be the respective
marginals. Scale $K_{|i|}$ to
$L_i=\mathrm{diag}(d_i) K_{|i|}\mathrm{diag}(d_i)$
on the positive marginal support so $L_i p_i=1$. Then
$B_i=L_i\mathrm{diag}(p_i)$ is the transition of the soft optimal
coupling. Apply the transitions independently given $X\sim p$
to produce W. For every n and every partition,
$$
 \boxed{\sum_i G(p_i)+D(\mathcal L(W)\Vert\bigotimes_i p_i)
 \le G(p).} \tag{1}
$$
In particular for p uniform on a separated code of size M this
is at most $\Delta=n\log T-\log M$, even for n singleton blocks.

Indeed $L_i$ conjugated on both sides by the square root of the
marginal diagonal has spectrum in $[0,1]$ by PSD and similarity
to $B_i$. Squaring gives
$B_i\mathrm{diag}(1/p_i)B_i^\top\preceq L_i$.
Use $B=\bigotimes_i B_i$, $d=\bigotimes_i d_i$, $\pi=\bigotimes_i p_i$.
For trial probability a positive on the support of p put
$q=pB$, $v=(a/d)B$ in row convention, with division entrywise.
It suffices to use a supported on p by the scaling proof of the
dual. Tensoring gives
$$
 a^\top K_n a\ge\sum_w v_w^2/\pi_w,\qquad
 \log(a^\top K_n a)\ge D(q\Vert\pi)-2D(q\Vert v).
$$
Here $D(q\Vert v)=\sum q\log(q/v)$ even for unnormalized v.
By log-sum the last divergence is at most
$D(p\Vert a)+\mathbb E_p\log d$.
Use $G(p_i)=-2\mathbb E_{p_i}\log d_i$ and take the infimum of
$2D(p\Vert a)+\log(a^\top K_n a)$ to get (1).

In the adaptive version query just one block i, carrying unread
sites through identically in the log-sum inequality. More explicitly
let v now retain those sites, and $v_w$ be its total at answer w.
The energy lower bound becomes
$\sum_w v_w^2 Z_{v(\cdot|w)}/p_i(w)$ with Z the unread kernel
energy. Jensen and the divergence chain rule give
$$
 G(p)\ge G(p_i)+\mathbb E_w G(p_{\rm unread|w}).
$$
This permits using new marginal optimizers after every answer.
For separated p, (1) also implies
$H(X|W)\le c\,\mathbb E d_H(X,W)$ by expanding the mutual
information from the independent channels and $G(p)=n\log T-H(p)$.
The example in Adaptive gain still makes the right side of
(1) sublinear. This part alone cannot detect its hard conflicts.

## Two complementary queries

For a separated C use uniform p. Assign each site independently
with probability one half to Y, otherwise Z. Write J for the
sites assigned to Y. Given X and J, run the two block updates.
Extend each answer to a full codeword Y or Z independently by
conditioning p on that answer. Thus all three words have law p
even given J. For every fixed J, by (1),
$$
 I(Y;Z\mid J=j)\le\Delta.
$$
In particular $I(Y;Z)+I(J;Y,Z)\le\Delta$.
But revealing X has a different effect. For every sequence
with $\Delta=o(n)$,
$$
 \boxed{I(Y;Z\mid X)\ge (0.01313-o(1))n.} \tag{2}
$$
This also applies if the two updates given X,J are coupled
differently while preserving both conditional laws, though then
the unconditional upper estimate need not hold.

### A posterior bound for a single branch

On C compress the tensor $A_J$ using P on J and the constant
matrix with entries $1/T$ elsewhere. The compression is a PSD
contraction since the tensor lies between zero and $P^{\otimes n}$
in PSD order and $P^{\otimes n}[C,C]=I$.
The conditional joint law of X,Y given J has entries
$p_x p_y L_J(x_J,y_J)$. Relative to the unnormalized matrix
$A_J/M$ its divergence is $\Delta-G(p_J)\le\Delta$, since
$A_J/M=e^{-\Delta}K_{|J|}(x_J,y_J)/M^2$. In this paragraph
$p_J$ denotes the projection of p.

Let H average the matrices $A_J$ over fair masks. By log-sum the
averaged X,Y law has divergence at most $\Delta$ from H/M.
The same holds for X,Z. Given X,Z redraw a fresh mask K from
the reference mixture H/M using the convention that a 1 assigns
the site to Y (the constant factor for Z). Given X,Z the bits
are independent and have probabilities
$$
 \Pr(K_i=1\mid X,Z)=\frac1{1+T P(X_i,Z_i)}.
$$
Thus a separating difference (distance 2 or 3) forces a one.
Otherwise the probability is at most
$a=1/(1+Tu)<1/2$.

Write U for fair iid bits. The new law satisfies
$$
 D(\mathcal L(X,K)\Vert p\times U)\le 2\Delta.
$$
Indeed its divergence relative to the reference projected to X,K
is at most $\Delta$ by adjoining the same conditional law and
projecting. That reference has density
$r(x,k)=(A_{k^c}\mathbf1)_x$ relative to $p\times U$, with
second moment at most one by contraction. If the displayed
divergence is D, then $D\le\Delta+\mathbb E\log r\le
\Delta+D/2$ by Jensen. Consequently the average bit probability
differs from one half by at most $\sqrt{\Delta/n}$ by tensorization
and Pinsker. Applying this also with Y,Z exchanged gives for
the expected separating fraction s of X,Y
$$
 s\ge (1/2-a-\sqrt{\Delta/n})/(1-a).
$$

### Disjoint separations carry information

The masks used for the original X,Y and X,Z transitions are
complementary, so the two separation sets are disjoint. On
the X,Y separating sites the freshly redrawn K must therefore
have conditional probability of a one at most a even given X,Y.
Since K uses only X,Z and fresh randomness,
$$
 I(Y;Z\mid X)+2\Delta\ge
 D(\mathcal L(X,Y,K)\Vert\mathcal L(X,Y)\times U).
$$
Choose a uniform random site independent of all variables. Let
m be the probability of a one there and v its conditional
probability on an X,Y separation. Splitting the conditional bit
entropies by the separation event and using concavity bounds
the last divergence below by
$$
 n[\log2-s h_2(v)-(1-s)h_2((m-sv)/(1-s))].
$$
When $m>a$, this bracket is minimized at the largest possible
$v\le a$ and the smallest allowed s. Indeed increasing v toward
m decreases the divergence by concavity, and shrinking the
separation class while retaining its mean simply merges some
of that class into the complement, also decreasing divergence.
For fixed s and $v=a$ the bracket increases with m above a.
Put $m_0=1/2-\sqrt{\Delta/n}$ and $s_0=(m_0-a)/(1-a)$.
For $m_0>a$ the bracket is thus at least its value at
$(m_0,s_0,a)$. In the zero deficit limit the value is
$0.0131309966\ldots$. This proves (2).

### Implication and control

This is a necessary dependence, not a contradiction. The common
mask can itself supply linear conditional information. The
pentagon diagonal code with its own parameters has zero deficit
and the same proof gives a positive bound. Using (2) for a
strict converse would require a heptagon-specific upper estimate.
In particular it suffices to couple the two averaged stationary
branches given X with disjoint separations at cost below 0.01313
nats per site uniformly near theta. The lower proof uses only
the two averaged edge laws and disjointness. Any such improvement
must overcome their posterior mask constraints.

[Constant and pentagon checks](../checks/block_resampling.py)

## Uniform exclusion without a deficit hypothesis

For every nonempty separated C put
$$
 L_x=\sum_{y,z\in C:\ R(x,y)\cap R(x,z)=\varnothing}
 H_{xy}H_{xz},\qquad R(x,y)=\{i:\operatorname{dist}(x_i,y_i)\ge2\}.
$$
With H the raw fair average used above,
$$
 \boxed{\frac1M\sum_{x\in C}\sqrt{L_x}\le e^{-.003n}.}
$$
In particular even biasing the center towards large values is
accounted for. To see this let X have probability proportional
to $\sqrt{L_x}$ and choose Y,Z jointly given X by the normalized
summands. Put $D_1=D(\mathcal L(X,Z)\Vert H/M)$, the same for
X,Y. Direct substitution gives
$$
 -2\log\left(M^{-1}\sum_x\sqrt{L_x}\right)
 = I(Y;Z\mid X)+2D_1 .
$$
The posterior proof above applies with $D_1$ in place of
$\Delta$ since uniformity of X was needed only in obtaining
the original divergence bound. In particular the right hand
side dominates the divergence on X,Y,K. If the expected
separating fraction s is at least .14, the conditional bits
there alone cost at least $2(.14)(.5-a)^2 n>.006n$ by Pinsker.
Otherwise symmetry gives the same s for X,Z and hence
$m\le a+(1-a).14<.443$. The mean bit alone then costs
at least $2(.5-.443)^2 n>.006n$. This proves the claim.

The raw weights are not stochastic. For uniform X, disjointness
of two independent averaged updates need not be likely, even
when the code reaches theta. A lower bound on this raw quantity
for near-theta heptagon codes above the displayed ceiling would
be sufficient for strictness. The existence of a coupling with
a shared complementary mask does not give that lower bound.
