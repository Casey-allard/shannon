# An exponential gap for pure contacts on every heptagon code

The [direct Fourier comparison](PURE.md) in B67 loses all slack at $0,\pm3$. We break its assumption that a single positive semidefinite comparison must pay the full cost. We first integrate a seven-point inequality along a positive flow, then spend part of the resulting slack to reach the desired kernel. This avoids tensoring a copositive inequality and allows mixed pairs throughout.

Write $A=A_1$, $B=A_2$ for the distance one and two adjacency matrices on the heptagon, $q=\cos(\pi/7)$ and $u=1/(2q)$. Let $C$ be **any** independent set in the strong power, $f$ real and supported on $C$. Put $L_s=(1+s)I/2+sB/4$ and $c_s=1/2+qs$. Then
$$
 \langle f,L_s^{\otimes n} f\rangle
 \le c_s^n e^{-\gamma n}\|f\|_2^2,\qquad
 \gamma=\begin{cases}
 1/1000 & u\le s\le 111/200,\\
 7/8000 & 111/200<s\le 1 .
 \end{cases}
$$
In particular the unnormalized bound at $s=111/200$ is at most $e^{-0.000945n}$. The estimate is uniform in the rate and the dimension. Entrywise nonnegativity lets us replace $f$ by $|f|$ throughout. Assume $\|f\|_2=1$.

## A single-coordinate inequality that survives smoothing

For any nonnegative seven-vector $h$,
$$
 h^\top(B-\sqrt2 A)h\le\sqrt2\|h\|_2^2.
$$
Indeed in the quadratic form of $\sqrt2(I+A)-B$, the two-by-two block on adjacent vertices is constant. At fixed sum of their masses the form is affine in the split. Move all mass to one endpoint without increasing the form. Repeating on occupied edges strictly reduces support until it is independent. There are then at most three occupied vertices. The induced distance-two graph is a subgraph of a three-vertex path since $B$ itself is a seven-cycle. Its spectral radius is at most $\sqrt2$, proving the claim.

Lift $A,B$ to sums $\mathcal A,\mathcal B$ of one-coordinate operators on the full power. Summing the inequality over all coordinate lines gives the same inequality with right side $\sqrt2 n\|h\|_2^2$. For $t,b\ge0$ put $a=b+\sqrt2 t$ and
$$
 G(r)=\langle f,\exp(r\mathcal B+(a-\sqrt2 r)\mathcal A)f\rangle,\qquad 0\le r\le t .
$$
The generators commute by translation invariance. Applying half the exponential to $f$ gives a nonnegative vector $h_r$ with squared norm $G(r)$. Thus
$$
 G'(r)=h_r^\top(\mathcal B-\sqrt2\mathcal A)h_r\le\sqrt2 nG(r).
$$
We only use independence at the initial endpoint. With $R(z)=e^z-1-z$, the spectral theorem and $\|A\|\le2$ give
$$
 0\preceq e^{aA}\preceq (1+R(2a))I+aA
$$
by bounding the Taylor tail in absolute value. Tensoring and restricting the right side to $C$ gives a scalar diagonal. Hence $G(0)\le e^{nR(2a)}$.

## Transfer to the mask kernel

Set $d=4q-2$, $e=2(1-q)$, $M(t)=(1-dt)I+tB$ and $P(t)=I+etA$. At frequency $j$ with $v=\cos(2\pi j/7)$ the eigenvalue of $D=dI+eA-B$ is $4(1-v)(v+q)\ge0$. Thus $P(t)-M(t)=tD\succeq0$. Also $L_s/c_s=M(t_s)$ where $t_s=s/(4c_s)$.

Fix $t=1/50$, $b=3/1000$, $V=2/5$. For $0\le x\le V$, $M(t)+xA$ is positive definite by $1-(d+2)t-2V>0$. Write
$$
 H(x)=\langle f,(M(t)+xA)^{\otimes n} f\rangle.
$$
At $x=b$ use $I+X\preceq\exp X$ for $X=t(B-dI)+bA$ and integrate the differential inequality. This gives
$$
 H(b)\le e^{-dtn}G(t)
 \le \exp\!\left(-n[(d-\sqrt2)t-R(2a)]\right)
 \le e^{-7n/4000}.
$$
Indeed $0.9009<q<0.901$ by the increasing cubic $8q^3-4q^2-4q+1$ on $[\sqrt3/2,1]$, and $\sqrt2<1.4143$. Thus $2a<0.062572$ and $R(z)\le z^2/(2(1-z/3))$ for $0\le z<3$ by the ratio of successive terms.

At $x=V$ compare to $P(t)+VA$ in PSD order and tensor. The restriction of the majorant is identity, giving $H(V)\le1$. Since $H$ has nonnegative coefficients, Hölder gives
$$
 H(b^\lambda V^{1-\lambda})\le H(b)^\lambda H(V)^{1-\lambda}.
$$
Finally $t<t_s<0.18$, so $M(t_s)$ is positive definite by $1-(d+2)t_s>0$. The difference $M(t)+e(t_s-t)A-M(t_s)=(t_s-t)D$ is PSD. Tensor comparison and monotonicity of $H$ finish the proof. For $s\le111/200$ use $\lambda=4/7$ since $c_s\ge1$ and $e(t_s-t)<0.024<b^{4/7}V^{3/7}$. On the full interval use $\lambda=1/2$ since $e(t_s-t)<0.032<\sqrt{bV}$. At $111/200$ use $\log c_s\le c_s-1\le0.000055$.

## Scope

The equality case for the seven-point inequality includes path Perron weights. We gain because $\sqrt2<4q-2$. The argument controls pure contacts only. A positive gap here is consistent with theta equality for a different cycle, where mixed contacts can supply the balance. No claim about a general graph invariant or an upper bound for capacity follows from this theorem alone.
