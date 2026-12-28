# A stronger bound on the number of codes near theta

The [entropy profile](PROFILE.md) allows us to use the size of the *same set* twice. B52 concerns bounded-block second moments for mask extraction. We do not infer a code from a relaxed pair law. We bound how many independent sets can exist by interpolating probabilities on actual sets, then charging their small density under a second kernel. This improves the [short-distance counting estimate](SPLITTING.md#counting-at-a-prescribed-deficit) strictly throughout its sparse interior range.

## Statement

Let $T=\vartheta(C_7)$, $u=1/(2\cos(\pi/7))$ and $P=\log\Theta(C_7)$. For $0<a<P$ use $U(a)$ from the profile. At $a=P$ interpret $U(a)$ by the left limit. For any real $p\ge1$ put
$$
s=u^p,\quad C=\tfrac75\log6,\qquad
\gamma=\frac{2s(1-\cos(2\pi/7))}{(1+2s)C}.
$$
Then
$$
\boxed{\displaystyle U(a)-a\le
\frac{p(\log T-a)+\log(1+2s)-\gamma(\log7-a)}{1-\gamma}.}
$$
This controls the normalized log count even along arbitrary feasible size sequences converging to the endpoint. It does not require that theta is sharp.

## The seven-point inequality

On the uniform seven-point space write $\operatorname{Ent}(f^2)=\mathbb E[f^2\log f^2]-(\mathbb E f^2)\log(\mathbb E f^2)$. We give the elementary proof of $\operatorname{Ent}(f^2)\le C\operatorname{Var}(f)$ used below.

It suffices to treat $f\ge0$ because absolute values can only decrease variance. Maximize the difference subject to $\mathbb E f^2=1$. A zero component cannot occur at a maximum. Raising it to $\epsilon$ increases $C(\mathbb E f)^2$ to first order, while normalization costs $O(\epsilon^2)$ and the entropy change is $O(\epsilon^2|\log\epsilon|)$. At an interior maximum every component solves $x\log x^2+\lambda x+C\mathbb E f=0$ for a common $\lambda$. Strict convexity gives at most two distinct values.

Constants pose no problem. For two values let $w<v=1-w$ be their masses and rescale to values $t,1$ respectively. Then $D=\log(v/w)/(v-w)\le C$ since $2\operatorname{atanh}(z)/z$ increases on $(0,1)$ and $z=v-w\le5/7$. Set
$$
F(t)=Dwv(t-1)^2-wt^2\log t^2+(wt^2+v)\log(wt^2+v).
$$
At $1$ and $v/w$ both $F$ and $F'$ vanish, and $F''(1)=2wv(D-2)>0$. Moreover
$$
F'''(t)=\frac{4wv(wt^2-v)}{t(wt^2+v)^2}.
$$
It has only one simple zero for $t>0$. Rolle's theorem counting multiplicities excludes any further roots of $F$ or multiplicity above two at either root. Thus $F\ge0$ by the sign near one and continuity at zero. This proves the estimate. The constant is attained at masses $1/7,6/7$ and $t=6$.

## Tensorization and interpolation

Write $W=(I+sA)/(1+2s)$ for the symmetric stochastic operator on the cycle, with $A$ its adjacency. It is PSD for $s\le u$ and its gap is $g=C\gamma$ by the cycle spectrum. For $r=2/(1+\gamma)$, Jensen with probability density $f^2/\mathbb E f^2$ gives
$$
\|f\|_r^2\ge \|f\|_2^2\exp\!\left(-\gamma\,\operatorname{Ent}(f^2)/\|f\|_2^2\right)
\ge \|f\|_2^2-g\operatorname{Var}(f)\ge\langle f,W f\rangle .
$$
Norms and inner products use uniform probability. The bound tensorizes directly. For slices at two first letters use PSD Cauchy–Schwarz on the remaining coordinates, then induction to bound the cross term by the two slice $r$-norms multiplied together. The first-coordinate weights are nonnegative. Apply the one-coordinate bound to the function of slice norms.

For a uniform set $S$ of length $n$ write $E_s$ for its average ordered entry of $(I+sA)^{\otimes n}$, including the diagonal. Apply the preceding inequality to its indicator:
$$
E_s\le \frac{(1+2s)^n}{|S|}\left(\frac{|S|}{7^n}\right)^\gamma.
$$
On confusable pairs the endpoint entries raised to $p$ give exactly the $s$-entries. Hölder therefore yields
$$
T^{-n}\le E_u\le E_1^{1-1/p} E_s^{1/p}.
$$
The first inequality is the constant mode of the PSD endpoint. For any $a<P$ take the type classes in the profile proof with $\log|S|/n$ approaching $U(a)$ and $-\log E_1/n$ at least $a-o(1)$. Substitution and rearrangement give the claim. Pass to the left limit for $a=P$.

## Strict improvement and limits

Use $b=-\log u$, $z=\log T-a$, $f(x)=h(x)+x\log(2u)$, $v_*=2u/(1+2u)$. For $0<z<b v_*$ choose $p=b^{-1}\log(2(1-z/b)/(z/b))>1$. Without the density factor the bound becomes $z+f(z/b)$, exactly the previous envelope. The improvement is
$$
\frac{\gamma}{1-\gamma}\big(\log(7/T)-f(z/b)\big)>0.
$$
It vanishes linearly in $z$ as $z\downarrow0$. In particular it does not change the leading $z\log(1/z)$ behavior and does not by itself separate $\Theta$ from theta.

At $a\ge\log(3.25884)$, taking $p=55/8$ gives $U(a)-a<0.15422$ since the right side decreases with $a$. By [M99.8](ANCHORS.md), a uniform maximum code therefore has, in expectation over a uniformly marked word and axis, probability **above 55.5%** of an outgoing contact and likewise an incoming contact, and probability **above 11%** of both, eventually. These bounds apply to the uniform distribution over optimizers. They are not statements about every optimizer. [Exact rational inequalities](checks/profile.py) certify all numerical comparisons.

For the [mask graphs](MASKS.md) of the cube and 367-word controls, every independent set in the $k$th power is also a physical code in length $kd$. At $a=(\log q)/d$ the same bound multiplied by $d$ controls $C(H)$. In particular the upper bounds are $0.77$ for the 33-word orbits and $0.79$ for the 367-word bundle, in nats per word per base block. The collapsed Gram representation of orbit 467 alone would allow $\log8$.

The seven-point constant is specific to the chosen alphabet. On five letters the two-value proof uses $(5/3)\log4$, and the pentagon endpoint still permits zero normalized log count and exact capacity. This interpolation gives no new spectral point and requires no hypothesis about the Haemers graph.
