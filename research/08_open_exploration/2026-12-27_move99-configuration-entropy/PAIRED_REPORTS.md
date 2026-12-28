# Two posterior words and a common report

Use the [regular rectangle](RECTANGLES.md) with slack $G$ and report cost $A$. Instead of optimizing a middle code separately for each pair as excluded by B68, sample a single uniform $Y\in B$ and, given $Y$, two independent uniform neighbors $X,X'$ in the **same code**. Write $Q$ for this experiment. The following cost is visible on the shared coordinates.

## An exponential moment

Let $h$ be the number of sites where both words have endpoints. Let $m$ be the number of zeros of $X'$ outside the zero set of $X$. For the pair to share a report these $m$ symbols in $X$ must be endpoints. Put $j=t-m$. Outside the $h$ shared endpoints the common output is forced, with ones exactly on the union of the zero sets. Inside them exactly $j$ bits must report. Write
$$
 n=|N_X\cap N_{X'}|,\qquad
 \beta=\frac{u^2}{u^2+(1-u)^2/s}.
$$
For the sampled pair $1\le n\le\binom hj$. Then
$$
 \boxed{\mathbb E_Q\left[
 \frac{\binom hj}{n}\,\frac{1}{\Pr(\operatorname{Bin}(h,\beta)=j)}
 \right]\le e^G .} \tag{1}
$$

To prove it, take **all** output strings and put mass
$$
 \frac{W(y\mid x)W(y\mid x')}{|E|s^{D-|y|}}
$$
on $(x,x',y)$. The total is at most one by the squared adjoint Bessel bound with constant word weights. On $y\in B$ each nonzero mass is $\tau^2/(|E|s^{D-k})$. There are $|B|l^2$ such triples. Their mass is $e^{-G}$ and normalizing gives $Q$. Under the full mass conditional on a compatible word pair the output has independent Bernoulli $\beta$ bits on shared endpoints, by the product formula. Its probability of $B$ is $n\beta^j(1-\beta)^{h-j}$. Recover the full mass for each represented pair by dividing by this probability. Other pairs contribute nonnegative mass. This proves (1), including coincident words.

## At least logarithmic slack in the balanced regime

Suppose $A>0$ and $G=o(A)$ along a hypothetical escaping sequence. [JOINT_TILT](JOINT_TILT.md) implies $t/b\to u$ and $(D-a)/b\to3$. For each fixed $Y$ the two neighbors have $b-t$ unreported endpoints among $D-k$ sites. By conditional independence and Cauchy–Schwarz their expected overlap on these sites is at least $(b-t)^2/(D-k)$. Hence $\mathbb E h\ge c_0 b$ eventually for any $0<c_0<(1-u)^2/(3-u)$.

In particular $b$ must diverge. If $b$ stays bounded on a subsequence, $\Pr(h>0)\ge c_0$ and every positive binomial size has largest atom at most $\max(\beta,1-\beta)<1$ by convolution. Equation (1) then gives a fixed positive lower bound on $G$, contradicting $G=o(A)$ since $A=O(b)$.

For $h>0$ the largest binomial atom is at most $C/\sqrt h$. For example integrate the modulus of the characteristic function on $[-\pi,\pi]$ divided by $2\pi$, using
$$
 |1-\beta+\beta e^{ix}|^h
 \le\exp(-2h\beta(1-\beta)\sin^2(x/2)),\qquad
 |\sin(x/2)|\ge |x|/\pi .
$$
Since $\sqrt h\ge h/\sqrt b$, (1) gives
$$
 G\ge\tfrac12\log b-O(1),\qquad
 \log b=o(A).
$$
This removes the cost of selecting just an endpoint count. Indeed
$$
 A=bD_{\rm bin}(t/b\Vert u)+\log(\tbinom bt/r)+O(\log b),
$$
so $\log(\binom bt/r)=(1-o(1))A$. The first term is $o(A)$ by JOINT_TILT.

## What would have to coexist

By Jensen in (1) and the binomial type bound,
$$
 \mathbb E_Q\left[\log\frac{\binom hj}{n}
 +hD_{\rm bin}(j/h\Vert\beta)\right]\le G
$$
with zero contribution for $h=0$. Hence $\mathbb E |j-\beta h|=o(b)$ by Pinsker, since $G=o(A)$ and $A=O(b)$. Applying the overlap estimate to $h-j$ more precisely gives
$$
 \liminf\frac{\mathbb E h}{b}\ge
 \frac{(1-u)^2}{(3-u)(1-\beta)}>0,\qquad
 \limsup\frac{\mathbb E h}{b}\le \frac{u}{\beta}.
$$
Thus each word sees only an $e^{-(1-o(1))A}$ fraction of its possible fixed-count reports, while on the common slice of two posterior words the **mean log loss** is $o(A)$. The next question is whether the same code can support this difference. A lower bound by a fixed positive fraction of the single-word log loss for the expectation above in the balanced regime would suffice. The shared coordinates depend on the sampled report, so replacing them by an independent random restriction needs proof. The logarithmic bound alone is compatible with $G=o(A)$ when $A$ is much larger than $\log b$.
