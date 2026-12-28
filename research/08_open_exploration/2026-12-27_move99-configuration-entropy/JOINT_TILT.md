# Every one-site change of the report law has a cost

The previous [path marginal argument](PREDICTION.md) rescales both projected components of a letter together. We vary them separately and retain the forced letter as an exact vector. This controls changes in the joint letter/report frequencies for an arbitrary law on any physical code, including the regular incidences in [RECTANGLES](RECTANGLES.md). B79 allows complicated flags given a word. The new test charges the change in the actual report probabilities.

## Statement

Let $Q$ be any joint law of a true codeword $X$ of length $D$ and reports $Y$ supported on the channel, with
$$
 K=\mathbb E D(Q_{Y\mid X}\Vert W(\cdot\mid X)),\qquad
 G=D\log T-H(X)-D(Q_Y\Vert\mu_D)+2K .
$$
Put $n_i=\Pr(X_i\ne0)$, $\pi_i=\mathcal L(X_i,Y_i\mid X_i\ne0)$ and let $\pi_*$ be the uniform path letter followed by its unaltered bit. At $n_i=0$ omit the term. There exists an absolute $\eta>0$ such that
$$
 \boxed{G\ge\eta\sum_i n_i D(\pi_i\Vert\pi_*).} \tag{1}
$$
In particular $G$ controls the sum of marginal channel divergences $K_i=\mathbb E D(Q_{Y_i\mid X_i}\Vert W_i(\cdot\mid X_i))$. The forced letter contributes zero to each $K_i$.

## Tangent calculation

Let $V$ be the six-by-two matrix with row $(w_a,(1-w_a)/\sqrt s)$ for path letter $a$, with $w_1=w_6=u$ and other $w_a=0$. Thus $VV^\top=R$ in PREDICTION. Let $P$ denote the path Gram there, $\Pi$ the projection onto $\ker(P-R)$ and $J$ the unique annihilator up to scaling of compressed symmetric edge matrices, normalized to unit diagonal. Explicitly $J$ is the path restriction of the complementary kernel
$$
 J_{ab}=\frac{1+2u\cos(6\pi(a-b)/7)}{1+2u}.
$$
For any supported pair $(a,y)$,
$$
 V_{ay}(JV)_{ay}=W_i(y\mid a).
$$
Indeed the report column of $JV$ is the original all-ones column minus $J_{a0}$ by the cycle identity, hence equals one on both endpoints. The sum over the two columns equals $(RJ)_{aa}=(PJ)_{aa}=1$.

Take any real array $f$ on the eight allowed pairs, $|f|\le1$, $\mathbb E_{\pi_*} f=0$. Write $F=V\odot f$ (zeros elsewhere). The preceding identity implies $\mathrm{tr}\,J(FV^\top+VF^\top)=0$. Choose edge matrices $L_1,L_2$ so that
$$
 \Pi L_1\Pi=\Pi(FV^\top+VF^\top)\Pi,\qquad
 \Pi L_2\Pi=2C\Pi(I-R)\Pi.
$$
These exist by the five-edge calculation of PREDICTION. Use a fixed linear right inverse, so $\|L_1\|$ is uniformly bounded and $\|L_2\|=O(C)$. With $V'=V+tF-Ct^2V$,
$$
 P+tL_1+t^2L_2\succeq V'V'^\top
$$
uniformly for sufficiently large fixed $C$ and then sufficiently small $t$. On the kernel the leading difference is $t^2\Pi(2CI-FF^\top)\Pi$. The cross block is $O(t)+O_C(t^2)$, while on the complement there is a positive gap. This proves the claim by the Schur complement.

Realize the six new vectors with those two prescribed components. Adjoin the forced symbol 0 as the first coordinate vector. Its inner products with the four interior letters remain zero, and it pays no quadratic loss. Each local projected coefficient is now the original times $d_{ay}=1+tf_{ay}-Ct^2$ on path letters, or 1 on the forced symbol. All factors are positive for small $t$.

## Applying the tilt simultaneously

Use independent choices at each site. Products are orthonormal on the code. Project the unit vector of word coefficients $\sqrt{Q_X(x)}$ on the report directions. The sum of squared coefficients is at most one, and each coefficient is
$$
 \frac{\sum_x\sqrt{Q_X(x)}W(y\mid x)\prod_i d_{i,x_i y_i}}{\sqrt{T^D\mu_D(y)}}.
$$
Jensen under $Q_Y$ on the outside sum and under $Q_{X\mid Y}$ inside each square yields
$$
 G\ge 2\sum_i\mathbb E_Q\log d_{i,X_i Y_i}.
$$
Choose $f$ at each site as the centered sign of $\pi_i-\pi_*$ divided by two. Its expectation under $\pi_i$ equals total variation. Take $t$ a sufficiently small positive constant times that variation. The log gain bounds $n_i\|\pi_i-\pi_*\|_1^2$ from below up to a universal positive factor. The minimum positive atom of $\pi_*$ is fixed, so the chi-squared upper bound for divergence proves (1).

## Consequences and the remaining term

For a regular incidence family with the parameters of RECTANGLES, use its uniform edge law. Then $K=A$ and $G$ is the stated logarithmic slack. Convexity and grouping give
$$
 G\ge\eta\left[(D-a)D_{\rm bin}\!\left(\frac b{D-a}\middle\Vert\frac13\right)
 +bD_{\rm bin}\!\left(\frac tb\middle\Vert u\right)\right]
$$
with zero-mass terms omitted. Since
$$
 A=bD_{\rm bin}(t/b\Vert u)+b h_2(t/b)-\log r ,
$$
a putative $G=o(A)$ forces $b h_2(t/b)-\log r=(1-o(1))A$. Almost all cost must remain in restricting which endpoint subsets can be used after their cardinality has been accounted for. In addition $A\le b\log(1/(1-u))$ for nonempty incidence degree, so $t/b\to u$ and $b/(D-a)\to1/3$ on that sequence. This does not force $A$ linear in $b$.

For any joint law the chain rule reads
$$
 K-\sum_i K_i
 =\operatorname{TC}(Y\mid X)+\sum_i I(Y_i;X_{-i}\mid X_i).
$$
The unresolved cost is therefore dependence among reports at a fixed word, or prediction of a bit from other true letters beyond its own letter. The tilt proves no bound on those terms. The proof depends on the heptagon's five path edges spanning the required hyperplane. No such statement is assumed for the calibration graphs.
