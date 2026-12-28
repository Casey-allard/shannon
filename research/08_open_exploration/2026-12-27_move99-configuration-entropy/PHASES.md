# B81 · Sparse reports can be typical for two words

[PAIRED_REPORTS](PAIRED_REPORTS.md) asks whether the two-word cost controls a fixed fraction of $A$ once the necessary balances hold. The hidden assumption is false. Two parts of a code can prefer **different report frequencies under the squared mass**. Selecting both frequencies can be exponentially unlikely for each word and only polynomially unlikely under the normalized squared mass. Both this construction and [Gemini's independent example](G21-REVIEW.md) lose exponentially in the normalization itself.

## The missing factor

Use the quantities of [RECTANGLES](RECTANGLES.md). Define
$$
 L(y)=\frac{(\sum_{x\in E} W(y\mid x))^2}{|E|s^{D-|y|}},
 \qquad \rho=\sum_y L(y)\le 1 .
$$
Write $Q$ for the uniform report followed by two independent neighbors in the selected family. Put $Z_*=[n\beta^j(1-\beta)^{h-j}]^{-1}$ using its common report count $n$. Then
$$
 C=\mathbb E_Q\log Z_*\le \log\mathbb E_Q Z_*
 \le G+\log\rho=-\log (L(B)/\rho).
$$
Indeed $L(B)=e^{-G}$ and undoing the selection on represented pairs recovers at most the total mass $\rho$. We bound even the log moment. All logs are natural.

## Two groups of endpoint positions

For growing integers $b$ let
$$
 \lambda=\frac{\beta-u}{\beta-1/2},\quad
 c=\operatorname{round}(\lambda b/2),\quad
 N=\operatorname{round}(c/(1-\beta)),\quad
 m=b-2c,\quad t_2=\operatorname{round}(\beta m).
$$
The main block has $3b$ positions. Choose one endpoint letter and one interior letter, initially $(1,3)$.

- On $N$ positions put the endpoint on a freely chosen $2c$-subset and the interior elsewhere. Select all reports of weight $c$ there.
- On $m$ positions use only the endpoint. Select all reports of weight $t_2$.
- Put the interior on the remaining $f=3b-N-m$ sites. They are always silent. Here $N/b\to\lambda/(2(1-\beta))$ and $f/b>0.9$ eventually.

Two different subsets separate because the two letters differ by a nonedge. Repeat with all four choices $(1,3),(1,5),(6,2),(6,4)$ and all $3b$ cyclic shifts. Distinguish these $J=12b$ labeled copies with $q=\lceil\log_2 J\rceil$ binary digits encoded as $(0,2)$ or $(2,0)$ per digit. Append the unique forced report on each tag. Different tags separate and have disjoint output supports. These tags add $q$ zeros and $q$ interiors. Hence
$$
 D=3b+2q,\quad a=q,\quad t=c+t_2=ub+O(1).
$$
All compatible incidences are included. Direct counting gives
$$
 |E|=J\binom N{2c},\quad |B|=J\binom Nc\binom m{t_2},\qquad
 r=\binom{2c}c\binom m{t_2},\quad l=\binom{N-c}c .
$$
For two neighbors of a report, let $w$ be the intersection size of their two unreported endpoint subsets in the first group. Then $h=c+w+m$, $j=c+t_2$ and $n=\binom{c+w}c\binom m{t_2}$, including identical words.

By symmetry each main letter is uniform on the path and either endpoint reports with probability $t/b$. The summed marginal divergence of [JOINT_TILT](JOINT_TILT.md) is $O(\log b)$ including tags. But
$$
 A/b\to \lambda D_{\rm bin}(1/2\Vert u)+(1-\lambda)D_{\rm bin}(\beta\Vert u)>0 .
$$

## Computing the loss

Under $L/\rho$ the tag identifies a uniform copy and the three groups factor inside it. In the second group the count is binomial with parameter $\beta$, so $t_2$ has probability of order $m^{-1/2}$. In the first group the weight at count $i$ is proportional to
$$
 \binom Ni\binom{N-i}{2c-i}^2
 \left(\frac{\beta}{1-\beta}\right)^i,\qquad 0\le i\le2c.
$$
The successive ratio is
$$
 \frac{(2c-i)^2}{(i+1)(N-i)}\,\frac{\beta}{1-\beta}.
$$
It decreases since $(2c-i)/(N-i)$ and $(2c-i)/(i+1)$ decrease. At $c$ the ratio is $1+O(1/c)$ and its log derivative is at most $-1/(2c)$ throughout $[0,2c)$. Thus a mode lies within $O(1)$ of $c$, and the selected count has probability at least a constant times $1/(2c+1)$. Hence
$$
 C\le\log\mathbb E_Q Z_*=O(\log b)=o(A).
$$
In contrast $\rho\le s^{-f-q}$ since the fixed silent sites and tag interiors contribute this factor and the remaining code has mass at most one. Thus $G\ge(f+q)\log s$, with $G=-\log\rho+O(\log b)$. The example refutes both pair-only comparisons even after joint marginal checks. It leaves the exponent question open. [SILENCE](SILENCE.md) uses the physical projection loss by varying the silent vector separately for each full output.
