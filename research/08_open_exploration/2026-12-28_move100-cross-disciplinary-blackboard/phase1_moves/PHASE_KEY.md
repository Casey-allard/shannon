# Sharing the full incremental likelihood cost with a phase key

[G154](../G154.md) bounded the saving but did not produce one. Its failed induction required small loss after every block. We instead use many earlier positions together to pay for a later block. The argument covers **all** nonnegative bandlimited tests without the preassigned library restriction of [Matrix Face](MATRIX_FACE.md).

Write $A=\{0,2,4\}$, $b=2\cos(\pi/7)$, $u=1/b$, $a=b-1$, $T=7/(1+2u)$, $w=7/T$, and $B=\{0,\pm1,\pm2\}$. The face $\mathcal F_n$ consists of laws whose Fourier coefficients vanish on $B^n$ except at zero. Write $\mathcal Q_n$ for laws supported in Fourier on $B^n$. Put
$$
 v=(a,0,1,0,a,b(2-b),b(2-b)),\qquad p=v/T.
$$
Then $p\in\mathcal F_1$ by the [profile calculation](../G152.md). Let $U_n$ consist of words of $A^n$ with the number of 2s between $0.32n$ and $0.34n$. Under uniform sampling of the triple the discarded probability is exponentially small.

## Statement

There exist $\kappa,c_0>0$ such that for all large $n$, with $m=\lfloor\kappa n\rfloor$, there is a single key
$$
 t(x)=\sum_{i=1}^n t_i(x_i)\in\mathbb F_7^m
$$
with the following property. For **each** probability law $r$ on $m$ letters there exists $p'\in\mathcal F_{n+m}$ with
$$
 p'(x,y)\ge (1-e^{-c_0 n})p^{\otimes n}(x)\,r(y-t(x))\quad(x\in U_n,\ y\in\mathbb F_7^m). \tag{1}
$$
Choose $r$ uniform on any separated suffix $D$. The code $J$ using all prefixes in $A^n$ and translated suffixes is separated. Its [log likelihood loss](../G154.md) satisfies
$$
 E(J)=nE(A)-\log(T^m/|D|)+o(1),\qquad E(A)=-\tfrac23\log a. \tag{2}
$$
This attains the uniform-suffix lower bound even when the suffix length grows linearly. It saves all of $E(D)$ and also reduces the earlier loss by the suffix's log size deficit. The prefix rate is three, so this alone does not improve the known capacity bound.

## A one-letter signed estimate

For independent uniform seventh roots $\chi_0,\chi_2,\chi_4$, fixed $|z|=1$ and small $s>0$, let $f$ vanish outside $A$ and have respective values
$$
 a\chi_0,\quad(1-s)z\chi_2,\quad a\chi_4.
$$
We construct $h$ supported in Fourier on $\pm3$ and a nonnegative $V$ with only constant and $\pm3$ modes, such that
$$
 |f+h|\le V,\qquad \textstyle\sum V=T\beta,\qquad
 \mathbb E_\chi\beta\le1-0.36s+O(s^2). \tag{3}
$$
All remainder bounds are uniform in $z$. The two modes obey $h_{j-1}+h_{j+1}=-b h_j$. Values at 1 and 3 determine the whole vector. In particular $h_2=-u(h_1+h_3)$ and $h_0=-(b-u)h_1+u h_3$, with the reflected formula for $h_4$.

If $\chi_0=\chi_4$ use $h=0,V=v,\beta=1$. Otherwise put
$$
 L_1=(b-u)\chi_0-u\chi_4,\quad L_3=(b-u)\chi_4-u\chi_0,\quad
 H_i=L_i/|L_i|,\quad R=(|L_1|-b+2u)/a>0,
$$
$$
 D_0=R+2u-u\Re((H_1+H_3)\overline{z\chi_2}),\quad
 e=s/D_0,\quad \beta=1-eR+C s^2.
$$
Choose $h_1=eH_1,h_3=eH_3$. Set $V=\beta v+h'$ where $h'$ has the same two frequencies and $h'_1=h'_3=e$. At 1 and 3 equality holds. At 0 the first variation of $|f+h|$ is
$$
 -e\Re(\overline{\chi_0}((b-u)H_1-uH_3))=-e|L_1|.
$$
The identity follows by expansion using $|L_1|=|L_3|$. At 4 it is identical. These match $V_0=V_4=a-e(aR+b-2u)+aCs^2$ through first order. At 2 the linear terms agree since $s=eD_0$. At 5 and 6 there is strict slack at zero. Since $D_0\ge R$ with a finite positive minimum on the nonexceptional phase pairs, one sufficiently large $C$ covers all quadratic remainders.

Averaging over $\chi_2$ first gives $\mathbb E[R/D_0]\ge R/(R+2u)$ conditionally by convexity. For the three nonzero circular separations $j=1,2,3$ of the endpoint phases,
$$
 |L_1|^2=(b-2u)^2+4u(b-u)\sin^2(\pi j/7).
$$
The three values of $R/(R+2u)$ exceed $0.257,0.467,0.546$ respectively (use $1.8019377<b<1.8019378$ and the cosine recurrence, as verified by [rational comparison](../checks/phase_key.py)). Each has probability $2/7$, yielding (3).

## From phases to a key uniform against the whole positive cone

Choose all $t_i(j)$ independently uniformly. For a fixed nonzero character $\xi$ of the key group, take $\chi_{ij}=\xi(t_i(j))$. These are independent uniform seventh roots for this character. For any $q\in\mathcal Q_n$ consider the polynomial
$$
 F(z)=7^n\sum_x q(x)\prod_i f_i(x_i)/T^n .
$$
For every $|z|=1$ replacing $f_i$ by $f_i+h_i$ does not change the sum. Every added term has a third mode on at least one site, orthogonal to $q$ on that site. Take absolute values, use positivity of $q$, then replace the factors by $V_i$. Each $V_i$ also has only a constant and third modes, so only the product of the constants survives. Consequently
$$
 |F(z)|\le\prod_i\beta_i(z).
$$
The replacements need not be analytic. Apply the coefficient formula to the **original polynomial**, bounding each coefficient by the circle average of the right side. The coefficient of $z^j$ is $(1-s)^j$ times the signed sum on the exact $j$-center layer. Hence
$$
 \left|7^n\sum_{x\in U_n}p^{\otimes n}(x)q(x)\xi(t(x))\right|
 \le (n+1)(1-s)^{-0.34n}\int_{|z|=1}\prod_i\beta_i(z)\,d\sigma(z)
$$
with normalized circle measure. The right side is independent of $q$. Its expectation is at most
$$
 (n+1)\left[(1-s)^{-0.34}(1-0.36s+O(s^2))\right]^n.
$$
Fix $s$ small enough that the bracket is below one. Choose $\kappa>0$ so it remains below one after multiplication by $7^\kappa$. Summing over all nonzero characters, some deterministic key has total bound $\epsilon_n=e^{-\Omega(n)}$. Different characters need not be independent. The zero-character sum is at most one by nonnegativity and face orthogonality. Fourier inversion gives for every $q\in\mathcal Q_n$ and every $j$ in the key group
$$
 7^n\sum_{x\in U_n:t(x)=j} p^{\otimes n}(x)q(x)\le 7^{-m}(1+\epsilon_n). \tag{4}
$$

For any $q'\in\mathcal Q_{n+m}$ the conditional law on the first $n$ letters given a positive-mass suffix $y$ belongs to $\mathcal Q_n$. Apply (4), multiply by $r(y-j)$ and sum over $j$, then average over $y$. This gives
$$
 7^{n+m}\sum_{x\in U_n,y} q'(x,y)p^{\otimes n}(x)r(y-t(x))\le1+\epsilon_n.
$$
A nonnegative array $l$ can be dominated by a face law exactly when $7^{n+m}\langle q',l\rangle\le1$ for all such $q'$. Indeed the residual nonnegative vector must match the bandlimited moments of the uniform law minus $l$. Farkas separation tests precisely nonnegative bandlimited functions, which can be normalized to probabilities. Divide by $1+\epsilon_n$ to obtain (1).

## Likelihood

The line law $p$ is optimal for the uniform triple. For any face law $p_*$, $Tp_*(2)\le1$ and $T(p_*(0)+p_*(4))\le2a$ by the one-site profile (the second sum increases with the central value since $\cos(12\pi/7)>0$). AM–GM proves the claim. Thus $E(A)=-\mathbb E_A\log(Tp)$ and $E(A^n)=nE(A)$ by product optimality, or the KL chain bounds with a constant key.

For a uniform separated code, $E$ is the minimum average of $-\log(T^{\text{length}}p')$ over face laws. Mix the law in (1) with weight $1/n$ of the uniform law to bound the log cost on discarded prefixes by $O(n)$. Their probability is exponentially small. On the retained words the cost is at most $-\log(T^np^{\otimes n}(x))-\log(T^m/|D|)+o(1)$. Averaging and applying the uniform-suffix lower bound in G154 gives (2). A singleton suffix works too. Its probability cannot exceed $T^{-n-m}$, so the theorem does not permit unrestricted key length. Take $\kappa<E(A)/\log T$ as well, decreasing it if needed.

No analogous saving is demanded of exact pentagon products, whose loss starts at zero. The argument uses the heptagon's precise third-mode coefficients and makes no multiplicative claim for the complement or the Haemers graph.


## Longer suffixes by covering

The key need not specify the entire shift. Take any length $l=O(n)$ and any list of nonnegative arrays $r_j$ on $l$ letters, indexed by the $7^m$ keys. The argument after (4) needs only that the average array is dominated by a face law on $l$ letters. Indeed the result of summing is then bounded by
$$
 (1+\epsilon_n)7^l\sum_y q'_Y(y)\left(7^{-m}\sum_j r_j(y)\right)\le 1+\epsilon_n.
$$
Here the marginal $q'_Y$ is bandlimited. Thus (1) holds with $r_{t(x)}(y)$ in place of $r(y-t(x))$.

In particular let $D$ be **any** separated length-$l$ code satisfying $7^m |D| /7^l\ge n^4$. Independently choose a uniform translation for each key. The number of translated copies containing a given word is binomial with this mean. By the multiplicative Chernoff bound and a union bound over $7^l$ words, some list has all counts at most $1+1/n$ times the mean, with failure probability at most $7^l e^{-n^2/3}$. Divide the uniform laws on these copies by $1+1/n$ to get admissible arrays. Formula (2) therefore holds with $l$ replacing $m$ and with the shift selected from this list. The key functions are fixed before $D$, while the translation list can depend on it.

The proof gives a sufficient key budget $l\log 7-\log|D|+O(\log n)$. It does not make that budget necessary. Any scheme attaining (2) must at least pay $d_F(\mu_D)-o(1)$ in key entropy by the saving inequality in [G154](../G154.md). Closing the difference, or supplying the key from much higher rate prefixes, remains open.

## Consequence for unrestricted capacity

There is a useful minimization argument here. We would not need to save the entire accumulated cost in one application. Write $c=\Theta(C_7)$ and let $b_*$ be the smallest subsequential limit of $d_F(\mu_C)/n$ over separated length-$n$ codes with $|C|^{1/n}\to c$. This minimum exists by compactness of the two normalized statistics and $\log(T/c)\le b_*\le\log(7/c)$.

On a sequence attaining $b_*$ let $p_n$ be optimal for $d_F$, or optimal up to $o(n)$. Suppose on a subset $U_n$ of fraction tending to one we have keys of length $m=\lfloor\kappa n\rfloor$ for some fixed $\kappa>0$ satisfying (4) with $p_n$ in place of the product prior and $e^{o(n)}$ in place of $1+\epsilon_n$. The very same completion proof with a maximum size length-$m$ suffix yields
$$
 d_F(\mu_J)\le d_F(\mu_C)+o(n).
$$
Indeed the factor $1/|D|$ cancels in the likelihood ratio. On the discarded fraction use a uniform mixture as before. Dropping the old cost on that fraction loses at most $o(n)$ since the per-word log ratio is bounded below by $-\log|C|$. Now $J$ still has root size tending to $c$. Thus $b_*\le b_* /(1+\kappa)$, forcing $b_*=0$ and **$c=T$**.

There is an essential caveat. On each retained $x$, test (4) with the column of $K^{\otimes n}$ centered there. This requires $T^n p_n(x)\le7^{-m}e^{o(n)}$, so the normalized loss $E(C)/n$ must already be at least $\kappa\log7-o(1)$. If $b_*=\log(T/c)>0$, no such key is possible at the minimum. The triple proof does not show that minimizers have usable loss. In fact **every** minimizing sequence fails the positive-rate key test. For $b_*>0$ this follows by the descent, and for $b_*=0$ by the point cap. An equality argument would have to derive a contradiction under a *positive* cost hypothesis. [Information cost](KEY_INFORMATION.md) gives the necessary inequality even for stochastic labels. The remaining challenge is to rule out such failure on genuine true-rate supports or derive a matching upper and lower rate from it. The sample constructions in [Ambient Sample](AMBIENT_SAMPLE.md) explain why peak tests alone are insufficient.
