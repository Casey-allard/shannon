# Prefix-independent $m$-ary suffix tests on finite separated codes

Write $q=7$, $m=3$, $D=q/m=7/3$, $a=\log m/\log q$, and $B=\log D$. Let $T=\vartheta(C_7)$ and $\Theta=\Theta(C_7)$ denote the Lovász number and Shannon capacity of the heptagon, so $D < 3 \le \Theta \le T$. Fix $0<\lambda<1$ and set $\ell=\lfloor\lambda n\rfloor$ and $t=n-\ell$.

A test $T_{\mathrm{test}}=S\times F$ consists of $t$ subsets $S_1,\dots,S_t\subset\mathbb{Z}_q$ each of size $m$, forming $S=S_1\times\dots\times S_t$, together with the leaf set $F\subset\mathbb{Z}_q^\ell$ of an arbitrary full $m$-ary trie of depth $\ell$ chosen independently of the prefix. Every test accepts $m^n=q^n D^{-n}$ words. For a nonempty finite separated code $C\subset\mathbb{Z}_q^n$, define its maximum normalized hits by
$$
H(C)=\max_{S,F}\frac{|C\cap(S\times F)|}{|C|D^{-n}}.
$$
Averaging over all uniform shifts of any test gives $H(C)\ge 1$.

## Theorem

For $0<\lambda<1$,
$$
\lim_{n\to\infty}\min_{C\subset\mathbb{Z}_7^n\text{ separated}}\frac{\log H(C)}{n}=(1-a)(B+\lambda\log m-\log\Theta)_+.
$$
In particular, at $\lambda=\log_m(T/D)\in(0,1)$ the limit equals $(1-a)\log(T/\Theta)$ over unrestricted finite separated codes.
This determines the limit in terms of the unknown capacity. It
does not supply the value of either. Compared with the
[finite width bounds](FINITE_WIDTH.md), this test has one
fixed split. The suffix choices may depend on earlier suffix
letters only. The prefix and suffix tests can be designed jointly
after seeing C.

## The $m$-ary integer lemma

Let $q\ge m\ge 2$ be integers and $a=\log m/\log q\in[0,1]$. For any nonnegative integers $w(y)\in\mathbb{Z}_{\ge 0}$ indexed by $y\in\mathbb{Z}_q^\ell$ with total weight $W=\sum_{y\in\mathbb{Z}_q^\ell}w(y)$, there exists a full $m$-ary trie $F\subset\mathbb{Z}_q^\ell$ of depth $\ell$ such that
$$
\sum_{y\in F}w(y)\ge W^a.
$$

Induct on $\ell$. For $\ell=0$ there is one empty word with integer weight $W\ge 0$, and $W\ge W^a$ holds because $a\in[0,1]$ and $W$ is a nonnegative integer. For $\ell\ge 1$, group words by their first letter $c\in\mathbb{Z}_q$ with subtotals $W_c\in\mathbb{Z}_{\ge 0}$ summing to $W$. Applying the inductive hypothesis to each child gives a depth-$(\ell-1)$ full $m$-ary trie of weight at least $W_c^a$. Retaining the $m$ children with the largest subtotals $W_{(1)}\ge\dots\ge W_{(q)}\ge 0$ yields weight at least $\sum_{j=1}^m W_{(j)}^a$.

Normalizing by $W>0$, it suffices to show $\sum_{j=1}^m x_j^a\ge 1$ for every decreasing probability vector $x_1\ge\dots\ge x_q\ge 0$. Every such vector is a convex combination of the uniform initial segments $u^{(k)}=(1/k,\dots,1/k,0,\dots,0)$ for $1\le k\le q$, with nonnegative weights $k(x_k-x_{k+1})$ where $x_{q+1}=0$. Since $x\mapsto\sum_{j=1}^m x_j^a$ is concave on $[0,\infty)^q$, its minimum is attained at some $u^{(k)}$. For $1\le k\le m$ the value is $k^{1-a}\ge 1$, and for $m\le k\le q$ it is $m k^{-a}\ge m q^{-a}=1$. Thus $\sum_{j=1}^m W_{(j)}^a\ge W^a$.

## Lower bound

Let $C\subset\mathbb{Z}_q^n$ be any nonempty separated code. Averaging over uniform choices of $m$-sets $S_1,\dots,S_t$ shows that some prefix product $S=S_1\times\dots\times S_t$ retains
$$
W=|\{x\in C\mid x_{1..t}\in S\}|\ge |C|D^{-t}
$$
codewords. Let $w(y)\in\mathbb{Z}_{\ge 0}$ count the number of surviving codewords in $C$ with prefix in $S$ and suffix $y\in\mathbb{Z}_q^\ell$, so $\sum_y w(y)=W$. By the $m$-ary integer lemma, some full $m$-ary trie $F$ of depth $\ell$ captures at least $W^a$ surviving codewords. Hence
$$
H(C)\ge\frac{W^a}{|C|D^{-n}}\ge |C|^{-(1-a)}D^{n-at}.
$$
Since $C$ is separated of length $n$, $|C|\le\Theta^n$. Using $n-at=(1-a)n+a\ell$ and the identity
$$
aB=a(\log q-\log m)=\log m-a\log m=(1-a)\log m,
$$
we obtain
$$
\frac{\log H(C)}{n}\ge(1-a)\left(B+\frac{\ell}{n}\log m-\log\Theta\right).
$$
Combined with the trivial bound $H(C)\ge 1$, letting $n\to\infty$ yields
$$
\liminf_{n\to\infty}\min_{C\text{ separated}}\frac{\log H(C)}{n}\ge(1-a)(B+\lambda\log m-\log\Theta)_+.
$$

## Upper bound

Choose an attainable base rate $R\in(D,\Theta)$ arbitrarily close to capacity. Such rates exist by taking long powers and discarding a word if needed.

### Prefix code from translated trees

By [WIDTH.md](WIDTH.md) at zero memory exponent $\gamma=0$, a uniform randomly translated tree built on a separated length-$d$ base of size $R^d$ satisfies $\sup_k V_{kd}<\infty$ almost surely whenever $D<R<\Theta$. Each prefix $m$-set product $S_1\times\dots\times S_{t'}$ corresponds to the sitewise fair wager $f_i(c)=D\mathbf{1}_{c\in S_i}$ at depth $i$. Taking $t'=d\lfloor t/d\rfloor$ and padding the remaining $t-t'<d$ coordinates with a fixed zero vector produces a separated prefix code $A\subset\mathbb{Z}_q^t$ of size $|A|=R^{t'}\ge R^{-d}R^t$ such that for every $m$-set product $S=S_1\times\dots\times S_t$,
$$
|A\cap S|\le K_0|A|D^{-t}
$$
for a constant $K_0$ independent of $t$.

### Systematic separated suffix code and tag feasibility

Set $p=\lfloor\ell\log_q R\rfloor$, so $q^p\le R^\ell$. Let $\alpha_k=\alpha(C_7^{\boxtimes k})$ be the maximum size of a separated code of length $k$, and let $M_p\subset\mathbb{Z}_q^p$ be a separated code of size $\alpha_p$. Choosing $K=\lceil(q^p/\alpha_p)(p\log q+1)\rceil$ independent uniform translates of $M_p$ leaves any fixed point of $\mathbb{Z}_q^p$ uncovered with probability at most $\exp(-K\alpha_p/q^p)\le e^{-1}q^{-p}$, so the expected number of uncovered points is less than one. Thus $K$ translates cover $\mathbb{Z}_q^p$. Coloring each $u\in\mathbb{Z}_q^p$ by the index $c(u)\in\{1,\dots,K\}$ of the first translate containing $u$ partitions $\mathbb{Z}_q^p$ into $K$ separated color classes.

To separate distinct color classes, assign a distinct tag to each color and append its tag $\tau(u)\in\mathbb{Z}_q^{\ell-p}$ from a separated code of size $\alpha_{\ell-p}$ whenever $\alpha_{\ell-p}\ge K$. Since $\alpha_{k_1+k_2}\ge\alpha_{k_1}\alpha_{k_2}$, Fekete's lemma gives $\lim_{k\to\infty}k^{-1}\log\alpha_k=\log\Theta$. Because $R<\Theta<q$, both $p/\ell\to\log_q R>0$ and $(\ell-p)/\ell\to 1-\log_q R>0$. Consequently
$$
\frac{\log\alpha_{\ell-p}-\log K}{\ell}\to(1-\log_q R)\log\Theta-\bigl(\log R-(\log_q R)\log\Theta\bigr)=\log\Theta-\log R>0.
$$
Hence $\alpha_{\ell-p}\ge K$ for all sufficiently large $\ell$. The resulting code $E=\{(u,\tau(u))\mid u\in\mathbb{Z}_q^p\}\subset\mathbb{Z}_q^\ell$ is separated, has size $q^p$, and injects onto its first $p$ coordinates.

### Random suffix shifts and multiplicity bound

For each $x\in A$, draw an independent uniform shift $U_x\in\mathbb{Z}_q^\ell$ and set
$$
C=\{(x,y)\mid x\in A,\ y\in E+U_x\}\subset\mathbb{Z}_q^n.
$$
Because $A$ and every translate $E+U_x$ are separated, $C$ is separated of size $|C|=|A|q^p$. Define
$$
W_0=|A|q^p D^{-t}=|C|D^{-t}
$$
and $r=\min(\ell,\lceil\log_q W_0\rceil)$. Since $R>D$, we have $|A|D^{-t}\ge 1$ for large $n$, hence $W_0\ge q^p$ and $p\le r\le\ell$.

Fix a prefix test $S$ and an $r$-letter suffix history $h\in\mathbb{Z}_q^r$. Because $r\ge p$ and $E+U_x$ injects onto the first $p$ coordinates, each surviving prefix $x\in A\cap S$ contributes at most one codeword with suffix prefix $h$. The indicator $Z_x(h)$ of this event is $\mathrm{Bernoulli}(q^{p-r})$, independent across $x\in A\cap S$. The multiplicity $N(S,h)=\sum_{x\in A\cap S}Z_x(h)$ has mean
$$
\mu=\mathbb{E}[N(S,h)]=|A\cap S|q^{p-r}\le K_0\frac{W_0}{q^r}.
$$
Set $L=\lceil 2eK_0 W_0/q^r+c_1 n\rceil$ with $c_1>\log_2\binom{q}{m}+\log_2 q$. The Chernoff bound gives $\mathbb{P}(N(S,h)\ge L)\le 2^{-L}$. Since there are $\binom{q}{m}^t q^r\le(\binom{q}{m}q)^n$ pairs $(S,h)$, a union bound shows that for large $n$ there exists a realization $C$ satisfying
$$
\max_{S,h}N(S,h)\le L=O\left(n+\frac{W_0}{q^r}\right).
$$

### Case analysis

Any full $m$-ary suffix trie $F$ of depth $\ell$ has exactly $m^r$ distinct $r$-letter prefixes. Since $|C|D^{-n}=W_0 D^{-\ell}$,
$$
H(C)\le\frac{m^r L}{W_0 D^{-\ell}}=O(1)\cdot D^\ell\left(\frac{n m^r}{W_0}+D^{-r}\right).
$$
In the first case $\lceil\log_q W_0\rceil\le\ell$, so $r=\lceil\log_q W_0\rceil$, $W_0/q^r\le 1$, and $m^r\le m W_0^a$. Then
$$
H(C)=O(n)W_0^{-(1-a)}D^\ell.
$$
Since $W_0\asymp R^n D^{-t}$ and $(1-a)t+\ell=(1-a)n+a\ell$, the identity $aB=(1-a)\log m$ yields
$$
\frac{\log H(C)}{n}\le(1-a)\left(B+\frac{\ell}{n}\log m-\log R\right)+o(1).
$$
In the second case $\lceil\log_q W_0\rceil>\ell$, so $r=\ell$ and $W_0>q^\ell$. Then $m^\ell/W_0<m^\ell/q^\ell=D^{-\ell}$, giving $H(C)=O(n)$ and $n^{-1}\log H(C)=o(1)$.

Combining both cases and letting $R\uparrow\Theta$ gives
$$
\limsup_{n\to\infty}\min_{C\text{ separated}}\frac{\log H(C)}{n}\le(1-a)(B+\lambda\log m-\log\Theta)_+,
$$
completing the proof.

## Constants, $C_5$ calibration, and sensitivity

For $q=7$ and $m=3$, we have $D=7/3$, $a=\log 3/\log 7\approx 0.5646$, $1-a=B/\log 7\approx 0.4354$, and $c_1>\log_2(35\cdot 7)=\log_2 245\approx 7.94$. At $\lambda=\log_3(T/D)\approx 0.3204\in(0,1)$, the limit exponent is $(1-a)\log(T/\Theta)\approx 0.4354\log(T/\Theta)$ over unrestricted finite separated codes.

For $C_5$ with $q=5$ and $m=3$, we have $D=5/3<\sqrt{5}=\Theta(C_5)=T(C_5)$, so the construction applies with $\lambda=\log_3(T/D)=\log_3(3/\sqrt{5})\approx 0.2675$, where $(1-a)(B+\lambda\log m-\log\Theta)_+=0$. For $C_5$ with $m=2$ we have $D=5/2>\sqrt{5}=\Theta(C_5)$, so no separated prefix base of rate $R>D$ exists and the upper bound breaks down.

## Testing one suffix at a time

Consider the family consisting of $t$ prefix $m$-sets $S = S_1 \times \dots \times S_t$ and a single fixed suffix $y \in \mathbb{Z}_q^\ell$ ($\ell$ suffix equalities), with uniform acceptance probability $D^{-t} q^{-\ell}$ and normalized hit ratio
$$H_{\mathrm{eq}}(C) = \max_{S, y} \frac{|C \cap (S \times \{y\})|}{|C| D^{-t} q^{-\ell}}.$$
Then, under the same $\Theta > D$ hypothesis,
$$\lim_{n\to\infty} \min_{C \text{ separated}} \frac{\log H_{\mathrm{eq}}(C)}{n} = \big(B + \lambda \log m - \log \Theta\big)_+$$
At $\lambda=\log_m(T/D)$ this is exactly $\log(T/\Theta)$.

- **Lower bound.** Choose $S$ with $W = |C \cap (S \times \mathbb{Z}_q^\ell)| \ge |C|D^{-t}$. By pigeonhole, some $y \in \mathbb{Z}_q^\ell$ has $|C \cap (S \times \{y\})| \ge \max(1, W q^{-\ell})$, so
  $$H_{\mathrm{eq}}(C) \ge \max\!\left(\frac{D^t q^\ell}{|C|}, 1\right) \implies \frac{\log H_{\mathrm{eq}}(C)}{n} \ge \big((1-\lambda)B + \lambda \log q - \log \Theta\big)_+ - o(1) = \big(B + \lambda \log m - \log \Theta\big)_+ - o(1).$$
- **Upper bound.** Taking $r = \ell$ as an additional depth in the union bound gives $N(S, y) \le O(n + W_0 q^{-\ell})$ for all $(S, y)$, hence
  $$H_{\mathrm{eq}}(C) \le O(n) \max\!\left(\frac{q^\ell}{W_0}, 1\right) \implies \frac{\log H_{\mathrm{eq}}(C)}{n} \le \big(B + \lambda \log m - \log R\big)_+ + o(1).$$
  Now let $R$ increase to capacity as before.

## Fixed list sizes

Set $\lambda=\log_m(T/D)$. For each integer L let $M_n(L)$ be
the largest separated size for which every box $S\times\{y\}$
contains at most L words. Then
$$
 \sup_L\liminf_n M_n(L)^{1/n}=\Theta.
$$
Indeed in the preceding construction with fixed $D<R<\Theta$,
the occupancy of each box has mean at most
$K_0 W_0/q^\ell\le K_0 m(R/T)^n$.
The probability of at least L hits is at most this mean to
power L divided by $L!$, by independence over the prefix words.
For any integer $L>\log(\binom qm q)/\log(T/R)$ a union
bound over the boxes succeeds for all large n. This gives rate
R with fewer than L hits per box. The reverse bound follows
from separation. For this construction alone, any separated
suffix of size $q^p$ works, since a complete suffix identifies
at most one word in a translate.

If $\Theta<T$, even a single finite L suffices to attain the
limiting rate. Choose L using $\log(T/\Theta)$ in the denominator
and then let the attainable R increase to capacity. This does
not require a uniform choice of $K_0$ or starting length across R.
For each y the corresponding prefix fiber obeys
[zero-error list recovery](https://arxiv.org/pdf/2510.07597)
with input lists of size three. The converse problem is to tell
whether the fixed-L optima stabilize. A loss depending on L
that vanishes with L would not imply strictness.
