# How much precision is needed to detect a genuinely confusable pair?

Fix $0<a<1$ and define $M_n^\varepsilon(a)$ using just the observer inequalities $L_C(y)\le1+\varepsilon_n$ for all $y$. Here $C$ is a subset of the ambient words and a separate zero-error test is **absent**. The exact inequalities at $\varepsilon_n=0$ already imply physical independence. Write $B=7/(1+2a)$. There are two regimes with provable answers.

* If $0<\varepsilon_n\le1$ and $\log(1/\varepsilon_n)=o(n)$, the limiting rate is exactly $B$, even when $B>\Theta(C_7)$.
* If $\varepsilon_n\le a^{n-o(n)}$, the limiting rate equals the exact-constraint rate $\min(\Theta(C_7),B)$.

At $a=1/2$ the distinction can already occur for an **exponentially shrinking** tolerance. With $\varepsilon_n=(99/100)^n$ there exist sets of lower limiting rate at least $10/3>\vartheta(C_7)$ that satisfy the toleranced inequalities. Consequently these sets necessarily contain indistinguishable pairs at large lengths. Their off-set readings still obey $L_C(y)\le1$ for every $y\notin C$. This example describes the particular weighted relaxation. The bitwise physical criterion detects every confusable pair exactly. [Fixed-weight theorem](../cycle5_collective/README.md) · [Physical XOR criterion](../../primal/cycle3_bits/README.md)

## Random selection at the fractional rate

Take any $1<R_0<B$ and retain each ambient word independently with probability $p=(R_0/7)^n$. Each observer has expected total load $(R_0/B)^n$. Choose a fixed small $\delta>0$ such that

$$p\sum_{j\le\delta n}\binom nj6^j=o(1).$$

This is possible since $R_0<7$. The expected number of distinct selected pairs within ordinary Hamming distance $\delta n$ is $o(R_0^n)$. Delete one endpoint per such pair. With probability tending to one this costs $o(R_0^n)$ of the original $(1+o(1))R_0^n$ words. At every observer there is now at most one word at ordinary distance at most $\delta n/2$.

Before deletion, consider the light sum at an arbitrary observer, consisting only of words farther than $\delta n/2$. Each individual term lies in $[0,b_n]$ with $b_n=a^{\delta n/2}$, and its total mean is at most $(R_0/B)^n$. Independence and convexity give

$$\mathbb E e^{S_{\rm light}/b_n}\le \exp[(e-1)(R_0/B)^n/b_n].$$

For any $0<\nu<\min(\log(B/R_0),(\delta/2)\log(1/a))$, Markov's inequality at threshold $e^{-\nu n}$ gives a tail probability at most $\exp[-e^{-\nu n}/(2b_n)]$ at large $n$. This beats the $7^n$-observer union bound. Deletion preserves all light upper bounds. The one possible heavy term is at most one at a selected word and at most $a$ elsewhere. Thus $L\le1+e^{-\nu n}$ everywhere and $L<1$ off the set for large $n$. Every subexponentially vanishing tolerance eventually exceeds this error. Summing all toleranced inequalities shows $M_n^\varepsilon(a)\le(1+\varepsilon_n)B^n$, giving the first limit.

For the explicit example set $R_0=10/3$, $a=1/2$, $\delta=1/16$. The Hamming ball volume is at most $(1+6/16)^n16^{n/16}$ by the binomial generating function. The required pair estimate follows from $16[(10/21)(11/8)]^{16}<1$. The light mean base is $20/21<99/100$, while $2(99/100)^{32}>1$. These exact inequalities give both strict margins for the threshold $(99/100)^n$.

## Precision at the physical scale

If a toleranced code contains a confusable pair at Hamming distance $h$, the reading at either member is at least $1+a^h$. Fix $n-\ell$ input letters in a largest fiber. When $a^\ell>\varepsilon_n$, its suffix projection must be physically independent, giving

$$M_n^\varepsilon(a)\le7^{n-\ell}\alpha(C_7^{\boxtimes\ell}).$$

For the second regime choose $\ell=n-o(n)$ with strict slack. Combine with the summed-load bound and use the exact quiet codes for the reverse lower estimate. In the stronger pointwise regime $\varepsilon_n<a^n$, the original set already is physically independent before slicing. For rational $a=u/v$ in lowest terms, the stricter tolerance $\varepsilon_n<v^{-n}$ makes the finite inequalities exactly equivalent to the original ones, because every load is an integral multiple of $v^{-n}$. With a separate hard physical test imposed from the start, the fixed-weight capacity law already gives the exact rate for bounded nonnegative tolerances by the same two upper bounds.
