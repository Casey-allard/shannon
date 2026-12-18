# Most words at the verified rate have exponentially many partners with few separators

For $x,y\in\mathbb Z_7^n$, write $s(x,y)$ for the number of positions at which the two letters are physically distinguishable. This is the population count of the bitwise separation mask. A small value permits the words to differ by one step at many other coordinates. Put $\alpha_n=\alpha(C_7^{\boxtimes n})$.

For every sufficiently long physical code $C$ with $|C|\ge3.25884^n$, all but a fraction at most $\exp(-0.0008n+o(n))$ of its words have **at least $\exp(0.0005n)$ other codewords** with $s(x,y)\le n/200$. This statement counts actual partners of typical physical codewords. It is compatible with a strictly positive minimum separator fraction smaller than $1/200$. [Construction with positive separation and uniform projections](ROBUST_CODES.md)

## Finite packing and counting inequalities

For $0\le t\le n$ let $E_t$ consist of the vectors in $\{0,2,4\}^n$ of Hamming weight at most $t$. Its size is $V_t=\sum_{i=0}^t\binom ni2^i$. Every translate of $E_t$ is independent because the three letters are mutually distinguishable. Given a set $D$ with $s(x,y)>2t$ for all distinct $x,y\in D$, replace each $x$ by $x+E_t$. Perturbing one word at up to $t$ positions and the other at up to $t$ leaves at least one of their distinguishing positions intact. The new words are distinct and independent, giving

$$|D|V_t\le\alpha_n.$$

In an arbitrary physical code $C$, join distinct words with $s(x,y)\le2t$. Every independent set of this auxiliary graph has size at most $\alpha_n/V_t$. Its vertices whose **closed** neighborhood has size at most $K$ induce a graph of maximum degree at most $K-1$. Greedy independent-set selection gives

$$\frac{|\{x\in C:|\{y\in C:s(x,y)\le2t\}|\le K\}|}{|C|}\le \frac{K\alpha_n}{|C|V_t}.$$

There is a pointwise variant for an arbitrary observer $x$ in the ambient space. Remove from $C$ all words with $s(x,c)\le t$ and insert $x+E_t$. Every retained word still distinguishes from every inserted word. Hence

$$|\{c\in C:s(x,c)\le t\}|\ \ge\ V_t-(\alpha_n-|C|).$$

For an exact maximizing code this lower bound is $V_t$ at **every** observer. At $t=0$ it says every observer is confusable with some codeword. At a codeword with $t=1$ it gives at least $2n$ other words with exactly one distinguishing position. The earlier puncturing argument controls partners for each fixed set of erased positions. Allowing the positions to vary across partners gives the binomial factor here. [Earlier fixed-erasure and noise estimates](../cycle3_deformation/ROBUST_SECTIONS.md) · [Private-coordinate counts](../cycle3_pointed_flow/ENTROPY_AND_PRIVATE_PAIRS.md)

## Numerical consequence at the actual lower rate

Set $t=\lfloor n/400\rfloor$, $p=1/400$, $R=3.25884$, and $T=\vartheta(C_7)$. Then $\log V_t/n=h(p)+p\log2+o(1)$, where $h(p)=-p\log p-(1-p)\log(1-p)$. The bound $\alpha_n\le T^n$ and the code size hypothesis give an exponential margin

$$h(p)+p\log2-\log(T/R)>0.0013.$$

For an exact check take $T_0=3317668/10^6>T$, using the [verified upper bound](../../../../../README.md). With $R=325884/10^5$ one has $2\cdot400^{400}(9987R)^{400}>399^{399}(10000T_0)^{400}$. Clearing denominators reduces this to the integer comparison below. Taking logarithms gives the claimed margin since $\log(10000/9987)>0.0013$.

```python
assert 2 * 400**400 * (9987*325884*10)**400 > 399**399 * (10000*3317668)**400
```

Choose $K=1+\lceil\exp(0.0005n)\rceil$ in the finite inequality. The additional one accounts for the word itself. This proves the stated exceptional-fraction bound. More generally, along codes with $(\log\alpha_n-\log|C|)/n\to0$, every fixed positive separator fraction already allows exponentially many partners at almost every word. Determining whether these partners force an unavoidable joint loss when sections are glued is open.
