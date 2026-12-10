# The transition when the observer weight approaches one

Let $M_n(a)$ be the maximum size of a set of heptagon words with load at most one at every observer. A word contributes zero unless all coordinates equal or neighbor the observer, in which case its weight is $a^h$, where $h$ is the number of unequal coordinates. For $a>0$ these constraints imply physical independence by evaluating them at each selected word. Write $H=C_7^2$ for the graph on seven letters joining distinct letters at circular distance one or two. This is the **ordinary graph square**, isomorphic to $\overline{C_7}$ by a multiplication of residues. Superscripts $\boxtimes n$ denote strong powers.

Fix a sequence $a_n=e^{-c_n/n}\to1$ with $c_n\ge0$. There are two different limiting laws.

| Scaling | Limit of $M_n(a_n)^{1/n}$ |
| --- | --- |
| $c_n\le\log2+o(1)$ | $\Theta(H)$, at most $1+\sec(\pi/7)<2.110$ |
| $c_n\to\infty$ | $7/3$ |

At a fixed intermediate value $c=200$ the lower limit is already at least $17/8>\Theta(H)$. The full function at fixed $c>\log2$ is open here. These statements concern the weighted problem. The unrestricted heptagon capacity occurs on a different part of its fixed-weight curve. [Fixed-weight phase law](../cycle5_collective/README.md)

## Small exponent and finite list sizes

A single raw list at an observer consists of the words in its radius-one product neighborhood. A pair lies in a common raw list precisely when their circular distance in every coordinate is at most two. Therefore $M_n(1)=\alpha(H^{\boxtimes n})$. These disjoint-neighborhood codes are feasible for every $a_n\le1$.

Fix $n-\ell$ letters in a largest fiber of a feasible code. The fiber has size at least $M/7^{n-\ell}$. If two of its projected words share an observer on the other $\ell$ coordinates, extend that observer by the common fixed letters. The load is at least $2a_n^{\ell}$. Thus whenever $c_n\ell/n<\log2$,

$$M_n(a_n)\le7^{n-\ell}\alpha(H^{\boxtimes\ell}).$$

If $c_n\le\log2+o(1)$ we can take $\ell=n-o(n)$ with strict inequality, including when $c_n=\log2$. Taking roots proves the first row. For $c_n\to c>\log2$, take $\ell/n\to z=(\log2)/c$ from the feasible side. This gives the upper limit bound $\min(7/3,7^{1-z}\Theta(H)^z)$. More generally, replacing $2$ by an integer $L\ge2$ bounds every raw list in the projected slice by $L-1$ whenever $c_n\ell/n<\log L$.

## Large exponent through random selection

Fix $1<R<R_0<7/3$. Retain each of the $7^n$ ambient words independently with probability $p=(R_0/7)^n$. Its expected size is $R_0^n$. Each raw list has $3^n$ potential words. A union bound over observers and choices of $K$ words bounds the probability of any list of size at least $K$ by $[7(3R_0/7)^K]^n$. Choose a fixed $K$ making this decay.

Let $s(x,x')$ count physically distinguishing positions. For each $x$ there are at most

$$\sum_{j\le\gamma n}\binom nj4^j3^{n-j}$$

possible $x'$ with $s(x,x')\le\gamma n$. The expected number of distinct selected unordered close pairs divided by the expected code size is at most $p/2$ times this display. For sufficiently small fixed $\gamma>0$ it tends to zero exponentially since $3R_0/7<1$. Concentration of the size and Markov's inequality give a selection of size $(1-o(1))R_0^n$ with $o(R_0^n)$ close pairs and all raw lists smaller than $K$. Remove one endpoint of each remaining close pair. The surviving set has size above $R^n$ for large $n$ and minimum physical separator count greater than $\gamma n$.

At an observer with at least two surviving words, every distinguishing position of a visible pair forces **opposite** nonzero offsets. Every contributing word there therefore has at least $\gamma n$ unequal coordinates. The total load is at most $K e^{-\gamma c_n}\le1$ for large $n$. Zero and single hits already obey the constraint. This works at every sufficiently large dimension. Summing all load constraints gives $M_n(a_n)\le[7/(1+2a_n)]^n$ and proves the second row.

For an explicit fixed exponent take $R_0=17/8$, $q=3R_0/7=51/56$, $\gamma=1/64$, and $K=22$. We have $7q^{22}<1$. The close-pair ratio is at most a polynomial in $n$ times $[q\,256^{1/64}]^n$, using $64e\cdot(4/3)<256$. Here $256q^{64}<1$. Finally $e^{200/64}>22$ by its Taylor sum through degree seven. Thus these same codes are feasible at $c_n=200$. They have lower limiting rate at least $17/8$, while $\Theta(H)\le1+\sec(\pi/7)<19/9<17/8$.

Elias's zero-error list-decoding theorem is a precedent for approaching a channel's feedback rate as the permitted list size increases. The additional quantities here are a uniform positive fraction of truly distinguishing positions and the weights of *each* compatible word. They are used explicitly in the random-selection argument, independently checked by the archive and converse desks. [Elias, *Zero error capacity under list decoding*](https://doi.org/10.1109/18.21233)

[Exact checks of the rational estimates](check_faces.py) · [Directional observations with the same row sum](DIRECTIONAL.md)
