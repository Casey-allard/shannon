# Which weights give the same three-coordinate packing problem?

Let $l$ and $u$ be the positive roots of $l^2+4l^3=1$ and $2u^2+2u^3=1$, respectively. They are approximately $0.556693095$ and $0.565197717$. The **entire family** of quiet three-coordinate codes is the same at every weight in $(l,u]$, including $9/16$. Consequently the exact finite maximum found at $9/16$ holds on this interval. [Finite maximum and certificate](RATIONAL_TEST.md)

Fix an independent code and an observer away from the code. Its visible words have one, two or three nonzero offsets. Write their counts as $c_1,c_2,c_3$. Their disjoint sign faces in the three-dimensional binary cube have a total of $4c_1+2c_2+c_3\le8$ corners. The observer reading is the polynomial $f_c(a)=c_1a+c_2a^2+c_3a^3$. At a selected word the reading is exactly one for all $a>0$. Any physically confusable selected pair violates quietness at all positive weights.

Among the possible triples of nonnegative counts, the only polynomial that crosses one between $556/1000$ and $557/1000$ has counts $(0,1,4)$. The only crossing from $565/1000$ to $566/1000$ is $(0,2,2)$. No other crossings occur between $556/1000$ and $566/1000$. The exact integer check below evaluates both endpoints, using monotonicity to exhaust the interval. At $l$ the lower polynomial is still permitted, and at $u$ the upper polynomial is still permitted. This explains the open and closed ends of the interval of guaranteed equivalence. The maximum may also stay equal outside it.

~~~python
from itertools import product

def scaled(counts, p):
    return sum(c * p**h * 1000**(3-h)
               for h, c in enumerate(counts, 1))

crossings = []
for c in product(range(3), range(5), range(9)):
    if 4*c[0] + 2*c[1] + c[2] > 8:
        continue
    if scaled(c, 556) <= 1000**3 <= scaled(c, 566):
        crossings.append(c)
assert crossings == [(0, 1, 4), (0, 2, 2)]
assert scaled((0, 1, 4), 556) < 1000**3 < scaled((0, 1, 4), 557)
assert scaled((0, 2, 2), 565) < 1000**3 < scaled((0, 2, 2), 566)
~~~

More generally at each finite dimension $n$, a change in the feasible family inside $(1/2,1)$ can occur only at an algebraic irrational weight. At a non-codeword observer the boundary equation is $\sum_{h=1}^n c_h a^h-1=0$ for nonnegative integers $c_h$. The rational-root theorem forces the numerator of a positive rational root in lowest terms to be one. No unit fraction lies strictly between one half and one. The simultaneous test has only finitely many words and observers. This observation permits exact local comparisons at any rational test weight. It gives no interval uniform in dimension.
