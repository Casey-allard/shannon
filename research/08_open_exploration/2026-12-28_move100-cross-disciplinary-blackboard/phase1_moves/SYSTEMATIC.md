# A construction target with the word count built in

B104 rules out two diffuse sampling recipes. Instead use **every** input $x\in Q^m$ and append a deterministic output $f(x)\in Q^k$. This transfers the covering argument of [RECORD](RECORD.md) to [local spaces](LOCAL_CHECKS.md). It gives an exact test for attaining the endpoint in the sublinear maximum rank model. The model itself is sufficient for equality. Its necessity for unrestricted physical equality is unknown.

Write $t=T^3/7$ and $N=m+k$. The target is
$$
 k/m\to \log(49)/\log(t)-1=1.35600096\ldots .
$$
The graph support has size $49^m$ automatically. For each $d\ne0$ with ternary preimage at every site and every $x$, test whether $f(x+d)-f(x)$ also has ternary preimages throughout. If yes require a common functional in $V_x\cap V_{x+d}$ nonzero on the concatenated shift. Maximum dimension $o(m)$ suffices. Thus each input has an explicit list of differences to cover. In the two-check case compute the unresolved components before choosing their second normals.

## No asymptotic loss for local spaces

Suppose some support $S\subseteq Q^m$ of size $s$ works with maximum rank $r$. Translates of $S$ with transported spaces cover the whole input in at most
$$
 C=\lceil(1+m\log49)49^m/s\rceil
$$
copies since each step can cover at least $s/49^m$ of the remainder by averaging. Assign inputs to their first copy. Use a second support of size at least $C$ in $Q^k$ of maximum rank $u$ to label the copies injectively, and let $f$ return this label. Direct sums of input and output spaces of dimension at most $r+u$ work. Equal labels use the input checks and distinct confusable labels use the output checks. The argument also preserves the shared-space class. It need not preserve a fixed two-check budget.

For a sequence with $s=t^{m-o(m)}$ and $r=o(m)$ we may first take Cartesian powers of each individual support with direct sums of checks. More explicitly, for one base length $l$ of size $s_0>1$ and rank $r_0$, take $m=jl$, $s=s_0^j$ and $k=l\lceil\log C/\log s_0\rceil$. As $j$ grows the ratio tends to $l\log49/\log s_0-1$, with final rank density at most $r_0/l$. Now increase the base length. This use of products charges every check as required by B56. Conversely a systematic solution lifts to at least $49^m7^{N-o(m)}$ words of length $3N$. The cover proves equivalence, without furnishing the base supports.

## Midpoint test for a proposed nonlinear construction

Over $\mathbb F_7$ suppose $f$ has total degree at most two. With shared checks, at **every** center $a$ replace $f$ by the linear map $Df_a$. Every difference $(d,Df_a d)$ occurs between the original inputs $a-d/2,a+d/2$. The same shared checks therefore work. This is exact at the original length.

The same conclusion holds for local spaces that are graphs of an affine matrix pencil over common pivots. In fixed dual coordinates let
$$
 V_x=\{(z,A(x)z): z\in\mathbb F_7^r\},\qquad A(x)=A_0+\sum_i x_i A_i.
$$
Any vector common to the two endpoint spaces has the same pivot $z$ and belongs to $V_a$ by averaging. Thus **one** space $V_a$ works on the entire derivative graph. This includes a fixed $h$ and a varying affine $b(x)$ independent of $h$ everywhere. Indeed the affine image of $b$ modulo $h$ avoids zero, so there is a linear functional on that quotient taking constant value one there. Use it and a pivot for $h$, subtracting the $h$ component of $b(x)$. No assertion about arbitrary piecewise choices follows. Equivalently the derivative lift is a linear physical code of dimension $2m+N-r$. This reduction does not assume any historical numerical ceiling on linear codes.

## Next experiment on paper

Keep the input count. For quadratic $f(x)=B(x,x)+Ax$ with $B$ symmetric bilinear, hold a difference $d$ fixed. Its full list of suffix differences is the affine space
$$
 Ad+2B(\mathbb F_7^{2m},d).
$$
Intersect this list with confusable outputs and the first-check equation. Each resulting value forces equality of projective second normals modulo $h$ between **every** pair $a\pm d/2$ on that affine fiber of centers. Propagate these equalities for several $d$ at once. Determine whether they force a common check on a derivative graph, or construct a pencil of differences whose disconnected classes admit genuinely nonlinear normal choices. A zero concatenated shift is an immediate failure. For a candidate report the ratio, the surviving classes and the detecting normal for each. Use the [short-cycle test](CYCLES.md) if claiming an advantage over shared sublinear rank. A shared solution meeting the target is sufficient.

## Counting centers instead of components

For quadratic outputs with a common $h$ and arbitrary second checks, identify components $D$ with their input sets. Let $M_D$ be the set of midpoints of their unresolved edges and $e_D$ the number of these unordered edges. Either may vanish. For any subcollection $\mathcal A$, **some derivative graph** admits shared checks of rank at most
$$
 1+\left\lfloor \frac{\sum_{D\in\mathcal A}|M_D|}{49^m}
 +\log_7\left(1+\frac{\sum_{D\notin\mathcal A}e_D}{49^m}\right)+1\right\rfloor .
$$
Indeed at center $a$ any unresolved difference in the linear graph is witnessed by an original unresolved edge centered at $a$. Include $h$ and each $b_D$ with $D\in\mathcal A$ and $a\in M_D$. For the other $q_a$ edges at that center, their shifts are all nonzero. Take $\lceil\log_7(1+q_a)\rceil$ random rows. The expected number missed is less than one. Average the rank budget over centers and use concavity of the logarithm. All translates of each difference in the derivative graph have identical shifts, so this pays only once per centered edge.

In particular, affine components have $M_D\subseteq D$ and the check of the unique component containing $a$ works with $h$ at every center. More generally it suffices that $\sum_{D\in\mathcal A}|D+D|=o(m)49^m$ and $\sum_{D\notin\mathcal A}e_D=e^{o(m)}49^m$ or smaller. The partition may be optimized. Components containing many vertices but very few unresolved edges are cheap in the second sum. This controls shared rank on a **new** support with exactly the same size. B105 charges all original products.

For a normalized quadratic choice of second normals modulo $h$, write $b(x)=b_0+Lx+P(x,x)$ in a fixed affine chart, with $P$ symmetric bilinear. At center $a$ every unresolved difference belongs to $\ker Db_a$ since the endpoint normals agree. Its detector is $b(a)+P(d,d)/4$ modulo $h$. Thus either nullity $o(m)$ at one center (random rows as above), or span dimension $o(m)$ for the values of $P(d,d)$ on that kernel at one center, suffices for shared sublinear rank. The projective normalization is an assumption in this last test only. The midpoint count does not require any common chart.

**Finite sanity check.** For $m=k=1$, take $f(x,y)=(2x,2y+x^2)$. Read input shift first and output shift second. At 35 centers there are two oriented unresolved differences, at 14 centers there are four. The [letter check](../checks/council.py) replays every difference. Rank two consumes the entire fiber here. The ratio one is therefore no asymptotic witness.
