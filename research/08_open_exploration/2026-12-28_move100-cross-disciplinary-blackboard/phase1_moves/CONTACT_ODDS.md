# When local rerouting must fail

[Vacancies](VACANCIES.md) gave a necessary cut size if the net gain survives reoptimization. Here we show why trying to **find a cheap cut alone** is poorly targeted. In a suitable family approaching theta even the shortest paths block a larger fraction than the net comparison requires. Conversely we exhibit pure heptagon packings with the maximum possible blockage in every orientation whose entire size can be beaten by reoptimizing the two outputs of the split.

The change from [prescribed chords](SUPPORTS.md) and [record matchings](RECORD.md) is to split both endpoint classes according to *the actual missing rectangle of contacts*. We pay explicitly to implement those changes on an ordinary channel. Neither typicality of a fixed cut nor the [extraction of an additive subcode](../G162.md#deletion-test) is assumed.

## Two settings and the conclusion

Use $T=\vartheta(C_7)$, $s=\sqrt5$, $q=\cos(\pi/7)$ and
$$
 g_2=2q-1,\qquad g_3=2q(1-g_2).
$$
At site i join occurrences if their only separator is i. In the uniform setting give each word mass $1/M$. In the weighted setting normalize the specified weights to total mass one.

1. If ordinary codes have $\log M=n\log T-o(n)$, we can **keep every message** and replace $o(n)$ coordinates by $o(n)$ ordinary heptagon coordinates in total. At all untouched sites simultaneously, each letter has mass $1/7+o(1)$. For two labels at distance d equal to 2 or 3, take any subsets of their layers with no contact across them. Their fractions p and z **within their respective layers** satisfy
$$
 \boxed{g_d^2 pz\le (1-p)(1-z)+o(1).} \tag{1}
$$
2. Under equality there also exist globally maximizing **weighted** packings with the same conclusions on every main site. Here the relative gain over reoptimizing the pentagon and ordinary packing together is at least $1-(1+s)/T-o(1)$. See below for the auxiliary cost and the exact quantifiers.

In either setting every rotation at every such site has a minimum vertex cut of mass at least
$$
 \boxed{\frac{2g_3^2g_2}{7(1+g_3^2g_2)}-o(1)>0.02647-o(1)}. \tag{2}
$$
This already holds for paths with just three edges. The comparison threshold $1-(1+s)/T$ is below 0.02460. The first setting does not assert maximality after the coordinate changes. The second does not assert that every ordinary maximum code is regular.

## Local test and missing rectangles

Take unit vectors $v_a$ with Gram $I+(2q)^{-1}A(C_7)$ and a common unit handle h along their sum, so $\langle h,v_a\rangle=1/\sqrt T$. The Gram has rank five by cycle Fourier diagonalization. For each a, the basis consisting of $v_a$ and its four separated labels has Gram $1\oplus(I+(2q)^{-1}A(P_4))$, positive definite since $2\cos(\pi/5)<2q$. Let $d_{ab}$ be dual to $v_b$ in this basis. Solving the path system with right side all ones gives $(g_2,g_3,g_3,g_2)$, hence $\sqrt T\langle h,d_{ab}\rangle=g_d$.

A test partitions the seven letters into at most nine classes by refining occurrences within letters. Assign unit vectors to the classes, requiring orthogonality on the class pairs carrying contacts. The score of a class vector v is $T|\langle h,v\rangle|^2$. The baseline score is 1. We will justify the following limit condition for each setting. No such test of positive scores can have a strictly positive mean **log score** in a subsequential limit of the class masses.

First take two whole letters a,b at separating distance. Before normalization perturb their vectors to
$$
 v_a+\lambda d_{ab},\quad v_b-\frac{\lambda}{1+\lambda D}d_{ba},
 \quad D=\langle d_{ab},d_{ba}\rangle .
$$
Their inner product stays zero, and so do all required zeros against unchanged letters by duality. At zero the derivative of mean log score is $2g_d$ times the mass difference. Either sign is allowed, so the limiting masses agree. The distance-two edges connect the seven labels.

Now split a into groups 1,2 and b likewise with no contact in cell (1,1). In the limit take row masses $(p,1-p)$ and column masses $(z,1-z)$ within the layers. Use arbitrary fixed real numbers $f_i,k_j$ and a fresh unit vector e perpendicular to the original space. Before normalization take
$$
 v_a+\lambda u_i d_{ab}+\sqrt\lambda f_i e,\qquad
 v_b+\lambda w_j d_{ba}+\sqrt\lambda k_j e .
$$
For the three other cells require $u_i+w_j+\lambda D u_iw_j=-f_i k_j$. Set $u_2=0$, $w_j=-f_2 k_j$, $u_1=(-f_1 k_2-w_2)/(1+\lambda D w_2)$. These are bounded near zero and ensure the required zeros exactly. No same-letter pair is a contact. Signs on unconstrained inner products are immaterial.

Let $\pi$ be the signed table with entries $(0,p;z,1-p-z)$. Its marginals are the prescribed fractions. Differentiating at $0+$ after normalization, seven times the mean log derivative is
$$
 -2g_d\sum_{ij}\pi_{ij} f_i k_j-\mathbb E f^2-\mathbb E k^2 .
$$
Indeed the squared norms have derivatives $f_i^2,k_j^2$ and the handle terms use the dual coefficients. The table just sums the three equations at zero. Taking the centered, standardized indicators of group 1 gives the mixed term before multiplication by $-2g_d$ equal to $-\sqrt{pz/((1-p)(1-z))}$. Nonpositivity proves (1). For boundary masses, use the unstandardized centered indicators with arbitrary scalings. Nonpositivity requires $g_d^2p^2z^2\le p(1-p)z(1-z)$, which gives the same conclusion including zero fractions. Compactness of the class mass simplex gives uniformity by taking a subsequence of any alleged violations.

## Why the local test is compulsory

**Uniform version.** Permit a temporary graph alphabet at a processed site. Its vertices are the classes of the chosen test. Declare distinct classes separated precisely when there is a current contact between them. At untouched sites compute contacts using all current alphabets. The new code is still separated. Every pair losing its sole separator was a contact, so that separator was explicitly kept. All other pairs have another separator. Within a class the old symbol was constant.

Write $\Delta=n\log T-\log M$. Whenever an untouched site admits a test of mean log score above $\eta=\sqrt{(\Delta+1)/n}$, apply it and keep its vectors permanently. At every stage the tensor vectors of distinct words are orthogonal by separation, with the single product handle of all sites. Bessel gives $\sum_x T^{-n}\prod_i\mathrm{score}_i(x)\le1$. Jensen bounds the sum of mean log scores by $\Delta$. Hence at most $\Delta/\eta=o(n)$ sites change. At termination the limit condition holds on every untouched site. To realize any processed alphabet, use one heptagon coordinate per unordered separated class pair. Give its endpoints 0 and 2 and everyone else 1. This realizes exactly the separation relation with at most 36 coordinates, even if two classes encode identically. Thus all current contacts on the untouched sites survive in the final ordinary code. The same realization principle appears in [Odds](ODDS.md).

**Weighted version.** Under $\Theta(C_7)=T$, fix $1<t<T$ and $\epsilon>0$. For $0\le n\le L$ ordinary sites allow k additional graph alphabets of at most nine vertices each. At each additional site give unit vectors orthogonal on separated symbols and a unit handle. A word has weight equal to the product of squared handle overlaps on the additional sites. Maximize
$$
 \frac{M}{t^n e^{\epsilon k}}
$$
where M is the total weight of a separated code, now not its cardinality. Bessel gives $M\le T^n$. Hence the value 1 at zero length bounds the relevant k for fixed L, and a maximum exists by compactness of finite Gram matrices. Also $M\le 9^k A_n$ by fixing the extra symbols. Comparing to an ordinary maximum at L,
$$
 (L-n)\log(T/t)+\epsilon k\le L\log T-\log A_L=o(L).
$$
For each fixed parameter pair let L be sufficiently large, then take a diagonal sequence with $t\uparrow T$, $\epsilon\downarrow0$, $n\to\infty$, $k=o(n)$. The largest ordinary fiber has at least $M/9^k=T^{n-o(n)}$ words. No contact claim is made for that fiber.

Moving one ordinary site into a new auxiliary alphabet by a test multiplies the objective by $t e^{-\epsilon}/T$ times the mean score under the current normalized weights. Thus the mean is at most $Te^\epsilon/t$ and Jensen gives the limit condition. The optimum permits all rearrangements on the fixed residual weighted graph H, so $M=a_7$ in [Vacancies](VACANCIES.md) with weighted independence throughout. Removing a site or replacing it by a pentagon with constant squared overlap $1/s$ gives
$$
 a\le M/t,\qquad a_5\le s e^\epsilon M/t .
$$
For the pentagon use the same cycle Gram construction with 5 in place of 7. These comparisons hold on **the same H**, for every main site. No assumption of convergence of consecutive independence ratios was made.

## From expansion to disjoint paths

Use the cyclic order A,X,T',Y,B,L,R. Consider only the directed paths A to Y to X to B, moving distances 3,2,3. Normalize each layer to size one and pass to a limit of cut fractions. Let e be the deleted fraction of A and d that of Y. Let p be the fraction of Y still present and reachable directly from a remaining A. The surviving A has no contact to the remaining unreachable Y. With $r=g_3^2$, (1) gives
$$
 p+d\ge F(e)=\frac{r(1-e)}{e+r(1-e)}.
$$
The same holds from B backwards to X with reachable fraction z. There can be no contact between the two reachable parts, hence $g_2^2 pz\le(1-p)(1-z)$.

If $p\ge0.3$, then $e+d\ge F(p)$. Indeed F is a decreasing convex involution with $|F'(F(p))|\ge1$ for $p\ge g_3/(1+g_3)$. For $e<F(p)$ use the tangent there and for $e\ge F(p)$ the bound is immediate. If $p<0.3$, use the same estimate with 0.3, giving more than 0.22, already above the target in layer units. Likewise for z. Otherwise write $x=p/(1-p)$, $y=z/(1-z)$. Then $xy\le1/g_2^2$ and the total deleted in layer units is at least
$$
 \frac r{x+r}+\frac r{y+r}\ge\frac{2rg_2}{1+rg_2}.
$$
Increase the variables until the product constraint is tight. At fixed product $1/g_2^2>r^2$ the sum increases with $x+y$, hence is smallest at equality. Dividing by seven proves (2), by compactness also for varying cuts. Vertex-capacitated flow gives the corresponding path packing, integral on unit occurrences. [Exact arithmetic](../checks/contact_odds.py) checks the comparisons.

## Falsification and next implication

The [checker](../checks/contact_odds.py) constructs a linear five-site code of 343 words. For each site and each target layer at distance two or three a translation gives a perfect matching of exclusive contacts. Thus even (1) holds with the stronger coefficient 1. Every orientation has $M/7$ disjoint three-edge paths by composing the matchings. This persists in powers. Yet for five copies, removing **any** coordinate leaves 24 sites where the ordinary and pentagon outputs together can hold at least $3\cdot108^6>343^5$ by a complete rearrangement. This control is not a maximum code. It separates a statement about every cut from one about global optimality.

The [Gemini audit](../G163.md#adjudication) gives a different obstruction on an arbitrary residual graph. The live test is to use the same weighted optimizing family and force extra occupancy in the shared vacancies. Specifically if the four retained layers plus the common free set of the two anchors can exceed $(s/T+o(1))M$ by a fixed fraction in one orientation, the weighted comparison fails and equality is impossible. Conversely the net gain alone is only necessary. Neither the cut coefficient nor the linear example proves strictness.
