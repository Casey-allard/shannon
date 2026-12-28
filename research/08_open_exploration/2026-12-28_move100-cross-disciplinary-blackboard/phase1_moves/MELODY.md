# Five notes and a second 49-vertex quotient

[Listen and change notes locally](../checks/melody.html) · [Exact verifier](../checks/melody.py) · [Old screen](../../2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_l_lower/PHASE1_RESULTS.md#L192) · [Old program](../../2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_l_lower/members/c7-l-w5/scripts/block_systems.py#L93)

## The pattern

Casey's musical suggestion gives a direct way to see the [five-column linear example](FRONTIER.md). Use the seven scale degrees of C major, indexed from zero. Musically this identifies notes an octave apart. The error graph uses circular scale steps, irrespective of acoustic distance. A word is a sequence of notes.

Choose any $x,y,z$ and finish with
$$
 (u,v)=A(x,y,z)=(-x-y-3z,-2x-4y-z)\pmod 7.
$$
For example C E G ends in C E, while D F A ends in E E. Moving the three inputs by one moves the fourth note by two and leaves the fifth fixed. Moving **all five** by one instead would leave them confusable. The verifier checks all 58653 pairs of distinct melodies. This reorders the old construction and gives rate $7^{3/5}$.

## The missed case in the original screen

B106 treats fixed-width linear schedules. Here allow an arbitrary joint code over the pairs of ending notes. Its input conflict graph $G$ on $\mathbb F_7^2$ has closed difference set $D=A(\{0,\pm1\}^3)$. The kernel is the independent line spanned by $(-2,-1,1)$. There are **23** closed differences, so degree 22. Since some differences have multiple ternary lifts, do not reuse the unique-shift rules of Move 98 on this graph.

The old program `theta_cayley_abelian` sets `bounds=(0,None)` on the nonedge values of a translation-invariant positive semidefinite kernel. This computes Schrijver $\vartheta'$ with entrywise nonnegativity. Ordinary Lovász $\vartheta$ allows signed nonedge entries. The eight earlier tight lines survive. Their [degree-26 certificate](../../2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w5_qh_cert/README.md) remains valid. The claim that this exhausts ordinary theta equality was incorrect.

Put $T=\vartheta(C_7)$ and $t=T^3/7$. The checker enumerates all 44 independent lines under coordinate permutations, sign changes and nonzero rescaling of generators. The four orbits are disjoint with the following properties.

| Generator | Lines | Degree | Ordinary theta |
|---|---:|---:|---:|
| $(1,0,2)$ | 12 | 20 | $T$ |
| $(1,1,2)$ | 12 | 22 | $t$ |
| $(1,1,3)$ | 12 | 24 | $<5.05$ |
| $(1,2,3)$ | 8 | 26 | $t$ |

For the first row the graph is $C_7\boxtimes K_7$ by the projected ternary differences. Within an orbit the induced maps on the quotients are invertible linear maps. The two tight orbits are inequivalent by degree.

## Exact certificates

For any independent line the ordinary quotient theta is at most $t$. A theta primal on the quotient lifts by sending each standard basis vector to the normalized indicator of its fiber. Trace is unchanged, the objective is multiplied by seven, and the edge constraints hold because the line is independent and all physical edges between fibers project to quotient edges.

For degree 22, use the explicit weights $a_k$ in the verifier, polynomials in $w=2\cos(2\pi/7)$ with $w^3+w^2-2w-1=0$. Define
$$
 f(d)=1+\sum_k a_k\cos(2\pi k\cdot d/7).
$$
All weights are positive and $f(d)=0$ on $D\setminus\{0\}$. The matrix $f(y-x)/(49 f(0))$ is PSD by the cosine Gram formula and has trace one. Its objective is $49/f(0)$. With $a=2\cos(\pi/7)=w^2+w-1$, the verifier checks $a^3 f(0)=(a+2)^3$, giving exactly $49/f(0)=t>5.20$.

For the other inequalities the checker uses a symmetric translation kernel $K$ with diagonal $b$ and value $v_d/2$ at both signs of each representative $d$. Its eigenvalues are $b+\sum_d v_d\cos(2\pi k\cdot d/7)$. All are positive, so $K\succeq (b+\sum_d v_d)J/49$ by the constant eigenspace. The degree-24 kernel vanishes on nonedges. The degree-22 kernel is nonpositive there. Pairing with a trace-one primal thus gives the bound $49b/(b+\sum_d v_d)$ on ordinary theta for degree 24 and on Schrijver theta for degree 22. In particular
$$
 \vartheta'(G)<5.19<5.20<\vartheta(G).
$$
All sign and polynomial checks use integers and a rational isolating interval. The one-power Schrijver gap alone gives no asymptotic gap. Negative kernel entries cannot simply be multiplied across coordinates while preserving the required sign.

## What can be shared between phrases?

Keep the $3m$ input notes unrestricted. If all $v$ notes remain and $u^m$ is replaced by a function of $u^m$ alone of length $k$, then **$k\ge m$**. With the inputs and $v$ confusable the possible differences of $u$ are exactly $\{0,\pm2,\pm3\}$ by enumeration. Every such difference can be realized at any given first $u$ by surjectivity and translation. Thus the graph of the function is an independent set of size $7^m$ in $\overline{C_7}^{\boxtimes m}\boxtimes C_7^{\boxtimes k}$. Its theta bound is $(7/T)^m T^k$. The same holds interchanging $u,v$.

Allowing both endings to interact changes the problem. An arbitrary map $F:(\mathbb F_7^2)^m\to\mathbb F_7^k$ works exactly when its graph is independent in $G^{\boxtimes m}\boxtimes C_7^{\boxtimes k}$. Confusable distinct inputs cannot have identical endings since the kernel is independent. Every edge between endings is realized by some confusable inputs, by the same translation argument. The target is now
$$
 k/m\to \log(49/t)/\log T=3\log7/\log T-3\approx1.867769507 .
$$
This would produce $7^{3m}$ separated words of length $3m+k$ and solve equality. Independently, a quotient code of rate $t$ would solve equality by full-fiber lifting. Neither construction has been obtained. A failed joint encoder cannot establish strictness.

## A localized requirement on every joint encoder

This adapts the [Move 96 partner test](../../2026-12-27_move96-tilted-activity/MIXED_PAIRS.md) to the corrected screen. Let $E=\{\pm(2,3),\pm(3,5)\}$. The normalized degree-22 certificate $K$ above has diagonal one, strictly positive entries on $D$, negative entries exactly on $E$, and zero elsewhere. Write $R_*=49/\operatorname{rowsum}(K)<5.19$. On a prescribed set $I$ of $j$ input positions use $K$. On other input positions use the ordinary unit-diagonal quotient dual $K_0$ of row sum $49/t$. Explicitly, sum the ternary weights $u^{\#\text{nonzero coordinates}}$ over each preimage of $A$, where $u=1/(2\cos(\pi/7))$. Its eigenvalues are products of three nonnegative heptagon eigenvalues and the diagonal is one. On the $k$ outputs use that same unit-diagonal heptagon kernel $I_7+uA_{C_7}$.

For any independent set of $M$ words in $G^{\boxtimes m}\boxtimes C_7^{\boxtimes k}$, count partners satisfying all three conditions.

1. Outputs are confusable and all input differences outside $I$ lie in $D$.
2. Input differences inside $I$ lie in $D\cup E$.
3. A positive **even** number of these differences lie in $E$.

These are precisely the off-diagonal positive entries of the restricted product. Zero exceptions would violate independence. The product is PSD and its constant eigenvector lower-bounds the total sum on the set by $M^2/(R_*^jt^{m-j}T^k)$. Each positive entry is at most one by the unit diagonal. Hence the average number of partners is at least
$$
 \frac{M}{t^m T^k}\left(\frac{t}{R_*}\right)^j-1 .
$$
The same bound holds on every subset with its own size. A target joint encoder has $M=49^m$ and $M/(t^mT^k)=e^{-o(m)}$. It must produce exponentially many such partners on average on every prescribed linear-size block. This also applies to full-fiber quotient codes at rate $t$ with $k=0$. It gives no contradiction on its own.

**Decision.** Test constructions for a joint $F$ that permit these contacts. Before using this as an upper route, derive an incompatible constraint on the same pairs. [Move 97](../../2026-12-27_move97-localized-extraction/AVOIDANCE.md) already demonstrates the danger of assuming cheap deletion.

## Two intervals on a seven-by-seven board

The invertible change
$$
 (a,b)=(u+3v,-3u+v)=(y+z,x-y+z)
$$
puts the closed conflict set in the simple form
$$
 |\Delta a|_7\le 2,\qquad |\Delta a|_7+|\Delta b|_7\le3,
$$
where $|x|_7$ is the circular distance to zero. Indeed $y+z=0$ allows all seven values of $x-y+z$, sums $\pm1$ allow the five values of distance at most two and sums $\pm2$ allow three. The four exceptional offsets become precisely $(\pm3,\pm3)$ with independent signs. The checker verifies all entries.

Every independent set in $G^{\boxtimes m}$ is therefore the graph of a function $b=g(a)$ on **some subset** of the $7^m$ possible first strings. Two words with equal first strings would conflict regardless of their second strings. A quotient equality construction needs $t^{m-o(m)}$ first strings. For each distinct pair at least one site must satisfy one of these tests.

| First-coordinate gap | Required second-coordinate gap |
|---|---|
| 3 | Any |
| 2 | At least 2 |
| 1 | 3 |
| 0 | Impossible |

This formulation has a concrete obstruction to using an independent linear rule at each site. For every slope $\lambda$ either gap one or gap two still conflicts under $b=\lambda a$ (if $|\lambda|_7=3$ then $|2\lambda|_7=1$). On each site keep one such forbidden nonzero gap. These retained edges form a relabeled heptagon, so even site-dependent affine slopes allow at most $T^m$ first strings, below $t^m$. A cross-site map must coordinate the two kinds of gap. The localized theorem requires exponentially many partners on average whose only separating sites are an even positive number of double threes in any prescribed linear-size block. This specifies the simultaneous test for a new construction.

In fact **arbitrary separate functions** $b_i=g_i(a_i)$ allow at most $5^m$ first strings. The checker translates one point to zero and tests the remaining possibilities to verify $\alpha(G)=4$. Each seven-point graph of a function therefore contains two disjoint edges. Otherwise a pairwise intersecting edge family is contained in a star or triangle, leaving an independent set of at least five. Cover the seven vertices by those two edges and three singletons. Taking products of the five cliques gives the bound even on a restricted domain (extend each partial function arbitrarily). This closes the coordinatewise nonlinear case too.
