# Time shifts and cyclic changes of pitch order

The [aligned library](OCEAN_AUDIT.md) allowed four images under its specific isometry. Here we keep all 1,352 physical choices and drop the common alignment assumption in two different ways. Both concern the actual zero-error channel. In particular no decoder gets a timing hint.

## One moving phrase in each bar

Partition the transmission into common disjoint intervals of arbitrary lengths. A message can leave a bar free or fix exactly five consecutive sites in it, choosing both the starting position and the word separately for each message. For a separated partial family let $b(w)$ count occupied bars. Then
$$
 \sum_w 380.549^{-b(w)}\le1 .
$$
This gives a ceiling below 3.281574 for the filling construction, even with arbitrary correlations between bars.

Use the [flow](../data/ocean_flow.txt). Each little-endian five-digit output indexes an edge from its first four digits to its last four. At each node the total incoming and outgoing integer weights agree. Start with the normalized outgoing masses and choose each transition proportional to its weight. By induction every successive five-note window has exactly the same law. Zero-mass nodes are never visited. The [checker](../checks/ocean_phases.py) finds total mass 38,054,810,642 and minimum box mass 99,999,998. The ratio is below 380.549. We found the flow by imposing balance on the box-cover LP and routing rounding imbalances along four-step paths.

Draw a separate path for each bar. A message accepts when the output belongs to its box at the chosen window in each occupied bar. The events for distinct messages are disjoint by the common separating note. This proves the inequality. The reasoning would fail for two separately charged windows within the same path, whose events can be correlated.

## Rotating the notes within a bar

Now hold the five positions fixed. Let $S_j$ allow the first $j$ cyclic rotations, including identity, of all words in the original library. One rotation moves the first digit to the end. These are cyclic permutations of positions, not transpositions of pitch. Each use may choose a different rotation.

* The [two-rotation cover](../data/ocean_two.txt) has cost below 396.016 on 2,566 words.
* At **three** rotations, no fractional clique cover can cost less than $40918/99>413>T^5$. The [dual](../data/ocean_three.txt) assigns total weight 40,918 to words in $S_3$. At any output cell, words accepting it have total weight at most 99. Every clique lies in such a set because in each coordinate its pitches lie on a single edge. Divide by 99 and use weak duality. This defeats that cover method only.
* Even at **five** rotations the following wave argument gives a ceiling below $401.877^{1/5}<3.317559$ for arbitrary products on these 5,495 words, including whole-bar stars.

Use unit vectors $v_x$ for the five-letter words, with Gram matrix $K=(I+u A(C_7))^{\otimes5}$ and $u=1/(2\cos(\pi/7))$. The one-letter eigenvalues are $1+2u\cos(2\pi j/7)$, zero exactly at frequencies $\pm3$. Separated words are orthogonal. Expand the [integer coefficients](../data/ocean_harmonic.txt) to whole rotation orbits. Put $h=\sum_x d_x v_x$. These nonnegative coefficients came from minimizing $d^\top Kd-2\sum d_x$ in the cyclic quotient. Optimality is irrelevant. For $m=\min_{x\in S_5}\langle h,v_x\rangle$ the checker gives
$$
 m>0,\qquad \|h\|^2/m^2 <401.877 .
$$
The checker brackets $u$ by 0.55495813 and 0.55495814 using $u^3-2u^2-u+1=0$ and monotonicity near this root. All response polynomials have nonnegative coefficients. Bessel with the normalized handle, also used as the free-bar vector, proves the stated ceiling.

## A test on unrestricted codes

Let $T=\vartheta(C_7)$. For any sequence of separated full codes of sizes $T^{n-o(n)}$, all but an exponentially small fraction of their words must have **more than 2.633 percent** of their consecutive five-note windows outside $S_5$. One can fix any subexponential list of coordinate orders and demand this simultaneously. This is conditional on approaching the upper bound. No claim is made that this condition suffices.

Here is a finite proof. Write $R_i$ for orthogonal projection onto frequencies $\pm3$ in position $i$. Its seven-point kernel is $2\cos(6\pi j/7)/7$. Solve for a cyclically invariant real majorant of the indicator of $S_5$ with zero projections and minimum mean. We use only a rounded feasible approximation. The [data](../data/ocean_major.txt) give the excess over the indicator in units of $10^{-8}$ per orbit. For the resulting $F$, the checker proves
$$
 F\ge 1_{S_5},\quad \mathbb E_{\rm uniform}F<0.973656,\quad
 \|R_i F\|_\infty<10^{-7}.
$$
Rotation makes one axis sufficient. The three distinct nonconstant cosine values are the three ordered roots of $8x^3+4x^2-4x-1$. The rational intervals in the checker contain one root each. Since $\|I-R_i\|_\infty\le3$, the mean-preserving projection $P=\prod_i(I-R_i)$ changes $F$ by at most $(1+3+9+27+81)10^{-7}$. Thus $f=PF-\mathbb EF$ has strictly positive average, at least $0.0000019$, along any list with at least 0.97367 occupancy.

The column space of $K$ is exactly the range of $P$. The unit constant handle $e$ obtained by normalizing the sum of all $v_x$ satisfies $\langle e,v_x\rangle=T^{-5/2}$. There is a vector $z$ with $\langle z,v_x\rangle=T^{-5/2} f(x)$ and $z\perp e$ by zero mean. Use the normalized $e+\epsilon z$ on each of $b$ disjoint five-letter blocks. The log improvement in squared overlap over the constant handle, per block on average, is
$$
 2\,\operatorname{avg}\log(1+\epsilon f)-\log(1+\epsilon^2\|z\|^2)
 \ge 2\epsilon(0.0000019)-O(\epsilon^2).
$$
The remainder is uniform on the finite alphabet. Fix sufficiently small positive $\epsilon$ to get a constant $\delta>0$. With the usual constant handle on leftover notes, Bessel bounds the number of high-occupancy words by $T^n e^{-\delta b}$. Split all sliding windows into five classes by start modulo five. If the total occupancy is high, some class has high occupancy, with $b=n/5+O(1)$. Take a union bound, also over the allowed orders. This permits overlapping tests without any independence assumption on overlapping windows.

This condition alone cannot separate capacity from theta. Uniform independent translations of individual coordinates send each fixed window to the uniform law, with occupancy only $5495/16807$. The challenge is to find restrictions that remain consequential after translations. These numerical bounds use the heptagon Gram and library throughout. They assert no new inequality for the calibration graphs.

## Reproduce

After [extracting the physical lists](OCEAN_AUDIT.md#reproduction), run from the same external directory.

~~~bash
python3 -I -B "$checks/ocean_phases.py" "$tmp/atoms.json"
~~~

An independent source review checked the projection, Bessel argument and the one-window condition on the flow. It did not independently regenerate the certificates.
