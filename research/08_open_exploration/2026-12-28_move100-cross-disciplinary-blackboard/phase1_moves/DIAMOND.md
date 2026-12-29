# Six clues around a hidden pitch

[Try the instrument](../checks/diamond.html) · [Exact checks](../checks/seven_clues.py) · [Earlier cube projection](../../../05_exact_theta_stages/stage26_theta_c7/primal/cycle3_wrappers/README.md#where-the-cube-loses-one-bit-of-information)

Casey's diagonal cube identifies 000 and 111 at the center. Read a binary address as $4b_1+2b_2+b_3$ modulo seven. This gives exactly those two preimages at zero. The old wheel argument declared the spokes confusable. Here the picture locates measurements. Only consecutive residues are adjacent. The center **reading** will be determined even though the original bit string at the center remains ambiguous.

## Binary clues in a packing

For an actual separated code $C$ record for each unit edge cube $\prod_i\{z_i,z_i+1\}$ whether it contains a word. This is its exact count, zero or one. On any coordinate line hold the other edges fixed. Let $x_j$ count words over those edges with free coordinate equal to $j$. Then $y_j=x_j+x_{j+1}$ are the seven readings. The six outer readings give
$$
 y_0=\bigg(\sum_{j=1}^6 y_j\bigg)\bmod 2,\qquad
 x_0=\frac12\sum_{j=0}^6(-1)^j y_j .
$$
The first identity counts each word twice around the ring. The second telescopes. It recovers which end of the edge was occupied if the edge was full. The ends here are pitches zero and one.

Thus the $6^n$ readings on a product of six-element sets determine **every word** by completing lines one axis at a time and then applying the alternating inverse in every direction. Already for one note every choice of two erased clues allows ambiguity. Deleting the two edges leaves two paths, counting an isolated vertex as a path. Alternate either way on the even path and leave the odd path empty. Both choices agree on all retained edges.

Parity alone loses the packing constraint. A line with two separated ones has even sum but cannot come from a single domino. Even legal lines in each direction are insufficient. On the two-dimensional torus light exactly the cells with $j-i\in\{0,1\}$. Every row and column is a domino, but the total of fourteen is not divisible by four. Even two such diagonal strips with $j-i\in\{0,1,3,4\}$ give 28 cells with no full two-by-two square. This is a failure of matching the horizontal and vertical clues.

## Harmonic clues on the same addresses

Use $K(0)=1$, $K(\pm1)=u=1/(2\cos(\pi/7))$, zero elsewhere. For any query melody $z$ sound the [wave overlap](WAVES.md)
$$
 F(z)=\sum_{x\in C}\prod_i K(z_i-x_i).
$$
On a line write $F_j=F(z+j e_i)$. Both third harmonics vanish because $1+2u\cos(6\pi/7)=0$. Therefore
$$
 F_0=-\sum_{j=1}^6\cos(6\pi j/7)F_j,\qquad
 0=\sum_{j=1}^6\sin(6\pi j/7)F_j.
$$
The sine equation checks consistency. In fact **any five exact samples** suffice. The two equations for any two missing entries have determinant up to sign $\sin(6\pi(a-b)/7)\ne0$. The constant plus the two rotating planes gives five real coordinates. This uses the specific heptagon kernel.

**Membership theorem.** $F(z)=1$ exactly when $z\in C$. One direction is separation. Otherwise $F(z)=\sum_{h=1}^n a_h u^h$ with nonnegative integer counts of confusable words differing in $h$ positions. The minimal polynomial of $u$ is $X^3-2X^2-X+1$, by the heptagon cosine equation and the rational root test. It has a real root between two and three. Equality to one would persist at that root, where the sum is either zero or greater than two. This proves the converse and hence reconstructs a whole code from $5^n$ exact overlap samples by line completion.

The proof has no uniform tolerance. Choose $\lfloor u^{-n}\rfloor$ distinct sign strings from $\{\pm1\}^n$. They form a separated code, exclude the origin and give $0<1-F(0)<u^n$. The pentagon has a different polynomial and already $b+b^2=1$ for its corresponding coefficient. The two words $(1,0),(-1,1)$ there give a false positive at zero. The conjugate step uses actual heptagon geometry and makes no claim on W32.3 or the Haemers graph.

## What the clues would have to prove about capacity

Let $N=|C|$, $\rho=N/T^n$. The uniform mean of $F$ is $\rho$ by the kernel row sum. Its second moment is at most $\rho$ because the largest eigenvalue of the positive semidefinite product kernel is $(7/T)^n$ and the quadratic form on the indicator is $N$. Thus $\mathbb E(F-1)^2\le1-\rho$. This gives no fixed loss per note when $\rho$ is subexponentially small. Reconstruction concerns information in exact measurements. Counting those real-valued samples does not bound the number of messages. The next test uses the binary clues jointly across many overlapping separated subsets of a [coupled substitution](../G98.md#adjudication).
