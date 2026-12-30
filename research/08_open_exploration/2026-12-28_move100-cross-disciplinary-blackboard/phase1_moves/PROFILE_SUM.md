# A necessary entropy identity for repeated labels

[Reverse simulation](REVERSE_QUOTIENT.md) loses the uniform label
prior when a label has many images. Do not assume that prior.
Instead compose two copies using a translation determined by
the images. This tests the selected labels against the actual
shape of their image cliques.

Write Z for a label in the additive group of size M, Y for the
physical image, and $\pi$ for the quotient projection (identity
on spectators). Assume a sequence of profiles at occurrence rate
$\log M-o(n)$ with positive quotient density. Among all sequences
of profile laws with that joint entropy and those same block types
pass to a subsequence attaining the largest possible limiting
$H(Y\mid Z)/n$. More explicitly take the supremum of subsequential
limits over laws and increasing subsequences with normalized deficit
tending to zero, then diagonalize. Call the limit h. It is positive by
the single-valued domain bound, and at most $\log 2$ by the clique
bound. Arbitrary laws supported on profiles are allowed.

Draw two independent copies. For any fixed additive graph
automorphism A of the label space put
$$
 D=A\pi Y_1-Z_2.
$$
Then uniformly over choices of A along the sequence,
$$
 H(D\mid Z_1)=\log M-o(n),\qquad
 H(Y_1,Z_2\mid D,Z_1)=o(n).
$$

Indeed fix D. For each possible first occurrence use its translated
projected image as the second label and retain every second image.
This gives a profile on $(Z_1,Y_2)$. Two distinct first occurrences
with confusable first labels have distinct confusable images.
Projection preserves that distinction on a clique since the kernel
is an independent set. Thus their second labels are distinct
confusable labels, forcing distinct confusable second images.
Different second occurrences over the same first occurrence also
have distinct confusable images. In particular the two original
occurrences are recovered from $(D,Z_1,Y_2)$.

It follows that $H(Z_1,Y_2\mid D)\ge\log M-o(n)$. Each conditional
law has entropy at most $\log M$ by the clique report bound.
Consequently $H(Y_2\mid Z_1,D)\le hn+o(n)$. Otherwise a positive
fraction of conditional laws would exceed h by a fixed normalized
margin while their normalized joint deficits tend to zero in
probability, contradicting maximality. Now
$$
 H(Y_2\mid Z_1,D)=H(Y_1\mid Z_1)+H(Z_2,Y_2)-H(D\mid Z_1).
$$
This proves the first identity. The second follows by subtracting
$H(D\mid Z_1)$ from $H(Y_1\mid Z_1)+H(Z_2)$.

Thus a typical projected image clique and the negative label law
must add with negligible entropy loss per site and nearly maximal
sum entropy, even after any fixed allowed reorientation. The
translation is a mathematical conditioning variable, unavailable
to a channel decoder. This does not establish exact tiling, small
total variation, or existence. The composition argument alone
uses no cycle-specific strictness and permits the identity profile
with uniform labels when there are no quotients.

The same proof permits any fixed signed permutation of the n
physical sites **before** projection, including permutations across
block boundaries. More generally replace $A\pi$ by any function
sending every physical clique injectively to a label clique.
Only the first occurrence law needs to maximize conditional entropy
for the first identity. For an independent second near-full profile
of conditional entropy $h_2 n+o(n)$ the second identity then has
right hand side $(h-h_2)n+o(n)$.
