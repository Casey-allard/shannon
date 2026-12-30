# A common phase change and insertion with varying branches

Use the four-site sets from [Pair descent](PAIR_DESCENT.md).
Write $p(i,j)=(i,2i,j,2j)$, H for its full image, A for the image
of the rectangle and S for the image of the axes with the three
extra points. Set $U=S-p(1,1)$. The [integer replay](../checks/local_phases.py)
verifies all assertions about these finite sets below.

## Switching all branches coherently

Let $N(X)=X+\{-1,0,1\}^4$. The sets A and U are contained in H
and have the same difference counts. There is a common unit-modulus
Fourier multiplier taking $1_A$ to $1_U$ and fixing $1_H$.
Indeed take the ratio of the two amplitudes wherever defined
and one at common zeros. On $H^\perp$ they both have amplitude
16, while off it the transform of $1_H$ vanishes.

Consequently on a long word, select arbitrary branches with
disjoint word sets. Each branch has k four-site factors, each
either H or A, times any additional set on the remaining sites.
Applying the change at every A multiplies the Fourier transform
of each branch by exactly the same phase function, including
branches using different active positions. Adding the transforms
therefore preserves every power. The new sum is Boolean because
it has the same sum and squared norm as the old indicator and
is nonnegative integral. If the old union was separated, the new
union is separated by equality of the difference counts. In fact
for these particular choices H contains A, so disjoint branches
already require disjoint suffixes and separation requires
separation across their suffixes.

## Direct insertion and its cost

There are 758 points in $N(A)\setminus N(U)$. Starting with
these points, choose one minimizing its number of remaining
confusable points including itself, breaking ties lexicographically,
and remove those points. Repeating gives a separated Q of size 62.
Now $U\cup Q$ is a separated code of size 78. We have
$|U\cap A|=2$, $|N(U\cup Q)|=|N(H)|=2401$.

Let C be any separated suffix code of length n. Give each suffix c
an arbitrary selection of $w_c$ active positions out of k. Use A
there, H otherwise, and switch as above. Expanding each U to
$U\cup Q$ now gives
$$
 \sum_{c\in C}49^{k-w_c}78^{w_c}
$$
words on $n+4k$ sites. The phase identity applies before the
expansion only.

One can insist every **newly inserted** word was blocked by
the original union. For a branch with w active positions, keep
$U^w$ and add the words of $((A\cap U)\cup Q)^w$ with at least
one Q letter. On those positions every letter belongs to $N(A)$.
This gives
$$
 \sum_{c\in C}49^{k-w_c}(16^{w_c}+64^{w_c}-2^{w_c}).
$$
Allowing all mixed U and Q positions would not justify the
blocked-word assertion. A letter of $U\setminus A$ lies outside
$N(A)$ since H is separated.

## Comparison

A plain translation of A by the same amount releases a region
where the identical rule selects **64** points. Thus the 62-point
construction gives no advantage over that control in this test.
The earlier unshifted switch does change neighborhood volume
whereas translations cannot. Repeating the diagonal H produces
49 per active block, below both expanded examples. All these
sizes are below the fourth power of the unrestricted benchmark.
Consequently no choice of these masks can upgrade a suffix code
already below that benchmark. A rate improvement needs a denser
block or interactions beyond separated suffixes. The general
multiplier argument allows different inactive sets if their
Fourier support lies where the multiplier is one.
