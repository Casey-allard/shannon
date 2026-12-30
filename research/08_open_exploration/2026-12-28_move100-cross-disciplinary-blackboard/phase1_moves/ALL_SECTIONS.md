# Even a single bad map suffices along unbounded lengths

[Label lists](LABEL_LISTS.md) controls random linear maps at a
finite length by comparison with $A_n$. For an asymptotic upper
bound we can remove the probability cost. The change is to use
a different code depending on the pivot positions rather than
hash one fixed maximum code. [Record](RECORD.md) used a translate
cover for one systematic coordinate projection. Here every exterior
word can prescribe a different permutation, even in response to
earlier choices. These statements do not require linear codes.

## The game

Let $n=t+m$, $t\ge1$, $Q=7^t$, and write words as $(x,z)$ with t
pivot letters. Let $A_j$ be the independence number at length j,
$A_0=1$ and $c=\Theta(C_7)$. Visit each exterior z once. Before
the player chooses the current row, an adversary names a permutation
$\sigma_z$ of the Q pivot words, possibly depending on earlier rows.
The player can select any set of words in the row subject to separation
of the entire union. A selected word supplies label $\sigma_z(x)$.
Winning means covering every label.

**Finite guarantee.** The player wins against every strategy when
$$
 Q(1-A_t/Q)^{A_m}<1. \tag{1}
$$
Fix separated exterior tags of size $A_m$ and play only there.
At each such row consider a random translate of a maximum pivot
code. Each missing label has probability $A_t/Q$ of being hit
whatever the permutation, so choose a translate minimizing the
number still missing. Induction gives (1). Different tags supply
separation regardless of the pivot translates. The argument even
allows the adversary to choose the next unvisited row.

Every surjective H becomes $[I\ D]$ after a coordinate permutation
and a change of output basis. Set $\sigma_z(x)=x+Dz$. From a win
retain one word per label to obtain a separated section of H.
This uses no assumption on $\ker H$.

**Consequence.** Suppose on any unbounded sequence with
$7^{t/n}\to R$ there is even one surjective H with no separated
section, or one winning adversary for the game. Then
$$
 A_t A_m\le Q\log Q,\qquad c\le R .
$$
Indeed failure of (1) implies the first inequality by $1-x\le e^{-x}$.
Since $\log A_j=j\log c+o(j)$, the product has nth root tending
to c even if one block stays bounded. Thus the earlier
failure-probability criterion is optional for an asymptotic
argument. Its finite estimate in terms of $A_n$ still applies.
A single bad finite example does not establish the unbounded
sequence.

In fact take the largest t for which the player can force a win.
Its ratio to n tends to $\log_7 c$, since for every smaller fixed
ratio (1) holds eventually and a win gives $A_n\ge Q$. The same
limit holds for the largest rank at which **every** surjection
has a separated section. No monotonicity of the adaptive game is
needed.

## Many rules on the same code

Fix the pivot set. Use fresh independent uniform translates on
the fixed tags. For each prescribed strategy the hit count of a
fixed label is binomial with mean $\mu=A_t A_m/Q$. Each conditional
success probability is constant before the translate is revealed,
including if the unused tags are visited in an adaptive order.
The code can be sampled in advance with separate randomness by tag.
The adversary only observes the rows already played.

For F prescribed strategies and $0<\epsilon\le1$, with probability
at least
$$
 1-2FQ\exp(-\epsilon^2\mu/3)
$$
all label counts are within relative error $\epsilon$ under every
strategy, by the multiplicative binomial tail bound. Thus for
$R<c$ even all $7^{tm}$ linear systems $[I\ D]$ at once allow
exponentially small relative error on one code. The conclusion
does not put all possible pivot sets on the same code. For static
permutations this gives a list at each label, with every selection
from the lists separated. For adaptive rules the labels are those
assigned in the actual full play, not a replay after deletions.

## A finite safeguard for linear sections

If a separated linear code of dimension t exists, **every** H of
rank t has a separated linear section at that same length. Let G
be an $n\times t$ generator. Permute the positions of G so some
basis of its rows coincides with a column basis I of H. In
$\det(H\,\mathrm{diag}(s)\,G)$ the coefficient of
$\prod_{i\in I}s_i$ is the product of the two nonzero minors by
Cauchy–Binet. After fixing all other signs the coefficient remains
nonzero by total degree t. A multilinear polynomial is determined
over $\mathbb F_7$ by its values on the sign cube (interpolate one
variable at a time). Thus at least $2^{n-t}$ signings work. Signs
preserve separation. Compose the signed generator with the inverse
label matrix. The converse follows from any one linear section.
Failure only for linear sections limits only the linear rate.

## A small nonlinear control

With one pivot and one exterior coordinate, any **static**
permutations admit a section using only tags 0,2,4. Each gives a
seven-cycle on the labels. Take an independent triple in the first
cycle. Unless its four remaining labels form a path on four vertices
in the second, they induce at most two edges. There are then at least
four choices of an independent pair in the second, giving four
different leftover pairs. At most three can be edges in the third
on these four vertices. This completes the section.

The exception for every first triple occurs only if the second
cycle follows step two in the first. Indeed the triples in the
first are consecutive triples in the step-two order. Their complements
would all have to be four-intervals of the second, so the two orders
have the same consecutive triples. Pairs appearing twice recover
adjacency. Reversing the roles therefore works since step four
is not step one up to sign. This does not assume the cycles arise
from linear maps. The [checker](../checks/all_sections.py) verifies
all 360 second cycles and the signing control on the 343 code.

For an alternative to one impossible system, see the
[avoidance game](AVOIDANCE_GAME.md).
