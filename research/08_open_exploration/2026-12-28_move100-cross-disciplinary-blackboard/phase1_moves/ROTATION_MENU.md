# The exact price of one label shared across rotations

[Opposite demands](OPPOSITE.md) gave an obstruction for a given code. [G193](../G193.md#adjudication) distinguishes the price of a partition from loss of messages. Here the encoder can choose the code, but must keep it genuinely separated **before** using any labels. We solve the simultaneous tradeoff, dropping the premise that separately good codes for different readings require separate label budgets.

All logs are natural. Write $c=\Theta(C_7)$, $T=\vartheta(C_7)$, and $h=H(3/7,2/7,2/7)$. A message has a heptagon word and one deterministic label. Only the word counts toward ordinary zero-error communication. A label budget r means log label count at most $nr+o(n)$, or even just label entropy at most that much for uniform messages. Auxiliary tests use the label. The same label must work in all the tests, and the test is specified to the decoder.

## A solved family of simultaneous tests

Rotate the partition $012|34|56$ by a constant offset. Require the cell string and label together to identify the message. Also require every pair with the same label to retain a separating coordinate when the rotated chord $02$ is disallowed. These are different tests since distinct cells can have adjacent letters across the boundary. Impose both for **all seven** rotations. The supremal log message rate is
$$
 \boxed{\min\{\log c,h+r\}}. \tag{1}
$$
This holds even if each test uses its own changing rotation with any prescribed $o(n)$ switches. For the partition readings alone we can additionally impose every permutation of the alphabet with these cell sizes.

The converse for constant rotations follows by conditioning on the label. Average the seven bounds on message entropy by label entropy plus the sum of the individual cell entropies. Concavity gives at most h per site because the averaged cell masses are $(3,2,2)/7$. The chord test alone also suffices for this converse since two words in the same cells have no remaining separation.

For achievability use the [Gargano–Körner–Vaccaro graph family theorem, stated as Theorem 2.1 here](https://korandi.org/docs/rainbowsat2.pdf#page=2). For a finite family of **distinguishability** graphs on one alphabet the simultaneous log rate equals the maximum over input laws P of the minimum of their individual rates restricted to words of type approaching P. Each pair may use a different coordinate for each graph. We only need a lower bound by evaluating one P.

Use a uniform physical letter and an independent finite label symbol of entropy r (any r is possible). The ordinary test ignores labels and distinguishes by gap two or three. Its rate at this law is $\log c$: translate a good code independently at each site, then fill the labels independently. For every fixed word the resulting string is iid under the random construction, so the expected fraction of atypical words tends to zero. Keep a good realization. Throughout this argument a compound code obtained from the max–min theorem need not itself have the test law. The block alphabet below enforces the label budget without assuming a common output type.

For a partition test at the chosen law one can transmit at $h+r$ by taking every typical cell and label string and filling letters conditionally within cells. For a chord test randomly select one of the following independent triples at each site, with the probabilities shown:
$$
 (0,3,5):1/3,\quad (1,3,5):1/6,\quad (1,4,6):1/6,\quad (2,4,6):1/3.
$$
Each triple avoids the disabled chord. Give the three entries masses $(3,2,2)/7$. The mixture is uniform. Select one triple per position shared by all words. Under iid cell and label input the expected mass of typical physical and label strings tends to one, so some schedule supports at least $\exp(n(h+r-o(1)))$ such strings by typical probability bounds. Distinct cell strings separate even after the chord deletion. Different label strings are automatically distinguished by the auxiliary graph. Rotate the triples for other chords.

**Enforcing the budget using only the max–min theorem.** Avoid any restriction on the resulting type by using a superletter of l sites plus a single label from $B=\lfloor\exp(lr)\rfloor$ possibilities. Evaluate the theorem at the uniform product law. The preceding independent schedules work inside each superletter, with one independent uniform label per block. They give $lh+\log B$, and the ordinary test gives $l\log c$. Every resulting code has at most B choices per block regardless of its type. Let l grow. This is the version of the argument used here.

For switches, fix a long finite inner code attaining (1) up to a chosen tolerance. Use an outer code on the inner messages of distance greater than the number of switches, as in [Opposite](OPPOSITE.md). For any two messages there is a differing inner block containing no switch. Labels concatenate, and the rate loss vanishes for fixed inner length. Pad the tail and diagonalize. This also works for a sublinear number of corrupted sites by charging them as spoiled blocks. To handle any bounded periods, include all schedules within the superletter of length l divisible by those periods, then use the same argument. No quantitative estimate on the graph family theorem is required.

## Exactly where arbitrary switching costs more

Let a prescribed fraction $a$ of the positions admit **arbitrary** separate rotation choices. Keep the other positions under the constant rotation tests, in original order. Put $d=\Theta(\overline{C_7})$. Then the log rate is exactly
$$
 \boxed{\min\{\log c,r+(1-a)h+a\log d\}}. \tag{2}
$$
On the free sites, a pair survives every choice precisely when some gap is three, as each smaller gap can be hidden. The graph separating only gap three is isomorphic to the complement by multiplication by a unit modulo seven. For each fixed rotation on the remaining sites, condition on the label and the remaining cell string. In each fiber the free letters therefore form a complement code. Bound their entropy by $an\log d$ and average as before.

For the reverse use superletters with t free sites. In each auxiliary test allow distinction by a different label, by a gap three on the free positions, or by the relevant test on the remaining positions. These conditions imply success for every choice on the free positions at once. Combine a good length-tm complement code on the free positions across m superletters with the schedules above on the others and all label strings. Independent translations on the free sites give uniform marginal superletters for each fixed free word. Averaging over those translations and the schedules, uniform free messages, iid nonfree cell choices and uniform labels gives the desired typical input mass. Hence the individual restricted rate is at least $t\log d+(l-t)h+\log B$. Use the ordinary test as before. Take $t/l\to a$. For exact prescribed counts choose $t/l$ from above and permute positions, since turning free positions into fixed ones weakens the tests. Pad with fixed symbols, ensuring enough active free sites by rounding the fraction upwards, using every active site when a equals one. Sublinear switches on the remaining positions are again allowed by outer distance.

The coefficient is strictly negative since $d\le7/T<\exp(h)$ by Lovász theta. This is a change in **side information**, even while transmitting at the full underlying capacity. Neither c nor d is evaluated by (2).

## The actual reached/unreached assignments

Let W be the [12-type graph](SEVEN_PATHS.md), with confusability on same letters, adjacent physical letters and the six R-to-U steps. Let w be the supremal asymptotic log rate of W codes whose projected physical words approach uniform type, uniformly over the code. For each of the seven starting letters one may choose a separate legal status per word and site inside each class, keeping one common label. Then the exact log rate is
$$
 \boxed{\min\{\log c,r+w\}},\qquad h\le w\le\log(3.167185). \tag{3}
$$
For the upper bound, in any label class take a largest physical type, losing only a polynomial factor. Concatenate seven independently chosen words of that type with cyclic letter shifts exhausting all seven shifts. Each shifted copy lifts to the same W by the corresponding status assignment. Every resulting word projects to exactly uniform type. Hence each class has size at most $\exp(nw+o(n))$ uniformly, by the definition of w. This proves the entropy converse. A fixed cut disallowing one chord gives the lower estimate on w by the triple construction.

For achievability choose a W sequence approaching w. Restrict to a single full type, then pass to a convergent subsequence with limiting law P projecting to uniform. The compound alphabet records a physical letter and one status per starting letter, sampled independently conditional on that letter using the seven rotated copies of P. A test sees only its own status and the physical letter. For each individual test use the rotated W code and fill the other statuses conditionally. This reaches w at the same joint law by concentration. To see this for l-site superletters, take l independent message streams from the same type code and independently permute their time positions. For each fixed tuple of words each superletter has the product law of the types, and two distinct time positions have joint law within $O(l/m)$ of independence by sampling without replacement. Thus empirical frequencies concentrate at fixed l. Fill unused statuses independently and add the uniform block label as in (1). The ordinary test ignores statuses and labels, so its projection is injective and separated. Apply the graph family theorem and let l grow. Even for a schedule varying periodically inside the superletter, each stream uses its own rotated W code. This proves (3).

The superletter argument also works with **nested** labels. Supply two independent label indices per block, the first of log rate $r_1$, both together of log rate $r_2\ge r_1$. Let W tests see only the first and chord and cell tests see both. The common law above still works by filling statuses conditionally for the latter tests. The exact rate is the minimum of $\log c,w+r_1,h+r_2$. In particular the same capacity-rate sequence can realize both optimal budgets, with no extra exponential message cost. There is no inference that a fixed preexisting code enjoys this property.

## Consequence for the proof strategy

At capacity any extra lower bound on the necessary label rate for the fixed chord tests is already a lower bound on c via (1). An independent **upper** on the necessary budget would give an upper bound on c. The mere presence of exponential opposition or positive label entropy cannot supply a second additive penalty. For the pentagon use $012|34$, triples replaced by pairs: partner 3 for 0, partner 4 for 2, and either with equal probability for 1. The same argument gives positive cost despite theta equality. The graph family theorem needs no heptagon assumption, but the partitions and rates above are not asserted for W32.3 or the Haemers graph.
