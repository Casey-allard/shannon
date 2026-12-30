# Recovering the schedule from three ordinary codes

[Full schedules](FULL_SCHEDULES.md) ask for a partition of all binary inputs into classes, each separated at shared addresses. The [configuration count](../../2026-12-27_move99-configuration-entropy/COUNTING.md) applies to unordered sets. Paying separately for the order of their messages could cost a factor $m!$. Here the addresses themselves allow us to remove that factor. We use [binary slides](../../2026-12-27_move99-configuration-entropy/SPLITTING.md) to recover the inputs.

## An injection, including the choice of input subset

Let $N=2^{\lfloor n\log_2 T\rfloor}$ as before. For any m distinct schedules with a valid common tag and a labeling f, write $b_{ij}(x)$ for bit j of address i, padding the missing second bit with zero. Form three **unordered** ordinary codes of size m:
$$
 C_0=\{f(x)\},\qquad C_j=\{f(x)+(b_{ij}(x))_{i=1}^n\},\quad j=1,2.
$$
Indeed for every pair at a separating common slot, both words shift equally. Given the sets, each shifted word matches exactly one original, since its possible originals lie in a product of adjacent pairs. The two differences recover every bit of the schedule. Thus if there are $L_n(m)$ ordinary m-codes, at most $L_n(m)^3$ labeled one-tag families exist **in total**, including every choice of m schedules.

In particular for $m=T^{n+o(n)}$ this is $\exp(o(nm))$ by the configuration count. Independent random label strings, one per schedule, with maximum point mass $\le e^{-\epsilon n}$ per string for fixed positive $\epsilon$, cannot even on a favorable subfamily have one tag at theta rate with high probability. Indeed the union bound is $L_n(m)^3 e^{-\epsilon nm}$. The same argument gives a fixed exponential rate loss by contradiction along sequences approaching T. No within-string independence is required.

## An explicit simultaneous counterexample

For all sufficiently large n there is an injective labeling of the entire input cube satisfying all three properties.

* Every mutually confusable set of schedules has size at most **159**. Here a pair is confusable if it never separates at a common slot.
* For every nontrivial character of the full output and every affine input restriction over the binary field of codimension $\le\lfloor n/4\rfloor$, its conditional average has absolute value at most $\exp(-0.09 n)$. This includes every character in the conditional harmonic test on blocks of at most $n/8$ sites, after fixing their addresses.
* No common-tag class has size $3^n$. Even on any fraction $\exp(-o(n))$ of the schedules the number of tags must be at least $(T/3)^n\exp(-o(n))$.

Thus counting simultaneous collisions or testing even very many global waves can miss an exponential obstruction. The coloring itself remains to be understood. For background on affine sources see [Li](https://arxiv.org/abs/2303.06802). We control single characters, not total variation of the output law.

### Proof

Take a uniformly random injection of schedules into the $7^n$ output strings. For mutual confusability every slot must have all its emitted letters in a single adjacent pair, including the possibility of just one letter. Choose one such edge for each of at most $4n$ slots. For fixed 160 schedules the probability of membership is at most $(2^n/(7^n-159))^{160}$ by sequential exposure. The union bound tends to zero because $7^4(2T/7)^{160}<1$.

On a fixed affine restriction the M output strings are a sample without replacement, $M\ge N/2^{n/4}$. A nontrivial character has population mean zero. The real and imaginary components of the conditional expectation martingale for the sample average have increments bounded by $2/M$: swapping two possible next draws swaps at most one element of the final sample under a common completion. Azuma gives failure at most $4\exp(-M e^{-0.18n}/16)$, summable over the $7^n$ characters and $2^{O(n^2)}$ affine restrictions.

For $m=3^n$, a fixed labeled family has probability at most $(7^n-m)^{-m}$. The injection into triples and the count below bound the failure probability by
$$
 \exp\{nm[3\log(5.5/3)-\log7+o(1)]\}=o(1).
$$
All three properties therefore hold at once.

### Counting estimate with constants

Here is the [short-row argument](../../2026-12-27_move99-configuration-entropy/SPLITTING.md) specialized to this comparison. Write $K=(I+uA)^{\otimes n}$ with $u=1/(2\cos(\pi/7))$. For a current vertex set of size v, its total internal K mass is at least $v^2/T^n$ by the constant eigenspace and positivity. Discard entries greater than $0.9^n$. Their sum per row is at most $(1+2u^4)^n/0.9^{3n}$ by fourth powers. Since $T(1+2u^4)/0.9^3<5.5$, whenever $v>5.5^n$ there is a vertex with at least $v/[2(0.9T)^n]$ remaining positive neighbors, for sufficiently large n.

To describe an independent set, process a highest-degree vertex with fixed tie-breaking. If it is absent delete it. If present record it and delete it and all remaining neighbors. This requires at most $O(n(0.9T)^n)=o(3^n)$ records by geometric decrease. Replaying with the recorded set determines the final container. Choosing the records costs $o(nm)$ nats and specifying the remaining set costs at most $nm(\log(5.5/3)+o(1))$ by the binomial bound. This proves the required estimate.

**Calibration.** The matching injection works on all cycles with adjacent binary shifts. The numerical count and 159 use heptagon constants. A random table being poor does not exclude optimal structured tables, as the pentagon diagonal construction illustrates. No rank claim for W32.3 or the Haemers control is implied.
