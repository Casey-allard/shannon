# Two silent positions expose a hidden prediction

[The singleton redraw](SINGLETON_REDRAW.md) left a possible compensation by extra correlated observations. For predictors accurate on the ordinary singleton events there is a direct obstruction without a guard-information assumption. It uses the original physical slack and a single randomly chosen position per group.

## General inequality

Take disjoint observed groups of a common width $m\ge2$ in [FLIP_ENTROPY](FLIP_ENTROPY.md). Let $C$ be the expected number of groups with two silent positions. Let $B$ be the expected number of those groups with exactly one endpoint and one interior among the two silences. For a given group and full output $Y$ with such a pair of silences, let $\pi$ be the posterior on which of the two is the interior, **conditioned on the pair having one of each**. Define $\bar h$ as the mean binary entropy of $\pi$ over the $B$ occurrences, weighted by their actual probabilities. For $B>0$,
$$
 \boxed{
 g\ge \frac{tB}{m}\left[\log\frac{suB}{vC}-\bar h-\frac{2t}{u}\right]
 \qquad(0<t<1).} \tag{1}
$$

Choose one target independently and uniformly per group. Select it if it is an endpoint and the remaining group positions have precisely one silence, at an interior letter. This uses the word and only nontarget reports. In the original outcome the selected silences are exactly the mixed pairs hit at the endpoint. Thus $vF=B/m$. For the weights in FLIP_ENTROPY use zero outside double silences, and on a double use the posterior probability under $\pi$ that the target is the endpoint if it is one of the silences. Use any normalized orientation on null pairs. The sum of the weights over possible targets equals one per double, so $N_w=C/m$. The expected log weight on selected silences equals $-\bar h$. This proves (1). Any other normalized oriented pair scores give the corresponding cross entropy in place of $\bar h$.

**Key distinction.** The selection uses the real input orientation. Its description using $Y$ can use every output simultaneously, including all target reports in other groups. Thus there is no need for a simultaneous prediction algorithm that remains valid after the changes. The orientation may simply be a guess from the unchanged experiment. If it errs on a fraction $e$ of mixed pairs, $\bar h\le h_2(e)$ by binary entropy concavity.

## The B86 and B87 margin

For one [B86 random bit](HIDDEN_ENDPOINT.md), every double comes from an ordinary free group. Let $A$ be the expected number of ordinary singleton silences, and put $\rho_E=2u/(1+2u)$. Directly from the conditional product output law,
$$
 A=\frac{n-1}{2}\frac{m s p^m}{1-p^m},\qquad
 C=A(m-1)s/2,\qquad B=A(m-1)\rho_E\,v/u .
$$
For the last equality, on an ordinary singleton the lone silence is an interior and each other position is an endpoint with probability $\rho_E$ independently. Replacing one such report by silence multiplies its probability at the word by $v/u$. Every mixed pair is counted once since the endpoint is unique. These identities are marginal and allow arbitrary other observations. Consequently
$$
 \frac{suB}{vC}=2\rho_E=\frac{4u}{1+2u}>1.052,
 \qquad \frac{B}{m}=\Theta(\sqrt m).
$$
The strict margin uses $u>1/2$. In particular $g=o(\sqrt m)$ forces $\bar h\ge\log(2\rho_E)-o(1)>0.05-o(1)$ nats. A prediction error at most $0.007$ gives a positive constant times $\sqrt m$ loss by taking $t=1/2000$. [Arithmetic checks](checks/flips.py) include the error margin.

## From a singleton list to a pair decision

Allow each group a list of sites depending on all reports **outside that group**. Assume its size is $o(m)$ and that it contains the lone silence on all but $o(A)$ ordinary singleton occurrences in expectation. Guess the listed member when only one of the two silent sites is listed. Break ties arbitrarily.

On a mixed pair change the endpoint from silence to report, keeping the word and all other reports. Its probability changes by the constant ratio above. The list is unchanged. In the resulting singleton, the number of ways to return to a mixed pair is the number of reporting endpoints. A missed singleton costs at most $m-1$ choices. Even on a hit, at most the list size of endpoints can be tied. Thus the expected mixed error count is $o(mA)$, so $e=o(1)$. The same proof works with expected list size $o(m)$ under the ordinary singleton law. For the explicit B86 model, changing the endpoint in an ordinary mixed pair keeps that group ordinary at the word.

This applies to the single announced site of [B87](TAGGED_GROUPS.md), its [balanced variant](BALANCED_TAGS.md), and the $O(\sqrt m)$ site buckets in [G28](G28-REVIEW.md). Any physical realization with the stated marginal input law and readable predictions pays $\Omega(\sqrt m)$ even with unrestricted further observations. The conclusion is stable under the support-preserving relative rounding in B86 when prediction errors remain negligible. For $k$ such bodies the counts add and the bound is $\Omega(k\sqrt m)$ with aggregate prediction errors as stated. The bodies need not be mutually independent.

**Boundary.** This excludes high-coverage prediction of ordinary singletons. It does not assume that all guards passing the [exceptional address test](ADDRESS_LIST.md) give such predictions. That test can involve a small fraction of the ordinary singletons. A vanishing fraction can still contain a growing list of plausible exceptional sites. The mixed-pair test is on observed report positions and has not been transferred to unrestricted codeword contacts in Move 97.
