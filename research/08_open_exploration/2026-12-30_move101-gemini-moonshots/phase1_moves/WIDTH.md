# A sharp memory cost for sequential product tests

The [prefix estimates](PREFIX_NOISE.md) for a specified family
of noise laws pay a polynomial overhead. Instead require a single
source to resist **every** time-dependent betting rule with a
given state budget. Fresh randomness at each level of construction
lets us sum the errors, including the cost of choosing the rule
after inspecting the source. The converse needs separation at
block boundaries to choose many paths on which to bet.

## Statement

Write $T=\vartheta(C_7)$, $\Theta=\Theta(C_7)$, $1<D<T$,
$a=\log 2/\log 7$. At depth i after i letters allow
$\lceil e^{\gamma i}\rceil$ states, starting at depth zero.
A state specifies a function $0\le f\le D$ on seven letters with
uniform mean one, and a deterministic next state for each letter.
All tables may vary with depth. Let $V_n(X)$ be the maximum over
these rules of the expectation of the product of the n successive
wagers evaluated at the observed letters of X. In particular
$V_n\ge1$. A rule has no access to future letters.

Call X regular here if its prefix support is separated at all
positive multiples of some d. For $0\le\gamma\le a\log\Theta$,
$$
 \inf_{X\ \mathrm{regular}}\limsup_{n\to\infty}
 n^{-1}\log V_n(X)=(\log D+\gamma-\log\Theta)_+ .
$$
If $D e^\gamma<\Theta$, a regular source even has
$\sup_n V_n<\infty$. Conversely if $D e^\gamma>\Theta$ in
the indicated range, every regular source has exponential growth.
We make no boundedness inference from zero exponent.

At $\gamma=0$ a stronger statement holds. Among all
[admissible sources](SINGULAR_OUTPUT.md), allowing arbitrarily
sparse separated lengths, a bounded example exists exactly for
$D<\Theta$. Indeed each row of $K_z$ for $z=(D-1)/(T-1)$
is an allowed wager. Average the fixed row sequences over a
second independent input. The resulting [two-harmonic energy](FOURIER_THRESHOLD.md)
diverges for every admissible source if $D\ge\Theta$. Thus
arbitrary sitewise product tests share that exact threshold.

## Upper bound by translations

Take any separated length d base of size $M=R^d$ and its uniform
randomly translated tree. For a fixed rule let $W_j$ denote the
mean product over paths through j blocks given the tree. Given
the first $j-1$ levels the contributions of the parents are
independent, each between zero and
$b_j=M^{1-j}D^{jd}$. Their sum has conditional mean $W_{j-1}$
because each individual child block is uniform under its fresh
shift, and each state has fair wagers. The conditional variance
is at most $b_j W_{j-1}$. Bernstein gives, except with probability
at most $e^{-s}$,
$$
 W_j\le W_{j-1}+\sqrt{2s b_j W_{j-1}}+s b_j/3
 \le (\sqrt{W_{j-1}}+\sqrt{s b_j})^2 .
$$

For fixed transitions maximize over vertices of the finite
wager polytope. The objective is separately linear in each
time-state wager because no path visits it twice. For the
simultaneous inequalities use the finite dictionary of vertices plus the unit wager,
including truncations and rules with delayed starts. Through jd letters the log of their count
is at most $C j^2 e^{\gamma jd}$ for fixed parameters. Indeed
there are at most $jd\lceil e^{\gamma jd}\rceil$ state entries,
each with one dictionary choice and seven next-state indices. Take s equal
to that bound plus $2j$. The union over rules has summable
failure probabilities. Almost surely all sufficiently late
levels obey the display for every dictionary rule. Earlier levels
have bounded product. Iteration bounds $\sqrt{V_{md}}$ by a
finite random constant plus
$$
 C'\sum_{j=1}^m j (D e^\gamma/R)^{jd/2}.
$$
Complete partial blocks with unit wagers. This proves boundedness
for strict slack and the upper exponent on taking $R\to\Theta$.
When there is slack, tests starting after k full blocks with
unit wagers before then even have expectation at most one plus
an exponentially decaying error, uniformly in the ending time.

## Lower bound by simultaneous successful paths

In the trie of N distinct words of equal length there is a
subtree with at most two children per node and at least $N^a$
leaves. Induct on length, retaining the two largest child counts
$N_1,N_2$ (pad by zeros). For clarity the inequality
$N_1^a+N_2^a\ge(\sum N_i)^a$ follows by normalizing the counts
to sum one. Every decreasing probability vector is a convex
combination of the uniform initial segments of lengths one
through seven, with weights $i(p_i-p_{i+1})$ and $p_8=0$.
Concavity reduces to these segments where the claim is immediate.

Group regular blocks into length L divisible by d. Given any
positive prefix at a boundary, the possible next blocks are
separated, hence number at most $\Theta^L$. Let K be a positive
integer. Write B for the greatest conditional mass captured by
a binary subtree of at most K leaves. Applying the lemma to the i
heaviest children and pruning excess leaves to K bounds the ith mass by
$B/\min(K,i^a)$. Sum to get
$$
 1\le B\left(\Theta^L/K+C_a K^{1/a-1}\right)
$$
by summing $i^{-a}$ through $K^{1/a}$. Thus for
$K=\lfloor e^{\gamma' L}\rfloor$, $0<\gamma'<\gamma$,
$B\ge K/(2\Theta^L)$ for all sufficiently large L.

Follow one possible first block, reserving a sink for departures.
At every surviving boundary use such a subtree separately for
each retained prefix. Bet D on every selected next letter.
This is feasible since $2D<7$ and $D>1$ allow filling the
remaining wagers to sum seven. In the jth block after the first,
at most $K^j+1$ states are required including the sink, within
$\lceil e^{\gamma jL}\rceil$ for large L. Through m further blocks
the expectation is at least a positive constant depending on
the first block times $(D^L K/(2\Theta^L))^m$. Let m grow,
then L grow, then $\gamma'\uparrow\gamma$. At zero width
exponent bet on a most probable separated word, of mass at
least $\Theta^{-n}$ at a boundary. This proves the formula.

## Implication still needed

For example fix $D=3$ and $\gamma=\log(T/3)$, in range since $T<7/2$ and
$\log(7/6)<a\log3\le a\log\Theta$. A positive **uniform** lower bound on the limsup
exponent over all regular sources would prove strictness. Merely
positive growth for each fixed base or block length is insufficient.
Conversely arbitrarily small exponents over regular sources here
would prove equality. The argument above charges only the number
of children. It does not exploit their heptagon geometry beyond
separation, and the unknown capacity remains in the formula.

## Finite target and the cost of tracking paths

G293F gives a sufficient finite test at those parameters.
If every sufficiently long separated code of length n with
uniform input has $V_n\ge e^{\eta n}$ for a fixed $\eta>0$,
then $\Theta\le T e^{-\eta}$. Indeed apply this at all block
boundaries of a translated tree on any base of rate R. Its
uniform paths and the upper exponent force $\eta\le\log(T/R)$.
This direction does not require a consistent choice of betting
rules between lengths.

On any code of size M, the part of expected gain credited to
at most one word per terminal state is at most
$\lceil e^{\gamma n}\rceil D^n/M$. More generally allowing
L words per state multiplies this by L. This is just counting,
and also applies to a selected family of successful paths when
other paths have positive payoff in a sink. At hypothetical
size $T^{n-o(n)}$ a positive exponent needs exponentially many
contributing words per state somewhere. Merging only after the
last wager is immaterial. At depth $n-k$ the corresponding
one-prefix-per-state bound is
$\lceil e^{\gamma(n-k)}\rceil \Theta^k D^n/M$ by separation within a prefix, still subexponential
for $k=o(n)$. These necessary counts do not by themselves give
a profitable way to merge prefixes.
