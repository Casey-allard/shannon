# Linear distance and bounded lists for mixed covers

[Base construction](FEED.md) · [Universal collisions](MIDDLE.md) · [Lift counting](LIFT_ENTROPY.md)

B126 treats binary projections. Here even an affine cube whose vertices project to many symbols per board has **bounded dimension** with high probability for a fixed base. The constants depend on that base. These are obstructions to a proof by large cliques of particular forms. They do not show that the encoder can be repaired.

Fix the base in B123 with $M$ boards and $K$ rows. Lift each incidence by an independent uniform permutation of $n$ sheets. Write $m=Mn$ and $H=(H_x,H_y)$ for the signed linear map on horizontal and vertical inputs. The conclusions hold simultaneously for all choices of incidence signs, including choices made after lifting. They also hold for a fixed further cover used as base.

## Every missed difference has linear support

For some fixed $\delta>0$ depending on the base, with probability tending to one every set of $1\le s\le\delta m$ boards touches more than $(4-1/34)s$ rows. Indeed with $b=\lfloor(4-1/34)s\rfloor$, the union bound is
$$
 \binom{Mn}s\binom{Kn}b (b/n)^{5s}\le [C(s/n)^{1/34}]^s
$$
for a base-dependent constant $C$. Each incidence permutation maps the selected sheets into the designated target with probability at most the corresponding power of $b/n$ by sampling without replacement. Use $b/n<1$ and the standard binomial upper bound. Choose $\delta$ small enough to make the bracket at most $1/2$, and sum separately below and above $\sqrt n$.

Consider a nonzero missed difference in $D^m$ with $s$ active boards. Let $e$ count active boards other than $\pm A,\pm B$ and $r$ count active roots. The latter two directions have two hard ports and all other active differences have at least three. A row meeting $d$ active boards has at most $2(d-1)$ hard incidences, as an isolated hard value cannot pass. Hence the sum of $d-1$ over touched rows is at least $s+e/2$.

Every nonexceptional active root needs an active predecessor with nonzero port 4. These are distinct predecessors, none of type $B$. Hence at most $e_R$ roots are of type $B$, where subscripts on $e$ denote level counts. At least $r-2e_R$ of those predecessors are type $A$, with **soft** port 4. More precisely every paired root row with an ordinary active target has at most one hard incidence unless its predecessor is exceptional. Thus the preceding sum is at least
$$s+(e+\max(0,r-2e_R))/2.$$
The number of roots sending nonzero port 5 is at most $2e_R$. Every nonexceptional active board downstream requires an active source on its port 3 row. The active counts satisfy
$$u\le2e_R+e_U,\quad v\le2u+e_V,\quad w\le2v+e_W.$$
Thus $s\le r+14e$ and $e+\max(0,r-2e_R)\ge s/17$. So at most $(4-1/34)s$ distinct rows are touched, contradicting expansion for $s\le\delta m$. The count uses all five incidences of a changed board even when some evaluations are zero.

## Entropy of vertical vectors with sparse outputs

Fix a positive integer $l$. Take any $l$ vertical vectors as columns of a matrix $Y$ with $m$ rows. Assume at most $m/l$ rows of $H_yY$ are nonzero. With high probability **all** such matrices have bounded empirical row entropy
$$H(Y_{\rm uniform\ row})\le C_0+\log M$$
with $C_0$ independent of $l$. The order of quantifiers is to fix $l$ before taking $n$ large.

Use the type argument in [B126](LIFT_ENTROPY.md#counting-random-lifts) with labels in $\mathbb F_7^l$. Let $P_i$ be the label law on sheets over board $i$. For each row's joint type store its signs, an exception bit and the output vector on exceptions. This metadata costs at most $4\log2+\epsilon_j l\log7$ in entropy at base row $j$, where $\epsilon_j$ is its nonzero fraction. Conditional on metadata any one label is determined by the others, since **every** vertical coefficient is nonzero. Average the inequalities dropping each of the at most three labels, with weight $1/3$ each, using subadditivity for the remainder. Removing conditioning from marginal terms gives joint entropy at most metadata cost plus $2/3$ times the sum of marginal entropies. This remains valid for marginally feasible types by choosing any witnessing signs and flags.

Subtracting the five incidence costs per board from the label counts bounds the logarithm of the expected number of such assignments of given types by
$$
 n\left[4K\log2+M\log7-\frac23\sum_i H(P_i)\right]+O_{M,l}(\log n).
$$
There are only polynomially many types for fixed $M,l$. Thus one may take $C_0=2(4(K/M)\log2+\log7+1)$ for the average site entropy. Mixing over the base index costs at most $\log M$.

## The list bound and the cube consequence

Observe a word $(x,y)$ through $(x,H(x,y))$. In any clique of mutually confusable inputs, each Hamming ball of radius $\tau m$ in these observations contains at most $7^{l-1}$ members, for some fixed $l,\tau>0$ depending only on the base. Choose $l$ large enough that $(C_0+\log M)/\log l<\delta/4$, then take $12l^2\tau\le1$ and $2\tau<\delta/4$.

Subtract one member in the ball from all members. Each vertical difference $y$ has $H_y y$ supported on at most $12\tau m$ rows, by the triangle inequality and horizontal degree five. Pick vertical differences greedily at Hamming distance greater than $\delta m/4$ from the span of previously picked vectors. If $l$ are picked, use them as columns of $Y$. By the entropy estimate, all but less than $\delta/4$ of its row mass lies on its $l-1$ most frequent labels. Indeed remaining labels have probability at most $1/l$. Some nonzero functional kills those $l-1$ labels. Its column combination then contradicts the greedy distance at its last nonzero coefficient.

Thus each vertical difference is within $\delta m/4$ of one of at most $7^{l-1}$ span elements. Two members assigned to the same element differ on at most $\delta m/2$ vertical sites and at most $2\tau m$ horizontal sites. This contradicts linear support, proving the list bound.

Now take any affine image of a Boolean cube contained in a clique. In each horizontal coordinate the range lies within Lee distance two of a base value, so at most four generator coefficients can be nonzero. Each added nonzero binary summand grows a proper subset of the heptagon by at least one since a nonzero translation generates it. Each output has at most two values and hence at most one nonzero coefficient. The total number of nonzero observed generator entries is at most $4m+Kn$. Only a bounded number of columns can have observed weight above $\tau m$. The remaining individual generator endpoints all lie in one ball, so at most $7^{l-1}$ are distinct. This bounds the rank irrespective of repeated columns or nonbinary board projections.

For growing girth and target ratio take connected base covers of increasing girth and appropriate proportions as in B126, then choose the next lift degree large enough at each step. In particular the maximum affine cube rank can be made $o(m)$ along that sequence. Neither a uniform relative distance over changing bases nor a bound on general clique size follows.

## Exact remaining target

Let $N=49^m$ and $\alpha$ be the maximum size of an independent subset of the remaining conflict graph. If $r_*$ is the minimum number of arbitrary additional heptagon letters needed on the full domain, then
$$
 \log_7(N/\alpha)\le r_*\le
 \left\lceil\log_3\left\lceil(1+\log N)N/\alpha\right\rceil\right\rceil.
$$
Each fixed repair value gives an independent set. Conversely use the [translation cover](RECORD.md) with a maximum independent set. Its translates are independent, and greedily taking a translate covering at least fraction $\alpha/N$ of the uncovered words suffices. Assign a separate code over the alphabet $0,2,4$ to each part. Thus the exact asymptotic test for sublinear repairs is $\log(N/\alpha)=o(m)$.

At $k/m\to\rho$, such independent density suffices for $\Theta(C_7)=T$. Lift every selected board through the three-letter quotient, gaining $7^m$ words. The size is $7^{3m}\exp(-o(m))$ in length $3m+k$. A loss in this family alone would not imply a strict upper bound for unrestricted codes.
