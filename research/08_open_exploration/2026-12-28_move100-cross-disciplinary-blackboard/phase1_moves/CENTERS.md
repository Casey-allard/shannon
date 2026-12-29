# How often must the phase change between observations?

[Observation law](CLUES.md) · [Boundary phases](NEIGHBORS.md) · [Checks](../checks/neighbors.py)

The fourteen-note example gives independent signs around one center. Now reuse **one word across centers**. Unlike B96's third-mode predictors, the predictions are tested for agreement after resampling, while also checking whether they admit the true pitch.

Sample $(X,Z)$ by CLUES and draw $Z'$ independently from the conditional distribution of $Z$ given $X$. Fix arbitrary functions $h_i$ of a full observation with values in the seven pitches. Write $L$ for the number of sites with either
$$
 h_i(Z)\ne h_i(Z')\qquad\text{or}\qquad X_i\in h_i(Z)+\{-1,1\}.
$$
Let $r=B(0)+\sqrt2 B(2)=(1+(2+\sqrt2)u^2)/s=0.97231558\ldots$. Then for $0<p<1$,
$$
 \boxed{\Pr(L\le bn)^2\le e^g
 \left(\frac{1-p(1-r)}{(1-p)^b}\right)^n.}
$$
For $g=o(n)$ every fixed $b<1-r$ gives an exponentially small lower tail by choosing small fixed $p$. This holds simultaneously for a subexponential list of predictors by a union bound.

## A sharp local matrix comparison

On $S=\{0,2,3,4,5\}$ put
$$
 w_2=e_1,\quad w_5=e_2,\quad
 w_0=-(e_1+e_2)/\sqrt2,\quad
 w_4=(e_2-e_1)/\sqrt2,\quad w_3=-w_4 .
$$
Add $\sqrt2 B(2)$ times this Gram to $B[S,S]$. The result dominates $B[S,S]$ in PSD order and has diagonal $r$. Its entries at distances two and three are zero by substitution. The constant cannot decrease in this comparison. The separated triple $2,0,5$ has restricted $B$ equal to $B(0)I$ plus $B(2)$ times the adjacency of a three-vertex path, with largest eigenvalue $r$.

Set $A=s^{n/2} W_n$ with columns restricted to $C$. Further restrict words on $J$ to specified translates of $S$, yielding $C_H$. Then $\|A[:,C_H]\|^2\le r^{|J|}$. Indeed $A^t A$ is the restricted product of $B$. Tensor the preceding dominators on $J$ and $K$ elsewhere, then restrict to these words. All off-diagonals vanish by separation. This uses the heptagon distances and specified channel, without an assertion of strict loss on unrestricted codes or other graphs.

## Sharing the word

Put $R=e^{-g}$ and $f=Av/\sqrt R$, a Euclidean unit vector. Let $\pi$ denote the marginal of $X$. Its joint mass with $Z=z$ is $v_x A_{zx} f_z/\sqrt R$. On positive $\pi$ reweight the triple $(X,Z,Z')$ by $\pi_x/v_x^2$, obtaining a finite measure $Q$. Thus
$$
 Q(x,z,z')=A_{zx} A_{z'x} f_z f_{z'}/R
$$
on that support. Elsewhere use zero. For fixed $J$, partition the observations by the tuple $H=(h_i(z):i\in J)$, and restrict $f$ to each part to get $f_H$. No bad sites on $J$ requires both observations in the same part and the word in $C_H$. Thus the $Q$ mass of this event is bounded by
$$
 R^{-1}\sum_H\|A[:,C_H]^t f_H\|_2^2
 \le R^{-1}r^{|J|}.
$$
Choose $J$ by retaining each site with probability $p$ independently. Averaging yields $\int (1-p)^L\,dQ\le(1-p(1-r))^n/R$. The squared density of the original law against $Q$ integrates to $\sum_{\pi_x>0}v_x^2\le1$. Cauchy–Schwarz on the lower-tail event proves the claim. For a maximizing eigenvector $Q$ already equals the original law and the bound applies to the probability itself. Independent review also noted that optimizing in $p$ gives the exponential of minus $n$ times the binary divergence from $b$ to $1-r$ for $0\le b<1-r$, before the factor $e^g$.

## Consequence at the minimum adjacent density

Suppose $g=o(n)$ and $\mathbb E N_1/n\to al$ as in NEIGHBORS. Choose $h_i$ to be the phase of a closest vertex of the prior polygon to the missing-note prior (break ties deterministically). Then the expected number of excluded true notes is $o(n)$. Indeed the vertices vanish at their two excluded notes, and given the exterior the actual marginal of a pitch $x$ is proportional to $\mu(x)(B\mu)(x)$ by summing the two-word weights. The normalizer $\mu^t B\mu$ is bounded below by $s/7$ by the constant mode. Thus for every $b<1-r$,
$$
 \Pr\big(d_H(h(Z),h(Z'))\ge bn\big)\to1.
$$
Use a slightly larger threshold in the theorem and Markov on excluded notes. No exponential speed is claimed for this last step. The phase cannot be a fixed tag of the word, or even be recovered with vanishing Hamming error from that word. This leaves observation-dependent phases open. The minimum adjacent density is itself an extra hypothesis in this consequence.

## One changed observation cannot move a typical matched phase at the boundary

Retain both boundary assumptions. For each length fix **any** permutation pairing each site $i$ to a different site $j$. For a uniform $i$ and the original $Z$, with probability tending to one, $h_i$ is constant on all seven replacements of $Z_j$. The guarantee is uniform over the chosen permutation. Here is a finite proof of the limiting local obstruction.

Fix all observed positions except $i,j$, and form the probability table $P$ of their input pitches by contracting $v$ against all those exterior $W$ columns and normalizing. The law of the remaining outputs $k,l$ is proportional to
$$
 ((W P W)_{kl})^2 .
$$
In the limit for a random matched pair we have $WPW$ constant, and the missing priors in **both** directions are vertices for every choice of the other output. Indeed take any subsequential limit in distribution of the tables, sampling the exterior according to CLUES. The mean conditional errors in (2) there vanish for both sites because each index is uniform. These errors are continuous after weighting by the probability of the conditioning row or column. Each nonzero column of $WPW$ must therefore be constant, and likewise each nonzero row. The total is one, so the table is uniform with no zero rows or columns. The same limiting argument for distance to the nearest vertex now gives the second assertion by NEIGHBORS. In particular the prior of the first pitch given the second observation $l$ is
$$
 7(PW)_{x l}=\mu_*(x-h(l)).
$$

Translate the first alphabet so $h(0)=0$. Each row of $PW$ has zero frequency three. Taking frequency three also in the first pitch shows $\sum_l \exp(2\pi i\,3(h(l)\pm l)/7)=0$ for both signs. Seven seventh roots sum to zero only when every root occurs once, by the minimal polynomial. Thus $h(l)\pm l$ are permutations. Furthermore the nonzero support of each row must be a union of translates of $\{-1,0,1\}$ by positivity. The [exact enumeration](../checks/neighbors.py) loops over all $7^6$ tails. Nineteen pass the permutations. Testing each set $\{l:x-h(l)\ne\pm1\}$ for coverage by its contained triples leaves exactly $h(l)=0,2l,-2l$.

Suppose the slope is $k=\pm2$. In row $x$, put $l_0=x/k$ modulo seven. The output masses around $l_0$, multiplied by seven, are $P_0,Q_0,R_0,0,0,R_0,Q_0$ with $P_0=\mu_*(0)$, $Q_0=\mu_*(2)$, $R_0=\mu_*(3)$. Thus the corresponding input row of $7P$ is supported at $l_0,l_0\pm1$ with both outer masses $sR_0/u$, strictly between $.40$ and $.42$ by the bracket in OCTAVE and $R_0=(1-u\cdot 2\cos(3\pi/7))/7$. The row sums to one, so all three are positive. Each column of $P$ therefore contains positive mass on a translate of $\{0,\pm2\}$. Smoothing that column by $W$ gives full support. This contradicts the two zeros of the opposite prior vertex.

Only a constant phase remains. The vertex gaps are positive and the prior maps continuous near each limiting table. Hence the same nearest vertex is chosen on each whole line with probability tending to one, as claimed. This argument controls one matched change. Summing an unspecified vanishing error over a growing number of changes would be unjustified.
