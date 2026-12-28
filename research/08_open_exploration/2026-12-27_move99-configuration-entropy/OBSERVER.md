# What a single output can see

[M99.26](DISTANCE.md) leaves a trade between the number of labels and the options they contribute. B53 asked to avoid all potential contacts. Here we count realized contacts.

## Signs and free positions

For an observer $w$ to have a closed neighbor in a label box $x+\{0,1\}^n$, each $x_i-w_i$ must be $-2,-1,0,1$. Give the first two negative sign and the last two positive sign. Free positions $F$ have difference $-1,0$. Relative to $w$ the observed face is the product of the sign in fixed positions and the sign or zero in free positions.

Two faces meet exactly when every differing sign is free on both sides. This also characterizes confusable labels, since same signs give gap at most one and opposite signs require both positions inner. Hence every such array of disjoint faces is realized by independent labels by reversing the table. A label owning $w$ must be free everywhere.

Write $f=|F|$. Labels freeing a prescribed $j$-set have different signs off it. Double counting and expanding $z=1+(z-1)$ give
$$
 \sum_x\binom{f_x}j\le\binom nj2^{n-j},\qquad
 \sum_x z^{f_x}\le(1+z)^n\quad(z\ge1).
$$
All bounds are simultaneously sharp, taking every sign vector and freeing its positives. When $k/n\to q>1/2$ the maximum count with $f\ge k$ has log rate $h_2(q)$ in nats. Use $z=q/(1-q)$ and the binomial tail construction, taking a limit at one. For $q\le1/2$ the rate is $\log 2$ by the same construction.

The tail need not be the finite maximum. For $k\le\lfloor n/2\rfloor$ all $2^n$ signs work without a prescribed owner. Split axes into pairs, orient each square cyclically and free the outgoing direction at each vertex. No adjacent pair frees its differing bit on both sides, and diagonals differ in two bits. Take products with any leftover axis fixed. The $j=1$ bound proves optimality of this minimum for the full cube.

For minimum Hamming distance $D$ on distinct confusable outputs a face contributes at most $\min(L,2^{\max(0,f-D+1)})$ by deleting up to $D-1$ free axes injectively. All points of the face are mutually confusable.

## Why a pointwise estimate can fail

Use owner $0$ with observer $w=0$. For every sign string with at least $D$ negatives take the outer label ($-2$ in negative positions, $1$ elsewhere). Include the sign string itself as its nearest option. Different outer labels have a gap three, so their options remain separated by at least two there. Every owner option differs from each outer option at least on the negative positions. Within each list use a binary distance-$D$ code translated by XOR to contain the designated mask. For $D=\lceil\delta n\rceil$, $0<\delta<1/2$, greedy packing gives at least $2^n/\sum_{j<D}\binom nj$ masks. All lists may thus be exponential and every distinct confusable pair distant, yet $(1-o(1))2^n$ other labels contribute one point each to $w$.

This example can sit inside a code of rate $P=\log\Theta(C_7)$. Append one axis with fixed label and option zero for the example and three for an unrelated maximum length-$n$ code. The groups never interact. On the latter group start with all $2^n$ options per label. Choose $\delta$ small and $b>0$ with $b+h_2(\delta)+\delta\log2<\log 2$. Mark independently with probability $e^{bn}/2^n$ and delete both ends of any marked short conflict. Boxes are disjoint, so given a mark the probability of such a neighbor is at most
$$
 (e^{bn}/2^n)\sum_{j<D}\binom nj2^j=o(1).
$$
By variance at most the mean for marks per label and Markov for losses, some choice leaves at least $\lfloor e^{bn}/2\rfloor$ options on a $1-o(1)$ fraction of the maximum code. Equalize both groups at that size. The exceptional group has exponentially small label fraction. This refutes a worst-case inference from rate and distance alone, leaving expurgation and exact optimality open.

## Averaging over an owner's list

For a fixed owner $x$, another label $y$ touching some $w=x+m$ must have gaps $y_i-x_i$ in $-2,-1,0,1,2$. A zero gap always costs a free position. At a nonzero gap a unique observer bit makes the position outer ($0$ for gaps $-2,1$ and $1$ for gaps $-1,2$). Thus all observer masks seeing $y$ with at most $t$ free positions lie within distance $t$ of one binary string, filling zero gaps arbitrarily. If $2t<D$, at most one selected observer mask does so, and it sees at most one option from $y$.

For a fixed set of $j$ zero gaps at most $2^{n-j}$ other labels occur, by grouping nonzero gaps into cliques $\{-2,-1\}$ and $\{1,2\}$ and using independence. Thus the average other-label degree due to these small faces, over the owner's $L$ observers, is at most
$$
 L^{-1}\sum_{j=0}^t\binom nj2^{n-j}.
$$
Even at $t=0$, $2^n/L$ is too large to force $Le^{o(n)}$ at low list rates. The outer-label construction uses heptagon separation and makes no pentagon, complement or Haemers inference.
