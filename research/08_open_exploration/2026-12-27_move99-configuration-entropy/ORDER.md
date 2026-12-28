# B90. Predetermining the order can hide a linear loss

Fix the coordinate order before seeing the code. Take the [sequential test](RADIUS.md#an-equivalent-sequential-test-with-an-exact-exponent) at $z=1/310$, $b=(2+5z)/7$. There are codes approaching capacity where taking the two least probable letters costs $O(\log n)$ in total, yet another fixed pair costs more than $0.17n$. The greedy pair is unique through the bulk, even among all pairs. This leaves optimizing the order after seeing the code open.

B89 used separated classes to create regular internal counts. Here different classes supply the mass as observations accumulate. The construction and estimates below were independently audited.

## Construction

Fix $3\le R<\Theta(C_7)$ and take $n$ bulk positions followed by a short identifying label read **last**. Relabel axes for any other predetermined order. Write
$$
 \alpha=\frac{-\log(Rb)}{\log(310/\sqrt2)},\quad m_t=\lfloor\alpha t\rfloor,
 \quad B=b-1/n,\quad J=\lceil 3\log n\rceil,\quad M=R^n/n^{10}.
$$
Thus $0.008<\alpha<0.028$ and $Rb\,310^\alpha=2^{\alpha/2}$. For $0\le t\le n$ set
$$
 N_t=\lfloor M d_t B^t z^{-m_t}\rfloor,\qquad
 d_0=(1-z/B)^{-1},\quad d_t=1\ (t>0).
$$

1. In group $t$ put $m_t-m_{t-k}$ misses in the first $k$ positions for each $0\le k\le t$. These nested counts have increments zero or one. Hits are 0 and misses can independently use 2 or 4. Next put $\min(J,n-t)$ forced misses with letter 2. Fill the remaining $s=(n-t-J)_+$ positions with a maximum $s$-code.
2. There are at least $2N_t$ words uniformly for large $n$. Indeed $A_s\ge c_R R^s$ for all $s$ by the root limit. The ratio of $N_t$ to $2^{m_t}A_s$ is at most a constant times $n^{-10} R^J 2^{-\alpha t/2}=o(1)$. The unrounded sizes are at least a constant times $n^{-10} R^{n-t} 2^{\alpha t/2}$ since $(B/b)^n$ stays bounded below. Thus rounding has exponentially small relative effect.
3. Choose $2N_t$ distinct words from this product. Apply one uniform random translation to their suffixes. For each suffix prefix of length $l$, the expected average of $z^{\#\text{misses}}$ against pair $01$ is $b^l$. Require all such averages at most $n^2 b^l$. Failure has probability $O(1/n)$ by Markov and a union bound. When $t<n/2$ require at least half the words to miss $34$ in at least half the suffix positions. The expected bad fraction is exponentially small by the binomial law for one translated word since $s\ge n/2-J$. Choose a translation meeting both conditions. Retain $N_t$ words obeying the latter condition where imposed. Trimming at most doubles the prefix bounds.
4. Take ten copies indexed by two choices of the hit symbol $0,1$ and five cyclic shifts of the misses in the ordered alphabet $23456$. Apply these changes only before the translated suffix. The two possible variable miss letters stay at distance 2 or 3. Assign distinct labels from $\{0,2,4\}^{\lceil\log_3(10(n+1))\rceil}$ to all group-copy pairs. Within a copy any differing variable miss or a suffix separation suffices. Different copies or groups separate by label.

The limiting root rate is $R$ since $B310^\alpha<1$ stays away from one and $\sum N_t$ is within constant factors of $M$. Take a diagonal sequence $R\uparrow\Theta$. This uses existence of high-rate codes and makes no new lower-bound claim.

## Why greedy follows this path

Let $S_k$ be the sum of raw weights after $k$ choices of $01$, and $v=z/B$. Uniformly for $0\le k\le n$,
$$
 \frac{S_k}{10 M B^k}
 =\sum_{j=0}^{n-k} B^j z^{-m_j}+\frac{v}{1-v}+o(1/n). \tag{1}
$$
First ignore rounding and continue every miss run past $t$ to the end. For $t\ge k$ the contribution is $d_t B^{t-k}z^{-m_{t-k}}$. For $t<k$ it is $d_t v^{k-t}$. The extra mass at $t=0$ completes the geometric sum, including for $k=0$. The main term stays between positive constants. For $t+J<k$ the actual translated part contributes at most $2n^2 v^J (b/B)^{k-t-J}$ per group after normalization. As $(b/B)^n=O(1)$ and $v<1/80$ eventually, the sum is $o(1/n)$, as is the replaced ideal tail. Groups with $t+J=k$ also have negligible current weight.

The main term decreases, so $S_{k+1}/S_k\le B+o(1/n)$. If $a$ is the current probability of $01$, this ratio is $z+(1-z)a$. Thus $a\le2/7-1/((1-z)n)+o(1/n)$. The copies balance each letter within $01$ and within its complement up to $o(1/n)$, since only negligible groups are reading their translated suffix. Hence the two least likely letters are precisely $01$. Induction validates the path. Bulk loss is $\log(S_0 b^n/S_n)=O(1)$ by (1). The short label adds at most $O(\log n)$ since $z>0$.

On the alternative path $34$, every word misses at least $n/4-O(\log n)$ times from the prefix if $t\ge n/2$ and the translated suffix otherwise. Thus the loss per site is at least $\log b-\tfrac14\log z-o(1)>0.17$. [Uniform queries](POSTERIOR.md) avoid relying on this order-sensitive heuristic.
