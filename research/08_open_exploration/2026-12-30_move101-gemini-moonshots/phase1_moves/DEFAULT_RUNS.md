# Rate of the all-ones class with a fixed default

Use the [triangular coloring](TRIANGULAR_COLORS.md) with no tail.

## Setup and Statement

Let $q = 2b+1 \ge 5$ be odd ($b = (q-1)/2$), and let $T \ge \Theta(C_q)$ be any upper bound on the Shannon capacity of $C_q$, so that $\alpha(C_q^n) \le \Theta(C_q)^n \le T^n$ for all $n \ge 1$. Fix $m \ge 1$ and a $C_q^m$-separated code $A \subseteq C_q^m$ of size $|A| = R^m$ (so $R \le \Theta(C_q) \le T$).

The binary translates $A + v \pmod q$ ($v \in \{0,1\}^m$) are pairwise disjoint. Let $U = \bigsqcup_{v \in \{0,1\}^m} (A+v)$, and define $f: C_q^m \to \{0,1\}^m$ by $f(a+v) = v$ on $U$ and $f(x) = 0^m$ for $x \notin U$. For $k \ge 2$ blocks of length $m$ ($r = km$), consider the `TRIANGULAR_COLORS` map
$$
c_j = \pi(x_j) \oplus f(x_{j+1}) \quad (1 \le j \le k-2), \qquad c_{k-1} = \pi(x_{k-1}) \oplus g(x_k), \qquad c_k = \pi(x_k),
$$
and let $S \subseteq C_q^{km}$ be any $C_q^{km}$-separated code inside the **all-$1$ color class** ($c_j = 1^m$ for all $1 \le j \le k$).

**Theorem.** For every $k \ge 2$,
$$
|S| \le b^m \cdot R^{m(k-2)} T^m \left(1 + \left(\frac{bT}{R^2}\right)^m\right)^{k-2}.
$$
Consequently, as $k \to \infty$ (with $m$ fixed), the rate of $S$ satisfies
$$
\limsup_{k \to \infty} |S|^{1/(km)} \le R \left(1 + \left(\frac{bT}{R^2}\right)^m\right)^{1/m}.
$$
Whenever $R^2 > bT$, this upper bound converges to $R$ as $m \to \infty$.

---

## Proof

**1. Dropping the terminal block.**
Partition $S$ by its final block $x_k$. Since $c_k = \pi(x_k) = 1^m$, $x_k$ must be all-odd, giving at most $b^m$ choices (improving the trivial $q^m$ loss). Fix $x_k$ maximizing the fiber $S_{x_k} = \{(x_1, \dots, x_{k-1}) : (x_1, \dots, x_{k-1}, x_k) \in S\}$. Two distinct words in $S_{x_k}$ agree in block $k$, so $S_{x_k}$ is $C_q^{m(k-1)}$-separated, and $|S| \le b^m |S_{x_k}|$. We now ignore $c_{k-1}$ and use only $\pi(x_j) \oplus f(x_{j+1}) = 1^m$ for $1 \le j \le k-2$.

**2. Run decomposition.**
For each $x = (x_1, \dots, x_{k-1}) \in S_{x_k}$, partition $\{1, \dots, k-1\}$ into contiguous runs by starting a new run at $j+1$ ($1 \le j \le k-2$) whenever $x_{j+1} \notin U$. This yields $t \ge 0$ **completed runs** $I_1, \dots, I_t$ and one **final (incomplete) run** $I_{t+1}$, with lengths $d_1, \dots, d_{t+1} \ge 1$ summing to $k-1$. Let $I_i = [s_i, e_i]$ and let $h$ be the number of nonsingleton completed runs ($i \le t$ with $d_i \ge 2$).

- **Completed run ends.** For $1 \le i \le t$, $x_{e_i+1} \notin U$ implies $f(x_{e_i+1}) = 0^m$, so $\pi(x_{e_i}) = 1^m$. Thus $x_{e_i}$ is all-odd ($b^m$ choices).
- **Non-initial blocks of every run.** For $s_i < j \le e_i$, $x_j \in U$, so $x_j = a_j + v_j$ for a unique base word $a_j \in A$ and shift $v_j \in \{0,1\}^m$.

**3. Fixing auxiliary data and joint separation.**
Fix a run-length pattern $(d_1, \dots, d_{t+1})$. For each $x \in S_{x_k}$ with this pattern, record.
- for each singleton completed run ($i \le t, d_i = 1$): its single all-odd word $x_{e_i}$ ($b^m$ choices);
- for each nonsingleton completed run ($i \le t, d_i \ge 2$): its final all-odd word $x_{e_i}$ ($b^m$ choices) and the $d_i - 2$ intermediate base words $a_j \in A$ for $s_i < j < e_i$ ($|A|^{d_i-2}$ choices);
- for the final run ($i = t+1$): the $d_{t+1} - 1$ base words $a_j \in A$ for $s_{t+1} < j \le e_{t+1}$ ($|A|^{d_{t+1}-1}$ choices).

The total number of base words recorded is
$$
\sum_{i \le t,\, d_i \ge 2} (d_i - 2) + (d_{t+1} - 1) = \sum_{i=1}^{t+1} d_i - (t - h) - 2h - 1 = k - 2 - t - h,
$$
so there are at most $b^{mt} |A|^{k - 2 - t - h}$ choices for the recorded tuple.

Now fix the recorded tuple and consider any two distinct words $x, x' \in S_{x_k}$ in its fiber.
- They are equal on every completed-run end $e_i$ ($1 \le i \le t$), including all singleton runs.
- On every unrecorded shifted block ($s_i < j < e_i$ for nonsingleton completed runs, and $s_{t+1} < j \le e_{t+1}$ for the final run), they share the same base word $a_j \in A$, so $x_j - x'_j = v_j - v'_j \in \{0, \pm 1\}^m$; hence $x_j$ and $x'_j$ are **pairwise confusable** in $C_q^m$.

Therefore, $x$ and $x'$ must be distinct and separated on the remaining $h+1$ **free first blocks** ($x_{s_i}$ for the $h$ nonsingleton completed runs and for the final run). These $h+1$ blocks jointly form a $C_q^{m(h+1)}$-separated code, so the fiber has size at most
$$
\alpha\big(C_q^{m(h+1)}\big) \le T^{m(h+1)}.
$$
*(Note: we bound the joint code directly by $T^{m(h+1)}$ rather than $\alpha(C_q^m)^{h+1}$, which would be invalid since $\alpha$ is supermultiplicative.)*

**4. Counting patterns.**
Substituting $|A| = R^m$, a pattern with parameters $(t, h)$ contributes at most
$$
b^{mt} R^{m(k-2-t-h)} T^{m(h+1)} = R^{m(k-2)} T^m \left(\frac{b}{R}\right)^{mt} \left(\frac{T}{R}\right)^{mh}.
$$
Since $R \le \Theta(C_q) \le T$, we have $(T/R)^m \ge 1$. Because $h \le t$,
$$
\left(\frac{b}{R}\right)^{mt} \left(\frac{T}{R}\right)^{mh} \le \left(\frac{bT}{R^2}\right)^{mt}.
$$
Each run pattern is uniquely determined by the set of $t$ cut positions $\{e_1, \dots, e_t\} \subseteq \{1, \dots, k-2\}$. Summing over all $2^{k-2}$ cut subsets gives
$$
|S_{x_k}| \le R^{m(k-2)} T^m \sum_{t=0}^{k-2} \binom{k-2}{t} \left(\frac{bT}{R^2}\right)^{mt} = R^{m(k-2)} T^m \left(1 + \left(\frac{bT}{R^2}\right)^m\right)^{k-2}.
$$
Multiplying by $b^m$ yields the claimed finite-$k$ bound. Taking $(km)$-th roots and letting $k \to \infty$ gives
$$
\limsup_{k \to \infty} |S|^{1/(km)} \le R \left(1 + \left(\frac{bT}{R^2}\right)^m\right)^{1/m},
$$
which tends to $R$ as $m \to \infty$ whenever $R^2 > bT$. $\square$

The matching lower rate R comes from the input code used in the
[embedding](TRIANGULAR_COLORS.md). For a sequence of bases
with $R_m\to R$ and $R^2>bT$, the upper and lower rates agree
in the limit as both m and k grow. The condition holds near
the known rates on five and seven since $5>2\sqrt5$ and
$3.258^2>3(3.318)$. This rules out a fixed positive gain from
these growing bases in the worst color. It leaves open a gain
at a fixed block size, other decoders and any improved input
code. The [scalar relaxation](COLOR_ENERGY.md) with freely
chosen unused entries does not have this fixed default.
