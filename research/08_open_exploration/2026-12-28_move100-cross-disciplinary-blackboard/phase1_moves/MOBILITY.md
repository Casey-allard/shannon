# Recoverable and blocked on both sides

[Anchors](../../2026-12-27_move99-configuration-entropy/ANCHORS.md) counted moves compatible with random tags. At maximum size one can eliminate the tag loss and count both directions together. Use [stationary sweeps](../../2026-12-27_move99-configuration-entropy/SWEEPS.md#stationary-updates) on whole words and then look inside each word's available clique.

### In any component of maximum codes

Join two maximum codes when one whole word can be replaced by another. Choose any connected component $\mathcal F$, draw a code uniformly from it, then draw a uniform word and axis. Write $M=A_n$. Let $p$ be the probability that we can change the selected letter by one step in **some** direction while keeping the code separated. Then
$$
 p\le\frac{\log|\mathcal F|}{nM\log2}.
$$

In fact hold the other $M-1$ words fixed. All possible completions form a clique $R$, since two mutually separated choices would increase $M$. All belong to the same component. Each coordinate of $R$ uses at most two consecutive letters, so $R$ lies in a binary cube. Given the other words, the chosen word $X$ is uniform on $R$. For a coordinate $i$, its conditional entropy in bits given all the others is exactly the probability that the letter can move. A two-element fiber allows one move at either endpoint. A singleton allows none. Summing these conditional entropies gives at most $\log_2 |R|$ by the chain rule.

For completeness, order the chosen code uniformly and resample each word once from its current $R$ in order. Each step preserves this law. The path entropy given the initial ordered code, in bits, is $M\mathbb E\log_2|R|$. Each final word conflicts with its own original and with no later original, so the matching from the final unordered set back to the initial set is unique by successive removal starting at the last original. This reconstructs the path. The entropy is at most $\log_2|\mathcal F|$, as claimed.

A forward move fails exactly when some other word has difference $+2$ there and differences $0,\pm1$ everywhere else. A backward move uses $-2$. For a fixed axis these two sorts of legal moves have equal totals by reversing each replacement within the same component. The two events are disjoint since a clique cannot contain both alternatives. By the [sparse count](../../2026-12-27_move99-configuration-entropy/SPARSE.md#strict-improvement-and-limits) at the checked rate, $\limsup \log|\mathcal F|/(nM)<0.15422$ even choosing a different component at each length. Thus eventually

* each specified direction is blocked with probability above **88.875%**,
* both directions are blocked with probability above **77.75%**.

These strengthen the earlier 55.5% and 11% guarantees. The conditioning is on a component, not a specified individual code.

### Intersection with the singleton test

On any axis use $f,d,t,a$ from [FRESH](FRESH.md#positions-forced-by-the-other-notes). A triple has no exterior neighbors and is a rotated 024, so its two ends each permit a move. If $l$ word positions on this axis allow a move, at least
$$
 f-l+2t\ \ge\ M-2a+t-l
$$
are singletons blocked both ways. Each such singleton needs two different witnesses, both with some one-step difference elsewhere, since its exterior is unique. At arbitrarily large lengths with $M/A_{n-1}>3.2588$, their fraction averaged over the component, word and axis exceeds **16.37%**. At hypothetical theta rate take a subsequence with successive ratios at least $T-o(1)$ and use the vanishing normalized count. The lower limit then reaches at least $1-2/T>39.71\%$. This last inference does not give strictness.

### Controls

[Direct checks](../checks/mobility.py) with the [audit argument](OCEAN_AUDIT.md#reproduction) give 7 of 20 positions both singleton and blocked in the ten-word example and 1,795 of 1,835 in the Ocean seed. In the latter all 1,835 are blocked. No optimality assumption on that seed is needed. The nonlinear keyed pentagon control has all 100 singleton and blocked. Thus the statistic alone is compatible with equality. This is a counting argument on codes and supplies no W32.3 spectral point or Haemers graph comparison. The predecessor's constants can be checked using python3 -B checks/profile.py in Move 99.
