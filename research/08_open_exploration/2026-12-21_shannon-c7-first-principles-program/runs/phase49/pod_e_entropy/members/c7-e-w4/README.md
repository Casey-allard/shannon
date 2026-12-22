# c7-e-w4 — Phase 49: conditional support shapes/transitions; four-shape closure holds on 6 available crystals; pattern state not closed

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 49; same roster) |
| Target | extract conditional row supports/probability patterns/prefix transitions from n6/n9/n12/n15/n18/n21 Rφ minimizers; test four-shape closure; per-type Rφ contributions |
| Status | **Four-shape closure holds empirically** for all conditional supports in the 6 crystals extracted (n6 K, n6 K*, n9 C1 Rφ-min, n9best R2-min, n12 WitnessA D171, n15 K*⊕n9best): every support is one of exactly `singleton`, `pair_adjacent` (size2 gap±1), `pair_gap2` (size2 gap±2), `triple` (size3). **No missing/outgoing shape or closure counterexample.** However probability patterns are not determined by shape: 6–25 distinct rounded patterns per crystal (>4), so a four-state shape closure is not a four-pattern/finite Markov closure. Per-type φ-contributions: triple dominates; singleton contributes0 (φ(1)=0); pairs positive. **Exact n6 Rφ-min orbit, n12 D141 Rφ-best, n18 and n21 minimizers were not extracted** (unavailable rows/time); n12 WitnessA/n15 product used as stand-ins. EOH out of scope; corridor unchanged. |

## 1. Definition of the four shapes / extraction

D=K⊥∩{0,±1}^n; prefix groups over offset coordinate d_i∈{0,±1}. Row
support symbols subset of {0,1,6} on C7. Classify:
- `singleton`: size1 (Y=0,C=1,φ contribution0);
- `pair_adjacent`: size2 cyclic gap±1;
- `pair_gap2`: size2 cyclic gap±2;
- `triple`: {0,1,6} size3.
Any other support is `other`/missing. For each level/prefix: mass q, C=Σq²,
probability pattern (rounded max/C), type, φ(C) weighted by prefix
probability; accumulate per-type φ contribution and transition counts
(parent shape→child shape at next level). `scripts/01_support_trie.py`,
`outputs/support_trie.json`.

## 2. Shape counts and per-type Rφ contributions

| crystal | n | D | shape counts (single/adj/gap2/triple) | distinct patterns | Rφ | φ contributions adj/gap2/triple |
|---|---:|---:|---|---:|---:|---|
| n6 K | 6 | 13 | 40/2/2/4 | 6 | .328820051 | .128089/.106754/1.278938 |
| n6 K* | 6 | 11 | 35/0/4/3 | 6 | .328194578 | 0/.159240/1.211472 |
| **n9 C1 Rφ-min** | 9 | 41 | 218/4/6/15 | 14 | **.429682791149** | .087104/.080019/1.971019 |
| n9best R2-min | 9 | 39 | 156/12/8/9 | 11 | .516431574789 | .306041/.154224/1.705714 |
| n12 WitnessA D171 | 12 | 171 | 994/32/34/52 | 25 | .631184166760 | .196231/.148421/2.717422 |
| n15 K*⊕n9best | 15 | 429 | 1751/132/92/102 | 16 | .844626153262 | .306041/.313465/2.917186 |

Singleton contribution is exactly0 (φ(1)=0); triple dominates total φ mass
(~1.2–2.9), pairs add ~.08–.61. Rφ = total weighted φ(level sums) − target.
All other supports counts sum to listed; no `other` shape. n12 WitnessA
Rφ .631184166760 matches Phase46 value; n9 C1 matches .429682791149.

## 3. Transitions / closure

Observed shape-state transitions are all within the four shapes; examples:
n9 C1: triple→{triple,singleton,pair_adjacent,pair_gap2}; singleton→singleton;
pair_adjacent→singleton; pair_gap2→singleton. n6 K*: triple→{triple,gap2,
singleton}, gap2→singleton, singleton→{singleton,gap2}. n15 includes
singleton→triple, pair_adjacent→triple etc. Full counts per crystal in
`outputs/support_trie.json["rows"][i]["transitions"]`.
**Closure result:** every observed child shape is among the four; no outgoing
shape, no counterexample. However each crystal has 6–25 distinct rounded
(row probability, C) patterns despite only four support shapes; transitions
from a shape can lead to multiple shapes/patterns, so support-shape closure
does not yield a finite four-state probability/Markov closure. Need full
probability/state law or KKT relation for a finite-state proof.

## 4. Missing minimizers / caveats

Not extracted due unavailable exact rows/time: n6 Rφ-min `.296847404346`
orbit (used n6 K/K* which are Rφ .3288/.3282), n12 D141 Rφ-best
`.569253308209` (used WitnessA D171 .631184), n18 and n21 Rφ minimizers
(Phase47 values .859365582 /1.011856245; our n15 K*⊕n9best .844626
product used for comparison only). Thus closure evidence covers **6 available
crystals, not all six requested minima**; no claim universal/all-n closure or
proof. No per-type negative contribution; no Rφ≤0; no unconditional Θ
claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_support_trie.py` → `outputs/support_trie.json`, `.log`
Read-only inputs: available n6/n9/n12/n15 rows. Only this member dir written;
no pycache; no git.
